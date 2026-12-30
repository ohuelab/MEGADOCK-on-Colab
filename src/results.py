"""Summarize the exact rows in the output and export unambiguous complex PDBs."""

import csv
from hashlib import sha256
import re
from datetime import datetime, timezone
import json
import math
from pathlib import Path
import shutil
import string
import subprocess
import tempfile
import zipfile


def docking_job(root, inputs, device, rotations, per_rotation, limit, output_name):
    if inputs is None:
        raise ValueError("Prepare both structures in step 1 first.")
    folder, info = inputs
    if type(per_rotation) is not int or not 1 <= per_rotation <= 100:
        raise ValueError("Choose 1 to 100 poses per rotation.")
    total = rotations * per_rotation
    if type(limit) is not int or not 0 <= limit <= total:
        raise ValueError(f"Set max_poses to 0 for all predictions or choose 1 to {total:,}.")
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,120}\.out", output_name):
        raise ValueError("Choose a simple .out filename such as dock.out.")
    count = limit or total
    engine = setup_engine(root, device)
    stamp = datetime.now(timezone.utc)
    work = Path(tempfile.mkdtemp(prefix=stamp.strftime("megadock-%Y%m%d-%H%M%S-"), dir=root))
    for role in ("receptor", "ligand"):
        path = folder / f"{role}.pdb"
        if sha256(path.read_bytes()).hexdigest() != info[role]["prepared_sha256"]:
            raise ValueError("An input changed. Run step 1 again.")
        shutil.copyfile(path, work / path.name)
    print(f"{engine['gpu'] or engine['device']}  ·  {rotations:,} rotations  ·  "
          f"{count:,} predictions  ·  {work.name}", flush=True)
    run = run_docking(engine, work, rotations, per_rotation, count, output_name)
    scores = write_scores(work / output_name, work / "scores.csv")
    files = ("receptor.pdb", "ligand.pdb", output_name, "scores.csv", "docking.log")
    fingerprints = {f: sha256((work / f).read_bytes()).hexdigest() for f in files}
    return dict(work=work, scores=scores, meta={
        "created_utc": stamp.isoformat(), "engine": engine, "inputs": info, "run": run,
        "sha256": fingerprints,
        "ppi_score": ppi_score(scores), "score_count": len(scores),
        "gemmi_version": gemmi.__version__,
    })


def write_scores(path, destination):
    """Keep the seven original columns, plus an explicit one-based pose rank."""
    scores = []
    with path.open() as src, destination.open("w", newline="") as dst:
        writer = csv.writer(dst)
        writer.writerow(["rank", "angle_1", "angle_2", "angle_3", "grid_x", "grid_y", "grid_z", "score"])
        for _ in range(4):
            next(src)
        for rank, line in enumerate(src, 1):
            fields = line.split()
            if len(fields) != 7 or not all(math.isfinite(float(v)) for v in fields):
                raise ValueError(f"Invalid prediction at rank {rank}.")
            scores.append(float(fields[-1]))
            writer.writerow([rank, *fields])
    return scores


def ppi_score(scores):
    """Equivalent to 4.2.0 ppiscore, using the population deviation of all saved rows."""
    if not scores or min(scores) == max(scores):
        return None
    mean = sum(scores) / len(scores)
    deviation = math.sqrt(sum((v - mean) ** 2 for v in scores) / len(scores))
    return (scores[0] - mean) / deviation if deviation else None


def complex_ids(info):
    """Combine independent PDB chain namespaces without merging unrelated chains."""
    rec = info["receptor"]["chain_map"]
    lig = info["ligand"]["chain_map"]
    used = set(rec.values()) | set(lig.values())
    free = iter(c for c in string.ascii_uppercase + string.ascii_lowercase + string.digits
                if c not in used)
    return {c: next(free) if c in rec.values() else c for c in lig.values()}


def complex_pdb(receptor, ligand, remap):
    rows, serial = [], 0
    for text, mapping in ((receptor, {}), (ligand, remap)):
        last = None
        for atom in text.splitlines():
            if not atom.startswith("ATOM  "):
                continue
            c = mapping.get(atom[21], atom[21])
            if last is not None and c != last:
                rows.append("TER")
            serial += 1
            rows.append(f"ATOM  {serial:5d}" + atom[11:21] + c + atom[22:])
            last = c
        if last is None:
            raise ValueError("Missing atoms in a generated complex.")
        rows.append("TER")
    return "\n".join(rows + ["END", ""])


def export_poses(job, top, rank):
    if job is None:
        raise ValueError("Run the docking cell first.")
    work, scores, meta = job["work"], job["scores"], job["meta"]
    if type(rank) is not int or not 1 <= rank <= len(scores):
        raise ValueError(f"Choose a pose rank between 1 and {len(scores):,}.")
    if type(top) is not int or not 1 <= top <= 20:
        raise ValueError("Choose 1 to 20 poses for the viewer.")
    ranks = sorted(set(range(1, min(top, len(scores)) + 1)) | {rank})
    out = meta["run"]["settings"]["output_name"]
    for name, digest in meta["sha256"].items():
        if not (work / name).is_file() or sha256((work / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"{name} has changed. Rerun step 2 before exporting.")
    tool = Path(meta["engine"]["source"]) / "decoygen"
    mapping = complex_ids(meta["inputs"])
    ligand_chains = meta["inputs"]["ligand"]["chain_map"]
    manifest = dict(meta, complex_chains={
        "receptor": meta["inputs"]["receptor"]["chain_map"],
        "ligand": {key: mapping[c] for key, c in ligand_chains.items()},
    }, exported_ranks=ranks)
    rec = (work / "receptor.pdb").read_text()
    poses = []
    archive = work / (work.name + ".zip")
    with tempfile.TemporaryDirectory(dir=work) as tmp:
        moved = Path(tmp) / "moved.pdb"
        staging = Path(tmp) / "results.zip"
        with zipfile.ZipFile(staging, "w", zipfile.ZIP_DEFLATED) as z:
            for name in meta["sha256"]:
                z.write(work / name, name)
            z.writestr("run.json", json.dumps(manifest, indent=2, allow_nan=False) + "\n")
            for n in ranks:
                proc = subprocess.run([tool, moved, "ligand.pdb", out, str(n)], cwd=work,
                                      capture_output=True, text=True, timeout=60)
                if proc.returncode:
                    raise RuntimeError(f"decoygen failed at rank {n}: {proc.stderr.strip()}")
                lig = moved.read_text()
                z.writestr(f"complexes/rank_{n:04d}.pdb", complex_pdb(rec, lig, mapping))
                poses.append({"rank": n, "score": scores[n-1], "pdb": lig})
            viewer = pose_viewer(rec, poses, rank)
            z.writestr("viewer.html", "<!doctype html><html lang='en'><meta charset='utf-8'>"
                       "<meta name='viewport' content='width=device-width,initial-scale=1'>"
                       "<title>MEGADOCK · Ranked poses</title><body>"
                       + viewer + "</body></html>")
        staging.replace(archive)
    return archive, viewer
