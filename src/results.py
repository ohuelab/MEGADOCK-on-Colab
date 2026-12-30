"""Summarize the exact rows in the output and export ranked complexes."""

import csv
from hashlib import sha256
from datetime import datetime, timezone
import json
import math
from pathlib import Path
import shutil
import subprocess
import tempfile
import zipfile


def docking_job(root, inputs, predictions):
    if inputs is None:
        raise ValueError("Prepare both structures in step 1 first.")
    folder, info = inputs
    if type(predictions) is not int or predictions not in (3600, 10800):
        raise ValueError("Choose 3,600 or 10,800 predictions.")
    engine = setup_engine(root, "Auto")
    stamp = datetime.now(timezone.utc)
    work = Path(tempfile.mkdtemp(prefix=stamp.strftime("megadock-%Y%m%d-%H%M%S-"), dir=root))
    filenames = [info[role]["filename"] for role in ("receptor", "ligand")]
    for role, name in zip(("receptor", "ligand"), filenames):
        path = folder / name
        if sha256(path.read_bytes()).hexdigest() != info[role]["prepared_sha256"]:
            raise ValueError("An input changed. Run step 1 again.")
        shutil.copyfile(path, work / path.name)
    print(f"{engine['gpu'] or engine['device']}  ·  {predictions:,} predictions", flush=True)
    run = run_docking(engine, work, predictions, filenames)
    output_name = run["settings"]["output_name"]
    scores = write_scores(work / output_name, work / "scores.csv")
    files = (*filenames, output_name, "scores.csv", "docking.log")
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


def complex_ids(info, pdb=False):
    """Retain original author IDs where possible and resolve collisions deterministically."""
    roles = ("receptor", "ligand")
    ids = [name for role in roles for name in info[role]["chain_map"].values()]
    if pdb and len(ids) > len(PDB_IDS):
        return None
    reserved = set(ids)
    used = set()
    free = iter(c for c in PDB_IDS if c not in reserved)
    names = {}
    for role in roles:
        names[role] = {}
        for original, name in info[role]["chain_map"].items():
            if pdb and (len(name) != 1 or name not in PDB_IDS or name in used):
                name = next(free)
            elif name in used:
                suffix = 2
                while f"{name}_{suffix}" in reserved | used:
                    suffix += 1
                name = f"{name}_{suffix}"
            names[role][original] = name
            used.add(name)
    return names


def _complex(rec, lig, info, names):
    result = gemmi.Structure()
    result.name = "complex"
    model = result.add_model(gemmi.Model(1))
    for role, part in (("receptor", rec), ("ligand", lig)):
        mapping = {v: names[role][k] for k, v in info[role]["chain_map"].items()}
        for chain in part:
            model.add_chain(chain).name = mapping[chain.name]
    return _cif_text(result)


def _viewer_part(model, role, info, names, first=1):
    if names:
        mapping = {v: names[role][k] for k, v in info[role]["chain_map"].items()}
        pdb = _pdb_text(model, mapping, first)
        if pdb:
            return pdb
    # The offline view can render coordinates beyond PDB's fixed-width fields.
    return [[c.name, *a.pos] for c in model for r in c for a in r if a.name == "CA"]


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
    info = meta["inputs"]
    names = complex_ids(info)
    pdb_names = complex_ids(info, pdb=True)
    rec = gemmi.read_structure(str(work / info["receptor"]["filename"]))[0]
    rec_view = _viewer_part(rec, "receptor", info, pdb_names)
    ligand = info["ligand"]["filename"]
    poses = []
    archive = work / (work.name + ".zip")
    with tempfile.TemporaryDirectory(dir=work) as tmp:
        moved = Path(tmp) / ("moved" + Path(ligand).suffix)
        staging = Path(tmp) / "results.zip"
        with zipfile.ZipFile(staging, "w", zipfile.ZIP_DEFLATED) as z:
            for name in meta["sha256"]:
                z.write(work / name, name)
            for n in ranks:
                proc = subprocess.run([tool, moved, ligand, out, str(n)], cwd=work,
                                      capture_output=True, text=True, timeout=60)
                if proc.returncode:
                    raise RuntimeError(f"decoygen failed at rank {n}: {proc.stderr.strip()}")
                lig = gemmi.read_structure(str(moved))[0]
                z.writestr(f"complexes/rank_{n:04d}.cif", _complex(rec, lig, info, names))
                lig_view = _viewer_part(lig, "ligand", info, pdb_names, rec.count_atom_sites()+1)
                poses.append({"rank": n, "score": scores[n-1], "pdb": lig_view})
            if isinstance(rec_view, str) and all(isinstance(p["pdb"], str) for p in poses):
                for pose in poses:
                    z.writestr(f"complexes/rank_{pose['rank']:04d}.pdb",
                               rec_view + pose["pdb"] + "END\n")
            else:
                pdb_names = None
                print("These structures exceed PDB limits. The ZIP contains mmCIF complexes.")
            manifest = dict(meta, complex_chains=pdb_names, mmcif_chains=names, exported_ranks=ranks)
            z.writestr("run.json", json.dumps(manifest, indent=2, allow_nan=False) + "\n")
            viewer = pose_viewer(rec_view, poses, rank)
            z.writestr("viewer.html", "<!doctype html><html lang='en'><meta charset='utf-8'>"
                       "<meta name='viewport' content='width=device-width,initial-scale=1'>"
                       "<title>MEGADOCK · Ranked poses</title><body>"
                       + viewer + "</body></html>")
        staging.replace(archive)
    return archive, viewer
