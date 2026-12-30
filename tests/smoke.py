"""Offline input/ZIP checks against an existing 4.2.0 CPU build and the generated notebook."""

import csv
import io
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import types
from unittest import TestCase
from unittest.mock import patch
from zipfile import ZipFile


repo = Path(__file__).resolve().parents[1]
src = Path(sys.argv[1]).resolve()
version = subprocess.check_output([src / "megadock", "--version"], text=True).strip()
assert version == "MEGADOCK 4.2.0"
file = repo / "MEGADOCK_on_Colab.ipynb"
cells = json.loads(file.read_text())["cells"]
assert all(not c.get("outputs") and not c.get("execution_count") for c in cells)
choose, run, export = ("".join(c["source"]) for c in cells if c["cell_type"] == "code")
for code in (choose, run, export):
    compile(code, file.name, "exec")
assert all(c["metadata"].get("cellView") == "form" for c in cells if c["cell_type"] == "code")
assert 'predictions = "10800" #@param ["10800", "3600"]' in run


def fragment(role, start):
    """Use three complete residues from each 1GCQ chain to keep both full runs fast."""
    rows = (src / "data" / f"1gcq_{role}.pdb").read_bytes().splitlines()
    return b"".join(line + b"\n" for line in rows
                    if line.startswith(b"ATOM  ") and start <= int(line[22:26]) < start + 3)


rec, lig = fragment("r", 159), fragment("l", 591)
both = rec + b"TER\n" + lig
# Replace the I/O boundaries and builder only. Run the real binary, ppiscore and decoygen.
files = types.SimpleNamespace()
colab = types.ModuleType("google.colab")
colab.files = files
google = types.ModuleType("google")
google.colab = colab
sys.modules.update({"google": google, "google.colab": colab})
raises = TestCase().assertRaises
with tempfile.TemporaryDirectory() as tmp, patch("IPython.display.display"):
    root = Path(tmp)
    ns = {}
    exec(choose.split("\nprepared = get_inputs(")[0], ns)
    ns["root"] = root
    ns["fetch_structure"] = {"1ABC": both}.__getitem__
    files.upload_file = lambda dest: Path(dest).write_bytes(lig)
    get_inputs = ns["get_inputs"]
    mixed = get_inputs(root, "1ABC:B", "Upload")
    assert mixed[1]["receptor"]["chains"] == ["B"]
    assert mixed[1]["ligand"]["chains"] == ["C"]
    assert all(row["residues"] == 3 for row in mixed[1].values())
    old_cwd = Path.cwd()
    try:
        os.chdir(root)
        Path("ligand.pdb").write_bytes(both)
        _, runtime = get_inputs(root, "1ABC:B", "ligand.pdb:C")
        assert runtime["ligand"]["prepared_sha256"] == mixed[1]["ligand"]["prepared_sha256"]
        Path("alias.pdb").symlink_to("ligand.pdb")
        for bad in ("../ligand.pdb", str(root / "ligand.pdb"), "alias.pdb", "missing.pdb"):
            with raises(ValueError):
                get_inputs(root, "1ABC:B", bad)
    finally:
        os.chdir(old_cwd)

    files.upload_file = lambda dest: Path(dest).write_bytes(both)
    assert get_inputs(root, "Upload:B", "1ABC:C")[1]["receptor"]["chains"] == ["B"]
    assert get_inputs(root, "1ABC:B,C", "Reuse:B")[1]["ligand"]["warnings"]
    _, split = get_inputs(root, "Upload:B", "Reuse:C")
    assert split["ligand"]["prepared_sha256"] == mixed[1]["ligand"]["prepared_sha256"]
    assert split["receptor"]["sha256"] == split["ligand"]["sha256"]
    for bad_pair in (("Reuse:B", "1ABC"), ("1ABC", "Reuse:Z")):
        with raises(ValueError):
            get_inputs(root, *bad_pair)
    for data in (b"", b"ATOM  ", b"not a structure"):
        with raises(ValueError):
            ns["prepare_structure"](data, "", root / "bad.pdb")

    # Deliberately choose the same chain twice to exercise chain remapping.
    uploads = get_inputs(root, "Upload:B", "Upload:B")
    ns["prepared"] = uploads
    before, call, after = run.partition("\njob = docking_job(")
    assert call
    exec(before, ns)

    def local_engine(root, device="Auto"):
        assert device == "Auto"
        return dict(source=str(src), binary=str(src / "megadock"), version="4.2.0",
                    gpu=None, device="CPU")

    ns["setup_engine"] = local_engine
    for invalid in (0, 7200):
        with raises(ValueError):
            ns["docking_job"](root, uploads, invalid)

    assert ns["ppi_score"]([42, 42]) is None
    assert ns["ppi_score"]([42]) is None
    saved = []
    files.download = saved.append
    paths = set()
    for count, per_rotation, inputs in ((10800, 3, uploads), (3600, 1, mixed)):
        ns.update(predictions=str(count), prepared=inputs)
        exec(call + after, ns)
        job = ns["job"]
        assert job["work"] not in paths
        paths.add(job["work"])
        exec(export.replace("rank = 1 #", "rank = 11 #").replace("download_zip = False",
                                                               "download_zip = True"), ns)
        assert saved == [str(ns["archive"])]
        with ZipFile(saved.pop()) as z:
            assert z.testzip() is None
            meta = json.loads(z.read("run.json"))
            args = meta["run"]["command"]
            for option, value in (("-r", 3600), ("-t", per_rotation), ("-N", count), ("-o", "dock.out")):
                assert args[args.index(option) + 1] == str(value)
            assert meta["exported_ranks"] == [1, 2, 3, 4, 5, 11]
            assert len(z.read("dock.out").splitlines()) == count + 4
            assert sum(1 for _ in csv.DictReader(io.StringIO(z.read("scores.csv").decode()))) == count
            assert "DATA_JSON" not in z.read("viewer.html").decode()
            ids = meta["complex_chains"]
            assert set(ids["receptor"].values()).isdisjoint(ids["ligand"].values())
            complex_pdb = z.read("complexes/rank_0011.pdb").decode().splitlines()
            assert complex_pdb[-1] == "END" and complex_pdb.count("END") == 1
            atoms = [a for a in complex_pdb if a.startswith("ATOM")]
            assert len(atoms) == sum(v["atoms"] for v in meta["inputs"].values())
            assert [int(a[6:11]) for a in atoms] == list(range(1, len(atoms) + 1))
            assert set(a[21] for a in atoms) == set(ids["receptor"].values()) | set(ids["ligand"].values())
            score = subprocess.check_output([src / "ppiscore", job["work"] / "dock.out", str(count)],
                                            text=True)
            assert f"E = {meta['ppi_score']:.4f}" in score

        for bad in (0, count + 1):
            with raises(ValueError):
                ns["export_poses"](job, 5, bad)
    archive, _ = ns["export_poses"](job, 1, 1)
    with ZipFile(archive) as z:
        assert [f for f in z.namelist() if f.startswith("complexes/")] == ["complexes/rank_0001.pdb"]
    (job["work"] / "ligand.pdb").write_text("changed")
    with raises(ValueError) as exc:
        ns["export_poses"](job, 5, 1)
    assert "has changed" in str(exc.exception)
print("PASS input modes, both prediction counts, scoring, chain remapping, export, download and reruns")
