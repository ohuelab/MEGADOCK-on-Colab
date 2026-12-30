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
from zipfile import ZipFile
from unittest.mock import patch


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
rec, lig = [(src / "data" / f"1gcq_{role}.pdb").read_bytes() for role in "rl"]
# Simulate only the Colab and remote I/O boundaries. Use the real binary and decoygen.
files = types.SimpleNamespace()
colab = types.ModuleType("google.colab")
colab.files = files
google = types.ModuleType("google")
google.colab = colab
sys.modules.update({"google": google, "google.colab": colab})
with tempfile.TemporaryDirectory() as tmp, patch("IPython.display.display"):
    root = Path(tmp)
    ns = {}
    exec(choose.split("\nprepared = get_inputs(")[0], ns)
    ns["root"] = root
    ns["fetch_structure"] = lambda name: rec if name == "1ABC" else lig
    by_id = ("PDB ID", "1ABC", "")
    upload = ("Upload", "ignored", "")
    files.upload_file = lambda dest: Path(dest).write_bytes(lig)
    get_inputs = ns["get_inputs"]
    folder, info = get_inputs(root, by_id, upload)
    assert info["ligand"]["atoms"] > 0
    old_cwd = Path.cwd()
    try:
        os.chdir(root)
        Path("ligand.pdb").write_bytes(lig)
        runtime = ("Runtime file", "ligand.pdb", "")
        _, uploaded = get_inputs(root, by_id, runtime)
        assert uploaded["ligand"]["prepared_sha256"] == info["ligand"]["prepared_sha256"]
        Path("alias.pdb").symlink_to("ligand.pdb")
        for bad in ("../ligand.pdb", str(root / "ligand.pdb"), "alias.pdb", "missing.pdb"):
            try:
                ns["runtime_structure"](bad)
            except ValueError:
                pass
            else:
                raise AssertionError(f"Invalid filename accepted: {bad}")
    finally:
        os.chdir(old_cwd)
    assert get_inputs(root, upload, ("PDB ID", "1ABC", ""))[1]["receptor"]["mode"] == "Upload"
    assert get_inputs(root, by_id, ("Reuse receptor file", "", ""))[1]["ligand"]["warnings"]
    try:
        get_inputs(root, by_id, ("Reuse receptor file", "", "!"))
    except ValueError as e:
        assert "Protein chains" in str(e)
    else:
        raise AssertionError("Missing chains must fail")
    for data in (b"", b"ATOM  ", b"not a structure"):
        try:
            ns["prepare_structure"](data, "", root / "bad.pdb")
        except ValueError:
            pass
        else:
            raise AssertionError("Invalid structure was accepted")

    streams = iter([rec, rec])
    files.upload_file = lambda dest: Path(dest).write_bytes(next(streams))
    ns["prepared"] = get_inputs(root, upload, upload)
    exec(run.split("\njob = docking_job(")[0], ns)
    ns["setup_engine"] = lambda *_: dict(source=str(src), binary=str(src / "megadock"),
                                          version="4.2.0", gpu=None, device="CPU")
    job = ns["docking_job"](root, ns["prepared"], "CPU", 24, 3, 72, "test.out")
    ns["job"] = job
    ns["show_scores"](job)
    saved = []
    files.download = saved.append
    exec(export.replace("rank = 1 #", "rank = 11 #").replace("download_zip = False",
                                                           "download_zip = True"), ns)
    assert saved == [str(ns["archive"])]
    with ZipFile(saved[0]) as z:
        assert z.testzip() is None
        meta = json.loads(z.read("run.json"))
        assert meta["exported_ranks"] == [1, 2, 3, 4, 5, 11]
        assert len(list(csv.DictReader(io.StringIO(z.read("scores.csv").decode())))) == 72
        assert "DATA_JSON" not in z.read("viewer.html").decode()
        ids = meta["complex_chains"]
        assert set(ids["receptor"].values()).isdisjoint(ids["ligand"].values())
        complex_pdb = z.read("complexes/rank_0011.pdb").decode().splitlines()
        assert complex_pdb[-1] == "END" and complex_pdb.count("END") == 1
        atoms = [a for a in complex_pdb if a.startswith("ATOM")]
        assert len(atoms) == sum(v["atoms"] for v in meta["inputs"].values())
        assert [int(a[6:11]) for a in atoms] == list(range(1, len(atoms) + 1))
        assert set(a[21] for a in atoms) == set(ids["receptor"].values()) | set(ids["ligand"].values())
        score = subprocess.check_output([src / "ppiscore", job["work"] / "test.out", "72"], text=True)
        assert f"E = {meta['ppi_score']:.4f}" in score
    assert ns["ppi_score"]([42, 42]) is None
    assert ns["ppi_score"]([42]) is None
    for bad in (0, 73):
        try:
            ns["export_poses"](job, 5, bad)
        except ValueError:
            pass
        else:
            raise AssertionError("Invalid rank accepted")
    (job["work"] / "ligand.pdb").write_text("changed")
    try:
        ns["export_poses"](job, 5, 1)
    except ValueError as exc:
        assert "has changed" in str(exc)
    else:
        raise AssertionError("Export silently mixed changed coordinates and cached scores")
    small = ns["docking_job"](root, (folder, info), "CPU", 24, 1, 1, "dock.out")
    ns["job"] = small
    exec(export, ns)
    assert small["meta"]["ppi_score"] is None and small["work"] != job["work"]
    assert len([f for f in ZipFile(ns["archive"]).namelist() if f.startswith("complexes/")]) == 1
print("PASS input modes, scoring, chain remapping, export, download, rerun and error cases")
