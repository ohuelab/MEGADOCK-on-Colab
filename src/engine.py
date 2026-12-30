"""Build the pinned MEGADOCK release once per runtime, then run in a job directory."""

import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import time


MD_VERSION = "4.2.0"
MD_REVISION = "fbef506f69004f0e848a9bc5402f05cd0c2f3863"
MD_REPOSITORY = "https://github.com/akiyamalab/MEGADOCK.git"


def _md_check(command, cwd, *, env=None, log=None, timeout=60):
    """Collect compiler and program output without invoking a shell."""
    try:
        result = subprocess.run(command, cwd=cwd, env=env, timeout=timeout,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                text=True, errors="replace")
    except (OSError, subprocess.TimeoutExpired) as exc:
        raise RuntimeError(f"Cannot run {command[0]}: {exc}") from exc
    if log:
        log.write_text(result.stdout, encoding="utf-8")
    if result.returncode:
        details = f" See {log}." if log else ""
        raise RuntimeError(f"{command[0]} exited with {result.returncode}.{details}\n"
                           f"{result.stdout[-1600:]}")
    return result.stdout.strip()


def _md_cuda(root):
    if os.environ.get("CUDA_VISIBLE_DEVICES", "0").strip() in ("", "-1"):
        raise RuntimeError("CUDA devices are hidden.")
    if not shutil.which("nvidia-smi") or not shutil.which("nvcc"):
        raise RuntimeError("No NVIDIA GPU runtime with nvcc. Check Runtime > Change runtime type.")
    rows = _md_check(["nvidia-smi", "--query-gpu=name,compute_cap",
                      "--format=csv,noheader"], root).splitlines()
    if not rows or "," not in rows[0]:
        raise RuntimeError("No NVIDIA device detected.")
    name, capability = rows[0].rsplit(",", 1)
    sm = capability.strip().replace(".", "")
    nvcc = Path(shutil.which("nvcc")).resolve()
    codes = _md_check([str(nvcc), "--list-gpu-code"], root).split()
    if not sm.isdigit() or f"sm_{sm}" not in codes:
        raise RuntimeError(f"The installed CUDA Toolkit cannot target {name} (SM {sm}).")
    return name.strip(), sm, str(nvcc.parent.parent)


def _md_env(cuda_home=None):
    # Ignore experimental FFT flags left over from other notebook runs.
    env = {k: v for k, v in os.environ.items() if not k.startswith(("MD_", "MEGADOCK_"))}
    if cuda_home:
        env["LD_LIBRARY_PATH"] = os.pathsep.join(
            filter(None, [f"{cuda_home}/lib64", env.get("LD_LIBRARY_PATH")]))
    return env


def setup_engine(root: Path, device: str = "Auto") -> dict:
    """Return a verified MEGADOCK installation. Explicit GPU never switches to CPU."""
    if device not in ("Auto", "GPU", "CPU"):
        raise ValueError("Choose Auto, GPU or CPU.")
    root = Path(root).resolve()
    root.mkdir(parents=True, exist_ok=True)
    source = root / f"MEGADOCK-{MD_VERSION}"
    if not source.exists():
        print(f"Fetching MEGADOCK {MD_VERSION}…", flush=True)
        with tempfile.TemporaryDirectory(dir=root) as tmp:
            checkout = Path(tmp) / "source"
            _md_check(["git", "clone", "--depth", "1", "--branch", MD_VERSION,
                       MD_REPOSITORY, str(checkout)], root, timeout=180)
            checkout.rename(source)
    if (_md_check(["git", "rev-parse", "HEAD"], source) != MD_REVISION
            or _md_check(["git", "status", "--porcelain", "-uno"], source)):
        raise RuntimeError(f"Expected an unmodified MEGADOCK {MD_VERSION} in {source}. "
                           "Use a fresh runtime or a different cache directory.")

    def build(target, gpu=None, sm=None, cuda_home=None):
        binary = source / ("megadock-gpu" if target == "GPU" else "megadock")
        command = ["make", "-j2", target.lower()]
        if cuda_home:
            command += [f"SM={sm}", f"CUDA_HOME={cuda_home}"]
        log = root / f"build-{target.lower()}.log"
        print(f"Checking MEGADOCK {MD_VERSION} for {gpu or target}. "
              "The first build may take a few minutes.", flush=True)
        env = _md_env(cuda_home)
        _md_check(command, source, log=log, timeout=1200, env=env)
        version = _md_check([str(binary), "--version"], source, env=env)
        if version != f"MEGADOCK {MD_VERSION}" or not os.access(source / "decoygen", os.X_OK):
            raise RuntimeError(f"MEGADOCK {MD_VERSION} installation incomplete. Check {log}.")
        return {"source": str(source), "binary": str(binary), "device": target,
                "version": MD_VERSION, "revision": MD_REVISION, "gpu": gpu, "sm": sm,
                "cuda_home": cuda_home, "build_log": str(log), "build_command": command}

    if device != "CPU":
        try:
            return build("GPU", *_md_cuda(root))
        except RuntimeError as exc:
            if device == "GPU":
                raise
            print(f"Auto selected CPU. {exc}", flush=True)
    return build("CPU")


def run_docking(engine: dict, work: Path, rotations: int, per_rotation: int,
                count: int, output_name: str = "dock.out") -> dict:
    """Run one job, reporting the actual command and output file."""
    if any(type(x) is not int for x in (rotations, per_rotation, count)):
        raise ValueError("Rotations, poses per rotation and output count must be integers.")
    if rotations not in (1, 3, 24, 360, 3600, 54000):
        raise ValueError("Choose 1, 3, 24, 360, 3600 or 54000 rotations.")
    if not 1 <= per_rotation <= 100:
        raise ValueError("Choose 1 to 100 poses per rotation in this notebook.")
    if not 1 <= count <= rotations * per_rotation:
        raise ValueError(f"Choose 1 to {rotations * per_rotation} output poses.")
    if not isinstance(output_name, str) or not re.fullmatch(
            r"[A-Za-z0-9][A-Za-z0-9_.-]{0,120}\.out", output_name):
        raise ValueError("Use a simple output name such as dock.out, without directory names.")
    work = Path(work).resolve()
    for filename in ("receptor.pdb", "ligand.pdb"):
        if not (work / filename).is_file() or not (work / filename).stat().st_size:
            raise ValueError(f"Missing or empty {filename}. Prepare the inputs first.")
    output, log = work / output_name, work / "docking.log"
    gpu = engine["device"] == "GPU"
    # One worker keeps the optimized GPU path. Each CPU worker needs its own FFT grids.
    cpus = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else os.cpu_count()
    threads = 1 if gpu else min(4, cpus or 1, rotations)
    native_table = "1" if gpu and per_rotation == 1 else "0"
    env = _md_env(engine.get("cuda_home"))
    env.update(OMP_NUM_THREADS=str(threads), OMP_DYNAMIC="FALSE", MD_NATIVE_TABLE=native_table)
    command = [engine["binary"], "-R", "receptor.pdb", "-L", "ligand.pdb",
               "-G", str(int(gpu)), "-T", str(threads), "-r", str(rotations),
               "-t", str(per_rotation), "-N", str(count), "-o", output_name]
    output.unlink(missing_ok=True)
    log.unlink(missing_ok=True)
    start = time.perf_counter()
    _md_check(command, work, log=log, env=env, timeout=None)
    seconds = time.perf_counter() - start
    if not output.is_file():
        raise RuntimeError(f"No docking output. Check {log}.")
    with output.open("rb") as stream:
        lines = sum(1 for _ in stream)
    if lines != count + 4:
        raise RuntimeError(f"Incomplete docking output. Check {log}.")
    settings = {"rotations": rotations, "per_rotation": per_rotation, "count": count,
                "output_name": output_name, "threads": threads, "MD_NATIVE_TABLE": native_table}
    return {"seconds": seconds, "command": command, "settings": settings,
            "output": str(output), "log": str(log)}
