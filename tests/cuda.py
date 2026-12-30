"""Check GPU selection offline, including the driver mismatch from issue #2."""

import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from unittest import TestCase
from unittest.mock import patch


sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import engine


check = engine._md_check
builds = []


def fake_check(command, cwd, **kwargs):
    # Run the actual Python probe. Stub only the repository, build and hardware tools.
    if command[0] == sys.executable:
        return check(command, cwd, **kwargs)
    if command[0] == "git":
        if command[1] == "clone":
            Path(command[-1]).mkdir()
        elif command[1] == "checkout":
            assert command[2:] == ["--detach", engine.MD_REVISION]
        elif command[1] == "rev-parse":
            return engine.MD_REVISION
        else:
            assert command[1] == "status"
        return ""
    if command[0] == "nvidia-smi":
        return "Tesla T4, 7.5"
    if command[-1] == "--list-gpu-code":
        return "sm_75 sm_80"
    if command[0] == "make":
        builds.append(command[2])
        (cwd / "decoygen").touch(mode=0o755)
        return ""
    assert command[1:] == ["--version"]
    return f"MEGADOCK {engine.MD_VERSION}"


with TemporaryDirectory() as tmp:
    root = Path(tmp)
    (root / "lib64").mkdir()
    (root / "bin").mkdir()
    (root / "bin/nvcc").touch(mode=0o755)
    # A small stand-in for the shared CUDA runtime exercises ctypes in its child process.
    subprocess.run(["g++", "-x", "c++", "-", "-shared", "-fPIC",
                    "-o", root / "lib64/libcudart.so"], check=True, text=True, input="""
        #include <cstdlib>
        extern "C" int cudaGetDeviceCount(int *count) {
            *count = std::atoi(std::getenv("TEST_COUNT"));
            return std::atoi(std::getenv("TEST_STATUS"));
        }
    """)
    # The default runtime fails while a second toolkit can see a GPU.
    alternate = root / "cuda-12.8"
    (alternate / "lib64").mkdir(parents=True)
    (alternate / "bin").mkdir()
    (alternate / "bin/nvcc").touch(mode=0o755)
    subprocess.run(["g++", "-x", "c++", "-", "-shared", "-fPIC", "-o",
                    alternate / "lib64/libcudart.so"], check=True, text=True, input=
                   'extern "C" int cudaGetDeviceCount(int *count) { *count = 1; return 0; }')
    with patch.object(engine, "_md_check", fake_check), \
            patch.object(engine, "_md_toolkits", return_value=[root]) as candidates, \
            patch("shutil.which", return_value=str(root / "bin/nvcc")), \
            patch.dict(os.environ, CUDA_VISIBLE_DEVICES="0", TEST_STATUS="35", TEST_COUNT="0"):
        cpu = engine.setup_engine(root)
        assert cpu["device"] == "CPU" and "cudaErrorInsufficientDriver" in cpu["fallback_reason"]
        with TestCase().assertRaisesRegex(RuntimeError, "code 35"):
            engine.setup_engine(root, "GPU")
        assert builds == ["cpu"]
        candidates.return_value = [root, alternate]
        for mode in ("Auto", "GPU"):
            gpu = engine.setup_engine(root, mode)
            assert gpu["device"] == "GPU" and gpu["cuda_home"] == str(alternate)
            assert f"CUDA_HOME={alternate}" in gpu["build_command"]
            env = engine._md_env(gpu["cuda_home"])
            assert env["NVCC"] == str(alternate / "bin/nvcc")
            assert env["LD_LIBRARY_PATH"].split(":")[0] == str(alternate / "lib64")
        assert builds == ["cpu", "gpu", "gpu"]
        candidates.return_value = [root]
        os.environ["TEST_STATUS"] = "0"
        assert engine.setup_engine(root)["device"] == "CPU"
        os.environ["TEST_COUNT"] = "1"
        gpu = engine.setup_engine(root)
        assert gpu["device"] == "GPU" and gpu["sm"] == "75"
        assert engine.setup_engine(root, "CPU")["device"] == "CPU"
        assert builds == ["cpu", "gpu", "gpu", "cpu", "gpu", "cpu"]
print("PASS  CUDA driver mismatch, alternate toolkit, explicit GPU, zero devices, working GPU and explicit CPU")
