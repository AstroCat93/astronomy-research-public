"""Check the tiny fixture before and after git apply in a temporary copy."""
import argparse
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import tempfile

from make_patch import generate

KIT = Path(__file__).resolve().parent
FILES = {
    "common_funcs.py": "72be4f0ee7f1e2ab2faba0bb9629fd75953b98c98e8ad90c3656caab43564898",
    "undersampled_summary.py": "bf790b026ebf56e77a92734b6f5865610d15b049d87df8f88d6c11502c396aa3",
}
FIXED = "3f0789c320632aaf751bcbec1f155030c42fbefcdb8ba0b25fb8c57d53481786"
TEST = "test_constant_sky.py"


def run(repo, isolated, phase_limit):
    with tempfile.TemporaryDirectory() as d:
        root = Path(d)
        lib = root / "Library"
        lib.mkdir()
        for name, sha in FILES.items():
            b = (repo / "Library" / name).read_bytes()
            if hashlib.sha256(b).hexdigest() != sha:
                raise ValueError(f"Wrong pinned source for {name}")
            if isolated and name == "common_funcs.py":
                line = b"from photutils.detection import find_peaks\n"
                if b.count(line) != 1:
                    raise ValueError("Expected a single unused import")
                b = b.replace(line, b"\n")
            (lib / name).write_bytes(b)
        env = dict(os.environ, PYTHONPATH=str(lib), PYTHONDONTWRITEBYTECODE="1",
                   GIT_CEILING_DIRECTORIES=str(root.parent))
        print("Skip unused photutils.detection import:", isolated, flush=True)
        old = subprocess.run([sys.executable, "-B", str(KIT / "constant_sky.py")], cwd=root,
                             env=env, capture_output=True, text=True)
        print("Stock", old.stdout.strip(), flush=True)
        if (old.returncode != 1 or "AssertionError" not in old.stderr
                or abs(float(old.stdout.split()[-1]) - 0.75) > 1.e-12):
            raise RuntimeError("Stock failure did not reproduce.\n" + old.stderr)
        patch = root / "D1.patch"
        patch.write_bytes(generate(repo))
        for check in (["--check"], []):
            subprocess.run(["git", "apply", "--whitespace=error", *check,
                            str(patch)], cwd=root, env=env, check=True)
        if hashlib.sha256((lib / "undersampled_summary.py").read_bytes()).hexdigest() != FIXED:
            raise ValueError("Unexpected patched module")
        if (root / "tests" / TEST).read_bytes() != (KIT / "constant_sky.py").read_bytes():
            raise ValueError("Test in patch differs from standalone test")
        print("Patched", end=" ", flush=True)
        subprocess.run([sys.executable, "-B", str(root / "tests" / TEST)],
                       cwd=root, env=env, check=True)
        print("PASS. Complete zero map and off-center +0.5 score.", flush=True)
        if phase_limit:
            subprocess.run([sys.executable, "-B", str(KIT / "phase_limit.py")],
                           cwd=root, env=env, check=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("checkout", type=Path)
    parser.add_argument("--isolated", action="store_true",
                        help="omit only the unused photutils.detection import on the temporary copy")
    parser.add_argument("--phase-limit", action="store_true",
                        help="also reproduce the separate counts limitation")
    args = parser.parse_args()
    run(args.checkout.resolve(), args.isolated, args.phase_limit)
