#!/usr/bin/env python3
"""Verify the collection. Optional offline tests use subprocesses in each study."""
import argparse
from hashlib import sha256
from pathlib import Path, PurePosixPath
import os
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
STUDIES = ROOT / "studies"
MANIFESTS = {
    "catalina": "SHA256SUMS",
    "lutra": "MANIFEST.sha256",
    "picaso": "SHA256SUMS",
}


def verify(folder, manifest):
    files = set()
    for line in (folder / manifest).read_text(encoding="ascii").splitlines():
        digest, key = line.split("  ", 1)
        rel = PurePosixPath(key)
        file = folder / rel
        if (key in files or rel.is_absolute() or ".." in rel.parts
                or rel.as_posix() != key or "\\" in key or file.is_symlink()
                or not file.resolve().is_relative_to(folder.resolve())
                or not re.fullmatch("[a-f0-9]{64}", digest)):
            raise ValueError(f"Unsafe or repeated manifest entry {key}")
        if sha256(file.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Content changed in {key}")
        files.add(key)
    if manifest in files or not files:
        raise ValueError(f"Unexpected entries in {manifest}")
    return files


def verify_tree():
    files = verify(ROOT, "SHA256SUMS")
    for name, manifest in MANIFESTS.items():
        folder = STUDIES / name
        local = verify(folder, manifest)
        prefix = "studies/" + name + "/"
        entries = {s[len(prefix):] for s in files if s.startswith(prefix)}
        if local | {manifest} != entries:
            raise ValueError(f"Manifest disagreement for {name}")
        print(f"{name}: {len(local)} study checksums verified.", flush=True)
    print(f"Collection: {len(files)} listed files verified.", flush=True)


def run(name, *args, isolated=False):
    env = os.environ.copy()
    for key in ("PYTHONOPTIMIZE", "PYTHONPATH", "PYTHONHOME", "PYTHONSTARTUP"):
        env.pop(key, None)
    env.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1",
               PYTHONDONTWRITEBYTECODE="1", PYTHONNOUSERSITE="1")
    command = [sys.executable, "-B"]
    if isolated:
        command.append("-I")
    subprocess.run([*command, *args], cwd=STUDIES / name, env=env, check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay", action="store_true", help="run the offline core tests")
    parser.add_argument("--lutra-source", type=Path,
                        help="also check two permitted pinned files outside this tree")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable Python assertions.")
    verify_tree()
    if args.replay:
        run("lutra", "block_check.py", isolated=True)
        run("picaso", "audit.py")
        run("picaso", "-m", "unittest", "-v", "review.test_grey_channel")
        run("catalina", "-m", "unittest", "discover", "-s", "tests", "-v", isolated=True)
        run("catalina", "reproduce.py", "--full", isolated=True)
    if args.lutra_source is not None:
        ext = args.lutra_source.resolve()
        if ext.is_relative_to(ROOT) or not (ext / "Library").is_dir():
            parser.error("Supply an external LUTRA checkout with a Library directory.")
        run("lutra", "replay.py", str(ext), "--isolated", "--phase-limit")
    if args.replay or args.lutra_source is not None:
        print("Requested checks completed. Recorded negative results are preserved.")


if __name__ == "__main__":
    main()
