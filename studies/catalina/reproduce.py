#!/usr/bin/env python3
"""Reproduce the Catalina study offline. Requires Python 3.11+ only."""
import argparse
import hashlib
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT))

from src import followups, transfer
from src.tables import check_moments, load_scores, read_table, require


def check_files(base=ROOT):
    checked = set()
    for line in (base/"SHA256SUMS").read_text(encoding="ascii").splitlines():
        digest, name = line.split("  ",1)
        p = (base/name).resolve()
        require(p.is_relative_to(base.resolve()) and name not in checked, "Bad checksum path")
        require(hashlib.sha256(p.read_bytes()).hexdigest()==digest,"Changed file: "+name)
        checked.add(name)
    require("reproduce.py" in checked and "data/scores.csv" in checked, "Checksum manifest incomplete")
    return len(checked)


def verify_prefix(path):
    """Verify only an already-local file prefix. No download or sky requests."""
    name = path.name
    catalogue = {r["product"]:r for r in read_table("css_prefixes")}
    refs = {r["product"]:r for r in read_table("reference_products")}
    if name in catalogue:
        row = catalogue[name]
        n,checksum = int(row["prefix_bytes"]),row["prefix_sha256"]
    elif name in refs:
        row = refs[name]
        n,checksum = int(row["header_bytes"]),row["header_sha256"]
    else:
        raise ValueError("Use an exact public file basename with a retained prefix")
    with path.open("rb") as f:
        head = f.read(n)
    require(len(head)==n and hashlib.sha256(head).hexdigest()==checksum, "Prefix differs")
    print(f"Verified only the first {n} bytes of {name}.")


def report(results):
    print("CATALINA   /   CONTROLLED TWO-NIGHT DETECTION")
    print(f"Validated {results['checked_files']} listed files. Offline results agree with the study.")
    print("Run succeeded. Failed scientific gates below are part of the record.")
    print()
    for name,tests in results["checks"].items():
        print(f"  {name:<13} {sum(tests.values()):>2}/{len(tests):<2}   " +
              ("all met" if all(tests.values()) else
               "failed  " + ", ".join(k for k,v in tests.items() if not v)))
    print()
    p = results["transfer"]
    print("Fixed thresholds on the same clean sites")
    print(f"  {'condition':<14} {'n':>6}  {'K':>6} {'P':>6} {'J':>6} {'D':>6} {'W':>6}")
    for tag,row in p["clean"].items():
        if tag=="n":
            continue
        print(f"  {tag:<14} {p['clean']['n']:6}  " + " ".join(f"{row[m]:6}" for m in "KPJDW"))
    for tag in ("m5","crowd5","m8","crowd8"):
        c = p["paired"][tag+"_W_D"]
        lo,hi = [v*100 for v in c["block95"]]
        print(f"  {tag:<8} W minus D   {100*c['point']:+.2f} pp   95% block interval [{lo:+.2f}, {hi:+.2f}]")
    for tag,j in p["positions"].items():
        print(f"  {tag:<8} W detected {j['detected']['W']}/{j['n']}, two positions {j['two_nights']['W']}/{j['n']}")
    print("Recomputed scalar scores by method")
    for label,n in results["reconstruction"]["recomputed"].items():
        err = results["reconstruction"]["max_abs_error"][label]
        print(f"  {label}   {n:>6}  maximum absolute difference {err:.3g}")
    print("No classification changes. Negative-control counts are descriptive of these fields.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full",action="store_true",help="Run the slower sparse likelihood on every row too")
    parser.add_argument("--json",action="store_true",help="Write full tables to stdout")
    parser.add_argument("--check-files",action="store_true",help="Check listed release files only")
    parser.add_argument("--check-prefix",type=Path,help="Check a local archive file's initial bytes only")
    args = parser.parse_args()
    verified = check_files()
    if args.check_prefix is not None:
        return verify_prefix(args.check_prefix)
    if args.check_files:
        print(f"Verified {verified} files")
        return
    trials = load_scores()
    primary = transfer.evaluate(trials)
    summary = followups.audit(primary)
    summary.update(checked_files=verified, transfer=primary,
                   reconstruction=check_moments(trials,primary["cuts"],args.full))
    if args.json:
        print(json.dumps(summary,sort_keys=True,indent=2,allow_nan=False))
    else:
        report(summary)


if __name__=="__main__":
    main()
