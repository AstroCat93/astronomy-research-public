"""Typed readers for the release tables. Local files only."""
import csv
from dataclasses import dataclass
from itertools import zip_longest
import json
from math import isfinite
from pathlib import Path

from .detector import CASES, METHODS, measure

HERE = Path(__file__).resolve().parents[1]
TRAIN = ("V1", "V2", "V3")
TEST = ("O1", "O2", "X1", "X2", "X3")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read_table(name):
    with (HERE / "data" / (name + ".csv")).open(encoding="utf8", newline="") as handle:
        for row in csv.DictReader(handle):
            require(None not in row and None not in row.values(), f"Broken {name} row")
            yield row


def obj(name):
    return json.loads((HERE / "data" / (name + ".json")).read_text(encoding="utf8"))


@dataclass(frozen=True)
class Score:
    field: str
    pair: int
    clean: bool
    lit: int
    values: tuple
    star: tuple

    def hit(self, method, cuts):
        return self.values[METHODS.index(method)] > cuts[method][self.lit]


def load_scores():
    trials = {label: {} for label in CASES}
    profile = {}
    for r in read_table("scores"):
        field, pair, case = r["field"], int(r["pair"]), r["condition"]
        key = (field, pair)
        require(field in TRAIN + TEST and pair > 0 and case in trials, "Unrecognized trial key")
        require(key not in trials[case], "Repeated site within a condition")
        require(r["clean"] in ("0","1") and r["lit"] in ("0","1"), "Invalid flag")
        x = tuple(float(r[m]) for m in METHODS)
        require(all(map(isfinite, x)), "Invalid score")
        star = (int(r["strength"]), float(r["distance_fwhm"]))
        require(star[0] in (18,45,90) and star[1] in (.25,.6,1.,1.45), "Unknown stress")
        row = Score(field, pair, r["clean"] == "1", int(r["lit"]), x, star)
        require(profile.setdefault(key,(row.clean,star)) == (row.clean,star), "Mismatched site")
        trials[case][key] = row
    for by_key in trials.values():
        require(by_key.keys() == profile.keys(), "Incomplete pairing")
    require(len(profile)==2262, "Unexpected number of controls")
    return trials


def key_of(record):
    return record["field"], int(record["pair"])


def number_columns(record):
    return {k:float(v) for k,v in record.items() if k not in {"field","pair","condition"}}


def check_moments(trials, cuts, full):
    """Compare independent scalar recombination to full-precision frozen scores."""
    nfo = {}
    for row in read_table("information"):
        key = key_of(row)
        require(key not in nfo, "Repeated normalization")
        nfo[key] = number_columns(row)
    expected = {(f, i, tag) for tag in CASES for f,i in trials[tag]}
    known = {r["field"]:r for r in read_table("known_scores")}
    require(set(known) == set(TEST), "Incomplete known controls")
    expected.update((f, 0, "sky") for f in known)
    require(set(nfo)==set(trials["sky"]) | {(f,0) for f in TEST}, "Normalization keys")
    largest = dict.fromkeys(METHODS,0.)
    counts = dict.fromkeys(METHODS,0)
    for left,right in zip_longest(read_table("moments"), read_table("static_scores")):
        require(left is not None and right is not None, "Truncated file")
        f,i = key_of(left)
        case = left["condition"]
        k = (f,i,case)
        require(k in expected and (*key_of(right),right["condition"])==k, "Trial order or identity")
        expected.remove(k)
        if i:
            s = trials[case][f,i]
            ref,flag = dict(zip(METHODS,s.values)),s.lit
        else:
            ref,flag = {m:float(known[f][m]) for m in METHODS},int(known[f]["lit"])
        static = [float(right["z"+str(j)]) for j in range(20)] if full or i <= 1 else None
        actual,lit = measure(nfo[f,i],number_columns(left),static)
        require(lit == flag, f"Reference bin mismatch at {k}")
        for m,u in actual.items():
            err = abs(u-ref[m])
            require(err <= 1e-7 + 1e-10*abs(ref[m]), f"{m} reconstruction failed at {k}")
            require((u>cuts[m][lit]) == (ref[m]>cuts[m][lit]), f"{m} decision changed at {k}")
            largest[m] = max(largest[m],err)
            counts[m] += 1
    require(not expected, "Missing projection records")
    return {"recomputed":counts, "max_abs_error":largest, "disagreements":0}
