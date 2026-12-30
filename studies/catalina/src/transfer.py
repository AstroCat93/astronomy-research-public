"""Training, held transfer, fixed-cut comparisons and separate sensitivity checks."""
from collections import Counter
from .tables import TRAIN, TEST, read_table, obj, require, key_of
from .detector import CASES, METHODS, NEGATIVES, POSITIVES
from .statistics import clustered, wilson, quantile
from .calibration import fit, descriptive_match


def count_panel(trials, keys, cuts):
    return {"n":len(keys), **{
        tag:{m:sum(trials[tag][k].hit(m,cuts) for k in keys) for m in METHODS}
        for tag in CASES}}


def positions(trials, cuts):
    raw = list(read_table("position_checks"))
    require(len(raw)==480, "Astrometric subset size")
    result = {}
    for tag in ("m5", "crowd5"):
        rows = [r for r in raw if r["condition"]==tag]
        require(len(set(map(key_of,rows)))==len(rows)==240, "Astrometry count mismatch")
        require(Counter(r["field"] for r in rows)=={f:48 for f in TEST}, "Astrometric split")
        detected = Counter()
        located = Counter()
        reasons = Counter()
        radii = []
        for r in rows:
            s = trials[tag][key_of(r)]
            require(s.clean,"Unplanned astrometric record")
            valid = True
            for i in "12":
                why,value = r["fit_"+i],r["radius_"+i]
                reasons[why] += 1
                if why == "ok":
                    radii.append(float(value))
                    valid &= 0<=float(value)<=1.5
                else:
                    require(not value and why in ("boundary","negative_flux","solver","support"),
                            "Unclassified fit")
                    valid = False
            for m in METHODS:
                detected[m] += s.hit(m,cuts)
                located[m] += s.hit(m,cuts) and valid
        result[tag] = {"n":len(rows),"detected":dict(detected),"two_nights":dict(located),
                       "fit_outcomes":dict(reasons),"p95_interior_arcsec":quantile(radii,.95)}
    return result


def known_checks(cuts):
    rows = list(read_table("known_controls"))
    scores = {r["field"]:r for r in read_table("known_scores")}
    require(sorted(r["field"] for r in rows)==list(TEST),"Known validation fields")
    accepted = {}
    for r in rows:
        field = r["field"]
        require(r["W"] == scores[field]["W"] and r["lit"] == scores[field]["lit"],
                "Inconsistent control score")
        passed = float(r["W"]) > cuts["W"][int(r["lit"])]
        passed &= min(float(r["first_K"]),float(r["second_K"]))>=4
        passed &= all(int(r["ok_"+i]) and 0<=float(r["radius_"+i])<=1.5 for i in "12")
        accepted[field] = passed
    return accepted


def decide(fields, clean, all_sky, paired, known):
    """Original transfer gate. Cases beyond the first eight are diagnostics."""
    good_fields = {f for f,v in known.items() if v}
    out = {
        "support":clean["n"]>=600 and len(fields)>=3 and {f[0] for f in fields}=={"X","O"},
        "known":len(good_fields)>=3 and {f[0] for f in good_fields}=={"X","O"}}
    def rates(tag):
        return [a[tag]["W"]/a["n"] for a in fields.values()]
    n = clean["n"]
    for tag in NEGATIVES:
        a = clean[tag]["W"]
        out[tag+"_pooled"] = a/n<=.05 and wilson(a,n)[1]<=.075
        out[tag+"_each"] = max(rates(tag))<=.08
    for tag in ("sky","steady"):
        out[tag+"_all_sky"] = all_sky[tag]["W"]/all_sky["n"]<=.05
    for tag,limit in zip(POSITIVES,(.70,.60,.90,.90)):
        out[tag+"_pooled"] = clean[tag]["W"]/n>=limit
    for tag in POSITIVES[:2]:
        out[tag+"_each"] = min(rates(tag))>=.50
    out["clean_noninferior"] = paired["m5_W_J"]["block95"][0] > -.05
    out["bright_superior"] = paired["crowd5_W_J"]["block95"][0] > 0.
    out["bright_fields"] = sum(v>0 for v in paired["crowd5_W_J"]["by_field"].values())>=3
    return out


def evaluate(trials):
    cuts, feasible = fit(trials)
    require(cuts == obj("frozen_cuts"), "Training cutoffs do not reproduce")
    keys = list(trials["sky"])
    field_counts,sets = {},{}
    for row in read_table("splits"):
        if row["study"]!="transfer":
            continue
        field = row["field"]
        subset = [k for k in keys if k[0]==field]
        clean_keys = [k for k in subset if trials["sky"][k].clean]
        require(len(subset)==int(row["supported"]) and len(clean_keys)==int(row["clean"]),
                "Transfer support disagrees")
        sets[field] = clean_keys
        field_counts[field] = count_panel(trials, clean_keys, cuts)
    require(set(field_counts) == set(TRAIN+TEST),"Incomplete roster")
    for f in TRAIN:
        a = field_counts[f]
        require(all(a[t][m] <= 3*a["n"]//100 for t in NEGATIVES for m in METHODS),
                "Training cap breached")
    fields = {f:field_counts[f] for f in TEST}
    base = [k for f in TEST for k in sets[f]]
    full = [k for k in keys if k[0] in TEST]
    occupied = [k for k in full if not trials["sky"][k].clean]
    clean = count_panel(trials,base,cuts)
    all_sky = count_panel(trials,full,cuts)
    neighbors = count_panel(trials,occupied,cuts)
    known = known_checks(cuts)
    paired = clustered(fields)
    for label,entry in paired.items():
        tag,_,m = label.split("_")
        a = trials[tag]
        wins = sum(a[k].hit("W",cuts) and not a[k].hit(m,cuts) for k in base)
        losses = sum(a[k].hit(m,cuts) and not a[k].hit("W",cuts) for k in base)
        require(wins-losses==clean[tag]["W"]-clean[tag][m], "Paired comparison")
        entry.update(wins=wins,losses=losses)
    checks = decide(fields,clean,all_sky,paired,known)
    # All analyses below are outside the decision rule.
    exact = {key:descriptive_match(trials,tags) for key,tags in (
        ("clean",("sky","steady","m5","m8")),
        ("with_neighbor",("crowd","crowdsteady","crowd5","crowd8")))}
    star_cells = {}
    for star in sorted({trials["sky"][k].star for k in base}):
        batch = [k for k in base if trials["sky"][k].star==star]
        star_cells[f"{star[0]} at {star[1]} FWHM"] = count_panel(trials,batch,cuts)
    emission = trials["galaxy"]
    states = {}
    for flag in (0,1):
        b = [emission[k] for k in base if emission[k].lit==flag]
        states[str(flag)] = {"n":len(b),"W":sum(s.hit("W",cuts) for s in b)}
    return dict(checks=checks,cuts=cuts,feasible=feasible,fields=field_counts,clean=clean,
                all=all_sky,natural=neighbors,known=known,paired=paired,positions=positions(trials,cuts),
                retrospective=exact,brightness_cells=star_cells,extension_screen=states)
