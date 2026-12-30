"""Check closed experiments from reduced counts and archived calibration summaries.

These checks intentionally start later in the processing chain than transfer.
They do not generate new local maxima, perform astrometry or resample sky data.
"""
from collections import Counter
from datetime import datetime
from math import isclose
import re

from .statistics import quantile, wilson
from .tables import TRAIN, TEST, read_table, obj, require


def inventory():
    """Audit public IDs, disjoint control allocations and fingerprint scope."""
    products = list(read_table("products"))
    ids = {r["lid"]: r for r in products}
    require(len(products)==len(ids)==184, "Duplicate or missing parent identifiers")
    dates = {}
    for r in products:
        match = re.fullmatch(r"urn:nasa:pds:gbo\.ast\.catalina\.survey:data_calibrated:"
                             r"g96_(\d{8})_[a-z0-9_]+\.arch", r["lid"])
        require(match,"Unexpected archive product type")
        day = datetime.strptime(match.group(1),"%Y%m%d").date().isoformat()
        dates.setdefault(r["field"],Counter())[day] += 1
        has = bool(re.fullmatch("[0-9a-f]{64}",r["crop_sha256"]))
        require(has == (r["status"] not in {"edge","unavailable"}),"Fingerprint disposition")
    require(len(dates)==23 and all(sum(d.values())==8 for d in dates.values()), "Broken pair")
    splits = list(read_table("splits"))
    primary = [r for r in splits if r["study"]=="transfer"]
    require({r["field"] for r in primary} == set(TRAIN+TEST),"Wrong primary allocation")
    seen = set()
    for r in splits:
        field = r["field"]
        require((r["split"]=="training") == (field in TRAIN), "Incorrect role")
        require(dates[field] == {r["night_1"]:4, r["night_2"]:4}, "Mismatch with public date")
        require(int(r["supported"])==int(r["clean"])+int(r["flagged"])<=int(r["geometric"]),
                "Broken support count")
        if field not in TRAIN:
            require(field not in seen,"Duplicate held allocation")
            seen.add(field)
    held = [r for r in primary if r["split"]=="held"]
    require(len({r["object"] for r in held})==2 and
            len({r[k] for r in held for k in ("night_1","night_2")})==10, "Held bodies or dates")
    header_rows = list(read_table("css_prefixes"))
    parents = {r["lid"].rsplit(":",1)[-1]+".fz":r["field"] for r in products}
    require(len({r["product"] for r in header_rows})==len(header_rows)==148, "Header inventory")
    for r in header_rows:
        require(parents[r["product"].lower()]==r["field"],"Unmatched parent")
        require(int(r["fits_header_bytes"])<=int(r["prefix_bytes"]), "Prefix length")
    ps1 = list(read_table("reference_products"))
    require(len(ps1)==6 and Counter(r["stack_id"] for r in ps1)=={"4558206":3,"4485419":3},
            "Reference products")
    return {"unique_products":len(ids), "status":dict(Counter(r["status"] for r in products)),
            "primary_products":8*len(primary),"held_products":8*len(held),
            "public_prefixes":len(header_rows),"reference_products":len(ps1)}


def sparse(inputs):
    rows = {(r["mode"],r["case"]):r for r in read_table("sparse")
            if r["method"]=="J" and r["split"]=="held"}
    n = int(rows["prospective","blank"]["n"])
    tags = inputs["eligible"]
    checks = {"sample":len(tags)>=2 and n>=250 and any(t.startswith("U") for t in tags),
              "known":len(inputs["known_pass"])>=2}
    for tag in ("blank","stationary"):
        hits = int(rows["prospective",tag]["positive"])
        checks[tag] = hits/n<=.05 and wilson(hits,n)[1]<=.08
    checks["lower"] = all(v["interval"][0]>0 for v in inputs["paired"].values())
    checks["repeat"] = all(v["fields_up"]>=2 for v in inputs["paired"].values())
    return checks


def panel(name, labels, methods, fields, hit, assigned):
    """Index count table and check additivity, including all abstentions."""
    lookup = {}
    for r in read_table(name):
        key = tuple(r[x] for x in labels)
        require(key not in lookup, "Repeated aggregate")
        require(key[2] in methods, "Unlisted detector")
        require(0<=int(r[hit])<=int(r["sites"]), "Invalid count")
        lookup[key] = r
    for (sample,tag,m),r in lookup.items():
        if sample not in ("clean","all"):
            continue
        strata = fields if sample=="clean" else ("clean","natural")
        for key in ["sites",hit,*assigned]:
            if not r[key]:
                continue
            require(int(r[key])==sum(int(lookup[f,tag,m][key]) for f in strata),
                    f"Non-additive {name} {sample} {tag} {m} {key}")
    return lookup


def galaxy(x):
    bodies = x["known"]
    tab = panel("galaxy",("sample","condition","method"),"KDWG",bodies,"hit",
                ("fits","joint","covered","assessed"))
    def row(case, sample="clean",method="G"):
        return tab[sample,case,method]
    def rate(case, sample="clean",key="hit"):
        r = row(case,sample)
        return int(r[key])/int(r["sites"])
    n = int(row("sky")["sites"])
    occupied = int(row("sky","natural")["sites"])
    checks = {"counts": n>=500 and occupied>=20 and len(bodies)>=3 and
              any(r["V"]>19.5 for r in bodies.values()),
              "known":all(r["support"] and r["trigger"] and min(r["night_K"])>=4
                          and all(r["raw_ok"]) and max(r["free_radius"])<=1.5
                          for r in bodies.values())}
    for case in ("sky","point","star","galaxy"):
        checks[case+"_pool"] = rate(case)<=.05 and wilson(int(row(case)["hit"]),n)[1]<=.075
        checks[case+"_fields"] = max(rate(case,f) for f in bodies)<=.10
    checks["all_sky"] = rate("sky","all")<=.05
    checks["natural"] = occupied>0 and rate("sky","natural")<=.10
    for tag in ("reverse","corr"):
        checks[tag] = rate(tag)<=.08
    for context in ("plain","star","galaxy"):
        for level,det,loc in (("8",.65,.50),("14",.90,.85)):
            tag = context + level
            checks[tag+"_detect"] = rate(tag)>=det
            checks[tag+"_both"] = rate(tag,key="joint")>=loc
    checks["extended"] = int(row("galaxy")["hit"])<int(row("galaxy",method="W")["hit"])
    checks["galaxy_gain"] = x["fixed_intervals"]["galaxy8_joint_G_W"][0]>0
    checks["plain_guard"] = x["fixed_intervals"]["plain8_joint_G_W"][0]>-.05
    checks["occupied_both"] = occupied>0 and rate("plain8","natural","joint")>=.4
    a = row("draw")
    eligible = int(a["assessed"])
    checks["calibration"] = x["calibration"]["sufficient"] and eligible>=100
    checks["coverage"] = eligible>0 and .85<=int(a["covered"])/eligible<=.96
    checks["precision"] = x["median_axis"]<=2.5
    return checks


def noise(x):
    bodies = x["known"]
    cols = ("fits","both","joint_k","joint_n","first_k","first_n","second_k","second_n")
    tab = panel("noise",("group","test","method"),"WCN",bodies,"triggers",cols)
    def row(tag, sample="clean"):
        return tab[sample,tag,"N"]
    def rate(tag,sample="clean",key="triggers"):
        r = row(tag,sample)
        return int(r[key])/int(r["sites"])
    n = int(row("sky")["sites"])
    natural = int(row("sky","natural")["sites"])
    checks = {"support":len(bodies)>=3 and n>=700 and natural>=20 and
              any(r["V"]>19.5 for r in bodies.values()),
              "qualification":all(r["valid"] for r in bodies.values()),
              "known":all(r["support"] and min(r["K"])>=4 and all(r["raw_ok"])
                          and max(r["raw_radius"])<=1.5 and r["trigger"] and r["fitted"]
                          and max(r["radius"])<=1.5 for r in bodies.values()),
              "known_regions":all(all(r["regions"]) for r in bodies.values()),
              "union":rate("union")<=.08 and wilson(int(row("union")["triggers"]),n)[1]<=.10,
              "worst_field":max(rate("union",f) for f in bodies)<=.12}
    for tag in ("sky","point","star","galaxy","wing","reverse","corr","texture"):
        checks["single_"+tag] = rate(tag)<=.05
    checks["natural_sky"] = natural>0 and rate("sky","natural")<=.10
    checks["natural8"] = natural>0 and rate("plain8","natural","both")>=.35
    for scene in ("plain","star","galaxy","wing","corr"):
        for level,goal in (("8",.45),("14",.80)):
            tag = scene+level
            checks["both_"+tag] = rate(tag,key="both")>=goal
    controls = {r["method"]:r for r in read_table("noise_matched") if r["label"]=="union"}
    checks["matched"] = all(r["budget"]==r["achieved"]==r["union"] for r in controls.values())
    hard = [sum(int(controls[m][c+"8_pairs"]) for c in ("galaxy","wing","corr")) for m in "WCN"]
    stats = [a/(3*n) for a in hard] + [int(controls[m]["plain8_pairs"])/n for m in "WCN"]
    stats += [stats[2]-stats[0],stats[2]-stats[1],stats[5]-stats[3],stats[5]-stats[4]]
    require(all(isclose(a,b,abs_tol=1e-12) for a,b in zip(stats,x["matched"]["primary"],strict=True)),
            "Matched sensitivity mismatch")
    checks["superior_W"] = x["matched"]["ci"][0][6]>0
    checks["superior_C"] = x["matched"]["ci"][0][7]>0
    checks["plain_W"] = stats[8]>=-.05
    checks["plain_C"] = stats[9]>=-.05
    def coverage(tag,minimum,low,high):
        r = row(tag)
        return all(int(r[k+"_n"])>=minimum and low<=int(r[k+"_k"])/int(r[k+"_n"])<=high
                   for k in ("joint","first","second"))
    checks["interval_support"] = int(row("draw")["joint_n"])>=150
    checks["interval_cover"] = coverage("draw",1,.85,.96)
    checks["interval_extent"] = float(row("draw")["median_axis"])<=2.5
    for scene in ("galaxy","wing","corr"):
        for level in ("5","8"):
            checks["interval_"+scene+level] = coverage(scene+level,30,.8,1.)
    return checks


def reference(x):
    records = list(read_table("reference_stars"))
    controls = {r["control"] for r in records}
    require(len(records)==2*len(controls),"Unpaired reference control")
    checks = {"all_css_frames_valid":all(x["css_valid"]),
              "transfer_n":x["min_fit_check"]>=10,
              "common_control_n":len(controls)>=10,
              "coverage":x["template_sites"]>=100,
              "sharp":all(a>max(b,c) for a,b,c in x["reference_widths"]),
              "reference_rms":max(x["reference_rms"])<=.5}
    summary = {}
    for night in ("1","2"):
        seen = [r for r in records if r["night"]==night]
        require({r["control"] for r in seen}==controls, "Star membership")
        key = "night"+night+"_"
        def percentile(col,p):
            return quantile([float(r[col]) for r in seen],p)
        for prefix,col,m,q in [("rad","radial",.20,.45),("frac","abs_fraction",.08,.20)]:
            checks[key+prefix+"_median"] = percentile(col,.50)<=m
            checks[key+prefix+"_p90"] = percentile(col,.90)<=q
        repeats = {r["control"] for r in seen if int(r["above5"])>=2}
        checks[key+"positive"] = len(repeats)/len(seen)<=.10
        summary[night] = repeats
    return checks,{"stars":len(controls),"repeated":[len(x) for x in summary.values()],
                   "same_stars":len(summary["1"] & summary["2"])}


def audit(primary):
    data = obj("followup_inputs")
    last, reference_counts = reference(data["reference"])
    all_checks = {"sparse":sparse(data["sparse"]), "transfer":primary["checks"],
                  "galaxy":galaxy(data["galaxy"]), "noise":noise(data["noise"]), "reference":last}
    frozen = obj("recorded_checks")
    require({k:len(d) for k,d in all_checks.items()}==
            {"sparse":6,"transfer":21,"galaxy":33,"noise":40,"reference":16}, "Decision inventory")
    require(all_checks==frozen,"Recalculated decisions differ from the historical disposition")
    return {"checks":all_checks, "reference_counts":reference_counts, "inventory":inventory()}
