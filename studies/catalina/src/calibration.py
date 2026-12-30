"""Training-only cutoffs and a separate, retrospective operating-point comparison."""
from bisect import bisect_right
from itertools import groupby
import math

from .detector import NEGATIVES, POSITIVES, METHODS
from .tables import TRAIN, TEST, require


def options(items, limits):
    """All strict thresholds up to first violated integer limit. Keep ties intact."""
    items = sorted(items, key=lambda v: -v[0])
    if not items:
        yield math.inf, tuple(0 for _ in limits)
        return
    counts = [0] * len(limits)
    yield items[0][0], tuple(counts)
    used = 0
    for score, ties in groupby(items, key=lambda v:v[0]):
        for _, bucket in ties:
            counts[bucket] += 1
            used += 1
            if counts[bucket] > limits[bucket]:
                return
        if used < len(items):
            lower = items[used][0]
            center = .5 * (score + lower)
            if center >= score:
                center = lower
        else:
            center = math.nextafter(score, -math.inf)
        yield center, tuple(counts)


def fit(trials):
    """Optimize lexicographic recovery using only clean training records."""
    chosen, feasible = {}, {}
    groups = [(tag, f) for tag in NEGATIVES for f in TRAIN]
    sample = {tag:[s for s in trials[tag].values() if s.clean and s.field in TRAIN]
              for tag in NEGATIVES + POSITIVES}
    limits = [3*sum(s.field == f for s in sample[tag])//100 for tag,f in groups]
    for j,m in enumerate(METHODS):
        def candidates(lit):
            order = [(s.values[j], k) for k,(tag,f) in enumerate(groups)
                     for s in sample[tag] if s.field == f and s.lit == lit]
            positives = [sorted(s.values[j] for s in sample[tag] if s.lit == lit)
                         for tag in POSITIVES]
            for cut,neg in options(order, limits):
                yield cut, neg, [len(a) - bisect_right(a, cut) for a in positives]
        a, b = list(candidates(0)), list(candidates(1))
        best = None
        feasible[m] = 0
        for l,(lo,x,u) in enumerate(a):
            for h,(hi,y,v) in enumerate(b):
                if any(i+j > limit for i,j,limit in zip(x,y,limits)):
                    continue
                feasible[m] += 1
                gains = [i+j for i,j in zip(u,v)]
                rank = (min(gains[:2]), sum(gains[:2]), sum(gains[2:]), -sum(x)-sum(y), -l, -h)
                if best is None or rank > best:
                    chosen[m] = [lo,hi]
                    best = rank
        require(best is not None, "Training cuts unavailable")
    return chosen,feasible


def attainable(rows, j, cap):
    """Negative-control count pairs attainable with two off-night branches."""
    pair_choices = {}
    left,right = [list(options([(s.values[j], label) for label,group in enumerate(rows)
                                for s in group if s.lit==flag], (cap,cap))) for flag in (0,1)]
    for a,(l0,l1) in left:
        for b,(h0,h1) in right:
            pair = l0+h0, l1+h1
            if max(pair) > cap:
                break
            preference = (l0, -l1)
            if pair not in pair_choices or preference > pair_choices[pair][0]:
                pair_choices[pair] = preference, (a,b)
    return pair_choices


def descriptive_match(trials, tags):
    """Never used by fit() or the 21 tests. Matched realized control counts only."""
    def subset(tag):
        return [s for s in trials[tag].values() if s.field in TEST and s.clean]
    rows = [subset(x) for x in tags[:2]]
    n = len(rows[0])
    cap = n // 20
    maps = {m:attainable(rows,j,cap) for j,m in enumerate(METHODS)}
    out = {}
    for subset_name in (METHODS,"KW","PW","JW","DW"):
        common = set.intersection(*(set(maps[m]) for m in subset_name))
        best = max(common, key=lambda v: (min(v),sum(v),v[0]))
        cuts = {m:maps[m][best][1] for m in subset_name}
        counts = {tag:{m:sum(s.hit(m,cuts) for s in subset(tag)) for m in subset_name}
                  for tag in tags}
        for tag,expected in zip(tags[:2],best):
            require(set(counts[tag].values())=={expected}, "Incorrect common count")
        out[subset_name] = {"achievable":len(common), "negative_counts":list(best),
                            "degenerate":min(best)==0, "positive_and_control_counts":counts}
    # Single cutoff for both reference bins. Equal ceilings need not give equal counts.
    strict = {}
    for j,m in enumerate(METHODS):
        worst = max(sorted((s.values[j] for s in row),reverse=True)[cap] for row in rows)
        strict[m] = [worst,worst]
    return {"n":n,"ceiling":cap,"exact":out,"single_cut":
            {t:{m:sum(s.hit(m,strict) for s in subset(t)) for m in METHODS} for t in tags}}
