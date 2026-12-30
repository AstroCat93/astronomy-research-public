"""Finite-sample summaries and a dependency-free reproduction of the locked draws."""
from math import floor, sqrt
from .tables import TEST, require, read_table
from .detector import METHODS, POSITIVES


def wilson(successes, n):
    require(0 <= successes <= n and n>0, "Invalid binomial counts")
    z = 1.95996398454
    denom = n + z*z
    center = (successes + z*z/2) / denom
    half = z * sqrt(successes*(n-successes)/n + z*z/4) / denom
    return max(0.,center-half), min(1.,center+half)


def quantile(values, p):
    """Type 7 (linearly interpolated) quantile."""
    a = sorted(values)
    require(a and 0<=p<=1, "Invalid quantile")
    k = (len(a)-1)*p
    i = floor(k)
    return a[i] if i==len(a)-1 else a[i]+(k-i)*(a[i+1]-a[i])


def _recorded_words():
    """PCG XSL RR 128/64. Initial state from NumPy 2.3.5 default_rng(307420).

    Emit low then high 32-bit halves. This is a local arithmetic implementation
    of the published recurrence for reproducing these draws only.
    """
    state = 26608451150331724709376179698444928551
    increment = 179270989754231849799635871036664304903
    mask = (1 << 64) - 1
    while True:
        state = (state * 47026247687942121848144207491837523525 + increment) % (1 << 128)
        rotate = state >> 122
        mixed = (state >> 64) ^ (state & mask)
        x = ((mixed >> rotate) | (mixed << (64-rotate))) & mask
        yield x & 0xffffffff
        yield x >> 32


def sample_indices(words, size, n):
    """Unbiased bounded draws via multiply-high and rejection (Lemire, 2019)."""
    require(1 < size < 2**32, "Invalid block count")
    threshold = (1 << 32) % size
    filled = 0
    while filled < n:
        scaled = next(words) * size
        if (scaled & 0xffffffff) >= threshold:
            yield scaled >> 32
            filled += 1


def _bundle(words, groups, dimensions, repeats):
    totals = [[0]*dimensions for _ in range(repeats)]
    for members in groups:
        size = len(members)
        order = sample_indices(words, size, size*repeats)
        for draw in totals:
            for _ in range(size):
                entry = members[next(order)]
                for j,v in enumerate(entry):
                    draw[j] += v
    return totals


def clustered(counts):
    """Reproduce every fixed W contrast using only anonymous block sums."""
    labels = [(tag,m) for tag in POSITIVES for m in METHODS if m != "W"]
    bins = {f:[] for f in TEST}
    table = list(read_table("block_counts"))
    require(len(table)==121, "Spatial block count")
    for r in table:
        n = int(r["n"])
        require(n>0 and r["field"] in bins, "Unknown block")
        for tag in POSITIVES:
            for m in METHODS:
                require(0<=int(r[tag+"_"+m])<=n,"Invalid block count")
        bins[r["field"]].append([n]+[int(r[tag+"_W"])-int(r[tag+"_"+m]) for tag,m in labels])
    fields = []
    for f,b in bins.items():
        sums = list(map(sum,zip(*b)))
        require(sums[0]==counts[f]["n"], "Block denominator")
        for tag in POSITIVES:
            for m in METHODS:
                v = sum(int(row[tag+"_"+m]) for row in table if row["field"]==f)
                require(v==counts[f][tag][m], "Block counts and raw scores disagree")
        fields.append(sums)
    words = _recorded_words()
    repeats = 10000
    block_runs = _bundle(words,list(bins.values()),len(labels)+1,repeats)
    field_runs = _bundle(words,[fields],len(labels)+1,repeats)
    totals = list(map(sum,zip(*fields)))
    out = {}
    for j,(tag,m) in enumerate(labels,1):
        def limits(sample):
            d = [v[j]/v[0] for v in sample]
            return [quantile(d,.025),quantile(d,.975)]
        out[tag+"_W_"+m] = {
            "point":totals[j]/totals[0], "block95":limits(block_runs), "field95":limits(field_runs),
            "by_field":{f:r[j]/r[0] for f,r in zip(TEST,fields)},
            "leave_one_out":{f:(totals[j]-r[j])/(totals[0]-r[0]) for f,r in zip(TEST,fields)}}
    return out
