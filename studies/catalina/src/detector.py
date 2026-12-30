"""Two-epoch fixed-track scores from coordinate-free, whitened normal products.

No array in this interface specifies a sky position. See docs/methods.md for
the definition of the products. Scores are empirical, including the statistic
with the mixture penalty. A score threshold is not a Gaussian significance.
"""
from math import erfc, exp, fsum, isfinite, log, log1p, pi, sqrt

METHODS = "KPJDW"
NEGATIVES = ("sky", "steady", "crowd", "crowdsteady")
POSITIVES = ("m5", "crowd5", "m8", "crowd8")
CASES = NEGATIVES + POSITIVES + ("reverse", "galaxy", "correlated", "corr5")
OFF_THRESHOLD = 3.5
_PROPOSALS = (0, 1, 2, 3, 4, 5, 6, 7, 8, 10, 12, 15, 20, 30, 50, 80)
_WEIGHTS = (.50,) + (.04,) * 8 + (.18,)
_SQRT_TWO = sqrt(2.0)


def _logsum(terms):
    top = max(terms)
    return top + log(fsum(exp(t - top) for t in terms))


def log_half_normal(x, scale):
    """Log of E[exp(x a - a²/2)] for a nonnegative half-normal amplitude."""
    if not isfinite(x) or not 0 < scale < float("inf"):
        raise ValueError("Non-finite score or invalid amplitude scale")
    c = scale * scale
    u = x * sqrt(c / (1.0 + c))
    # erfc underflows in the far negative tail. Use its scaled asymptotic series.
    if u < -12.0:
        term = series = 1.0
        for k in range(1, 21):
            term *= -(2*k - 1) / (u*u)
            series += term
            if abs(term) < 1e-17:
                break
        log_scaled = log(sqrt(2/pi) * series / (-u))
    else:
        log_scaled = log(erfc(-u / _SQRT_TWO)) + .5*u*u
    return log_scaled - .5*log1p(c)


def weighted_score(pieces):
    """Combine (template response, information, extra variance) for two sites."""
    if len(pieces) != 2:
        raise ValueError("Two separated stationary sky sites required")
    weighted_signal, precision, transients = [], [], []
    for response, info, extra in pieces:
        if not all(map(isfinite, (response, info, extra))) or info <= 0 or extra < 0:
            raise ValueError("Invalid normal products")
        var = info + extra
        weighted_signal.append(response * (info/var))
        precision.append(info * (info/var))
        transients.append(log_half_normal(response/sqrt(var), 12.0))
    z = fsum(weighted_signal) / sqrt(fsum(precision))
    if z <= 0:
        return 0.
    log_null = _logsum([log(.985), log(.0075)+transients[0], log(.0075)+transients[1]])
    return sqrt(max(0., z*z - 2*log_null))


def _static_evidence(inputs, amplitude):
    terms = [log(.9)]
    for prior, (v, correlation) in zip(_WEIGHTS, inputs, strict=True):
        projection = v - amplitude*correlation
        terms.append(log(.075*prior) + log_half_normal(projection, 9.))
        terms.append(log(.025*prior) + log_half_normal(projection, 100.))
    return _logsum(terms)


def sparse_score(k, p, norm_ratio, z, rho):
    """Reference J. Evaluate the finite profile including zero amplitude."""
    if len(z) != 20 or len(rho) != 20 or norm_ratio <= 0:
        raise ValueError("Expected ten stationary alternatives per site")
    sites = (tuple(zip(z[:10], rho[:10])), tuple(zip(z[10:], rho[10:])))
    zero = [_static_evidence(s, 0.) for s in sites]
    best = 0.
    for a in _PROPOSALS[1:] + (max(0., k), max(0., p*norm_ratio)):
        if a == 0:
            continue
        gain = a * (k - a/2)
        gain += fsum(_static_evidence(s, a) - base for s, base in zip(sites, zero))
        best = max(best, gain)
    return sqrt(2. * best)


def measure(info, moment, static=None):
    """Return scores and the common high-reference flag for a single trial.

    info holds template information and overlaps. moment holds data projections
    and variance terms. Supplying 20 more static projections includes J.
    """
    if not all(map(isfinite, (*info.values(), *moment.values()))):
        raise ValueError("Invalid moment or normalization")
    if any(info[key] <= 0 for key in ("K1", "K2", "D1", "D2", "P")):
        raise ValueError("Empty template support")
    def both(channel, d):
        return d[channel + "1"] + d[channel + "2"]
    scores = {q: both(q, moment)/sqrt(both(q, info)) for q in ("K", "D")}
    scores["P"] = moment["P"] / sqrt(info["P"])
    chosen = []
    flags = []
    for i in ("1", "2"):
        flags.append(moment["off"+i] >= OFF_THRESHOLD)
        template = ("D" if flags[-1] else "K") + i
        terms = [moment[name+i] for name in ("shot", "response", "registration")]
        if min(terms) < 0:
            raise ValueError("Negative variance contribution")
        chosen.append((moment[template], info[template], fsum(terms)))
    scores["W"] = weighted_score(chosen)
    if static is not None:
        if not all(map(isfinite, static)):
            raise ValueError("Invalid profile statistic")
        rho = [info["rho"+str(i)] for i in range(20)]
        ratio = sqrt(both("K", info) / info["P"])
        scores["J"] = sparse_score(scores["K"], scores["P"], ratio, static, rho)
    return scores, int(any(flags))
