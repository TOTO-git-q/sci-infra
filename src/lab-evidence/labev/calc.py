"""Exact arithmetic and summary-statistic helpers, evaluated safely over recorded values.

An expression may name recorded values directly (`n_female / n_total * 100`, `or_main.lo`); names that are not
valid identifiers go through v("name"). Functions return plain numbers or an Est (estimate with interval/p).
"""
from __future__ import annotations

import ast
import difflib
import math
import operator
from dataclasses import dataclass, field
from statistics import NormalDist


@dataclass
class Est:
    est: float
    lo: float | None = None
    hi: float | None = None
    p: float | None = None
    n: float | None = None
    extra: dict = field(default_factory=dict)

    def __float__(self):
        return float(self.est)

    def __getattr__(self, name):  # extras as attributes (i2, tau2, q_p, ...)
        extra = self.__dict__.get("extra") or {}
        if name in extra:
            return extra[name]
        raise AttributeError(name)


class CalcError(ValueError):
    pass


# ---- distributions (pure Python; checked against scipy in tests/smoke_stats.py) -------------------------------
_NORM = NormalDist()
_TINY = 1e-300


def _betacf(a: float, b: float, x: float) -> float:
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c, d = 1.0, 1.0 - qab * x / qap
    d = 1.0 / (d if abs(d) > _TINY else _TINY)
    h = d
    for m in range(1, 400):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        c = 1.0 + aa / c
        d = 1.0 / (d if abs(d) > _TINY else _TINY)
        c = c if abs(c) > _TINY else _TINY
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        c = 1.0 + aa / c
        d = 1.0 / (d if abs(d) > _TINY else _TINY)
        c = c if abs(c) > _TINY else _TINY
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < 3e-16:
            break
    return h


def betainc(a: float, b: float, x: float) -> float:
    """Regularised incomplete beta function I_x(a, b)."""
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    front = math.exp(math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b) + a * math.log(x) + b * math.log1p(-x))
    if x < (a + 1.0) / (a + b + 2.0):
        return front * _betacf(a, b, x) / a
    return 1.0 - front * _betacf(b, a, 1.0 - x) / b


def gammaincc(a: float, x: float) -> float:
    """Regularised upper incomplete gamma function Q(a, x)."""
    if x <= 0.0:
        return 1.0
    front = math.exp(-x + a * math.log(x) - math.lgamma(a))
    if x < a + 1.0:
        ap, term = a, 1.0 / a
        total = term
        for _ in range(2000):
            ap += 1.0
            term *= x / ap
            total += term
            if abs(term) < abs(total) * 3e-16:
                break
        return max(0.0, 1.0 - total * front)
    b = x + 1.0 - a
    c, d = 1.0 / _TINY, 1.0 / b
    h = d
    for i in range(1, 2000):
        an = -i * (i - a)
        b += 2.0
        d = an * d + b
        c = b + an / c
        d = 1.0 / (d if abs(d) > _TINY else _TINY)
        c = c if abs(c) > _TINY else _TINY
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < 3e-16:
            break
    return front * h


def _t_sf(t: float, df: float) -> float:
    """Upper tail of Student's t for t >= 0."""
    return 0.5 * betainc(df / 2.0, 0.5, df / (df + t * t))


def _t_ppf(q: float, df: float) -> float:
    """Quantile of Student's t for q in (0.5, 1): the t with upper tail 1-q."""
    target = 1.0 - q
    lo, hi = 0.0, 1.0
    while _t_sf(hi, df) > target and hi < 1e12:
        hi *= 2.0
    for _ in range(200):
        mid = (lo + hi) / 2.0
        if _t_sf(mid, df) > target:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2.0


def _fisher_2x2(a: int, b: int, c: int, d: int) -> float:
    """Two-sided Fisher exact P (sum of tables no more likely than the observed one)."""
    r1, r2, c1, n = a + b, c + d, a + c, a + b + c + d
    denom = math.comb(n, c1)

    def prob(x):
        return math.comb(r1, x) * math.comb(r2, c1 - x) / denom

    p_obs = prob(a)
    lo, hi = max(0, c1 - r2), min(r1, c1)
    return min(1.0, sum(pr for x in range(lo, hi + 1) if (pr := prob(x)) <= p_obs * (1 + 1e-7)))


def _num(x) -> float:
    if isinstance(x, Est):
        return float(x.est)
    if isinstance(x, bool):
        return float(x)
    if isinstance(x, (int, float)):
        return x
    raise CalcError(f"expected a number, got {type(x).__name__}")


def _zcrit(level: float = 0.95) -> float:
    return _NORM.inv_cdf(1 - (1 - level) / 2)


# ---- distributions ---------------------------------------------------------
def p_z(z, two_sided=True):
    """P-value for a z statistic."""
    p = 0.5 * math.erfc(abs(_num(z)) / math.sqrt(2.0))
    return 2 * p if two_sided else p


def p_t(t, df, two_sided=True):
    """P-value for a t statistic with df degrees of freedom."""
    df = _num(df)
    if df <= 0:
        raise CalcError("df must be positive")
    p = _t_sf(abs(_num(t)), df)
    return 2 * p if two_sided else p


def p_chi2(x, df=1):
    """P-value for a chi-square statistic."""
    return gammaincc(_num(df) / 2.0, _num(x) / 2.0)


def p_f(f, df1, df2):
    """P-value for an F statistic."""
    f, d1, d2 = _num(f), _num(df1), _num(df2)
    return 1.0 if f <= 0 else betainc(d2 / 2.0, d1 / 2.0, d2 / (d2 + d1 * f))


def p_r(r, n):
    """Two-sided P-value for a Pearson correlation r with n observations."""
    r, n = _num(r), _num(n)
    t = r * math.sqrt((n - 2) / max(1e-300, 1 - r * r))
    return p_t(t, n - 2)


def z_p(p, two_sided=True):
    """z statistic for a P-value."""
    p = _num(p) / 2 if two_sided else _num(p)
    if not 0 < p < 1:
        raise CalcError("p must be between 0 and 1")
    return -_NORM.inv_cdf(p)


# ---- intervals <-> se <-> p ------------------------------------------------
def _is_ratio(est, lo, hi, ratio):
    if ratio is not None:
        return bool(ratio)
    if lo is None or hi is None or min(est, lo, hi) <= 0:
        return False
    return abs(math.log(est) - (math.log(lo) + math.log(hi)) / 2) < abs(est - (lo + hi) / 2) / max(est, 1e-300)


def se_from_ci(lo, hi, ratio=False, level=0.95):
    """Standard error implied by a confidence interval (log scale when ratio=True)."""
    lo, hi = _num(lo), _num(hi)
    return ((math.log(hi) - math.log(lo)) if ratio else (hi - lo)) / (2 * _zcrit(level))


def p_from_ci(est, lo=None, hi=None, ratio=None, level=0.95):
    """Two-sided P-value implied by an estimate and its CI (null = 1 for ratios, 0 otherwise)."""
    if isinstance(est, Est) and lo is None:
        est, lo, hi = est.est, est.lo, est.hi
    est, lo, hi = _num(est), _num(lo), _num(hi)
    r = _is_ratio(est, lo, hi, ratio)
    se = se_from_ci(lo, hi, r, level)
    if se <= 0:
        raise CalcError("interval has zero width")
    return p_z((math.log(est) if r else est) / se)


def ci_from_se(est, se, ratio=False, level=0.95):
    """Confidence interval from an estimate and its standard error (se on the log scale when ratio=True)."""
    est, se, z = _num(est), _num(se), _zcrit(level)
    if ratio:
        return Est(est, math.exp(math.log(est) - z * se), math.exp(math.log(est) + z * se), p_z(math.log(est) / se))
    return Est(est, est - z * se, est + z * se, p_z(est / se) if se > 0 else None)


def ci_from_p(est, p, ratio=False, level=0.95):
    """Confidence interval implied by an estimate and its two-sided P-value."""
    est, p = _num(est), _num(p)
    z = z_p(p)
    if z == 0:
        raise CalcError("p = 1 gives no interval")
    se = abs((math.log(est) if ratio else est) / z)
    out = ci_from_se(est, se, ratio, level)
    out.p = p
    return out


def ci_prop(k, n, level=0.95):
    """Wilson confidence interval for a proportion k/n (returned as a proportion, 0-1)."""
    k, n, z = _num(k), _num(n), _zcrit(level)
    if n <= 0:
        raise CalcError("n must be positive")
    ph = k / n
    den = 1 + z * z / n
    mid = (ph + z * z / (2 * n)) / den
    half = z * math.sqrt(ph * (1 - ph) / n + z * z / (4 * n * n)) / den
    return Est(ph, max(0.0, mid - half), min(1.0, mid + half), n=n)


def ci_mean(mean, sd, n, level=0.95):
    """t-based confidence interval for a mean."""
    mean, sd, n = _num(mean), _num(sd), _num(n)
    tcrit = _t_ppf(1 - (1 - level) / 2, n - 1)
    half = tcrit * sd / math.sqrt(n)
    return Est(mean, mean - half, mean + half, n=n)


# ---- 2x2 tables: a,b = exposed (event, no event); c,d = unexposed -----------
def _cc(a, b, c, d):
    a, b, c, d = (_num(x) for x in (a, b, c, d))
    if min(a, b, c, d) < 0:
        raise CalcError("cell counts must be non-negative")
    return (a + .5, b + .5, c + .5, d + .5) if min(a, b, c, d) == 0 else (a, b, c, d)


def _p_2x2(a, b, c, d):
    a, b, c, d = (_num(x) for x in (a, b, c, d))
    n = a + b + c + d
    margins = (a + b) * (c + d) * (a + c) * (b + d)
    if n <= 0 or margins <= 0:
        raise CalcError("a 2x2 table needs non-empty rows and columns")
    exp_min = min((a + b) * (a + c), (a + b) * (b + d), (c + d) * (a + c), (c + d) * (b + d)) / n
    if exp_min < 5 and all(float(x).is_integer() for x in (a, b, c, d)):
        return _fisher_2x2(int(a), int(b), int(c), int(d))
    return gammaincc(0.5, n * (a * d - b * c) ** 2 / margins / 2.0)


def or_2x2(a, b, c, d, level=0.95):
    """Odds ratio with Woolf CI from a 2x2 table (a,b exposed event/no event; c,d unexposed)."""
    p = _p_2x2(a, b, c, d)
    a2, b2, c2, d2 = _cc(a, b, c, d)
    est = (a2 * d2) / (b2 * c2)
    se = math.sqrt(1 / a2 + 1 / b2 + 1 / c2 + 1 / d2)
    z = _zcrit(level)
    return Est(est, math.exp(math.log(est) - z * se), math.exp(math.log(est) + z * se), p, sum(map(_num, (a, b, c, d))))


def rr_2x2(a, b, c, d, level=0.95):
    """Risk ratio with CI from a 2x2 table."""
    p = _p_2x2(a, b, c, d)
    a2, b2, c2, d2 = _cc(a, b, c, d)
    est = (a2 / (a2 + b2)) / (c2 / (c2 + d2))
    se = math.sqrt(1 / a2 - 1 / (a2 + b2) + 1 / c2 - 1 / (c2 + d2))
    z = _zcrit(level)
    return Est(est, math.exp(math.log(est) - z * se), math.exp(math.log(est) + z * se), p, sum(map(_num, (a, b, c, d))))


def rd_2x2(a, b, c, d, level=0.95):
    """Risk difference with CI from a 2x2 table."""
    a, b, c, d = (_num(x) for x in (a, b, c, d))
    p1, p0 = a / (a + b), c / (c + d)
    se = math.sqrt(p1 * (1 - p1) / (a + b) + p0 * (1 - p0) / (c + d))
    z = _zcrit(level)
    return Est(p1 - p0, p1 - p0 - z * se, p1 - p0 + z * se, _p_2x2(a, b, c, d), a + b + c + d)


def chi2_2x2(a, b, c, d):
    """Chi-square test P-value for a 2x2 table (Fisher exact when an expected count is below 5)."""
    return _p_2x2(a, b, c, d)


def nnt(rd):
    """Number needed to treat from a risk difference."""
    rd = _num(rd)
    if rd == 0:
        raise CalcError("risk difference is 0")
    return 1 / abs(rd)


# ---- continuous outcomes -----------------------------------------------------
def md(m1, sd1, n1, m2, sd2, n2, level=0.95):
    """Mean difference (group 1 - group 2) with Welch CI and P."""
    m1, sd1, n1, m2, sd2, n2 = (_num(x) for x in (m1, sd1, n1, m2, sd2, n2))
    v1, v2 = sd1 ** 2 / n1, sd2 ** 2 / n2
    se = math.sqrt(v1 + v2)
    df = (v1 + v2) ** 2 / (v1 ** 2 / (n1 - 1) + v2 ** 2 / (n2 - 1))
    tcrit = _t_ppf(1 - (1 - level) / 2, df)
    diff = m1 - m2
    return Est(diff, diff - tcrit * se, diff + tcrit * se, p_t(diff / se, df), n1 + n2, {"df": df, "t": diff / se})


def smd(m1, sd1, n1, m2, sd2, n2, level=0.95):
    """Standardised mean difference (Hedges g) with CI."""
    m1, sd1, n1, m2, sd2, n2 = (_num(x) for x in (m1, sd1, n1, m2, sd2, n2))
    sp = math.sqrt(((n1 - 1) * sd1 ** 2 + (n2 - 1) * sd2 ** 2) / (n1 + n2 - 2))
    d = (m1 - m2) / sp
    j = 1 - 3 / (4 * (n1 + n2) - 9)
    g = j * d
    se = math.sqrt((n1 + n2) / (n1 * n2) + g * g / (2 * (n1 + n2)))
    z = _zcrit(level)
    return Est(g, g - z * se, g + z * se, p_z(g / se), n1 + n2, {"d": d})


def or_to_d(or_):
    """Convert an odds ratio to Cohen's d (logit method)."""
    return math.log(_num(or_)) * math.sqrt(3) / math.pi


def d_to_or(d):
    """Convert Cohen's d to an odds ratio (logit method)."""
    return math.exp(_num(d) * math.pi / math.sqrt(3))


def evalue(rr, lo=None, hi=None):
    """E-value for unmeasured confounding (for the estimate, and for the CI limit nearer the null if given)."""
    def one(x):
        x = _num(x)
        x = 1 / x if x < 1 else x
        return x + math.sqrt(x * (x - 1))

    if isinstance(rr, Est) and lo is None:
        rr, lo, hi = rr.est, rr.lo, rr.hi
    est = _num(rr)
    out = Est(one(est))
    if lo is not None and hi is not None:
        near = _num(lo) if est >= 1 else _num(hi)
        out.extra["ci_limit"] = 1.0 if (est >= 1 and near <= 1) or (est < 1 and near >= 1) else one(near)
    return out


# ---- meta-analysis -----------------------------------------------------------
def pool(items, method="random", ratio=None, level=0.95):
    """Inverse-variance pooling of [est, lo, hi] triples (or recorded values). DerSimonian-Laird when random."""
    rows = []
    for it in items:
        if isinstance(it, Est):
            rows.append((it.est, it.lo, it.hi))
        elif isinstance(it, (list, tuple)) and len(it) == 3:
            rows.append(tuple(_num(x) for x in it))
        else:
            raise CalcError("pool() needs [est, lo, hi] triples or values that carry an interval")
    if len(rows) < 2:
        raise CalcError("pool() needs at least two estimates")
    if any(r[1] is None or r[2] is None for r in rows):
        raise CalcError("every pooled estimate needs an interval")
    is_ratio = all(_is_ratio(e, l, h, ratio) for e, l, h in rows) if ratio is None else bool(ratio)
    y = [math.log(e) if is_ratio else e for e, _, _ in rows]
    se = [se_from_ci(l, h, is_ratio, level) for _, l, h in rows]
    w = [1 / (s * s) for s in se]
    fixed = sum(wi * yi for wi, yi in zip(w, y)) / sum(w)
    q = sum(wi * (yi - fixed) ** 2 for wi, yi in zip(w, y))
    k = len(rows)
    c = sum(w) - sum(wi * wi for wi in w) / sum(w)
    tau2 = max(0.0, (q - (k - 1)) / c) if c > 0 else 0.0
    if method.lower().startswith("f"):
        tau2_used, est = 0.0, fixed
        var = 1 / sum(w)
    else:
        tau2_used = tau2
        w2 = [1 / (s * s + tau2) for s in se]
        est = sum(wi * yi for wi, yi in zip(w2, y)) / sum(w2)
        var = 1 / sum(w2)
    z = _zcrit(level)
    s = math.sqrt(var)
    back = math.exp if is_ratio else (lambda t: t)
    return Est(back(est), back(est - z * s), back(est + z * s), p_z(est / s), None,
               {"k": k, "i2": max(0.0, (q - (k - 1)) / q) * 100 if q > 0 else 0.0, "tau2": tau2_used,
                "q": q, "q_p": p_chi2(q, k - 1), "scale": "log" if is_ratio else "linear"})


# ---- design -------------------------------------------------------------------
def n_two_prop(p1, p2, power=0.8, alpha=0.05, ratio=1.0):
    """Sample size per group (group 1; group 2 = ratio x) to compare two proportions."""
    p1, p2, k = _num(p1), _num(p2), _num(ratio)
    za, zb = _zcrit(1 - alpha), _NORM.inv_cdf(power)
    pbar = (p1 + k * p2) / (1 + k)
    num = (za * math.sqrt((1 + 1 / k) * pbar * (1 - pbar)) + zb * math.sqrt(p1 * (1 - p1) + p2 * (1 - p2) / k)) ** 2
    return math.ceil(num / (p1 - p2) ** 2)


def n_two_means(delta, sd, power=0.8, alpha=0.05, ratio=1.0):
    """Sample size per group (group 1; group 2 = ratio x) to detect a mean difference delta."""
    delta, sd, k = _num(delta), _num(sd), _num(ratio)
    za, zb = _zcrit(1 - alpha), _NORM.inv_cdf(power)
    return math.ceil((1 + 1 / k) * (sd * (za + zb) / delta) ** 2)


def power_two_prop(p1, p2, n1, n2=None, alpha=0.05):
    """Power to compare two proportions with n1 and n2 per group."""
    p1, p2, n1 = _num(p1), _num(p2), _num(n1)
    n2 = _num(n2) if n2 is not None else n1
    se = math.sqrt(p1 * (1 - p1) / n1 + p2 * (1 - p2) / n2)
    return _NORM.cdf(abs(p1 - p2) / se - _zcrit(1 - alpha))


def power_two_means(delta, sd, n1, n2=None, alpha=0.05):
    """Power to detect a mean difference delta with n1 and n2 per group."""
    delta, sd, n1 = _num(delta), _num(sd), _num(n1)
    n2 = _num(n2) if n2 is not None else n1
    return _NORM.cdf(abs(delta) / (sd * math.sqrt(1 / n1 + 1 / n2)) - _zcrit(1 - alpha))


# ---- multiplicity & small conveniences -------------------------------------------
def bh(ps):
    """Benjamini-Hochberg adjusted P-values (same order as given)."""
    ps = [_num(p) for p in ps]
    m = len(ps)
    order = sorted(range(m), key=lambda i: ps[i])
    out, prev = [0.0] * m, 1.0
    for rank in range(m, 0, -1):
        i = order[rank - 1]
        prev = min(prev, ps[i] * m / rank)
        out[i] = prev
    return out


def bonf(ps):
    """Bonferroni adjusted P-values."""
    ps = [_num(p) for p in ps]
    return [min(1.0, p * len(ps)) for p in ps]


def pct(a, b):
    """100 * a / b."""
    return 100 * _num(a) / _num(b)


def rel_change(new, old):
    """Relative change in percent: 100 * (new - old) / old."""
    return 100 * (_num(new) - _num(old)) / _num(old)


def mean(*xs):
    """Arithmetic mean."""
    xs = [_num(x) for x in (xs[0] if len(xs) == 1 and isinstance(xs[0], (list, tuple)) else xs)]
    return sum(xs) / len(xs)


def sd(*xs):
    """Sample standard deviation."""
    xs = [_num(x) for x in (xs[0] if len(xs) == 1 and isinstance(xs[0], (list, tuple)) else xs)]
    m = sum(xs) / len(xs)
    return math.sqrt(sum((x - m) ** 2 for x in xs) / (len(xs) - 1))


FUNCS = {f.__name__: f for f in (
    p_z, p_t, p_chi2, p_f, p_r, z_p, se_from_ci, p_from_ci, ci_from_se, ci_from_p, ci_prop, ci_mean, or_2x2, rr_2x2,
    rd_2x2, chi2_2x2, nnt, md, smd, or_to_d, d_to_or, evalue, pool, n_two_prop, n_two_means, power_two_prop,
    power_two_means, bh, bonf, pct, rel_change, mean, sd)}
FUNCS.update({"log": lambda x, base=math.e: math.log(_num(x), base), "ln": lambda x: math.log(_num(x)),
              "log10": lambda x: math.log10(_num(x)), "log2": lambda x: math.log2(_num(x)),
              "exp": lambda x: math.exp(_num(x)), "sqrt": lambda x: math.sqrt(_num(x)),
              "abs": lambda x: abs(_num(x)), "round": lambda x, d=0: round(_num(x), int(d)),
              "min": lambda *a: min(_num(x) for x in (a[0] if len(a) == 1 and isinstance(a[0], (list, tuple)) else a)),
              "max": lambda *a: max(_num(x) for x in (a[0] if len(a) == 1 and isinstance(a[0], (list, tuple)) else a)),
              "sum": lambda *a: sum(_num(x) for x in (a[0] if len(a) == 1 and isinstance(a[0], (list, tuple)) else a)),
              "floor": lambda x: math.floor(_num(x)), "ceil": lambda x: math.ceil(_num(x))})
CONSTS = {"pi": math.pi, "e": math.e, "True": True, "False": False, "None": None}

def _pow(a, b):
    """Power that cannot be asked to build a number with millions of digits."""
    if isinstance(a, int) and isinstance(b, int) and (abs(b) > 256 or abs(a) > 10 ** 12):
        a = float(a)
    try:
        return a ** b
    except OverflowError:
        raise CalcError("result is too large to represent") from None


_BIN = {ast.Add: operator.add, ast.Sub: operator.sub, ast.Mult: operator.mul, ast.Div: operator.truediv,
        ast.Pow: _pow, ast.Mod: operator.mod, ast.FloorDiv: operator.floordiv}
_CMP = {ast.Lt: operator.lt, ast.LtE: operator.le, ast.Gt: operator.gt, ast.GtE: operator.ge, ast.Eq: operator.eq,
        ast.NotEq: operator.ne}
_FACETS = {"est": "est", "value": "est", "lo": "lo", "low": "lo", "lower": "lo", "hi": "hi", "high": "hi",
           "upper": "hi", "p": "p", "n": "n"}


def help_text() -> str:
    lines = []
    for name, f in FUNCS.items():
        doc = (f.__doc__ or "").strip().split("\n")[0]
        if not doc:
            continue
        import inspect

        lines.append(f"{name}{inspect.signature(f)} - {doc}")
    lines.append("also: log ln log10 log2 exp sqrt abs round min max sum floor ceil · pi e · v(\"any name\")")
    return "\n".join(lines)


class Evaluator:
    """Evaluate an expression; `lookup(name) -> Est | float | None` resolves recorded values.
    `names` (optional) lists the recorded value names, used only to suggest a correction."""

    def __init__(self, lookup=None, names=None):
        self.lookup = lookup or (lambda name: None)
        self.names = names or (lambda: [])
        self.deps: list[str] = []

    def _hint(self, name: str) -> str:
        pool = list(self.names()) + list(FUNCS)
        low = {p.lower(): p for p in pool}
        close = difflib.get_close_matches(name.lower(), list(low), n=3, cutoff=0.6)
        return f" — did you mean {', '.join(low[c] for c in close)}?" if close else ""

    def run(self, expr: str):
        expr = expr.strip().replace("^", "**").replace("×", "*").replace("÷", "/").replace("−", "-")
        try:
            tree = ast.parse(expr, mode="eval")
        except SyntaxError as exc:
            raise CalcError(f"cannot parse expression: {exc.msg}") from None
        try:
            return self._ev(tree.body)
        except CalcError:
            raise
        except ZeroDivisionError:
            raise CalcError("division by zero") from None
        except (ValueError, OverflowError, TypeError) as exc:
            raise CalcError(str(exc)) from None

    def _value(self, name: str):
        got = self.lookup(name)
        if got is not None and name not in self.deps:
            self.deps.append(name)
        return got

    def _dotted(self, node) -> str | None:
        parts = []
        while isinstance(node, ast.Attribute):
            parts.append(node.attr)
            node = node.value
        if isinstance(node, ast.Name):
            parts.append(node.id)
            return ".".join(reversed(parts))
        return None

    def _ev(self, node):
        if isinstance(node, ast.Constant):
            if isinstance(node.value, (int, float, str, bool)) or node.value is None:
                return node.value
            raise CalcError("unsupported constant")
        if isinstance(node, ast.Name):
            if node.id in CONSTS:
                return CONSTS[node.id]
            got = self._value(node.id)
            if got is None:
                raise CalcError(f"unknown name '{node.id}' (not a recorded value or function){self._hint(node.id)}")
            return got
        if isinstance(node, ast.Attribute):
            dotted = self._dotted(node)
            if dotted:
                got = self._value(dotted)
                if got is not None:
                    return got
                head, _, tail = dotted.rpartition(".")
                base = self._value(head) if head else None
                if base is not None:
                    return self._facet(base, tail, dotted)
                raise CalcError(f"unknown value '{dotted}'{self._hint(dotted)}")
            return self._facet(self._ev(node.value), node.attr, node.attr)
        if isinstance(node, ast.BinOp) and type(node.op) in _BIN:
            return _BIN[type(node.op)](_num(self._ev(node.left)), _num(self._ev(node.right)))
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.USub, ast.UAdd)):
            x = _num(self._ev(node.operand))
            return -x if isinstance(node.op, ast.USub) else x
        if isinstance(node, (ast.List, ast.Tuple)):
            return [self._ev(e) for e in node.elts]
        if isinstance(node, ast.Subscript):
            base = self._ev(node.value)
            idx = self._ev(node.slice)
            if isinstance(base, Est):
                base = [base.est, base.lo, base.hi]
            return base[int(idx)] if isinstance(base, list) else base[idx]
        if isinstance(node, ast.Compare) and len(node.ops) == 1 and type(node.ops[0]) in _CMP:
            return _CMP[type(node.ops[0])](_num(self._ev(node.left)), _num(self._ev(node.comparators[0])))
        if isinstance(node, ast.IfExp):
            return self._ev(node.body) if self._ev(node.test) else self._ev(node.orelse)
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
            fname = node.func.id
            if fname == "v":
                if len(node.args) != 1:
                    raise CalcError('v("name") takes one value name')
                name = self._ev(node.args[0])
                got = self._value(str(name))
                if got is None:
                    raise CalcError(f"unknown value '{name}'{self._hint(str(name))}")
                return got
            if fname not in FUNCS:
                raise CalcError(f"unknown function '{fname}'{self._hint(fname)} (calc('help') lists them)")
            args = [self._ev(a) for a in node.args]
            kwargs = {k.arg: self._ev(k.value) for k in node.keywords if k.arg}
            return FUNCS[fname](*args, **kwargs)
        raise CalcError(f"unsupported syntax: {type(node).__name__}")

    @staticmethod
    def _facet(base, attr: str, shown: str):
        if isinstance(base, Est):
            key = _FACETS.get(attr.lower())
            val = getattr(base, key) if key else (base.extra or {}).get(attr)
            if val is None:
                raise CalcError(f"'{shown}': this value has no '{attr}'")
            return val
        raise CalcError(f"'{shown}': a plain number has no '{attr}'")
