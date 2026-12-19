"""pH of aqueous solutions at 25 °C."""
import math

KW = 1.0e-14  # ionic product of water at 25 °C


def ph_from_h(h):
    if not math.isfinite(h) or h <= 0:
        raise ValueError("Concentration must be positive")
    return -math.log10(h)


def h_from_ph(ph):
    if not math.isfinite(ph):
        raise ValueError("pH must be finite")
    return 10 ** (-ph)


def _sigmoid_pow10(x):
    """Return 1 / (1 + 10**x) without floating-point overflow."""
    if x >= 0.0:
        if x > 300.0:
            return 0.0
        t = 10.0 ** (-x)
        return t / (1.0 + t)
    if x < -300.0:
        return 1.0
    return 1.0 / (1.0 + 10.0 ** x)


def _solve_acid_base_ph(pka, acid_conc, base_conc):
    """Solve exact monoprotic charge balance in pH space without cancellation."""
    pkw = -math.log10(KW)
    sqrt_kw = math.sqrt(KW)
    ln10 = math.log(10.0)

    def residual(ph):
        u = ln10 * (ph - 0.5 * pkw)
        if u > 700.0:
            return -math.inf
        if u < -700.0:
            return math.inf
        water = -2.0 * sqrt_kw * math.sinh(u)
        return water + base_conc * _sigmoid_pow10(ph - pka) - acid_conc * _sigmoid_pow10(pka - ph)

    lo = -2.0
    step = 2.0
    while residual(lo) < 0.0:
        lo -= step
        step *= 2.0

    hi = pkw + 2.0
    step = 2.0
    while residual(hi) > 0.0:
        hi += step
        step *= 2.0

    for _ in range(120):
        mid = 0.5 * (lo + hi)
        if mid == lo or mid == hi:
            return mid
        val = residual(mid)
        if val == 0.0:
            return mid
        if val > 0.0:
            lo = mid
        else:
            hi = mid

    return 0.5 * (lo + hi)


def _strong_ion(c):
    """[H+] (or [OH-]) for a strong monoprotic acid (or base), including water: x² - c·x - Kw = 0."""
    if not math.isfinite(c) or c < 0:
        raise ValueError("Concentration must be non-negative")
    half_c = 0.5 * c
    return half_c + math.hypot(half_c, math.sqrt(KW))


def strong_acid_ph(c):
    return ph_from_h(_strong_ion(c))


def strong_base_ph(c):
    return -math.log10(KW) - ph_from_h(_strong_ion(c))


def weak_acid_ph(c, ka):
    if not math.isfinite(c) or c < 0:
        raise ValueError("Concentration must be non-negative")
    if not math.isfinite(ka) or ka <= 0:
        raise ValueError("Ka must be positive")
    return _solve_acid_base_ph(-math.log10(ka), c, 0.0)


def weak_base_ph(c, kb):
    if not math.isfinite(c) or c < 0:
        raise ValueError("Concentration must be non-negative")
    if not math.isfinite(kb) or kb <= 0:
        raise ValueError("Kb must be positive")
    pkw = -math.log10(KW)
    return pkw - _solve_acid_base_ph(-math.log10(kb), c, 0.0)


def buffer_ph(pka, acid, base):
    """Exact monoprotic buffer pH from charge balance (reduces to Henderson-Hasselbalch when [H+], [OH-] << [HA], [A-])."""
    if not math.isfinite(pka):
        raise ValueError("pKa must be finite")
    if not (math.isfinite(acid) and math.isfinite(base)) or acid <= 0 or base <= 0:
        raise ValueError("Acid and base concentrations must be positive")
    return _solve_acid_base_ph(pka, acid, base)


def degree_of_dissociation(c, ka):
    """Fraction of a weak acid that is dissociated: [A-]/c = Ka/(Ka + [H+])."""
    if not math.isfinite(c) or c <= 0:
        raise ValueError("Concentration must be positive")
    if not math.isfinite(ka) or ka <= 0:
        raise ValueError("Ka must be positive")
    pka = -math.log10(ka)
    ph = _solve_acid_base_ph(pka, c, 0.0)
    return _sigmoid_pow10(pka - ph)
