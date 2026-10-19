"""pH of aqueous solutions at 25 °C."""
import math

KW = 1.0e-14  # ionic product of water at 25 °C


def ph_from_h(h):
    return -math.log10(h)


def h_from_ph(ph):
    return 10 ** (-ph)


def _strong_ion(c):
    """[H+] (or [OH-]) for a strong monoprotic acid (or base), including water: x² - c·x - Kw = 0."""
    return c / 2 + math.sqrt(c * c / 4 + KW)


def strong_acid_ph(c):
    return ph_from_h(_strong_ion(c))


def strong_base_ph(c):
    return 14 - ph_from_h(_strong_ion(c))


def _weak_ion(c, k):
    """Positive root of x² + k·x - k·c = 0."""
    return (-k + math.sqrt(k * k + 4 * k * c)) / 2


def weak_acid_ph(c, ka):
    return ph_from_h(_weak_ion(c, ka))


def weak_base_ph(c, kb):
    return 14 - ph_from_h(_weak_ion(c, kb))


def buffer_ph(pka, acid, base):
    """Henderson–Hasselbalch: pH = pKa + log([A-]/[HA])."""
    return pka + math.log10(base / acid)


def degree_of_dissociation(c, ka):
    """Fraction of a weak acid that is dissociated."""
    return _weak_ion(c, ka) / c
