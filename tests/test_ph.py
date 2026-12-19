import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from ph import (buffer_ph, degree_of_dissociation, h_from_ph, ph_from_h, strong_acid_ph,
                strong_base_ph, weak_acid_ph, weak_base_ph)


def test_strong_acid():
    assert math.isclose(strong_acid_ph(0.01), 2.0, abs_tol=1e-6)


def test_very_dilute_acid_is_not_basic():
    ph = strong_acid_ph(1e-8)
    assert 6.9 < ph < 7.0


def test_strong_base():
    assert math.isclose(strong_base_ph(0.01), 12.0, abs_tol=1e-6)


def test_acetic_acid():
    assert math.isclose(weak_acid_ph(0.1, 1.8e-5), 2.87, abs_tol=0.01)


def test_ammonia():
    assert math.isclose(weak_base_ph(0.1, 1.8e-5), 11.13, abs_tol=0.01)


def test_buffer_equal_concentrations_gives_pka():
    # Exact charge balance shifts 0.1 M / 0.1 M buffer at pKa 4.76 by ~+0.00015 pH.
    assert math.isclose(buffer_ph(4.76, 0.1, 0.1), 4.76, abs_tol=1e-3)


def test_dilute_weak_acid_and_base_include_water():
    assert math.isclose(weak_acid_ph(1e-8, 1e-5), 6.9785, abs_tol=1e-4)
    assert math.isclose(weak_base_ph(1e-8, 1e-5), 7.0215, abs_tol=1e-4)
    assert math.isclose(weak_acid_ph(1e-20, 1e-2), 7.0, abs_tol=1e-6)


def test_buffer_exact_charge_balance():
    assert math.isclose(buffer_ph(2.0, 1e-3, 1e-3), 3.0735, abs_tol=1e-4)
    assert math.isclose(buffer_ph(4.76, 1e-5, 1e-5), 5.2744, abs_tol=1e-4)


def test_input_validation():
    for fn, args in (
        (strong_acid_ph, (-0.1,)),
        (strong_base_ph, (-0.1,)),
        (weak_acid_ph, (-1e-3, 1e-5)),
        (weak_acid_ph, (1e-3, 0.0)),
        (weak_base_ph, (1e-3, -1e-5)),
        (buffer_ph, (4.76, 0.0, 0.1)),
        (buffer_ph, (4.76, 0.1, -0.1)),
        (degree_of_dissociation, (0.0, 1e-5)),
    ):
        try:
            fn(*args)
        except ValueError:
            pass
        else:
            raise AssertionError(f"{fn.__name__}{args} did not raise ValueError")


def test_dilution_increases_dissociation():
    assert degree_of_dissociation(0.001, 1.8e-5) > degree_of_dissociation(0.1, 1.8e-5)
    assert 0.0 < degree_of_dissociation(1e-20, 1e-2) <= 1.0


def test_ph_roundtrip():
    assert math.isclose(ph_from_h(h_from_ph(3.7)), 3.7)
