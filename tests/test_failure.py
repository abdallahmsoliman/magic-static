import math

import numpy as np
import pytest
from matplotlib.figure import Figure
from scipy.integrate import quad

import failure as md
from calcsheet import InputError, to_markdown

CALCS = {c.name: c for c in md.CALCULATORS}


@pytest.mark.parametrize("calc", CALCS.values(), ids=CALCS)
def test_defaults_run_plot_and_export(calc):
    result = calc.run()
    figure = Figure()
    result.plot(figure)
    figure.canvas.draw()
    assert calc.name in to_markdown(calc, {}, result)


def test_euler_square_section():
    # b = 40 mm, L = 2 m, pinned: P = pi^2 E b^4 / (12 L^2)
    d = CALCS["Column buckling"].run(length=2, area_cm2=16, i_cm4=4**4 / 12).data
    assert d["pcr"] == pytest.approx(math.pi**2 * 210e9 * 0.04**4 / 12 / 4)


def test_cantilever_is_sixteen_times_weaker_than_fixed_fixed():
    run = lambda ends: CALCS["Column buckling"].run(ends=ends).data["pcr"]
    assert run("Fixed - fixed") / run("Fixed - free") == pytest.approx(16)


def test_secant_solution_reaches_yield_and_is_below_concentric():
    d = CALCS["Column buckling"].run(ecc_mm=10).data
    s = md.secant_stress(d["limit"], 28.5e-4, 142e-8, 0.05, 0.01, 3, 210e9)
    assert s == pytest.approx(235e6, rel=1e-6)
    assert d["limit"] < CALCS["Column buckling"].run().data["limit"]


@pytest.mark.parametrize("m", [2, 3, 3.7])
def test_paris_closed_form_matches_quadrature(m):
    c, beta, ds = 1e-11, 1.12, 150
    numeric, _ = quad(lambda a: 1 / (c * (beta * ds * math.sqrt(math.pi * a))**m), 1e-3, 8e-3)
    assert md.paris_cycles(1e-3, 8e-3, ds, beta, c, m) == pytest.approx(numeric, rel=1e-6)


def test_critical_crack_gives_toughness():
    ac = CALCS["Crack growth life"].run().data["ac"]
    assert 1.12 * 150 * math.sqrt(math.pi * ac) == pytest.approx(60)


def test_crack_below_threshold_sleeps_and_compression_is_ignored():
    assert "life" not in CALCS["Crack growth life"].run(kth=50).data
    calc = CALCS["Crack growth life"]
    assert calc.run(smin=-150).data["life"] == calc.run(smin=0).data["life"]


def test_miner_adds_damage_fractions():
    # Unnotched, no mean stress: N(100 MPa) = (100/1000)^(1/-0.1) = 1e10
    d = CALCS["Notch fatigue and Miner"].run(blocks="100 0 1e9\n100 0 1e9", kt=1, a=1000, b=-0.1).data
    assert d["damage"] == pytest.approx(0.2)


def test_miner_refuses_static_failure():
    with pytest.raises(InputError, match="static failure"):
        CALCS["Notch fatigue and Miner"].run(blocks="650 100 10")


def test_sines_uniaxial_and_hydrostatic_amplitude():
    calc = CALCS["Multiaxial fatigue, Sines"]
    assert calc.run(a1=100, a2=0, a3=0, m1=0, m2=0, m3=0).data["eq"] == pytest.approx(100)
    assert calc.run(a1=80, a2=80, a3=80, m1=0, m2=0, m3=0).data["eq"] == pytest.approx(0)


def test_press_fit_same_material_solid_shaft():
    # Solid shaft, one material: p = E i (de^2 - d^2) / (2 d de^2)
    p = md.fit_pressure(0.05, 60, 0, 120, 206e3, 206e3, 0.3, 0.3)
    assert p == pytest.approx(206e3 * 0.05 * (120**2 - 60**2) / (2 * 60 * 120**2))


def test_press_fit_rejects_impossible_geometry():
    with pytest.raises(InputError):
        CALCS["Press fit"].run(de=50)


def test_weld_pure_longitudinal_shear():
    d = CALCS["Fillet weld"].run(leg=10 * math.sqrt(2), length=100, normal=0, along=200, across=0, moment=0).data
    assert d["throat"] == pytest.approx(10)
    assert d["eq"] == pytest.approx(100)


def test_a_simple_history_is_the_same_as_a_load_block():
    calcs = {c.name: c for c in md.CALCULATORS}
    wave = " ".join("150 -30" for _ in range(40)) + " 150"
    counted = calcs["Real load history"].run(signal=wave, target=0)
    block = calcs["Notch fatigue and Miner"].run(blocks="90 60 40", target=0)
    assert counted.data["damage"] == pytest.approx(block.data["damage"], rel=0.01)


def test_a_small_wave_on_a_big_one_gives_both_cycles():
    r = {c.name: c for c in md.CALCULATORS}["Real load history"].run(signal="0 200 80 120 0 200 80 120 0", target=0)
    ranges = sorted(set(np.round(2 * r.data["amplitude"]).astype(int)))
    assert ranges == [40, 200]


@pytest.mark.parametrize("signal", ["1 2", "5 5 5 5", "0 abc 3", "0 5000 0 5000 0"])
def test_strange_histories_are_explained(signal):
    with pytest.raises(InputError):
        {c.name: c for c in md.CALCULATORS}["Real load history"].run(signal=signal)
