"""Every test compares against a closed-form answer or a conservation law."""
import math

import numpy as np
import pytest
from matplotlib.figure import Figure

import dynamics
import statics
from calcsheet import InputError, to_markdown

CALCS = {c.name: c for c in statics.CALCULATORS + dynamics.CALCULATORS}


@pytest.mark.parametrize("calc", CALCS.values(), ids=CALCS)
def test_defaults_run_and_export(calc):
    result = calc.run()
    assert result.steps
    if result.plot:
        figure = Figure()
        result.plot(figure)
        figure.canvas.draw()
    assert calc.name in to_markdown(calc, {}, result)


def test_triangle_truss_matches_method_of_joints():
    t = statics.parse_truss("node A 0 0\nnode B 6 0\nnode C 3 4\nmember A B\nmember A C\nmember B C\n"
                            "support A pin\nsupport B rollerx\nload C 0 -80")
    _, (ab, ac, bc), reactions = statics.solve_truss(t, 1e9)
    assert ac == pytest.approx(-50e3) and bc == pytest.approx(-50e3)   # 40 kN / sin = 40 / 0.8
    assert ab == pytest.approx(30e3)
    assert reactions["A"][1] == pytest.approx(40e3)


@pytest.mark.parametrize("kind", ["Pratt", "Howe", "Warren"])
def test_bridge_equilibrium_and_midspan_chord(kind):
    span, height, w = 24, 4, 20e3
    t = statics.bridge_truss(kind, span, height, 6, w)
    _, forces, reactions = statics.solve_truss(t, 1e9)
    assert sum(r[1] for r in reactions.values()) == pytest.approx(w * span)
    assert len(t.members) + 3 == 2 * len(t.nodes)      # determinate
    # Method of sections at midspan: chord force = M / h
    largest = max(abs(f) for (a, b), f in zip(t.members, forces) if a[0] == b[0])
    assert largest == pytest.approx(w * span**2 / 8 / height, rel=1e-6)


def test_pratt_diagonals_pull_and_howe_diagonals_push():
    for kind, sign in (("Pratt", 1), ("Howe", -1)):
        t = statics.bridge_truss(kind, 24, 4, 6, 20e3)
        _, forces, _ = statics.solve_truss(t, 1e9)
        inner = [f for (a, b), f in zip(t.members, forces) if a[0] != b[0] and a[1:] != b[1:] and "B0" not in (a, b) and "B6" not in (a, b)]
        assert inner and all(sign * f > 0 for f in inner)


def test_mechanism_is_refused():
    with pytest.raises(InputError, match="mechanism"):
        CALCS["Custom truss"].run(model="node A 0 0\nnode B 4 0\nnode C 4 3\nnode D 0 3\nmember A B\nmember B C\nmember C D\nmember D A\nsupport A pin\nsupport B rollerx\nload C 5 0")


L, EI, P, W = 6.0, 2e7, 20e3, 5e3


@pytest.mark.parametrize("kind,point,w,moment,deflection", [
    ("Simply supported", P, 0, P*L/4, P*L**3/48/EI),
    ("Simply supported", 0, W, W*L**2/8, 5*W*L**4/384/EI),
    ("Cantilever (fixed left)", 0, W, W*L**2/2, W*L**4/8/EI),
    ("Fixed both ends", P, 0, P*L/8, P*L**3/192/EI),
    ("Fixed both ends", 0, W, W*L**2/12, W*L**4/384/EI),
    ("Propped (fixed left)", 0, W, W*L**2/8, 0.0054161*W*L**4/EI),
])
def test_beam_closed_forms(kind, point, w, moment, deflection):
    _, v, _, _, bend, _ = statics.solve_beam(kind, L, EI, point, L/2, w, 0, 0)
    assert abs(bend).max() == pytest.approx(moment, rel=1e-5)
    assert abs(v).max() == pytest.approx(deflection, rel=1e-3)


def test_beam_moment_closes_to_zero_at_free_end():
    _, _, _, shear, bend, _ = statics.solve_beam("Simply supported", L, EI, P, 2, W, 7e3, 4)
    assert bend[-1] == pytest.approx(0, abs=1)


def test_collision_limits():
    elastic = CALCS["Momentum and impact"].run(m1=2, v1=3, m2=2, v2=0, e=1).data
    assert (elastic["u1"], elastic["u2"], elastic["lost"]) == pytest.approx((0, 3, 0))
    plastic = CALCS["Momentum and impact"].run(m1=2, v1=3, m2=1, v2=0, e=0).data
    assert plastic["u1"] == pytest.approx(plastic["u2"]) == pytest.approx(2)


def test_projectile_without_drag_is_a_parabola():
    d = CALCS["Projectile with drag"].run(cd=0, height=0).data
    assert d["range_drag"] == pytest.approx(d["range_vacuum"], rel=1e-6) == pytest.approx(40**2 / dynamics.G, rel=1e-6)


def test_incline():
    calc = CALCS["Block on an incline"]
    assert calc.run(angle=10).data["a"] == 0
    assert calc.run(angle=30, mus=0, muk=0).data["a"] == pytest.approx(-dynamics.G / 2)


def test_vibration_at_resonance_amplitude():
    fn = math.sqrt(4000 / 10) / 2 / math.pi
    d = CALCS["Vibration, one mass"].run(freq=fn).data
    assert d["amplitude"] == pytest.approx(15 / 4000 / (2 * d["zeta"]))


def test_bad_number_message():
    with pytest.raises(InputError, match="not a number"):
        CALCS["Beam"].run(length="six")
