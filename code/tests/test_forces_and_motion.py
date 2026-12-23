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


def long_beam(model, length=10.0):
    return statics.solve_long_beam(statics.parse_beam(model, length), length, EI)


def test_two_equal_spans_match_the_textbook():
    _, _, _, _, bend, reactions = long_beam("support 0\nsupport 5\nsupport 10\nspread 0 10 8")
    assert [r[1] for r in reactions] == pytest.approx([3/8*8e3*5, 10/8*8e3*5, 3/8*8e3*5], rel=1e-6)
    assert bend.min() == pytest.approx(-8e3 * 25 / 8, rel=1e-6)


def test_three_equal_spans_match_the_textbook():
    _, _, _, _, bend, reactions = long_beam("support 0\nsupport 3\nsupport 6\nsupport 9\nspread 0 9 10", 9.0)
    assert [r[1] / 30e3 for r in reactions] == pytest.approx([0.4, 1.1, 1.1, 0.4], rel=1e-6)
    assert bend.min() == pytest.approx(-0.1 * 10e3 * 9, rel=1e-6)


@pytest.mark.parametrize("old,new", [("Simply supported", "support 0\nsupport 6"), ("Cantilever (fixed left)", "fixed 0"),
                                     ("Fixed both ends", "fixed 0\nfixed 6"), ("Propped (fixed left)", "fixed 0\nsupport 6")])
def test_both_beam_tools_agree(old, new):
    a = statics.solve_beam(old, L, EI, P, 2, W, 0, 3)
    b = long_beam(new + "\nload 2 20\nspread 0 6 5", L)
    assert abs(a[1]).max() == pytest.approx(abs(b[1]).max(), rel=1e-4)
    assert a[4].max() == pytest.approx(b[4].max(), rel=1e-4, abs=1) and a[4].min() == pytest.approx(b[4].min(), rel=1e-4, abs=1)


def test_long_beam_is_in_balance():
    _, _, _, shear, bend, reactions = long_beam("support 1\nfixed 4\nsupport 9\nload 0 7\nload 6 30\nspread 2 7 12\nspread 5 10 4")
    assert sum(r[1] for r in reactions) == pytest.approx(7e3 + 30e3 + 60e3 + 20e3)
    assert shear[-1] == pytest.approx(0, abs=0.01) and bend[-1] == pytest.approx(0, abs=0.1)


def test_support_that_is_pulled_up_is_reported():
    r = CALCS["Long beam"].run(model="support 0\nsupport 5\nsupport 11\nload 9 80", own=0)
    assert not {c.name: c.ok for c in r.checks}["Beam stays on its supports"]


@pytest.mark.parametrize("model", ["support 2", "support 0\nsupport 12", "support 0\nsupport 5\nspread 4 2 1", "support 0\nsupport 0", "hold 3", "support a", "load 3"])
def test_bad_long_beam_is_refused(model):
    with pytest.raises(InputError):
        CALCS["Long beam"].run(model=model)


def test_own_weight_is_the_real_weight():
    light, heavy = (CALCS["Bridge truss"].run(load=0, density=d).data["reactions"] for d in (0.001, 7850))
    t = statics.bridge_truss("Pratt", 24, 4, 6, 0)
    weight = 7850 * 60e-4 * statics.G * sum(math.dist(t.nodes[a], t.nodes[b]) for a, b in t.members)
    assert sum(r[1] for r in light.values()) < 1 and sum(r[1] for r in heavy.values()) == pytest.approx(weight)
    beam = CALCS["Beam"].run(point=0, w=0, own=100).data["reactions"]
    assert sum(v for i, v in beam.items() if i % 2 == 0) == pytest.approx(600 * statics.G)
