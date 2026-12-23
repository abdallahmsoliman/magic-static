"""Trusses and beams, solved with the direct stiffness method."""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

from calcsheet import Calculator, Field, InputError, Result


G = 9.80665


@dataclass
class Truss:
    nodes: dict[str, tuple[float, float]] = field(default_factory=dict)
    members: list[tuple[str, str]] = field(default_factory=list)
    supports: dict[str, str] = field(default_factory=dict)              # pin | rollerx | rollery
    loads: dict[str, tuple[float, float]] = field(default_factory=dict)  # N


def solve_truss(truss: Truss, ea: float):
    """Return displacements {node: (ux, uy)}, member forces [N, tension > 0] and reactions."""
    names = list(truss.nodes)
    if len(names) < 2 or not truss.members:
        raise InputError("A truss needs at least two nodes and one member.")
    row = {n: 2 * i for i, n in enumerate(names)}
    size = 2 * len(names)
    k, f = np.zeros((size, size)), np.zeros(size)
    geometry = []
    for a, b in truss.members:
        (xa, ya), (xb, yb) = truss.nodes[a], truss.nodes[b]
        length = math.hypot(xb - xa, yb - ya)
        if length == 0:
            raise InputError(f"Member {a}-{b} has zero length.")
        c, s = (xb - xa) / length, (yb - ya) / length
        direction = np.array([-c, -s, c, s])
        dofs = [row[a], row[a] + 1, row[b], row[b] + 1]
        k[np.ix_(dofs, dofs)] += ea / length * np.outer(direction, direction)
        geometry.append((dofs, direction, length))
    for n, (fx, fy) in truss.loads.items():
        f[row[n]] += fx
        f[row[n] + 1] += fy
    fixed = []
    for n, kind in truss.supports.items():
        fixed += {"pin": [row[n], row[n] + 1], "rollerx": [row[n] + 1], "rollery": [row[n]]}[kind]
    free = [i for i in range(size) if i not in fixed]
    u = np.zeros(size)
    if free:
        kff = k[np.ix_(free, free)]
        if np.linalg.matrix_rank(kff, tol=1e-9 * np.abs(k).max()) < len(free):
            raise InputError("The truss is a mechanism. Add a member or a support.")
        u[free] = np.linalg.solve(kff, f[free])
    forces = [ea / length * float(d @ u[dofs]) for dofs, d, length in geometry]
    r = k @ u - f
    reactions = {n: (float(r[row[n]]), float(r[row[n] + 1])) for n in truss.supports}
    return {n: (float(u[row[n]]), float(u[row[n] + 1])) for n in names}, forces, reactions


def bridge_truss(kind: str, span: float, height: float, panels: int, deck_load: float) -> Truss:
    """Through truss with parallel chords. deck_load [N/m] is lumped at the bottom nodes."""
    t = Truss()
    dx = span / panels
    for i in range(panels + 1):
        t.nodes[f"B{i}"] = (i * dx, 0.0)
        share = 0.5 if i in (0, panels) else 1.0
        t.loads[f"B{i}"] = (0.0, -deck_load * dx * share)
    t.members += [(f"B{i}", f"B{i+1}") for i in range(panels)]
    t.supports = {"B0": "pin", f"B{panels}": "rollerx"}
    if kind == "Warren":
        for i in range(panels):
            t.nodes[f"T{i}"] = ((i + 0.5) * dx, height)
            t.members += [(f"B{i}", f"T{i}"), (f"T{i}", f"B{i+1}")]
        t.members += [(f"T{i}", f"T{i+1}") for i in range(panels - 1)]
        return t
    if panels % 2:
        raise InputError(f"A {kind} truss needs an even number of panels.")
    for i in range(1, panels):
        t.nodes[f"T{i}"] = (i * dx, height)
        t.members.append((f"B{i}", f"T{i}"))
    t.members += [(f"T{i}", f"T{i+1}") for i in range(1, panels - 1)]
    t.members += [("B0", "T1"), (f"T{panels-1}", f"B{panels}")]
    half = panels // 2
    for i in range(1, half):
        j = panels - i
        if kind == "Pratt":
            t.members += [(f"T{i}", f"B{i+1}"), (f"T{j}", f"B{j-1}")]
        else:  # Howe
            t.members += [(f"B{i}", f"T{i+1}"), (f"B{j}", f"T{j-1}")]
    return t


def parse_truss(text: str) -> Truss:
    """Read the text format documented in the README. Loads are in kN."""
    t = Truss()
    for number, line in enumerate(text.splitlines(), 1):
        words = line.split("#")[0].split()
        if not words:
            continue
        try:
            what, args = words[0].lower(), words[1:]
            if what == "node":
                n, x, y = args
                if n in t.nodes:
                    raise InputError(f"Line {number}: node {n} already exists.")
                t.nodes[n] = (float(x), float(y))
            elif what == "member":
                a, b = args
                t.members.append((a, b))
            elif what == "support":
                n, kind = args
                if kind.lower() not in ("pin", "rollerx", "rollery"):
                    raise InputError(f"Line {number}: support must be pin, rollerx or rollery.")
                t.supports[n] = kind.lower()
            elif what == "load":
                n, fx, fy = args
                ox, oy = t.loads.get(n, (0.0, 0.0))
                t.loads[n] = (ox + 1e3 * float(fx), oy + 1e3 * float(fy))
            else:
                raise InputError(f"Line {number}: '{what}' is not node, member, support or load.")
        except InputError:
            raise
        except ValueError:
            raise InputError(f"Line {number}: cannot read '{line.strip()}'.") from None
    used = {n for m in t.members for n in m} | set(t.supports) | set(t.loads)
    missing = used - set(t.nodes)
    if missing:
        raise InputError(f"Unknown node: {', '.join(sorted(missing))}.")
    return t


def draw_truss(fig, truss, forces, displacements):
    ax = fig.add_subplot()
    peak = max(max(abs(f) for f in forces), 1e-9)
    for (a, b), force in zip(truss.members, forces):
        (xa, ya), (xb, yb) = truss.nodes[a], truss.nodes[b]
        color = "#8a979e" if abs(force) < 1e-6 * peak else "#0d6e8c" if force > 0 else "#c4472b"
        ax.plot([xa, xb], [ya, yb], color=color, lw=1.5 + 5 * abs(force) / peak, solid_capstyle="round", zorder=2)
        ax.text((xa + xb) / 2, (ya + yb) / 2, f"{force/1e3:.0f}", fontsize=8, ha="center", va="center", zorder=4,
                bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.85))
    xs, ys = zip(*truss.nodes.values())
    size = max(max(xs) - min(xs), max(ys) - min(ys))
    largest = max(math.hypot(*u) for u in displacements.values())
    if largest:
        scale = 0.05 * size / largest
        for a, b in truss.members:
            p = [(truss.nodes[n][0] + scale * displacements[n][0], truss.nodes[n][1] + scale * displacements[n][1]) for n in (a, b)]
            ax.plot(*zip(*p), color="#17242d", lw=0.8, ls=":", zorder=1)
    ax.scatter(xs, ys, s=26, color="#17242d", zorder=3)
    for n, kind in truss.supports.items():
        ax.scatter(*truss.nodes[n], marker="^" if kind == "pin" else "o", s=150, facecolor="white", edgecolor="#17242d", zorder=3)
    ax.set_aspect("equal")
    ax.margins(0.08, 0.2)
    ax.set(xlabel="x [m]", ylabel="y [m]", title="Member forces [kN]: blue pulls, red pushes")


def add_own_weight(truss: Truss, area: float, density: float) -> float:
    """Half of the weight of every member goes to each of its ends. Returns the total weight in N."""
    total = 0.0
    for a, b in truss.members:
        weight = density * area * math.dist(truss.nodes[a], truss.nodes[b]) * G
        total += weight
        for n in (a, b):
            fx, fy = truss.loads.get(n, (0.0, 0.0))
            truss.loads[n] = (fx, fy - weight / 2)
    return total


def truss_result(truss: Truss, e_gpa: float, area_cm2: float, i_cm4: float, allow_mpa: float, density: float) -> Result:
    e, area, inertia = e_gpa * 1e9, area_cm2 * 1e-4, i_cm4 * 1e-8
    weight = add_own_weight(truss, area, density)
    u, forces, reactions = solve_truss(truss, e * area)
    r = Result(data={"forces": forces, "reactions": reactions, "displacements": u})
    m, j = len(truss.members), len(truss.nodes)
    supports = sum(2 if k == "pin" else 1 for k in truss.supports.values())
    degree = m + supports - 2 * j
    r.step("Static indeterminacy", "m + r − 2j", str(degree) + (" (determinate)" if degree == 0 else ""))
    r.step("Own weight of the truss", "Σ ρ·A·L·g", weight / 1e3, "kN")
    noise = 1e-9 * max(abs(v) for pair in reactions.values() for v in pair)
    for n, pair in reactions.items():
        rx, ry = (0.0 if abs(v) <= noise else v for v in pair)
        r.step(f"Reaction at {n}", "R = K·u − F", f"({rx/1e3:.4g}, {ry/1e3:.4g})", "kN")
    label = lambda i: "-".join(truss.members[i])
    order = sorted(range(m), key=lambda i: forces[i])
    r.step(f"Largest tension, {label(order[-1])}", "N = (EA/L)·ΔL", max(forces[order[-1]], 0) / 1e3, "kN")
    r.step(f"Largest compression, {label(order[0])}", "N = (EA/L)·ΔL", min(forces[order[0]], 0) / 1e3, "kN")
    stress = max(abs(f) for f in forces) / area / 1e6
    r.step("Largest stress", "σ = |N| / A", stress, "MPa")
    worst, where = math.inf, ""
    for (a, b), force in zip(truss.members, forces):
        if force < -1e-6:
            length = math.dist(truss.nodes[a], truss.nodes[b])
            factor = math.pi**2 * e * inertia / length**2 / -force
            if factor < worst:
                worst, where = factor, f"{a}-{b}"
    if where:
        r.step(f"Lowest buckling factor, {where}", "π²EI / (L²·|N|)", worst)
    node = max(u, key=lambda n: math.hypot(*u[n]))
    r.step(f"Largest displacement, node {node}", "K·u = F", 1e3 * math.hypot(*u[node]), "mm")
    r.check("Member strength", stress <= allow_mpa, f"{stress:.1f} MPa against {allow_mpa:g} MPa allowable")
    if where:
        r.check("Member buckling", worst >= 1, f"lowest load factor {worst:.2f} (pinned ends, no safety factor)")
    r.notes.append("The dotted outline is the deflected shape, scaled up. Pin-jointed, linear elastic members of one section. The own weight is put on the nodes. Write 0 as the density to leave it out.")
    r.plot = lambda fig: draw_truss(fig, truss, forces, u)
    return r


SECTION = (
    Field("e_gpa", "Young's modulus E", "GPa", 210, above=0),
    Field("area_cm2", "Member area A", "cm²", 60, above=0),
    Field("i_cm4", "Weak-axis inertia I", "cm⁴", 2000, above=0),
    Field("allow_mpa", "Allowable stress", "MPa", 160, above=0),
    Field("density", "Density, for the own weight", "kg/m³", 7850, minimum=0),
)


def solve_bridge(kind, span, height, panels, load, **section):
    if panels != int(panels):
        raise InputError("Number of panels must be a whole number.")
    return truss_result(bridge_truss(kind, span, height, int(panels), load * 1e3), **section)


def solve_custom(model, **section):
    return truss_result(parse_truss(model), **section)


# --- beams -----------------------------------------------------------------

def solve_beam(kind: str, length: float, ei: float, point: float, at: float, w: float, moment: float, moment_at: float, n: int = 240):
    """Euler-Bernoulli finite elements. Downward point load and w are positive inputs; moment is anticlockwise."""
    x = np.unique(np.concatenate([np.linspace(0, length, n + 1), [at, moment_at]]))
    dof = 2 * len(x)
    k, f = np.zeros((dof, dof)), np.zeros(dof)
    for i, h in enumerate(np.diff(x)):
        ke = ei / h**3 * np.array([[12, 6*h, -12, 6*h], [6*h, 4*h*h, -6*h, 2*h*h],
                                   [-12, -6*h, 12, -6*h], [6*h, 2*h*h, -6*h, 4*h*h]])
        d = slice(2 * i, 2 * i + 4)
        k[d, d] += ke
        f[d] += -w * h / 2 * np.array([1, h / 6, 1, -h / 6])
    f[2 * int(np.argmin(abs(x - at)))] -= point
    f[2 * int(np.argmin(abs(x - moment_at))) + 1] += moment
    end = dof - 2
    fixed = {"Simply supported": [0, end], "Cantilever (fixed left)": [0, 1],
             "Fixed both ends": [0, 1, end, end + 1], "Propped (fixed left)": [0, 1, end]}[kind]
    free = np.setdiff1d(np.arange(dof), fixed)
    u = np.zeros(dof)
    u[free] = np.linalg.solve(k[np.ix_(free, free)], f[free])
    r = k @ u - f
    reactions = {i: float(r[i]) for i in fixed}
    # Diagrams from equilibrium of the left part, sampled on both sides of each jump.
    eps = length * 1e-9
    s = np.unique(np.concatenate([x, [at - eps, at + eps, moment_at - eps, moment_at + eps]]))
    s = s[(s >= 0) & (s <= length)]
    shear = reactions[0] - w * s - point * (s > at)
    bend = -reactions.get(1, 0.0) + reactions[0] * s - w * s**2 / 2 - point * np.clip(s - at, 0, None) - moment * (s > moment_at)
    return x, u[::2], s, shear, bend, reactions


def beam(kind, length, point, at, w, own, moment, moment_at, e_gpa, i_cm4, depth, allow_mpa, limit):
    for value, name in ((at, "Point load position"), (moment_at, "Moment position")):
        if value > length:
            raise InputError(f"{name} is beyond the end of the beam.")
    inertia = i_cm4 * 1e-8
    x, v, s, shear, bend, reactions = solve_beam(kind, length, e_gpa * 1e9 * inertia, point * 1e3, at, w * 1e3 + own * G, moment * 1e3, moment_at)
    r = Result(data={"x": x, "v": v, "shear": shear, "bend": bend, "reactions": reactions})
    last = 2 * len(x) - 2
    names = {0: ("Left reaction", "kN"), 1: ("Left fixing moment", "kN·m"),
             last: ("Right reaction", "kN"), last + 1: ("Right fixing moment", "kN·m")}
    for i, value in reactions.items():
        r.step(names[i][0], "R = K·u − F", value / 1e3, names[i][1])
    vi, mi, di = (int(np.argmax(abs(a))) for a in (shear, bend, v))
    sigma = abs(bend[mi]) * depth * 1e-3 / 2 / inertia / 1e6
    r.step(f"Largest shear, x = {s[vi]:.3g} m", "V(x) from equilibrium", shear[vi] / 1e3, "kN")
    r.step(f"Largest moment, x = {s[mi]:.3g} m", "M(x) from equilibrium", bend[mi] / 1e3, "kN·m")
    r.step("Largest bending stress", "σ = M·(h/2) / I", sigma, "MPa")
    r.step(f"Largest deflection, x = {x[di]:.3g} m", "EI·v'''' = −w", v[di] * 1e3, "mm")
    allowed = length * 1e3 / limit
    r.step("Own weight of the beam", "m·g·L", own * G * length / 1e3, "kN")
    r.check("Bending strength", sigma <= allow_mpa, f"{sigma:.1f} MPa against {allow_mpa:g} MPa")
    r.check("Deflection", abs(v[di]) * 1e3 <= allowed, f"{abs(v[di])*1e3:.2f} mm against L/{limit:g} = {allowed:.2f} mm")
    r.notes.append("Slender beam (no shear deformation), constant section, small deflections. Sagging moment is positive.")

    r.plot = lambda fig: draw_beam(fig, x, v, s, shear, bend)
    return r


def draw_beam(fig, x, v, s, shear, bend, supports=()):
    axes = fig.subplots(3, 1, sharex=True)
    for ax, xs, ys, name, color in ((axes[0], s, shear / 1e3, "V [kN]", "#0d6e8c"),
                                    (axes[1], s, bend / 1e3, "M [kN·m]", "#c4472b"), (axes[2], x, v * 1e3, "v [mm]", "#17242d")):
        ax.plot(xs, ys, color=color)
        ax.fill_between(xs, ys, color=color, alpha=0.13)
        ax.axhline(0, color="#8a979e", lw=0.8)
        ax.set_ylabel(name)
        ax.grid(alpha=0.25)
    axes[2].set_xlabel("x [m]")
    axes[2].scatter(supports, [0] * len(supports), marker="^", s=90, facecolor="white", edgecolor="#17242d", zorder=4)


@dataclass
class LongBeam:
    supports: list[tuple[float, bool]] = field(default_factory=list)            # place, fixed or not
    loads: list[tuple[float, float]] = field(default_factory=list)              # place, N downward
    spreads: list[tuple[float, float, float]] = field(default_factory=list)     # from, to, N/m downward


def parse_beam(text: str, length: float) -> LongBeam:
    """Read lines such as `support 0`, `fixed 4`, `load 2 20` and `spread 0 4 10`. Metres, kN and kN/m."""
    b = LongBeam()
    for number, line in enumerate(text.splitlines(), 1):
        words = line.split("#")[0].split()
        if not words:
            continue
        what, count = words[0].lower(), {"support": 1, "fixed": 1, "load": 2, "spread": 3}
        try:
            values = [float(v.replace(",", ".")) for v in words[1:]]
        except ValueError:
            raise InputError(f"Line {number}: cannot read '{line.strip()}'.") from None
        if what not in count:
            raise InputError(f"Line {number}: '{what}' is not support, fixed, load or spread.")
        if len(values) != count[what] or not all(map(math.isfinite, values)):
            raise InputError(f"Line {number}: cannot read '{line.strip()}'.")
        places = values[:2] if what == "spread" else values[:1]
        if min(places) < 0 or max(places) > length:
            raise InputError(f"Line {number}: this place is not on the beam.")
        if what in ("support", "fixed"):
            if any(p == values[0] for p, _ in b.supports):
                raise InputError(f"Line {number}: there is already a support here.")
            b.supports.append((values[0], what == "fixed"))
        elif what == "load":
            b.loads.append((values[0], values[1] * 1e3))
        elif values[1] <= values[0]:
            raise InputError(f"Line {number}: the end must come after the start.")
        else:
            b.spreads.append((values[0], values[1], values[2] * 1e3))
    b.supports.sort()
    if len(b.supports) < 2 and not any(f for _, f in b.supports):
        raise InputError("The beam falls. Add a second support, or make one fixed.")
    return b


def solve_long_beam(b: LongBeam, length: float, ei: float, n: int = 400):
    """The same finite elements as solve_beam, for any number of supports and loads."""
    marks = [p for p, _ in b.supports] + [p for p, _ in b.loads] + [p for spread in b.spreads for p in spread[:2]]
    x = np.unique(np.concatenate([np.linspace(0, length, n + 1), marks]))
    x = x[np.concatenate([[True], (np.diff(x) > 1e-9 * length) | np.isin(x[1:], marks)])]
    node = lambda place: int(np.argmin(abs(x - place)))
    dof = 2 * len(x)
    k, f = np.zeros((dof, dof)), np.zeros(dof)
    middle, h = (x[1:] + x[:-1]) / 2, np.diff(x)
    w = sum((q * ((middle > a) & (middle < e)) for a, e, q in b.spreads), np.zeros(len(h)))
    for i, l in enumerate(h):
        d = slice(2 * i, 2 * i + 4)
        k[d, d] += ei / l**3 * np.array([[12, 6*l, -12, 6*l], [6*l, 4*l*l, -6*l, 2*l*l], [-12, -6*l, 12, -6*l], [6*l, 2*l*l, -6*l, 4*l*l]])
        f[d] += -w[i] * l / 2 * np.array([1, l / 6, 1, -l / 6])
    for place, load in b.loads:
        f[2 * node(place)] -= load
    held = [2 * node(p) for p, _ in b.supports] + [2 * node(p) + 1 for p, fixed in b.supports if fixed]
    free = np.setdiff1d(np.arange(dof), held)
    u = np.zeros(dof)
    u[free] = np.linalg.solve(k[np.ix_(free, free)], f[free])
    r = k @ u - f
    reactions = [(p, float(r[2 * node(p)]), float(r[2 * node(p) + 1]) if fixed else 0.0) for p, fixed in b.supports]
    # Shear and moment from everything on the left side, on both sides of every jump.
    eps = length * 1e-9
    s = np.unique(np.clip(np.concatenate([x, *([p - eps, p + eps] for p in marks)]), 0, length))
    shear, bend = np.zeros(len(s)), np.zeros(len(s))
    for p, force, moment in reactions + [(p, -load, 0.0) for p, load in b.loads]:
        shear += force * (s > p)
        bend += force * np.clip(s - p, 0, None) - moment * (s > p)
    for a, e, q in b.spreads:
        covered = np.clip(s, a, e) - a
        shear -= q * covered
        bend -= q * covered * (s - a - covered / 2)
    return x, u[::2], s, shear, bend, reactions


def long_beam(model, length, own, e_gpa, i_cm4, depth, allow_mpa, limit):
    b, inertia = parse_beam(model, length), i_cm4 * 1e-8
    if own:
        b.spreads.append((0.0, length, own * G))
    x, v, s, shear, bend, reactions = solve_long_beam(b, length, e_gpa * 1e9 * inertia)
    r = Result(data={"x": x, "v": v, "shear": shear, "bend": bend, "reactions": reactions})
    for place, force, moment in reactions:
        r.step(f"Reaction at x = {place:g} m", "R = K·u − F", force / 1e3, "kN")
        if moment:
            r.step(f"Fixing moment at x = {place:g} m", "R = K·u − F", moment / 1e3, "kN·m")
    vi, mi, di = (int(np.argmax(abs(a))) for a in (shear, bend, v))
    sigma = abs(bend[mi]) * depth * 1e-3 / 2 / inertia / 1e6
    r.step("Own weight of the beam", "m·g·L", own * G * length / 1e3, "kN")
    r.step(f"Largest shear, x = {s[vi]:.3g} m", "V(x) from equilibrium", shear[vi] / 1e3, "kN")
    r.step(f"Largest moment, x = {s[mi]:.3g} m", "M(x) from equilibrium", bend[mi] / 1e3, "kN·m")
    r.step("Largest bending stress", "σ = M·(h/2) / I", sigma, "MPa")
    r.step(f"Largest deflection, x = {x[di]:.3g} m", "EI·v'''' = −w", v[di] * 1e3, "mm")
    # Each span has its own limit. A free end counts as a span of double length, as is usual for a cantilever.
    places = [p for p, _ in b.supports]
    spans = [(a, e, e - a) for a, e in zip(places, places[1:])]
    spans += [(0.0, places[0], 2 * places[0])] * (places[0] > 0) + [(places[-1], length, 2 * (length - places[-1]))] * (places[-1] < length)
    used, a, e, span = max((np.abs(v[(x >= a) & (x <= e)]).max() * limit / span, a, e, span) for a, e, span in spans)
    r.check("Bending strength", sigma <= allow_mpa, f"{sigma:.1f} MPa against {allow_mpa:g} MPa")
    r.check("Deflection", used <= 1, f"{used * span / limit * 1e3:.2f} mm between x = {a:g} m and x = {e:g} m, limit {span / limit * 1e3:.2f} mm")
    lifted = [p for p, force, _ in reactions if force < -1e-6 * max(abs(q) for _, q, _ in reactions)]
    r.check("Beam stays on its supports", not lifted, f"the beam pulls up at x = {lifted[0]:g} m, so it must be tied down there" if lifted else "every support pushes up")
    r.notes.append("Slender beam (no shear deformation), constant section, small deflections. Sagging moment is positive. The supports do not sink.")
    r.plot = lambda fig: draw_beam(fig, x, v, s, shear, bend, places)
    return r


LONG = """
# support x   or   fixed x      [m]
support 0
support 5
support 11
# load x force                  [kN]
load 8 30
# spread from to force          [kN/m]
spread 0 5 12
"""

EXAMPLE = """
# node name x y  [m]
node A 0 0
node B 4 0
node C 8 0
node D 2 3
node E 6 3
member A B
member B C
member D E
member A D
member D B
member B E
member E C
support A pin
support C rollerx
# load node Fx Fy  [kN]
load B 0 -60
load D 10 0
"""

CALCULATORS = [
    Calculator("Bridge truss", "Statics", "Size a Pratt, Howe or Warren bridge truss under a deck load and see which members pull and which push.",
               (Field("kind", "Truss type", default="Pratt", choices=("Pratt", "Howe", "Warren"), kind="choice"),
                Field("span", "Span", "m", 24, above=0), Field("height", "Height", "m", 4, above=0),
                Field("panels", "Number of panels", "", 6, minimum=2, maximum=30),
                Field("load", "Deck load on this truss", "kN/m", 20)) + SECTION,
               solve_bridge, "Direct stiffness method; Hibbeler, Structural Analysis."),
    Calculator("Custom truss", "Statics", "Describe any plane truss line by line. Statically indeterminate trusses work too.",
               (Field("model", "Model", default=EXAMPLE, kind="text"),) + SECTION, solve_custom,
               "Direct stiffness method; Hibbeler, Structural Analysis."),
    Calculator("Beam", "Statics", "Reactions, shear, moment and deflection for four common supports.",
               (Field("kind", "Supports", default="Simply supported", kind="choice",
                      choices=("Simply supported", "Cantilever (fixed left)", "Fixed both ends", "Propped (fixed left)")),
                Field("length", "Length", "m", 6, above=0), Field("point", "Point load, downward", "kN", 20),
                Field("at", "Point load position", "m", 2, minimum=0), Field("w", "Distributed load, downward", "kN/m", 5),
                Field("own", "Own weight of the beam", "kg/m", 42.2, minimum=0),
                Field("moment", "Applied moment, anticlockwise", "kN·m", 0), Field("moment_at", "Moment position", "m", 3, minimum=0),
                Field("e_gpa", "Young's modulus E", "GPa", 210, above=0), Field("i_cm4", "Second moment of area I", "cm⁴", 8356, above=0),
                Field("depth", "Section depth h", "mm", 300, above=0), Field("allow_mpa", "Allowable stress", "MPa", 160, above=0),
                Field("limit", "Deflection limit, span divided by", "", 300, above=0)),
               beam, "Euler-Bernoulli beam theory; Hibbeler, Mechanics of Materials."),
    Calculator("Long beam", "Statics", "Put as many supports and loads as you want on one beam, line by line.",
               (Field("model", "Model", default=LONG, kind="text"), Field("length", "Length", "m", 11, above=0), Field("own", "Own weight of the beam", "kg/m", 42.2, minimum=0),
                Field("e_gpa", "Young's modulus E", "GPa", 210, above=0), Field("i_cm4", "Second moment of area I", "cm⁴", 8356, above=0),
                Field("depth", "Section depth h", "mm", 300, above=0), Field("allow_mpa", "Allowable stress", "MPa", 160, above=0),
                Field("limit", "Deflection limit, span divided by", "", 300, above=0)),
               long_beam, "Euler-Bernoulli beam theory; Hibbeler, Structural Analysis."),
]
