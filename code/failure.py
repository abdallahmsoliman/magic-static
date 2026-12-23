"""Buckling, crack growth, fatigue, press fits and fillet welds."""
from __future__ import annotations

import math

import fatpack
import numpy as np
from scipy.optimize import brentq

from calcsheet import Calculator, Field, InputError, Result

ENDS = {"Pinned - pinned": 1.0, "Fixed - free": 2.0, "Fixed - fixed": 0.5, "Fixed - pinned": 0.7}
BLUE, RED, INK = "#0d6e8c", "#c4472b", "#17242d"


# --- buckling --------------------------------------------------------------

def secant_stress(load, area, inertia, c, e, length0, modulus):
    """Largest compressive stress of an eccentrically loaded column."""
    rho2 = inertia / area
    angle = length0 / 2 * math.sqrt(load / (modulus * inertia))
    return load / area * (1 + e * c / rho2 / math.cos(angle))


def column(ends, length, e_gpa, sy, area_cm2, i_cm4, c_mm, ecc_mm, load_kn, factor):
    e, area, inertia = e_gpa * 1e9, area_cm2 * 1e-4, i_cm4 * 1e-8
    l0 = ENDS[ends] * length
    rho = math.sqrt(inertia / area)
    slender = l0 / rho
    pcr, py = math.pi**2 * e * inertia / l0**2, sy * 1e6 * area
    r = Result()
    r.step("Effective length", f"L₀ = β·L, β = {ENDS[ends]:g}", l0, "m")
    r.step("Radius of gyration", "ρ = √(J_min / A)", rho * 1e3, "mm")
    r.step("Slenderness", "λ = L₀ / ρ", slender)
    r.step("Euler critical load", "P_cr = π²·E·J_min / L₀²", pcr / 1e3, "kN")
    r.step("Yield load", "P_y = σ_y·A", py / 1e3, "kN")
    limit = min(pcr, py)
    if ecc_mm > 0:
        stress = lambda p: secant_stress(p, area, inertia, c_mm * 1e-3, ecc_mm * 1e-3, l0, e) - sy * 1e6
        limit = brentq(stress, 0, min(pcr * (1 - 1e-9), py))
        r.step("First yield, eccentric load", "secant formula solved for P", limit / 1e3, "kN")
    allowed = limit / factor
    r.step("Allowable load", "P_lim / SF", allowed / 1e3, "kN")
    r.check("Column capacity", load_kn * 1e3 <= allowed, f"{load_kn:g} kN against {allowed/1e3:.1f} kN")
    r.notes.append("Governed by " + ("the eccentric load." if ecc_mm > 0 else "elastic buckling." if pcr < py else "yielding, not buckling.")
                   + " Enter the weaker of the two section inertias. Inelastic buckling between the two limits is not modelled.")
    r.data = {"pcr": pcr, "limit": limit}

    def plot(fig):
        ax = fig.add_subplot()
        lam = np.linspace(10, max(250, 1.2 * slender), 400)
        ax.plot(lam, np.minimum(math.pi**2 * e / lam**2 / 1e6, sy), color=BLUE, lw=2.5, label="Yield or Euler limit")
        ax.scatter([slender], [load_kn * 1e3 / area / 1e6], color=RED, zorder=3, label="Your column")
        ax.set(xlabel="Slenderness λ", ylabel="Stress P/A [MPa]")
        ax.legend()
        ax.grid(alpha=0.25)
    r.plot = plot
    return r


# --- crack growth ----------------------------------------------------------

def paris_cycles(a0, af, dsigma, beta, c, m):
    """Closed-form Paris life. a in m, dsigma in MPa, c in (m/cycle)/(MPa·√m)^m."""
    drive = c * (beta * dsigma * math.sqrt(math.pi))**m
    if math.isclose(m, 2):
        return math.log(af / a0) / drive
    q = 1 - m / 2
    return (af**q - a0**q) / (drive * q)


def crack(smax, smin, beta, a0_mm, wall_mm, kic, kth, c, m, target):
    if smin > smax:
        raise InputError("Minimum stress cannot be above maximum stress.")
    if smax <= 0:
        raise InputError("A crack needs some tension to grow: maximum stress must be positive.")
    dsigma = smax - max(smin, 0)
    a0, wall = a0_mm * 1e-3, wall_mm * 1e-3
    k = lambda s, a: beta * s * math.sqrt(math.pi * a)
    ac = (kic / (beta * smax))**2 / math.pi
    dk0 = k(dsigma, a0)
    r = Result()
    r.step("Effective stress range", "Δσ = σ_max − max(σ_min, 0)", dsigma, "MPa")
    r.step("K at the start", "K_max = β·σ_max·√(πa₀)", k(smax, a0), "MPa·√m")
    r.step("ΔK at the start", "ΔK = β·Δσ·√(πa₀)", dk0, "MPa·√m")
    r.step("Critical crack length", "a_c = (K_IC / (β·σ_max))² / π", ac * 1e3, "mm")
    r.check("No immediate fracture", a0 < ac, f"a₀ = {a0_mm:g} mm, a_c = {ac*1e3:.2f} mm")
    r.check("Leak before break", ac > wall, f"a_c = {ac*1e3:.2f} mm, wall = {wall_mm:g} mm")
    af = min(ac, wall)
    r.data = {"ac": ac}
    if a0 >= af:
        r.notes.append("The starting crack is already at its final size, so there is no growth life.")
        return r
    if dk0 <= kth:
        r.step("Life", "ΔK ≤ ΔK_th", "no growth predicted")
        r.check("Life target", True, "ΔK is below the threshold")
        return r
    life = paris_cycles(a0, af, dsigma, beta, c, m)
    r.data["life"] = life
    r.step("Final crack length", "min(a_c, wall)", af * 1e3, "mm")
    r.step("Crack growth life", "N = ∫ da / (C·ΔKᵐ)", life, "cycles")
    r.check("Life target", life >= target, f"{life:.3g} cycles against {target:.3g}")
    r.notes.append("Constant geometry factor β and constant amplitude. Compression is assumed to close the crack.")

    def plot(fig):
        ax = fig.add_subplot()
        a = np.geomspace(a0, af, 300)
        ax.plot([paris_cycles(a0, x, dsigma, beta, c, m) if x > a0 else 0 for x in a], a * 1e3, color=BLUE, lw=2.5)
        ax.axhline(af * 1e3, color=RED, ls="--", label="Final crack length")
        ax.set(xlabel="Cycles", ylabel="Crack length [mm]")
        ax.legend()
        ax.grid(alpha=0.25)
    r.plot = plot
    return r


# --- fatigue ---------------------------------------------------------------

def blocks_from(text):
    out = []
    for number, line in enumerate(text.splitlines(), 1):
        words = line.split("#")[0].split()
        if not words:
            continue
        try:
            sa, sm, n = map(float, words)
        except ValueError:
            raise InputError(f"Line {number}: write amplitude, mean and cycles, for example '120 40 5000'.") from None
        if sa < 0 or n < 0 or not all(map(math.isfinite, (sa, sm, n))):
            raise InputError(f"Line {number}: amplitude and cycles cannot be negative.")
        out.append((sa, sm, n))
    if not out:
        raise InputError("Enter at least one load block.")
    return out


def history(signal, kt, q, su, a, b, endurance, repeat, target):
    """Rainflow counting with fatpack, then the same damage rule as for the load blocks."""
    try:
        values = np.array([float(v) for v in signal.replace(",", " ").replace(";", " ").split()])
    except ValueError:
        raise InputError("Write the stress values one after the other, for example 0 120 -30 90.") from None
    if not 3 <= len(values) <= 200_000 or not np.all(np.isfinite(values)):
        raise InputError("Write at least 3 stress values, and not more than 200 000.")
    if np.ptp(values) == 0:
        raise InputError("The stress never changes, so there is no fatigue.")
    # Start and end at the highest value: the history repeats, so every range closes to a full cycle.
    top = int(np.argmax(values))
    values = np.concatenate([values[top:], values[:top + 1]])
    turns, _ = fatpack.find_reversals(values, k=512)
    cycles, rest = fatpack.find_rainflow_cycles(turns)
    joined = fatpack.concatenate_reversals(rest, rest)
    more, _ = fatpack.find_rainflow_cycles(joined)
    pairs = np.array([c for c in (cycles, more) if len(c)] and np.concatenate([c for c in (cycles, more) if len(c)]))
    if not len(pairs):
        raise InputError("No complete cycle was found. Write a longer history.")
    amplitude, mean = np.abs(np.diff(pairs, axis=1)[:, 0]) / 2, pairs.mean(axis=1)
    kf = 1 + q * (kt - 1)
    if kf * amplitude.max() + max(values.max(), 0) >= su:
        raise InputError("The peak stress reaches the ultimate strength. This is static failure, not fatigue.")
    eq = kf * amplitude / (1 - np.maximum(mean, 0) / su)
    damage = np.where(eq <= endurance, 0, 1 / (eq / a)**(1 / b))
    total, worst = float(damage.sum()), int(np.argmax(damage))
    lives = math.inf if total == 0 else 1 / total
    r = Result(data={"damage": total, "amplitude": amplitude, "mean": mean, "lives": lives})
    r.step("Cycles in the history", "rainflow counting", float(len(pairs)))
    r.step("Largest stress range", "Δσ of the biggest cycle", 2 * float(amplitude.max()), "MPa")
    r.step("Fatigue notch factor", "K_f = 1 + q·(K_t − 1)", kf)
    r.step("Damage of one history", "D = Σ 1/Nᵢ", total)
    r.step("Part of the worst cycle", "its damage / D", 100 * float(damage[worst]) / total if total else 0.0, "%")
    r.step("Histories to failure", "1 / D", "unlimited" if total == 0 else lives)
    r.step("Life", "histories × length", "unlimited" if total == 0 else lives * repeat, "" if total == 0 else "hours")
    r.check("Life target", lives * repeat >= target, f"{lives * repeat:.4g} hours against {target:g}")
    r.notes.append("The history repeats again and again. Basquin curve, Goodman mean-stress correction and linear Palmgren-Miner damage. Cycles are counted with fatpack.")

    def plot(fig):
        left, right = fig.subplots(1, 2)
        left.plot(values, color=BLUE, lw=1.2)
        left.set(xlabel="Point of the history", ylabel="Stress [MPa]")
        right.scatter(mean, 2 * amplitude, s=12 + 160 * damage / (damage.max() or 1), color=RED, alpha=0.6)
        right.set(xlabel="Mean stress [MPa]", ylabel="Range [MPa]", title="Big dots do the damage")
        for ax in (left, right):
            ax.grid(alpha=0.25)
    r.plot = plot
    return r


def miner(blocks, kt, q, su, a, b, endurance, target):
    kf = 1 + q * (kt - 1)
    r = Result()
    r.step("Fatigue notch factor", "K_f = 1 + q·(K_t − 1)", kf)
    damage, points = 0.0, []
    for i, (sa, sm, n) in enumerate(blocks_from(blocks), 1):
        if sm >= su:
            raise InputError(f"Block {i}: mean stress is at or above the ultimate strength.")
        eq = kf * sa / (1 - max(sm, 0) / su)
        if kf * sa + max(sm, 0) >= su:
            raise InputError(f"Block {i}: peak stress reaches the ultimate strength. This is static failure, not fatigue.")
        life = math.inf if eq <= endurance else (eq / a)**(1 / b)
        damage += n / life
        points.append((life, eq))
        r.step(f"Block {i}: equivalent amplitude", "K_f·σ_a / (1 − σ_m/S_u)", eq, "MPa")
        r.step(f"Block {i}: cycles to failure", "N = (σ_a,eq / A)^(1/b)", "no damage" if math.isinf(life) else life, "" if math.isinf(life) else "cycles")
    repeats = math.inf if damage == 0 else 1 / damage
    r.step("Damage per sequence", "D = Σ nᵢ / Nᵢ", damage)
    r.step("Sequences to failure", "1 / D", "unlimited" if damage == 0 else repeats)
    r.check("Life target", repeats >= target, f"{repeats:.4g} sequences against {target:g}")
    r.notes.append("Basquin curve, Goodman mean-stress correction and linear Palmgren-Miner damage. Load order is ignored. "
                   "Compressive mean stress is given no benefit.")
    r.data = {"damage": damage, "kf": kf}

    def plot(fig):
        ax = fig.add_subplot()
        n = np.geomspace(1e3, 1e8, 300)
        ax.loglog(n, np.maximum(a * n**b, endurance), color=BLUE, lw=2.5, label="S-N curve")
        for i, (life, eq) in enumerate(points, 1):
            ax.scatter([min(life, 1e8)], [eq], color=RED, zorder=3)
            ax.annotate(f"block {i}", (min(life, 1e8), eq), textcoords="offset points", xytext=(6, 6))
        ax.set(xlabel="Cycles", ylabel="Stress amplitude [MPa]")
        ax.legend()
        ax.grid(alpha=0.25, which="both")
    r.plot = plot
    return r


def sines(a1, a2, a3, m1, m2, m3, alpha, limit, factor):
    va = math.sqrt(((a1 - a2)**2 + (a2 - a3)**2 + (a3 - a1)**2) / 2)
    mean = m1 + m2 + m3
    eq = va + alpha * mean
    r = Result(data={"eq": eq})
    r.step("Alternating von Mises stress", "√(½[(σ₁−σ₂)² + (σ₂−σ₃)² + (σ₃−σ₁)²])", va, "MPa")
    r.step("Sum of mean principal stresses", "I₁,m = σ₁,m + σ₂,m + σ₃,m", mean, "MPa")
    r.step("Sines equivalent stress", "σ_S = σ_a,VM + α·I₁,m", eq, "MPa")
    if eq > 0:
        r.step("Safety factor", "σ_f,−1 / σ_S", limit / eq)
    r.check("Infinite life", eq <= limit / factor, f"{eq:.1f} MPa against {limit/factor:.1f} MPa")
    r.notes.append("Enter signed alternating amplitudes that act in phase, with principal directions that stay fixed. "
                   "Apply notch factors before entering local stresses.")

    def plot(fig):
        ax = fig.add_subplot()
        span = max(abs(mean) * 1.5, limit)
        i1 = np.linspace(-span, span, 50)
        ax.plot(i1, limit / factor - alpha * i1, color=BLUE, lw=2.5, label="Allowable line")
        ax.scatter([mean], [va], color=RED, zorder=3, label="Your point")
        ax.set(xlabel="Mean stress sum I₁,m [MPa]", ylabel="Alternating von Mises [MPa]", ylim=(0, None))
        ax.legend()
        ax.grid(alpha=0.25)
    r.plot = plot
    return r


# --- press fit -------------------------------------------------------------

def fit_pressure(interference, d, di, de, eh, es, nuh, nus):
    """Contact pressure from diametral interference (Lamé thick cylinders)."""
    hub = ((de**2 + d**2) / (de**2 - d**2) + nuh) / eh
    shaft = ((d**2 + di**2) / (d**2 - di**2) - nus) / es
    return interference / (d * (hub + shaft))


def press_fit(d, di, de, length, imin, imax, eh, es, nuh, nus, mu, torque, axial, sy, factor):
    if not di < d < de:
        raise InputError("Diameters must satisfy shaft bore < interface < hub outside diameter.")
    if imax < imin:
        raise InputError("Maximum interference is below the minimum.")
    pmin, pmax = (fit_pressure(i * 1e-3, d, di, de, eh * 1e3, es * 1e3, nuh, nus) for i in (imin, imax))
    hoop = pmax * (de**2 + d**2) / (de**2 - d**2)
    vm = math.sqrt(hoop**2 + pmax**2 + hoop * pmax)
    shaft_vm = 2 * pmax * d**2 / (d**2 - di**2) if di else pmax
    hold = mu * pmin * math.pi * d * length
    need = math.hypot(axial * 1e3, 2 * torque * 1e3 / d)
    r = Result(data={"pmin": pmin, "pmax": pmax, "hoop": hoop, "hold": hold})
    r.step("Contact pressure, loosest fit", "p_min from i_min (Lamé)", pmin, "MPa")
    r.step("Contact pressure, tightest fit", "p_max from i_max (Lamé)", pmax, "MPa")
    r.step("Friction capacity", "F = μ·p_min·π·d·L", hold / 1e3, "kN")
    r.step("Force to transmit", "√(N² + (2T/d)²)", need / 1e3, "kN")
    r.step("Hub hoop stress at the bore", "p_max·(d_e² + d²)/(d_e² − d²)", hoop, "MPa")
    r.step("Hub von Mises stress at the bore", "√(σ_θ² − σ_θσ_r + σ_r²), σ_r = −p", vm, "MPa")
    r.step("Largest shaft von Mises stress", "2p·d²/(d² − d_i²), or p if solid", shaft_vm, "MPa")
    r.check("No slip", hold >= factor * need, f"{hold/1e3:.1f} kN against {factor*need/1e3:.1f} kN including SF {factor:g}")
    r.check("Hub does not yield", vm <= sy, f"{vm:.0f} MPa against {sy:g} MPa")
    r.check("Shaft does not yield", shaft_vm <= sy, f"{shaft_vm:.0f} MPa against {sy:g} MPa")
    r.notes.append("Slip uses the smallest interference, stress uses the largest. Plane stress, elastic, at rest: "
                   "centrifugal loosening, roughness loss and edge fretting are not included.")

    def plot(fig):
        ax = fig.add_subplot()
        x = np.linspace(d / 2, de / 2, 200)
        k = pmax * (d / 2)**2 / ((de / 2)**2 - (d / 2)**2)
        ax.plot(x, k * (1 + (de / 2)**2 / x**2), color=RED, lw=2.5, label="Hub hoop stress")
        ax.plot(x, k * (1 - (de / 2)**2 / x**2), color=BLUE, lw=2.5, label="Hub radial stress")
        ax.axhline(0, color="#8a979e", lw=0.8)
        ax.set(xlabel="Radius [mm]", ylabel="Stress [MPa]", title="Hub, tightest fit")
        ax.legend()
        ax.grid(alpha=0.25)
    r.plot = plot
    return r


# --- fillet weld -----------------------------------------------------------

def weld(leg, length, normal, along, across, moment, allow, coefficient):
    throat = leg / math.sqrt(2)
    area = 2 * throat * length
    modulus = 2 * throat * length**2 / 6
    s_n, s_b = normal * 1e3 / area, moment * 1e6 / modulus
    s = abs(s_n) + abs(s_b)
    tl, tt = along * 1e3 / area, across * 1e3 / area
    eq = math.sqrt(s**2 + tl**2 + tt**2)
    limit = coefficient * allow
    r = Result(data={"eq": eq, "throat": throat})
    r.step("Throat", "a = s·sin 45°", throat, "mm")
    r.step("Throat area, two welds", "A = 2·a·L", area, "mm²")
    r.step("Normal stress on the throat", "σ⊥ = |N|/A + |M|/W, W = 2aL²/6", s, "MPa")
    r.step("Shear along the weld", "τ∥ = V∥ / A", tl, "MPa")
    r.step("Shear across the weld", "τ⊥ = V⊥ / A", tt, "MPa")
    r.step("Combined stress", "√(σ⊥² + τ⊥² + τ∥²)", eq, "MPa")
    r.step("Leg needed", "s·σ_eq / limit", leg * eq / limit, "mm")
    r.check("Weld strength", eq <= limit, f"{eq:.1f} MPa against {coefficient:g}·{allow:g} = {limit:.1f} MPa")
    r.notes.append("Static check in the style of UNI CNR 10011 with an allowable stress. Use 0.85 for S235 and 0.70 for S275 and S355. "
                   "CNR 10011 has been replaced by Eurocode 3, so use EN 1993-1-8 for real structures.")

    def plot(fig):
        ax = fig.add_subplot()
        names = ["σ⊥", "τ∥", "τ⊥", "combined"]
        ax.bar(names, [s, abs(tl), abs(tt), eq], color=[BLUE, BLUE, BLUE, INK])
        ax.axhline(limit, color=RED, ls="--", label="Limit")
        ax.set_ylabel("Stress [MPa]")
        ax.legend()
    r.plot = plot
    return r


F = Field
CALCULATORS = [
    Calculator("Column buckling", "Stability", "Find whether a column buckles or yields first, with or without an off-centre load.",
               (F("ends", "End conditions", default="Pinned - pinned", choices=tuple(ENDS), kind="choice"), F("length", "Length", "m", 3, above=0),
                F("e_gpa", "Young's modulus E", "GPa", 210, above=0), F("sy", "Yield strength", "MPa", 235, above=0),
                F("area_cm2", "Area A", "cm²", 28.5, above=0), F("i_cm4", "Smallest inertia J_min", "cm⁴", 142, above=0),
                F("c_mm", "Distance to outer fibre", "mm", 50, above=0), F("ecc_mm", "Load eccentricity", "mm", 0, minimum=0),
                F("load_kn", "Applied load", "kN", 120, minimum=0), F("factor", "Safety factor", "", 2.5, minimum=1)),
               column, "Euler and secant column formulas."),
    Calculator("Crack growth life", "Fracture", "Critical crack size, leak-before-break and remaining life with the Paris law.",
               (F("smax", "Maximum stress", "MPa", 150), F("smin", "Minimum stress", "MPa", 0), F("beta", "Geometry factor β", "", 1.12, above=0),
                F("a0_mm", "Starting crack length a₀", "mm", 1, above=0), F("wall_mm", "Wall thickness", "mm", 10, above=0),
                F("kic", "Fracture toughness K_IC", "MPa·√m", 60, above=0), F("kth", "Threshold ΔK_th", "MPa·√m", 5, minimum=0),
                F("c", "Paris C, for m/cycle and MPa·√m", "", 6.9e-12, above=0), F("m", "Paris exponent m", "", 3, above=0),
                F("target", "Target life", "cycles", 100000, minimum=0)), crack, "Linear elastic fracture mechanics; Dowling, Mechanical Behavior of Materials."),
    Calculator("Notch fatigue and Miner", "Fatigue", "Life of a notched part under a sequence of load blocks.",
               (F("blocks", "Load blocks", default="# amplitude  mean [MPa]  cycles\n90   30   1000\n140  60   50\n60   0    20000", kind="text"),
                F("kt", "Stress concentration K_t", "", 1.8, minimum=1), F("q", "Notch sensitivity q", "", 0.85, minimum=0, maximum=1),
                F("su", "Ultimate strength S_u", "MPa", 700, above=0), F("a", "Basquin constant A", "MPa", 1300, above=0),
                F("b", "Basquin exponent b", "", -0.1, minimum=-1, maximum=-0.01), F("endurance", "Endurance limit, 0 for none", "MPa", 0, minimum=0),
                F("target", "Target sequences", "", 50, minimum=0)), miner, "Basquin, Goodman and Palmgren-Miner; Dowling."),
    Calculator("Real load history", "Fatigue", "Paste stresses from a sensor or a simulation. Find the cycles in them, and the life of the part.",
               (F("signal", "Stress history, in MPa", default="0 110 20 160 -40 90 10 180 -60 70 0 130 -20 60 0 150 30 100 0", kind="text"),
                F("kt", "Stress concentration K_t", "", 1.8, minimum=1), F("q", "Notch sensitivity q", "", 0.85, minimum=0, maximum=1),
                F("su", "Ultimate strength S_u", "MPa", 700, above=0), F("a", "Basquin constant A", "MPa", 1300, above=0),
                F("b", "Basquin exponent b", "", -0.1, minimum=-1, maximum=-0.01), F("endurance", "Endurance limit, 0 for none", "MPa", 0, minimum=0),
                F("repeat", "Length of the history", "hours", 1, above=0), F("target", "Target life", "hours", 1000, minimum=0)), history, "Rainflow counting (fatpack), Basquin, Goodman and Palmgren-Miner."),
    Calculator("Multiaxial fatigue, Sines", "Fatigue", "Infinite-life check for a three-axis stress state.",
               (F("a1", "Amplitude σ₁,a", "MPa", 120), F("a2", "Amplitude σ₂,a", "MPa", 60), F("a3", "Amplitude σ₃,a", "MPa", 0),
                F("m1", "Mean σ₁,m", "MPa", 100), F("m2", "Mean σ₂,m", "MPa", 50), F("m3", "Mean σ₃,m", "MPa", 0),
                F("alpha", "Mean-stress sensitivity α", "", 0.2, minimum=0), F("limit", "Fatigue limit σ_f,−1", "MPa", 260, above=0),
                F("factor", "Safety factor", "", 1.5, minimum=1)), sines, "Sines criterion."),
    Calculator("Press fit", "Joints", "Torque capacity and stresses of a hub shrunk on a shaft.",
               (F("d", "Interface diameter d", "mm", 60, above=0), F("di", "Shaft bore d_i", "mm", 0, minimum=0), F("de", "Hub outside diameter d_e", "mm", 120, above=0),
                F("length", "Contact length L", "mm", 70, above=0), F("imin", "Minimum interference on diameter", "mm", 0.045, minimum=0),
                F("imax", "Maximum interference on diameter", "mm", 0.085, minimum=0), F("eh", "Hub modulus", "GPa", 206, above=0),
                F("es", "Shaft modulus", "GPa", 206, above=0), F("nuh", "Hub Poisson ratio", "", 0.3, minimum=0, maximum=0.5),
                F("nus", "Shaft Poisson ratio", "", 0.3, minimum=0, maximum=0.5), F("mu", "Friction coefficient", "", 0.12, above=0),
                F("torque", "Torque", "N·m", 900, minimum=0), F("axial", "Axial force", "kN", 5, minimum=0),
                F("sy", "Yield strength", "MPa", 355, above=0), F("factor", "Slip safety factor", "", 1.5, minimum=1)), press_fit, "Lamé thick-cylinder theory."),
    Calculator("Fillet weld", "Joints", "Two parallel fillet welds under tension, shear and in-plane bending.",
               (F("leg", "Weld leg s", "mm", 6, above=0), F("length", "Length of each weld", "mm", 150, above=0), F("normal", "Force normal to the plate", "kN", 40),
                F("along", "Shear along the weld", "kN", 60), F("across", "Shear across the weld", "kN", 0), F("moment", "Bending moment", "kN·m", 2),
                F("allow", "Allowable stress of base metal", "MPa", 160, above=0), F("coefficient", "Weld coefficient", "", 0.85, above=0, maximum=1)),
               weld, "UNI CNR 10011 allowable-stress method (historical)."),
]
