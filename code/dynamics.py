"""Particle dynamics, momentum and one-degree-of-freedom vibration."""
from __future__ import annotations

import math

import numpy as np
from scipy.integrate import solve_ivp

from calcsheet import Calculator, Field, InputError, Result

G = 9.80665


def collision(m1, v1, m2, v2, e, contact_ms):
    r = Result()
    if v1 <= v2:
        raise InputError("Body 1 must be faster than body 2, otherwise they never meet.")
    p = m1 * v1 + m2 * v2
    u1 = (p - m2 * e * (v1 - v2)) / (m1 + m2)
    u2 = (p + m1 * e * (v1 - v2)) / (m1 + m2)
    before = 0.5 * m1 * v1**2 + 0.5 * m2 * v2**2
    lost = before - 0.5 * m1 * u1**2 - 0.5 * m2 * u2**2
    impulse = m2 * (u2 - v2)
    r.step("Total momentum", "p = m₁v₁ + m₂v₂", p, "kg·m/s")
    r.step("Velocity of body 1 after", "(p − m₂e(v₁ − v₂)) / (m₁ + m₂)", u1, "m/s")
    r.step("Velocity of body 2 after", "(p + m₁e(v₁ − v₂)) / (m₁ + m₂)", u2, "m/s")
    r.step("Impulse on body 2", "J = m₂(v₂' − v₂)", impulse, "N·s")
    r.step("Average contact force", "F = J / Δt", impulse / (contact_ms * 1e-3) / 1e3, "kN")
    r.step("Kinetic energy lost", "T₁ − T₂", lost, "J")
    r.check("Momentum conserved", math.isclose(p, m1*u1 + m2*u2, rel_tol=1e-9, abs_tol=1e-9), f"{m1*u1 + m2*u2:.5g} kg·m/s after impact")
    r.notes.append("Direct central impact on one line. External impulses during contact are neglected.")
    r.data = {"u1": u1, "u2": u2, "lost": lost}

    def plot(fig):
        ax = fig.add_subplot()
        t = np.array([-1, 0, 1])
        for before_v, after_v, name, color in ((v1, u1, "Body 1", "#0d6e8c"), (v2, u2, "Body 2", "#c4472b")):
            ax.plot(t, [-before_v, 0, after_v], label=name, color=color, lw=2.5)
        ax.axvline(0, color="#8a979e", ls=":")
        ax.set(xlabel="Time from impact [s]", ylabel="Position [m]", title="Motion before and after impact")
        ax.legend()
        ax.grid(alpha=0.25)
    r.plot = plot
    return r


def projectile(speed, angle, height, mass, diameter, cd, rho):
    a = math.radians(angle)
    vx, vy = speed * math.cos(a), speed * math.sin(a)
    flight = (vy + math.sqrt(vy**2 + 2 * G * height)) / G
    drag = 0.5 * rho * cd * math.pi * (diameter * 1e-3)**2 / 4 / mass

    def rhs(_t, s):
        v = math.hypot(s[2], s[3])
        return [s[2], s[3], -drag * v * s[2], -G - drag * v * s[3]]
    ground = lambda _t, s: s[1]
    ground.terminal, ground.direction = True, -1
    sol = solve_ivp(rhs, (0, 1.5 * flight + 1), [0, height, vx, vy], events=ground, rtol=1e-9, atol=1e-9, max_step=max(flight / 200, 1e-3))
    if not sol.t_events[0].size:
        raise InputError("The projectile does not land. Check speed, angle and height.")
    r = Result(data={"range_vacuum": vx * flight, "range_drag": float(sol.y[0, -1])})
    r.step("Flight time without drag", "(v_y + √(v_y² + 2gh)) / g", flight, "s")
    r.step("Range without drag", "v_x·t", vx * flight, "m")
    r.step("Highest point without drag", "h + v_y² / 2g", height + max(vy, 0)**2 / (2 * G), "m")
    r.step("Flight time with drag", "m·a = −½ρC_dA|v|v − mg", float(sol.t[-1]), "s")
    r.step("Range with drag", "integrated numerically", float(sol.y[0, -1]), "m")
    r.step("Impact speed with drag", "√(v_x² + v_y²)", float(math.hypot(sol.y[2, -1], sol.y[3, -1])), "m/s")
    r.notes.append("Quadratic drag with constant C_d. Wind, spin and lift are neglected.")

    def plot(fig):
        ax = fig.add_subplot()
        t = np.linspace(0, flight, 200)
        ax.plot(vx * t, height + vy * t - G * t**2 / 2, "--", color="#8a979e", label="No drag")
        ax.plot(sol.y[0], sol.y[1], color="#0d6e8c", lw=2.5, label="With drag")
        ax.set(xlabel="Distance [m]", ylabel="Height [m]")
        ax.legend()
        ax.grid(alpha=0.25)
    r.plot = plot
    return r


def incline(mass, angle, mus, muk, force, distance):
    if muk > mus:
        raise InputError("Kinetic friction cannot be larger than static friction.")
    a = math.radians(angle)
    normal, weight = mass * G * math.cos(a), mass * G * math.sin(a)
    drive = force - weight
    limit = mus * normal
    r = Result()
    r.step("Normal force", "N = m·g·cos θ", normal, "N")
    r.step("Weight along the slope", "m·g·sin θ", weight, "N")
    r.step("Largest static friction", "μₛ·N", limit, "N")
    r.step("Net driving force, up the slope", "F − m·g·sin θ", drive, "N")
    moves = abs(drive) > limit
    acc = 0.0 if not moves else (drive - math.copysign(muk * normal, drive)) / mass
    r.step("Friction force, up the slope", "balances the drive, or μₖ·N opposing motion", -drive if not moves else -math.copysign(muk * normal, drive), "N")
    r.step("Acceleration, up the slope", "a = ΣF / m", acc, "m/s²")
    if moves:
        r.step(f"Speed after {distance:g} m from rest", "v = √(2·|a|·s)", math.sqrt(2 * abs(acc) * distance), "m/s")
    r.step("Slope angle where it slips alone", "θ = atan μₛ", math.degrees(math.atan(mus)), "deg")
    r.check("Stays at rest", not moves, "friction is enough" if not moves else f"it moves {'up' if drive > 0 else 'down'} the slope")
    r.data = {"a": acc}

    def plot(fig):
        ax = fig.add_subplot()
        names = ["Applied force", "Weight along slope", "Friction"]
        values = [force, -weight, -drive if not moves else -math.copysign(muk * normal, drive)]
        ax.barh(names, values, color=["#0d6e8c", "#c4472b", "#17242d"])
        ax.axvspan(-limit, limit, color="#0d6e8c", alpha=0.08, label="Static friction range")
        ax.axvline(0, color="#8a979e", lw=0.8)
        ax.set(xlabel="Force, up the slope positive [N]")
        ax.legend()
    r.plot = plot
    return r


def vibration(m, k, c, x0, v0, f0, freq):
    wn, crit = math.sqrt(k / m), 2 * math.sqrt(k * m)
    zeta, w = c / crit, 2 * math.pi * freq
    ratio = w / wn
    denominator = math.hypot(1 - ratio**2, 2 * zeta * ratio)
    r = Result(data={"zeta": zeta, "wn": wn})
    r.step("Natural frequency", "fₙ = √(k/m) / 2π", wn / 2 / math.pi, "Hz")
    r.step("Critical damping", "c_c = 2√(k·m)", crit, "N·s/m")
    r.step("Damping ratio", "ζ = c / c_c", zeta)
    if zeta < 1:
        r.step("Damped frequency", "f_d = fₙ√(1 − ζ²)", wn * math.sqrt(1 - zeta**2) / 2 / math.pi, "Hz")
    r.step("Frequency ratio", "r = f / fₙ", ratio)
    if f0 and denominator < 1e-12:
        raise InputError("Undamped resonance: the amplitude grows without limit. Add damping or change the frequency.")
    if f0:
        r.step("Dynamic amplification", "1 / √((1 − r²)² + (2ζr)²)", 1 / denominator)
        r.step("Steady-state amplitude", "(F₀/k)·amplification", 1e3 * f0 / k / denominator, "mm")
        r.data["amplitude"] = f0 / k / denominator
    r.check("Away from resonance", not f0 or abs(ratio - 1) > 0.2, f"frequency ratio {ratio:.2f}; the band 0.8 to 1.2 is flagged")
    r.notes.append("Linear spring and viscous damper with a harmonic force F₀·sin(2πft).")
    cycles = max(12 * 2 * math.pi / wn, 6 / freq if f0 and freq else 0)
    sol = solve_ivp(lambda t, s: [s[1], (f0 * math.sin(w * t) - c * s[1] - k * s[0]) / m], (0, cycles), [x0 * 1e-3, v0],
                    t_eval=np.linspace(0, cycles, 1200), rtol=1e-8, atol=1e-11)

    def plot(fig):
        a, b = fig.subplots(1, 2)
        a.plot(sol.t, sol.y[0] * 1e3, color="#0d6e8c")
        a.set(xlabel="Time [s]", ylabel="x [mm]", title="Response")
        q = np.linspace(0, 3, 600)
        with np.errstate(divide="ignore"):
            b.plot(q, np.minimum(1 / np.hypot(1 - q**2, 2 * zeta * q), 20), color="#17242d")
        b.axvline(ratio, color="#c4472b", ls="--")
        b.set(xlabel="Frequency ratio r", ylabel="Amplification", title="Your operating point (red)", xlim=(0, 3))
        for ax in (a, b):
            ax.grid(alpha=0.25)
    r.plot = plot
    return r


CALCULATORS = [
    Calculator("Momentum and impact", "Dynamics", "Two bodies collide on a line. Find speeds, impulse and lost energy.",
               (Field("m1", "Mass 1", "kg", 1200, above=0), Field("v1", "Velocity 1", "m/s", 15), Field("m2", "Mass 2", "kg", 900, above=0),
                Field("v2", "Velocity 2", "m/s", 5), Field("e", "Restitution e (0 plastic, 1 elastic)", "", 0.3, minimum=0, maximum=1),
                Field("contact_ms", "Contact time", "ms", 100, above=0)), collision, "Hibbeler, Engineering Mechanics: Dynamics, impulse and momentum."),
    Calculator("Projectile with drag", "Dynamics", "Compare the textbook parabola with a flight that includes air resistance.",
               (Field("speed", "Launch speed", "m/s", 40, above=0), Field("angle", "Launch angle", "deg", 45, minimum=-89, maximum=89),
                Field("height", "Launch height", "m", 1.5, minimum=0), Field("mass", "Mass", "kg", 0.145, above=0),
                Field("diameter", "Diameter", "mm", 73, above=0), Field("cd", "Drag coefficient", "", 0.35, minimum=0),
                Field("rho", "Air density", "kg/m³", 1.225, minimum=0)), projectile, "Newton's second law with quadratic drag."),
    Calculator("Block on an incline", "Dynamics", "Static and kinetic friction with a force along the slope.",
               (Field("mass", "Mass", "kg", 50, above=0), Field("angle", "Slope angle", "deg", 25, minimum=0, maximum=89),
                Field("mus", "Static friction μₛ", "", 0.35, minimum=0), Field("muk", "Kinetic friction μₖ", "", 0.25, minimum=0),
                Field("force", "Force up the slope", "N", 0), Field("distance", "Travel distance", "m", 5, minimum=0)), incline, "Coulomb friction."),
    Calculator("Vibration, one mass", "Dynamics", "Free and forced response of a mass, spring and damper.",
               (Field("m", "Mass", "kg", 10, above=0), Field("k", "Stiffness", "N/m", 4000, above=0), Field("c", "Damping", "N·s/m", 20, minimum=0),
                Field("x0", "Start displacement", "mm", 10), Field("v0", "Start velocity", "m/s", 0), Field("f0", "Force amplitude", "N", 15, minimum=0),
                Field("freq", "Force frequency", "Hz", 2, minimum=0)), vibration, "Linear vibration of one-degree-of-freedom systems."),
]
