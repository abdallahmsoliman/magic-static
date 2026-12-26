# Worked examples

Each calculator run with its starting values. The app's **Export report** button writes the same kind of sheet for your own numbers.

## Bridge truss

![Bridge truss](../assets/bridge-truss.png)

Size a Pratt, Howe or Warren bridge truss under a deck load and see which members pull and which push.

### Inputs

| Input | Value |
|---|---|
| Truss type | Pratt  |
| Span | 24 m |
| Height | 4 m |
| Number of panels | 6  |
| Deck load on this truss | 20 kN/m |
| Young's modulus E | 210 GPa |
| Member area A | 60 cm² |
| Weak-axis inertia I | 2000 cm⁴ |
| Allowable stress | 160 MPa |
| Density, for the own weight | 7850 kg/m³ |

### Calculation

| Quantity | Formula | Result |
|---|---|---|
| Static indeterminacy | m + r − 2j | 0 (determinate) |
| Own weight of the truss | Σ ρ·A·L·g | 43.391 kN |
| Reaction at B0 | R = K·u − F | (0, 261.7) kN |
| Reaction at B6 | R = K·u − F | (0, 261.7) kN |
| Largest tension, B2-B3 | N = (EA/L)·ΔL | 351.7 kN |
| Largest compression, T3-T4 | N = (EA/L)·ΔL | -395.78 kN |
| Largest stress | σ = \|N\| / A | 65.963 MPa |
| Lowest buckling factor, T5-B6 | π²EI / (L²·\|N\|) | 4.1737 |
| Largest displacement, node T3 | K·u = F | 13.578 mm |

### Checks

- **PASS** Member strength: 66.0 MPa against 160 MPa allowable
- **PASS** Member buckling: lowest load factor 4.17 (pinned ends, no safety factor)

### Assumptions and notes

- The dotted outline is the deflected shape, scaled up. Pin-jointed, linear elastic members of one section. The own weight is put on the nodes. Write 0 as the density to leave it out.

Reference: Direct stiffness method; Hibbeler, Structural Analysis.

## Custom truss

![Custom truss](../assets/custom-truss.png)

Describe any plane truss line by line. Statically indeterminate trusses work too.

### Inputs

| Input | Value |
|---|---|
| Model | # node name x y  [m]<br>node A 0 0<br>node B 4 0<br>node C 8 0<br>node D 2 3<br>node E 6 3<br>member A B<br>member B C<br>member D E<br>member A D<br>member D B<br>member B E<br>member E C<br>support A pin<br>support C rollerx<br># load node Fx Fy  [kN]<br>load B 0 -60<br>load D 10 0  |
| Young's modulus E | 210 GPa |
| Member area A | 60 cm² |
| Weak-axis inertia I | 2000 cm⁴ |
| Allowable stress | 160 MPa |
| Density, for the own weight | 7850 kg/m³ |

### Calculation

| Quantity | Formula | Result |
|---|---|---|
| Static indeterminacy | m + r − 2j | 0 (determinate) |
| Own weight of the truss | Σ ρ·A·L·g | 12.204 kN |
| Reaction at A | R = K·u − F | (-10, 32.35) kN |
| Reaction at C | R = K·u − F | (0, 39.85) kN |
| Largest tension, B-E | N = (EA/L)·ΔL | 42.673 kN |
| Largest compression, D-E | N = (EA/L)·ΔL | -49.068 kN |
| Largest stress | σ = \|N\| / A | 8.178 MPa |
| Lowest buckling factor, D-E | π²EI / (L²·\|N\|) | 52.8 |
| Largest displacement, node B | K·u = F | 0.44666 mm |

### Checks

- **PASS** Member strength: 8.2 MPa against 160 MPa allowable
- **PASS** Member buckling: lowest load factor 52.80 (pinned ends, no safety factor)

### Assumptions and notes

- The dotted outline is the deflected shape, scaled up. Pin-jointed, linear elastic members of one section. The own weight is put on the nodes. Write 0 as the density to leave it out.

Reference: Direct stiffness method; Hibbeler, Structural Analysis.

## Beam

![Beam](../assets/beam.png)

Reactions, shear, moment and deflection for four common supports.

### Inputs

| Input | Value |
|---|---|
| Supports | Simply supported  |
| Length | 6 m |
| Point load, downward | 20 kN |
| Point load position | 2 m |
| Distributed load, downward | 5 kN/m |
| Own weight of the beam | 42.2 kg/m |
| Applied moment, anticlockwise | 0 kN·m |
| Moment position | 3 m |
| Young's modulus E | 210 GPa |
| Second moment of area I | 8356 cm⁴ |
| Section depth h | 300 mm |
| Allowable stress | 160 MPa |
| Deflection limit, span divided by | 300  |

### Calculation

| Quantity | Formula | Result |
|---|---|---|
| Left reaction | R = K·u − F | 29.575 kN |
| Right reaction | R = K·u − F | 22.908 kN |
| Largest shear, x = 0 m | V(x) from equilibrium | 29.575 kN |
| Largest moment, x = 2 m | M(x) from equilibrium | 48.322 kN·m |
| Largest bending stress | σ = M·(h/2) / I | 86.744 MPa |
| Largest deflection, x = 2.88 m | EI·v'''' = −w | -9.5951 mm |
| Own weight of the beam | m·g·L | 2.483 kN |

### Checks

- **PASS** Bending strength: 86.7 MPa against 160 MPa
- **PASS** Deflection: 9.60 mm against L/300 = 20.00 mm

### Assumptions and notes

- Slender beam (no shear deformation), constant section, small deflections. Sagging moment is positive.

Reference: Euler-Bernoulli beam theory; Hibbeler, Mechanics of Materials.

## Long beam

![Long beam](../assets/long-beam.png)

Put as many supports and loads as you want on one beam, line by line.

### Inputs

| Input | Value |
|---|---|
| Model | # support x   or   fixed x      [m]<br>support 0<br>support 5<br>support 11<br># load x force                  [kN]<br>load 8 30<br># spread from to force          [kN/m]<br>spread 0 5 12  |
| Length | 11 m |
| Own weight of the beam | 42.2 kg/m |
| Young's modulus E | 210 GPa |
| Second moment of area I | 8356 cm⁴ |
| Section depth h | 300 mm |
| Allowable stress | 160 MPa |
| Deflection limit, span divided by | 300  |

### Calculation

| Quantity | Formula | Result |
|---|---|---|
| Reaction at x = 0 m | R = K·u − F | 23.623 kN |
| Reaction at x = 5 m | R = K·u − F | 60.864 kN |
| Reaction at x = 11 m | R = K·u − F | 10.065 kN |
| Own weight of the beam | m·g·L | 4.5522 kN |
| Largest shear, x = 5 m | V(x) from equilibrium | -38.446 kN |
| Largest moment, x = 5 m | M(x) from equilibrium | -37.058 kN·m |
| Largest bending stress | σ = M·(h/2) / I | 66.524 MPa |
| Largest deflection, x = 8.33 m | EI·v'''' = −w | -3.429 mm |

### Checks

- **PASS** Bending strength: 66.5 MPa against 160 MPa
- **PASS** Deflection: 3.43 mm between x = 5 m and x = 11 m, limit 20.00 mm
- **PASS** Beam stays on its supports: every support pushes up

### Assumptions and notes

- Slender beam (no shear deformation), constant section, small deflections. Sagging moment is positive. The supports do not sink.

Reference: Euler-Bernoulli beam theory; Hibbeler, Structural Analysis.

## Momentum and impact

![Momentum and impact](../assets/momentum-and-impact.png)

Two bodies collide on a line. Find speeds, impulse and lost energy.

### Inputs

| Input | Value |
|---|---|
| Mass 1 | 1200 kg |
| Velocity 1 | 15 m/s |
| Mass 2 | 900 kg |
| Velocity 2 | 5 m/s |
| Restitution e (0 plastic, 1 elastic) | 0.3  |
| Contact time | 100 ms |

### Calculation

| Quantity | Formula | Result |
|---|---|---|
| Total momentum | p = m₁v₁ + m₂v₂ | 22500 kg·m/s |
| Velocity of body 1 after | (p − m₂e(v₁ − v₂)) / (m₁ + m₂) | 9.4286 m/s |
| Velocity of body 2 after | (p + m₁e(v₁ − v₂)) / (m₁ + m₂) | 12.429 m/s |
| Impulse on body 2 | J = m₂(v₂' − v₂) | 6685.7 N·s |
| Average contact force | F = J / Δt | 66.857 kN |
| Kinetic energy lost | T₁ − T₂ | 23400 J |

### Checks

- **PASS** Momentum conserved: 22500 kg·m/s after impact

### Assumptions and notes

- Direct central impact on one line. External impulses during contact are neglected.

Reference: Hibbeler, Engineering Mechanics: Dynamics, impulse and momentum.

## Projectile with drag

![Projectile with drag](../assets/projectile-with-drag.png)

Compare the textbook parabola with a flight that includes air resistance.

### Inputs

| Input | Value |
|---|---|
| Launch speed | 40 m/s |
| Launch angle | 45 deg |
| Launch height | 1.5 m |
| Mass | 0.145 kg |
| Diameter | 73 mm |
| Drag coefficient | 0.35  |
| Air density | 1.225 kg/m³ |

### Calculation

| Quantity | Formula | Result |
|---|---|---|
| Flight time without drag | (v_y + √(v_y² + 2gh)) / g | 5.8209 s |
| Range without drag | v_x·t | 164.64 m |
| Highest point without drag | h + v_y² / 2g | 42.289 m |
| Flight time with drag | m·a = −½ρC_dA\|v\|v − mg | 4.9773 s |
| Range with drag | integrated numerically | 96.701 m |
| Impact speed with drag | √(v_x² + v_y²) | 25.755 m/s |

### Assumptions and notes

- Quadratic drag with constant C_d. Wind, spin and lift are neglected.

Reference: Newton's second law with quadratic drag.

## Block on an incline

![Block on an incline](../assets/block-on-an-incline.png)

Static and kinetic friction with a force along the slope.

### Inputs

| Input | Value |
|---|---|
| Mass | 50 kg |
| Slope angle | 25 deg |
| Static friction μₛ | 0.35  |
| Kinetic friction μₖ | 0.25  |
| Force up the slope | 0 N |
| Travel distance | 5 m |

### Calculation

| Quantity | Formula | Result |
|---|---|---|
| Normal force | N = m·g·cos θ | 444.39 N |
| Weight along the slope | m·g·sin θ | 207.22 N |
| Largest static friction | μₛ·N | 155.54 N |
| Net driving force, up the slope | F − m·g·sin θ | -207.22 N |
| Friction force, up the slope | balances the drive, or μₖ·N opposing motion | 111.1 N |
| Acceleration, up the slope | a = ΣF / m | -1.9225 m/s² |
| Speed after 5 m from rest | v = √(2·\|a\|·s) | 4.3846 m/s |
| Slope angle where it slips alone | θ = atan μₛ | 19.29 deg |

### Checks

- **FAIL** Stays at rest: it moves down the slope

Reference: Coulomb friction.

## Vibration, one mass

![Vibration, one mass](../assets/vibration-one-mass.png)

Free and forced response of a mass, spring and damper.

### Inputs

| Input | Value |
|---|---|
| Mass | 10 kg |
| Stiffness | 4000 N/m |
| Damping | 20 N·s/m |
| Start displacement | 10 mm |
| Start velocity | 0 m/s |
| Force amplitude | 15 N |
| Force frequency | 2 Hz |

### Calculation

| Quantity | Formula | Result |
|---|---|---|
| Natural frequency | fₙ = √(k/m) / 2π | 3.1831 Hz |
| Critical damping | c_c = 2√(k·m) | 400 N·s/m |
| Damping ratio | ζ = c / c_c | 0.05 |
| Damped frequency | f_d = fₙ√(1 − ζ²) | 3.1791 Hz |
| Frequency ratio | r = f / fₙ | 0.62832 |
| Dynamic amplification | 1 / √((1 − r²)² + (2ζr)²) | 1.6435 |
| Steady-state amplitude | (F₀/k)·amplification | 6.163 mm |

### Checks

- **PASS** Away from resonance: frequency ratio 0.63; the band 0.8 to 1.2 is flagged

### Assumptions and notes

- Linear spring and viscous damper with a harmonic force F₀·sin(2πft).

Reference: Linear vibration of one-degree-of-freedom systems.

## Column buckling

![Column buckling](../assets/column-buckling.png)

Find whether a column buckles or yields first, with or without an off-centre load.

### Inputs

| Input | Value |
|---|---|
| End conditions | Pinned - pinned  |
| Length | 3 m |
| Young's modulus E | 210 GPa |
| Yield strength | 235 MPa |
| Area A | 28.5 cm² |
| Smallest inertia J_min | 142 cm⁴ |
| Distance to outer fibre | 50 mm |
| Load eccentricity | 0 mm |
| Applied load | 120 kN |
| Safety factor | 2.5  |

### Calculation

| Quantity | Formula | Result |
|---|---|---|
| Effective length | L₀ = β·L, β = 1 | 3 m |
| Radius of gyration | ρ = √(J_min / A) | 22.321 mm |
| Slenderness | λ = L₀ / ρ | 134.4 |
| Euler critical load | P_cr = π²·E·J_min / L₀² | 327.01 kN |
| Yield load | P_y = σ_y·A | 669.75 kN |
| Allowable load | P_lim / SF | 130.81 kN |

### Checks

- **PASS** Column capacity: 120 kN against 130.8 kN

### Assumptions and notes

- Governed by elastic buckling. Enter the weaker of the two section inertias. Inelastic buckling between the two limits is not modelled.

Reference: Euler and secant column formulas.

## Crack growth life

![Crack growth life](../assets/crack-growth-life.png)

Critical crack size, leak-before-break and remaining life with the Paris law.

### Inputs

| Input | Value |
|---|---|
| Maximum stress | 150 MPa |
| Minimum stress | 0 MPa |
| Geometry factor β | 1.12  |
| Starting crack length a₀ | 1 mm |
| Wall thickness | 10 mm |
| Fracture toughness K_IC | 60 MPa·√m |
| Threshold ΔK_th | 5 MPa·√m |
| Paris C, for m/cycle and MPa·√m | 6.9e-12  |
| Paris exponent m | 3  |
| Target life | 100000 cycles |

### Calculation

| Quantity | Formula | Result |
|---|---|---|
| Effective stress range | Δσ = σ_max − max(σ_min, 0) | 150 MPa |
| K at the start | K_max = β·σ_max·√(πa₀) | 9.4164 MPa·√m |
| ΔK at the start | ΔK = β·Δσ·√(πa₀) | 9.4164 MPa·√m |
| Critical crack length | a_c = (K_IC / (β·σ_max))² / π | 40.601 mm |
| Final crack length | min(a_c, wall) | 10 mm |
| Crack growth life | N = ∫ da / (C·ΔKᵐ) | 2.3738e+05 cycles |

### Checks

- **PASS** No immediate fracture: a₀ = 1 mm, a_c = 40.60 mm
- **PASS** Leak before break: a_c = 40.60 mm, wall = 10 mm
- **PASS** Life target: 2.37e+05 cycles against 1e+05

### Assumptions and notes

- Constant geometry factor β and constant amplitude. Compression is assumed to close the crack.

Reference: Linear elastic fracture mechanics; Dowling, Mechanical Behavior of Materials.

## Notch fatigue and Miner

![Notch fatigue and Miner](../assets/notch-fatigue-and-miner.png)

Life of a notched part under a sequence of load blocks.

### Inputs

| Input | Value |
|---|---|
| Load blocks | # amplitude  mean [MPa]  cycles<br>90   30   1000<br>140  60   50<br>60   0    20000  |
| Stress concentration K_t | 1.8  |
| Notch sensitivity q | 0.85  |
| Ultimate strength S_u | 700 MPa |
| Basquin constant A | 1300 MPa |
| Basquin exponent b | -0.1  |
| Endurance limit, 0 for none | 0 MPa |
| Target sequences | 50  |

### Calculation

| Quantity | Formula | Result |
|---|---|---|
| Fatigue notch factor | K_f = 1 + q·(K_t − 1) | 1.68 |
| Block 1: equivalent amplitude | K_f·σ_a / (1 − σ_m/S_u) | 157.97 MPa |
| Block 1: cycles to failure | N = (σ_a,eq / A)^(1/b) | 1.4246e+09 cycles |
| Block 2: equivalent amplitude | K_f·σ_a / (1 − σ_m/S_u) | 257.25 MPa |
| Block 2: cycles to failure | N = (σ_a,eq / A)^(1/b) | 1.0861e+07 cycles |
| Block 3: equivalent amplitude | K_f·σ_a / (1 − σ_m/S_u) | 100.8 MPa |
| Block 3: cycles to failure | N = (σ_a,eq / A)^(1/b) | 1.273e+11 cycles |
| Damage per sequence | D = Σ nᵢ / Nᵢ | 5.4626e-06 |
| Sequences to failure | 1 / D | 1.8306e+05 |

### Checks

- **PASS** Life target: 1.831e+05 sequences against 50

### Assumptions and notes

- Basquin curve, Goodman mean-stress correction and linear Palmgren-Miner damage. Load order is ignored. Compressive mean stress is given no benefit.

Reference: Basquin, Goodman and Palmgren-Miner; Dowling.

## Real load history

![Real load history](../assets/real-load-history.png)

Paste stresses from a sensor or a simulation. Find the cycles in them, and the life of the part.

### Inputs

| Input | Value |
|---|---|
| Stress history, in MPa | 0 110 20 160 -40 90 10 180 -60 70 0 130 -20 60 0 150 30 100 0  |
| Stress concentration K_t | 1.8  |
| Notch sensitivity q | 0.85  |
| Ultimate strength S_u | 700 MPa |
| Basquin constant A | 1300 MPa |
| Basquin exponent b | -0.1  |
| Endurance limit, 0 for none | 0 MPa |
| Length of the history | 1 hours |
| Target life | 1000 hours |

### Calculation

| Quantity | Formula | Result |
|---|---|---|
| Cycles in the history | rainflow counting | 9 |
| Largest stress range | Δσ of the biggest cycle | 240 MPa |
| Fatigue notch factor | K_f = 1 + q·(K_t − 1) | 1.68 |
| Damage of one history | D = Σ 1/Nᵢ | 2.3236e-08 |
| Part of the worst cycle | its damage / D | 84.817 % |
| Histories to failure | 1 / D | 4.3036e+07 |
| Life | histories × length | 4.3036e+07 hours |

### Checks

- **PASS** Life target: 4.304e+07 hours against 1000

### Assumptions and notes

- The history repeats again and again. Basquin curve, Goodman mean-stress correction and linear Palmgren-Miner damage. Cycles are counted with fatpack.

Reference: Rainflow counting (fatpack), Basquin, Goodman and Palmgren-Miner.

## Multiaxial fatigue, Sines

![Multiaxial fatigue, Sines](../assets/multiaxial-fatigue-sines.png)

Infinite-life check for a three-axis stress state.

### Inputs

| Input | Value |
|---|---|
| Amplitude σ₁,a | 120 MPa |
| Amplitude σ₂,a | 60 MPa |
| Amplitude σ₃,a | 0 MPa |
| Mean σ₁,m | 100 MPa |
| Mean σ₂,m | 50 MPa |
| Mean σ₃,m | 0 MPa |
| Mean-stress sensitivity α | 0.2  |
| Fatigue limit σ_f,−1 | 260 MPa |
| Safety factor | 1.5  |

### Calculation

| Quantity | Formula | Result |
|---|---|---|
| Alternating von Mises stress | √(½[(σ₁−σ₂)² + (σ₂−σ₃)² + (σ₃−σ₁)²]) | 103.92 MPa |
| Sum of mean principal stresses | I₁,m = σ₁,m + σ₂,m + σ₃,m | 150 MPa |
| Sines equivalent stress | σ_S = σ_a,VM + α·I₁,m | 133.92 MPa |
| Safety factor | σ_f,−1 / σ_S | 1.9414 |

### Checks

- **PASS** Infinite life: 133.9 MPa against 173.3 MPa

### Assumptions and notes

- Enter signed alternating amplitudes that act in phase, with principal directions that stay fixed. Apply notch factors before entering local stresses.

Reference: Sines criterion.

## Press fit

![Press fit](../assets/press-fit.png)

Torque capacity and stresses of a hub shrunk on a shaft.

### Inputs

| Input | Value |
|---|---|
| Interface diameter d | 60 mm |
| Shaft bore d_i | 0 mm |
| Hub outside diameter d_e | 120 mm |
| Contact length L | 70 mm |
| Minimum interference on diameter | 0.045 mm |
| Maximum interference on diameter | 0.085 mm |
| Hub modulus | 206 GPa |
| Shaft modulus | 206 GPa |
| Hub Poisson ratio | 0.3  |
| Shaft Poisson ratio | 0.3  |
| Friction coefficient | 0.12  |
| Torque | 900 N·m |
| Axial force | 5 kN |
| Yield strength | 355 MPa |
| Slip safety factor | 1.5  |

### Calculation

| Quantity | Formula | Result |
|---|---|---|
| Contact pressure, loosest fit | p_min from i_min (Lamé) | 0.057937 MPa |
| Contact pressure, tightest fit | p_max from i_max (Lamé) | 0.10944 MPa |
| Friction capacity | F = μ·p_min·π·d·L | 0.091736 kN |
| Force to transmit | √(N² + (2T/d)²) | 30.414 kN |
| Hub hoop stress at the bore | p_max·(d_e² + d²)/(d_e² − d²) | 0.1824 MPa |
| Hub von Mises stress at the bore | √(σ_θ² − σ_θσ_r + σ_r²), σ_r = −p | 0.25535 MPa |
| Largest shaft von Mises stress | 2p·d²/(d² − d_i²), or p if solid | 0.10944 MPa |

### Checks

- **FAIL** No slip: 0.1 kN against 45.6 kN including SF 1.5
- **PASS** Hub does not yield: 0 MPa against 355 MPa
- **PASS** Shaft does not yield: 0 MPa against 355 MPa

### Assumptions and notes

- Slip uses the smallest interference, stress uses the largest. Plane stress, elastic, at rest: centrifugal loosening, roughness loss and edge fretting are not included.

Reference: Lamé thick-cylinder theory.

## Fillet weld

![Fillet weld](../assets/fillet-weld.png)

Two parallel fillet welds under tension, shear and in-plane bending.

### Inputs

| Input | Value |
|---|---|
| Weld leg s | 6 mm |
| Length of each weld | 150 mm |
| Force normal to the plate | 40 kN |
| Shear along the weld | 60 kN |
| Shear across the weld | 0 kN |
| Bending moment | 2 kN·m |
| Allowable stress of base metal | 160 MPa |
| Weld coefficient | 0.85  |

### Calculation

| Quantity | Formula | Result |
|---|---|---|
| Throat | a = s·sin 45° | 4.2426 mm |
| Throat area, two welds | A = 2·a·L | 1272.8 mm² |
| Normal stress on the throat | σ⊥ = \|N\|/A + \|M\|/W, W = 2aL²/6 | 94.281 MPa |
| Shear along the weld | τ∥ = V∥ / A | 47.14 MPa |
| Shear across the weld | τ⊥ = V⊥ / A | 0 MPa |
| Combined stress | √(σ⊥² + τ⊥² + τ∥²) | 105.41 MPa |
| Leg needed | s·σ_eq / limit | 4.6504 mm |

### Checks

- **PASS** Weld strength: 105.4 MPa against 0.85·160 = 136.0 MPa

### Assumptions and notes

- Static check in the style of UNI CNR 10011 with an allowable stress. Use 0.85 for S235 and 0.70 for S275 and S355. CNR 10011 has been replaced by Eurocode 3, so use EN 1993-1-8 for real structures.

Reference: UNI CNR 10011 allowable-stress method (historical).
