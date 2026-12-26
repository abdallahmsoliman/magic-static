# Magic Static

[![Tests](https://github.com/abdallahmsoliman/magic-static/actions/workflows/tests.yml/badge.svg)](https://github.com/abdallahmsoliman/magic-static/actions/workflows/tests.yml)

**For anyone who needs to know if a bridge or a machine part will hold.**

![The home screen of Magic Static with its fifteen tools](assets/home.png)

**Status:** Working software.

**Built with:** Python, PySide6, NumPy, SciPy, Matplotlib

**My role:** This is my own project. I had the idea, designed it, built it and tested it.

Put a load on a bridge, a beam or a machine part. Magic Static shows where the forces go, and then what breaks first.

## What you can do

- Find the forces in a bridge, or in your own truss
- See how much a beam bends
- Check for buckling, cracks and fatigue
- Paste real stresses from a sensor, and get the life of the part
- Check press fits and welds
- See the formula behind every result
- Put as many supports as you want on one beam
- Count the own weight of a beam or a bridge
- Save a case and open it again
- Use it in English or in Arabic

## Start it

You need Python 3.12 or newer. On Windows:

```
git clone https://github.com/abdallahmsoliman/magic-static.git
cd magic-static/code
python -m venv .venv
.venv\Scripts\activate
pip install -r requirements.txt
python app.py
```

## The tools

| Tool | Use it to |
|---|---|
| [Bridge truss](docs/worked-examples.md#bridge-truss) | Size a Pratt, Howe or Warren bridge truss under a deck load and see which members pull and which push. |
| [Custom truss](docs/worked-examples.md#custom-truss) | Describe any plane truss line by line. Statically indeterminate trusses work too. |
| [Beam](docs/worked-examples.md#beam) | Reactions, shear, moment and deflection for four common supports. |
| [Long beam](docs/worked-examples.md#long-beam) | Put as many supports and loads as you want on one beam, line by line. |
| [Momentum and impact](docs/worked-examples.md#momentum-and-impact) | Two bodies collide on a line. Find speeds, impulse and lost energy. |
| [Projectile with drag](docs/worked-examples.md#projectile-with-drag) | Compare the textbook parabola with a flight that includes air resistance. |
| [Block on an incline](docs/worked-examples.md#block-on-an-incline) | Static and kinetic friction with a force along the slope. |
| [Vibration, one mass](docs/worked-examples.md#vibration-one-mass) | Free and forced response of a mass, spring and damper. |
| [Column buckling](docs/worked-examples.md#column-buckling) | Find whether a column buckles or yields first, with or without an off-centre load. |
| [Crack growth life](docs/worked-examples.md#crack-growth-life) | Critical crack size, leak-before-break and remaining life with the Paris law. |
| [Notch fatigue and Miner](docs/worked-examples.md#notch-fatigue-and-miner) | Life of a notched part under a sequence of load blocks. |
| [Real load history](docs/worked-examples.md#real-load-history) | Paste stresses from a sensor or a simulation. Find the cycles in them, and the life of the part. |
| [Multiaxial fatigue, Sines](docs/worked-examples.md#multiaxial-fatigue-sines) | Infinite-life check for a three-axis stress state. |
| [Press fit](docs/worked-examples.md#press-fit) | Torque capacity and stresses of a hub shrunk on a shaft. |
| [Fillet weld](docs/worked-examples.md#fillet-weld) | Two parallel fillet welds under tension, shear and in-plane bending. |

## In this repository

| Folder | What is inside |
|---|---|
| [code](code/) | The app |
| [tests](tests/) | The automatic tests |
| [docs](docs/) | Worked examples with pictures |
| [assets](assets/) | The pictures |

## Built on

This project stands on open source work. Thank you to the people who made it.

- [fatpack](https://github.com/Gunnstein/fatpack) (ISC licence): it finds the load cycles in a real stress history.
- [NumPy](https://github.com/numpy/numpy) and [SciPy](https://github.com/scipy/scipy) (BSD licence): the numbers. [Matplotlib](https://github.com/matplotlib/matplotlib) draws the pictures.

The idea, the design and the rest of the code are mine.

## How I checked it

101 automatic tests pass. The results are compared with textbook formulas and with a second way of calculating.

To run the tests yourself, go back to the main folder:

```
cd ..
pytest tests
```

## What is missing

It is for flat structures with small movements, and the supports do not sink. The weld check follows an older Italian method, not Eurocode 3.

This is a learning tool. Do not use it as the only check of a real structure or machine.

<details>
<summary><b>More details</b></summary>

### How it works

- Trusses use the direct stiffness method, so statically indeterminate structures work as well as textbook ones.
- You can describe your own truss line by line: nodes, members, supports, loads. The app refuses a mechanism and says why.
- Beams use Euler-Bernoulli finite elements for deflection, and equilibrium for shear and moment.
- A long beam can have any number of supports. Two and three equal spans give the textbook answers.
- The own weight of a truss is put on its nodes, half of every member at each end.
- Column buckling compares Euler, yield and the secant formula. Crack growth integrates the Paris law and checks leak-before-break.
- A real load history is cut into cycles by rainflow counting, and every cycle adds its damage.
- Fatigue handles load blocks with Goodman mean stress and Miner damage. Press fits are checked for slip and for stress.

### Describe your own truss

```
node A 0 0          # name, x, y in metres
node B 4 0
node C 2 3
member A B
member B C
member A C
support A pin       # pin, rollerx (rolls along x) or rollery (rolls along y)
support B rollerx
load C 0 -20        # node, Fx, Fy in kN
```

### Describe a long beam

```
support 0           # place in metres
fixed 5
support 11
load 8 30           # place, kN downward
spread 0 5 12       # from, to, kN/m downward
```

### Tests in detail

Truss forces are compared with the method of joints and the method of sections, beams with standard formulas, and impacts with momentum and energy conservation. Closed-form crack life is compared with numerical integration, and press-fit pressure with the solid-shaft formula.

### Limits in detail

Linear elastic, small deflections, plane structures. You carry forces from one tool to the next by hand. The weld check follows the old Italian CNR 10011 method, not Eurocode 3.

### Files

| Path | Contents |
|---|---|
| `code/statics.py` | bridge truss, custom truss and beam |
| `code/dynamics.py` | impact, projectile, incline and vibration |
| `code/failure.py` | buckling, cracks, fatigue, press fit and weld |
| `code/arabic.py` | the Arabic words |
| `code/calcsheet/` | shared inputs, checks, reports and window |
| `tests/` | tests |
| `docs/` | worked examples |
| `assets/` | screenshots |

### References

- Direct stiffness method
- Hibbeler, Structural Analysis
- Euler-Bernoulli beam theory
- Hibbeler, Mechanics of Materials
- Hibbeler, Engineering Mechanics: Dynamics, impulse and momentum
- Newton's second law with quadratic drag
- Coulomb friction
- Linear vibration of one-degree-of-freedom systems
- Euler and secant column formulas
- Linear elastic fracture mechanics
- Dowling, Mechanical Behavior of Materials
- Basquin, Goodman and Palmgren-Miner
- Sines criterion
- Lamé thick-cylinder theory
- UNI CNR 10011 allowable-stress method (historical)

</details>

<div dir="rtl">

## بالعربية

ضع حملًا على جسر أو كمرة أو جزء آلة. يعرض Magic Static أين تذهب القوى، ثم ما الذي ينكسر أولًا.

- أوجد القوى في جسر أو في جمالونك الخاص
- انظر كم تنحني الكمرة
- افحص الانبعاج والشروخ والكلال
- ألصق إجهادات حقيقية من حساس واحصل على عمر القطعة
- افحص التركيب بالضغط واللحام
- شاهد المعادلة وراء كل نتيجة
- ضع ما تشاء من الارتكازات على كمرة واحدة
- احسب الوزن الذاتي للكمرة أو الجسر
- احفظ الحالة وافتحها مرة أخرى
- استخدمه بالإنجليزية أو بالعربية

</div>

## License

MIT, see [LICENSE](LICENSE).

Made by [Abdallah Soliman](https://abdallahmsoliman.github.io/) · [LinkedIn](https://www.linkedin.com/in/abdallah392)
