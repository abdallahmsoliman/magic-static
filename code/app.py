import sys

import arabic  # noqa: F401  adds the Arabic words
import dynamics
import failure
import statics
from calcsheet.gui import launch

CALCULATORS = statics.CALCULATORS + dynamics.CALCULATORS + failure.CALCULATORS

if __name__ == "__main__":
    sys.exit(launch("Magic Static", CALCULATORS, tagline="Will it hold? Pick what you want to check.", accent="#0d6e8c", side="#17323f"))
