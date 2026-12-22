import sys

import dynamics
import failure
import statics
from calcsheet.gui import launch

if __name__ == "__main__":
    sys.exit(launch("Magic Static", statics.CALCULATORS + dynamics.CALCULATORS + failure.CALCULATORS,
                    tagline="Will it hold? Pick what you want to check.", accent="#0d6e8c", side="#17323f"))
