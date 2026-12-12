"""H2O RHF/cc-pVQZ, spherical (GAMESS ISPHER=1), in PySCF."""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from pyscf_make_common import run

if __name__ == "__main__":
    run("h2o_ccpvqz_sph", "gamess_h2o", "h2o_ccpvqz_sph.out", "rhf", "cc-pvqz", 0)
