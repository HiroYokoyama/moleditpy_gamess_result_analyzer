"""H2O RHF/cc-pVQZ, Cartesian (GAMESS ISPHER=-1), in PySCF with cart=True."""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from pyscf_make_common import run

if __name__ == "__main__":
    run(
        "h2o_ccpvqz_cart",
        "gamess_h2o",
        "h2o_ccpvqz_cart.out",
        "rhf",
        "cc-pvqz",
        0,
        cart=True,
    )
