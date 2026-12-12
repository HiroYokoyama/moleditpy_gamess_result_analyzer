"""HI R-B3LYP/def2-TZVP with the def2 ECP on I, in PySCF.

GAMESS's B3LYP uses VWN5 (its log: CORRELATION FUNCTIONAL=LYP88&VWN5), which is
PySCF's B3LYP5; PySCF's plain B3LYP is libxc's VWN-RPA (Gaussian) flavour.
"""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from pyscf_make_common import run

if __name__ == "__main__":
    run(
        "hi_ecp",
        "gamess_hi_ecp",
        "hi_ecp_gamess.out.gz",
        "rhf",
        "def2-tzvp",
        0,
        xc="B3LYP5",
        ecp={"I": "def2-tzvp"},
        grid=(99, 590),
    )
