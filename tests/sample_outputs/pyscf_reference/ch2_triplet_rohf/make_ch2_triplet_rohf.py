"""Triplet CH2 ROHF/cc-pVTZ (GAMESS ISPHER=1), in PySCF."""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from pyscf_make_common import run

if __name__ == "__main__":
    run(
        "ch2_triplet_rohf",
        "gamess_ch2_triplet",
        "ch2_triplet_rohf.out.gz",
        "rohf",
        "cc-pvtz",
        2,
    )
