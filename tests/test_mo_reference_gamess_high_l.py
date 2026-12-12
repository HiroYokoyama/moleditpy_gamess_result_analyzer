"""Reference tests for GAMESS L(SP) shells, cc-pV5Z (h, l=5) and cc-pV6Z (i, l=6).

Verifies MO table parsing (including 5-letter h labels and digit-bearing i
labels X6..X2Y2Z2 that omit the atom number), Cartesian basis counts, and
analytic C^T S C = I orthonormality across all five new reference jobs.
"""

import gzip
import os
import sys
import unittest

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gui_harness
from _parser_loader import load_standalone_parser
from test_mo_orthonormality import _basis_functions, _overlap_matrix

GAMESSParser = load_standalone_parser("gms_parser_mo_reference_hi").GAMESSParser
E = gui_harness.load_isolated("mo_engine")
_BOHR = 0.529177249

_ROOT = os.path.join(
    os.path.dirname(os.path.abspath(__file__)),
    "sample_outputs",
    "mo_reference",
)

_JOBS = [
    ("gms_h2o_631gd", 19, 19, 1e-5),
    ("gms_h2o_6311pg2df2p", 57, 52, 1e-5),
    ("gms_ch2t_631gd_uhf", 19, 19, 1e-5),
    ("gms_h2o_ccpv5z", 266, 201, 2e-5),
    ("gms_h2o_ccpv6z", 462, 322, 2e-5),
]


def _read_out(job_dir):
    for fn in sorted(os.listdir(job_dir)):
        if fn.endswith(".out.gz"):
            with gzip.open(os.path.join(job_dir, fn), "rt", encoding="utf-8") as fh:
                return fh.read()
        if fn.endswith(".out"):
            with open(os.path.join(job_dir, fn), encoding="utf-8") as fh:
                return fh.read()
    raise FileNotFoundError(f"No .out in {job_dir}")


class TestGamessReferenceHighL(unittest.TestCase):
    """Verify SP/L shells, h (l=5) and i (l=6) Cartesian MOs via C^T S C = I."""

    def test_orthonormality_across_all_new_jobs(self):
        for job, expected_nbasis, expected_nmo, tol in _JOBS:
            jdir = os.path.join(_ROOT, job)
            parser = GAMESSParser()
            parser.lines = _read_out(jdir).splitlines()
            for item in parser.PARSE_STEPS:
                fn = item[0] if isinstance(item, tuple) else item
                getattr(parser, fn)()
            shells = [
                {
                    "type": s["l"],
                    "center": np.array(s["origin"], dtype=float) / _BOHR,
                    "exps": np.array(s["exps"], dtype=float),
                    "coeffs": np.array(s["coeffs"], dtype=float),
                    "cartesian": bool(s.get("cartesian", False)),
                }
                for s in parser.data["basis_set_shells"]
            ]
            eng = E.BasisSetEngine(shells)
            self.assertEqual(eng.n_basis, expected_nbasis, job)
            S = _overlap_matrix(_basis_functions(eng))
            spins = sorted({m["spin"] for m in parser.data["mo_coeffs"].values()})
            for spin in spins:
                mos = sorted(
                    (m["id"], m)
                    for m in parser.data["mo_coeffs"].values()
                    if m["spin"] == spin
                )
                self.assertEqual(len(mos), expected_nmo, f"{job}:{spin}")
                C = np.column_stack(
                    [[x["coeff"] for x in m["coeffs"]] for _, m in mos]
                )
                err = float(np.max(np.abs(C.T @ S @ C - np.eye(C.shape[1]))))
                with self.subTest(job=job, spin=spin):
                    self.assertLess(err, tol)


if __name__ == "__main__":
    unittest.main()
