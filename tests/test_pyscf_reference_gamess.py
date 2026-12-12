"""The plugin's orbitals against PySCF's at the same level: an independent program.

Reference data (tests/sample_outputs/pyscf_reference/<case>/, one folder per
GAMESS reference job of tests/sample_outputs/mo_reference/): each folder holds
make_<case>.py, which reruns the job in PySCF 2.15.1 and writes <case>.npz,
and a README.md with the settings and the agreement measured. The .npz holds
2000 points (Bohr; log-uniform radii 0.005-8 bohr around each atom plus a box
+-6 bohr), every PySCF orbital's value there (float32), PySCF's orbital
energies, occupations and total energy, and the method and basis strings.
PySCF is not needed here: CI has none.

Same level, same geometry (the plugin's parsed coordinates, in Bohr through
the engine's own 0.529177249), spherical basis unless the job was Cartesian:

- h2o_ccpvqz_sph:  RHF/cc-pVQZ, GAMESS ISPHER=1, 115 MOs.
- h2o_ccpvqz_cart: RHF/cc-pVQZ, GAMESS ISPHER=-1, PySCF cart=True, 140 MOs.
- ch2_triplet_uhf: UHF/cc-pVTZ, 58 alpha and 58 beta MOs.
- ch2_triplet_rohf: ROHF/cc-pVTZ, 58 MOs.
- hi_ecp: R-B3LYP/def2-TZVP with the def2 ECP of I, 56 MOs. GAMESS's B3LYP
  is the VWN5 one ("LYP88&VWN5" in its log), PySCF's "B3LYP5"; PySCF grid
  (99, 590), GAMESS 96 x 302. The GAMESS input's basis and ECP were written
  from PySCF's own basis data, so the basis is close to a self-check here;
  the ECP integrals, the DFT and the plugin's reading of the log are not.

Every orbital the MO dialog can draw goes through the plugin's own path, as
in the reference tests: parser -> MODialog.get_engine -> the orbital's
coefficient list -> BasisSetEngine.evaluate_mo_on_grid at the stored points;
the HOMO and LUMO rows also through the worker the dialog starts. It is then
fitted by least squares with the PySCF orbitals whose energy is within 2e-3
Eh of the orbital energy GAMESS printed (one orbital, or a degenerate pair,
so phase and rotations within a degenerate level do not matter); the
residual is |fit - plugin| / |plugin| over the points. ROHF orbitals are not
unique (GAMESS and PySCF canonicalize the open shell differently), so each
ROHF orbital is fitted with the PySCF subspace of its occupation (doubly,
singly or unoccupied) instead.

Measured when written (tolerances below; the orbital residuals are set to
2.3 to 3 times the largest one measured):

  case              MOs   max residual  median   dE (PySCF - GAMESS)
  h2o_ccpvqz_sph    115   1.68e-5       1.9e-6   -3.5e-11 Eh
  h2o_ccpvqz_cart   140   2.19e-5       1.9e-6    2.3e-11 Eh
  ch2_triplet_uhf   2x58  3.55e-5       1.4e-6    2.4e-11 Eh
  ch2_triplet_rohf  58    3.31e-6       2.8e-7    4.5e-11 Eh
  hi_ecp            56    9.99e-5       3.1e-6   -2.54e-7 Eh

The Hartree-Fock residuals are GAMESS's 6-decimal coefficient print: the CH2
.dat vectors (nine digits) through the same engine leave 9.9e-8 (UHF) and
3.9e-8 (ROHF), near the float32 storage of the PySCF values. HI's come from
the two programs' DFT (GAMESS's 96 x 302 grid integrates 26.0000010
electrons) and ECP integration: its .dat vectors leave the same 9.9e-5, and
the worst orbitals (23, 33, 30) stay within 1e-5 of that whichever PySCF grid
is used ((96, 302), (99, 590), (200, 974)); its orbital energies differ by up
to 1.7e-4 Eh. The HF energies agree to GAMESS's 10-decimal print.

Negative controls (in the tests): each orbital fitted with the block of the
nearest other PySCF level instead of its own (ROHF: doubly <-> singly,
unoccupied -> occupied) leaves at least 0.19 (H2O 0.24, CH2 UHF 0.32/0.43,
ROHF 0.19, HI 0.46; the points sample the cores, where neighbouring levels
look alike); every Cartesian d/f/g function normalized as x^L (the bug class in
docs/MO_CALCULATION.md, put in by rescaling the coefficients the engine is
given) gives residuals up to 0.27 (ROHF) ... 1.0, above the tolerance for
all but a handful of orbitals with no d/f/g content.
"""

import math
import os
import sys
import tempfile
import unittest
from typing import ClassVar

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import test_mo_reference_gamess_open_shell as R
from _parser_loader import load_standalone_parser

PYSCF = os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "sample_outputs", "pyscf_reference"
)
_BOHR_TO_ANG = 0.529177249
# PySCF orbitals within this much of GAMESS's orbital energy form the block.
_WINDOW = 2e-3
# The neighbouring level's block, or the wrong occupation subspace.
_WRONG_BLOCK = 0.1
# The x^L fault must exceed the tolerance by at least this factor.
_FAULT_FACTOR = 10.0


def load_reference(case):
    """The stored PySCF data of one case as a dict of arrays."""
    path = os.path.join(PYSCF, case, case + ".npz")
    with np.load(path, allow_pickle=False) as data:
        return {key: data[key] for key in data.files}


def load_job(folder, log, tmp):
    """Parse one reference log (plain or gzip) as the plugin does."""
    if log.endswith(".gz"):
        return R.load_log(os.path.join(R.REFERENCE, folder), log, tmp)
    parser = load_standalone_parser().GAMESSParser()
    with open(os.path.join(R.REFERENCE, folder, log), encoding="utf-8") as handle:
        parser.load_from_memory(handle.read(), log)
    parser.filename = os.path.join(tmp, log)
    return parser


def plugin_values(engine, mos, coeffs, points):
    """Each orbital's values at *points* through the engine, one column per MO."""
    return np.stack(
        [
            np.ravel(engine.evaluate_mo_on_grid(mo["id"], points, coeffs[:, k]))
            for k, mo in enumerate(mos)
        ],
        axis=1,
    )


def fit_residual(columns, values):
    """Relative least-squares residual of *values* over the span of *columns*."""
    x, *_ = np.linalg.lstsq(columns, values, rcond=None)
    return float(np.linalg.norm(columns @ x - values) / np.linalg.norm(values))


def energy_block(energies, energy, exclude=()):
    """Indices of the PySCF orbitals within _WINDOW of *energy*, less *exclude*."""
    return [
        j
        for j in np.flatnonzero(np.abs(energies - energy) < _WINDOW)
        if j not in exclude
    ]


def block_residuals(values, mos, reference, energies):
    """Per-orbital residual of each plugin orbital over its PySCF energy block."""
    residuals = []
    for k, mo in enumerate(mos):
        block = energy_block(energies, mo["energy"])
        if not block:
            residuals.append(np.inf)
            continue
        residuals.append(fit_residual(reference[:, block], values[:, k]))
    return np.array(residuals)


def wrong_block_residuals(values, mos, reference, energies):
    """Each orbital fitted with the nearest other PySCF level's block instead."""
    residuals = []
    for k, mo in enumerate(mos):
        own = energy_block(energies, mo["energy"])
        others = [
            j for j in np.argsort(np.abs(energies - mo["energy"])) if j not in own
        ]
        block = energy_block(energies, energies[others[0]], exclude=own)
        residuals.append(fit_residual(reference[:, block], values[:, k]))
    return np.array(residuals)


def subspace_residuals(values, occupations, reference, reference_occ, wrong=False):
    """Each orbital fitted with the PySCF subspace of its occupation, or with
    a wrong one (doubly <-> singly, unoccupied -> occupied) if *wrong*."""
    wrong_occupation = {2.0: 1.0, 1.0: 2.0}
    residuals = []
    for k, occ in enumerate(occupations):
        if not wrong:
            target = reference_occ == occ
        elif occ == 0:
            target = reference_occ > 0
        else:
            target = reference_occ == wrong_occupation[occ]
        residuals.append(fit_residual(reference[:, target], values[:, k]))
    return np.array(residuals)


def _odd_double_factorial(k):
    """(2k-1)!! for k >= 0."""
    return math.prod(range(1, 2 * k, 2))


def x_l_fault(engine, coeffs):
    """*coeffs* as the engine would draw them with every Cartesian function
    normalized as x^L: component x^a y^b z^c scaled by N(x^L) / N(x^a y^b z^c)."""
    faulty = np.array(coeffs, dtype=float, copy=True)
    for shell in engine.shells:
        for offset, function in enumerate(shell["basis_data"]):
            if len(function) != 1:
                continue
            a, b, c = function[0]["l"], function[0]["m"], function[0]["n"]
            total = a + b + c
            if total < 2:
                continue
            factor = math.sqrt(
                _odd_double_factorial(a)
                * _odd_double_factorial(b)
                * _odd_double_factorial(c)
                / _odd_double_factorial(total)
            )
            faulty[shell["start_idx"] + offset] *= factor
    return faulty


class _Case:
    """One GAMESS reference job against its stored PySCF orbitals."""

    case = ""
    folder = ""
    log = ""
    kind = "rhf"
    dat = ""
    tolerance = 0.0
    energy_tolerance = 0.0
    orbital_energy_tolerance = 0.0
    dat_tolerance = 1e-6
    n_mo: ClassVar[dict] = {}

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        cls._tmp = tempfile.TemporaryDirectory()
        cls.ref = load_reference(cls.case)
        cls.parser = load_job(cls.folder, cls.log, cls._tmp.name)
        cls.data = cls.parser.data
        cls.engine = R.build_engine(cls.parser)
        cls.points = cls.ref["points_bohr"]
        cls.sets = {}
        for spin in [str(s) for s in cls.ref["sets"]]:
            mos, coeffs = R.orbitals(cls.data, spin)
            cls.sets[spin] = {
                "mos": mos,
                "coeffs": coeffs,
                "values": plugin_values(cls.engine, mos, coeffs, cls.points),
                "reference": cls.ref["values_" + spin].astype(np.float64),
                "energies": cls.ref["mo_energy_" + spin],
                "occ": cls.ref["mo_occ_" + spin],
            }

    @classmethod
    def tearDownClass(cls):
        cls._tmp.cleanup()
        super().tearDownClass()

    def residuals(self, spin, values=None, wrong=False):
        """Per-orbital residuals of one spin set (block or subspace by kind)."""
        s = self.sets[spin]
        values = s["values"] if values is None else values
        if self.kind == "rohf":
            occupations = np.array([mo["occ"] for mo in s["mos"]])
            return subspace_residuals(
                values, occupations, s["reference"], s["occ"], wrong
            )
        if wrong:
            return wrong_block_residuals(
                values, s["mos"], s["reference"], s["energies"]
            )
        return block_residuals(values, s["mos"], s["reference"], s["energies"])

    def test_reference_belongs_to_this_job(self):
        self.assertEqual(
            str(self.ref["source_log"]), f"mo_reference/{self.folder}/{self.log}"
        )
        self.assertEqual([str(a) for a in self.ref["atoms"]], list(self.data["atoms"]))
        np.testing.assert_allclose(
            self.ref["coords_bohr"],
            np.array(self.data["coords"]) / _BOHR_TO_ANG,
            rtol=0,
            atol=1e-9,
        )
        self.assertEqual(self.points.shape, (2000, 3))

    def test_same_orbitals_and_occupations(self):
        self.assertEqual(sorted(self.sets), sorted(self.n_mo))
        for spin, s in self.sets.items():
            with self.subTest(spin=spin):
                self.assertEqual(len(s["mos"]), self.n_mo[spin])
                self.assertEqual(
                    s["reference"].shape, (len(self.points), self.n_mo[spin])
                )
                np.testing.assert_array_equal([mo["occ"] for mo in s["mos"]], s["occ"])

    def test_total_energy(self):
        found = abs(float(self.ref["e_tot"]) - self.data["scf_energy"])
        self.assertLess(found, self.energy_tolerance)

    def test_every_orbital_matches_pyscf(self):
        for spin in self.sets:
            with self.subTest(spin=spin):
                residuals = self.residuals(spin)
                worst = int(np.argmax(residuals))
                self.assertLess(residuals[worst], self.tolerance, f"MO {worst}")

    def test_wrong_block_is_caught(self):
        for spin in self.sets:
            with self.subTest(spin=spin):
                self.assertGreater(self.residuals(spin, wrong=True).min(), _WRONG_BLOCK)

    def test_x_l_normalization_fault_is_caught(self):
        for spin, s in self.sets.items():
            with self.subTest(spin=spin):
                faulty = plugin_values(
                    self.engine,
                    s["mos"],
                    x_l_fault(self.engine, s["coeffs"]),
                    self.points,
                )
                residuals = self.residuals(spin, values=faulty)
                self.assertGreater(residuals.max(), _FAULT_FACTOR * self.tolerance)

    def test_homo_and_lumo_rows_of_the_dialog(self):
        dialog = R.open_mo_dialog(self.parser, self._tmp.name)
        rows = [
            row
            for row, (_, label, _) in R.tree_rows(dialog).items()
            if label in ("HOMO", "LUMO")
        ]
        self.assertEqual(len(rows), 2 * len(self.sets))
        for row in rows:
            with self.subTest(row=row):
                worker = R.capture_worker(dialog, row)
                mo = self.data["mo_coeffs"][worker["key"]]
                s = self.sets[mo["spin"]]
                drawn = np.ravel(
                    worker["engine"].evaluate_mo_on_grid(
                        mo["id"], self.points, worker["coeffs"]
                    )
                )
                if self.kind == "rohf":
                    columns = s["reference"][:, s["occ"] == mo["occ"]]
                else:
                    columns = s["reference"][
                        :, energy_block(s["energies"], mo["energy"])
                    ]
                self.assertLess(fit_residual(columns, drawn), self.tolerance)

    def test_orbital_energies(self):
        if self.kind == "rohf":
            self.skipTest("ROHF orbital energies depend on the canonicalization")
        for spin, s in self.sets.items():
            with self.subTest(spin=spin):
                printed = np.array([mo["energy"] for mo in s["mos"]])
                self.assertLess(
                    np.abs(printed - s["energies"]).max(), self.orbital_energy_tolerance
                )

    def test_dat_vectors_through_the_engine(self):
        """The .dat's nine-digit vectors, through the plugin's basis, against PySCF."""
        if not self.dat:
            self.skipTest("no .dat for this job")
        text = R.read_text(os.path.join(R.REFERENCE, self.folder), self.dat)
        vectors = R.read_vec(text, self.engine.n_basis)
        offset = 0
        for spin in [str(s) for s in self.ref["sets"]]:
            s = self.sets[spin]
            n = len(s["mos"])
            values = plugin_values(
                self.engine, s["mos"], vectors[:, offset : offset + n], self.points
            )
            offset += n
            with self.subTest(spin=spin):
                self.assertLess(
                    self.residuals(spin, values=values).max(), self.dat_tolerance
                )


class TestH2OSpherical(_Case, unittest.TestCase):
    case = "h2o_ccpvqz_sph"
    folder = "gamess_h2o"
    log = "h2o_ccpvqz_sph.out"
    n_mo: ClassVar[dict] = {"restricted": 115}
    tolerance = 5e-5  # measured 1.68e-5
    energy_tolerance = 1e-9  # measured 3.5e-11
    orbital_energy_tolerance = 1e-4  # measured 4.9e-5 (4-decimal print)


class TestH2OCartesian(_Case, unittest.TestCase):
    case = "h2o_ccpvqz_cart"
    folder = "gamess_h2o"
    log = "h2o_ccpvqz_cart.out"
    n_mo: ClassVar[dict] = {"restricted": 140}
    tolerance = 5e-5  # measured 2.19e-5
    energy_tolerance = 1e-9  # measured 2.3e-11
    orbital_energy_tolerance = 1e-4  # measured 5.0e-5


class TestCH2TripletUHF(_Case, unittest.TestCase):
    case = "ch2_triplet_uhf"
    folder = "gamess_ch2_triplet"
    log = "ch2_triplet_uhf.out.gz"
    dat = "ch2_triplet_uhf.dat.gz"
    kind = "uhf"
    n_mo: ClassVar[dict] = {"alpha": 58, "beta": 58}
    tolerance = 1e-4  # measured 3.55e-5
    energy_tolerance = 1e-9  # measured 2.4e-11
    orbital_energy_tolerance = 1e-4  # measured 4.9e-5
    dat_tolerance = 1e-6  # measured 9.9e-8


class TestCH2TripletROHF(_Case, unittest.TestCase):
    case = "ch2_triplet_rohf"
    folder = "gamess_ch2_triplet"
    log = "ch2_triplet_rohf.out.gz"
    dat = "ch2_triplet_rohf.dat.gz"
    kind = "rohf"
    n_mo: ClassVar[dict] = {"restricted": 58}
    tolerance = 1e-5  # measured 3.31e-6
    energy_tolerance = 1e-9  # measured 4.5e-11
    dat_tolerance = 1e-6  # measured 3.9e-8


class TestHIEcp(_Case, unittest.TestCase):
    case = "hi_ecp"
    folder = "gamess_hi_ecp"
    log = "hi_ecp_gamess.out.gz"
    dat = "hi_ecp_gamess.dat.gz"
    n_mo: ClassVar[dict] = {"restricted": 56}
    tolerance = 3e-4  # measured 9.99e-5 (DFT, ECP integration)
    energy_tolerance = 1e-6  # measured 2.54e-7
    orbital_energy_tolerance = 5e-4  # measured 1.7e-4
    dat_tolerance = 3e-4  # measured 9.85e-5: not the coefficient print


class TestReferenceFiles(unittest.TestCase):
    def test_each_case_has_its_script_readme_and_data(self):
        for case in (
            "h2o_ccpvqz_sph",
            "h2o_ccpvqz_cart",
            "ch2_triplet_uhf",
            "ch2_triplet_rohf",
            "hi_ecp",
        ):
            for name in (f"make_{case}.py", f"{case}.npz", "README.md"):
                with self.subTest(case=case, file=name):
                    self.assertTrue(os.path.isfile(os.path.join(PYSCF, case, name)))

    def test_data_was_written_by_pyscf_2_15_1(self):
        self.assertEqual(str(load_reference("hi_ecp")["pyscf_version"]), "2.15.1")
        self.assertEqual(str(load_reference("hi_ecp")["method"]), "RKS B3LYP5")


if __name__ == "__main__":
    unittest.main()
