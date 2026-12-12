"""Open-shell orbitals checked through the plugin's MO path: triplet CH2.

Reference jobs (tests/sample_outputs/mo_reference/gamess_ch2_triplet/,
GAMESS 2024 R2, the logs put through tools/sanitize_gamess_log.py, the .dat
files stored as GAMESS wrote them but for the "GENERATED AT" time stamp; all
gzip-compressed): CH2 triplet, cc-pVTZ (GBASIS=CCT, ISPHER=1), r(CH) 1.078 A,
HCH 133.9 deg, NPRINT=7, 65 Cartesian AOs and 58 MOs in the spherical
variation space; 8 electrons, 5 alpha and 3 beta.

- ch2_triplet_uhf.out / .dat: UHF, E = -38.9376878645 Eh, <S**2> 2.016.
  Two sets of 58 orbitals ("----- ALPHA SET -----" / "----- BETA SET -----"),
  and a $VEC of 116 vectors, alpha first.
- ch2_triplet_rohf.out / .dat: ROHF, E = -38.9321132760 Eh, <S**2> 2.000.
  One set of 58 orbitals, doubly occupied 1-3, singly occupied 4-5.

GAMESS prints the MO coefficients with 6 decimals; the $VEC of the .dat holds
the same vectors in E15.8, nine significant digits. The plugin reads only the
log; the .dat is the independent full-precision reference.

Every orbital goes through the calls the MO dialog makes: parser ->
MODialog.get_engine -> the coefficient list of the tree row the user picks
(MODialog._generate_single_mo, the worker it would start) ->
BasisSetEngine.evaluate_mo_on_grid. The overlap matrix S is analytic over the
engine's own basis functions (helpers of test_mo_orthonormality). The tree
numbers orbitals from 0, as the whole package does: GAMESS's orbital n is the
row "n-1".

Measured when written (numpy float64; tolerances are in the tests):

(a) Spins and occupations. UHF: 58 alpha and 58 beta, nothing restricted;
    alpha 0-4 and beta 0-2 hold one electron each, 8 in all. Tree: 116 rows,
    "4 (a)" HOMO, "5 (a)" LUMO, "3 (a)" HOMO-1, "2 (b)" HOMO, "3 (b)" LUMO,
    "4 (b)" LUMO+1. ROHF: 58 restricted orbitals, occupations 2, 2, 2, 1, 1,
    then 0. Tree: 58 rows; the two singly occupied orbitals show occupation
    1.00, the higher one "4" as HOMO and "3" as HOMO-1; "2" (2.00) is HOMO-2,
    "5" LUMO. <S**2>: 2.016 (UHF) and 2.000 (ROHF), ideal 2.

(b) C^T S C with the log's coefficients, every element against the rounding
    bound of 6 decimals (_rounding_bound of test_mo_reference_gamess): UHF
    alpha max |dev| 2.82e-6 = 0.64 of its bound, beta 2.17e-6 = 0.64; ROHF
    2.84e-6 = 0.54.

(c) Log against .dat, vector by vector, same order and phase: max |out - dat|
    5.0e-7 in every set (the 6-decimal print). The UHF's alpha log table
    against the beta $VEC differs by up to 4.77.

(d) C^T S C with the .dat vectors (nine digits) over the plugin's basis:
    UHF alpha max |dev| 1.28e-8, beta 3.29e-8, ROHF 1.95e-8; against the
    elementwise rounding bound of E15.8 (vec_rounding_bound): 0.83, 0.78 and
    0.77 of it. The plugin's basis (cc-pVTZ as GAMESS prints it), its
    normalization and the Cartesian component order are exact to the digits
    GAMESS gives; this is the tightest check the GAMESS files allow.

(e) The dialog's rows on a 20^3 grid (the molecule +- 4 bohr), against the
    same orbital from the .dat through the same engine: relative L2 (UHF)
    3 (a) 1.7e-6, 4 (a) 9.2e-7, 5 (a) 1.2e-6, 2 (b) 1.5e-6, 3 (b) 1.4e-6,
    4 (b) 1.0e-6; (ROHF) 1 2.1e-6, 2 1.8e-6, 3 1.1e-6, 4 1.0e-6, 5 1.6e-6;
    max|diff|/max|ref| at most 4.1e-6. The other spin's .dat orbital of the
    same number, in either phase, is 0.40, 0.37, 0.10, 0.061, 0.40 and 0.36
    away (relative L2); the neighbouring orbitals have |cosine| <= 0.16.

What the checks catch (each run against a scratch copy of the package with the
fault put in; the package itself was not changed):

- beta occupations counted against the alpha electrons: (a) 10 electrons,
  "4 (b)" shown as HOMO and "2 (b)" as HOMO-2.
- the ALPHA SET and BETA SET headers read the other way round: the beta set
  is lost and the alpha rows draw the beta table, (a), (c) 4.77, (e).
- the dialog drawing the other spin's coefficients for a row: (e), relative
  L2 0.061 ... 2.
- the dialog drawing the next orbital for a row: (e), relative L2 1.4.
- HOMO/LUMO found over both spins together: "2 (b)" shown as HOMO-2 and the
  empty "4 (b)" as HOMO.
- the ROHF singly occupied orbitals given two electrons: (a) 10 electrons,
  "3" and "4" shown with 2.00.
- every Cartesian function normalized as x^L: (b) 7.5e5 times its bound,
  (d) 1.23. (e) does not see it: both sides go through the same engine.
"""

import gzip
import os
import re
import sys
import tempfile
import types
import unittest
from typing import ClassVar
from unittest.mock import MagicMock, patch

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gui_harness
from _parser_loader import load_standalone_parser
from test_fixture_privacy import _FORBIDDEN
from test_mo_orthonormality import _basis_functions, _overlap_matrix
from test_mo_reference_gamess import _rounding_bound

REFERENCE = os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "sample_outputs", "mo_reference"
)
_DIR = os.path.join(REFERENCE, "gamess_ch2_triplet")
_N_BASIS, _N_MO = 65, 58
_N_ALPHA, _N_BETA = 5, 3
# One E15.8 field of a $VEC line: d.dddddddd, half a unit in the last place.
_VEC_HALF_ULP = 5e-9
_HALF_ULP_OUT = 5e-7
# A row against the .dat's same orbital, on the grid (the log's sixth decimal).
_ROW_REL_L2 = 1e-5
_ROW_MAX = 1e-5
# The other spin's orbital of the same number is at least this far off.
_OTHER_SPIN_REL_L2 = 0.03

M = gui_harness.load_isolated("mo_analysis")


def read_text(folder, name):
    """A gzip-compressed fixture as text."""
    with gzip.open(os.path.join(folder, name), "rt", encoding="utf-8") as handle:
        return handle.read()


def load_log(folder, name, tmp):
    """Parse one log as the plugin does; its cubes would go to *tmp*."""
    parser = load_standalone_parser().GAMESSParser()
    parser.load_from_memory(read_text(folder, name), name[: -len(".gz")])
    parser.filename = os.path.join(tmp, name[: -len(".gz")])
    return parser


def read_vec(text, n_basis):
    """The $VEC group's vectors as columns, in file order (alpha, then beta)."""
    lines = text.splitlines()
    start = next(i for i, line in enumerate(lines) if line.strip() == "$VEC")
    vectors, current = [], []
    for line in lines[start + 1 :]:
        if line.strip() == "$END":
            break
        body = line.rstrip()[5:]
        current += [float(body[k : k + 15]) for k in range(0, len(body), 15)]
        if len(current) == n_basis:
            vectors.append(current)
            current = []
    assert not current, "a $VEC vector ended early"
    return np.array(vectors).T


def vec_rounding_bound(overlap, vectors):
    """Elementwise bound on |V^T S V - 1| from rounding V to E15.8.

    Each printed value c is off by at most 5e-9 * 10^floor(log10|c|); an exact
    zero prints as zero.
    """
    magnitude = np.abs(vectors)
    exponent = np.floor(np.log10(np.where(magnitude > 0, magnitude, 1.0)))
    error = np.where(magnitude > 0, _VEC_HALF_ULP * 10.0**exponent, 0.0)
    cross = error.T @ np.abs(overlap @ vectors)
    return cross + cross.T + error.T @ np.abs(overlap) @ error


def bound_ratio(deviation, bound):
    """max deviation / bound; where the bound is zero (vectors that share no
    function) the deviation must be zero too."""
    zero = bound == 0
    assert deviation[zero].max(initial=0.0) < 1e-15, deviation[zero].max()
    return float((deviation[~zero] / bound[~zero]).max())


def open_mo_dialog(parser, tmp):
    """The MO dialog over *parser*, with its settings and cubes kept in *tmp*."""
    saved = M.__file__
    M.__file__ = os.path.join(tmp, "mo_analysis.py")
    try:
        host = MagicMock()
        host.parser = parser
        host.file_path = parser.filename
        dialog = M.MODialog(host, parser.data["mo_coeffs"], result_dir=tmp)
        dialog.parent_dlg = host
        dialog.settings_file = os.path.join(tmp, "settings.json")
        return dialog
    finally:
        M.__file__ = saved


def tree_rows(dialog):
    """{number shown: (dict key, HOMO/LUMO label, occupation shown)} of the tree."""
    rows = {}
    it = M.QTreeWidgetItemIterator(dialog.tree)
    while it.value():
        item = it.value()
        assert item.text(0) not in rows, item.text(0)
        rows[item.text(0)] = (
            item.data(0, M.Qt.ItemDataRole.UserRole),
            item.text(1),
            item.text(2),
        )
        it += 1
    return rows


def capture_worker(dialog, row):
    """Pick the tree row *row* and capture the worker the dialog would start."""
    key, label, occupation = tree_rows(dialog)[row]
    captured = []

    class _Worker:
        def __init__(self, *args):
            captured.append(args)
            self.progress_sig = MagicMock()
            self.finished_sig = MagicMock()
            self.finished = MagicMock()

        def start(self):
            pass

    with patch.object(M, "CalcWorker", _Worker):
        dialog._generate_single_mo(key)
    engine, _key, _, _, _, _, coeffs, out_path = captured[0]
    return {
        "key": key,
        "label": label,
        "occupation": occupation,
        "engine": engine,
        "coeffs": np.asarray(coeffs, dtype=float),
        "out_path": out_path,
    }


def build_engine(parser):
    """The engine MODialog.get_engine builds for *parser*."""
    dialog = types.SimpleNamespace(parent_dlg=types.SimpleNamespace(parser=parser))
    return M.MODialog.get_engine(dialog)


def orbitals(data, spin):
    """(mos sorted by id, coefficient matrix with one column per MO) of one set."""
    mos = sorted(
        (mo for mo in data["mo_coeffs"].values() if mo["spin"] == spin),
        key=lambda mo: mo["id"],
    )
    return mos, np.array([[c["coeff"] for c in mo["coeffs"]] for mo in mos]).T


def box_grid(engine, n=20, pad=4.0):
    """An n^3 grid (Bohr) over the molecule, padded by *pad* bohr."""
    centres = np.array([s["center"] for s in engine.shells])
    axes = [
        np.linspace(lo, hi, n)
        for lo, hi in zip(centres.min(axis=0) - pad, centres.max(axis=0) + pad)
    ]
    return np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1).reshape(-1, 3)


def compare(values, reference):
    """max|diff|/max|ref|, relative L2 and 1 - cosine of *values* against *reference*."""
    diff = values - reference
    cosine = values @ reference / np.linalg.norm(values) / np.linalg.norm(reference)
    return {
        "max_rel": float(np.abs(diff).max() / np.abs(reference).max()),
        "rel_l2": float(np.linalg.norm(diff) / np.linalg.norm(reference)),
        "one_minus_cos": float(1.0 - cosine),
    }


def check_private(test, folder, names):
    """The decompressed fixtures pass the fixture privacy rules."""
    for name in names:
        text = read_text(folder, name)
        for label, pattern in _FORBIDDEN.items():
            with test.subTest(fixture=name, kind=label):
                test.assertIsNone(pattern.search(text))


class _OpenShell:
    """One triplet job, opened in the MO dialog, with its .dat vectors."""

    log = ""
    dat = ""
    spins = ()
    rows: ClassVar[dict] = {}
    energy = 0.0
    s2 = 0.0

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        cls._tmp = tempfile.TemporaryDirectory()
        cls.parser = load_log(_DIR, cls.log, cls._tmp.name)
        cls.data = cls.parser.data
        cls.engine = build_engine(cls.parser)
        cls.S = _overlap_matrix(_basis_functions(cls.engine))
        cls.dialog = open_mo_dialog(cls.parser, cls._tmp.name)
        cls.tree = tree_rows(cls.dialog)
        cls.dat_text = read_text(_DIR, cls.dat)
        vectors = read_vec(cls.dat_text, _N_BASIS)
        cls.vec = {
            spin: vectors[:, k * _N_MO : (k + 1) * _N_MO]
            for k, spin in enumerate(cls.spins)
        }
        cls.grid = box_grid(cls.engine)

    @classmethod
    def tearDownClass(cls):
        cls._tmp.cleanup()
        super().tearDownClass()

    def test_the_dat_belongs_to_this_job(self):
        match = re.search(r"^E\(\w+\)=\s*(-?\d+\.\d+)", self.dat_text, re.MULTILINE)
        self.assertAlmostEqual(float(match.group(1)), self.energy, places=10)
        self.assertAlmostEqual(self.data["scf_energy"], self.energy, places=10)
        self.assertEqual(
            sum(v.shape[1] for v in self.vec.values()), _N_MO * len(self.spins)
        )

    def test_one_set_of_orbitals_per_spin(self):
        found = sorted({mo["spin"] for mo in self.data["mo_coeffs"].values()})
        self.assertEqual(found, sorted(self.spins))
        self.assertIsNotNone(self.engine)
        self.assertEqual(self.engine.n_basis, _N_BASIS)
        for spin in self.spins:
            with self.subTest(spin=spin):
                mos, coeffs = orbitals(self.data, spin)
                self.assertEqual([mo["id"] for mo in mos], list(range(_N_MO)))
                self.assertEqual(coeffs.shape, (_N_BASIS, _N_MO))

    def test_eight_electrons_in_a_triplet(self):
        total = sum(mo["occ"] for mo in self.data["mo_coeffs"].values())
        self.assertEqual(total, _N_ALPHA + _N_BETA)
        self.assertEqual(self.data["mult"], 3)
        self.assertEqual(self.data["charge"], 0)

    def test_spin_contamination(self):
        s2 = self.data["spin_s2"]
        self.assertEqual(s2["ideal"], 2.0)
        self.assertAlmostEqual(s2["actual"], self.s2, places=6)

    def test_tree_rows(self):
        self.assertEqual(len(self.tree), _N_MO * len(self.spins))
        for row, values in self.rows.items():
            with self.subTest(row=row):
                self.assertEqual(self.tree[row], values)

    def test_orthonormal_to_printed_precision(self):
        for spin in self.spins:
            with self.subTest(spin=spin):
                _, c = orbitals(self.data, spin)
                deviation = np.abs(c.T @ self.S @ c - np.eye(_N_MO))
                # measured 0.64, 0.64 (UHF) and 0.54 (ROHF) of the bound
                ratio = (deviation / _rounding_bound(self.S, c)).max()
                self.assertLess(ratio, 1.0, deviation.max())

    def test_log_coefficients_are_the_dat_vectors(self):
        for spin in self.spins:
            with self.subTest(spin=spin):
                _, c = orbitals(self.data, spin)
                # measured 5.0e-7: the log's sixth decimal
                self.assertLessEqual(
                    np.abs(c - self.vec[spin]).max(), _HALF_ULP_OUT + 1e-12
                )

    def test_dat_vectors_orthonormal_over_the_plugins_basis(self):
        for spin in self.spins:
            with self.subTest(spin=spin):
                v = self.vec[spin]
                deviation = np.abs(v.T @ self.S @ v - np.eye(_N_MO))
                # measured 1.28e-8, 3.29e-8 (UHF) and 1.95e-8 (ROHF): 0.83,
                # 0.78 and 0.77 of the bound
                ratio = bound_ratio(deviation, vec_rounding_bound(self.S, v))
                self.assertLess(ratio, 1.0, deviation.max())
                self.assertLess(deviation.max(), 1e-7)

    def test_each_row_draws_its_own_orbital(self):
        for row, (key, _, _) in self.rows.items():
            with self.subTest(row=row):
                worker = capture_worker(self.dialog, row)
                self.assertEqual(worker["key"], key)
                self.assertEqual(worker["engine"].n_basis, _N_BASIS)
                mo = self.data["mo_coeffs"][key]
                np.testing.assert_array_equal(
                    worker["coeffs"], [c["coeff"] for c in mo["coeffs"]]
                )
                drawn = worker["engine"].evaluate_mo_on_grid(
                    mo["id"], self.grid, worker["coeffs"]
                )
                reference = self.engine.evaluate_mo_on_grid(
                    mo["id"], self.grid, self.vec[mo["spin"]][:, mo["id"]]
                )
                found = compare(drawn, reference)
                # measured: relative L2 9.2e-7 ... 2.1e-6, max at most 4.1e-6
                self.assertLess(found["rel_l2"], _ROW_REL_L2, found)
                self.assertLess(found["max_rel"], _ROW_MAX, found)

    def test_neighbouring_rows_would_be_seen(self):
        for row, (key, _, _) in self.rows.items():
            mo = self.data["mo_coeffs"][key]
            reference = self.engine.evaluate_mo_on_grid(
                mo["id"], self.grid, self.vec[mo["spin"]][:, mo["id"]]
            )
            for step in (-1, 1):
                neighbour = f"{mo['id'] + step}_{mo['spin']}"
                with self.subTest(row=row, neighbour=neighbour):
                    drawn = self.engine.evaluate_mo_on_grid(
                        mo["id"] + step,
                        self.grid,
                        [
                            c["coeff"]
                            for c in self.data["mo_coeffs"][neighbour]["coeffs"]
                        ],
                    )
                    # orthogonal orbitals: measured |cosine| <= 0.16
                    self.assertGreater(compare(drawn, reference)["rel_l2"], 1.0)


class TestUHF(_OpenShell, unittest.TestCase):
    log = "ch2_triplet_uhf.out.gz"
    dat = "ch2_triplet_uhf.dat.gz"
    spins = ("alpha", "beta")
    energy = -38.9376878645
    s2 = 2.016
    rows: ClassVar[dict] = {
        "3 (a)": ("3_alpha", "HOMO-1", "1.00"),
        "4 (a)": ("4_alpha", "HOMO", "1.00"),
        "5 (a)": ("5_alpha", "LUMO", "0.00"),
        "2 (b)": ("2_beta", "HOMO", "1.00"),
        "3 (b)": ("3_beta", "LUMO", "0.00"),
        "4 (b)": ("4_beta", "LUMO+1", "0.00"),
    }

    def test_five_alpha_and_three_beta_electrons(self):
        for spin, count in (("alpha", _N_ALPHA), ("beta", _N_BETA)):
            with self.subTest(spin=spin):
                mos, _ = orbitals(self.data, spin)
                self.assertEqual([mo["occ"] for mo in mos[:count]], [1.0] * count)
                self.assertEqual({mo["occ"] for mo in mos[count:]}, {0.0})

    def test_alpha_and_beta_vectors_differ(self):
        """The .dat comparison above can tell the two spin sets apart."""
        _, alpha = orbitals(self.data, "alpha")
        # measured 4.77
        self.assertGreater(np.abs(alpha - self.vec["beta"]).max(), 1.0)

    def test_the_other_spin_would_be_seen(self):
        """The grid tolerance above can tell alpha n from beta n."""
        for row, (key, _, _) in self.rows.items():
            with self.subTest(row=row):
                worker = capture_worker(self.dialog, row)
                mo = self.data["mo_coeffs"][key]
                other = "beta" if mo["spin"] == "alpha" else "alpha"
                drawn = worker["engine"].evaluate_mo_on_grid(
                    mo["id"], self.grid, worker["coeffs"]
                )
                wrong = self.engine.evaluate_mo_on_grid(
                    mo["id"], self.grid, self.vec[other][:, mo["id"]]
                )
                # Either phase: measured 0.40, 0.37, 0.10, 0.061, 0.40, 0.36.
                closest = min(
                    compare(drawn, wrong)["rel_l2"], compare(drawn, -wrong)["rel_l2"]
                )
                self.assertGreater(closest, _OTHER_SPIN_REL_L2)


class TestROHF(_OpenShell, unittest.TestCase):
    log = "ch2_triplet_rohf.out.gz"
    dat = "ch2_triplet_rohf.dat.gz"
    spins = ("restricted",)
    energy = -38.9321132760
    s2 = 2.000
    rows: ClassVar[dict] = {
        "1": ("1_restricted", "HOMO-3", "2.00"),
        "2": ("2_restricted", "HOMO-2", "2.00"),
        "3": ("3_restricted", "HOMO-1", "1.00"),
        "4": ("4_restricted", "HOMO", "1.00"),
        "5": ("5_restricted", "LUMO", "0.00"),
    }

    def test_doubly_singly_and_unoccupied(self):
        mos, _ = orbitals(self.data, "restricted")
        occupations = [mo["occ"] for mo in mos]
        self.assertEqual(occupations[:5], [2.0, 2.0, 2.0, 1.0, 1.0])
        self.assertEqual(set(occupations[5:]), {0.0})

    def test_singly_occupied_orbitals_lie_between(self):
        mos, _ = orbitals(self.data, "restricted")
        energies = [mo["energy"] for mo in mos[:6]]
        # GAMESS's canonical ROHF energies: -0.5573 (3), -0.1477, -0.1072, 0.1488
        self.assertEqual(energies, sorted(energies))
        self.assertAlmostEqual(energies[3], -0.1477, places=4)
        self.assertAlmostEqual(energies[4], -0.1072, places=4)


class TestFixtures(unittest.TestCase):
    def test_files_pass_the_fixture_privacy_rules(self):
        check_private(
            self,
            _DIR,
            [n for n in sorted(os.listdir(_DIR)) if n.endswith(".gz")],
        )

    def test_logs_start_at_the_program_banner(self):
        for name in ("ch2_triplet_uhf.out.gz", "ch2_triplet_rohf.out.gz"):
            with self.subTest(fixture=name):
                head = "".join(read_text(_DIR, name).splitlines(True)[:6])
                self.assertIn("GAMESS VERSION =", head)


if __name__ == "__main__":
    unittest.main()
