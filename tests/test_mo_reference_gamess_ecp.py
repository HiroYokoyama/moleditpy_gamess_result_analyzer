"""An ECP job checked through the plugin's MO path, and against ORCA: HI.

Reference job (tests/sample_outputs/mo_reference/gamess_hi_ecp/, GAMESS 2024
R2, the log put through tools/sanitize_gamess_log.py, the .dat as GAMESS wrote
it but for the "GENERATED AT" time stamp; both gzip-compressed): HI,
R-B3LYP, r(HI) 1.609 A, H at the origin and I on +z, ISPHER=1, NPRINT=7.
def2-TZVP and the def2 ECP of I (28 core electrons, ZCORE 28, LMAX 3) are
given explicitly in $DATA and $ECP, written from PySCF's basis data. 65
Cartesian AOs, 56 MOs in the spherical variation space; 26 electrons kept,
13 doubly occupied orbitals. E = -298.3073767876 Eh.

Cross-program reference (tests/sample_outputs/mo_reference/orca_hi_ecp/, read
only from the ORCA job of the same molecule, ORCA 6.1.1, RKS B3LYP/def2-TZVP
with the same ECP, E = -298.307475604 Eh, 9.9e-5 Eh from GAMESS): two cubes
written by ORCA on a 40^3 grid, the box the molecule +- 7 bohr, H at the
origin, I at z = 3.040569 bohr as in the GAMESS log. Despite the file names
(the user's 1-based numbering) they hold ORCA's MO 12 (HOMO) and MO 13
(LUMO), 0-based, as their headers say.

GAMESS warns for six input contractions, e.g. "ATOM 1 SHELL 1 TYPE S HAS
NORMALIZATION 4.22215304", and renormalizes them. The plugin reads the basis
from the log's ATOMIC BASIS SET table, which prints the coefficients GAMESS
used: each warned shell's printed coefficients are its input coefficients
times the factor in the warning (checked below: to 1.2e-8 relatively). Built from the raw
input coefficients instead, the basis is not the one the vectors belong to.

The tree numbers orbitals from 0, as the whole package does: GAMESS's HOMO 13
and LUMO 14 are the rows "12" and "13". HI's HOMO is one of the degenerate
pair of iodine p-pi lone pairs (rows "11" and "12", both -0.2791 Eh); any
rotation within the pair is as good an eigenvector, and GAMESS and ORCA did
not pick the same one.

Measured when written (numpy float64; tolerances are in the tests):

(a) Atoms "H", "I": the log's coordinate table prints the full nuclear charge
    53.0, which the parser reads as iodine (ORCA's cube prints the
    ECP-reduced 25.0 in its charge column instead). The occupied-orbital
    count is the "KEPT IS" one, 13, not the 27 printed before the ECP
    removes the core: 26 electrons, occupations 2.0 for rows 0-12. Tree: 56
    rows, "12" HOMO, "11" HOMO-1, "13" LUMO, "14" LUMO+1.

(b) C^T S C with the log's coefficients: max |dev| 2.31e-6, 0.73 of the
    6-decimal rounding bound.

(c) Log against .dat, vector by vector: max |out - dat| 5.0e-7.

(d) C^T S C with the .dat vectors (nine digits): over the plugin's basis
    5.61e-7 on the diagonal (99 times its E15.8 rounding bound there) and
    2.11e-7 off it; with the .dat's own exponents (ten decimals) in place of
    the log's (seven: 0.0748788 for 0.0748788130), 8.26e-9, 0.92 of the
    bound on the diagonal. The log's ATOMIC BASIS SET table rounds the
    exponents of these def2 shells by up to 1.74e-7 relatively; that, not
    the plugin, limits a basis function's norm to about 6e-7 here. GAMESS's
    built-in bases print their exponents exactly (the CH2 cc-pVTZ reference
    reaches its nine-digit bound).

(e) The raw input coefficients in place of the printed ones (the warnings
    ignored): C^T S C with the .dat vectors off by 4.14, the warned
    functions' norms between 0.054 and 1.61.

(f) Against ORCA, on all 64000 points of each cube (box steps reconstructed
    as (extent + 14)/39 bohr; the printed 6-decimal steps give the same
    numbers to two digits), with the phase that overlaps positively:
      LUMO, row "13" against ORCA MO 13: 1 - cosine 5.2e-7, relative L2
      1.02e-3, max|diff|/max|cube| 9.8e-4 (phase +1).
      HOMO, row "12" against ORCA MO 12 directly: 1 - cosine 0.84, another
      rotation of the degenerate pair. The cube lies in the span of rows "11"
      and "12": least-squares residual 1.8e-4, coefficients (0.9865,
      -0.1638), norm 0.999999.
    Negative controls: the HOMO row "12" and the LUMO+1 row "14" against
    the LUMO cube give 1 - cosine 1.0 and 0.998; the pair "11", "12" fitted
    to the LUMO cube and "13", "14" to the HOMO cube leave residual 1.0.

What the checks catch (each run against a scratch copy of the package with the
fault put in; the package itself was not changed):

- the first occupied-orbital count (27) taken instead of the "KEPT IS" one:
  (a) 54 electrons, "26" shown as HOMO and "13" as HOMO-13.
- every Cartesian function normalized as x^L (I has d and f shells): (b)
  1.3e7 times its bound, (d) 0.93, (f) LUMO 1 - cosine 1.1e-4 and relative
  L2 1.6e-2, HOMO span residual 1.05e-2.
- the dialog drawing the next orbital for a row: (f) LUMO 1 - cosine 0.998,
  HOMO span residual 0.99.
"""

import os
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import test_mo_reference_gamess_open_shell as R
from test_mo_orthonormality import _basis_functions, _overlap_matrix
from test_mo_reference_gamess import _rounding_bound

_DIR = os.path.join(R.REFERENCE, "gamess_hi_ecp")
_ORCA = os.path.join(R.REFERENCE, "orca_hi_ecp")
_LOG = "hi_ecp_gamess.out.gz"
_DAT = "hi_ecp_gamess.dat.gz"
_N_BASIS, _N_MO, _N_OCC = 65, 56, 13
_ENERGY = -298.3073767876
# Shells GAMESS renormalized: (1-based shell number, factor it printed).
_WARNED = {
    1: 4.22215304,
    5: 1.07905873,
    6: 0.85711800,
    11: 4.31740528,
    12: 0.78787503,
    16: 1.06983179,
}
_SHELL_L = {"S": 0, "P": 1, "D": 2, "F": 3, "G": 4}

# Cross-program agreement: B3LYP/VWN5, same basis and ECP, ORCA with RIJ.
_LUMO_ONE_MINUS_COS = 1e-5
_LUMO_REL_L2 = 5e-3
_LUMO_MAX = 5e-3
_HOMO_SPAN_RESIDUAL = 1e-3
# A wrong orbital is far off.
_WRONG = 0.5


def read_cube(path):
    """Origin, axes and counts (Bohr), atom lines, orbital numbers and values."""
    text = R.read_text(os.path.dirname(path), os.path.basename(path))
    lines = text.splitlines()
    n_atoms, *origin = lines[2].split()[:4]
    n_atoms = int(n_atoms)
    rows = [lines[3 + i].split() for i in range(3)]
    counts = [int(r[0]) for r in rows]
    assert all(c > 0 for c in counts)  # Bohr
    atoms = [[float(x) for x in lines[6 + i].split()] for i in range(abs(n_atoms))]
    row = 6 + abs(n_atoms)
    orbitals = []
    if n_atoms < 0:
        header = [int(x) for x in lines[row].split()]
        orbitals = header[1 : 1 + header[0]]
        row += 1
    return {
        "comments": [lines[0].strip(), lines[1].strip()],
        "origin": np.array(origin, float),
        "axes": np.array([[float(x) for x in r[1:4]] for r in rows]),
        "counts": counts,
        "atoms": np.array(atoms),
        "orbitals": orbitals,
        "values": np.array(" ".join(lines[row:]).split(), dtype=float),
    }


def cube_points(origin, axes, counts):
    """Grid points in cube order (z fastest)."""
    i, j, k = np.meshgrid(*(np.arange(n) for n in counts), indexing="ij")
    steps = np.stack([i.ravel(), j.ravel(), k.ravel()], axis=1)
    return origin + steps @ axes


def unrounded_axes(cube):
    """ORCA's steps: the atoms' extent plus 7 bohr each side, over n - 1."""
    xyz = cube["atoms"][:, 2:5]
    extent = xyz.max(axis=0) - xyz.min(axis=0) + 14.0
    return np.diag(extent / (np.array(cube["counts"]) - 1))


def signed(values, reference):
    """*values* with the phase that overlaps *reference* positively, and that sign."""
    sign = 1.0 if values @ reference >= 0 else -1.0
    return sign * values, sign


def span_fit(columns, reference):
    """Least-squares coefficients of *reference* over *columns* and the relative residual."""
    a = np.stack(columns, axis=1)
    x, *_ = np.linalg.lstsq(a, reference, rcond=None)
    return x, float(np.linalg.norm(a @ x - reference) / np.linalg.norm(reference))


def input_shells(dat_text):
    """[(l, exponents, coefficients)] of the $DATA group, as typed (input coefficients)."""
    lines = dat_text.splitlines()
    shells = []
    in_data = False
    for line in lines:
        text = line.strip()
        if text == "$DATA":
            in_data = True
            continue
        if not in_data:
            continue
        if text == "$END":
            break
        parts = text.split()
        if len(parts) == 2 and parts[0] in _SHELL_L:
            shells.append((_SHELL_L[parts[0]], [], []))
        elif len(parts) == 3 and parts[0].isdigit() and shells:
            shells[-1][1].append(float(parts[1]))
            shells[-1][2].append(float(parts[2]))
    return shells


class TestHydrogenIodide(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls._tmp = tempfile.TemporaryDirectory()
        cls.log_text = R.read_text(_DIR, _LOG)
        cls.parser = R.load_log(_DIR, _LOG, cls._tmp.name)
        cls.data = cls.parser.data
        cls.engine = R.build_engine(cls.parser)
        cls.S = _overlap_matrix(_basis_functions(cls.engine))
        cls.dialog = R.open_mo_dialog(cls.parser, cls._tmp.name)
        cls.tree = R.tree_rows(cls.dialog)
        cls.dat_text = R.read_text(_DIR, _DAT)
        cls.vec = R.read_vec(cls.dat_text, _N_BASIS)
        cls.mos, cls.C = R.orbitals(cls.data, "restricted")
        cls.workers = {
            row: R.capture_worker(cls.dialog, row) for row in ("11", "12", "13", "14")
        }

    @classmethod
    def tearDownClass(cls):
        cls._tmp.cleanup()

    def _engine_with(self, exps=None, coeffs=None):
        """The dialog's engine with the shells' exponents or coefficients replaced."""
        saved = [(s["exps"], s["coeffs"]) for s in self.data["basis_set_shells"]]
        try:
            for k, shell in enumerate(self.data["basis_set_shells"]):
                if exps is not None:
                    shell["exps"] = exps[k]
                if coeffs is not None:
                    shell["coeffs"] = coeffs[k]
            return R.build_engine(self.parser)
        finally:
            for shell, (e, c) in zip(self.data["basis_set_shells"], saved):
                shell["exps"], shell["coeffs"] = e, c

    def _draw(self, row, grid):
        worker = self.workers[row]
        return worker["engine"].evaluate_mo_on_grid(0, grid, worker["coeffs"])

    def test_the_job(self):
        self.assertAlmostEqual(self.data["scf_energy"], _ENERGY, places=10)
        self.assertIn(f"E(R-B3LYP)=     {_ENERGY:.10f}", self.dat_text)
        self.assertIn("WITH ZCORE  28 AND LMAX  3", self.log_text)
        self.assertIn(
            "NUMBER OF ELECTRONS KEPT IN THE CALCULATION IS =   26", self.log_text
        )

    def test_iodine_stays_iodine(self):
        self.assertEqual(self.data["atoms"], ["H", "I"])
        self.assertRegex(
            self.log_text, r"\n I\s+53\.0\s+0\.0+\s+0\.0+\s+3\.0405691142\n"
        )
        np.testing.assert_allclose(self.data["coords"][1], (0.0, 0.0, 1.609), atol=5e-9)
        self.assertEqual(self.data["charge"], 0)
        self.assertEqual(self.data["mult"], 1)

    def test_twenty_six_electrons_after_the_ecp(self):
        occupations = [mo["occ"] for mo in self.mos]
        self.assertEqual(occupations[:_N_OCC], [2.0] * _N_OCC)
        self.assertEqual(set(occupations[_N_OCC:]), {0.0})
        self.assertEqual(sum(occupations), 26.0)

    def test_tree_rows(self):
        self.assertEqual(len(self.tree), _N_MO)
        expected = {
            "10": ("10_restricted", "HOMO-2", "2.00"),
            "11": ("11_restricted", "HOMO-1", "2.00"),
            "12": ("12_restricted", "HOMO", "2.00"),
            "13": ("13_restricted", "LUMO", "0.00"),
            "14": ("14_restricted", "LUMO+1", "0.00"),
        }
        for row, values in expected.items():
            with self.subTest(row=row):
                self.assertEqual(self.tree[row], values)

    def test_the_homo_is_one_of_a_degenerate_pair(self):
        energies = [mo["energy"] for mo in self.mos[10:15]]
        # GAMESS: -0.4111, -0.2791, -0.2791, -0.0367, 0.1330 Eh
        self.assertEqual(energies[1], energies[2])
        self.assertLess(energies[0], energies[1])
        self.assertLess(energies[2], energies[3])

    def test_dialog_hands_the_rows_coefficients_to_the_worker(self):
        for row, worker in self.workers.items():
            with self.subTest(row=row):
                self.assertEqual(worker["engine"].n_basis, _N_BASIS)
                np.testing.assert_array_equal(worker["coeffs"], self.C[:, int(row)])

    def test_orthonormal_to_printed_precision(self):
        # measured 2.31e-6, 0.73 of the bound
        deviation = np.abs(self.C.T @ self.S @ self.C - np.eye(_N_MO))
        ratio = (deviation / _rounding_bound(self.S, self.C)).max()
        self.assertLess(ratio, 1.0, deviation.max())

    def test_log_coefficients_are_the_dat_vectors(self):
        self.assertEqual(self.vec.shape, (_N_BASIS, _N_MO))
        # measured 5.0e-7
        self.assertLessEqual(np.abs(self.C - self.vec).max(), R._HALF_ULP_OUT + 1e-12)

    def test_printed_coefficients_are_the_renormalized_ones(self):
        typed = input_shells(self.dat_text)
        shells = self.data["basis_set_shells"]
        self.assertEqual([s[0] for s in typed], [s["l"] for s in shells])
        for number, (shell, (_, _, raw)) in enumerate(zip(shells, typed), start=1):
            with self.subTest(shell=number):
                big = int(np.argmax(np.abs(raw)))
                factor = shell["coeffs"][big] / raw[big]
                # $DATA keeps 8 decimals of the input coefficients: measured
                # 1.2e-8 relatively, every coefficient within 4.8e-9
                self.assertAlmostEqual(
                    factor, _WARNED.get(number, 1.0), delta=1e-7 * factor
                )
                np.testing.assert_allclose(
                    shell["coeffs"], np.array(raw) * factor, atol=5e-8 * factor
                )

    def test_dat_vectors_over_the_plugins_basis(self):
        deviation = np.abs(self.vec.T @ self.S @ self.vec - np.eye(_N_MO))
        # measured 5.61e-7 on the diagonal, 2.11e-7 off it: the log's
        # 7-decimal exponents, not the plugin (next test)
        self.assertLess(deviation.max(), 1e-6)

    def test_dat_vectors_over_the_full_precision_exponents(self):
        typed = input_shells(self.dat_text)
        engine = self._engine_with(exps=[list(e) for _, e, _ in typed])
        overlap = _overlap_matrix(_basis_functions(engine))
        deviation = np.abs(self.vec.T @ overlap @ self.vec - np.eye(_N_MO))
        # measured 8.26e-9, on the diagonal, 0.92 of the E15.8 rounding bound
        # there; off the diagonal the .dat's 10-decimal exponents also count
        self.assertLess(deviation.max(), 3e-8)
        bound = R.vec_rounding_bound(overlap, self.vec)
        self.assertLess((np.diag(deviation) / np.diag(bound)).max(), 1.0)

    def test_raw_input_coefficients_would_be_seen(self):
        """The normalization check above tells GAMESS's coefficients from the typed ones."""
        typed = input_shells(self.dat_text)
        engine = self._engine_with(coeffs=[list(c) for _, _, c in typed])
        overlap = _overlap_matrix(_basis_functions(engine))
        deviation = np.abs(self.vec.T @ overlap @ self.vec - np.eye(_N_MO))
        # measured 4.14; the warned functions' norms 0.054 ... 1.61
        self.assertGreater(deviation.max(), 0.1)
        norms = np.diag(overlap)
        self.assertLess(norms.min(), 0.1)
        self.assertGreater(norms.max(), 1.5)

    def test_lumo_against_orca(self):
        cube = read_cube(os.path.join(_ORCA, "hi_ecp_mo14.cube.gz"))
        self.assertEqual(cube["orbitals"], [13])
        for name, axes in (
            ("printed", cube["axes"]),
            ("unrounded", unrounded_axes(cube)),
        ):
            with self.subTest(grid=name):
                grid = cube_points(cube["origin"], axes, cube["counts"])
                drawn, _ = signed(self._draw("13", grid), cube["values"])
                found = R.compare(drawn, cube["values"])
                # measured 1 - cos 5.2e-7, relative L2 1.0e-3, max 9.8e-4
                self.assertLess(found["one_minus_cos"], _LUMO_ONE_MINUS_COS, found)
                self.assertLess(found["rel_l2"], _LUMO_REL_L2, found)
                self.assertLess(found["max_rel"], _LUMO_MAX, found)

    def test_homo_pair_against_orca(self):
        cube = read_cube(os.path.join(_ORCA, "hi_ecp_mo13.cube.gz"))
        self.assertEqual(cube["orbitals"], [12])
        grid = cube_points(cube["origin"], unrounded_axes(cube), cube["counts"])
        drawn, _ = signed(self._draw("12", grid), cube["values"])
        # Another rotation of the degenerate pair: measured 1 - cos 0.84.
        self.assertGreater(R.compare(drawn, cube["values"])["one_minus_cos"], 1e-3)
        coefficients, residual = span_fit(
            [self._draw("11", grid), self._draw("12", grid)], cube["values"]
        )
        # measured residual 1.8e-4, coefficients (0.9865, -0.1638), norm 0.999999
        self.assertLess(residual, _HOMO_SPAN_RESIDUAL)
        self.assertAlmostEqual(np.linalg.norm(coefficients), 1.0, delta=1e-3)

    def test_other_orbitals_would_be_seen(self):
        lumo = read_cube(os.path.join(_ORCA, "hi_ecp_mo14.cube.gz"))
        homo = read_cube(os.path.join(_ORCA, "hi_ecp_mo13.cube.gz"))
        lumo_grid = cube_points(lumo["origin"], unrounded_axes(lumo), lumo["counts"])
        homo_grid = cube_points(homo["origin"], unrounded_axes(homo), homo["counts"])
        for row in ("12", "14"):
            with self.subTest(row=row, cube="LUMO"):
                drawn, _ = signed(self._draw(row, lumo_grid), lumo["values"])
                self.assertGreater(
                    R.compare(drawn, lumo["values"])["one_minus_cos"], _WRONG
                )
        with self.subTest(row="11 and 12", cube="LUMO"):
            _, residual = span_fit(
                [self._draw("11", lumo_grid), self._draw("12", lumo_grid)],
                lumo["values"],
            )
            self.assertGreater(residual, _WRONG)
        with self.subTest(row="13 and 14", cube="HOMO"):
            _, residual = span_fit(
                [self._draw("13", homo_grid), self._draw("14", homo_grid)],
                homo["values"],
            )
            self.assertGreater(residual, _WRONG)


class TestReferenceFiles(unittest.TestCase):
    def test_files_pass_the_fixture_privacy_rules(self):
        R.check_private(self, _DIR, [_LOG, _DAT])
        R.check_private(self, _ORCA, ["hi_ecp_mo13.cube.gz", "hi_ecp_mo14.cube.gz"])

    def test_log_starts_at_the_program_banner(self):
        head = "".join(R.read_text(_DIR, _LOG).splitlines(True)[:6])
        self.assertIn("GAMESS VERSION =", head)

    def test_orca_cubes_are_the_orbitals_their_headers_say(self):
        for name, number in (("hi_ecp_mo13.cube.gz", 12), ("hi_ecp_mo14.cube.gz", 13)):
            with self.subTest(cube=name):
                cube = read_cube(os.path.join(_ORCA, name))
                self.assertEqual(
                    cube["comments"][1], f"Molecular orbital {number} of operator 0"
                )
                self.assertEqual(cube["orbitals"], [number])
                self.assertEqual(cube["counts"], [40, 40, 40])
                self.assertEqual(cube["values"].size, 40**3)
                # ORCA writes I with the ECP-reduced charge 25 beside Z = 53.
                np.testing.assert_allclose(
                    cube["atoms"], [[1, 1.0, 0, 0, 0], [53, 25.0, 0, 0, 3.040569]]
                )
                np.testing.assert_allclose(
                    np.diag(cube["axes"]), np.diag(unrounded_axes(cube)), atol=5e-7
                )


if __name__ == "__main__":
    unittest.main()
