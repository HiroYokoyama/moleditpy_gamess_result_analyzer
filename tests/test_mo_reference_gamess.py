"""GAMESS's own cc-pVQZ orbitals checked through the plugin's MO path.

Reference jobs (tests/sample_outputs/mo_reference/gamess_h2o/, GAMESS 2024 R2,
passed through tools/sanitize_gamess_log.py; the parsed data is identical to
that of the unsanitized logs): H2O, RHF/cc-pVQZ, r(OH) = 0.9572 A,
HOH = 104.52 deg, all MO coefficients printed (NPRINT=7).

- h2o_ccpvqz_sph.out:  ISPHER=1. GAMESS still prints the vectors over the 140
  Cartesian AOs, but keeps only the 115 pure spherical combinations in the
  variation space (25 contaminants dropped). E = -76.0648353437 Eh.
- h2o_ccpvqz_cart.out: ISPHER=-1 with the same cc-pVQZ written out in $DATA
  (GAMESS refuses GBASIS=CCQ without ISPHER=1), 140 MOs over the same 140
  AOs. E = -76.0650940193 Eh.

Every orbital goes through the calls the MO dialog makes: parser ->
MODialog.get_engine (Angstrom -> Bohr, the shells' cartesian flags) -> the
coefficient list `[c["coeff"] for c in mo["coeffs"]]`, whose length the dialog
requires to equal engine.n_basis. The overlap matrix S is built analytically
over the engine's own basis functions (helpers of test_mo_orthonormality).

What is and is not expected to agree between the two runs. Both expand the MOs
in the same 140 Cartesian AOs (checked), but the Cartesian run also varies the
25 contaminants (r^2 * lower-l functions: 3 s-like from O's d shells and so
on). That extra freedom lowers the energy (variational) and is used mostly by
the virtual orbitals; the occupied space should move only slightly:
- expected to agree closely: the occupied orbital energies, the occupied
  space / density matrix, and the density drawn on a grid;
- expected to differ: the total energy (by 0.26 mEh, Cartesian lower), the
  virtual orbitals (LUMO 0.1171 vs 0.1049 Eh), and the contaminant content,
  which must be zero in the spherical run and is not in the Cartesian one.

Measured values (this machine, numpy float64):
- C^T S C, every element against the rounding bound of GAMESS's 6-decimal
  coefficients (see _rounding_bound): spherical max |dev| 5.06e-6 = 0.43 of its
  bound; Cartesian max |dev| 3.90e-6 = 0.49 of its bound (0.46 and 0.52 before
  1.6.1, when the Bohr coordinates were converted with another constant than
  the engine's).
- SCF energies: E_sph - E_cart = 2.587e-4 Eh.
- occupied orbital energies (4-decimal print): sph - cart = 0.0009, 0.0007,
  0.0007, 0.0006, 0.0005 Eh.
- occupied space: tr(D S) = 4.9999980 (sph), 5.0000005 (cart); principal-angle
  cosines 0.9999847 ... 1.0000003; per-orbital |<sph|cart>| >= 0.9999856;
  ||D_sph - D_cart||_S / ||D_sph||_S = 4.53e-3.
- contaminant weight per MO (zero in exact arithmetic for ISPHER=1): spherical
  max 4.2e-12; Cartesian occupied up to 5.1e-3.
- density on a 16^3 grid (molecule +- 4 bohr) evaluated by
  BasisSetEngine.evaluate_mo_on_grid: max rho 1.01, max |drho| 9.1e-4,
  relative L2 7.6e-4, cosine 0.99999980.

What the checks would have caught (measured on a scratch copy of the package):
- every Cartesian function normalized as x^L, i.e. N independent of how L is
  split over the axes (the f/g bug class in docs/MO_CALCULATION.md):
  C^T S C off by 4.6 (sph) / 53.7 (cart), contaminant weight of the spherical
  run 1.02, per-orbital occupied overlap down to 0.9759, ||dD||_S 1.99e-2,
  grid relative L2 1.44e-2;
- Cartesian g components XXYY and XXYZ swapped: C^T S C off by 1.93 / 47.8,
  spherical contaminant weight 1.53, per-orbital overlap 0.99877 (the grid
  density check alone stays inside its tolerance here, relative L2 1.78e-3);
- the parser taking ISPHER=1 to mean spherical shells (GAMESS's vectors are
  Cartesian regardless): 115 basis functions against 140 coefficients, the
  two runs' shells differ, and no contaminant space is found.
"""

import os
import sys
import types
import unittest

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gui_harness
from _parser_loader import load_standalone_parser
from test_fixture_privacy import _FORBIDDEN
from test_mo_orthonormality import _basis_functions, _overlap_matrix

_DIR = os.path.join(
    os.path.dirname(os.path.abspath(__file__)),
    "sample_outputs",
    "mo_reference",
    "gamess_h2o",
)
_RUNS = {"sph": "h2o_ccpvqz_sph.out", "cart": "h2o_ccpvqz_cart.out"}
_N_OCC = 5
# GAMESS prints MO coefficients with 6 decimals: each is off by at most 5e-7.
_HALF_ULP = 5e-7

M = gui_harness.load_isolated("mo_analysis")


def _load(name):
    """Parse one reference job and build its engine exactly as the MO dialog does."""
    parser = load_standalone_parser().GAMESSParser()
    with open(os.path.join(_DIR, name), encoding="utf-8") as handle:
        parser.load_from_memory(handle.read(), name)
    dialog = types.SimpleNamespace(parent_dlg=types.SimpleNamespace(parser=parser))
    engine = M.MODialog.get_engine(dialog)
    mos = list(parser.data["mo_coeffs"].values())
    coeffs = np.array([[c["coeff"] for c in mo["coeffs"]] for mo in mos]).T
    return types.SimpleNamespace(data=parser.data, engine=engine, mos=mos, C=coeffs)


def _rounding_bound(overlap, coeffs):
    """Elementwise bound on |C^T S C - 1| from 6-decimal rounding of C.

    With C_true = C + E, |E| <= h and C_true^T S C_true = 1:
    |C^T S C - 1|_ij <= h (|S C_i|_1 + |S C_j|_1) + h^2 sum|S|.
    """
    row = np.abs(overlap @ coeffs).sum(axis=0)
    return (
        _HALF_ULP * (row[:, None] + row[None, :]) + _HALF_ULP**2 * np.abs(overlap).sum()
    )


def _contaminant_blocks(engine):
    """Per Cartesian shell of l >= 2: (start, size, Q) with Q spanning r^2 * (l-2).

    Q is written over the engine's own normalized functions: monomial x^a y^b z^c
    of the raw polynomial gets weight 1 / (that function's coefficient), so Q
    depends on the engine's relative normalization of XX vs XY, XXX vs XXY, ...
    """
    blocks = []
    for shell in engine.shells:
        functions = shell["basis_data"]
        if not functions or any(len(f) != 1 for f in functions):
            continue
        comps = [f[0] for f in functions]
        lmax = comps[0]["l"] + comps[0]["m"] + comps[0]["n"]
        if lmax < 2:
            continue
        where = {
            (c["l"], c["m"], c["n"]): (k, c["coeffs"][0]) for k, c in enumerate(comps)
        }
        columns = []
        for a in range(lmax - 1):
            for b in range(lmax - 1 - a):
                column = np.zeros(len(comps))
                for axis in range(3):
                    powers = [a, b, lmax - 2 - a - b]
                    powers[axis] += 2
                    k, weight = where[tuple(powers)]
                    column[k] += 1.0 / weight
                columns.append(column)
        blocks.append((shell["start_idx"], len(comps), np.array(columns).T))
    return blocks


def _contaminant_weight(overlap, blocks, coeffs):
    """Each MO's norm inside the shells' contaminant subspaces (one-centre metric)."""
    total = np.zeros(coeffs.shape[1])
    for start, size, q in blocks:
        s_block = overlap[start : start + size, start : start + size]
        x = q.T @ s_block @ coeffs[start : start + size]
        total += np.einsum("ij,ij->j", x, np.linalg.solve(q.T @ s_block @ q, x))
    return total


class TestGamessReferenceOrbitals(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.jobs = {key: _load(name) for key, name in _RUNS.items()}
        cls.S = _overlap_matrix(_basis_functions(cls.jobs["sph"].engine))

    def test_files_pass_the_fixture_privacy_rules(self):
        for name in _RUNS.values():
            with open(os.path.join(_DIR, name), encoding="utf-8") as handle:
                text = handle.read()
            for label, pattern in _FORBIDDEN.items():
                with self.subTest(fixture=name, kind=label):
                    self.assertIsNone(pattern.search(text))

    def test_dialog_accepts_every_orbital(self):
        expected = {"sph": 115, "cart": 140}
        for key, run in self.jobs.items():
            with self.subTest(run=key):
                self.assertIsNotNone(run.engine)
                self.assertEqual(run.engine.n_basis, 140)
                self.assertEqual(run.C.shape, (140, expected[key]))
                occupied = [mo["occ"] for mo in run.mos[:_N_OCC]]
                self.assertEqual(occupied, [2.0] * _N_OCC)
                self.assertEqual(run.mos[_N_OCC]["occ"], 0.0)

    def test_orthonormal_to_printed_precision(self):
        # measured: sph 5.06e-6 (0.43 of the bound), cart 3.90e-6 (0.49)
        for key, run in self.jobs.items():
            with self.subTest(run=key):
                deviation = np.abs(run.C.T @ self.S @ run.C - np.eye(run.C.shape[1]))
                ratio = (deviation / _rounding_bound(self.S, run.C)).max()
                self.assertLess(ratio, 1.0, f"{key}: max |dev| {deviation.max():.3g}")

    def test_engine_centres_are_the_printed_bohr_coordinates(self):
        # GAMESS converts with 0.52917724924; 0.52917721067 put every centre
        # 7.3e-8 too close to the origin (H x 0.75695027 against the input's 0.75695033).
        printed = {"H": (1.4304287100, 0.0, 1.1071569703), "O": (0.0, 0.0, 0.0)}
        angstrom_input = (0.75695033, 0.0, 0.58588228)
        for key, run in self.jobs.items():
            with self.subTest(run=key):
                self.assertEqual(run.data["atoms"], ["O", "H", "H"])
                np.testing.assert_allclose(run.data["coords"][1], angstrom_input, atol=5e-9)
                centres = {tuple(np.round(sh["center"], 10)) for sh in run.engine.shells}
                self.assertEqual(
                    centres,
                    {printed["O"], printed["H"], (-printed["H"][0], 0.0, printed["H"][2])},
                )

    def test_both_runs_share_one_basis(self):
        def shells(key):
            return [
                (s["l"], s["exps"], s["coeffs"], s["origin"], s.get("cartesian"))
                for s in self.jobs[key].data["basis_set_shells"]
            ]

        self.assertEqual(shells("sph"), shells("cart"))

    def test_cartesian_run_is_lower_in_energy(self):
        # measured 2.587e-4 Eh: the 25 contaminants add variational freedom
        gap = self.jobs["sph"].data["scf_energy"] - self.jobs["cart"].data["scf_energy"]
        self.assertGreater(gap, 0.0)
        self.assertLess(gap, 1e-3)

    def test_occupied_orbital_energies_agree(self):
        # measured sph - cart: 0.0009 0.0007 0.0007 0.0006 0.0005 Eh; printed to 1e-4
        sph = np.array([mo["energy"] for mo in self.jobs["sph"].mos[:_N_OCC]])
        cart = np.array([mo["energy"] for mo in self.jobs["cart"].mos[:_N_OCC]])
        self.assertLessEqual(np.abs(sph - cart).max(), 1.5e-3)
        self.assertTrue(np.all(sph - cart >= 0.0))

    def test_occupied_spaces_agree(self):
        a = self.jobs["sph"].C[:, :_N_OCC]
        b = self.jobs["cart"].C[:, :_N_OCC]
        # electron count per spin, tr(D S): measured 4.9999980 / 5.0000005
        for key, c in (("sph", a), ("cart", b)):
            with self.subTest(run=key):
                self.assertAlmostEqual(np.trace(c.T @ self.S @ c), _N_OCC, delta=1e-5)
        # cosines of the principal angles: measured min 0.9999847
        cosines = np.linalg.svd(a.T @ self.S @ b, compute_uv=False)
        self.assertGreater(cosines.min(), 1 - 5e-5)
        # orbital by orbital (C2v, no degeneracy; the phase is GAMESS's choice
        # per run, so compare |overlap|): measured min 0.9999856
        per_orbital = np.abs(np.einsum("ij,ij->j", a, self.S @ b))
        self.assertGreater(per_orbital.min(), 1 - 5e-5)
        # density matrices in the S metric: measured 4.53e-3
        d_a, d_b = a @ a.T, b @ b.T
        diff = d_a - d_b
        rel = np.sqrt(np.trace(diff @ self.S @ diff @ self.S)) / np.sqrt(
            np.trace(d_a @ self.S @ d_a @ self.S)
        )
        self.assertLess(rel, 1e-2)

    def test_spherical_run_has_no_contaminants(self):
        blocks = _contaminant_blocks(self.jobs["sph"].engine)
        self.assertEqual(sum(q.shape[1] for _, _, q in blocks), 25)
        # measured max 4.2e-12 over all 115 MOs: zero but for rounding
        sph = _contaminant_weight(self.S, blocks, self.jobs["sph"].C)
        self.assertLess(sph.max(), 1e-9)
        # the Cartesian run does use them (measured up to 5.1e-3 among the
        # occupied MOs), so the check above can tell the two apart
        cart = _contaminant_weight(self.S, blocks, self.jobs["cart"].C[:, :_N_OCC])
        self.assertGreater(cart.max(), 1e-4)

    def test_density_on_grid_agrees(self):
        engine = self.jobs["sph"].engine
        centres = np.array([s["center"] for s in engine.shells])
        axes = [
            np.linspace(lo, hi, 16)
            for lo, hi in zip(centres.min(axis=0) - 4.0, centres.max(axis=0) + 4.0)
        ]
        points = np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1).reshape(-1, 3)

        def density(key):
            run = self.jobs[key]
            return 2.0 * sum(
                run.engine.evaluate_mo_on_grid(i, points, run.C[:, i]) ** 2
                for i in range(_N_OCC)
            )

        rho_a, rho_b = density("sph"), density("cart")
        # measured: max |drho| 9.1e-4 of max rho 1.01, relative L2 7.6e-4,
        # cosine 0.99999980
        rel = np.linalg.norm(rho_a - rho_b) / np.linalg.norm(rho_a)
        cosine = rho_a @ rho_b / (np.linalg.norm(rho_a) * np.linalg.norm(rho_b))
        self.assertLess(rel, 2e-3)
        self.assertGreater(cosine, 1 - 1e-5)
        self.assertLess(np.abs(rho_a - rho_b).max(), 2e-3 * rho_a.max())


if __name__ == "__main__":
    unittest.main()
