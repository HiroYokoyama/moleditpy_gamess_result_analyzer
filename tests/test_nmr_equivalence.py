"""Equivalent atoms from the bonds and the 3D structure (nmr_equivalence.py)."""

import importlib.util
import os
import unittest

import pytest

np = pytest.importorskip("numpy")

_PATH = os.path.join(
    os.path.dirname(__file__), "..", "gamess_result_analyzer", "nmr_equivalence.py"
)
_spec = importlib.util.spec_from_file_location("_nmr_equivalence", _PATH)
Q = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(Q)

# name: symbols, coordinates (Angstrom) and bonds, from RDKit
MOLECULES = {
    "ETHYL_ACETATE": (
        "C C O C C O H H H H H H H H",
        "1.99 -0.52 0.13 "
        "1.18 0.71 -0.21 "
        "-0.14 0.33 -0.64 "
        "-1.06 0.17 0.35 "
        "-2.38 -0.22 -0.24 "
        "-0.85 0.32 1.54 "
        "1.55 -1.07 0.96 "
        "2.03 -1.21 -0.72 "
        "3.02 -0.24 0.40 "
        "1.14 1.41 0.63 "
        "1.65 1.24 -1.05 "
        "-3.11 -0.34 0.56 "
        "-2.28 -1.17 -0.77 "
        "-2.73 0.57 -0.92 ",
        "0-1 1-2 2-3 3-4 3-5 0-6 0-7 0-8 1-9 1-10 4-11 4-12 4-13",
    ),
    "DMF": (
        "C N C C O H H H H H H H",
        "1.35 0.16 0.22 "
        "-0.09 0.14 0.01 "
        "-0.78 -1.12 0.16 "
        "-0.75 1.25 -0.48 "
        "-1.94 1.29 -0.78 "
        "1.75 1.18 0.12 "
        "1.57 -0.21 1.23 "
        "1.82 -0.48 -0.52 "
        "-1.86 -1.01 0.05 "
        "-0.41 -1.81 -0.61 "
        "-0.56 -1.53 1.15 "
        "-0.10 2.13 -0.57 ",
        "0-1 1-2 1-3 3-4 0-5 0-6 0-7 2-8 2-9 2-10 3-11",
    ),
    "ACETAL": (
        "C C O C C O C C H H H H H H H H H H H H H H",
        "-0.62 -2.03 -1.44 "
        "0.19 -1.05 -0.60 "
        "1.32 -0.66 -1.38 "
        "2.20 0.22 -0.69 "
        "1.98 1.65 -1.15 "
        "-0.62 0.07 -0.26 "
        "-1.40 -0.12 0.91 "
        "-2.20 1.14 1.16 "
        "0.01 -2.87 -1.77 "
        "-1.00 -1.54 -2.34 "
        "-1.48 -2.43 -0.90 "
        "0.55 -1.56 0.31 "
        "3.22 -0.08 -0.96 "
        "2.11 0.13 0.39 "
        "0.98 2.00 -0.89 "
        "2.71 2.32 -0.69 "
        "2.07 1.73 -2.24 "
        "-2.08 -0.97 0.78 "
        "-0.74 -0.32 1.76 "
        "-1.54 2.00 1.28 "
        "-2.85 1.35 0.31 "
        "-2.82 1.03 2.06 ",
        "0-1 1-2 2-3 3-4 1-5 5-6 6-7 0-8 0-9 0-10 1-11 3-12 3-13 4-14 4-15 4-16 6-17 6-18 7-19 7-20 7-21",
    ),
    "CIS": (
        "C C C C C H H H H H H H H H H",
        "1.25 1.15 -0.05 "
        "0.74 -0.18 -0.49 "
        "0.49 -1.27 0.52 "
        "-0.67 -0.64 -0.20 "
        "-1.65 0.20 0.54 "
        "0.97 1.39 0.98 "
        "2.35 1.17 -0.11 "
        "0.87 1.94 -0.71 "
        "1.16 -0.46 -1.45 "
        "0.77 -2.28 0.25 "
        "0.63 -1.05 1.57 "
        "-1.16 -1.22 -0.98 "
        "-2.49 -0.41 0.87 "
        "-2.05 0.99 -0.11 "
        "-1.22 0.68 1.42 ",
        "0-1 1-2 2-3 3-4 3-1 0-5 0-6 0-7 1-8 2-9 2-10 3-11 4-12 4-13 4-14",
    ),
    "TRANS": (
        "C C C C C H H H H H H H H H H",
        "1.94 0.28 0.42 "
        "0.62 0.16 -0.26 "
        "-0.06 -1.18 -0.35 "
        "-0.62 -0.11 0.55 "
        "-1.90 0.56 0.21 "
        "2.03 -0.39 1.28 "
        "2.75 0.05 -0.28 "
        "2.09 1.31 0.77 "
        "0.55 0.82 -1.11 "
        "0.42 -2.04 0.11 "
        "-0.58 -1.42 -1.27 "
        "-0.52 -0.26 1.62 "
        "-2.02 0.70 -0.87 "
        "-2.75 -0.03 0.56 "
        "-1.95 1.54 0.69 ",
        "0-1 1-2 2-3 3-4 3-1 0-5 0-6 0-7 1-8 2-9 2-10 3-11 4-12 4-13 4-14",
    ),
    "TOLUENE": (
        "C C C C C C C H H H H H H H H",
        "-2.22 -0.08 -0.01 "
        "-0.72 -0.03 0.02 "
        "0.03 -1.21 -0.00 "
        "1.43 -1.15 -0.01 "
        "2.08 0.08 0.00 "
        "1.34 1.26 0.01 "
        "-0.06 1.21 0.02 "
        "-2.65 0.78 0.51 "
        "-2.59 -0.98 0.50 "
        "-2.57 -0.09 -1.04 "
        "-0.46 -2.17 -0.02 "
        "2.00 -2.08 -0.02 "
        "3.17 0.12 -0.00 "
        "1.85 2.22 0.01 "
        "-0.62 2.13 0.02 ",
        "0-1 1-2 2-3 3-4 4-5 5-6 6-1 0-7 0-8 0-9 2-10 3-11 4-12 5-13 6-14",
    ),
    "SULFOXIDE": (
        "C C S C O H H H H H H H H",
        "1.54 -0.68 -0.07 "
        "0.79 0.58 0.29 "
        "-0.62 0.87 -0.83 "
        "-1.75 -0.32 -0.07 "
        "-1.15 2.24 -0.53 "
        "2.42 -0.79 0.57 "
        "0.93 -1.57 0.05 "
        "1.89 -0.66 -1.11 "
        "1.46 1.44 0.18 "
        "0.43 0.56 1.32 "
        "-1.37 -1.33 -0.21 "
        "-1.86 -0.10 0.99 "
        "-2.72 -0.23 -0.56 ",
        "0-1 1-2 2-3 2-4 0-5 0-6 0-7 1-8 1-9 3-10 3-11 3-12",
    ),
}


def groups(name, mirror=False, order=None):
    """Hydrogen groups of a molecule, also of its mirror image or renumbered."""
    symbols, coords, bonds = MOLECULES[name]
    symbols = symbols.split()
    coords = np.array(coords.split(), dtype=float).reshape(-1, 3)
    bonds = [tuple(map(int, bond.split("-"))) for bond in bonds.split()]
    if mirror:
        coords = coords * [-1, 1, 1]
    order = order or list(range(len(symbols)))
    place = {old: new for new, old in enumerate(order)}
    found = Q.equivalent_atoms(
        [symbols[k] for k in order],
        coords[order],
        [(place[a], place[b]) for a, b in bonds],
        [k for k, old in enumerate(order) if symbols[old] == "H"],
    )
    return sorted(sorted(order[k] for k in group) for group in found)


class TestOrganicMolecules(unittest.TestCase):
    def test_methyl_and_methylene_groups(self):
        self.assertEqual(groups("ETHYL_ACETATE"), [[6, 7, 8], [9, 10], [11, 12, 13]])

    def test_the_methyl_groups_of_an_amide_differ(self):
        self.assertEqual(groups("DMF"), [[5, 6, 7], [8, 9, 10]])

    def test_the_methylene_hydrogens_of_an_acetal_are_diastereotopic(self):
        """No stereocentre is needed: one of each CH2 pairs with one of the other."""
        self.assertEqual(sorted(map(len, groups("ACETAL"))), [2, 2, 3, 6])
        for pair in groups("ACETAL"):
            if len(pair) == 2:
                self.assertTrue(pair[0] in (12, 13) and pair[1] in (17, 18), pair)

    def test_the_ring_methylene_of_cis_and_trans_isomers(self):
        self.assertEqual(sorted(map(len, groups("CIS"))), [2, 6])
        self.assertEqual(sorted(map(len, groups("TRANS"))), [2, 2, 6])

    def test_ortho_and_meta_positions(self):
        self.assertEqual(groups("TOLUENE"), [[7, 8, 9], [10, 14], [11, 13]])

    def test_a_sulfoxide_is_a_stereocentre(self):
        self.assertEqual(sorted(map(len, groups("SULFOXIDE"))), [3, 3])

    def test_mirror_image_and_numbering_do_not_matter(self):
        for name, (symbols, _, _) in MOLECULES.items():
            with self.subTest(name):
                order = list(range(len(symbols.split())))[::-1]
                self.assertEqual(groups(name, mirror=True), groups(name))
                self.assertEqual(groups(name, order=order), groups(name))


class TestMetalsAndLargeStructures(unittest.TestCase):
    AXES = [[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]]

    def _octahedron(self, ligands):
        return Q.equivalent_atoms(
            ["S"] + ligands,
            np.array([[0, 0, 0]] + self.AXES) * 1.6,
            [(0, k) for k in range(1, 7)],
            range(1, 7),
        )

    def test_octahedral_centre(self):
        self.assertEqual(self._octahedron(["F"] * 6), [[1, 2, 3, 4, 5, 6]])
        self.assertEqual(self._octahedron(["Cl"] + ["F"] * 5), [[3, 4, 5, 6]])
        self.assertEqual(
            self._octahedron(["Cl", "F", "Cl", "F", "F", "F"]),
            [[1, 3], [2, 4], [5, 6]],
        )

    def test_the_rings_of_ferrocene_rotate(self):
        symbols, coords, bonds = ["Fe"], [[0, 0, 0]], []
        for z, turn in ((1.66, 0.0), (-1.66, 0.2)):
            first = len(symbols)
            for symbol, radius in (("C", 1.22), ("H", 2.3)):
                for k in range(5):
                    angle = 2 * np.pi * k / 5 + turn
                    symbols.append(symbol)
                    coords.append([radius * np.cos(angle), radius * np.sin(angle), z])
            for k in range(5):
                bonds += [
                    (0, first + k),
                    (first + k, first + (k + 1) % 5),
                    (first + k, first + 5 + k),
                ]
        found = Q.equivalent_atoms(symbols, coords, bonds, range(len(symbols)))
        self.assertEqual([len(group) for group in found], [10, 10])

    def test_a_very_long_chain_does_not_fail(self):
        """The search is as deep as the chain is long."""
        count = 1500
        coords = [[1.27 * k, 0.4 * (-1) ** k, 0.0] for k in range(count)]
        bonds = [(k, k + 1) for k in range(count - 1)]
        for k in range(3):
            angle = 2 * np.pi * k / 3
            coords.append([-0.4, 0.4 + np.cos(angle), np.sin(angle)])
            bonds.append((0, count + k))
        found = Q.equivalent_atoms(
            ["C"] * count + ["H"] * 3, coords, bonds, range(count, count + 3)
        )
        self.assertEqual(found, [[count, count + 1, count + 2]])

    def test_ions_and_ghost_atoms_are_left_out(self):
        found = Q.equivalent_atoms(["*", "*", "Cl", "Cl"], np.eye(4, 3), [], range(4))
        self.assertEqual(found, [])


if __name__ == "__main__":
    unittest.main()
