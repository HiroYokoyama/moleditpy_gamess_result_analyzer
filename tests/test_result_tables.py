"""Property tables, vibronic spectrum and density of states.

The outputs in sample_outputs/result_tables were run for this suite with GAMESS 2024 R2.
Expected values are the numbers printed there. What the plugin computes itself is
tested in test_against_gamess_grids.py.
"""

import os
import re
import sys
import unittest
from unittest.mock import MagicMock

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import gui_harness
from _parser_loader import load_standalone_parser

FOLDER = os.path.join(HERE, "sample_outputs", "result_tables")
_PARSED = {}


def _data(name):
    if name not in _PARSED:
        parser = load_standalone_parser("result_tables").GAMESSParser()
        path = os.path.join(FOLDER, name + ".out")
        with open(path, encoding="utf-8") as handle:
            parser.load_from_memory(handle.read(), path)
        _PARSED[name] = parser.data
    return _PARSED[name]


class TestElectricProperties(unittest.TestCase):
    def test_moments(self):
        quadrupole, octupole = _data("nuclei")["multipoles"]
        self.assertEqual(quadrupole["unit"], "Buckingham")
        self.assertEqual(dict(quadrupole["components"])["YY"], 1.535237)
        self.assertEqual(len(octupole["components"]), 10)
        self.assertEqual(dict(octupole["components"])["YYZ"], -1.343633)
        self.assertEqual(dict(octupole["components"])["ZZZ"], 0.681333)

    def test_tdhf_polarizabilities_keep_their_frequency(self):
        static, dynamic = _data("tdhf")["polarizabilities"]
        self.assertEqual((static["frequency"], static["isotropic"]), (0.0, 5.9934))
        self.assertEqual((dynamic["frequency"], dynamic["isotropic"]), (0.0773, 6.0992))
        self.assertEqual(
            [dynamic["tensor"][k][k] for k in range(3)], [5.2265, 7.2541, 5.8168]
        )

    def test_finite_field(self):
        energy, dipole = _data("finite_field")["polarizabilities"]
        self.assertEqual(energy["tensor"][1], [0.0, 7.1609534, 0.0])
        self.assertEqual(dipole["tensor"][2], [0.0, 0.0, 5.7183218])
        self.assertEqual(dict(energy["beta"])["ZZ"][2], 4.2476884)
        self.assertEqual(dict(dipole["gamma"])["XX"][0], 767.90479)

    def test_raman_job(self):
        parser = load_standalone_parser("raman").GAMESSParser()
        path = os.path.join(FOLDER, "..", "basic", "water_raman.out")
        with open(path, encoding="utf-8") as fh:
            parser.load_from_memory(fh.read(), path)
        (alpha,) = parser.data["polarizabilities"]
        self.assertEqual((alpha["unit"], alpha["isotropic"]), ("Å³", 0.70461))
        self.assertEqual(
            [alpha["tensor"][k][k] for k in range(3)], [0.41172, 0.98969, 0.71241]
        )


class TestSeveralOrigins(unittest.TestCase):
    def test_moments_about_each_point_are_kept_apart(self):
        with open(os.path.join(FOLDER, "nuclei.out"), encoding="utf-8") as fh:
            text = fh.read()
        head = text.index(" POINT   1", text.index("ELECTROSTATIC MOMENTS"))
        end = text.index("-----", head)
        end = text.rindex("\n", 0, end) + 1
        block = text[head:end]
        other = block.replace("POINT   1", "POINT   2").replace("0.114757", "1.000000")
        parser = load_standalone_parser("points").GAMESSParser()
        parser.load_from_memory(text[:end] + other + text[end:], "x.out")
        found = parser.data["multipoles"]
        self.assertEqual([len(m["components"]) for m in found], [6, 10, 6, 10])
        self.assertEqual(found[0]["title"], "Quadrupole about (0, 0, 0.114757) Bohr")
        self.assertEqual(found[2]["title"], "Quadrupole about (0, 0, 1) Bohr")

    def test_an_overflowed_value_keeps_its_row(self):
        with open(os.path.join(FOLDER, "nuclei.out"), encoding="utf-8") as fh:
            text = fh.read()
        parser = load_standalone_parser("stars").GAMESSParser()
        parser.load_from_memory(text.replace("191.502174", "**********"), "x.out")
        rows = parser.data["nuclear_properties"]["density"]
        self.assertEqual([row["values"][0] for row in rows], [None, 0.420918, 0.420917])


class TestNuclei(unittest.TestCase):
    def test_properties_at_the_nuclei(self):
        tables = _data("nuclei")["nuclear_properties"]
        self.assertEqual(
            [row["atom"] for row in tables["density"]], ["1 N", "2 H", "3 H"]
        )
        hydrogen = [-0.0144824, 0.20322, 0.21770]
        self.assertEqual(
            [(row["atom"], row["values"]) for row in tables["spin_density"]],
            [
                ("1 N", [0.1041368, 95.80316, 95.69902]),
                ("2 H", hydrogen),
                ("3 H", hydrogen),
            ],
        )
        self.assertEqual(tables["density"][0]["values"], [191.502174])
        self.assertEqual(
            tables["potential"][2]["values"], [-5.014542, 3.968468, -1.046074]
        )
        self.assertEqual(
            tables["efg"][1]["values"],
            [0, 0.042338, -0.024187, 0.048760]
            + [0.180830, -0.163284, -0.017546, 0, 0, 0.275343],
        )

    def test_charges_with_an_ecp_on_equal_atoms(self):
        """GAMESS refers to the first atom for a repeated ECP, without its core."""
        self.assertEqual(_data("ecp_repeated")["nuclear_charges"], [19.0, 7.0, 7.0])


class TestNoRowIsLost(unittest.TestCase):
    """Rows counted a second time straight from the text of every output."""

    def test_nuclear_tables_list_every_atom(self):
        folder = os.path.join(HERE, "sample_outputs", "job_outputs")
        found = 0
        for name in sorted(os.listdir(folder)):
            if not name.endswith(".out"):
                continue
            path = os.path.join(folder, name)
            with open(path, encoding="utf-8") as fh:
                text = fh.read()
            if "ATOMIC SPIN DENSITY AT THE NUCLEUS" not in text:
                continue
            parser = load_standalone_parser("rows").GAMESSParser()
            parser.load_from_memory(text, path)
            rows = parser.data["nuclear_properties"].get("spin_density")
            if rows is None:
                continue  # only an earlier geometry or an excited state has it
            found += 1
            with self.subTest(output=name):
                self.assertEqual(
                    [row["atom"] for row in rows],
                    [f"{i} {s}" for i, s in enumerate(parser.data["atoms"], start=1)],
                )
                for spin, alpha, beta in (row["values"] for row in rows):
                    self.assertAlmostEqual(spin, alpha - beta, 4)
        self.assertGreaterEqual(found, 5)

    def test_spin_orbit_tables(self):
        with open(os.path.join(FOLDER, "soc.out"), encoding="utf-8") as fh:
            text = fh.read()
        soc = _data("soc")["soc"]
        self.assertEqual(
            len(soc["couplings"]),
            len(
                re.findall(r"^ +\d+ \( *\d+\) \| +\d+ \( *\d+\) \|", text, re.MULTILINE)
            ),
        )


class TestSolvation(unittest.TestCase):
    def test_smd(self):
        solvation = _data("smd")["solvation"]
        settings = dict(solvation["settings"])
        self.assertEqual((settings["Model"], settings["SOLVNT"]), ("SMD", "WATER"))
        kcal = dict(solvation["kcal"])
        self.assertEqual(kcal["FREE ENERGY OF SOLVATION"], "-7.66")
        self.assertEqual(
            kcal["FREE ENERGY OF SOLVATION (1 ATM STANDARD STATE)"], "-5.77"
        )
        self.assertEqual(dict(solvation["hartree"])["CDS INTERACTION"], "0.0022985116")

    def test_pcm(self):
        solvation = _data("pcm")["solvation"]
        self.assertEqual(dict(solvation["settings"])["Model"], "PCM")
        self.assertEqual(
            dict(solvation["hartree"])["ELECTROSTATIC INTERACTION"], "-0.0113090165"
        )
        self.assertEqual(dict(solvation["kcal"])["TOTAL INTERACTION"], "-7.10")
        self.assertEqual(
            dict(solvation["kcal"])["GAS PHASE TO SOLVENT, ELEC+CAV+DIS+REP"], "-6.491"
        )

    def test_a_displaced_geometry_is_left_out(self):
        """A numerical hessian prints the summary for its last displacement only."""
        path = os.path.join(FOLDER, "..", "job_outputs", "pcm_opt_run2.out")
        parser = load_standalone_parser("displaced").GAMESSParser()
        with open(path, encoding="utf-8") as fh:
            parser.load_from_memory(fh.read(), path)
        self.assertIsNone(parser.data["solvation"])


class TestInteraction(unittest.TestCase):
    def test_lmoeda_basis_sets_are_kept_apart(self):
        own, full = _data("lmoeda_dft")["interaction"]
        self.assertEqual(own["title"], "CMOEDA, own basis set")
        self.assertEqual(own["rows"][0], ("ELECTROSTATIC ENERGY", "-0.013089", "-8.21"))
        self.assertEqual(
            full["rows"][4], ("DFT DISPERSION ENERGY", "-0.003930", "-2.47")
        )
        for table in (own, full, *_data("lmoeda")["interaction"]):
            *terms, total = [float(row[1]) for row in table["rows"]]
            self.assertAlmostEqual(sum(terms), total, 5)

    def test_morokuma(self):
        (table,) = _data("morokuma")["interaction"]
        rows = {label: (eh, kcal) for label, eh, kcal in table["rows"]}
        self.assertEqual(rows["TOTAL INTERACTION ENERGY"], ("-0.009026", "-5.66"))
        self.assertEqual(rows["CHARGE TRANSFER ENERGY, MON= 2"], ("-0.002612", "-1.64"))
        self.assertAlmostEqual(
            sum(float(row[1]) for row in table["rows"][:5]), -0.009026, 5
        )


class TestSpinOrbit(unittest.TestCase):
    def test_levels_and_couplings(self):
        soc = _data("soc")["soc"]
        self.assertEqual(len(soc["levels"]), 7)
        self.assertEqual(soc["levels"][3], (11735.0346, -38.8673452484))
        first, _second, third = soc["couplings"]
        self.assertEqual((first["mult"], first["root"]), ((1, 3), (1, 1)))
        self.assertEqual((first["full"], first["one_electron"]), (9.41, 19.23))
        self.assertEqual((third["mult"], third["full"]), ((3, 3), 13.11))


class TestCutOff(unittest.TestCase):
    def test_no_partial_density_at_any_cut(self):
        """However a running job's log ends, all electrons are there or none is drawn."""
        analysis = gui_harness.load_isolated("density_analysis")
        density = gui_harness.load_isolated("density")
        path = os.path.join(FOLDER, "..", "basic", "o2_uhf_opt.out")
        with open(path, encoding="utf-8") as fh:
            lines = fh.read().split("\n")
        first = next(i for i, l in enumerate(lines) if "EIGENVECTORS" in l)
        drawn = refused = 0
        for cut in range(first, len(lines), len(lines) // 60):
            parser = load_standalone_parser("cut").GAMESSParser()
            parser.load_from_memory("\n".join(lines[:cut]), path)
            dialog = analysis.DensityDialog.__new__(analysis.DensityDialog)
            dialog.parent_dlg = MagicMock(parser=parser)
            try:
                _rows, weights = density.occupied_orbitals(
                    parser.data["mo_coeffs"], parser.data["orbital_energies"]
                )
            except density.IncompleteOrbitalsError:
                refused += 1
                continue
            if analysis.DensityDialog._charges_consistent(dialog):
                drawn += 1
                self.assertAlmostEqual(sum(weights), 16)
            else:
                refused += 1
        self.assertGreater(refused, 3)
        self.assertGreater(drawn, 0)


class TestTabs(unittest.TestCase):
    def setUp(self):
        self.tables = gui_harness.load_isolated("result_tables")
        self.makers = [
            getattr(self.tables, name)
            for name in (
                "electric_tabs",
                "nuclear_tabs",
                "solvation_tabs",
                "interaction_tabs",
                "soc_tabs",
            )
        ]

    def test_every_row_fills_its_columns(self):
        names = [n[:-4] for n in sorted(os.listdir(FOLDER)) if n.endswith(".out")]
        titles = set()
        for name in names:
            for make in self.makers:
                for title, headers, rows in make(_data(name)):
                    titles.add(title)
                    with self.subTest(output=name, tab=title):
                        self.assertTrue(rows)
                        self.assertEqual({len(r) for r in rows}, {len(headers)})
        self.assertGreaterEqual(len(titles), 15)

    def test_no_data_means_no_tabs(self):
        for make in self.makers:
            self.assertEqual(make({}), [])


class TestDensityOfStates(unittest.TestCase):
    def setUp(self):
        self.curves = gui_harness.load_isolated("curve_analysis")

    def test_integrates_to_the_number_of_levels(self):
        grid = np.linspace(-20, 20, 8001)
        dos = self.curves.density_of_states([-5.0, 0.0, 3.0], grid, 0.5)
        self.assertAlmostEqual(float(dos.sum() * (grid[1] - grid[0])), 3.0, 6)
        half = self.curves.density_of_states([0.0], [0.0, 0.25], 0.5)
        self.assertAlmostEqual(half[1] / half[0], 0.5)

    def test_occupied_part_counts_electrons(self):
        """A singly occupied ROHF level holds one electron, not two."""
        dialog = self.curves.DosDialog.__new__(self.curves.DosDialog)
        dialog.levels = {"restricted": [(-9.0, 2.0), (-5.0, 1.0), (3.0, 0.0)]}
        dialog.homo = -5.0
        for name, value in (("spin_min", -20), ("spin_max", 15), ("spin_fwhm", 0.5)):
            setattr(dialog, name, MagicMock(value=MagicMock(return_value=value)))
        dialog.chk_shift = MagicMock(isChecked=MagicMock(return_value=False))
        _headers, (grid, total, occupied) = dialog.curves()
        step = grid[1] - grid[0]
        self.assertAlmostEqual(float(total.sum() * step), 6.0, 6)
        self.assertAlmostEqual(float(occupied.sum() * step), 3.0, 6)

    def _dialog(self, levels, low, high, fwhm, cut=False):
        dialog = self.curves.DosDialog.__new__(self.curves.DosDialog)
        dialog.levels, dialog.homo, dialog.cut = {"restricted": levels}, None, cut
        for name, value in (("spin_min", low), ("spin_max", high), ("spin_fwhm", fwhm)):
            setattr(dialog, name, MagicMock(value=MagicMock(return_value=value)))
        dialog.chk_shift = MagicMock(isChecked=MagicMock(return_value=False))
        return dialog

    def test_dos_ends_with_the_printed_virtual_orbitals(self):
        """Zero above the last printed level would read as an absence of states."""
        for name, wanted in (("benzene_opt_hess", True), ("water_rhf_mo", False)):
            parser = load_standalone_parser("cut_virtuals").GAMESSParser()
            path = os.path.join(FOLDER, "..", "basic", name + ".out")
            with open(path, encoding="utf-8") as fh:
                parser.load_from_memory(fh.read(), path)
            data = parser.data
            levels = self.curves.orbital_levels(data["orbital_energies"])["restricted"]
            last = max(e for e, _o in levels)
            with self.subTest(output=name):
                self.assertIs(data["virtual_orbitals_cut"], wanted)
                _headers, columns = self._dialog(
                    levels, -20, last + 5, 0.5, wanted
                ).curves()
                above = columns[0] > last
                self.assertIs(bool(np.isnan(columns[1][above]).all()), wanted)
                self.assertFalse(np.isnan(columns[1][~above]).any())
                self.assertFalse(np.isnan(columns[2]).any())

    def test_narrow_levels_keep_their_height(self):
        dialog = self._dialog([(-5.00314, 2.0)], -20, 10, 0.01)
        _headers, columns = dialog.curves()
        peak = 2.0 * 2.0 * np.sqrt(np.log(2.0) / np.pi) / 0.01
        self.assertAlmostEqual(columns[1].max() / peak, 1.0, 2)

    def test_levels_by_spin(self):
        levels = self.curves.orbital_levels(_data("nuclei")["orbital_energies"])
        self.assertEqual(set(levels), {"alpha", "beta"})
        self.assertEqual(sum(o for _e, o in levels["alpha"]), 5)
        self.assertEqual(sum(o for _e, o in levels["beta"]), 4)


if __name__ == "__main__":
    unittest.main()
