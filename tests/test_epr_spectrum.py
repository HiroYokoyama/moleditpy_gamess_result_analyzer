"""Isotropic EPR spectrum: line pattern, curve and the window around them.

The couplings and g values of the line patterns are those of the methyl radical
(B3LYP/EPR-III) and the p-benzosemiquinone anion. The curve is compared with a
plain sum over every line, which shares no code with the plugin.
"""

import csv
import itertools
import math
import os
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import gui_harness
from _parser_loader import load_standalone_parser

W = gui_harness.load_isolated("epr_spectrum")
S = W.sim
V = gui_harness.load_isolated("epr_values")
FOLDER = os.path.join(HERE, "sample_outputs")

METHYL = (2.0026793, [(-65.1825, 0.5), (-65.1834, 0.5), (-65.1834, 0.5)])
SEMIQUINONE = (2.0052669, [(a, 0.5) for a in (-6.3986, -6.4116, -6.3986, -6.4116)])


def _model(case):
    """The case on a field axis in mT at 9.5 GHz."""
    g, nuclei = case
    return S.resonance_field(9.5, g), [(a * S.mt_per_mhz(g), i) for a, i in nuclei]


def _data(name, *changes):
    parser = load_standalone_parser("epr_spectrum").GAMESSParser()
    path = os.path.join(FOLDER, *name.split("/"))
    with open(path, encoding="utf-8") as handle:
        text = handle.read()
    for old, new in changes:
        assert old in text, old
        text = text.replace(old, new)
    parser.load_from_memory(text, path)
    return parser.data


def _line_sum(center, nuclei, width, x, gaussian, derivative):
    """Every m combination on its own."""
    projections = [[k - i for k in range(int(2 * i) + 1)] for _a, i in nuclei]
    total, count = np.zeros_like(x), 0
    for ms in itertools.product(*projections):
        u = x - center - sum(a * m for (a, _i), m in zip(nuclei, ms))
        if gaussian:
            s = width / 2
            y = np.exp(-(u**2) / (2 * s**2)) / (s * math.sqrt(2 * math.pi))
            y = -u / s**2 * y if derivative else y
        else:
            h = width * math.sqrt(3) / 2
            y = h / math.pi / (u**2 + h**2)
            y = -2 * u / (u**2 + h**2) * y if derivative else y
        total, count = total + y, count + 1
    return total / count


class TestLines(unittest.TestCase):
    def test_methyl_is_a_1331_quartet(self):
        center, nuclei = _model(METHYL)
        self.assertAlmostEqual(center, 338.9227, 3)
        fields, heights = S.hyperfine_lines(center, nuclei, 0.005)
        np.testing.assert_allclose(heights * 8, [1, 3, 3, 1])
        np.testing.assert_allclose(np.diff(fields), 2.3255, atol=2e-4)
        self.assertAlmostEqual(fields.mean(), center, 6)

    def test_semiquinone_is_a_14641_quintet(self):
        """The two calculated couplings differ by far less than a line width."""
        center, nuclei = _model(SEMIQUINONE)
        self.assertAlmostEqual(center, 338.4854, 3)
        fields, heights = S.hyperfine_lines(center, nuclei, 0.0015)
        np.testing.assert_allclose(heights * 16, [1, 4, 6, 4, 1])
        np.testing.assert_allclose(np.diff(fields), 0.22821, atol=1e-4)
        self.assertEqual(len(S.hyperfine_lines(center, nuclei, 0)[0]), 9)

    def test_number_of_lines_follows_the_spin(self):
        for spin in (0.5, 1.0, 1.5, 2.5, 3.5):
            with self.subTest(spin=spin):
                fields, heights = S.hyperfine_lines(330.0, [(2.0, spin)], 0)
                self.assertEqual(len(fields), 2 * spin + 1)
                np.testing.assert_allclose(heights, 1 / (2 * spin + 1))
                np.testing.assert_allclose(np.diff(fields), 2.0)

    def test_many_nuclei_stay_a_short_list(self):
        nuclei = [(0.1 * math.pi * (1 + 0.013 * k), 1.0) for k in range(60)]
        fields, heights = S.hyperfine_lines(330.0, nuclei, 0.001)
        self.assertLess(len(fields), 10_000)
        self.assertAlmostEqual(heights.sum(), 1.0)
        self.assertAlmostEqual((fields * heights).sum(), 330.0, 6)
        variance = sum(a * a * i * (i + 1) / 3 for a, i in nuclei)
        found = ((fields - 330.0) ** 2 * heights).sum()
        self.assertAlmostEqual(found / variance, 1.0, 3)


class TestCurve(unittest.TestCase):
    def test_agrees_with_a_sum_over_all_lines(self):
        mixed = (2.0043, [(82.5, 1.0), (-57.1, 0.5), (12.3, 1.5), (200.0, 2.5)])
        for name, case, width in (
            ("methyl", METHYL, 0.05),
            ("semiquinone", SEMIQUINONE, 0.02),
            ("mixed spins", mixed, 0.3),
        ):
            center, nuclei = _model(case)
            reach = S.half_extent(nuclei) * 1.2
            for gaussian, derivative in itertools.product((False, True), repeat=2):
                with self.subTest(name, gaussian=gaussian, derivative=derivative):
                    x, y, drawn = S.simulate(
                        center,
                        nuclei,
                        width,
                        center - reach,
                        center + reach,
                        gaussian,
                        derivative,
                    )
                    self.assertEqual(drawn, width)
                    expected = _line_sum(center, nuclei, width, x, gaussian, derivative)
                    # The absorption wings of the periodic copies are the largest error.
                    atol = 3e-4 * np.abs(expected).max()
                    np.testing.assert_allclose(y, expected, rtol=0, atol=atol)

    def test_width_is_the_peak_to_peak_width(self):
        for gaussian in (False, True):
            with self.subTest(gaussian=gaussian):
                x, y, _w = S.simulate(330.0, [], 0.4, 325.0, 335.0, gaussian)
                self.assertAlmostEqual(x[np.argmin(y)] - x[np.argmax(y)], 0.4, 1)
                self.assertLess(x[np.argmax(y)], x[np.argmin(y)])

    def test_a_range_too_wide_for_the_width_is_reported(self):
        x, _y, drawn = S.simulate(330.0, [], 0.001, 0.0, 10_000.0)
        self.assertGreater(drawn, 0.001)
        self.assertLess(len(x), 1_000_000)


class TestNames(unittest.TestCase):
    def test_ranges_are_shortened(self):
        atoms = [(0, "O"), (1, "C"), (2, "C"), (3, "C"), (5, "O"), (6, "C"), (7, "C")]
        self.assertEqual(S.atom_names(atoms), "O (0, 5), C (1-3, 6, 7)")


class TestValues(unittest.TestCase):
    """The conversion of GAMESS spin densities, and what stops the spectrum."""

    def test_conversion_agrees_with_the_couplings_of_gaussian(self):
        """Triplet CH2, UHF/6-31G(d), same structure in both programs.

        Gaussian printed 335.26596 (13C) and -66.95894 MHz (1H). For a triplet the
        coupling is that of the same density with one unpaired electron, halved.
        """
        name = "mo_reference/gms_ch2t_631gd_uhf/gms_ch2t_631gd_uhf.out"
        nuclei = V.epr_values(_data(name))["nuclei"]
        couplings = [n["a_mhz"] / 2 for n in nuclei]
        np.testing.assert_allclose(
            couplings, [335.26596, -66.95894, -66.95894], rtol=1e-5
        )

    def test_factor_is_that_of_the_fermi_contact_term(self):
        """The 1420.4 MHz of the hydrogen atom without corrections: 1422.8 MHz."""
        free_atom = V.MHZ_PER_AU * V._ISOTOPES["H"][2] / math.pi
        self.assertAlmostEqual(free_atom, 1422.81, 1)

    def test_every_isotope_has_a_possible_spin(self):
        for symbol, (mass, spin, g_n) in V._ISOTOPES.items():
            with self.subTest(symbol):
                self.assertIn(symbol, V.ELEMENTS)
                self.assertEqual(spin % 1 == 0.5, mass % 2 == 1)
                self.assertLess(abs(g_n), 6)

    def test_methyl_radical(self):
        values = V.epr_values(_data("basic/ch3_utddft.out"))
        self.assertEqual((values["reasons"], values["missing"]), ([], {}))
        self.assertEqual(
            [(n["index"], n["isotope"], n["spin"]) for n in values["nuclei"]],
            [(1, "13C", 0.5), (2, "1H", 0.5), (3, "1H", 0.5), (4, "1H", 0.5)],
        )
        self.assertAlmostEqual(values["nuclei"][0]["a_mhz"], 123.845, 3)

    def test_the_couplings_are_named_as_converted_and_g_as_missing(self):
        values = V.epr_values(_data("result_tables/nuclei.out"))
        self.assertEqual((values["g"], values["reasons"]), ([], []))
        self.assertIn("converted", values["source"])
        self.assertIn("converted", values["label"])

    def test_higher_spin_and_restricted_are_not_drawn(self):
        for name, words in (
            ("basic/o2_uhf_opt.out", ["multiplicity 3"]),
            ("job_outputs/rohf_nbo.out", ["SCFTYP=ROHF"]),
            ("basic/o2_rohf.out", ["multiplicity 3", "SCFTYP=ROHF"]),
        ):
            with self.subTest(name):
                reasons = V.epr_values(_data(name))["reasons"]
                self.assertEqual(len(reasons), len(words))
                for word, reason in zip(words, reasons):
                    self.assertIn(word, reason)

    def test_a_crossing_search_is_not_drawn(self):
        data = _data("basic/ch3_utddft.out")
        data["spin_density_source"]["run_type"] = "MEX"
        self.assertIn("crossing", V.epr_values(data)["reasons"][0])

    def test_values_of_an_excited_state_are_not_taken(self):
        data = _data("job_outputs/cis_uhf_tddft_opt.out")
        self.assertIn("no spin density", V.epr_values(data)["reasons"][0])

    def test_values_of_an_earlier_structure_are_not_drawn(self):
        data = _data("basic/ch3_utddft.out")
        self.assertFalse(data["spin_density_source"]["outdated"])
        title = "          ATOMIC SPIN DENSITY AT THE NUCLEUS (A.U.)"
        parser = load_standalone_parser("epr_outdated").GAMESSParser()
        parser.lines = [title, " COORDINATES OF ALL ATOMS ARE (ANGS)"]
        self.assertTrue(parser._spin_density_source(0)["outdated"])
        data["spin_density_source"]["outdated"] = True
        self.assertIn("earlier structure", V.epr_values(data)["reasons"][0])

    def test_ecp_uncalculated_and_ghost_nuclei(self):
        values = V.epr_values(_data("basic/sh_ecp_uhf.out"))
        self.assertEqual([n["symbol"] for n in values["nuclei"]], ["H"])
        self.assertEqual(list(values["missing"].values()), [[(1, "S")]])
        data = _data("basic/ch3_utddft.out")
        data["nuclear_properties"]["spin_density"][1]["values"][0] = None
        data["atom_ghost"] = [False, False, True, False]
        values = V.epr_values(data)
        self.assertEqual([n["index"] for n in values["nuclei"]], [1, 4])
        self.assertEqual(list(values["missing"].values()), [[(2, "H")]])

    def test_an_output_without_spin_densities_says_so(self):
        self.assertIn("no spin density", V.epr_values({})["reasons"][0])


class TestWindow(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.tmp = folder.name
        saved = W.__file__
        W.__file__ = os.path.join(self.tmp, "module.py")
        self.addCleanup(lambda: setattr(W, "__file__", saved))

    def _open(self, case=METHYL, carbon=None, with_g=True, missing=None):
        g, nuclei = case
        rows = [("H", "1H", i, a) for a, i in nuclei]
        if carbon is not None:
            rows.insert(0, ("C", "13C", 0.5, carbon))
        values = {
            "reasons": [],
            "g": [("SCF", g)] if with_g else [],
            "missing": missing or {},
            "label": "A(iso)",
            "source": "A(iso) as printed.",
            "nuclei": [
                {"index": k, "symbol": sym, "isotope": iso, "spin": spin, "a_mhz": a}
                for k, (sym, iso, spin, a) in enumerate(rows)
            ],
        }
        return W.EprSpectrumDialog(None, values, os.path.join(self.tmp, "job.out"))

    def _export(self, dialog, name):
        path = os.path.join(self.tmp, "epr.csv")
        with patch.object(
            W.QFileDialog, "getSaveFileName", return_value=(path, ""), create=True
        ):
            getattr(dialog, name)()
        with open(path, encoding="utf-8-sig", newline="") as handle:
            rows = list(csv.reader(handle))
        notes = [row[0] for row in rows if row[0].startswith("#")]
        body = rows[len(notes) :]
        return notes, body[0], np.array(body[1:], dtype=float)

    def test_opens_on_the_calculated_lines_alone(self):
        dialog = self._open()
        self.assertFalse(dialog.chk_curve.isChecked())
        fields, heights = dialog.lines(0.01)
        np.testing.assert_allclose(heights * 3, [1, 3, 3, 1])
        self.assertAlmostEqual(fields.mean(), 338.9227, 3)

    def test_without_g_there_is_no_field(self):
        dialog = self._open(with_g=False)
        self.assertEqual([u[0] for u in dialog.units], ["MHz"])
        self.assertFalse(dialog.spin_frequency.isEnabled())
        self.assertFalse(dialog.chk_g.isChecked())
        self.assertEqual(dialog.axis_label(), "Offset from the centre (MHz)")
        lines, _heights = dialog.lines(0.01)
        np.testing.assert_allclose(lines[[0, -1]], [-97.7747, 97.7747], atol=1e-4)
        notes = dialog.notes(True)
        self.assertIn("g not calculated", notes[0])
        self.assertNotIn("GHz", " ".join(notes))
        self.assertNotIn("second-order", dialog.lbl_values.text())

    def _choose_g(self, dialog, checked=True):
        dialog.chk_g.setChecked(checked)
        dialog.on_choose_g(checked)

    def test_a_chosen_g_gives_a_field_and_is_named_as_chosen(self):
        dialog = self._open(with_g=False)
        self._choose_g(dialog)
        self.assertEqual(dialog.axis_label(), "Magnetic field (mT)")
        self.assertTrue(dialog.spin_frequency.isEnabled())
        self.assertIn("g = 2.00232, microwave", " ".join(dialog.notes(False)))
        dialog.spin_g.setValue(2.00268)
        dialog.on_own_g(2.00268)
        self.assertAlmostEqual(dialog.lines(0.01)[0][0], 335.4344, 3)
        title = dialog.canvas.axes.get_title(loc="left")
        for text in (title, "\n".join(self._export(dialog, "save_lines")[0])):
            self.assertIn("Calculated: A(iso); g not calculated", text)
            self.assertIn(
                "Chosen, not calculated: g = 2.00268, microwave frequency 9.5 GHz",
                text,
            )
        dialog.combo_unit.setCurrentIndex(2)
        dialog.on_unit(2)
        self.assertNotIn("Chosen", " ".join(dialog.notes(False)))

    def test_without_the_chosen_g_the_field_is_gone(self):
        dialog = self._open(with_g=False)
        self._choose_g(dialog)
        self._choose_g(dialog, False)
        self.assertEqual([u[0] for u in dialog.units], ["MHz"])
        self.assertFalse(dialog.spin_frequency.isEnabled())
        self.assertAlmostEqual(dialog.spin_width.value(), 1.4, 2)
        self.assertNotIn("Chosen", " ".join(dialog.notes(False)))

    def test_a_chosen_g_is_off_in_the_next_window(self):
        dialog = self._open(with_g=False)
        self._choose_g(dialog)
        dialog.save_settings()
        following = self._open(with_g=False)
        self.assertFalse(following.chk_g.isChecked())
        self.assertEqual(following.axis_label(), "Offset from the centre (MHz)")

    def test_a_calculated_g_cannot_be_replaced(self):
        self.assertIsNone(self._open().chk_g)

    def test_rare_isotopes_are_left_out_until_ticked(self):
        dialog = self._open(carbon=81.2111)
        self.assertEqual([n["used"] for n in dialog.nuclei], [False] + [True] * 3)
        self.assertEqual(len(dialog.lines(0.01)[0]), 4)
        self.assertIn("Left out: C (0)", dialog.notes(False))
        with patch.object(dialog, "_selected", return_value=[0]):
            dialog.set_used(True)
        self.assertEqual(len(dialog.lines(0.01)[0]), 8)

    def test_averaging_is_off_until_asked_for_and_then_named(self):
        dialog = self._open((2.0, [(-10.0, 0.5), (4.0, 0.5), (30.0, 0.5)]))
        self.assertEqual(W.average_couplings(dialog.nuclei), [-10.0, 4.0, 30.0])
        self.assertNotIn("Averaged", " ".join(dialog.notes(True)))
        with patch.object(dialog, "_selected", return_value=[0, 1]):
            dialog.average_selected()
            self.assertEqual(W.average_couplings(dialog.nuclei), [-3.0, -3.0, 30.0])
            self.assertIn("Averaged couplings: H (0, 1)", dialog.notes(False))
            dialog.separate_selected()
        self.assertEqual(W.average_couplings(dialog.nuclei), [-10.0, 4.0, 30.0])

    def test_different_isotopes_are_not_averaged(self):
        dialog = self._open(carbon=81.2111)
        with patch.object(dialog, "_selected", return_value=[0, 1]):
            with patch.object(W.QMessageBox, "information") as message:
                dialog.average_selected()
        message.assert_called_once()
        self.assertEqual({n["group"] for n in dialog.nuclei}, {0})

    def test_every_axis_shows_the_same_curve(self):
        dialog = self._open()
        dialog.chk_curve.setChecked(True)
        dialog.redraw()
        _h, (mt, y_mt) = dialog.curves()
        for index, scale in ((1, 10.0), (2, 1 / S.mt_per_mhz(METHYL[0]))):
            dialog.combo_unit.setCurrentIndex(index)
            dialog.on_unit(index)
            _h, (x, y) = dialog.curves()
            shift = 338.9227 * scale if index == 2 else 0.0
            np.testing.assert_allclose(
                np.interp(mt * scale - shift, x, y)[50:-50], y_mt[50:-50], atol=0.02
            )

    def test_own_range_is_kept(self):
        dialog = self._open()
        dialog.chk_auto.setChecked(False)
        dialog.on_auto(False)
        dialog.spin_min.setValue(337.0)
        dialog.spin_max.setValue(339.0)
        x = dialog.curves()[1][0]
        self.assertAlmostEqual(x[0], 337.0, 2)
        self.assertAlmostEqual(x[-1], 339.0, 2)

    def test_exported_lines_hold_calculated_values(self):
        missing = {"No calculated coupling, no splitting drawn": [(4, "O")]}
        dialog = self._open(missing=missing)
        notes, headers, values = self._export(dialog, "save_lines")
        self.assertEqual(headers, ["Magnetic field (mT)", "Relative intensity"])
        text = "\n".join(notes)
        self.assertIn("Chosen, not calculated: microwave frequency 9.5 GHz", text)
        self.assertIn("O (4)", text)
        self.assertNotIn("Lorentzian", text)
        self.assertAlmostEqual(values[0, 0], 335.4345, 3)
        self.assertAlmostEqual(values[:, 1].max(), 1.0)

    def test_exported_curve_names_what_was_chosen(self):
        notes, headers, values = self._export(self._open(), "save_csv")
        self.assertEqual(headers[1], "First derivative (arb. units)")
        self.assertIn("Lorentzian lines, ΔBpp = 0.05 mT", "\n".join(notes))
        self.assertAlmostEqual(np.abs(values[:, 1]).max(), 1.0)
        self.assertAlmostEqual(values[np.argmax(values[:, 1]), 0], 337.735, 2)

    def test_picture_carries_the_notes(self):
        dialog = self._open()
        title = dialog.canvas.axes.get_title(loc="left")
        self.assertIn("Calculated: A(iso), g(iso) = 2.00268", title)
        self.assertIn("not calculated: microwave frequency", title)

    def test_settings_survive_but_not_the_range(self):
        dialog = self._open()
        dialog.spin_frequency.setValue(34.0)
        dialog.combo_mode.setCurrentIndex(1)
        dialog.combo_unit.setCurrentIndex(1)
        dialog.on_unit(1)
        dialog.spin_width.setValue(0.8)
        dialog.save_settings()
        without_g = self._open(with_g=False)
        self.assertEqual(without_g.spin_width.value(), 1.4)
        without_g.save_settings()
        other = self._open(SEMIQUINONE)
        self.assertEqual(other.spin_frequency.value(), 34.0)
        self.assertEqual(other.combo_mode.currentText(), "Absorption")
        self.assertEqual(other.combo_unit.currentText(), "G")
        self.assertAlmostEqual(other.spin_width.value(), 0.8)
        self.assertTrue(other.chk_auto.isChecked())


if __name__ == "__main__":
    unittest.main()
