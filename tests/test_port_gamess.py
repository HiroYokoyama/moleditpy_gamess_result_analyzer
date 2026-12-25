"""Regression tests for wrong results fixed in the sibling plugins and ported here."""

import csv
import importlib
import math
import os
import sys
import tempfile
import types
import unittest
from unittest.mock import MagicMock, patch

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gui_harness
import test_mo_orthonormality as _overlap

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
_SAMPLES = os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "sample_outputs", "basic"
)
_PKG = "_gamess_parser_only"

#: FWHM-to-width factor of the widget's exp(-((x-x0)/sigma)^2) lineshape
FWHM_TO_SIGMA = 1.6651092223153954

F = gui_harness.load_isolated("freq_analysis")
T = gui_harness.load_isolated("tddft_analysis")
S = gui_harness.load_isolated("spectrum_widget")


def _ir_modes():
    return [{"freq": 0.0, "ir": 0.0, "raman": 0.0, "vector": []}] * 6 + [
        {"freq": 1700.0, "ir": 100.0, "raman": 0.0, "vector": []}
    ]


class TestIRSigmaIsTheStandardDeviation(unittest.TestCase):
    """The IR/Raman window's "Sigma" is the band's Gaussian standard deviation."""

    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        saved = F.__file__
        F.__file__ = os.path.join(self._tmp.name, "freq_analysis.py")
        self.addCleanup(lambda: setattr(F, "__file__", saved))
        mw = MagicMock()
        mw.init_manager.current_file_path = os.path.join(self._tmp.name, "job.out")
        self.dlg = F.FrequencyDialog(
            mw, _ir_modes(), ["C"], [[0.0, 0.0, 0.0]], MagicMock()
        )
        self.dlg.settings_file = os.path.join(self._tmp.name, "settings.json")
        self.win = F.FreqSpectrumWindow(self.dlg, _ir_modes())

    def _drawn_fwhm(self):
        path = os.path.join(self._tmp.name, "ir.csv")
        self.win.chk_auto_x.setChecked(True)
        self.win.spectrum.set_auto_x_range()
        self.assertTrue(self.win.spectrum.save_csv(path))
        with open(path, encoding="utf-8") as f:
            rows = [(float(a), float(b)) for a, b in list(csv.reader(f))[1:]]
        top = max(y for _, y in rows)
        above = [x for x, y in rows if y >= top / 2]
        return max(above) - min(above)

    def test_default_sigma_draws_its_fwhm(self):
        # The default 20 cm-1 drew a 33.3 cm-1 FWHM instead of 47.1 cm-1.
        sigma = self.win.spin_sigma.value()
        fwhm = 2.0 * math.sqrt(2.0 * math.log(2.0)) * sigma
        self.assertAlmostEqual(self._drawn_fwhm(), fwhm, delta=0.05 * fwhm)

    def test_a_changed_sigma_draws_its_fwhm(self):
        self.win.spin_sigma.setValue(8.0)
        self.win.spin_sigma.valueChanged.emit(8.0)
        fwhm = 2.0 * math.sqrt(2.0 * math.log(2.0)) * 8.0
        self.assertAlmostEqual(self._drawn_fwhm(), fwhm, delta=0.05 * fwhm)


class _QtRoundingSpinBox(T.QDoubleSpinBox):
    """QDoubleSpinBox that rounds to its decimals (2 unless set), as Qt does."""

    def setDecimals(self, d):
        self.__dict__["_decimals"] = d

    def decimals(self):
        return self.__dict__.get("_decimals", 2)

    def setValue(self, v):
        super().setValue(round(v, self.decimals()))


class TestTDDFTBroadeningInEV(unittest.TestCase):
    """Switching the FWHM to eV must not round the band width."""

    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmp.cleanup)
        excitations = [
            {"state": 1, "energy_nm": 250.0, "energy_cm": 40000.0, "osc": 0.1}
        ]
        with patch.object(T, "QDoubleSpinBox", _QtRoundingSpinBox):
            self.dlg = T.TDDFTDialog(MagicMock(), excitations)
        self.dlg.settings_file = os.path.join(self._tmp.name, "settings.json")
        self.dlg.spin_sigma.setValue(3000.0)
        self.dlg.update_spectrum_sigma()

    def _fwhm_cm(self):
        return self.dlg.spectrum.sigma * T.FWHM_TO_SIGMA

    def test_switching_to_ev_keeps_the_drawn_fwhm(self):
        # 3000 cm-1 became 0.37 eV, i.e. 2984 cm-1.
        self.dlg.combo_sigma_unit.setCurrentIndex(1)
        self.dlg.on_sigma_unit_changed()
        self.assertAlmostEqual(self._fwhm_cm(), 3000.0, delta=1.0)

    def test_a_round_trip_restores_the_wavenumber_value(self):
        self.dlg.combo_sigma_unit.setCurrentIndex(1)
        self.dlg.on_sigma_unit_changed()
        self.dlg.combo_sigma_unit.setCurrentIndex(0)
        self.dlg.on_sigma_unit_changed()
        self.assertAlmostEqual(self.dlg.spin_sigma.value(), 3000.0, delta=1.0)


class TestSphericalFunctionsAreUnitNorm(unittest.TestCase):
    def test_every_pure_d_f_g_function_has_unit_angular_norm(self):
        # The 6-digit 0.866025 left d(x^2-y^2) at norm 0.9999991.
        engine = _overlap.ENGINE.BasisSetEngine([])
        for l in (2, 3, 4):
            for k, comps in enumerate(engine.basis_definitions[l]):
                norm = sum(
                    wa * wb * engine._angular_overlap(a, b)
                    for wa, a in comps
                    for wb, b in comps
                )
                with self.subTest(l=l, component=k):
                    self.assertAlmostEqual(norm, 1.0, delta=1e-12)


class TestWavelengthRangeOfEnergyBroadenedBands(unittest.TestCase):
    """A band broadened in cm-1 must fit the nm window it is shown and exported in."""

    # One 700 nm state, 3000 cm-1 FWHM: its half-maximum points lie at
    # 633.5 nm and 782.1 nm. The fixed 50 nm margin showed and exported only
    # 650..750 nm, cutting the band at 69 % and 76 % of its height.
    BLUE_HALF_MAX = 1e7 / (1e7 / 700.0 + 1500.0)
    RED_HALF_MAX = 1e7 / (1e7 / 700.0 - 1500.0)

    def _widget(self):
        w = S.SpectrumWidget(
            [{"energy_nm": 700.0, "osc": 0.1}],
            x_key="energy_nm",
            y_key="osc",
            x_unit="Wavelength (nm)",
        )
        w.broaden_in_energy = True
        w.normalization_mode = "area"
        w.sigma = 3000.0 / FWHM_TO_SIGMA
        w.plot_spectrum()
        return w

    def test_auto_range_shows_the_whole_band(self):
        lo, hi = sorted(self._widget().canvas.axes.get_xlim())
        self.assertLess(lo, self.BLUE_HALF_MAX)
        self.assertGreater(hi, self.RED_HALF_MAX)

    def test_csv_export_holds_the_whole_band(self):
        w = self._widget()
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        path = os.path.join(tmp.name, "uv.csv")
        self.assertTrue(w.save_csv(path))
        with open(path, encoding="utf-8") as f:
            rows = [[float(v) for v in r] for r in list(csv.reader(f))[1:]]
        y = [r[1] for r in rows]
        self.assertLess(y[0], 1e-3 * max(y))
        self.assertLess(y[-1], 1e-3 * max(y))

    def test_curve_spans_a_wider_manual_range(self):
        # The curve stopped at 800 nm, at 37 % of its height, whatever the range.
        w = self._widget()
        w.set_x_range(500.0, 1000.0)
        x = w.canvas.axes.lines[0].get_xdata()
        self.assertGreaterEqual(max(x), 1000.0)
        self.assertLessEqual(min(x), 500.0)


def _load_parser_module(name):
    """Import one package module without running the plugin's __init__."""
    if _PKG not in sys.modules:
        package = types.ModuleType(_PKG)
        package.__path__ = [os.path.join(_ROOT, "gamess_result_analyzer")]
        package.PLUGIN_VERSION = "test"
        sys.modules[_PKG] = package
    return importlib.import_module(f"{_PKG}.{name}")


def _parse_text(text, name="job.out"):
    parser = _load_parser_module("parser").GAMESSParser()
    parser.load_from_memory(text, name)
    return parser.data


def _sample_text(name):
    with open(os.path.join(_SAMPLES, name + ".out"), encoding="utf-8") as handle:
        return handle.read()


class TestTDDFTStatesUseTheirOwnPrecision(unittest.TestCase):
    """Each state's block prints 6 decimals; the summary only 3 (eV) and 4 (f)."""

    def test_oscillator_strengths_come_from_the_state_blocks(self):
        states = _parse_text(_sample_text("h2co_tddft"), "h2co_tddft.out")["tddft"]
        # The summary's 0.0015 was 3 % below state 3's printed 0.001543.
        self.assertEqual(
            [s["osc"] for s in states],
            [0.0, 0.156681, 0.001543, 0.042573, 0.0],
        )
        self.assertEqual(states[2]["osc_len"], 0.001543)

    def test_energies_come_from_the_state_blocks(self):
        states = _parse_text(_sample_text("h2co_tddft"), "h2co_tddft.out")["tddft"]
        self.assertEqual(
            [s["energy_ev"] for s in states],
            [4.062028, 9.07743, 9.125586, 9.747936, 10.291233],
        )
        self.assertAlmostEqual(states[2]["energy_nm"], 1239.84193 / 9.125586, 3)

    def test_a_weak_band_is_not_rounded_to_zero(self):
        text = _sample_text("h2co_tddft").replace(
            "OSCILLATOR STRENGTH =    0.001543", "OSCILLATOR STRENGTH =    0.000042"
        )
        states = _parse_text(text)["tddft"]
        self.assertEqual(states[2]["osc"], 0.000042)

    def test_the_summary_is_the_fallback(self):
        lines = _sample_text("h2co_tddft").splitlines()
        kept = [
            l for l in lines if "STATE #" not in l and "OSCILLATOR STRENGTH =" not in l
        ]
        states = _parse_text("\n".join(kept))["tddft"]
        self.assertEqual(len(states), 5)
        self.assertEqual(states[1]["energy_ev"], 9.077)
        self.assertEqual(states[2]["osc"], 0.0015)


if __name__ == "__main__":
    unittest.main()
