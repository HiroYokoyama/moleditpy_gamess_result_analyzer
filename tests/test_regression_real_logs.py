"""Values read from GAMESS outputs, each against the number printed there.

The outputs named here were run with GAMESS 2024 R2 for this suite. Older versions are
represented by the few lines that differ, written for the test.
"""

import lzma
import os
import sys
import tempfile
import types
import unittest
from unittest.mock import MagicMock

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import gui_harness
from _parser_loader import load_standalone_parser

SAMPLES = os.path.join(HERE, "sample_outputs")
_TEXT = {}


def _text(name):
    if name not in _TEXT:
        path = os.path.join(SAMPLES, *name.split("/"))
        opener = lzma.open if name.endswith(".xz") else open
        with opener(path, "rt", encoding="utf-8") as handle:
            _TEXT[name] = handle.read()
    return _TEXT[name]


def _parse(text):
    parser = load_standalone_parser("real_logs").GAMESSParser()
    parser.load_from_memory(text, "job.out")
    return parser.data


def _data(name):
    return _parse(_text(name))


class TestDipoleWithSolvent(unittest.TestCase):
    """PCM prints a second table that contains the charges on the cavity."""

    def test_the_dipole_is_that_of_the_solute(self):
        for name, printed in (
            ("result_tables/pcm.out", 2.469682),
            ("result_tables/smd.out", 2.435038),
            ("job_outputs/pcm_opt.out", 2.360538),
        ):
            with self.subTest(output=name):
                self.assertIn(f"{printed:.6f}", _text(name))
                self.assertEqual(_data(name)["dipole"]["magnitude"], printed)


class TestEnergyOfTheMolecule(unittest.TestCase):
    """Later SCFs of a run belong to fragments, fields or displaced structures."""

    def test_morokuma_analysis_shows_the_supermolecule(self):
        self.assertEqual(
            _data("result_tables/morokuma.out")["scf_energy"], -152.0298197913
        )

    def test_finite_field_run_shows_the_field_free_energy(self):
        self.assertEqual(
            _data("result_tables/finite_field.out")["scf_energy"], -76.0174413794
        )

    def test_numerical_gradient_shows_the_undisplaced_structure(self):
        data = _data("result_tables/numgrad_ccsdt.out")
        self.assertEqual(data["scf_energy"], -76.0104961796)
        for found, given in zip(
            data["coords"], ([0, 0, 0], [0, 0.757, 0.587], [0, -0.757, 0.587])
        ):
            for a, b in zip(found, given):
                self.assertAlmostEqual(a, b, places=7)
        (gradient,) = data["all_gradients"]
        self.assertAlmostEqual(
            max(abs(v) for g in gradient["grads"] for v in g["vector"]),
            0.015859498,
            places=7,
        )
        self.assertEqual(len(data["orbital_energies"]), 19)


class TestPopulations(unittest.TestCase):
    def test_nprint_3_lists_each_atom_twice(self):
        charges = _data("result_tables/nprint3.out")["charges"]
        self.assertEqual(
            [c["charge"] for c in charges["Mulliken"]], [-0.866098, 0.433049, 0.433049]
        )
        self.assertEqual(
            [c["charge"] for c in charges["Lowdin"]], [-0.728326, 0.364163, 0.364163]
        )


class TestOrbitalNumbers(unittest.TestCase):
    def test_determinant_cis_amplitudes_keep_their_spin(self):
        text = _text("result_tables/cis_dets.out")
        states = _parse(text)["tddft"]
        self.assertEqual([s["mult"] for s in states], [3, 1, 3])
        self.assertRegex(text, r"ALPHA +8 +9 +0\.69401105")
        self.assertIn("8a -> 9a (coeff: 0.69401105)", states[0]["transitions"])
        self.assertIn("8b -> 9b (coeff: 0.69520122)", states[1]["transitions"])
        self.assertEqual([len(s["transitions"]) for s in states], [8, 8, 6])

    def test_atoms_past_99_are_not_counted_from_1_again(self):
        data = _data("result_tables/he102.out.xz")
        self.assertEqual(len(data["atoms"]), 102)
        for key, orbital in data["mo_coeffs"].items():
            with self.subTest(orbital=key):
                self.assertEqual(
                    [c["atom_idx"] for c in orbital["coeffs"]], list(range(102))
                )


class TestOldVersions(unittest.TestCase):
    """GAMESS printed two lines per search point until 2010 instead of one."""

    def _old(self):
        lines = []
        for line in _text("basic/water_opt_freq.out").splitlines():
            if line.lstrip().startswith("NSERCH:"):
                parts = line.replace("=", " ").split()
                lines += [
                    f"          NSERCH={int(parts[1]):3d}     ENERGY= {float(parts[3]):15.7f}",
                    "",
                    f"          MAXIMUM GRADIENT =  {parts[6]}    RMS GRADIENT = {parts[8]}",
                ]
            else:
                lines.append(line)
        return "\n".join(lines)

    def test_the_search_points_of_1999(self):
        old = self._old().replace(
            "BEGINNING GEOMETRY SEARCH POINT NSERCH=", "\n1NSERCH="
        )
        old = "\n".join(
            line.lstrip() if "1NSERCH=" in line else line for line in old.splitlines()
        )
        self.assertIn("\n1NSERCH=", old)
        steps = _parse(old)["scan_steps"]
        self.assertEqual(
            [s["coords"] for s in steps],
            [s["coords"] for s in _data("basic/water_opt_freq.out")["scan_steps"]],
        )

    def test_the_search_is_read_from_the_two_lines(self):
        new = _data("basic/water_opt_freq.out")["scan_steps"]
        old = _parse(self._old())["scan_steps"]
        self.assertGreater(len(new), 2)
        self.assertEqual(len(old), len(new))
        for a, b in zip(old, new):
            self.assertAlmostEqual(a["energy"], b["energy"], places=9)
            self.assertEqual(a["convergence"], b["convergence"])
            self.assertEqual(a["coords"], b["coords"])
            self.assertEqual(a["gradients"], b["gradients"])

    def test_skipped_modes_without_a_space_after_to(self):
        text = _text("basic/water_opt_freq.out")
        self.assertIn("MODES    1 TO    6 ARE", text)
        old = text.replace("MODES    1 TO    6 ARE", "MODES 1 TO6 ARE")
        self.assertEqual(_parse(old)["frequencies"], _parse(text)["frequencies"])


class TestFileRecognition(unittest.TestCase):
    def test_utf_16_written_by_powershell(self):
        package = gui_harness.load_isolated("__init__")
        head = _text("result_tables/pcm.out")[:6000]
        with tempfile.TemporaryDirectory() as folder:
            path = os.path.join(folder, "job.out")
            for encoding in ("utf-8", "utf-16", "utf-8-sig"):
                with open(path, "w", encoding=encoding) as handle:
                    handle.write(head)
                with self.subTest(encoding=encoding):
                    self.assertTrue(package.is_gamess_output(path))
            with open(path, "w", encoding="utf-16") as handle:
                handle.write("nothing of the kind")
            self.assertFalse(package.is_gamess_output(path))


class TestCubeFolder(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.folder = folder.name
        self.utils = gui_harness.load_isolated("utils")

    def _touch(self, name, text=""):
        path = os.path.join(self.folder, name)
        with open(path, "w", encoding="utf-8") as handle:
            handle.write(text)
        return path

    def test_twins_get_a_folder_each(self):
        log = self._touch("job.log")
        self.assertEqual(os.path.basename(self.utils.cube_folder(log)), "job_cubes")
        out = self._touch("job.out")
        self.assertEqual(os.path.basename(self.utils.cube_folder(log)), "job.log_cubes")
        self.assertEqual(os.path.basename(self.utils.cube_folder(out)), "job.out_cubes")

    def test_a_cube_named_from_0_is_not_drawn_for_the_next_number(self):
        # 2.5.1 wrote GAMESS's orbital 6 to job_MO_5.cube.
        path = self._touch("job_MO_5.cube", "Generated Cube File: MO 6\n\n")
        self.assertTrue(self.utils.cube_holds_other_orbital(path, 5))
        self.assertFalse(self.utils.cube_holds_other_orbital(path, 6))
        path = self._touch("job_MO_6_a.cube", "Generated Cube File: MO 6_alpha\n\n")
        self.assertFalse(self.utils.cube_holds_other_orbital(path, 6, "alpha"))
        self.assertTrue(self.utils.cube_holds_other_orbital(path, 6, "beta"))


class TestFrontierOccupations(unittest.TestCase):
    def test_a_nearly_empty_natural_orbital_is_not_the_homo(self):
        cli = gui_harness.load_isolated("cli")
        orbitals = [
            {"id": i, "energy": e, "energy_eh": e, "occ": occ, "spin": "restricted"}
            for i, (e, occ) in enumerate([(-1.0, 2.0), (-0.4, 1.95), (0.2, 0.05)])
        ]
        self.assertEqual(cli._frontier(orbitals), (-0.4, 0.2))


class TestWindows(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.folder = folder.name

    def _load(self, name):
        module = gui_harness.load_isolated(name)
        module.__file__ = os.path.join(self.folder, name + ".py")
        return module

    def test_charges_drawn_follow_the_method(self):
        module = self._load("charge_analysis")
        host = types.SimpleNamespace(
            mw=MagicMock(),
            context=MagicMock(),
            file_path=os.path.join(self.folder, "job.out"),
            parser=types.SimpleNamespace(data={"coords": [[0.0, 0.0, 0.0]] * 3}),
        )
        dialog = module.ChargeDialog(
            host, _data("result_tables/nprint3.out")["charges"]
        )
        controller = host.context.get_3d_controller.return_value
        dialog.on_type_change("Lowdin")
        controller.set_atom_colors.assert_not_called()  # nothing was drawn yet
        dialog.apply_colors()
        controller.set_atom_colors.reset_mock()
        dialog.on_type_change("Mulliken")
        controller.set_atom_colors.assert_called()

    def test_frequencies_of_the_starting_structure_are_announced(self):
        module = self._load("freq_analysis")
        texts = []
        label = module.QLabel

        class Recorder(label):
            def __init__(self, text="", *args, **kwargs):
                super().__init__(text, *args, **kwargs)
                texts.append(str(text))

        module.QLabel = Recorder
        self.addCleanup(setattr, module, "QLabel", label)
        modes = [{"freq": 1600.0, "ir": 1.0, "raman": 0.0, "vector": [[0, 0, 0.1]] * 3}]
        for step, final, wanted in (
            (0, False, "starting structure"),
            (4, False, "search point 4"),
            (4, True, None),
            (None, True, None),
        ):
            with self.subTest(step=step, final=final):
                del texts[:]
                module.FrequencyDialog(
                    MagicMock(),
                    modes,
                    ["O", "H", "H"],
                    [[0.0, 0.0, 0.0], [0.8, 0.6, 0.0], [-0.8, 0.6, 0.0]],
                    MagicMock(),
                    frequency_sets=[
                        {"frequencies": modes, "opt_step": step, "is_final": final}
                    ],
                )
                found = [t for t in texts if "not of the optimized one" in t]
                if wanted is None:
                    self.assertEqual(found, [])
                else:
                    self.assertIn(wanted, found[0])

    def _spectrum(self, states):
        module = self._load("tddft_analysis")
        host = MagicMock()
        host.file_path = os.path.join(self.folder, "job.out")
        return module.TDDFTDialog(host, states).spectrum

    def test_dark_states_beside_bright_ones_are_exported(self):
        # Determinant CIS lists triplets, without strength, among the singlets.
        states = [dict(s) for s in _data("result_tables/cis_dets.out")["tddft"]]
        for osc in (0.0, 0.25):
            states[1]["osc"] = states[1]["osc_len"] = osc
            path = os.path.join(self.folder, "sticks.csv")
            with self.subTest(strength=osc):
                self.assertTrue(self._spectrum(states).save_sticks_csv(path))
                with open(path, encoding="utf-8") as handle:
                    rows = [line.strip().split(",") for line in handle][1:]
                self.assertEqual([r[-1] for r in rows], ["3", "1", "3"])

    def test_dark_states_alone_are_drawn(self):
        spectrum = self._spectrum(_data("result_tables/cis_dets.out")["tddft"])
        spectrum.update()
        axes = spectrum.canvas.axes
        self.assertEqual([t.get_text() for t in axes.texts], [])
        low, high = sorted(axes.get_xlim())
        self.assertLess(low, 249.3)
        self.assertGreater(high, 318.6)

    def test_dark_states_are_written_to_the_stick_csv(self):
        module = self._load("spectrum_widget")
        widget = module.SpectrumWidget(
            [{"energy_nm": 318.6, "f": 0.0, "state": 1, "mult": 3}],
            x_key="energy_nm",
            y_key="f",
        )
        path = os.path.join(self.folder, "sticks.csv")
        self.assertFalse(widget.save_sticks_csv(path))
        widget.keep_zero_sticks = True
        widget.stick_extra_columns = [("state", "State"), ("mult", "Multiplicity")]
        self.assertTrue(widget.save_sticks_csv(path))
        with open(path, encoding="utf-8") as handle:
            self.assertEqual(handle.read().split()[-1], "318.6,0.0,1,3")


class TestGradientOfAnUnfinishedHessian(unittest.TestCase):
    """The gradients after the first are those of the displaced geometries."""

    def _vectors(self, text):
        return [g["vector"] for g in _parse(text)["gradients"]]

    def test_the_undisplaced_gradient_is_shown(self):
        for name, lines in (("mp2_hess", 2822), ("mp2_opthss", 3727)):
            with self.subTest(name):
                text = _text(f"job_outputs/{name}.out")
                complete = self._vectors(text)
                cut = self._vectors("".join(text.splitlines(True)[:lines]))
                self.assertEqual(len(cut), len(complete))
                for a, b in zip(cut, complete):
                    for x, y in zip(a, b):
                        self.assertAlmostEqual(x, y, places=6)

    def test_a_numerical_gradient_is_that_of_the_last_point(self):
        text = _text("job_outputs/numgrad_opt.out")
        table = text[text.rindex("GRADIENT (HARTREE/BOHR)") :].splitlines()
        rows = [row.split() for row in table[1:8]]
        printed = [[float(v) for v in row[3:]] for row in rows if len(row) == 6]
        self.assertTrue(printed)
        for shown, row in zip(self._vectors(text), printed):
            for x, y in zip(shown, row):
                self.assertAlmostEqual(x, y, places=6)


class DensityOfTheProperties(unittest.TestCase):
    """MP2 and CCSD print properties of their own density after those of the SCF."""

    ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sample_outputs")

    def _data(self, name, insert=None):
        path = os.path.join(self.ROOT, *name.split("/"))
        with open(path, encoding="utf-8") as handle:
            text = handle.read()
        if insert:
            text = insert(text)
        return _parse(text)

    def test_a_correlated_density_is_named(self):
        for name, method, debye in (
            ("job_outputs/mp2_hess.out", "MP2", 2.1850),
            ("job_outputs/eom_properties_run2.out", "CCSD", 2.2135),
        ):
            with self.subTest(name):
                data = self._data(name)
                self.assertAlmostEqual(
                    data["dipole"]["magnitude_debye"], debye, places=3
                )
                self.assertEqual(data["dipole"]["density"], method)
                self.assertIn(f"Mulliken ({method} density)", data["charges"])
                self.assertEqual(data["mayer_bond_orders"][0]["density"], method)

    def test_the_scf_density_is_not_marked(self):
        data = self._data("basic/water_mp2.out")
        self.assertNotIn("density", data["dipole"])
        self.assertIn("Mulliken", data["charges"])

    def test_nbo_tables_of_another_geometry_are_left_out(self):
        with open(
            os.path.join(self.ROOT, "basic", "water_nbo7_block.out"), encoding="utf-8"
        ) as handle:
            block = handle.read()

        def before_the_last_points(text):
            title = "BOND ORDER AND VALENCE ANALYSIS"
            at = text.index("\n", text.index(title))
            return text[:at] + "\n" + block + text[at:]

        data = self._data("basic/water_surface2d.out", before_the_last_points)
        self.assertNotIn("NBO", data["charges"])
        self.assertEqual(data["nbo_orbitals"], [])
        self.assertEqual(data["nbo_population"], [])


if __name__ == "__main__":
    unittest.main()
