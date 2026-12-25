"""Regression tests for wrong results found in the GAMESS parser."""

import importlib
import os
import re
import sys
import types
import unittest

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
_SAMPLES = os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "sample_outputs", "basic"
)
_PKG = "_gamess_parser_bugfix"


def _module(name):
    if _PKG not in sys.modules:
        package = types.ModuleType(_PKG)
        package.__path__ = [os.path.join(_ROOT, "gamess_result_analyzer")]
        package.PLUGIN_VERSION = "test"
        sys.modules[_PKG] = package
    return importlib.import_module(f"{_PKG}.{name}")


def _parse_text(text, name="snippet.out"):
    parser = _module("parser").GAMESSParser()
    parser.load_from_memory(text, name)
    return parser.data


def _parse(name):
    with open(os.path.join(_SAMPLES, name + ".out"), encoding="utf-8") as handle:
        return _parse_text(handle.read(), name + ".out")


class TestFailedOptimizationStructure(unittest.TestCase):
    """A search that runs out of steps prints a next geometry it never computed."""

    def test_structure_is_the_last_computed_point(self):
        data = _parse("water_failed_opt")
        last = data["scan_steps"][-1]
        self.assertAlmostEqual(data["coords"][0][2], 0.0893094570)
        self.assertAlmostEqual(data["coords"][1][1], 0.7662292653)
        self.assertEqual(data["coords"], last["coords"])
        self.assertAlmostEqual(data["scf_energy"], last["energy"])

    def test_basis_centres_are_where_the_orbitals_were_computed(self):
        data = _parse("water_failed_opt")
        origins = {s["atom_idx"]: s["origin"] for s in data["basis_set_shells"]}
        self.assertAlmostEqual(origins[0][2], 0.0893094570)


class TestDrcFinalStructure(unittest.TestCase):
    """A DRC's final energy and orbitals belong to its last point."""

    def test_structure_is_the_last_point(self):
        data = _parse("water_drc")
        last = data["scan_steps"][-1]
        self.assertAlmostEqual(data["scf_energy"], last["energy"])
        for got, want in zip(data["coords"], last["coords"]):
            for a, b in zip(got, want):
                self.assertAlmostEqual(a, b)
        self.assertAlmostEqual(data["coords"][1][1], 1.50030 * 0.529177249, 6)

    def test_first_point_keeps_the_start(self):
        steps = _parse("water_drc")["scan_steps"]
        self.assertAlmostEqual(steps[0]["coords"][1][1], 1.42760 * 0.529177249, 6)


_BS_UHF = """\
 CHARGE OF MOLECULE                           =    0
 SPIN MULTIPLICITY                            =    1
 NUMBER OF OCCUPIED ORBITALS (ALPHA)          =    8
 NUMBER OF OCCUPIED ORBITALS (BETA )          =    8

 FINAL UHF ENERGY IS     -150.1234567890 AFTER  25 ITERATIONS

          SPIN SZ   =    0.000
          S-SQUARED =    1.012
"""


class TestBrokenSymmetrySpin(unittest.TestCase):
    """<S**2> of a UHF singlet is its contamination; it must not be dropped."""

    def test_singlet_uhf_reports_s2(self):
        s2 = _parse_text(_BS_UHF)["spin_s2"]
        self.assertIsNotNone(s2)
        self.assertAlmostEqual(s2["actual"], 1.012)
        self.assertAlmostEqual(s2["ideal"], 0.0)
        self.assertAlmostEqual(s2["contamination"], 1.012)

    def test_ideal_follows_the_printed_sz(self):
        # The MEX job's input says singlet; its first state's ROHF is a triplet.
        with open(os.path.join(_SAMPLES, "methylene_mex.out"), encoding="utf-8") as f:
            head = "".join(f.readlines()[:300])
        data = _parse_text(head)
        self.assertEqual(data["mult"], 1)
        self.assertAlmostEqual(data["scf_energy"], -38.8965328084)
        s2 = data["spin_s2"]
        self.assertAlmostEqual(s2["actual"], 2.0)
        self.assertAlmostEqual(s2["ideal"], 2.0)
        self.assertAlmostEqual(s2["contamination"], 0.0)

    def test_high_spin_unchanged(self):
        s2 = _parse("o2_uhf_opt")["spin_s2"]
        self.assertAlmostEqual(s2["ideal"], 2.0)
        self.assertAlmostEqual(s2["contamination"], 0.032)


class TestPropertiesFollowTheStructure(unittest.TestCase):
    """Orbitals and properties shown with a structure must be computed at it."""

    def test_irc_shows_the_last_points_orbitals(self):
        data = _parse("hcn_irc")
        self.assertAlmostEqual(data["scf_energy"], -91.5878383864)
        self.assertAlmostEqual(data["coords"][2][0], 1.1805995273)
        mos = data["mo_coeffs"]
        # CONVERGED ORBITALS AT IRC POINT 3, not the saddle point's EIGENVECTORS.
        self.assertAlmostEqual(mos["6_restricted"]["energy"], -0.4005)
        self.assertAlmostEqual(mos["7_restricted"]["energy"], 0.1968)
        self.assertAlmostEqual(mos["0_restricted"]["coeffs"][1]["coeff"], 0.028534)
        self.assertEqual(mos["6_restricted"]["occ"], 2.0)

    def test_irc_drops_the_saddle_point_properties(self):
        data = _parse("hcn_irc")
        self.assertIsNone(data["dipole"])
        self.assertEqual(data["charges"], {})
        self.assertEqual(data["mayer_bond_orders"], [])

    def test_mex_drops_the_starting_point_properties(self):
        data = _parse("methylene_mex")
        self.assertAlmostEqual(data["scf_energy"], -38.8194599184)
        self.assertAlmostEqual(data["coords"][0][2], 0.3046308196)
        self.assertIsNone(data["dipole"])
        self.assertEqual(data["charges"], {})
        self.assertEqual(data["mayer_bond_orders"], [])
        self.assertEqual(data["mo_coeffs"], {})
        self.assertEqual(data["orbital_energies"], [])

    def test_mex_s2_belongs_to_the_energy_shown(self):
        # The first state, a triplet; the last SCF is the singlet's.
        self.assertEqual(_parse("methylene_mex")["spin_s2"]["actual"], 2.0)

    def test_other_jobs_keep_their_final_properties(self):
        expected = {
            "water_named_opt": 1.709217,
            "water_failed_opt": 2.244900,
            "water_drc": 1.661674,
            "water_opt_freq": 2.198887,
            "nh3_planar_hessian": 0.0,
            "o2_uhf_opt": 0.0,
            "water_rhf_mo": 2.226043,
        }
        for name, magnitude in expected.items():
            with self.subTest(name):
                data = _parse(name)
                self.assertAlmostEqual(data["dipole"]["magnitude"], magnitude)
                self.assertIn("Mulliken", data["charges"])
                self.assertTrue(data["mo_coeffs"])


class NboTablesFollowTheLastRun(unittest.TestCase):
    def setUp(self):
        path = os.path.join(_SAMPLES, "water_nbo7_block.out")
        with open(path, encoding="utf-8") as handle:
            text = handle.read()
        start = text.index("             N A T U R A L   A T O M I C")
        end = text.index("NBO analysis completed") + 60
        self.head, self.run_, self.tail = text[:start], text[start:end], text[end:]
        self.alone = _parse_text(text)

    def _check(self, data):
        for key in (
            "nbo_population",
            "nbo_totals",
            "nbo_configurations",
            "nbo_nao",
        ):
            self.assertTrue(data[key], key)
            self.assertEqual(data[key], self.alone[key], key)
        self.assertEqual(data["charges"]["NBO"], self.alone["charges"]["NBO"])

    def _altered(self):
        other = re.sub(r"(?m)^(\s+O +1\s+)-\d\.\d+", r"\g<1>-0.11111", self.run_)
        other = other.replace("9.98992", "8.88888").replace("2s( 1.75)", "2s( 1.11)")
        other = re.sub(r"(Cor\( ?1s\)\s+)\d\.\d+", r"\g<1>1.11111", other)
        self.assertNotEqual(other, self.run_)
        return other

    def test_an_earlier_run_is_not_mixed_in(self):
        text = self.head + self._altered() + "\n" + self.run_ + self.tail
        self._check(_parse_text(text))

    def test_per_spin_tables_do_not_replace_the_total_charges(self):
        # An open-shell run repeats the tables for each spin under one banner.
        spin = self._altered().split("\n", 2)[2]
        self._check(_parse_text(self.head + self.run_ + "\n" + spin + self.tail))


def _text(name):
    with open(os.path.join(_SAMPLES, name + ".out"), encoding="utf-8") as handle:
        return handle.read()


class ThermochemistryUsesItsOwnGeometry(unittest.TestCase):
    def test_a_search_that_goes_on_after_the_hessian(self):
        keep, block, seen = [], False, 0
        for line in _text("water_ihrep_vibanl").splitlines():
            if "NORMAL COORDINATE ANALYSIS IN THE HARM" in line:
                block, seen = True, seen + 1
            if not block or seen == 1:
                keep.append(line)
            if "END OF NORMAL COORDINATE ANALYSIS" in line:
                block = False
        thermal = _parse_text("\n".join(keep))["thermal"]
        self.assertAlmostEqual(thermal["electronic_energy"], -75.9575992301)

    def test_a_numerical_hessian_after_a_search(self):
        text = _text("water_opt_freq")
        i = text.index("COUPLED-PERTURBED", text.index("GEOMETRY LOCATED"))
        i = text.rindex("\n", 0, i) + 1
        shifted = " FINAL RHF ENERGY IS      -76.0100000000 AFTER   7 ITERATIONS\n"
        data = _parse_text(text[:i] + shifted + text[i:])
        plain = _parse_text(text)
        self.assertEqual(data["scf_energy"], plain["scf_energy"])
        self.assertEqual(data["thermal"], plain["thermal"])

    def test_an_mp2_hessian_is_added_to_the_mp2_energy(self):
        mp2, freq = _text("water_mp2"), _text("water_opt_freq")
        body = mp2[: mp2.index(" EXECUTION OF GAMESS TERM")]
        start = freq.index("NORMAL COORDINATE ANALYSIS IN THE HARM")
        displaced = (
            " FINAL RHF ENERGY IS      -76.0100000000 AFTER   7 ITERATIONS\n"
            "                     E(MP2)=       -76.1955000000\n"
        )
        data = _parse_text(body + displaced * 2 + freq[start:])
        # Without the numerical hessian's banner the last SCF counts.
        self.assertAlmostEqual(data["thermal"]["electronic_energy"], -76.1955)
        banner = "     METHOD=SEMINUM   NVIB  =       2   VIBSIZ= 0.01000\n"
        data = _parse_text(banner + body + displaced * 2 + freq[start:])
        self.assertAlmostEqual(data["thermal"]["electronic_energy"], -76.1966245295)
        total = {c["label"]: c["value"] for c in data["energy_components"]}
        self.assertAlmostEqual(total["MP2 Total"], -76.1966245295)


class JobFactsAreRead(unittest.TestCase):
    def test_a_located_saddle_point_is_converged(self):
        text = _text("water_opt_freq").replace(
            "EQUILIBRIUM GEOMETRY LOCATED", "SADDLE POINT LOCATED"
        )
        self.assertTrue(_parse_text(text)["converged"])

    def test_the_charge_of_a_fragment_job(self):
        text = _text("water_dimer_fmo")
        text = re.sub(r"(Total charge:\s+)0", r"\g<1>1", text)
        text = re.sub(r"(Total spin multiplicity:\s+)1", r"\g<1>2", text)
        data = _parse_text(text)
        self.assertEqual((data["charge"], data["mult"]), (1, 2))


if __name__ == "__main__":
    unittest.main()
