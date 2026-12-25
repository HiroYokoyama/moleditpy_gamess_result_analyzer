"""Tests for multiple FREQUENCIES IN CM**-1 blocks within a single GAMESS job."""

import os
import unittest

from gamess_result_analyzer.parser import GAMESSParser


_MULTI_FREQ_LOG = """\
          ******************************************************
          *         GAMESS VERSION = 30 JUN 2020 (R1)          *
          ******************************************************
 CHARGE OF MOLECULE   = 0
 SPIN MULTIPLICITY    = 1

 BEGINNING GEOMETRY SEARCH POINT NSERCH=   0
 COORDINATES OF ALL ATOMS ARE (ANGS)
   ATOM   CHARGE       X              Y              Z
 ------------------------------------------------------------
 O           8.0   0.0000000000   0.0000000000   0.0000000000
 H           1.0   0.0000000000   0.7500000000   0.6000000000

 MODES  2 TO  2 ARE TAKEN AS ROTATIONS AND TRANSLATIONS.
     FREQUENCIES IN CM**-1, IR INTENSITIES IN DEBYE**2/AMU-ANGSTROM**2

                          1           2           3
       FREQUENCY:       250.00 I       0.00      1500.00
    REDUCED MASS:       1.00000     1.00000     1.00000
    IR INTENSITY:       0.10000     0.00000     0.20000

  1 O          X        0.10000     0.00000     0.30000
               Y        0.00000     0.00000     0.00000
               Z        0.00000     0.00000     0.00000
  2 H          X       -0.10000     0.00000    -0.30000
               Y        0.00000     0.00000     0.00000
               Z        0.00000     0.00000     0.00000
 REFERENCE ON SAYVETZ CONDITIONS

 BEGINNING GEOMETRY SEARCH POINT NSERCH=   1
 COORDINATES OF ALL ATOMS ARE (ANGS)
   ATOM   CHARGE       X              Y              Z
 ------------------------------------------------------------
 O           8.0   0.0000000000   0.0000000000   0.1000000000
 H           1.0   0.0000000000   0.8000000000   0.6500000000

 MODES  1 TO  1 ARE TAKEN AS ROTATIONS AND TRANSLATIONS.
     FREQUENCIES IN CM**-1, IR INTENSITIES IN DEBYE**2/AMU-ANGSTROM**2

                          1           2           3
       FREQUENCY:         0.00       510.00      3650.00
    REDUCED MASS:       1.00000     1.00000     1.00000
    IR INTENSITY:       0.00000     0.50000     1.00000

  1 O          X        0.00000     0.70000     0.80000
               Y        0.00000     0.00000     0.00000
               Z        0.00000     0.00000     0.00000
  2 H          X        0.00000    -0.70000    -0.80000
               Y        0.00000     0.00000     0.00000
               Z        0.00000     0.00000     0.00000
 REFERENCE ON SAYVETZ CONDITIONS

     ***** EQUILIBRIUM GEOMETRY LOCATED *****
 COORDINATES OF ALL ATOMS ARE (ANGS)
   ATOM   CHARGE       X              Y              Z
 ------------------------------------------------------------
 O           8.0   0.0000000000   0.0000000000   0.2000000000
 H           1.0   0.0000000000   0.9500000000   0.7000000000

 MODES  1 TO  1 ARE TAKEN AS ROTATIONS AND TRANSLATIONS.
     FREQUENCIES IN CM**-1, IR INTENSITIES IN DEBYE**2/AMU-ANGSTROM**2

                          1           2           3
       FREQUENCY:         0.00       525.00      3700.00
    REDUCED MASS:       1.00000     1.00000     1.00000
    IR INTENSITY:       0.00000     0.60000     1.20000

  1 O          X        0.00000     0.90000     0.95000
               Y        0.00000     0.00000     0.00000
               Z        0.00000     0.00000     0.00000
  2 H          X        0.00000    -0.90000    -0.95000
               Y        0.00000     0.00000     0.00000
               Z        0.00000     0.00000     0.00000
 REFERENCE ON SAYVETZ CONDITIONS

 EXECUTION OF GAMESS TERMINATED NORMALLY
"""


class TestMultiFrequencyBlocks(unittest.TestCase):
    def test_parses_all_blocks_with_matching_geometries(self):
        parser = GAMESSParser()
        parser.load_from_memory(_MULTI_FREQ_LOG)

        sets = parser.data["frequency_sets"]
        self.assertEqual(len(sets), 3)

        self.assertEqual(sets[0]["label"], "#1: Opt Step 0 (1 imag)")
        self.assertEqual(sets[1]["label"], "#2: Opt Step 1 (0 imag)")
        self.assertEqual(sets[2]["label"], "#3: Final Freq (0 imag)")

        self.assertAlmostEqual(sets[0]["coords"][0][2], 0.0)
        self.assertAlmostEqual(sets[0]["coords"][1][1], 0.75)
        self.assertAlmostEqual(sets[1]["coords"][0][2], 0.1)
        self.assertAlmostEqual(sets[1]["coords"][1][1], 0.80)
        self.assertAlmostEqual(sets[2]["coords"][0][2], 0.2)
        self.assertAlmostEqual(sets[2]["coords"][1][1], 0.95)

        # Each block applies its own skipped translation/rotation range
        self.assertEqual(len(sets[0]["frequencies"]), 2)
        self.assertAlmostEqual(sets[0]["frequencies"][0]["freq"], -250.0)
        self.assertAlmostEqual(sets[0]["frequencies"][0]["vector"][0][0], 0.1)

        self.assertEqual(len(sets[1]["frequencies"]), 2)
        self.assertAlmostEqual(sets[1]["frequencies"][0]["freq"], 510.0)
        self.assertAlmostEqual(sets[1]["frequencies"][0]["vector"][0][0], 0.7)

        self.assertEqual(len(sets[2]["frequencies"]), 2)
        self.assertAlmostEqual(sets[2]["frequencies"][0]["freq"], 525.0)
        self.assertAlmostEqual(sets[2]["frequencies"][0]["vector"][0][0], 0.9)

        # Default top-level frequencies points to the last block
        self.assertIs(parser.data["frequencies"], sets[-1]["frequencies"])

    def test_empty_output_has_no_frequency_sets(self):
        parser = GAMESSParser()
        parser.load_from_memory(" EXECUTION OF GAMESS TERMINATED NORMALLY\n")
        self.assertEqual(parser.data["frequency_sets"], [])
        self.assertEqual(parser.data["frequencies"], [])

    def test_real_gamess_ihrep_output(self):
        path = os.path.join(
            os.path.dirname(__file__),
            "sample_outputs",
            "basic",
            "water_ihrep_opt.out",
        )
        with open(path, encoding="utf-8") as fh:
            content = fh.read()
        parser = GAMESSParser()
        parser.load_from_memory(content)

        # Real GAMESS RUNTYP=OPTIMIZE IHREP=1 HSSEND=.T. only prints the final
        # FREQUENCIES IN CM**-1 block at the stationary point.
        sets = parser.data["frequency_sets"]
        self.assertEqual(len(sets), 1)
        self.assertEqual(len(sets[0]["frequencies"]), 3)
        self.assertEqual(len(sets[0]["frequencies"][0]["vector"]), 3)
        self.assertEqual(len(sets[0]["coords"]), 3)
        self.assertIs(parser.data["frequencies"], sets[-1]["frequencies"])

    def test_real_gamess_ihrep_vibanl_multi_block_output(self):
        path = os.path.join(
            os.path.dirname(__file__),
            "sample_outputs",
            "basic",
            "water_ihrep_vibanl.out",
        )
        with open(path, encoding="utf-8") as fh:
            content = fh.read()
        parser = GAMESSParser()
        parser.load_from_memory(content)

        # With $FORCE VIBANL=.T. $END, GAMESS prints FREQUENCIES IN CM**-1 at
        # every IHREP=1 step plus the final stationary-point Hessian (6 blocks).
        sets = parser.data["frequency_sets"]
        self.assertEqual(len(sets), 6)
        self.assertEqual(sets[0]["label"], "#1: Opt Step 0 (0 imag)")
        self.assertEqual(sets[4]["label"], "#5: Opt Step 4 (0 imag)")
        self.assertEqual(sets[5]["label"], "#6: Final Freq (0 imag)")

        for s in sets:
            self.assertEqual(len(s["frequencies"]), 3)
            for mode in s["frequencies"]:
                self.assertEqual(len(mode["vector"]), 3)
            self.assertEqual(len(s["coords"]), 3)

        self.assertAlmostEqual(sets[0]["coords"][1][1], 0.9, places=3)
        self.assertAlmostEqual(sets[-1]["coords"][1][1], 0.7541, places=3)
        self.assertAlmostEqual(sets[0]["frequencies"][0]["freq"], 1880.1, places=0)
        self.assertAlmostEqual(sets[-1]["frequencies"][0]["freq"], 1826.5, places=0)
        self.assertIs(parser.data["frequencies"], sets[-1]["frequencies"])


def _sample(name):
    path = os.path.join(os.path.dirname(__file__), "sample_outputs", "basic", name)
    with open(path, encoding="utf-8") as fh:
        return fh.read()


def _parse(text):
    parser = GAMESSParser()
    parser.load_from_memory(text)
    return parser.data


class TestBlockSelection(unittest.TestCase):
    def test_a_block_with_only_its_header_does_not_hide_the_finished_ones(self):
        text = _sample("water_ihrep_vibanl.out")
        header = "FREQUENCIES IN CM**-1"
        cut = text[: text.rindex(header) + len(header)] + "\n"
        whole, data = _parse(text), _parse(cut)
        self.assertEqual(
            len(data["frequency_sets"]), len(whole["frequency_sets"]) - 1
        )
        self.assertTrue(data["frequencies"])
        self.assertIs(data["frequencies"], data["frequency_sets"][-1]["frequencies"])
        self.assertNotIn("Final", data["frequency_sets"][-1]["label"])

    def test_the_header_text_in_a_title_adds_no_set(self):
        text = _sample("water_ihrep_opt.out")
        data = _parse(" Water, FREQUENCIES IN CM**-1 at RHF\n" + text)
        self.assertEqual(len(data["frequency_sets"]), 1)


if __name__ == "__main__":
    unittest.main()
