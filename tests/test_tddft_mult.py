"""TD-DFT states carry the multiplicity the run computed them in."""

import os
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(__file__))
import gui_harness

M = gui_harness.load_isolated("cli")

SAMPLE = os.path.join(
    os.path.dirname(__file__), "sample_outputs", "basic", "h2co_tddft.out"
)
_MULT_1 = "IROOT =       1 MULT  =       1"


def _read():
    with open(SAMPLE, encoding="utf-8", errors="replace") as fh:
        return fh.read()


class TestTddftMultiplicity(unittest.TestCase):
    def _parse(self, text):
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "h2co.out")
            with open(path, "w", encoding="utf-8") as fh:
                fh.write(text)
            return M.parse_file(path)

    def test_default_run_gives_singlets(self):
        states = M.parse_file(SAMPLE)["tddft"]
        self.assertEqual({s["mult"] for s in states}, {1})
        self.assertIn(
            "Excited:     5 states (mult 1)", M.summary_lines(SAMPLE, {"tddft": states})
        )

    def test_mult_3_run_gives_triplets(self):
        text = _read().replace(_MULT_1, _MULT_1[:-1] + "3")
        self.assertEqual({s["mult"] for s in self._parse(text)["tddft"]}, {3})

    def test_open_shell_reference_keeps_the_ground_multiplicity(self):
        text = _read().replace(
            "TDDFT CALCULATION FOR SCFTYP=RHF", "TDDFT CALCULATION FOR SCFTYP=UHF"
        )
        data = self._parse(text)
        self.assertEqual({s["mult"] for s in data["tddft"]}, {data["mult"]})


if __name__ == "__main__":
    unittest.main()
