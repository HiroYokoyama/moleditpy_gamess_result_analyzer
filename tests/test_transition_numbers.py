"""Orbital numbers of excited states against the rows of the orbital window."""

import os
import re
import sys
import tempfile
import unittest
from unittest.mock import MagicMock

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import gui_harness

CLI = gui_harness.load_isolated("cli")
M = gui_harness.load_isolated("mo_analysis")
SAMPLES = os.path.join(HERE, "sample_outputs")
_PAIR = re.compile(r"^(\d+)([ab]?) -> (\d+)([ab]?) ")
NAMES = (
    "basic/h2co_tddft.out",
    "basic/h2co_cis.out",
    "basic/h2co_eomccsd.out",
    "basic/ch3_utddft.out",
    "result_tables/cis_dets.out",
    "job_outputs/eom_symmetry_run2.out",
)
MINIMUM = 80


def _rows(data):
    """{label in the MO column: (tag, occupation)} of the orbital window."""
    with tempfile.TemporaryDirectory() as folder:
        saved = M.__file__
        M.__file__ = os.path.join(folder, "mo_analysis.py")
        try:
            host = MagicMock()
            host.parser.filename = os.path.join(folder, "job.out")
            tree = M.MODialog(host, data["mos"], result_dir=folder).tree
        finally:
            M.__file__ = saved
    items = [tree.topLevelItem(i) for i in range(tree.topLevelItemCount())]
    return {item.text(0): (item.text(1), float(item.text(2))) for item in items}


def _label(number, spin, rows):
    label = f"{number} ({spin})" if spin else number
    return label if label in rows or not spin else number


class TestTransitionsNameTheRowsOfTheOrbitalWindow(unittest.TestCase):
    def test_every_transition_leaves_an_occupied_orbital_for_an_empty_one(self):
        checked = 0
        for name in NAMES:
            data = CLI.parse_file(os.path.join(SAMPLES, *name.split("/")))
            data["mos"] = data["mo_coeffs"] or {
                f"{o['id']}_{o['spin']}": o for o in data["orbital_energies"]
            }
            rows = _rows(data)
            for state in data["tddft"]:
                for text in state["transitions"]:
                    match = _PAIR.match(text)
                    if not match:
                        continue
                    start = _label(match[1], match[2], rows)
                    end = _label(match[3], match[4], rows)
                    with self.subTest(output=name, transition=text):
                        self.assertGreater(rows[start][1], 0.5)
                        self.assertLess(rows[end][1], 0.5)
                        checked += 1
        self.assertGreater(checked, MINIMUM)

    def test_the_first_state_of_formaldehyde_is_homo_to_lumo(self):
        data = CLI.parse_file(os.path.join(SAMPLES, "basic/h2co_tddft.out"))
        data["mos"] = data["mo_coeffs"] or {
            f"{o['id']}_{o['spin']}": o for o in data["orbital_energies"]
        }
        rows = _rows(data)
        texts = data["tddft"][0]["transitions"]
        strongest = max(
            texts, key=lambda t: abs(float(re.findall(r"-?\d+\.\d+", t)[0]))
        )
        match = _PAIR.match(strongest)
        self.assertEqual((match[1], match[3]), ("8", "9"))
        self.assertEqual((rows["8"][0], rows["9"][0]), ("HOMO", "LUMO"))


if __name__ == "__main__":
    unittest.main()
