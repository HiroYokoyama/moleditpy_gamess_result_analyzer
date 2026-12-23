"""Every output of the reference jobs, parsed whole.

The jobs in sample_outputs/job_outputs were run for this suite, failed ones
included. Two checks cover each: the main results are read a second time straight
from the text, and a digest of everything the parser returns is compared with
expected.json, so a change in any value shows up.

After an intended change, rewrite the digests and review the diff:
    python tests/test_job_outputs.py --update
"""

import json
import math
import os
import re
import sys
import unittest
import zlib

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from _parser_loader import load_standalone_parser

FOLDER = os.path.join(HERE, "sample_outputs", "job_outputs")
EXPECTED = os.path.join(FOLDER, "expected.json")
_NUMBER = r"-?\d+\.\d+"
_PARSED = {}
#: The last SCF of these did not converge.
_UNCONVERGED = {"surface_unconverged.out", "unconv_energy.out", "unconv_opt.out"}


def _names(extension=".out"):
    return sorted(f for f in os.listdir(FOLDER) if f.endswith(extension))


def _text(name):
    with open(os.path.join(FOLDER, name), encoding="utf-8") as handle:
        return handle.read()


def _data(name):
    """The parser's result for *name*, parsed once per run."""
    if name not in _PARSED:
        parser = _parser_class()()
        parser.load_from_memory(_text(name), name)
        _PARSED[name] = parser.data
    return _PARSED[name]


def _parser_class():
    if "class" not in _PARSED:
        _PARSED["class"] = load_standalone_parser("job_outputs").GAMESSParser
    return _PARSED["class"]


def _last(pattern, text):
    """The last match of *pattern* in *text*, or None."""
    match = None
    for match in re.finditer(pattern, text, re.MULTILINE):
        pass
    return match


def _last_float(pattern, text):
    match = _last(pattern, text)
    return float(match.group(1)) if match else None


def _leaves(value):
    """Every number and text inside nested *value*, in a fixed order."""
    if isinstance(value, dict):
        for key in sorted(value, key=str):
            yield str(key)
            yield from _leaves(value[key])
    elif isinstance(value, (list, tuple)):
        for item in value:
            yield from _leaves(item)
    else:
        yield value


def _digest(value):
    """*value* itself when it is a scalar, else its size, sums and text checksum."""
    if value is None or isinstance(value, (bool, int, float, str)):
        return value
    total = size = 0.0
    words = []
    for leaf in _leaves(value):
        number = isinstance(leaf, (int, float)) and not isinstance(leaf, bool)
        if number and math.isfinite(leaf):
            total += leaf
            size += abs(leaf)
        else:
            words.append(str(leaf))
    return {
        "entries": len(value),
        "sum": round(total, 6),
        "abs_sum": round(size, 6),
        "text": zlib.crc32("\n".join(words).encode("utf-8")),
    }


def _digests(name):
    return {
        k: _digest(v) for k, v in _data(name).items() if v not in (None, [], {}, "")
    }


def _same(got, want):
    """Equal, allowing floating-point noise between platforms."""
    if isinstance(got, dict) and isinstance(want, dict):
        return got.keys() == want.keys() and all(_same(got[k], want[k]) for k in got)
    if isinstance(got, float) or isinstance(want, float):
        if not isinstance(got, (int, float)) or not isinstance(want, (int, float)):
            return False
        return math.isclose(got, want, rel_tol=1e-9, abs_tol=2e-6)
    return got == want


class TestDigests(unittest.TestCase):
    def test_nothing_the_parser_returns_has_changed(self):
        with open(EXPECTED, encoding="utf-8") as handle:
            expected = json.load(handle)
        self.assertEqual(sorted(expected), _names())
        for name, want in expected.items():
            got = _digests(name)
            changed = [
                f"{key}: {want.get(key)} -> {got.get(key)}"
                for key in sorted(got.keys() | want.keys())
                if not _same(got.get(key), want.get(key))
            ]
            with self.subTest(output=name):
                self.assertEqual(changed, [])


class TestAgainstTheText(unittest.TestCase):
    """The main results, read a second time without the parser."""

    def _assert_close(self, got, want, delta):
        self.assertEqual(got is None, want is None, (got, want))
        if want is not None:
            self.assertAlmostEqual(got, want, delta=delta)

    def test_charges_add_up_to_the_molecular_charge(self):
        for name in _names():
            with self.subTest(output=name):
                data = _data(name)
                for scheme, rows in (data.get("charges") or {}).items():
                    self.assertEqual(len(rows), len(data["atoms"]), scheme)
                    total = sum(row["charge"] for row in rows)
                    self.assertAlmostEqual(
                        total, data["charge"], delta=0.02, msg=scheme
                    )

    def test_termination(self):
        for name in _names():
            with self.subTest(output=name):
                text, data = _text(name), _data(name)
                ended = "GAMESS TERMINATED NORMALLY" in text
                self.assertEqual(
                    data["termination_status"] == "Terminated normally", ended
                )

    def test_energy_is_one_the_log_prints(self):
        """Any SCF energy when the job displaces atoms, else the last one."""
        for name in _names():
            with self.subTest(output=name):
                text, data = _text(name), _data(name)
                printed = [
                    float(x)
                    for x in re.findall(
                        rf"^ FINAL .*?ENERGY IS\s+({_NUMBER})", text, re.MULTILINE
                    )
                ]
                got = data["scf_energy"]
                self.assertEqual(data["scf_unconverged"], name in _UNCONVERGED)
                if name in _UNCONVERGED or not printed:
                    self.assertIsNone(got)
                elif "RUNTYP=MEX" in text:  # two states; the first one's is shown
                    self.assertAlmostEqual(got, printed[-2], delta=1e-6)
                elif re.search(r"METHOD=(?:SEMINUM|FULLNUM|NUMERIC)|NUMGRD", text):
                    self.assertLess(min(abs(got - x) for x in printed), 1e-6)
                else:
                    self.assertAlmostEqual(got, printed[-1], delta=1e-6)

    def test_frequencies(self):
        """The vibrations are the last modes; GAMESS lists rotations with them."""
        for name in _names():
            with self.subTest(output=name):
                text, data = _text(name), _data(name)
                start = text.rfind("FREQUENCIES IN CM**-1")
                rows = re.findall(r"^\s+FREQUENCY:(.*)$", text[start:], re.MULTILINE)
                want = []
                for value, imaginary in re.findall(r"([\d.]+)( I)?", " ".join(rows)):
                    want.append(-float(value) if imaginary else float(value))
                got = [mode["freq"] for mode in data.get("frequencies") or []]
                self.assertEqual(bool(got), start >= 0 and bool(want))
                for value in got:
                    self.assertIn(round(value, 2), [round(x, 2) for x in want])
                if got:
                    self.assertAlmostEqual(got[-1], want[-1], places=2)

    def test_thermochemistry_uses_the_energy_of_the_state(self):
        """Hessians of an excited state: its energy at the undisplaced geometry."""
        for name, pattern in (
            ("tddft_hess.out", rf"SELECTING EXCITED STATE +1 E= +({_NUMBER})"),
            ("spnflp_hess.out", rf"SELECTING EXCITED STATE .*E= +({_NUMBER})"),
            ("cis_hess.out", rf"EXCITED STATE +1 +ENERGY= +({_NUMBER})"),
        ):
            with self.subTest(output=name):
                want = float(re.search(pattern, _text(name)).group(1))
                thermal = _data(name)["thermal"]
                self.assertAlmostEqual(thermal["electronic_energy"], want, places=9)
                self.assertAlmostEqual(
                    thermal["gibbs"], want + thermal["gibbs_corr"], places=9
                )

    def test_thermochemistry_after_an_excited_state_search(self):
        text = _text("tddft_opthss.out")
        want = _last_float(rf"^ NSERCH: +\d+ +E= +({_NUMBER})", text)
        thermal = _data("tddft_opthss.out")["thermal"]
        self.assertAlmostEqual(thermal["electronic_energy"], want, places=9)

    def _debye(self, name, which):
        """The magnitude in the first or last dipole table of the text."""
        rows = _text(name).split("/D/  (DEBYE)")[1:]
        return float(rows[which].split()[3])

    def test_properties_belong_to_the_scf_energy_shown(self):
        """Ground state (or reference) first, then the differentiated state."""
        for name in ("tddft_hess.out", "spnflp_hess.out", "cis_hess.out"):
            with self.subTest(output=name):
                data = _data(name)
                self.assertNotEqual(self._debye(name, 0), self._debye(name, 1))
                self.assertEqual(data["dipole"]["magnitude"], self._debye(name, 0))
                self.assertNotIn("state", data["dipole"])
                self.assertEqual(list(data["charges"]), ["Mulliken", "Lowdin"])
                self.assertFalse([b for b in data["mayer_bond_orders"] if "state" in b])

    def test_properties_of_an_excited_state_alone_name_it(self):
        for name, state in (
            ("tddft_opt.out", 1),
            ("tddft_opthss.out", 2),
            ("cis_uhf_tddft_opt.out", 1),
            ("cis_opt.out", 1),
        ):
            with self.subTest(output=name):
                data = _data(name)
                self.assertEqual(data["dipole"]["magnitude"], self._debye(name, -1))
                self.assertEqual(data["dipole"]["state"], state)
                self.assertEqual(
                    list(data["charges"]),
                    [f"{s} (excited state {state})" for s in ("Mulliken", "Lowdin")],
                )
                bonds = data["mayer_bond_orders"]
                self.assertEqual(bool(bonds), name != "cis_opt.out")
                self.assertTrue(all(b["state"] == state for b in bonds))

    def test_a_crossing_shows_its_first_state(self):
        data = _data("mex_singlet_first.out")
        self.assertEqual(data["mult"], 1)
        self.assertIsNone(data["spin_s2"])
        self.assertAlmostEqual(
            data["scf_energy"], data["scan_steps"][-1]["energy"], delta=1e-7
        )

    def test_core_orbitals_that_are_not_canonicalized_are_occupied(self):
        for name, electrons in (("casscf_nocanon.out", 16), ("casscf_guga.out", 10)):
            with self.subTest(output=name):
                self.assertIn("NO ORBITALS WILL BE CANONICALIZED", _text(name))
                orbitals = _data(name)["mo_coeffs"]
                self.assertEqual(orbitals["0_restricted"]["occ"], 2.0)
                total = sum(mo["occ"] for mo in orbitals.values())
                self.assertAlmostEqual(total, electrons, delta=1e-3)

    def test_elements_with_effective_core_potentials(self):
        """A surface point's own table holds the charge left outside the core."""
        self.assertRegex(_text("surface_ecp.out"), r"(?m)^ S +6\.0 ")
        for name in ("surface_ecp.out", "opt_hss_ecp.out"):
            with self.subTest(output=name):
                data = _data(name)
                self.assertEqual(data["atoms"], ["S", "H", "H"])
                for step in data["scan_steps"]:
                    self.assertEqual(step["atoms"], ["S", "H", "H"])

    def test_a_restarted_irc_goes_on_from_its_point(self):
        text = _text("irc_restart.out")
        steps = _data("irc_restart.out")["scan_steps"]
        want = re.findall(rf"STOTAL = +({_NUMBER}) +SQRT", text)
        self.assertEqual([s["scan_coord"] for s in steps], [float(x) for x in want])
        self.assertEqual([s["scan_step_id"] for s in steps], [6, 7])
        want = re.findall(rf"TOTAL ENERGY +=\s+({_NUMBER}) HARTREE", text)
        for step, energy in zip(steps, want):
            self.assertAlmostEqual(step["energy"], float(energy), delta=1e-6)


def _update():
    """Write expected.json from what the parser returns now."""
    digests = {name: _digests(name) for name in _names()}
    with open(EXPECTED, "w", encoding="utf-8", newline="\n") as handle:
        json.dump(digests, handle, indent=1, sort_keys=True)
        handle.write("\n")


if __name__ == "__main__":
    if "--update" in sys.argv:
        _update()
    else:
        unittest.main()
