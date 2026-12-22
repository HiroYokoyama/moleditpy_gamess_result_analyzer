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
#: The last point of this scan did not converge.
_UNCONVERGED = {"surface_unconverged.out"}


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
                if name in _UNCONVERGED or not printed:
                    self.assertIsNone(got)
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
