"""Charges, dipole, spin, dispersion, post-HF energies and bond orders from a GAMESS log."""

import re

#: Debye per atomic unit of dipole moment
AU_TO_DEBYE = 2.541746473

_NUMBER = r"(-?\d*\.\d+)"
_POPULATION = re.compile(
    rf"^\s*(\d+)\s+([A-Za-z]\S*)\s+{_NUMBER}\s+{_NUMBER}\s+{_NUMBER}\s+{_NUMBER}\s*$"
)
#: With NPRINT=3 each atom is printed first without its charges.
_POPULATION_ONLY = re.compile(rf"^\s*\d+\s+[A-Za-z]\S*\s+{_NUMBER}\s+{_NUMBER}\s*$")
_NBO_POPULATION = re.compile(
    rf"^\s*([A-Za-z]+?)\s*(\d+)\s+{_NUMBER}\s+{_NUMBER}\s+{_NUMBER}\s+{_NUMBER}\s+{_NUMBER}"
    r"(?:\s+-?\d+\.\d+)?\s*$"
)
_BOND = re.compile(r"(\d+)\s+(\d+)\s+(\d+\.\d+)\s+(\d+\.\d+)")
_S2 = re.compile(rf"S-SQUARED\s*=\s*{_NUMBER}")
_SZ = re.compile(rf"SPIN SZ\s*=\s*{_NUMBER}")
_FINAL_ENERGY = re.compile(r"^\s*FINAL\s+\S+\s+ENERGY IS")
_DISPERSION = re.compile(rf"GRIMME'S DISPERSION ENERGY\s*=\s*{_NUMBER}")
_ESP_RADII = re.compile(r"^\s*PTSEL\s*=|PTSEL=(\S+)")
_ESP_NAMES = {
    "CHELPG": "CHELPG",
    "CONNOLLY": "Connolly ESP",
    "GEODESIC": "Geodesic ESP",
}
#: Titles of an excited state's properties: CIS, then TD-DFT, spin-flip and MRSF
_STATE_PROPERTIES = re.compile(
    r"(?:PROPERTIES\.\.\.FOR THE WAVEFUNCTION|USING THE (?:UN)?RELAXED DENSITY)"
    r" OF EXCITED STATE\s+(\d+)"
)
#: Titles of the properties of a ground state density, by the method in them
_GROUND_PROPERTIES = re.compile(
    r"\b(MP2|CCSD) PROPERTIES\.\.\.FOR THE"
    r"|PROPERTY VALUES FOR THE .* SELF-CONSISTENT FIELD WAVEFUNCTION"
    r"|PROPERTIES FOR THE .* DFT FUNCTIONAL"
)
_NBO_SPIN_BANNER = re.compile(r"^\s*\*{3,}\s*(Alpha|Beta)\s+spin orbitals\s*\*{3,}\s*$")
_NBO_TOTAL = re.compile(
    r"^\s*(Total Lewis|Valence non-Lewis|Rydberg non-Lewis|Total non-Lewis)"
    r"\s+(\d+\.\d+)\s+\(\s*(\d+\.\d+)%"
)


def _starts_nbo_run(line):
    """Whether *line* is the banner opening an NBO program run."""
    return "N A T U R A L   A T O M I C   O R B I T A L" in line.upper()


def _first_in_last_nbo_run(lines, title, first=0):
    """Index of the first *title* line within the last NBO run that has one, or None.

    Runs before line *first* belong to another geometry.
    """
    title = title.lower()
    start = None
    found_in_run = False
    for i, line in enumerate(lines):
        if i < first:
            continue
        if _starts_nbo_run(line):
            found_in_run = False
        elif not found_in_run and title in line.lower():
            start = i
            found_in_run = True
    return start


class _PropertyParsingMixin:
    """Parsing of scalar and per-atom properties."""

    def _last_index(self, predicate, skipped=()):
        """Last line index satisfying *predicate* at the final structure, or None.

        Lines whose index is in *skipped* do not count.
        """
        # Earlier blocks belong to another geometry (an IRC's saddle point,
        # a MEX search's start), not to the structure shown; those after an excited
        # state's title to that state, not to the SCF energy shown. They are used
        # only when the SCF's own are missing, as after an optimization.
        start = getattr(self, "_structure_start", 0)
        end = next(
            (
                i
                for i in range(start, len(self.lines))
                if _STATE_PROPERTIES.search(self.lines[i])
            ),
            len(self.lines),
        )
        for first, last in ((start, end), (end, len(self.lines))):
            for i in range(last - 1, first - 1, -1):
                if i not in skipped and predicate(self.lines[i]):
                    return i
        return None

    def _structure_first(self):
        """Line from which the output is of the structure shown."""
        return getattr(self, "_structure_start", 0)

    def _density_at(self, index):
        """ "MP2" or "CCSD" when the properties at *index* are of its density, or None."""
        for line in reversed(self.lines[self._structure_first() : index]):
            if _STATE_PROPERTIES.search(line):
                return None
            match = _GROUND_PROPERTIES.search(line)
            if match:
                return match.group(1)
        return None

    def _state_at(self, index):
        """Number of the excited state the properties at *index* belong to, or None."""
        start = getattr(self, "_structure_start", 0)
        for line in reversed(self.lines[start:index]):
            match = _STATE_PROPERTIES.search(line)
            if match:
                return int(match.group(1))
        return None

    def _charge_label(self, scheme, index):
        """Name of a charge set, with the state or density it belongs to."""
        state = self._state_at(index)
        if state is not None:
            return f"{scheme} (excited state {state})"
        density = self._density_at(index)
        return f"{scheme} ({density} density)" if density else scheme

    def parse_dipole(self):
        """The last dipole moment, printed in Debye."""
        self.data["dipoles"] = None
        self.data["dipole"] = None
        # With PCM the last table holds the solute and the charges the solvent
        # places on its surface, which cancel most of the dipole.
        with_solvent = {
            k + 1
            for k, line in enumerate(self.lines)
            if "INCLUDING PCM SURFACE CHARGES" in line
        }
        i = self._last_index(lambda l: "/D/  (DEBYE)" in l, with_solvent)
        if i is None or i + 1 >= len(self.lines):
            return
        try:
            x, y, z, total = (float(v) for v in self.lines[i + 1].split()[:4])
        except ValueError:
            return
        self.data["dipoles"] = {
            "vector_au": (x / AU_TO_DEBYE, y / AU_TO_DEBYE, z / AU_TO_DEBYE),
            "vector_debye": (x, y, z),
            "magnitude_au": total / AU_TO_DEBYE,
            "magnitude_debye": total,
            "vector": (x, y, z),
            "magnitude": total,
        }
        state = self._state_at(i)
        if state is not None:
            self.data["dipoles"]["state"] = state
        density = self._density_at(i)
        if density:
            self.data["dipoles"]["density"] = density
        self.data["dipole"] = self.data["dipoles"]

    def parse_spin_contamination(self):
        """<S**2> of the final wavefunction against the ideal S(S+1)."""
        self.data["spin_s2"] = None
        actual = s = None
        sz = None
        # Only the SCF that gave the energy shown: a MEX job's last SCF is the
        # second state's, and the first state's <S**2> precedes it.
        first = getattr(self, "_energy_line", None)
        lines = self.lines if first is None else self.lines[first + 1 :]
        for line in lines:
            if first is not None and _FINAL_ENERGY.match(line):
                break
            if "CALCULATION FOR SCFTYP=" in line:
                break  # spin-flip states print an <S**2> of their own
            match = _SZ.search(line)
            if match:
                sz = abs(float(match.group(1)))
                continue
            match = _S2.search(line)
            if match:
                actual = float(match.group(1))
                s, sz = sz, None
        if actual is None:
            return
        # A broken-symmetry UHF singlet's <S**2> is all contamination; the
        # printed SZ names the state it belongs to when a job has several.
        if s is None:
            s = (self.data.get("mult", 1) - 1) / 2.0
        ideal = s * (s + 1)
        self.data["spin_s2"] = {
            "actual": actual,
            "ideal": ideal,
            "contamination": actual - ideal,
        }

    def parse_dispersion(self):
        """The empirical dispersion energy, when one was requested."""
        self.data["dispersion"] = None
        for line in self.lines:
            match = _DISPERSION.search(line)
            if match:
                self.data["dispersion"] = float(match.group(1))

    def parse_energy_components(self):
        """Post-HF energies, in the order the methods build on each other."""
        found = {}
        patterns = (
            ("MP2 Correlation", re.compile(rf"\bE\(2\)=\s*{_NUMBER}"), False),
            ("MP2 Total", re.compile(rf"\bE\(MP2\)=\s*{_NUMBER}"), False),
            ("SCS-MP2 Total", re.compile(rf"\bSCS-MP2=\s*{_NUMBER}"), False),
            (
                "MP2 Correlation",
                re.compile(rf"MBPT\(2\) ENERGY:.*CORR\.E=\s*{_NUMBER}"),
                False,
            ),
            ("MP2 Total", re.compile(rf"MBPT\(2\) ENERGY:\s*{_NUMBER}"), False),
            ("CCSD Total", re.compile(rf"CCSD\s+ENERGY:\s*{_NUMBER}"), False),
            ("CCSD(T) Total", re.compile(rf"CCSD\(T\) ENERGY:\s*{_NUMBER}"), False),
            ("T1 Diagnostic", re.compile(rf"T1 DIAGNOSTIC\s*=\s*{_NUMBER}"), True),
        )
        # Past here a numerical hessian repeats the method at displaced geometries.
        for line in self.lines[: getattr(self, "_displaced_line", None)]:
            for label, pattern, dimensionless in patterns:
                match = pattern.search(line)
                if match:
                    found[label] = (float(match.group(1)), dimensionless)
        labels = list(dict.fromkeys(label for label, _p, _d in patterns))
        self.data["energy_components"] = [
            {"label": label, "value": found[label][0], "dimensionless": found[label][1]}
            for label in labels
            if label in found
        ]

    def parse_mayer_bond_orders(self):
        """The last bond order table, which is the Mayer analysis."""
        self.data["mayer_bond_orders"] = []
        start = self._last_index(lambda l: "BOND ORDER AND VALENCE ANALYSIS" in l)
        atoms = self.data.get("atoms", [])
        if start is None:
            return
        state = self._state_at(start)
        mark = {} if state is None else {"state": state}
        density = self._density_at(start)
        if density:
            mark["density"] = density
        for line in self.lines[start + 2 :]:
            if line.split()[:1] == ["TOTAL"]:
                break
            if "ATOM PAIR" in line or "BOND" in line:
                continue
            for match in _BOND.finditer(line):
                a, b = int(match.group(1)) - 1, int(match.group(2)) - 1
                if not (0 <= a < len(atoms) and 0 <= b < len(atoms)):
                    continue
                self.data["mayer_bond_orders"].append(
                    {
                        "atom_idx1": a,
                        "atom_sym1": atoms[a],
                        "atom_idx2": b,
                        "atom_sym2": atoms[b],
                        "order": float(match.group(4)),
                        **mark,
                    }
                )

    def _esp_scheme(self):
        """Display name of the ESP fit, from the $PDC settings echoed in the log."""
        for line in self.lines:
            for name, label in _ESP_NAMES.items():
                if f"PTSEL={name}" in line.replace(" ", ""):
                    return label
        return "ESP"

    def _nbo_spin_ranges(self):
        """(spin, first, end) line ranges whose NBO tables belong together.

        An open-shell job analyses the alpha and the beta set separately, each
        under its own banner in the last NBO run; spin is then "alpha" or
        "beta". A closed-shell job has one range, the whole file, spin None.
        """
        run = max(
            (i for i, l in enumerate(self.lines) if _starts_nbo_run(l)), default=0
        )
        run = max(run, self._structure_first())
        banners = [
            (i, match.group(1).lower())
            for i in range(run, len(self.lines))
            for match in [_NBO_SPIN_BANNER.match(self.lines[i])]
            if match
        ]
        if not banners:
            return [(None, self._structure_first(), len(self.lines))]
        ends = [i for i, _spin in banners[1:]] + [len(self.lines)]
        return [(spin, i, end) for (i, spin), end in zip(banners, ends)]

    def _last_with(self, text, first, end):
        """Index of the last line in [first, end) containing *text*, or None."""
        for i in range(end - 1, first - 1, -1):
            if text.upper() in self.lines[i].upper():
                return i
        return None

    def parse_nbo_orbitals(self):
        """Parse the "NATURAL BOND ORBITALS (Summary)" table (NBO analysis).

        One NBO per line, e.g.:
            1. CR ( 1) O  1             1.99996   -18.75648
            4. BD ( 1) O  1- H  2       1.99864    -0.60737  23(v)
            6. BD*( 1) O  1- H  2       0.00013     0.38562
        Stored as a list of {index, type, atoms, occupancy, energy}, or []; an
        open-shell job's entries also carry their "spin" set.
        Types: CR (core), LP (lone pair), BD (bond), BD* (antibond),
        RY/RY* (Rydberg), LV (lone vacancy).

        If the section appears more than once (e.g. multiple NBO analyses
        across an optimization/scan job), the last occurrence wins.
        """
        pattern = re.compile(
            r"^\s*(\d+)\.\s+(\S+?)\s*\(\s*\d+\)\s*(.+?)\s{2,}(\d+\.\d+)\s+(-?\d+\.\d+)"
        )
        orbitals = []
        for spin, first, end in self._nbo_spin_ranges():
            start = self._last_with("NATURAL BOND ORBITALS (Summary)", first, end)
            if start is None:
                continue
            found = False
            for line in self.lines[start + 1 : end]:
                if "NBO analysis completed" in line or (
                    found and "Total Lewis" in line
                ):
                    break
                m = pattern.match(line)
                if not m:
                    continue
                found = True
                atoms_str = m.group(3).strip()
                orbital = {
                    "index": int(m.group(1)),
                    "type": m.group(2),
                    "atoms": atoms_str,
                    "atom_indices": [int(n) - 1 for n in re.findall(r"\d+", atoms_str)],
                    "occupancy": float(m.group(4)),
                    "energy": float(m.group(5)),
                }
                if spin:
                    orbital["spin"] = spin
                orbitals.append(orbital)
        self.data["nbo_orbitals"] = orbitals

    def parse_nbo_perturbation(self):
        """Parse NBO second-order perturbation theory donor->acceptor analysis.

        Lines under "SECOND ORDER PERTURBATION THEORY ANALYSIS ...":
            2. LP ( 1) O  1            18. RY ( 2) H  2            1.95    1.87   0.054
        giving donor NBO, acceptor NBO, E(2) [kcal/mol], E(NL)-E(L) [a.u.],
        and F(L,NL) [a.u.]. Stored as a list of
        {donor, acceptor, e2_kcal, e_diff, fock}, or [].

        If the section appears more than once (e.g. multiple NBO analyses
        across an optimization/scan job), the last occurrence wins.
        """
        pattern = re.compile(
            r"^\s*(\d+)\.\s+(\S.*?\S)\s+(\d+)\.\s+(\S.*?\S)\s+"
            r"(\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s*$"
        )
        inter = []
        for spin, first, end in self._nbo_spin_ranges():
            start = self._last_with(
                "SECOND ORDER PERTURBATION THEORY ANALYSIS", first, end
            )
            if start is None:
                continue
            for line in self.lines[start + 1 : end]:
                if (
                    "NATURAL BOND ORBITALS (Summary)" in line
                    or "NBO analysis completed" in line
                ):
                    break
                m = pattern.match(line)
                if not m:
                    continue
                entry = {
                    "donor": f"{m.group(1)}. {m.group(2)}",
                    "acceptor": f"{m.group(3)}. {m.group(4)}",
                    "e2_kcal": float(m.group(5)),
                    "e_diff": float(m.group(6)),
                    "fock": float(m.group(7)),
                }
                if spin:
                    entry["spin"] = spin
                inter.append(entry)
        self.data["nbo_perturbation"] = inter

    def parse_nbo_totals(self):
        """Lewis / non-Lewis occupancy totals of the last NBO summary.

        The footer under the "NATURAL BOND ORBITALS (Summary)" table, e.g.:
            Total Lewis    9.98992  ( 99.8992%)
            Valence non-Lewis    0.00027  (  0.0027%)
            Rydberg non-Lewis    0.00982  (  0.0982%)
        Stored as {"lewis", "lewis_pct", "valence_nonlewis",
        "valence_nonlewis_pct", "rydberg_nonlewis", "rydberg_nonlewis_pct"}
        (occupancies in electrons, percents of the total), or None when the
        job printed no NBO summary. The same lines also appear in the NPA
        summary block; the first occurrence of each label in the last NBO
        run wins, consistent with the NPA charge reader. Open-shell jobs print
        one footer per spin set: nbo_totals then holds the alpha set's and
        nbo_totals_beta the beta set's, each with its "spin".
        """
        self.data["nbo_totals_beta"] = None
        ranges = self._nbo_spin_ranges()
        self.data["nbo_totals"] = None
        for spin, first, end in ranges:
            totals = self._nbo_totals_from(self.lines[first:end])
            if totals and spin:
                totals["spin"] = spin
            self.data["nbo_totals_beta" if spin == "beta" else "nbo_totals"] = totals

    @staticmethod
    def _nbo_totals_from(lines):
        """Lewis / non-Lewis totals of the last NBO run in *lines*, or None."""
        keys = {
            "Total Lewis": "lewis",
            "Valence non-Lewis": "valence_nonlewis",
            "Rydberg non-Lewis": "rydberg_nonlewis",
            "Total non-Lewis": "total_nonlewis",
        }
        found = {}
        new_run = False
        for line in lines:
            if _starts_nbo_run(line):
                new_run = True
                continue
            match = _NBO_TOTAL.match(line)
            if match and new_run:
                found = {}
                new_run = False
            if match and keys[match.group(1)] not in found:
                found[keys[match.group(1)]] = (
                    float(match.group(2)),
                    float(match.group(3)),
                )
        totals = None
        if "lewis" in found:
            totals = {}
            for key, (occupancy, pct) in found.items():
                totals[key] = occupancy
                totals[f"{key}_pct"] = pct
        return totals

    def parse_nbo_population(self):
        """Per-atom NPA breakdown: charge, Core, Valence, Rydberg, Total.

        Reads the last NBO run's first "Summary of Natural Population Analysis" table —
        the same table parse_charges takes the NBO charges from, keeping
        its remaining columns. The first table is the spin-summed one in
        open-shell jobs (per-spin tables follow it). Each entry is
        {"index", "element", "charge", "core", "valence", "rydberg",
        "total"} with electron counts; [] when no table was printed.
        """
        row_pattern = re.compile(
            r"^\s*([A-Z][a-z]?)\s*(\d+)\s+(-?\d+\.\d+)\s+(\d+\.\d+)\s+"
            r"(\d+\.\d+)\s+(\d+\.\d+)\s+(\d+\.\d+)(?:\s+-?\d+\.\d+)?\s*$"
        )
        rows = []
        start = _first_in_last_nbo_run(
            self.lines,
            "Summary of Natural Population Analysis",
            self._structure_first(),
        )
        if start is not None:
            for line in self.lines[start:]:
                match = row_pattern.match(line)
                if match:
                    rows.append(
                        {
                            "index": int(match.group(2)),
                            "element": match.group(1),
                            "charge": float(match.group(3)),
                            "core": float(match.group(4)),
                            "valence": float(match.group(5)),
                            "rydberg": float(match.group(6)),
                            "total": float(match.group(7)),
                        }
                    )
                elif rows:
                    break  # the "====" rule under the last atom
        self.data["nbo_population"] = rows

    def parse_nbo_configurations(self):
        """Natural electron configuration of each atom.

        The "Natural Electron Configuration" table, e.g.
        ``O  1  [core]2s( 1.75)2p( 5.12)3p( 0.01)`` becomes
        {"index", "element", "core": True,
         "orbitals": {"2s": 1.75, "2p": 5.12, "3p": 0.01},
         "raw": "[core]2s( 1.75)2p( 5.12)3p( 0.01)"}.
        The last run's first table wins, as for parse_nbo_population; [] when absent.
        """
        orbital_pattern = re.compile(
            r"(\d+[a-z][a-z0-9]*)\(\s*(\d+\.\d+)\)", re.IGNORECASE
        )
        configs = []
        start = _first_in_last_nbo_run(
            self.lines, "Natural Electron Configuration", self._structure_first()
        )
        if start is not None:
            for line in self.lines[start + 1 :]:
                match = re.match(r"^\s*([A-Z][a-z]?)\s*(\d+)\s+(\S.*)$", line)
                if match:
                    orbitals = {
                        label.lower(): float(occ)
                        for label, occ in orbital_pattern.findall(match.group(3))
                    }
                    if orbitals:
                        configs.append(
                            {
                                "index": int(match.group(2)),
                                "element": match.group(1),
                                "core": "[core]" in match.group(3),
                                "orbitals": orbitals,
                                "raw": match.group(3).strip(),
                            }
                        )
                        continue
                if configs:
                    break
        self.data["nbo_configurations"] = configs

    def parse_nbo_nao(self):
        """Natural atomic orbital (NAO) occupancies and energies.

        Reads the last NBO run's first "Natural atomic orbital occupancies" table.
        Each entry is {"index", "element", "atom", "lang", "kind",
        "ao", "occupancy", "energy"} where kind is Cor/Val/Ryd and ao
        the orbital label inside the parentheses (e.g. "2p"). The first
        table is the spin-summed one in open-shell jobs, with a spin density
        in place of the energy, so energy is None for its rows.
        [] when no table was printed.
        """
        row_pattern = re.compile(
            r"^\s*(\d+)\s+([A-Z][a-z]?)\s*(\d+)\s+(\S+)\s+"
            r"(Cor|Val|Ryd)\(\s*([^)]+)\)\s+(\d+\.\d+)(?:\s+(-?\d+\.\d+))?\s*$"
        )
        rows = []
        start = _first_in_last_nbo_run(
            self.lines, "natural atomic orbital occupancies", self._structure_first()
        )
        if start is not None:
            gap = 0
            has_energy = True
            for line in self.lines[start + 1 :]:
                if not rows and "Occupancy" in line:
                    has_energy = "Energy" in line
                if rows and "natural atomic orbital occupancies" in line.lower():
                    break  # the next (per-spin) NAO table begins
                match = row_pattern.match(line)
                if match:
                    gap = 0
                    rows.append(
                        {
                            "index": int(match.group(1)),
                            "element": match.group(2),
                            "atom": int(match.group(3)),
                            "lang": match.group(4),
                            "kind": match.group(5),
                            "ao": match.group(6).strip(),
                            "occupancy": float(match.group(7)),
                            "energy": (
                                float(match.group(8))
                                if match.group(8) and has_energy
                                else None
                            ),
                        }
                    )
                elif rows:
                    # Atom blocks inside the table are separated by
                    # blank lines; tolerate a few before giving up.
                    gap += 1
                    if gap > 10:
                        break
        self.data["nbo_nao"] = rows

    def parse_nbo_bending(self):
        """NHO directionality / bond-bending deviations.

        Reads the last "NHO Directionality and Bond Bending" table that
        prints any rows (it belongs to the final NBO analysis, like the
        summary; open-shell jobs print one table per spin set, and a set
        with no above-threshold rows prints an empty table). Each
        entry is {"index", "type", "atoms", "loc_theta", "loc_phi",
        "h1_theta", "h1_phi", "h1_dev", "h2_theta", "h2_phi",
        "h2_dev"} in degrees, with None where the table prints "--"
        (e.g. a lone pair has no line of centers). [] when no table
        printed any rows — NBO only prints rows above its thresholds.
        """
        entries = []
        for spin, first, end in self._nbo_spin_ranges():
            rows = self._nbo_bending_rows(first, end)
            if spin:
                for row in rows:
                    row["spin"] = spin
            entries.extend(rows)
        self.data["nbo_bending"] = entries

    def _nbo_bending_rows(self, first, end):
        """Rows of the last bending table in lines [first, end) that has any."""
        row_pattern = re.compile(
            r"^\s*(\d+)\.\s+(.+?)\s{2,}"
            r"((?:--|-?\d+\.\d+)(?:\s+(?:--|-?\d+\.\d+)){7})\s*$"
        )
        entries = []
        starts = [
            i
            for i in range(first, end)
            if "nho directionality" in self.lines[i].lower()
        ]
        for start in reversed(starts):
            entries = []
            i = start
            while i < end and "====" not in self.lines[i]:
                i += 1
            for line in self.lines[i + 1 : end]:
                match = row_pattern.match(line)
                if not match:
                    if entries:
                        break
                    continue
                descriptor = match.group(2).strip()
                head = re.match(
                    r"^(CR|LP|LV|BD\*|BD|RY\*|RY)\s*\(\s*(\d+)\)\s*(.*)$",
                    descriptor,
                )
                if not head:
                    if entries:
                        break
                    continue
                values = [
                    None if token == "--" else float(token)
                    for token in match.group(3).split()
                ]
                entries.append(
                    {
                        "index": int(match.group(1)),
                        "type": head.group(1),
                        "atoms": [
                            (element, int(number))
                            for element, number in re.findall(
                                r"([A-Z][a-z]?)\s*(\d+)", head.group(3)
                            )
                        ],
                        "loc_theta": values[0],
                        "loc_phi": values[1],
                        "h1_theta": values[2],
                        "h1_phi": values[3],
                        "h1_dev": values[4],
                        "h2_theta": values[5],
                        "h2_phi": values[6],
                        "h2_dev": values[7],
                    }
                )
            if entries:
                break
        return entries

    def parse_nbo_hybrids(self):
        """Augment nbo_orbitals with per-atom hybridization (%s / %p / %d).

        From the detailed "(Occupancy) Bond orbital / Coefficients / Hybrids"
        block, e.g.:
            1. (1.99996) CR ( 1) O  1            s(100.00%)
            2. (1.99698) LP ( 1) O  1            s(  0.00%)p 1.00( 99.92%) ...
            4. (1.99864) BD ( 1) O  1- H  2
                       ( 72.35%)   0.8506* O  1 s( 22.56%)p 3.43( 77.29%) ...
                       ( 27.65%)   0.5258* H  2 s( 99.76%)p 0.00(  0.24%)
        Adds a "hybrids" list to each matching NBO: one component per atom with
        {atom_sym, atom_idx, s_pct, p_pct, d_pct, weight_pct?, label}.

        If the section appears more than once, the last occurrence wins (it
        corresponds to the same NBO analysis run as nbo_orbitals/
        nbo_perturbation, which both already pick their last occurrence).
        """
        orbitals = self.data.get("nbo_orbitals", [])
        if not orbitals:
            return
        for orb in orbitals:
            orb["hybrids"] = []
        for spin, first, end in self._nbo_spin_ranges():
            start = self._last_with("Bond orbital / Coefficients / Hybrids", first, end)
            if start is None:
                continue
            hybrids = self._nbo_hybrid_rows(start, end)
            for orb in orbitals:
                if orb.get("spin") == spin:
                    orb["hybrids"] = hybrids.get(orb["index"], [])

    def _nbo_hybrid_rows(self, start, end):
        """{NBO index: hybrid components} from the block at *start*."""
        s_re = re.compile(r"s\(\s*([\d.]+)%\)")
        p_re = re.compile(r"p\s*[\d.]*\(\s*([\d.]+)%\)")
        d_re = re.compile(r"d\s*[\d.]*\(\s*([\d.]+)%\)")
        header_re = re.compile(
            r"^\s*(\d+)\.\s*\(\s*[\d.]+\)\s*\S+?\s*\(\s*\d+\)\s*(.*)$"
        )
        pol_re = re.compile(
            r"^\s*\(\s*([\d.]+)%\)\s+[-\d.]+\*?\s*([A-Za-z]+)\s*(\d+)\s+(.*)$"
        )

        def _label(s_pct, p_pct, d_pct):
            # Below ~5% s the sp^n ratio explodes and is meaningless (typical of
            # diffuse Rydberg orbitals); fall back to the dominant character.
            if s_pct < 5.0:
                return "d" if d_pct > p_pct else "p"
            if p_pct <= 1.0 and d_pct <= 1.0:
                return "s"
            base = f"sp{p_pct / s_pct:.2f}" if p_pct > 1.0 else "s"
            # Annotate d only when chemically meaningful (> ~1%).
            if d_pct > 1.0:
                base += f"d{d_pct / s_pct:.2f}"
            return base

        def _extract(text, atom_sym=None, atom_num=None, weight=None):
            sm = s_re.search(text)
            if not sm:
                return None
            pm = p_re.search(text)
            dm = d_re.search(text)
            s_pct = float(sm.group(1))
            p_pct = float(pm.group(1)) if pm else 0.0
            d_pct = float(dm.group(1)) if dm else 0.0
            comp = {
                "atom_sym": atom_sym,
                "atom_idx": (atom_num - 1) if atom_num is not None else None,
                "s_pct": s_pct,
                "p_pct": p_pct,
                "d_pct": d_pct,
                "label": _label(s_pct, p_pct, d_pct),
                "raw": text[sm.start() :].rstrip(),
            }
            if weight is not None:
                comp["weight_pct"] = weight
            return comp

        hybrids = {}  # nbo index -> list of components
        current_idx = None
        end_markers = (
            "SECOND ORDER PERTURBATION",
            "NATURAL BOND ORBITALS (Summary)",
            "NBO analysis completed",
        )
        for line in self.lines[start + 1 : end]:
            if any(mk in line for mk in end_markers):
                break

            hm = header_re.match(line)
            if hm:
                current_idx = int(hm.group(1))
                rest = hm.group(2)
                comp = _extract(rest)
                if comp is not None:
                    am = re.match(r"\s*([A-Za-z]+)\s*(\d+)", rest)
                    if am:
                        comp["atom_sym"] = am.group(1)
                        comp["atom_idx"] = int(am.group(2)) - 1
                    hybrids.setdefault(current_idx, []).append(comp)
                continue

            pm = pol_re.match(line)
            if pm and current_idx is not None:
                comp = _extract(
                    pm.group(4), pm.group(2), int(pm.group(3)), float(pm.group(1))
                )
                if comp is not None:
                    hybrids.setdefault(current_idx, []).append(comp)

        return hybrids

    def parse_charges(self):
        """Mulliken and Lowdin charges, and any fitted ESP charges."""
        self.data["charges"] = {}
        start = self._last_index(
            lambda l: "TOTAL MULLIKEN AND LOWDIN ATOMIC POPULATIONS" in l
        )
        if start is not None:
            mulliken, lowdin = [], []
            for line in self.lines[start + 2 :]:
                if _POPULATION_ONLY.match(line):
                    continue
                match = _POPULATION.match(line)
                if not match:
                    break
                idx = int(match.group(1)) - 1
                sym = self._element(idx, match.group(2))
                mulliken.append(
                    {"atom_idx": idx, "atom_sym": sym, "charge": float(match.group(4))}
                )
                lowdin.append(
                    {"atom_idx": idx, "atom_sym": sym, "charge": float(match.group(6))}
                )
            if mulliken:
                self.data["charges"][self._charge_label("Mulliken", start)] = mulliken
                self.data["charges"][self._charge_label("Lowdin", start)] = lowdin
        # Natural (NBO) charges, when an NBO analysis was printed.
        start = _first_in_last_nbo_run(
            self.lines,
            "Summary of Natural Population Analysis",
            self._structure_first(),
        )
        if start is not None:
            rows = []
            for line in self.lines[start + 1 :]:
                match = _NBO_POPULATION.match(line)
                if match:
                    idx = int(match.group(2)) - 1
                    rows.append(
                        {
                            "atom_idx": idx,
                            "atom_sym": self._element(idx, match.group(1)),
                            "charge": float(match.group(3)),
                            "core": float(match.group(4)),
                            "valence": float(match.group(5)),
                            "rydberg": float(match.group(6)),
                            "total": float(match.group(7)),
                        }
                    )
                elif rows:
                    break
            if rows:
                self.data["charges"]["NBO"] = rows
        start = self._last_index(lambda l: l.strip() == "NET CHARGES:")
        if start is None:
            return
        rows = []
        for line in self.lines[start + 1 :]:
            parts = line.split()
            if parts[:1] == ["ATOM"] or (parts and set(parts[0]) == {"-"}):
                continue  # the header, and in an unsanitized log its rule
            if len(parts) != 3:
                break
            try:
                charge = float(parts[1])
            except ValueError:
                break
            rows.append(
                {
                    "atom_idx": len(rows),
                    "atom_sym": self._element(len(rows), parts[0]),
                    "charge": charge,
                }
            )
        if rows:
            self.data["charges"][self._charge_label(self._esp_scheme(), start)] = rows
