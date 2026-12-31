"""Property tables of a GAMESS log: moments, polarizabilities, nuclei, solvation, EDA, SOC."""

import re

from .parser_structure import ELEMENTS

_NUMBER = r"-?\d*\.\d+(?:[DdEe][-+]?\d+)?"
_NUMBERS = re.compile(_NUMBER)
_ZCORE = re.compile(r"ON ATOM\s*(\d+) WITH ZCORE\s*(\d+)")
_SAME_ECP = re.compile(r"ON ATOM\s*(\d+)\s+ARE THE SAME AS ATOM\s*(\d+)")
_MOMENT_NAMES = re.compile(r"^\s*((?:[QO][XYZ]{2,3}\s*)+)(?:\((.*)\))?\s*$")
_ALPHA_AT = re.compile(rf"^\s*ALPHA AT\s+({_NUMBER}) A\.U\.")
_ALPHA_ROW = re.compile(rf"^\s*ALPHA ([XYZ])([XYZ])\s*=\s*({_NUMBER})")
_AXIS_ROW = re.compile(rf"^\s*([XYZ]{{1,2}})\s*#\s*((?:{_NUMBER}\s*){{3}})$")
_NUCLEAR_SPIN = re.compile(
    rf"^\s*(\d+)\s+(\S+)\s+{_NUMBER}" + rf"\s+({_NUMBER}|\*+)" * 3 + r"\s*$"
)
_CALCULATION = re.compile(r"^\s*SCFTYP=(\S+)\s+RUNTYP=(\S+)")
_SOLVENT_ENERGY = re.compile(rf"^ (\S.*?)\s*=\s*({_NUMBER}) (A\.U\.|KCAL/MOL)\s*(.*)$")
_SOLVENT_SETTING = re.compile(r"(SOLVNT|EPSINF|EPS|TEMP|RSOLV)\s*=\s*(\S+)")
_EDA_TERM = re.compile(
    rf"^ (\S.*?),?\s+(?:[A-Z][-A-Z]*)=\s*({_NUMBER})\s+({_NUMBER})\s*$"
)
_SOC_LEVEL = re.compile(rf"^\s*(\d+)\s+({_NUMBER})\s+({_NUMBER})\s*$")
_SOC_COUPLING = re.compile(
    rf"^\s*(\d+) \(\s*(\d+)\) \|\s*(\d+) \(\s*(\d+)\) \|\s*(\d+)\s*\|\s*(\d+)\s*\|"
    rf"\s*({_NUMBER})\|\s*({_NUMBER})\s*$"
)


def _floats(line):
    return [float(v.replace("D", "E")) for v in _NUMBERS.findall(line)]


def _fields(line):
    """The numbers of *line*, None for one that overflowed to asterisks."""
    return [
        None if v.startswith("*") else float(v)
        for v in re.findall(rf"{_NUMBER}|\*+", line)
    ]


class _ResultsParsingMixin:
    """Parsing of the tables shown in the property windows."""

    # -- nuclei --------------------------------------------------------------

    def parse_nuclear_charges(self):
        """Charge of each nucleus as the electrons see it, lowered by an ECP."""
        self.data["nuclear_charges"] = []
        charges = []
        ghosts = self.data.get("atom_ghost") or []
        for i, symbol in enumerate(self.data.get("atoms") or []):
            if i < len(ghosts) and ghosts[i]:
                charges.append(0.0)
            elif symbol in ELEMENTS:
                charges.append(float(ELEMENTS.index(symbol)))
            else:
                return
        cores = {}
        for line in self.lines:
            match = _ZCORE.search(line)
            if match:
                cores[int(match.group(1))] = int(match.group(2))
            match = _SAME_ECP.search(line)
            if match:
                cores[int(match.group(1))] = cores.get(int(match.group(2)), 0)
        for atom, core in cores.items():
            if not 0 < atom <= len(charges):
                return
            charges[atom - 1] -= core
        self.data["nuclear_charges"] = charges

    def _table_after(self, title):
        """Line after the ruled *title* of the last such table, or None."""
        start = self._last_index(lambda line: line.strip() == title)
        # An excited state's values would pass for those of the SCF density.
        if start is None or self._state_at(start) is not None:
            return None
        return start + 2

    def parse_nuclear_properties(self):
        """Spin density, density, potential, field and its gradient at points."""
        self.data["nuclear_properties"] = {}
        self.data["spin_density_source"] = None
        tables = self.data["nuclear_properties"]
        start = self._table_after("ATOMIC SPIN DENSITY AT THE NUCLEUS (A.U.)")
        rows = []
        for line in self.lines[start:] if start is not None else []:
            match = _NUCLEAR_SPIN.match(line)
            if not match:
                break
            values = _fields(" ".join(match.groups()[2:]))
            rows.append(
                {"atom": f"{match.group(1)} {match.group(2)}", "values": values}
            )
        if rows:
            tables["spin_density"] = rows
            self.data["spin_density_source"] = self._spin_density_source(start)
        for key, title, count in (
            ("density", "ELECTRON DENSITY", 1),
            ("potential", "ELECTROSTATIC POTENTIAL", 3),
        ):
            rows = []
            start = self._table_after(title)
            for line in self.lines[start:] if start is not None else []:
                parts = line.split()
                values = _fields(line)
                if parts and parts[0].isdigit() and len(values) == 3 + count:
                    rows.append(
                        {"atom": self._point_label(values[:3]), "values": values[3:]}
                    )
                elif rows:
                    break
            if rows:
                tables[key] = rows
        rows = self._field_rows()
        if rows:
            tables["efg"] = rows

    def _spin_density_source(self, index):
        """Calculation that printed the spin densities at *index*."""
        match = next(
            filter(None, (_CALCULATION.match(v) for v in reversed(self.lines[:index]))),
            None,
        )
        return {
            "reference": match.group(1) if match else None,
            "run_type": match.group(2) if match else None,
            "density": self._density_at(index),
            "outdated": any(
                "COORDINATES OF ALL ATOMS ARE" in line
                or "BEGINNING GEOMETRY SEARCH POINT" in line
                for line in self.lines[index:]
            ),
        }

    def _field_rows(self):
        """Electric field and field gradient at each point of the last table."""
        start = self._table_after("ELECTRIC FIELD/GRADIENT")
        rows = []
        if start is None:
            return rows
        values, position = [], None
        for line in self.lines[start:]:
            if "END OF PROPERTY EVALUATION" in line:
                break
            if line.strip().startswith("POINT "):
                position, values = None, []
                continue
            numbers = _fields(line)
            if not numbers:
                continue
            if position is None:
                position = numbers[:3]
                continue
            values += numbers
            if len(values) in (4, 10):
                row = {"atom": self._point_label(position), "values": values}
                if len(values) == 4:
                    rows.append(row)
                else:
                    rows[-1] = row
        return rows

    def _point_label(self, bohr):
        """The atom at a position in Bohr, else the position itself."""
        for i, (symbol, xyz) in enumerate(
            zip(self.data.get("atoms") or [], self.data.get("coords") or []), start=1
        ):
            if all(abs(a - b / 0.529177210903) < 2e-3 for a, b in zip(bohr, xyz)):
                return f"{i} {symbol}"
        return "({:.4f}, {:.4f}, {:.4f})".format(*bohr)

    # -- electric properties ---------------------------------------------------

    def parse_multipoles(self):
        """Rotational constants and the moments beyond the dipole, as printed."""
        self.data["rotational_constants"] = []
        self.data["multipoles"] = []
        start = self._last_index(
            lambda line: "THE ROTATIONAL CONSTANTS ARE (IN GHZ)" in line
        )
        if start is not None and start + 1 < len(self.lines):
            self.data["rotational_constants"] = _floats(self.lines[start + 1])
        self.data["multipoles"] = self._moments()

    def _moments(self):
        """Quadrupole and octupole moments of the last table, for each origin."""
        start = self._last_index(
            lambda line: (
                line.strip()
                in ("ELECTROSTATIC MOMENTS", "SOLUTE ELECTROSTATIC MOMENTS")
            )
        )
        if start is None:
            return []
        points = []
        last = i = start + 2
        while i < len(self.lines) and i < last + 20:
            text = self.lines[i].strip()
            if text.startswith("---"):
                break
            if text.startswith("POINT "):
                points.append(i)
                last = i
            i += 1
        moments = []
        for first, end in zip(points, points[1:] + [i]):
            moments += self._moments_at(first, end, self._charge_label("", start))
        return moments

    def _moments_at(self, first, end, state):
        """The moments between two POINT lines; the second line has the origin."""
        origin = _floats(self.lines[first + 1])[:3] if first + 1 < end else []
        if len(origin) != 3:
            return []
        suffix = "{} about ({:g}, {:g}, {:g}) Bohr".format(state, *origin)
        found = {"Q": ([], ""), "O": ([], "")}
        names, moments = [], []
        for line in self.lines[first + 2 : end]:
            match = _MOMENT_NAMES.match(line)
            if match:
                names = match.group(1).split()
                kind = names[0][0]
                if match.group(2):
                    found[kind] = (found[kind][0], match.group(2))
                continue
            values = _fields(line)
            if names and len(values) == len(names):
                found[names[0][0]][0].extend((n[1:], v) for n, v in zip(names, values))
            names = []
        for kind, title in (("Q", "Quadrupole"), ("O", "Octupole")):
            components, unit = found[kind]
            if components:
                unit = {"BUCKINGHAMS": "Buckingham"}.get(unit, "10⁻³⁴ esu·cm³")
                moments.append(
                    {"title": title + suffix, "unit": unit, "components": components}
                )
        return moments

    def parse_polarizabilities(self):
        """Polarizability tensors of TDHF, finite-field and Raman runs."""
        found = {}
        for i, line in enumerate(self.lines):
            match = _ALPHA_AT.match(line)
            if match:
                entry = self._tdhf_alpha(i + 1)
                frequency = float(match.group(1))
                if entry:
                    found["TDHF", frequency] = dict(
                        entry, method="TDHF", frequency=frequency, unit="a.u."
                    )
            title = line.strip().strip("-")
            if title in ("ENERGY BASED RESULTS", "DIPOLE BASED RESULTS"):
                name = f"Finite field, {title.split()[0].lower()} based"
                entry = self._finite_field(i + 1)
                if entry:
                    found[name] = dict(entry, method=name, frequency=0.0, unit="a.u.")
            if line.strip() == "ALPHA POLARIZABILITY TENSOR (ANGSTROMS**3)":
                entry = self._raman_alpha(i + 1)
                if entry:
                    found["Raman"] = dict(
                        entry, method="Numerical (Raman)", frequency=0.0, unit="Å³"
                    )
        self.data["polarizabilities"] = list(found.values())

    def _tdhf_alpha(self, start):
        tensor, isotropic = {}, None
        for line in self.lines[start : start + 16]:
            match = _ALPHA_ROW.match(line)
            if match:
                tensor[match.group(1) + match.group(2)] = float(match.group(3))
            elif "ISOTROPIC AVERAGE ALPHA" in line:
                isotropic = _floats(line)[0]
                break
        if len(tensor) != 9:
            return None
        rows = [[tensor[a + b] for b in "XYZ"] for a in "XYZ"]
        return {"tensor": rows, "isotropic": isotropic}

    def _finite_field(self, start):
        """Alpha, beta and gamma of one block of a RUNTYP=FFIELD job."""
        tables, name = {}, None
        for line in self.lines[start : start + 40]:
            title = re.match(r"^\s*(ALPHA|BETA|GAMMA)\s+#", line)
            if title:
                name = title.group(1).lower()
                continue
            if "BASED RESULTS" in line:
                break
            match = _AXIS_ROW.match(line)
            if match and name:
                tables.setdefault(name, []).append(
                    (match.group(1), _floats(match.group(2)))
                )
        if len(tables.get("alpha", ())) != 3:
            return None
        entry = {"tensor": [v for _a, v in tables["alpha"]], "isotropic": None}
        entry.update({k: tables[k] for k in ("beta", "gamma") if k in tables})
        return entry

    def _raman_alpha(self, start):
        rows, isotropic = [], None
        for line in self.lines[start : start + 8]:
            values = _floats(line)
            if "MEAN ALPHA" in line:
                isotropic = values[0]
            elif values and len(values) == len(rows) + 1:
                rows.append(values)
        if len(rows) != 3:
            return None
        full = [[rows[max(a, b)][min(a, b)] for b in range(3)] for a in range(3)]
        return {"tensor": full, "isotropic": isotropic}

    # -- environment and fragments -----------------------------------------------

    def parse_solvation(self):
        """The PCM or SMD summary, in the program's own units."""
        self.data["solvation"] = None
        start = self._last_index(
            lambda line: (
                re.search(r"RESULTS OF (PCM|SMD) CALCULATION", line) is not None
            )
        )
        # A numerical hessian ends with the summary of a displaced geometry.
        displaced = getattr(self, "_displaced_line", None)
        if start is None or (displaced is not None and start > displaced):
            return
        model = "SMD" if "SMD" in self.lines[start] else "PCM"
        settings = [("Model", model)]
        for line in self.lines:
            if re.match(r"^\s*SOLVNT=", line):
                settings = settings[:1] + _SOLVENT_SETTING.findall(line)
        hartree, kcal = [], []
        for line in self.lines[start + 1 :]:
            if "DONE PRINTING" in line or "TERMINATED" in line:
                break
            change = re.match(
                rf"^\s*({_NUMBER})\s+({_NUMBER})\s+({_NUMBER}) KCAL", line
            )
            if change:
                names = ("ELEC", "ELEC+CAV", "ELEC+CAV+DIS+REP")
                kcal += [
                    (f"GAS PHASE TO SOLVENT, {name}", value)
                    for name, value in zip(names, change.groups())
                ]
            match = _SOLVENT_ENERGY.match(line)
            if match:
                label = " ".join(match.group(1).split())
                if match.group(4):
                    label += f" {match.group(4).strip()}"
                rows = hartree if match.group(3) == "A.U." else kcal
                rows.append((label, match.group(2)))
        self.data["solvation"] = {
            "settings": settings,
            "hartree": hartree,
            "kcal": kcal,
        }

    def parse_interaction(self):
        """Energy decompositions: Su-Li (LMOEDA / CMOEDA) and Kitaura-Morokuma."""
        self.data["interaction"] = []
        tables = {}
        block = method = None
        for i, line in enumerate(self.lines):
            text = line.strip()
            match = re.match(r"^SUMMARY OF (\S*EDA) RESULTS", text)
            if match:
                method, block = match.group(1), None
                continue
            if text == "RESULTS OF KITAURA-MOROKUMA ANALYSIS":
                method, block = "Kitaura-Morokuma", "Kitaura-Morokuma"
                tables[block] = []
                continue
            if method is None:
                continue
            if text.startswith(("END OF", "... END OF", "CPU ")):
                method = block = None
                continue
            match = re.match(r"^(OWN|ALL) BASIS SET\s+HARTREE", text)
            if match:
                block = f"{method}, {match.group(1).lower()} basis set"
                tables[block] = []
                continue
            if text.startswith("DECOMPOSITION OF "):
                tables[block].append(
                    (
                        text.capitalize().replace(" ct", " CT").replace(" pl", " PL"),
                        None,
                        None,
                    )
                )
                continue
            match = _EDA_TERM.match(line)
            if match and block:
                label = " ".join(match.group(1).rstrip(",").split())
                tables[block].append((label, match.group(2), match.group(3)))
        self.data["interaction"] = [
            {"title": title, "rows": rows} for title, rows in tables.items() if rows
        ]

    # -- spin-orbit coupling -------------------------------------------------------

    def parse_soc(self):
        """Spin-mixed levels and the coupling constants between the CI roots."""
        self.data["soc"] = None
        levels, couplings, reading = [], [], None
        for line in self.lines:
            if "CI ENERGY LEVELS IN CM-1 AND CI ABSOLUTE LEVELS" in line:
                levels, reading = [], "levels"
                continue
            if "SPIN-ORBIT COUPLING CONSTANTS (CM-1)" in line:
                couplings, reading = [], "couplings"
                continue
            if reading == "levels":
                match = _SOC_LEVEL.match(line)
                if match:
                    levels.append((float(match.group(2)), float(match.group(3))))
                elif levels:
                    reading = None
            elif reading == "couplings":
                match = _SOC_COUPLING.match(line)
                if match:
                    g = match.groups()
                    couplings.append(
                        {
                            "mult": (int(g[0]), int(g[2])),
                            "ci": (int(g[1]), int(g[3])),
                            "root": (int(g[4]), int(g[5])),
                            "full": float(g[6]),
                            "one_electron": float(g[7]),
                        }
                    )
                elif couplings:
                    reading = None
        if levels or couplings:
            self.data["soc"] = {"levels": levels, "couplings": couplings}
