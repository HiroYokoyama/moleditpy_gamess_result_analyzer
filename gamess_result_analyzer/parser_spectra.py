"""Vibrational modes, thermochemistry, TD-DFT and NMR from a GAMESS log."""

import re

from .parser_structure import BOHR_TO_ANGSTROM, _SEARCH_POINT

#: Imaginary vibrations smaller than this (cm^-1) are counted but marked "soft":
#: often numerical noise (methyl rotors, grid, loose convergence), but not always.
IMAGINARY_FREQ_THRESHOLD = 10.0

KCAL_PER_HARTREE = 627.5094740631
EV_PER_HARTREE = 27.211386245988
EV_TO_CM = 8065.543937
EV_NM = 1239.841984
#: km/mol per Debye**2/(amu*Angstrom**2), the unit GAMESS prints IR intensity in
IR_TO_KM_MOL = 42.2561

_SKIPPED_MODES = re.compile(r"MODES\s+(\d+) TO\s+(\d+) ARE TAKEN AS ROTATIONS")
_MODE_ATOM = re.compile(r"^\s*\d+\s+[A-Za-z]\S*\s+X\s+(.+)$")
_MODE_AXIS = re.compile(r"^\s+([YZ])\s+(.+)$")
_FINAL_ENERGY = re.compile(r"^\s*FINAL\s+\S+\s+ENERGY IS\s+(-?\d+\.\d+)")
_MP2_ENERGY = re.compile(r"^\s*E\(MP2\)=\s*(-?\d+\.\d+)")
_CC_ENERGY = re.compile(r"^\s*COUPLED-CLUSTER ENERGY E\(.*\)\s*=\s*(-?\d+\.\d+)")
_THERMO_ROW = re.compile(r"^\s*(ELEC\.|TRANS\.|ROT\.|VIB\.|TOTAL)\s+(-?\d+\.\d+.*)$")
_TDDFT_ROW = re.compile(
    r"^\s*(\d+)\s+(?:([A-Za-z]\S*)\s+)?(-?\d+\.\d+)\s+(-?\d+\.\d+)"
    r"\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(\d+\.\d+)\s*$"
)
_TDDFT_MULT = re.compile(r"^\s*NSTATE=\s*\d+\s+IROOT\s*=\s*\d+\s+MULT\s*=\s*(\d+)")
_TDDFT_KIND = re.compile(r"\bTDDFT\s*=\s*(SPNFLP|MRSF)\b")
_TDDFT_REFERENCE = re.compile(r"TDDFT CALCULATION FOR SCFTYP=(\S+)")
_STATE_DETAIL = re.compile(
    r"^\s*STATE #\s*(\d+)\s+ENERGY\s*=(?:\s*(-?\d+\.\d+)\s+EV\b)?"
)
_STATE_OSC = re.compile(r"^\s*OSCILLATOR STRENGTH\s*=\s*(-?\d+\.\d+)\s*$")
_AMPLITUDE = re.compile(
    r"^\s*(\d+)\s+(\d+)\s+(?:\((ALP|BET)\)\s+)?(-?\d+\.\d+)\s+(-?\d+\.\d+)\s*$"
)
_SPIN_FLIP_TABLE = re.compile(r"SUMMARY OF (?:SPIN-FLIP|MRSF-DFT) RESULTS")
_SPIN_FLIP_ROW = re.compile(
    r"^\s*(\d+)\s+([A-Za-z]\S*)\s+(-?\d+\.\d+)\s+-?\d+\.\d+\s+(\d+\.\d+)"
    r"(?:\s+-?\d+\.\d+\s+-?\d+\.\d+\s+-?\d+\.\d+\s+(\d+\.\d+))?\s*$"
)
_SPIN_FLIP_AMPLITUDE = re.compile(r"^\s*\d+\s+(-?\d+\.\d+)\s+(\d+)\s+->\s+(\d+)\s*$")
_CIS_TABLE = "CI-SINGLES EXCITATION ENERGIES"
_CIS_ROW = re.compile(
    r"^\s*(\d)([A-Z]\S*)\s+(-?\d+\.\d+)(?:\s+-?\d+\.\d+){4}(?:\s+(\d+\.\d+))?\s*$"
)
_CIS_STATE = re.compile(r"^\s*EXCITED STATE\s+(\d+)\s+ENERGY=\s*(-?\d+\.\d+)")
_ROOT = re.compile(r"^\s*NSTATE\s*=\s*\d+\s+IROOT\s*=\s*(\d+)")
_TDDFT_SELECTED = re.compile(r"^\s*SELECTING EXCITED STATE\s.*?\bE=\s*(-?\d+\.\d+)")
_CIS_AMPLITUDE = re.compile(r"^\s*(\d+)\s+(\d+)\s+(-?\d+\.\d+)\s*$")
_CIS_TRANSITION = re.compile(
    r"^\s*TRANSITION FROM THE GROUND STATE TO EXCITED STATE\s+(\d+)"
)
_EOM_TABLE = "SUMMARY OF EOM-CCSD CALCULATIONS"
_EOM_ROW = re.compile(
    r"^\s*(\S+)\s+(-?\d+\.\d+)\s+-?\d+\.\d+\s+(-?\d+\.\d+)\s+[A-Z ]+$"
)
_EOM_ROOT = re.compile(r"^\s*THE TOTAL ENERGY OF ROOT\s+\d+\s+IS.*=\s*(-?\d+\.\d+)")
_EOM_SYMMETRY = re.compile(r"^\s*SYMMETRY OF THE STATE:\s*(\S+)")
_EOM_AMPLITUDE = re.compile(
    r"^\s*R1=\s*(-?\d+\.\d+)\s+FOR\s+I -> A\s*=\s*(\d+)\s+(\d+)\s*$"
)
_EOM_STATE_PROPERTIES = "EXCITED STATE EOMCCSD PROPERTIES"
_EOM_PROPERTY_SYMMETRY = re.compile(r"^\s*SYMMETRY OF THE STATE\s+(\S+)\s*$")
_EOM_TRANSITION = re.compile(
    r"^\s*TRANSITION:\s+(-?\d+\.\d+) EV\s+==>\s+(-?\d+\.\d+) EV"
)
_EOM_OSC = re.compile(
    r"^\s*OSCILLATOR\s+STRENGTH\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)"
)
_NMR_ATOM = re.compile(r"^\s*(\d+)\s+([A-Za-z]\S*)\s+X\s+-?\d")
_NMR_ISOTROPIC = re.compile(r"^\s+(-?\d+\.\d+)\s*$")
_NMR_ANISOTROPY = re.compile(r"^\s*\(\s*(-?\d+\.\d+)\s*\)\s*$")


def classify_imaginary(freqs):
    """Every negative vibration, as GAMESS prints it and cclib reports it; and the soft ones."""
    imaginary = [f for f in freqs if f < 0]
    soft = [f for f in imaginary if f > -IMAGINARY_FREQ_THRESHOLD]
    return imaginary, soft


def format_imaginary(imaginary, soft):
    """'-521.4, -4.7 cm-1; 1 below 10 cm-1 (may be numerical noise; check the mode)', or '' when there are none."""
    if not imaginary:
        return ""
    text = ", ".join(f"{f:.1f}" for f in imaginary) + " cm-1"
    if soft:
        text += (
            f"; {len(soft)} below {IMAGINARY_FREQ_THRESHOLD:.0f} cm-1"
            " (may be numerical noise; check the mode)"
        )
    return text


def _floats(text):
    """The numbers of a row, or None when one is cut off or overflowed."""
    try:
        return [float(v) for v in text.split()]
    except ValueError:
        return None


class _SpectraParsingMixin:
    """Parsing of spectra and thermochemistry."""

    @staticmethod
    def _format_frequency_set_label(index, total, opt_step, is_final, modes):
        """Human-readable label for a frequency block in a multi-block job."""
        if is_final and index == total - 1:
            kind = "Final Freq"
        elif opt_step is not None:
            kind = f"Opt Step {opt_step}"
        else:
            kind = f"Freq {index + 1}"
        imaginary, _soft = classify_imaginary([m.get("freq", 0.0) for m in modes])
        return f"#{index + 1}: {kind} ({len(imaginary)} imag)"

    def _parse_frequency_block(self, start, block_end, skipped):
        """Parse one FREQUENCIES IN CM**-1 block within [start, block_end)."""
        modes = []
        current = []
        vector_row = None
        has_ir = False
        has_raman = False
        for line in self.lines[start:block_end]:
            stripped = line.strip()
            if stripped.startswith("FREQUENCY:"):
                current = self._new_modes(stripped)
                modes.extend(current)
                continue
            if "SAYVETZ" in line:
                current = []
                continue
            if "REFERENCE ON SAYVETZ" in line or "THERMOCHEMISTRY" in line:
                break
            column = next(
                (
                    (key, factor)
                    for title, key, factor in (
                        ("IR INTENSITY:", "ir", IR_TO_KM_MOL),
                        ("RAMAN ACTIVITY:", "raman", 1.0),
                        ("DEPOLARIZATION:", "depolarization", 1.0),
                        ("REDUCED MASS:", "reduced_mass", 1.0),
                    )
                    if stripped.startswith(title)
                ),
                None,
            )
            if column:
                if column[0] == "ir":
                    has_ir = True
                elif column[0] == "raman":
                    has_raman = True
                for mode, value in zip(
                    current, _floats(stripped.split(":", 1)[1]) or []
                ):
                    mode[column[0]] = value * column[1]
                continue
            if not current:
                continue
            atom = _MODE_ATOM.match(line)
            if atom:
                values = _floats(atom.group(1))
                complete = values is not None and len(values) == len(current)
                vector_row = [[v] for v in values] if complete else None
                continue
            axis = _MODE_AXIS.match(line)
            if axis and vector_row is not None:
                values = _floats(axis.group(2))
                if values is None or len(values) != len(vector_row):
                    vector_row = None  # the job is still writing this row
                    continue
                for cell, value in zip(vector_row, values):
                    cell.append(value)
                if axis.group(1) == "Z":
                    for mode, cell in zip(current, vector_row):
                        mode["vector"].append(tuple(cell))
                    vector_row = None
        for k, mode in enumerate(modes):
            mode["number"] = k + 1  # GAMESS's own numbering, rotations included
        filtered = [mode for k, mode in enumerate(modes) if k not in skipped]
        return filtered, has_ir, has_raman

    def parse_frequencies(self):
        """Normal modes of all vibrational analyses with their geometries."""
        self.data["frequencies"] = []
        self.data["frequency_sets"] = []

        starts = []
        skipped_entries = []
        coord_headers = []
        opt_steps = []
        final_starts = set()  # blocks computed after the search converged
        converged = False
        predicted = False

        for i, line in enumerate(self.lines):
            if "THE NEXT PREDICTED SET OF COORDINATES FOLLOWS" in line:
                predicted = True
                continue
            if "COORDINATES OF ALL ATOMS ARE (ANGS)" in line:
                if not predicted:
                    coord_headers.append((i, 1.0))
                predicted = False
                continue
            if "COORDINATES (BOHR)" in line:
                coord_headers.append((i, BOHR_TO_ANGSTROM))
                continue
            match = _SKIPPED_MODES.search(line)
            if match:
                skipped_entries.append(
                    (i, range(int(match.group(1)) - 1, int(match.group(2))))
                )
            if line.strip().startswith("FREQUENCIES IN CM**-1"):
                starts.append(i)
                if converged:
                    final_starts.add(i)
            else:
                step_m = _SEARCH_POINT.search(line)
                if step_m:
                    opt_steps.append((i, int(step_m.group(1))))
                    converged = False
                elif (
                    "EQUILIBRIUM GEOMETRY LOCATED" in line
                    or "SADDLE POINT LOCATED" in line
                ):
                    converged = True

        if not starts:
            return

        expected_atoms = self.data.get("atoms") or []
        default_coords = self.data.get("coords") or []
        total = len(starts)
        frequency_sets = []

        for idx, start in enumerate(starts):
            prev_start = starts[idx - 1] if idx > 0 else -1
            block_end = starts[idx + 1] if idx + 1 < total else len(self.lines)

            skipped = range(0)
            for sk_line, sk_range in skipped_entries:
                if prev_start < sk_line < start:
                    skipped = sk_range

            modes, has_ir, has_raman = self._parse_frequency_block(
                start, block_end, skipped
            )
            if not modes:
                continue  # only the header is there: the job is still running

            coords = default_coords
            for ch_line, scale in reversed(coord_headers):
                if ch_line < start:
                    atoms, cand_coords = self._read_geometry(ch_line, scale)
                    if cand_coords and (not expected_atoms or atoms == expected_atoms):
                        coords = cand_coords
                    break

            # The initial Hessian comes before the first search point is announced.
            opt_step = 0 if opt_steps else None
            for step_line, step_num in opt_steps:
                if step_line < start:
                    opt_step = step_num
                else:
                    break
            frequency_sets.append(
                {
                    "opt_step": opt_step,
                    "is_final": start in final_starts,
                    "coords": coords,
                    "frequencies": modes,
                    "has_ir": has_ir,
                    "has_raman": has_raman,
                }
            )

        for index, fset in enumerate(frequency_sets):
            fset["index"] = index
            fset["label"] = self._format_frequency_set_label(
                index,
                len(frequency_sets),
                fset["opt_step"],
                fset["is_final"],
                fset["frequencies"],
            )
        self.data["frequency_sets"] = frequency_sets
        if frequency_sets:
            self.data["frequencies"] = frequency_sets[-1]["frequencies"]

    @staticmethod
    def _new_modes(stripped):
        """Mode dicts for a FREQUENCY row; "I" after a value marks it imaginary."""
        modes = []
        for text in stripped.split(":", 1)[1].split():
            if text == "I":
                modes[-1]["freq"] = -abs(modes[-1]["freq"])
                continue
            try:
                frequency = float(text)
            except ValueError:
                break  # cut off: the modes read so far keep their columns
            modes.append({"freq": frequency, "ir": 0.0, "raman": 0.0, "vector": []})
        return modes

    def _thermal_energy(self, start):
        """The electronic energy at the geometry of the analysis at line *start*.

        A search with a hessian at every step goes on to other geometries after it.
        An MP2, coupled-cluster or excited-state hessian belongs to that energy,
        printed after the SCF one.
        """
        before = [n for n in getattr(self, "_energy_lines", []) if n < start]
        if not before:
            return self.data.get("scf_energy")
        root = next((int(m.group(1)) for l in self.lines if (m := _ROOT.match(l))), 1)
        energy = None
        for n in range(before[-1], start):
            line = self.lines[n]
            if "FINAL" in line and (match := _FINAL_ENERGY.match(line)):
                if n != before[-1]:
                    break  # a displaced geometry
                energy = float(match.group(1))
            elif (match := _MP2_ENERGY.match(line)) and self._is_mp2_job():
                return float(match.group(1))
            elif match := _CC_ENERGY.match(line) or _TDDFT_SELECTED.match(line):
                energy = float(match.group(1))
            elif (match := _CIS_STATE.match(line)) and int(match.group(1)) == root:
                energy = float(match.group(2))
        return energy

    def _is_mp2_job(self):
        """Whether the job's own level of theory is MP2 (MPLEVL=2)."""
        return any(re.search(r"\bMPLEVL\s*=\s*2\b", line) for line in self.lines)

    def parse_thermal(self):
        """Thermochemistry in Hartree, from the kcal/mol table of the last analysis.

        GAMESS's E, H and G columns include the zero-point energy, in VIB.
        """
        self.data["thermal"] = {}
        start = None
        for i, line in enumerate(self.lines):
            if "THERMOCHEMISTRY AT T=" in line:
                start = i
        energy = None if start is None else self._thermal_energy(start)
        if energy is None:
            return
        data = self.data["thermal"]
        match = re.search(r"T=\s*(\d+\.\d+)", self.lines[start])
        temperature = float(match.group(1)) if match else 298.15
        data["temperature"] = temperature
        zpe = None
        rows = {}
        in_kcal = False
        for i, line in enumerate(self.lines[start:], start):
            if "ZERO POINT ENERGY" in line and zpe is None and i + 1 < len(self.lines):
                first = _floats(" ".join(self.lines[i + 1].split()[:1]))
                zpe = first[0] if first else None
            if "KCAL/MOL" in line and "CAL/MOL-K" in line:
                in_kcal = True
                continue
            if in_kcal:
                row = _THERMO_ROW.match(line)
                if row:
                    values = _floats(row.group(2))
                    if values is not None and len(values) >= 6:
                        rows[row.group(1)] = values
                elif rows:
                    break
        if zpe is None or "TOTAL" not in rows:
            data.clear()
            return

        def hartree(key, column):
            """One table value converted to Hartree."""
            return rows[key][column] / KCAL_PER_HARTREE if key in rows else None

        def ts(key):
            """T*S in Hartree for one row of the table."""
            if key not in rows:
                return None
            return temperature * rows[key][5] / 1000.0 / KCAL_PER_HARTREE

        total_e, total_h, total_g = (hartree("TOTAL", c) for c in range(3))
        data["zpe"] = zpe
        data["electronic_energy"] = energy
        data["thermal_energy"] = energy + total_e
        data["enthalpy"] = energy + total_h
        data["gibbs"] = energy + total_g
        data["enthalpy_corr"] = total_h
        data["gibbs_corr"] = total_g
        data["entropy"] = ts("TOTAL")
        data["s_el"] = ts("ELEC.")
        data["s_vib"] = ts("VIB.")
        data["s_rot"] = ts("ROT.")
        data["s_trans"] = ts("TRANS.")
        vib = hartree("VIB.", 0)
        data["corr_vib"] = vib - zpe if vib is not None else None
        data["corr_rot"] = hartree("ROT.", 0)
        data["corr_trans"] = hartree("TRANS.", 0)
        data["corr_zpe"] = zpe
        data["corr_total"] = total_e
        data["corr_thermal_total"] = total_e - zpe
        freqs = [f.get("freq", 0.0) for f in self.data.get("frequencies", [])]
        imaginary, soft = classify_imaginary(freqs)
        data["imaginary_freq_count"] = len(imaginary)
        data["imaginary_freqs"] = imaginary
        data["soft_imaginary_count"] = len(soft)

    def parse_tddft(self):
        """Excited states from the TD-DFT summary, with their orbital amplitudes."""
        self.data["tddft"] = []
        start = None
        for i, line in enumerate(self.lines):
            if "SUMMARY OF TDDFT RESULTS" in line:
                start = i
        if start is None:
            self._read_transition_moments()
            if not self.data["tddft"]:
                self._read_cis()
            if not self.data["tddft"]:
                self._read_eomcc()
            if not self.data["tddft"]:
                self._read_spin_flip()
            return
        mult = self._tddft_multiplicity(start)
        states = {}
        for line in self.lines[start:]:
            match = _TDDFT_ROW.match(line)
            if match:
                ev = float(match.group(4))
                index = int(match.group(1))
                osc = float(match.group(8))
                states[index] = {
                    "state": index,
                    "label": match.group(2) or "",
                    "mult": mult,
                    "energy_ev": ev,
                    "energy_nm": EV_NM / ev if ev > 0 else 0.0,
                    "energy_cm": ev * EV_TO_CM,
                    "osc": osc,
                    "osc_len": osc,
                    "transitions": [],
                }
            elif states and not line.strip():
                break
        # An optimization prints a TD-DFT run per geometry; only the details of
        # the run this summary closes belong to its states.
        first = 0
        for i in range(start - 1, -1, -1):
            if (
                "DONE WITH TD-DFT" in self.lines[i]
                or "SUMMARY OF TDDFT RESULTS" in self.lines[i]
            ):
                first = i + 1
                break
        current = None
        for line in self.lines[first:start]:
            detail = _STATE_DETAIL.match(line)
            if detail:
                current = states.get(int(detail.group(1)))
                if current is not None and detail.group(2):
                    # The summary rounds to 3 decimals in eV; the state block prints 6
                    ev = float(detail.group(2))
                    current["energy_ev"] = ev
                    current["energy_nm"] = EV_NM / ev if ev > 0 else 0.0
                    current["energy_cm"] = ev * EV_TO_CM
                continue
            osc = _STATE_OSC.match(line)
            if osc and current is not None:
                current["osc"] = current["osc_len"] = float(osc.group(1))
                continue
            amplitude = _AMPLITUDE.match(line)
            if amplitude and current is not None:
                # GAMESS prints orbitals from 1; the MO table numbers them from 0.
                spin = {"ALP": "a", "BET": "b"}.get(amplitude.group(3), "")
                current["transitions"].append(
                    f"{int(amplitude.group(1)) - 1}{spin} -> "
                    f"{int(amplitude.group(2)) - 1}{spin} "
                    f"(coeff: {amplitude.group(4)})"
                )
        self.data["tddft"] = [states[k] for k in sorted(states)]

    def _read_cis(self):
        """Excited states of the last CITYP=CIS calculation (length form)."""
        tables = [i for i, line in enumerate(self.lines) if _CIS_TABLE in line]
        if not tables:
            return
        states = []
        for line in self.lines[tables[-1] + 1 :]:
            match = _CIS_ROW.match(line)
            if not match:
                if states or not line.strip():
                    break
                continue  # the column titles and their rule
            ev = float(match.group(3)) * EV_PER_HARTREE
            states.append(
                {
                    "state": len(states) + 1,
                    "label": match.group(2),
                    "mult": int(match.group(1)),
                    "energy_ev": ev,
                    "energy_nm": EV_NM / ev if ev > 0 else 0.0,
                    "energy_cm": ev * EV_TO_CM,
                    "transitions": [],
                }
            )
            if match.group(4):
                states[-1]["osc"] = states[-1]["osc_len"] = float(match.group(4))
        first = tables[-2] if len(tables) > 1 else 0
        current = None
        for line in self.lines[first : tables[-1]]:
            match = _CIS_STATE.match(line)
            if match:
                number = int(match.group(1))
                current = states[number - 1] if number <= len(states) else None
                if current is not None:
                    current["transitions"] = []
                continue
            match = _CIS_AMPLITUDE.match(line)
            if match and current is not None:
                current["transitions"].append(
                    f"{int(match.group(1)) - 1} -> {int(match.group(2)) - 1} "
                    f"(coeff: {match.group(3)})"
                )
        current = None
        for line in self.lines[tables[-1] :]:
            match = _CIS_TRANSITION.match(line)
            if match:
                number = int(match.group(1))
                current = states[number - 1] if number <= len(states) else None
                if current is not None and "OPTICALLY INACTIVE" in line:
                    current["osc"] = current["osc_len"] = 0.0
                    current = None
                continue
            if "TRANSITION BETWEEN EXCITED STATES" in line:
                break
            match = _STATE_OSC.match(line)
            if match and current is not None:
                current["osc"] = current["osc_len"] = float(match.group(1))
                current = None
        self.data["tddft"] = states

    def _read_eomcc(self):
        """Excited states of an EOM-CCSD job; only CCPRPE=.T. prints strengths."""
        start = self._last_index(lambda line: _EOM_TABLE in line)
        if start is None:
            return
        roots, pending, symmetry = [], [], ""
        for line in self.lines[:start]:
            match = _EOM_AMPLITUDE.match(line)
            if match:
                pending.append(
                    f"{int(match.group(2)) - 1} -> {int(match.group(3)) - 1} "
                    f"(coeff: {match.group(1)})"
                )
                continue
            match = _EOM_SYMMETRY.match(line)
            if match:
                symmetry = match.group(1)
                continue
            match = _EOM_ROOT.match(line)
            if match:
                roots.append((symmetry, float(match.group(1)), pending))
                pending = []
        states = []
        for line in self.lines[start + 1 :]:
            match = _EOM_ROW.match(line)
            if not match:
                if states:
                    break
                continue
            total = float(match.group(3))
            # Each symmetry may number its roots from 1, so the energy names the root.
            root = next(
                (
                    r
                    for r in roots
                    if r[0] == match.group(1) and abs(r[1] - total) < 1.0e-7
                ),
                None,
            )
            if root:
                roots.remove(root)
            ev = float(match.group(2)) * EV_PER_HARTREE
            states.append(
                {
                    "state": len(states) + 1,
                    "label": match.group(1),
                    "mult": self.data.get("mult") or 1,
                    "energy_ev": ev,
                    "energy_nm": EV_NM / ev if ev > 0 else 0.0,
                    "energy_cm": ev * EV_TO_CM,
                    "transitions": root[2] if root else [],
                }
            )
        self._read_eom_strengths(start, states)
        self.data["tddft"] = states

    def _read_eom_strengths(self, start, states):
        """Add the strengths from the ground state, printed per component."""
        waiting = list(states)
        symmetry = current = None
        for line in self.lines[start:]:
            if _EOM_STATE_PROPERTIES in line:
                symmetry = current = None
                continue
            match = _EOM_PROPERTY_SYMMETRY.match(line)
            if match:
                symmetry = match.group(1)
                continue
            match = _EOM_TRANSITION.match(line)
            if match:
                current = None
                if float(match.group(1)) == 0.0:
                    ev = float(match.group(2))
                    current = next(
                        (
                            s
                            for s in waiting
                            if s["label"] == symmetry
                            and abs(s["energy_ev"] - ev) < 2e-3
                        ),
                        None,
                    )
                continue
            match = _EOM_OSC.match(line)
            if match and current is not None:
                total = sum(float(v) for v in match.groups())
                current["osc"] = current["osc_len"] = total
                waiting.remove(current)
                current = None

    def _read_spin_flip(self):
        """States of a spin-flip or MRSF TD-DFT job above its lowest one.

        State 0 is the high-spin reference and state 1 the lowest state found,
        often the ground state, so the energies are counted from state 1, as
        the MRSF strengths are. The amplitudes start from the reference.
        """
        tables = [i for i, l in enumerate(self.lines) if _SPIN_FLIP_TABLE.search(l)]
        if not tables:
            return
        amplitudes, current = {}, None
        for line in self.lines[tables[-2] if len(tables) > 1 else 0 : tables[-1]]:
            match = _STATE_DETAIL.match(line)
            if match:
                current = amplitudes[int(match.group(1))] = []
                continue
            match = _SPIN_FLIP_AMPLITUDE.match(line)
            if match and current is not None:
                current.append(
                    f"{int(match.group(2)) - 1}a -> {int(match.group(3)) - 1}b "
                    f"(coeff: {match.group(1)})"
                )
        mult = self._tddft_multiplicity(tables[-1])
        states, lowest = [], None
        for line in self.lines[tables[-1] + 1 :]:
            match = _SPIN_FLIP_ROW.match(line)
            if not match:
                if lowest is not None:
                    break
                continue
            number, total = int(match.group(1)), float(match.group(3))
            if lowest is None:
                lowest = total
                continue
            ev = (total - lowest) * EV_PER_HARTREE
            state = {
                "state": number,
                "label": match.group(2),
                "mult": mult,
                "s2": float(match.group(4)),
                "energy_ev": ev,
                "energy_nm": EV_NM / ev if ev > 0 else 0.0,
                "energy_cm": ev * EV_TO_CM,
                "transitions": [
                    f"<S^2> = {match.group(4)}; energy from state 1",
                    "Amplitudes, from the reference state 0:",
                    *amplitudes.get(number, []),
                ],
            }
            if match.group(5):
                state["osc"] = state["osc_len"] = float(match.group(5))
            states.append(state)
        self.data["tddft"] = states

    def _read_transition_moments(self):
        """Transitions from the lowest CI state of a RUNTYP=TRANSITN job (length form)."""
        states, pair, energies, ev = {}, None, None, None
        reading = False
        for line in self.lines:
            text = line.strip()
            if text == "---- LENGTH FORM ----":
                reading = True
                continue
            if text.startswith("---- ") and text.endswith(" ----"):
                reading = False
            if not reading:
                continue
            match = re.match(r"^CI STATE NUMBER=\s*(\d+)\s+(\d+)", text)
            if match:
                pair, energies, ev = (
                    (int(match.group(1)), int(match.group(2))),
                    None,
                    None,
                )
                continue
            match = re.match(r"^STATE ENERGIES\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)", text)
            if match:
                energies = (float(match.group(1)), float(match.group(2)))
                continue
            match = re.search(r"=\s*(-?\d+\.\d+) \[EV\]", text)
            if text.startswith("TRANSITION ENERGY") and match:
                ev = float(match.group(1))
                continue
            match = re.match(r"^OSCILLATOR STRENGTH =\s*(-?\d+\.\d+)", text)
            if not (match and pair and ev and ev > 0):
                continue
            lower, upper = pair
            if lower != 1 or upper == 1:
                continue
            if energies and self.data.get("scf_energy") is None:
                self.data["scf_energy"] = energies[0]
            osc = float(match.group(1))
            if energies:
                ev = (energies[1] - energies[0]) * 27.211386245988
            states[upper] = {
                "state": upper - 1,
                "label": f"CI state {upper}",
                "energy_ev": ev,
                "energy_nm": EV_NM / ev,
                "energy_cm": ev * EV_TO_CM,
                "osc": osc,
                "osc_len": osc,
                "transitions": [],
            }
        self.data["tddft"] = [states[k] for k in sorted(states)]

    def _tddft_multiplicity(self, before):
        """Multiplicity of the excited states summarised at line *before*.

        A closed-shell run computes singlets or, with MULT=3, triplets; an
        open-shell reference's states keep the ground multiplicity. Spin-flip
        states mix multiplicities (None); MRSF computes the one asked for.
        """
        mult, reference = 1, "RHF"
        for line in self.lines[:before]:
            match = _TDDFT_MULT.match(line)
            if match:
                mult = int(match.group(1))
            ref = _TDDFT_REFERENCE.search(line)
            if ref:
                reference = ref.group(1)
            if line.strip() == "TRIPLET  = T":
                mult = 3
        kind = next(
            (m.group(1) for l in self.lines[:before] if (m := _TDDFT_KIND.search(l))),
            None,
        )
        if kind == "SPNFLP":
            return None
        if reference not in ("RHF", "RKS") and kind != "MRSF":
            return self.data.get("mult") or 1
        return mult

    def parse_nmr(self):
        """GIAO isotropic shieldings; GAMESS does not compute J couplings."""
        self.data["nmr_shielding"] = []
        start = None
        for i, line in enumerate(self.lines):
            if "GIAO CHEMICAL SHIELDING TENSOR" in line:
                start = i
        if start is None:
            return
        current = None
        for line in self.lines[start:]:
            if "DONE WITH NMR" in line:
                break
            atom = _NMR_ATOM.match(line)
            if atom:
                current = {
                    "atom_idx": int(atom.group(1)) - 1,
                    "atom_sym": self._element(int(atom.group(1)) - 1, atom.group(2)),
                    "shielding": 0.0,
                    "anisotropy": 0.0,
                }
                self.data["nmr_shielding"].append(current)
                continue
            if current is None:
                continue
            isotropic = _NMR_ISOTROPIC.match(line)
            if isotropic:
                current["shielding"] = float(isotropic.group(1))
                continue
            anisotropy = _NMR_ANISOTROPY.match(line)
            if anisotropy:
                current["anisotropy"] = float(anisotropy.group(1))
        self._flag_ghost_shieldings()

    def _flag_ghost_shieldings(self):
        """Mark ghost-centre shieldings and list them as NICS (-sigma) points."""
        ghosts = self.data.get("atom_ghost") or []
        coords = self.data.get("coords") or []
        self.data["nics"] = []
        for entry in self.data["nmr_shielding"]:
            idx = entry["atom_idx"]
            entry["ghost"] = 0 <= idx < len(ghosts) and ghosts[idx]
            if entry["ghost"]:
                self.data["nics"].append(
                    {
                        "atom_idx": idx,
                        "nics": -entry["shielding"],
                        "coords": coords[idx] if idx < len(coords) else None,
                    }
                )
