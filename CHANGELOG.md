# Changelog

Compiled from the release notes and git history. Dates are those of the GitHub releases. Bugs that gave wrong results are stated as such, with the versions they affected.

## 1.5.3 — 2026-12-11

- The analyzer keeps its light look when the operating system is in dark mode. The main window and every analysis dialog opened from it had turned black, with some menu, label and button text drawn white on light backgrounds and unreadable.

## 1.5.2 — 2026-12-10

- Frequencies window: the Mode column now shows GAMESS's own mode numbers, as printed above each FREQUENCY column (rotations and translations included in the count, so the first vibration is usually 7), instead of a count from 0 over the vibrations. Each entry of `frequencies` carries the number as `number`. Only the label changed; the mode shown for each row is unchanged.

## 1.5.1 — 2026-12-10

- **Frequencies window: real vibrations could be hidden, 1.5.0 and earlier.** The mode list hid the first six (or five) modes whenever all of them were within 20 cm-1, taking them for translations and rotations. The parser already removes the modes GAMESS takes as rotations and translations, so in a floppy molecule with five or more modes within 20 cm-1 real vibrations were hidden, a small imaginary one included. Every vibration is now listed.
- The note on imaginary modes smaller than 10 cm-1 now reads "may be numerical noise; check the mode" instead of "likely numerical noise": a small imaginary mode is often noise, but only looking at the mode or reoptimising along it tells.

## 1.5.0 — 2026-12-10

- **Wrong results, 0.1.1 to 1.4.0: imaginary vibrations smaller than 10 cm-1 were not counted.** A small imaginary vibration (for example -4.7 cm-1) was dropped from `imaginary_freq_count`, from the CLI summary and from the status label, so a structure with a small imaginary mode was reported as a minimum. Every imaginary vibration is now counted, as cclib reports it. The modes GAMESS names in `MODES n TO m ARE TAKEN AS ROTATIONS AND TRANSLATIONS` are still left out by position, as before, so a small negative value among them is not counted. Recheck any minimum whose frequencies were read with an affected version.
- New `thermal.imaginary_freqs` lists every imaginary frequency and `soft_imaginary_count` counts those above -10 cm-1. The CLI summary, the status label and the Thermochemistry window list the values and mark the small ones as likely numerical noise. `IMAGINARY_FREQ_THRESHOLD` now only sets that mark.

## 1.4.0 — 2026-12-05

- TD-DFT: every excited state carries `mult`. A closed-shell reference gives the run's `$TDDFT MULT` (or 3 with `TRIPLET = T`); a UHF/ROHF reference gives the ground-state multiplicity. A run holds a single multiplicity, so the spectrum window is unchanged.
- Ghost centres (nuclear charge 0, e.g. NICS points): `atom_ghost` flags them beside `atoms`, every NMR shielding entry has `ghost`, and `nics` lists the ghost points with NICS = -sigma. The summary formula and atom count leave them out (no more X in the formula), and the NMR window shows real nuclei only.

## 1.3.3 — 2026-12-05

- Dipole moment: in every version before 1.3.3 the 3D arrow was drawn reversed by default, pointing opposite to the printed vector. It now points the same way. New Anchor choice (geometric centroid, center of mass, center of nuclear charge, coordinate origin) and Position choice (arrow centered on the anchor, tail at it, or head at it).
- Code formatted with ruff; no behaviour change.

## 1.3.2 — 2026-11-23

- README: new screenshots taken beside the MoleditPy window, with animations.

## 1.3.1 — 2026-11-21

- TD-DFT: before 1.3.1 transition orbital numbers were 1-based while the MO table is 0-based, so a state's dominant transition named orbitals one above the ones meant (for example HOMO -> LUMO read as HOMO+1 -> LUMO+1 against the MO table). Both now use 0-based numbering.

## 1.3.0 — 2026-11-19

- Thermochemistry: an Energy unit selector (Eh, kcal/mol, kJ/mol, eV) converts every energy row; copy and CSV export follow the shown unit. The Property column fits its text, so the dialog is narrower.

## 1.2.4 — 2026-11-19

- Thermochemistry: separate Value and Unit columns; any cell selection can be copied.

## 1.2.3 — 2026-11-19

- Read the electron counts once per file instead of once per orbital lookup.

## 1.2.2 — 2026-11-19

- README: document the command line, with `python -m` alongside `moleditpy -r`.

## 1.2.1 — 2026-11-18

- Command line: new `xyz` command writes the final structure, or every step with `--all`.

## 1.2.0 — 2026-11-18

- Command line: new `parse` command for `moleditpy --run-plugin` prints a summary or, with `--json`, the parsed data.

## 1.1.1 — 2026-11-18

- NBO: in 1.1.0 tables stopped at atom 100 and dropped their last row, so molecules above 100 atoms had incomplete NBO results. Fixed.

## 1.1.0 — 2026-11-15

- NBO: the NBO sections of a GAMESS log are parsed and shown in Bond Analysis.

## 1.0.1 — 2026-11-14

- Declare PySide6-Essentials instead of PySide6 as the dependency.

## 1.0.0 — 2026-11-13

- Releases are built from a version tag by a workflow.
- TD-DFT in a geometry optimization: before 1.0.0 every state collected the transition amplitudes of every geometry, so the listed contributions mixed earlier geometries with the final one. A state now keeps only the amplitudes of the run its summary closes.
- Tests check real orbitals against an analytic overlap matrix.

## 0.3.1 — 2026-11-11

- Under symmetry, atoms named in words (HYDROGEN) find their basis shells, so their orbitals can be drawn.
- A `$DATA` name with punctuation, such as H-A, dropped that atom from the structure in 0.3.0 and earlier. Fixed.
- Numerical hessians (`METHOD=SEMINUM`/`FULLNUM`): 0.3.0 and earlier reported the energy of the last displaced geometry instead of the job's own, and the thermochemistry was built on that wrong energy. Re-read these jobs.
- A running job's log that ends inside a frequency, mode or thermochemistry row opens.

## 0.3.0 — 2026-11-11

- MCSCF: natural orbitals with their occupations; canonicalized core orbitals keep their energies.
- GVB: open-shell and pair orbitals carry their real occupations.
- FMO: the whole system's energy, structure, gradient and dipole. Before 0.3.0 these were the last fragment's values.
- IRC paths (from the saddle point), DRC trajectories and MEX searches, with the converged crossing geometry.
- TRANSITN: transitions from the lowest CI state are shown as excited states.

## 0.2.0 — 2026-11-10

- Atoms named freely in `$DATA` (OXYGEN, N1) are read in gradients, charges, modes and NMR.
- Occupations of jobs with an ECP, and saddle-point modes (MODES 2 TO 7 ARE TAKEN AS ROTATIONS).
- Orbital energies whose columns touch or overflow to asterisks are read.
- The Mayer bond-order table stops at its TOTAL heading instead of reading past it.
- The file box uses the same blue as the ORCA Result Analyzer.
- No longer marked as under development.

## 0.1.2 — 2026-11-10

- On MoleditPy 5.2.0 and later, a file from another program is passed on to the next plugin by returning `False`, so the host no longer logs a traceback for it.

## 0.1.1 — 2026-11-07

- First published release, for MoleditPy 5: GAMESS output loading, molecular orbitals, vibrations, spectra, charges and trajectories.
- The MO window's note about missing coefficients names the keyword to set (NPRINT=7).
