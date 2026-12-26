# MoleditPy GAMESS Result Analyzer Plugin

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24040540.svg)](https://doi.org/10.5281/zenodo.24040540)
[![Tests](https://github.com/HiroYokoyama/moleditpy_gamess_result_analyzer/actions/workflows/tests.yml/badge.svg)](https://github.com/HiroYokoyama/moleditpy_gamess_result_analyzer/actions/workflows/tests.yml)
[![MoleditPy](https://img.shields.io/badge/MoleditPy->=5.0.0-3577F7)](https://github.com/HiroYokoyama/python_molecular_editor)
[![](https://img.shields.io/static/v1?label=Sponsor&message=%E2%9D%A4&logo=GitHub&color=%23fe8e86)](https://github.com/sponsors/HiroYokoyama)
[![GitHub tag](https://img.shields.io/github/v/tag/HiroYokoyama/moleditpy_gamess_result_analyzer?label=version)](https://github.com/HiroYokoyama/moleditpy_gamess_result_analyzer/tags)
[![GitHub Downloads](https://img.shields.io/github/downloads/HiroYokoyama/moleditpy_gamess_result_analyzer/total)](https://github.com/HiroYokoyama/moleditpy_gamess_result_analyzer/releases)

A plugin for MoleditPy that reads GAMESS (US) output (`.log`, `.out`) and presents it
as analysis windows: orbitals, vibrational modes, spectra, charges and optimization
paths. The parsers and the orbital engine are written and checked against real
output from GAMESS 2024 R2.

This plugin is an independent project and is not affiliated with or endorsed by the
Gordon Group at Iowa State University. You need your own copy of GAMESS to produce
the files it reads.

## Screenshots

The analyzer works beside the MoleditPy window rather than inside a viewer of its
own. Pick an orbital, a normal mode or an optimization step, and MoleditPy's 3D view
follows: orbitals as isosurfaces, modes as arrows and animation, steps as geometries.

![Formaldehyde HOMO, evaluated from the MO coefficients in the output and drawn in MoleditPy](img/mo.gif)

| Normal mode animation | Optimization playback |
|---|---|
| ![Benzene out-of-plane C-H bend, the strongest IR band](img/frequencies.gif) | ![Water optimization, energy against step](img/optimization.gif) |

**Main window**: a button for each common analysis, enabled when the output holds the
data. The **Analysis** menu has these and the rest.

![MoleditPy with the GAMESS Result Analyzer open on a benzene optimization and Hessian](img/main.png)

| Molecular orbitals | Frequencies |
|---|---|
| ![Formaldehyde HOMO](img/mo.png) | ![Benzene IR-active mode with displacement vectors](img/frequencies.png) |

| Electrostatic potential | Spin density |
|---|---|
| ![Electrostatic potential of formaldehyde on the 0.002 density surface](img/esp.png) | ![Spin density of the NH2 radical](img/spin_density.png) |

| Density of states | Interaction energy |
|---|---|
| ![Density of states of formaldehyde](img/dos.png) | ![Energy decomposition of the water dimer](img/interaction.png) |

| Atomic charges | NMR |
|---|---|
| ![Methanol Mulliken charges as atom colors and labels](img/charges.png) | ![Methanol 1H stick spectrum with the protons highlighted](img/nmr.png) |

| Optimization | TD-DFT |
|---|---|
| ![Water optimization energy profile](img/optimization.png) | ![Formaldehyde absorption spectrum](img/tddft.png) |

All taken from the jobs in `tests/sample_outputs`.

## Features

- **SCF trace**: energy against iteration for every SCF in the job (RHF, UHF, ROHF).
- **Molecular orbitals**: energy levels with HOMO/LUMO marked, and 3D isosurfaces for
  restricted and unrestricted wavefunctions, with s to i shells. Up to four orbitals
  side by side in **Compare MOs**.
- **Optimization**: energy against step, with animation and GIF export. A search that
  stops unconverged ends on the last point GAMESS computed, not on the predicted next
  geometry it prints, whose energy and orbitals are unknown.
- **Forces**: gradients for each geometry.
- **Atomic charges**: Mulliken, Lowdin, and fitted ESP charges from `$ELPOT`/`$PDC`.
- **Electron density, spin density and electrostatic potential (ESP)** in a window of
  their own, each with its own isovalue, colors, opacity and grid. The potential is
  mapped on an isosurface of the electron density, with a choice of color maps and an
  adjustable range. They are computed from the occupied orbitals, so they need the same
  printout as the orbitals, and finished results are
  reused until **Regenerate** is pressed.
- **Density of states** (total) from the orbital energies, with alpha and beta mirrored.
- **Dipole moment** as a vector on the structure.
- **Frequencies**: normal modes with IR intensities, and Raman activities and
  depolarization ratios from `RUNTYP=RAMAN`, animated. The spectra's Sigma is the standard deviation of each
  Gaussian band (FWHM = 2.355 σ).
- **Thermochemistry**: ZPE, enthalpy, Gibbs energy and entropy term.
- **TD-DFT**: excited states with simulated absorption spectra. Energies and oscillator
  strengths come from each state's block, to 6 decimals, rather than from the rounded
  summary table.
- **NMR**: GIAO shieldings, with a stick spectrum.
- **Bond analysis**: Mayer bond orders.
- **Properties at nuclei**: spin density, electron density, electrostatic potential,
  electric field and field gradient.
- **Properties**: rotational constants, quadrupole and octupole moments, polarizability
  and hyperpolarizability from `RUNTYP=TDHF`, `FFIELD` and `RAMAN`.
- **Interaction energies**: LMOEDA, CMOEDA and Kitaura-Morokuma decompositions.
- **Spin-orbit coupling**: coupling constants between CI roots and the spin-mixed states.
- **Solvation**: energy terms and settings of PCM and SMD.
- **Post-HF energies**: MP2, SCS-MP2, CCSD and CCSD(T); dispersion corrections.

Atoms carry GAMESS's own numbers, from 1, in every table, export and label.

Opening a file through **File > Open** or by dropping it on the window works for both
`.log` and `.out`. Both extensions are shared with other programs, so the plugin
checks the file's header first; another program's output goes on to whichever plugin
handles it.

## Keywords to request from GAMESS

| Analysis | Input |
|---|---|
| Densities and ESP | none: the occupied orbitals GAMESS prints are enough |
| All orbitals in 3D | `$CONTRL NPRINT=7 $END`, and a single-point job |
| Fitted ESP charges | `$ELPOT IEPOT=1 WHERE=PDC OUTPUT=BOTH $END` with `$PDC PTSEL=CHELPG CONSTR=CHARGE $END` |
| Frequencies | `RUNTYP=HESSIAN` |
| Raman | `RUNTYP=RAMAN` with `$HESS` and `$DIPDR` from the Hessian's punch file |
| TD-DFT | `TDDFT=EXCITE` with `DFTTYP` |
| NMR | `RUNTYP=NMR`, on one core; RHF only |
| Density, potential and field gradient at nuclei | `$ELDENS IEDEN=1 $END $ELPOT IEPOT=1 $END $ELFLDG IEFLD=2 $END` |
| Quadrupole, octupole | `$ELMOM IEMOM=2 $END` or `IEMOM=3` |
| Interaction energy | `RUNTYP=EDA` with `$LMOEDA` or `$MOROKM` |
| Spin-orbit coupling | `RUNTYP=TRANSITN` with `$TRANST OPERAT=HSO2 $END` |
| CCSD and CCSD(T) | `CCTYP=` with `$SYSTEM MEMDDI` above zero |

The **MO** window has a button that copies the orbital keyword to the clipboard.

## Known limitations

These follow from what GAMESS prints, so the plugin offers no control for them:

- Densities and the ESP are those of the SCF orbitals, also after MP2, coupled cluster or
  TD-DFT. GAMESS prints one orbital set for ROHF, so there is no spin density for it.
- No densities for semi-empirical methods, whose basis set GAMESS does not print.
- No J couplings, so NMR shows sticks without multiplets.
- TD-DFT reports length-gauge oscillator strengths only: no velocity gauge and no CD.
- No NBO tables, unless a linked NBO program writes them.
- No relaxed scan view: GAMESS has no scan keyword.
- After an optimization, GAMESS repeats only the occupied and a few virtual orbitals
  at the final geometry, and those are what the MO window shows. Run a single point
  with `NPRINT=7` to see all of them.
- Orbitals, charges, bond orders and the dipole are shown only when GAMESS printed them
  for the structure shown. An IRC prints them at the saddle point and, for each point,
  only its converged orbitals, so the last point shows its orbitals and no charges or
  dipole; a MEX search prints them only at its starting point, so the crossing point
  shows none of them. Run a single point at that geometry for its properties.

## What each claim is tested with

Every feature above has a real GAMESS job in `tests/sample_outputs`.
`tests/claimed_features.py` lists them. `tests/test_claimed_features.py` checks that
each job enables its button, and `tests/test_real_windows.py` opens each window under
real Qt and presses its buttons. `tests/test_gamess_parser.py` integrates the orbitals
on a real-space grid and requires them to be orthonormal, and compares water at
RHF/6-31G(d) against Gaussian 16.

`tests/test_against_gamess_grids.py` compares the electron density, spin density and ESP
that the plugin computes with the grids of GAMESS itself, at every point, for six
molecules. The CHANGELOG gives the differences.

## Command line

The analyzer also runs without a window, so a
script, a batch job or a remote shell can read an output file directly. No
editor and no Qt window is opened.

```bash
moleditpy -r gamess_result_analyzer parse job.log                 # summary
moleditpy -r gamess_result_analyzer parse job.log --json          # every parsed value, as JSON
moleditpy -r gamess_result_analyzer parse job.log --json -s thermal -s frequencies
moleditpy -r gamess_result_analyzer xyz job.log -o final.xyz      # final structure
moleditpy -r gamess_result_analyzer xyz job.log --all -o path.xyz # every step, one frame each
```

`moleditpy -r` needs MoleditPy 5.3.0 or later. `-r` is short for
`--run-plugin`; `moleditpy --list-plugins` shows the installed
plugins that can be run this way. `python -m` works just as well, from the
folder that contains the `gamess_result_analyzer` folder (your plugins folder, or a checkout of
this repository), with the Python MoleditPy is installed in, and needs no
MoleditPy launcher:

```bash
python -m gamess_result_analyzer parse job.log
```

`FILE` is a GAMESS output file.

| Command | What it does |
|---|---|
| `parse FILE` | Prints a summary: program version, termination, formula, charge and multiplicity, SCF energy, <S**2>, HOMO/LUMO gap, dipole, steps and whether an optimisation converged, frequencies with the number of imaginary modes, Gibbs energy, excited states, NMR, charges and NBO, each only when the file has it. The last line lists the sections present. |
| `parse FILE --json` | Prints the parsed data the analysis windows read, as JSON. `-s NAME` (repeatable) keeps only those top-level sections; `--indent N` sets the indent. Orbitals in `mo_coeffs` and `orbital_energies` are numbered (`id`) from 0, one below GAMESS's number: MO 8 is `"7_restricted"`. |
| `xyz FILE` | Writes the final structure as XYZ in Angstrom, with the SCF energy in the comment line. |
| `xyz FILE --all` | Writes a multi-frame XYZ: the points of a scan or IRC, otherwise every optimisation cycle, each with its energy in the comment line. |

**Ghost centres** (nuclear charge 0, e.g. NICS points) stay in `atoms` as
`X` so indices keep matching the log; `atom_ghost` flags them, every
`nmr_shielding` entry has `ghost`, and `nics` lists `{atom_idx, nics, coords}`
with `nics` = −σ. The summary formula leaves them out, and the NMR window
shows real nuclei only.

**TD-DFT** states carry `mult`: the run's `$TDDFT MULT` (1, or 3 for a
triplet run) for a closed-shell reference, the ground-state multiplicity for
UHF/ROHF.

Every command takes `-o PATH` to write a file instead of standard output.
The exit status is 0 on success, 1 when the file cannot be read, is not GAMESS
output or has nothing to write, and 2 for a usage error such as an unknown
section.

## Installation

Install it through the MoleditPy Plugin Installer, or download it from the
[MoleditPy Plugin Explorer](https://hiroyokoyama.github.io/moleditpy-plugins/explorer/?n=GAMESS+Result+Analyzer)
and unpack the zip into your plugins folder.

## Requirements

- MoleditPy 5.0 or later
- numpy, pyvista, matplotlib, PySide6, rdkit (all provided by MoleditPy)

## Other result analyzers

- [ORCA Result Analyzer](../../../moleditpy_orca_result_analyzer_plugin/): ORCA output
- [Gaussian Result Analyzer](../../../moleditpy_gaussian_result_analyzer/): Gaussian output and formatted checkpoints
- [Molden Analyzer](../../../moleditpy_molden_analyzer/): Molden files from ORCA, Psi4, PySCF, Molpro, xtb and others
- [Quantum ESPRESSO Result Analyzer](../../../moleditpy_quantum_espresso_result_analyzer/): `pw.x` output and the files of the post-processing programs
- [VASP Result Analyzer](../../../moleditpy_vasp_result_analyzer/): `vasprun.xml`

## License

Licensed under the GNU Lesser General Public License v3.0 or later. See
[LICENSE](LICENSE), [COPYING](COPYING) and [LICENSING.md](LICENSING.md). The software
is provided as is, without warranty; check results independently before relying on them.
