# Changelog

## 2.9.1 — 2027-01-01

### Changed

- **EPR Spectrum: a g value of your own.** GAMESS calculates no g, so the window opens with the offset from the centre in MHz. Tick **Choose g** and enter a value, such as a measured one, to get the magnetic field axis in mT or G.
  - It is off whenever the window opens. The entry starts at the value of the free electron, 2.00232.
  - The picture and the CSV files list it under "Chosen, not calculated".

## 2.9.0 — 2027-01-01

### Added

- **Analysis > EPR Spectrum**, also from Properties at Nuclei: the lines of the isotropic (solution) spectrum of a radical.
  - GAMESS prints the spin density at each nucleus but no coupling constant. A(iso) is converted from it with physical constants and the nuclear g factor of the isotope shown. The window, the picture and the CSV files say so.
  - GAMESS calculates no g, so the axis is the offset from the centre in MHz and not a magnetic field.
  - **Broadened curve** adds a first derivative or an absorption with a line width and shape of your choice. The picture and the CSV files say what is calculated and what was chosen.
  - Nuclei can be left out or averaged. Those of elements whose magnetic isotopes are rare, such as 13C and 17O, are left out at first. Nuclei without a usable spin density are named.
  - No spectrum is drawn, and the reason is given, for a state that is not a doublet, a calculation that is not spin-unrestricted, or spin densities of an earlier structure.

## 2.8.2 — 2026-12-30

### Fixed

- **Opening another output file starts a new document in MoleditPy**, as its own File > Open does:
  - A molecule that was not saved was replaced without a question. MoleditPy now asks whether to save it; Cancel leaves everything as it was.
  - The 2D drawing, the 3D constraints and the undo history of the molecule before stayed behind the new structure. They are cleared now.
  - A file that was not opened, because its loading was cancelled or failed, still gave its name to the document that stayed. It no longer does.
  - Windows of other plugins that show the molecule before can close with it, as on File > New.
  - Nothing of this happens when the same file is read again.

## 2.8.1 — 2026-12-30

### Fixed

- **Density / ESP window**, fixes that the ESP Analyzer plugin already has:
  - **Electrostatic potential**: it was evaluated slightly outside of the isosurface that the window names, the more so the larger the molecule or the coarser the grid: single points were up to 2 kcal/mol off for a small molecule with the default 60 points, and up to about 11 kcal/mol on a grid as coarse as that of a 20 Å molecule. The points of the surface are now moved onto the isosurface first. Potentials saved by earlier versions are computed again.
  - A surface that does not fit in the grid was drawn cut open without a word. The potential is no longer computed on one, and the density pictures say so: increase the margin.
  - The picture disappeared when MoleditPy drew the structure again, for example with another 3D style, and was drawn over another structure opened meanwhile. It now comes back, and is hidden while another structure is shown.
  - Around the heaviest atoms with a core potential, a small shell of the density inside the atom remained at isovalues from about 0.025, and widened the color range.
  - The potential around a single closed-shell atom, which is the same everywhere on the surface, was not drawn.
  - A large molecule on a fine grid needs less memory for the potential.
- **MO Analysis**: when a job was run again under the same name while its old result was still open, an orbital computed then was later shown as one of the new output.

## 2.8.0 — 2026-12-28

### Added

- **File > Export Wavefunction (WFN/WFX)...**: export the parsed basis set and occupied molecular orbitals (s through g shells, closed-shell and open-shell) to AIMPAC `.wfn` or AIMAll `.wfx` files, defaulting to the open file's directory and base name. Verified on a 1,000-point 3D grid across closed-shell and open-shell calculations ($< 10^{-11}$ relative density error against `DensityEngine`; shared writer also cross-checked against official Gaussian 16 and ORCA 6 `.wfx`/`.wfn` files).
- **CLI `wfn` subcommand**: convert output files to `.wfx` or `.wfn` from the command line (`wfn <file> [-f wfx|wfn] [-o PATH]`).

## 2.7.1 — 2026-12-26

### Fixed

- **NMR > Auto Merge** (2.7.0):
  - Metal complexes with eight or nine ligands no longer stop the window for up to two minutes.
  - Cis and trans ligands of a square-planar complex that is not quite flat are no longer merged, nor are the different hydrogens beside a nitrogen that is part of a cage (Tröger's base).
  - The methyl groups of carbonates and boronates, and the hydrogens of dicarboxylic acids, are merged in every conformer, and so are those of ureas, which rotate fast.
  - Saved merges that do not belong to the molecule no longer keep its atoms from being merged.
  - An element that RDKit does not know gives a message instead of an error.

## 2.7.0 — 2026-12-26

### Added

- **NMR > Auto Merge** merges all atoms that are equivalent by symmetry or by fast rotation, such as the hydrogens of a methyl group. Atoms that differ stay apart: diastereotopic CH2 hydrogens, or the two methyl groups of an amide. The merges are saved at once. Those made by hand are kept, and **Unmerge** separates a peak again.

### Changed

- The controls of the **NMR** spectrum are grouped as **View** and **Peaks**.

### Fixed

- **NMR**: with "Atom labels" ticked, the labels come back after merging and unmerging peaks.

## 2.6.1 — 2026-12-26

### Fixed

- **Reload** in the **Forces** window also refreshes the status and the buttons of the main window.
- **TD-DFT** window: a zoom or pan of the spectrum turns the **Auto** ranges off and shows the limits in the boxes. The limits stayed fixed while Auto was still ticked.
- **Convergence** (Shift+click on **Forces**) is disabled, and **Analysis > Convergence Thresholds** says why, when no step has convergence data. An empty graph opened.
- The dipole, charges and bond orders of an MP2 or CCSD density are marked as such in the windows and on the command line. They stood beside the SCF energy without a name.
- NBO charges and tables of a geometry other than the one shown are left out, like the other properties.
- **Compare MOs**: a cube file that cannot be read counts as missing and can be calculated again. The button said "All Cubes Ready" while the orbital was not drawn.
- **NMR**: with "Show all atom labels" ticked, the labels are drawn again after a change of the nucleus.

## 2.6.0 — 2026-12-26

### Added

- **Shift+click** on the MO Analysis, Atomic Charges, Dipole Moment and Thermochemistry buttons opens a second window, as it did on Forces and Select File.
- While Shift is held, these buttons show what they will open: **Density / ESP** (MO Analysis), **Convergence** (Forces), **Bond Analysis** (Atomic Charges), **Properties** (Dipole Moment), **Energy Components** (Thermochemistry) and **Select Dir** (Select File).
- **Analysis > Convergence Thresholds** opens the graph of the convergence criteria.

### Changed

- The buttons and the **Analysis** menu follow the order of a calculation: SCF, orbitals, charges, dipole, forces, optimization, frequencies, thermochemistry, TD-DFT, NMR.
- Shift acts on the buttons only. In the menus, **Select File** and **Forces** open their own window whether or not Shift is held.

## 2.5.5 — 2026-12-25

### Wrong results

- **Forces of an unfinished seminumerical Hessian** (2.5.4 and earlier): the gradient of the last displaced geometry was shown with the undisplaced structure (#78).
- **MO cubes** (2.5.4 and earlier): values below 1e-99 ran into the next column, so the cube of a large molecule could not be read, and the orbital shown before stayed in the view under the new name. Such values are now written as 0, and a cube that cannot be read clears the view and is reported.

### Fixed

- File > New with the trajectory window open brought the old molecule back (#77).
- An orbital of an earlier job could be drawn after its new calculation was cancelled.
- TD-DFT window: "Reset" ticked "Show sticks" without drawing them, and a band width below 807 cm-1 was widened when the unit was changed to eV.

## 2.5.4 — 2026-12-25

### Fixed

- Trajectory window: the box shown for the point under the mouse was cut off at the right and top edges of the graph, and lay behind the color bar of the 2D map. It now opens on the side where it fits, in front of the color bar.
- The box stayed open after the mouse had left the graph.
- Points on the frame of the 2D map showed their box only when touched from inside the frame.

Compiled from the release notes and git history. Dates are those of the GitHub releases. Bugs that gave wrong results are stated as such, with the versions they affected.

## 2.5.3 — 2026-12-25

### Improved

- Electron density, spin density and potential: a saved result is now reused until the new **Regenerate** button is pressed, as for the orbitals. Before, an update of the plugin or another grid setting calculated it again. The window shows the grid of the saved result, and says so when it is not the one entered. A result of another molecule, geometry or set of orbitals is still never shown: a repeated job of the same name is calculated anew.
- The potential is saved for every isovalue, in a file that ends with it (`<job>_potential_0.002.npz`, about 0.1 MB on the default grid), so going back to an earlier isovalue needs no calculation.
- The potential now has a density of its own (`<job>_potential_density.cube`), as its grid is set separately. Calculating the electron density on another grid no longer changes it.

### Fixed

- Cancelling the potential opened the message "Calculation failed: cancelled".
- A density stopped while it was written, by a full disk for example, replaced the saved one with a file that could not be read. The saved result now stays until the new one is complete.

## 2.5.2 — 2026-12-25

An audit of the whole plugin found 17 points, listed in issue 71. All are fixed here.

### Wrong results

- Jobs with PCM or SMD: the dipole moment shown was that of the molecule together with the charges on the cavity, which nearly cancel it: 0.06 D instead of 2.36 D for water in the test suite. It is now that of the molecule. Check dipole moments read from solvent jobs with 2.5.1 and earlier.
- Morokuma analysis: the energy shown was that of the last partial SCF. It is now that of the whole complex.
- `RUNTYP=FFIELD`: the energy shown was that of the last SCF in an applied field. It is now that without a field.
- `RUNTYP=GRADIENT` with `NUMGRD=.TRUE.` (such as CCSD(T)): the energy, the structure and the orbitals were those of the last displaced geometry. They are now those of the input structure.
- A `.log` and a `.out` of the same name in one folder shared their orbital cubes, so orbitals of one could be drawn for the other. Each now has its own folder, `<job>.log_cubes` and `<job>.out_cubes`. The folder is still `<job>_cubes` when there is only one.
- `parse` and `summary` commands: an orbital with an occupation close to 0 was taken as the HOMO.

### Changed

- **Orbitals are numbered from 1, as GAMESS prints them**, in the orbital table, the diagram, the names of cube files and the transitions of excited states. They were numbered from 0. MO 8 of the output was "7" in 2.5.1 and earlier. A cube file made before is not used for another orbital: the number inside the file is checked, and the cube is computed again. In the JSON output `id` is still counted from 0, but the transitions have GAMESS's numbers.

### Fixed

- More than 99 atoms: GAMESS prints two digits of the atom number in the orbital table, so in the JSON output the coefficients of atom 100 and later belonged to atoms 0, 1, 2, ... Figures were not affected.
- `NPRINT=3`: no charges were read.
- CIS with `HAMTYP=DETS`: no transitions were read. They are shown with their spin, and the multiplicity of each state is in the window, the report and the CSV.
- States without any oscillator strength (triplets, spin-flip): they could not be selected in the spectrum and were missing in the CSV.
- Frequencies computed only at the start of an optimization are announced as such.
- Optimizations of GAMESS versions up to 2010 had no trajectory, and their frequencies started with the 6 translations and rotations.
- Charges: colors and labels in the 3D view kept the previous method after another was chosen.
- Trajectory: the number of the step under the mouse was one too low.
- Files in UTF-16, as PowerShell writes them with `>`, were not recognised when opened from the main window.

### Verification

- For each point a job was run with GAMESS 2024 R2 or taken from the test suite, and what the plugin shows was compared with the numbers in the output: dipole moments of three solvent jobs (2.469682, 2.435038 and 2.360538 D), a numerical CCSD(T) gradient, a determinant CIS, `NPRINT=3`, and a row of 102 helium atoms for the atom numbers. For the old versions, two public outputs of GAMESS 2006 and 2010 were read (24 and 7 steps).
- These outputs are part of the tests now, except the two old ones. The values of the other sample outputs were compared before and after: only the dipole moments of the PCM jobs and the numbers in the transitions changed.
- The absorption curve in physical units (`ε`), as drawn and as exported to CSV, was compared over the whole band with a curve computed from the physical constants alone (CODATA 2018): the difference is below 0.03 % of the maximum. This is in the test suite, and the formulas are in the code.

## 2.5.1 — 2026-12-25

An audit of the ORCA Result Analyzer 6.5 was repeated on this plugin. Two of its twelve findings applied here.

### Wrong results

- (2.5.0) Density of states of geometry searches (`RUNTYP=OPTIMIZE`, `SADPOINT`): GAMESS prints the occupied and the first few virtual orbitals only, and the curve was drawn as zero above them. It now ends at the last printed level, the values above are empty in the CSV, and the window says so. The occupied part was right.

### Fixed

- (2.5.0) Density of states with a FWHM below about 0.05 eV: narrow levels fell between the points of the curve and had wrong heights.

### Verification

- The number of printed orbitals was compared with the size of the basis set for the 103 outputs of the test suite that list orbitals; 26 lists end early, all of them geometry searches.
- 41 outputs of optimizations, scans and IRC runs were cut at 14 places each, as in a running job. The orbitals shown were normalised at the structure shown, within 1e-3; at the start of a restarted IRC, within 5e-3, because GAMESS does not print the structure of that step.

## 2.5.0 — 2026-12-25

The new windows are in the `Analysis` menu. How the numbers were checked is described under Verification.

### Added

- `Electron Density / ESP`: isosurfaces of the electron density and the spin density, and the electrostatic potential mapped on the electron density. They are computed from the basis set and the occupied orbitals in the output. After MP2, coupled cluster or TD-DFT they are those of the SCF orbitals.
  - They are refused, with the reason, when an occupied orbital is missing (such as in the log of a running job) or when the orbitals are not normalised in the basis set at the structure shown, which is checked with analytic overlap integrals. Semi-empirical outputs, which print no basis set, have neither.
  - Isovalue, colors, opacity and grid are kept separately for each of the three, and saved.
  - The potential has the color maps of the Mapped Cube Viewer plugin (`jet_r` by default: red where negative), an adjustable range and `Fit to Surface`. Its lowest and highest values on the surface are given in a.u. and kcal/mol.
  - Effective core potentials are taken into account in the nuclear charges.
  - Cube files and potentials already computed are reused as long as the orbitals, the geometry, the grid and the plugin version are the same.
- Density of states from the orbital energies, with alpha and beta mirrored, adjustable broadening, and PNG and CSV export. It is the total one, not projected on atoms. It is not drawn after CASSCF, where the active orbitals have no energies.
- `Properties at Nuclei`: spin density, electron density, electrostatic potential, electric field and field gradient.
- `Spin-Orbit Coupling`: coupling constants between CI roots, and the spin-mixed states.
- `Solvation`: energy terms and settings of PCM and SMD.
- `Interaction Energy (EDA)`: LMOEDA, CMOEDA and Kitaura-Morokuma decompositions.
- `Properties` has tabs for the rotational constants, the quadrupole and octupole moments, and the polarizability and hyperpolarizability of `RUNTYP=TDHF`, `FFIELD` and `RAMAN`.

### Verification

Reference jobs were run for this release with GAMESS 2024 R2. All comparisons below are part of the test suite and run in CI.

What GAMESS prints is shown as printed. The tests compare it with numbers in the outputs: values at the nuclei, multipole moments, polarizabilities and hyperpolarizabilities, spin-orbit coupling, LMOEDA, CMOEDA, Kitaura-Morokuma, PCM and SMD.

The norms of the occupied orbitals are 1 within 1e-4 for each of the 100 outputs of the test suite that list orbitals and a basis set.

What the plugin computes itself is compared with GAMESS's own result for the same six molecules (H2CO, NH2, FeO, AgCl with effective core potentials, OH and O2; closed-shell, open-shell and ROHF), at every one of the 1,728 points of each grid:

| Quantity | Reference | Largest difference |
|---|---|---|
| Electron density, where above 1e-3 e/Bohr³ | `$ELDENS` grid | 1.0e-5 (relative) |
| Spin density (NH2, OH) | twice the sum of the punched alpha orbital densities, minus the total density | 6.9e-6 a.u. |
| Electrostatic potential | `$ELPOT` grid | 1.5e-4 a.u. close to a nucleus, where the potential is 25 a.u.; median below 3e-6 |

Where the density is below 1e-3 e/Bohr³, it differs by less than 1e-8 e/Bohr³. GAMESS writes no spin-density grid, hence the comparison through its orbitals.

## 2.4.1 — 2026-12-23

Checked against real GAMESS jobs run for this release.

### Wrong results

- **Hessians of excited states** (TD-DFT, spin-flip and MRSF TD-DFT, CIS) (up to 2.4.0): the thermal corrections were added to the SCF energy of the reference; the energy of the state that was differentiated (`IROOT`) is now used. Recheck enthalpies and Gibbs energies of such jobs.
- **TD-DFT, spin-flip and MRSF TD-DFT jobs that compute a gradient or hessian** (up to 2.4.0): the charges, bond orders and dipole were those of the excited state, beside the SCF energy of the ground state (the reference, for spin-flip and MRSF). They are now those of the SCF, as for CIS jobs. After an optimization, CIS included, GAMESS prints only the excited state's; they are shown marked with the number of their state.
- **Crossing points (`RUNTYP=MEX`)** (up to 2.4.0): the energy and <S**2> were those of the second state, and the multiplicity was that of the input, 1 when `MULT` was not given. All are now the first state's, like the energies of the steps.

### Fixed

- Charges of an SCF that did not converge were shown without a mark. The main window, the charge window, the properties window and `parse` now say so.

## 2.4.0 — 2026-12-23

Checked against real GAMESS jobs run for this release.

### Added

- A `RUNTYP=SURFACE` job opens in the trajectory window: a scan along one coordinate as a profile, a scan along two as a 2D energy map. Clicking a point shows its structure. The CSV export has a second coordinate column.
- `Graph Settings` in the trajectory window: title, axis labels, font and marker size, line and point colors, grid, energy limit, and for the map its colors, contour levels, line labels and swapped axes. Absolute/relative energy, log scale and unit moved there, and the X axis (Step / Coordinate / 2D Map) can be chosen. The graph options and the unit are remembered; the title and axis labels are not.
- `Unselect` hides the mark of the current step, so that the graph can be saved without it.
- Excited states of `CITYP=CIS` jobs, of TD-DFT on an unrestricted reference (with alpha/beta orbital contributions), of spin-flip and MRSF TD-DFT (energies counted from the lowest state found) and of EOM-CCSD jobs are read. A strength GAMESS did not print, as for spin-flip states and for EOM-CCSD without `CCPRPE=.T.`, shows as N/A.

### Wrong results

- **MP2 IRC** (up to 2.3.0): the saddle point was drawn with its Hartree-Fock energy, hundreds of millihartree above the MP2 path; it now has its MP2 energy. Without `TSENGY=.T.` GAMESS never computes the energy at the saddle point, and the energy of the first displaced structure was shown instead, for any method; the point is now left out.
- **RUNTYP=SURFACE** (up to 2.3.0): the starting geometry was shown with the energy and orbitals of the last surface point. The structure is now the last point's.
- **MP2 searches that start with a numerical hessian** (up to 2.3.0): the SCF energy, the energy components and the electronic energy added to the thermal corrections were those of the starting geometry, not of the located structure. Recheck enthalpies and Gibbs energies of such jobs.
- **Open-shell NBO** (up to 2.3.0): the NBO charges, the population table and electron counts were those of the alpha electrons alone instead of the totals, and the orbitals, hybrids, bond bending and E(2) table held only the beta set, so a radical's singly occupied orbital was missing. Totals are now read, and both spin sets are listed with a Spin column. The NAO table no longer shows the spin density as an energy.
- **Optimizations with numerical gradients** (`NUMGRD=.T.`, e.g. CCSD(T)) (up to 2.3.0): the SCF energy and the energy components were those of the last displaced geometry, not of the located structure.
- **Coupled-cluster hessians** (up to 2.3.0): the thermal corrections were added to the Hartree-Fock energy; the coupled-cluster energy is now used. Recheck enthalpies and Gibbs energies of such jobs.
- **Spin-flip and MRSF TD-DFT** (up to 2.3.0): <S**2> was that of the last excited state, not of the reference.
- **An SCF that did not converge** (up to 2.3.0) was shown with the energy 0; it now has none.
- **CIS jobs** (up to 2.3.0): the charges, bond orders and dipole were those of the excited state, beside the SCF energy of the ground state. They are now the ground state's.
- **Optimizations and saddle searches with `HESS=CALC`** (up to 2.3.0): the starting point (NSERCH 0) was missing from the trajectory.

### Fixed

- Trajectory window: on the log scale the lowest point had no mark.

## 2.3.0 — 2026-12-22

- Support selecting among multiple vibrational frequency blocks within a single GAMESS job (e.g. `RUNTYP=OPTIMIZE` / `SADPOINT` with `$STATPT HESS=CALC` + `HSSEND=.T.`, or `IHREP=N` including `IHREP=1`). `GAMESSParser.parse_frequencies()` now collects every `FREQUENCIES IN CM**-1` block into `data["frequency_sets"]` paired with its preceding geometry, step/final label, and isolated IR/Raman/normal-mode data while keeping `data["frequencies"]` pointing to the last block for backward compatibility.
- Add a `Frequency Set` selector (`QComboBox`) to `FrequencyDialog` when a job contains multiple frequency blocks; switching blocks updates the mode list, IR/Raman spectrum window, and maps 3D displacement vectors and animation onto that block's matching geometry (restoring the original geometry when the dialog closes).
- Text that only mentions the frequency header, such as a job title, is no longer read as an empty frequency block, and a running job whose last block has only its header shows the finished blocks instead of "No frequency data".
- IR and Raman columns show "-" when the block has no such spectrum, instead of 0.00.
- Frequency window: Play stays disabled in manual displacement mode when another mode is selected, and closing the window while it records a GIF stops the export instead of continuing to draw.
- **Wrong results** (up to 2.2.0): when one job runs NBO more than once, the NPA populations, Lewis totals, electron configurations and NAO table came from the first run and the charges from the last; all now come from the last run. For open-shell jobs the NBO charges came from the last spin table instead of the total one.
- **Wrong results** (up to 2.2.0): after rerunning a calculation under the same file name, the orbital cubes of the earlier run were shown. A cube older than the output is now computed again. Redo orbital pictures made after such a rerun.
- **Wrong results** (up to 2.2.0): enthalpy and Gibbs energy could combine the thermal correction of one geometry with the electronic energy of another, when an optimization went on after its last hessian or a numerical hessian followed an optimization. For an MP2 hessian the correction was added to the Hartree-Fock energy; it is now added to the MP2 energy.
- **Wrong results** (up to 2.2.0): CASSCF orbitals, for which GAMESS prints no energies, were shown at 0.000 eV. The table shows "-" and the energy diagram says there is nothing to draw.
- **Wrong results** (up to 2.2.0): charge and multiplicity of FMO jobs were always shown as the defaults.
- A transition state search that located its saddle point is shown as converged.
- IRC points keep their gradients for molecules of 18 atoms or more.
- Closing the trajectory window while it records a GIF stops the export instead of continuing to draw into the closed window.

## 2.2.0 — 2026-12-20

- Switch multi-orbital MO cube generation (`mo_engine.BatchCalcWorker`) to shared-basis evaluation (`BasisSetEngine.evaluate_mos_on_grid`) with chunk-level parallelism and memory-bounded orbital batching, and optimize `CubeWriter.write` bulk float formatting (100% byte-identical `.cube` output, ~3–3.5× faster than per-orbital threading and lower peak memory).
- Save and restore `Grid Resolution` (`grid_points`) and `Calc Boundary Margin` (`margin`) in MO visualization presets (existing presets without those keys remain compatible).

## 2.1.2 — 2026-12-20

- Wrap the GUI status label and shorten its imaginary-mode suffix to frequencies only (up to 3 modes, with the full list in a tooltip) so long status text no longer stretches the dialog horizontally.

## 2.1.1 — 2026-12-20

- Use MoleditPy's public bulk atom-coloring API (`context.get_3d_controller().set_atom_colors(...)`, available since MoleditPy 4.11.1) in Atomic Charges apply/reset instead of mutating private `_plugin_color_overrides` directly.

## 2.1.0 — 2026-12-20

- Parallelize multi-orbital MO cube generation (multi-selection in the MO dialog and multi-orbital compare batches) via `BatchCalcWorker` using `ThreadPoolExecutor` (`max_workers = min(orbitals, cpu_count)`). Single-orbital generation remains unchanged, `mo_engine.py` is untouched, and generated `.cube` files are byte-identical to sequential generation.

## 2.0.3 — 2026-12-16

- `PLUGIN_SUPPORTED_PYTHON_VERSION` is now `">=3.9"` (was `">=3.9, <3.15"`): the plugin no longer declares an upper Python bound, so the Plugin Installer stops warning on Python 3.15 and later. Metadata only; no code or behaviour changes.
- CI also runs the test suite on Python 3.15.

## 2.0.2 — 2026-12-15

- `mo_engine.py` is now the canonical MO evaluation engine shared byte-identically by the ORCA, Gaussian, GAMESS and Molden analyzers (spherical s–i core, Cartesian d–i in GAMESS print order, per-shell `cartesian` flag), replacing this plugin's drifted copy. GAMESS's component order is the canonical one, so no coefficient permutation was needed; the cube branding (`GAMESS Result Analyzer`) is assigned at the import site in `mo_analysis.py`. The first cube comment line now reads `GAMESS Result Analyzer Cube File:` (was `GAMESS Analyzer Cube File:`); the stamped second line is unchanged and cubes written by earlier versions still read back. Verified output-identical: every MO of the cc-pVQZ spherical/Cartesian reference jobs and `water_ccq_mo.out`, plus sampled MOs of the cc-pV5Z/cc-pV6Z jobs, evaluated on 2228 grid/random points before and after — max difference exactly 0. ([#53](https://github.com/HiroYokoyama/moleditpy_gamess_result_analyzer/issues/53))

## 2.0.1 — 2026-12-14

- Added `CITATION.cff` naming Hiromichi Yokoyama as the sole author, so the Zenodo record for this release carries correct creator metadata. Metadata only, plus the test-file renames already on main; no functional changes.

## 2.0.0 — 2026-12-13

Verified correctness milestone release. Code and behaviour are identical to `1.8.0` (no new breaking changes); the major version marks the completion of the full correctness audit, PySCF 2.15.1 cross-program verification, and Cartesian `s`–`i` orbital support across the `1.6.0`–`1.8.0` series.

Users upgrading from `1.x` versions earlier than `1.6.2` should review the **Wrong results** entries below (especially unconverged optimization/DRC/IRC/MEX geometry and orbital matching, broken-symmetry singlet `<S**2>`, nm TD-DFT spectrum clipping and 6-decimal state values, and stale NMR merge protection) and regenerate affected cubes, figures, or exports.

## 1.8.0 — 2026-12-12

- **Cartesian h (`l=5`) and i (`l=6`) shells in the MO window.** Basis sets up to i functions (`cc-pV5Z` / `GBASIS=CC5` and `cc-pV6Z` / `GBASIS=CC6`) are now parsed and rendered in 3D. GAMESS's five-letter h labels (`XXXXX…YYZZX`) and digit-bearing i labels (`X6…X2Y2Z2`), which overwrite the atom-number columns in the MO table, are associated with their atom, and all 21 h and 28 i Cartesian components are verified by analytic `C^T S C = I` across `cc-pV5Z`, `cc-pV6Z` and Pople `L` (`SP`) jobs (`tests/test_mo_reference_gamess_high_l.py`). Shells beyond i (`l >= 7`) raise `UnsupportedBasisError`.
- New cross-check of the MO dialog's orbitals against PySCF 2.15.1 run at the same level and geometry (`tests/test_pyscf_reference_gamess.py`, data and generating scripts in `tests/sample_outputs/pyscf_reference/`, which CI reads without PySCF). Every orbital is compared at 2000 points: H2O RHF/cc-pVQZ spherical (115 MOs) and Cartesian (140), max residual 1.7e-5 and 2.2e-5; triplet CH2 UHF/cc-pVTZ (2 x 58), 3.6e-5, and ROHF (58, by occupation subspace), 3.3e-6; HI B3LYP (VWN5)/def2-TZVP with the def2 ECP (56), 1.0e-4. Hartree-Fock energies agree to 5e-11 Eh, HI's to 2.5e-7 Eh. The Hartree-Fock residuals are GAMESS's 6-decimal coefficient print (with the .dat's nine-digit vectors: 1e-7 or less). No code change was needed.

## 1.7.0 — 2026-12-12

- Raman depolarization ratios of `RUNTYP=RAMAN` jobs are shown in the Vibrational Frequencies list, in a "Depol. ratio" column next to the Raman activity, and in the Raman stick export, as GAMESS prints them in its `DEPOLARIZATION:` row (3 decimals). Only vibrations are listed, as before: in `water_raman.out` modes 7, 8 and 9 read 0.530, 0.183 and 0.750, and the translations and rotations GAMESS prints beside them (modes 1–6, including a 0.499) are left out. The column appears only for jobs that print the row, and `parse --json` carries the ratio as `depolarization` in each frequency entry. ([#47](https://github.com/HiroYokoyama/moleditpy_gamess_result_analyzer/issues/47))

## 1.6.2 — 2026-12-12

- **Wrong results, all versions to 1.6.1: an IRC showed the saddle point's orbitals, charges, bond orders and dipole on its last point.** The structure and SCF energy were those of the last IRC point (-91.5878383864 Eh in `hcn_irc.out`), while the MO table, Mulliken/Lowdin charges, Mayer bond orders and dipole (1.200 D) came from the saddle point (-91.5648510305 Eh). GAMESS prints only the converged orbitals for each IRC point; they are now read, so HOMO/LUMO read -10.898/5.355 eV (GAMESS: -10.899/5.355) instead of -10.787/6.642 eV, and the charges, bond orders and dipole, which GAMESS does not print for that point, are no longer shown. **Regenerate cube files, energy diagrams and charge, bond or dipole figures made from IRC runs.** ([#43](https://github.com/HiroYokoyama/moleditpy_gamess_result_analyzer/issues/43))
- **Wrong results, 0.3.0 to 1.6.1: a MEX search showed the starting geometry's properties on the crossing point.** The dipole (2.217 D), charges, bond orders and orbitals (HOMO/LUMO shown as -10.082/1.918 eV) belong to the second state at the input geometry, before the first search step, but were shown on the converged crossing geometry, whose last SCF printed HOMO/LUMO -11.605/1.597 eV. GAMESS prints none of these at the crossing point, so they are now left out. From 1.6.0 the job also reported <S\*\*2> = 2.000 of the first (triplet ROHF) state next to the second (singlet RHF) state's energy; <S\*\*2> is now read only from the SCF whose energy is shown. **Discard charges, dipoles, orbitals and cube files taken from MEX runs.** ([#44](https://github.com/HiroYokoyama/moleditpy_gamess_result_analyzer/issues/44))
- **Atom numbers were shown from 0, all versions to 1.6.1, while GAMESS numbers atoms from 1.** The charge table and its CSV (Idx/Index), the NMR table, merged-peak rows, spectrum labels, 3D labels and the stick-spectrum CSV's AtomIndices, the Mayer bond-order table and the NBO detail popup (which printed GAMESS's heading `(O  1- H  2)` above "O 0" and "H 1") were one lower than the log and than the Forces table. In `water_rhf_mo.out` the oxygen read 0 and the hydrogens 1 and 2. They now carry GAMESS's numbers; the parsed `atom_idx` values are unchanged. **Recheck any atom numbers copied from these tables or exports.** ([#45](https://github.com/HiroYokoyama/moleditpy_gamess_result_analyzer/issues/45))
- A test of the Forces window left a `settings.json` in the package directory.
- New reference tests against real GAMESS output: triplet CH2 with UHF and ROHF (`tests/test_mo_reference_gamess_open_shell.py`; C^T S C of the .dat orbitals within 3.3e-8 of the identity), and HI with an effective core potential (`tests/test_mo_reference_gamess_ecp.py`; the renormalized basis is read correctly, and the LUMO matches ORCA's for the same molecule to 1-cos 5.2e-7). No code change was needed.

## 1.6.1 — 2026-12-12

- Coordinates printed in Bohr (single points and other jobs without an Angstrom geometry, the first structure, scans and `$FMOXYZ` in Bohr) were converted with 0.52917721067 rather than GAMESS's own 0.52917724924, so the structure came out 7.3e-8 smaller than GAMESS's (H x 0.75695027 Å against the input's 0.75695033 Å), and the MO engine, which converts back with 0.529177249, placed every basis function that much closer to the origin. The orbitals drawn change by far less than anything visible; C^T S C of the cc-pVQZ reference moves from 4.54e-6 to 3.90e-6 (Cartesian run). The parser now uses the engine's 0.529177249, GAMESS's factor to nine digits. ([#41](https://github.com/HiroYokoyama/moleditpy_gamess_result_analyzer/issues/41))

## 1.6.0 — 2026-12-12

Correctness release.

- **Wrong results, 1.5.3 and earlier: a geometry search that ended unconverged showed a structure GAMESS never computed.** The structure, the `xyz` command's final structure and the basis-function centres were the "next predicted" coordinates printed after the failure, while the energy and orbitals belong to the last computed point (0.017 Å apart for oxygen in the failed water sample). They are now the last computed point. **Regenerate cube files and figures made from unconverged optimizations.** ([#27](https://github.com/HiroYokoyama/moleditpy_gamess_result_analyzer/issues/27))
- **Wrong results, 0.3.0 to 1.5.3: a DRC's final structure was its starting point**, while its final energy and orbitals belong to its last point (O–H 0.958 Å instead of 1.007 Å in the water DRC sample). The structure and the basis centres now follow the last point. **Regenerate cube files and figures made from DRC runs.** ([#28](https://github.com/HiroYokoyama/moleditpy_gamess_result_analyzer/issues/28))
- **Wrong results, 1.5.3 and earlier: <S\*\*2> was dropped whenever the job's multiplicity was 1**, so a broken-symmetry UHF singlet (for example <S\*\*2> = 1.012, all of it contamination) reported none. It is now read for every job, and the ideal value follows the `SPIN SZ` printed with it, so the triplet state of a MEX search reads 2.0 against an ideal of 2.0. ([#29](https://github.com/HiroYokoyama/moleditpy_gamess_result_analyzer/issues/29))
- **Wrong results, 1.5.3 and earlier: a merged-peaks file left from an earlier result with the same name could average different nuclei** (a carbon and a hydrogen gave a 2H peak at -58.80 ppm) or count atoms the molecule does not have. Groups that do not match the result's atoms are now ignored and logged. **Recheck NMR tables, integrals and exports made next to an older `-nmr_peak_info.json`.** ([#30](https://github.com/HiroYokoyama/moleditpy_gamess_result_analyzer/issues/30))
- **Wrong results, 1.5.3 and earlier: TD-DFT spectra in nm were cut off on screen and in the CSV export**, because the range used a fixed 50 nm margin while the bands are broadened in cm-1 (a 700 nm state with 3000 cm-1 FWHM was cut at 69% and 76% of its height). The range is now computed in cm-1. **Re-export TD-DFT spectra in nm.** ([#31](https://github.com/HiroYokoyama/moleditpy_gamess_result_analyzer/issues/31))
- **Wrong results, 1.5.3 and earlier: TD-DFT energies and oscillator strengths were read from the rounded summary table** (3 decimals in eV, 4 for f), so f = 0.001543 read as 0.0015 and a band with f below 0.00005 read as zero. They now come from each state's own block, with 6 decimals. **Re-plot or re-export TD-DFT spectra that include weak bands.** ([#32](https://github.com/HiroYokoyama/moleditpy_gamess_result_analyzer/issues/32))
- **IR and Raman bands were drawn √2 narrower than the Sigma setting** (the default 20 cm-1 drew a 33.3 cm-1 FWHM instead of 47.1 cm-1). Sigma is now the Gaussian standard deviation, so bands are √2 wider than before at the same setting. ([#33](https://github.com/HiroYokoyama/moleditpy_gamess_result_analyzer/issues/33))
- The convergence graph showed "No convergence data" and its CSV had empty columns for every GAMESS optimization, because GAMESS names its criteria "Maximum Gradient" and "RMS Gradient". ([#34](https://github.com/HiroYokoyama/moleditpy_gamess_result_analyzer/issues/34))
- The Forces window called the final structure of an unconverged optimization "optimized", and could draw another step's gradient and criteria on a final geometry that was never evaluated. ([#35](https://github.com/HiroYokoyama/moleditpy_gamess_result_analyzer/issues/35))
- The Properties window labelled the SCF energy "Final Single Point Energy", also for MP2 and coupled-cluster jobs, and reported every single point as "Converged: No". It now reads "SCF Energy", and "Optimization converged" appears only for optimizations. ([#36](https://github.com/HiroYokoyama/moleditpy_gamess_result_analyzer/issues/36))
- The energy diagram picked the wrong HOMO and LUMO with fractional occupations (GVB pairs, MCSCF natural orbitals), from 0.3.0; it now uses the MO table's 0.1 threshold. ([#37](https://github.com/HiroYokoyama/moleditpy_gamess_result_analyzer/issues/37))
- The TD-DFT broadening box rounded eV values to 2 decimals (3000 cm⁻¹ became 2984 cm⁻¹). ([#38](https://github.com/HiroYokoyama/moleditpy_gamess_result_analyzer/issues/38))
- The MO table converted Hartree to eV with 27.2114 instead of CODATA 27.211386, visible only for deep core levels. ([#39](https://github.com/HiroYokoyama/moleditpy_gamess_result_analyzer/issues/39))
- The pure d(x²−y²) basis function had a norm of 0.9999991 instead of 1, from a 6-digit coefficient; too small to see.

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
