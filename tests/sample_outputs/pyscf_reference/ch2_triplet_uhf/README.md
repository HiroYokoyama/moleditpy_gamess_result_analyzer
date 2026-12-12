# PySCF reference: triplet CH2 UHF/cc-pVTZ

GAMESS job: `mo_reference/gamess_ch2_triplet/ch2_triplet_uhf.out.gz`
(ISPHER=1, 58 alpha and 58 beta MOs).

PySCF 2.15.1: `scf.UHF`, basis `cc-pvtz`, spin=2, cart=False, conv_tol
1e-11; same state (<S**2> 2.016 in both).

Measured: all 2 x 58 MOs, max residual 3.55e-5 (alpha) and 3.19e-5 (beta),
median 1.4e-6; with the job's .dat vectors (nine digits) through the same
engine instead of the log's 6-decimal ones: 9.9e-8. Orbital energies within
4.9e-5 Eh; E(PySCF) - E(GAMESS) = 2.4e-11 Eh. Test tolerances: residual
1e-4, .dat residual 1e-6, energy 1e-9 Eh, orbital energies 1e-4 Eh.

Files: `make_ch2_triplet_uhf.py` (regenerates `ch2_triplet_uhf.npz`; needs PySCF, uses the shared
`../pyscf_make_common.py` and the plugin parser), `ch2_triplet_uhf.npz` (compressed numpy
archive: `points_bohr` 2000 x 3, `values_<set>` 2000 x n_MO float32,
`mo_energy_<set>`, `mo_occ_<set>`, `e_tot`, `atoms`, `coords_bohr`, `sets`,
`method`, `basis`, `ecp`, `cart`, `grid`, `pyscf_version`, `source_log`).

Points: 1200 atom-centred (radius log-uniform 0.005-8 bohr, split evenly
over the atoms) plus 800 uniform in the molecule's box +-6 bohr, seed
20261212. Geometry: the plugin's parsed coordinates divided by the MO
engine's 0.529177249, given to PySCF in Bohr, so both sides share the
basis centres exactly.

Regenerate (PySCF installed, from any directory):

    OMP_NUM_THREADS=1 python3 tests/sample_outputs/pyscf_reference/ch2_triplet_uhf/make_ch2_triplet_uhf.py

Checked by `tests/test_pyscf_reference_gamess.py`, which needs only numpy.
Residual: each orbital the plugin draws (parser -> MODialog.get_engine ->
BasisSetEngine.evaluate_mo_on_grid) is least-squares fitted with the PySCF
orbitals within 2e-3 Eh of GAMESS's printed orbital energy;
residual = |fit - plugin| / |plugin| over the points.
