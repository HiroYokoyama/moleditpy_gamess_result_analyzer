# PySCF reference: triplet CH2 ROHF/cc-pVTZ

GAMESS job: `mo_reference/gamess_ch2_triplet/ch2_triplet_rohf.out.gz`
(ISPHER=1, 58 MOs: 3 doubly, 2 singly occupied).

PySCF 2.15.1: `scf.ROHF`, basis `cc-pvtz`, spin=2, cart=False, conv_tol
1e-11.

ROHF orbitals within the doubly, singly and unoccupied spaces are not
unique and the two programs canonicalize them differently, so each GAMESS
orbital is fitted with the PySCF subspace of its own occupation, not an
energy block, and orbital energies are not compared.

Measured: all 58 MOs, max residual 3.31e-6, median 2.8e-7; with the .dat
vectors: 3.9e-8. E(PySCF) - E(GAMESS) = 4.5e-11 Eh. Test tolerances:
residual 1e-5, .dat residual 1e-6, energy 1e-9 Eh.

Files: `make_ch2_triplet_rohf.py` (regenerates `ch2_triplet_rohf.npz`; needs PySCF, uses the shared
`../pyscf_make_common.py` and the plugin parser), `ch2_triplet_rohf.npz` (compressed numpy
archive: `points_bohr` 2000 x 3, `values_<set>` 2000 x n_MO float32,
`mo_energy_<set>`, `mo_occ_<set>`, `e_tot`, `atoms`, `coords_bohr`, `sets`,
`method`, `basis`, `ecp`, `cart`, `grid`, `pyscf_version`, `source_log`).

Points: 1200 atom-centred (radius log-uniform 0.005-8 bohr, split evenly
over the atoms) plus 800 uniform in the molecule's box +-6 bohr, seed
20261212. Geometry: the plugin's parsed coordinates divided by the MO
engine's 0.529177249, given to PySCF in Bohr, so both sides share the
basis centres exactly.

Regenerate (PySCF installed, from any directory):

    OMP_NUM_THREADS=1 python3 tests/sample_outputs/pyscf_reference/ch2_triplet_rohf/make_ch2_triplet_rohf.py

Checked by `tests/test_pyscf_reference_gamess.py`, which needs only numpy.
Residual: each orbital the plugin draws (parser -> MODialog.get_engine ->
BasisSetEngine.evaluate_mo_on_grid) is least-squares fitted with the PySCF
orbitals within 2e-3 Eh of GAMESS's printed orbital energy;
residual = |fit - plugin| / |plugin| over the points.
