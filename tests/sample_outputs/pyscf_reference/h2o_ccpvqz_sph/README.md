# PySCF reference: H2O RHF/cc-pVQZ, spherical

GAMESS job: `mo_reference/gamess_h2o/h2o_ccpvqz_sph.out` (ISPHER=1, 115 MOs).

PySCF 2.15.1: `scf.RHF`, basis `cc-pvqz`, cart=False, conv_tol 1e-11.

Measured: all 115 MOs, max residual 1.68e-5, median 1.9e-6 (GAMESS prints
coefficients with 6 decimals); orbital energies within 4.9e-5 Eh (4-decimal
print); E(PySCF) - E(GAMESS) = -3.5e-11 Eh. Test tolerances: residual 5e-5,
energy 1e-9 Eh, orbital energies 1e-4 Eh.

Files: `make_h2o_ccpvqz_sph.py` (regenerates `h2o_ccpvqz_sph.npz`; needs PySCF, uses the shared
`../pyscf_make_common.py` and the plugin parser), `h2o_ccpvqz_sph.npz` (compressed numpy
archive: `points_bohr` 2000 x 3, `values_<set>` 2000 x n_MO float32,
`mo_energy_<set>`, `mo_occ_<set>`, `e_tot`, `atoms`, `coords_bohr`, `sets`,
`method`, `basis`, `ecp`, `cart`, `grid`, `pyscf_version`, `source_log`).

Points: 1200 atom-centred (radius log-uniform 0.005-8 bohr, split evenly
over the atoms) plus 800 uniform in the molecule's box +-6 bohr, seed
20261212. Geometry: the plugin's parsed coordinates divided by the MO
engine's 0.529177249, given to PySCF in Bohr, so both sides share the
basis centres exactly.

Regenerate (PySCF installed, from any directory):

    OMP_NUM_THREADS=1 python3 tests/sample_outputs/pyscf_reference/h2o_ccpvqz_sph/make_h2o_ccpvqz_sph.py

Checked by `tests/test_pyscf_reference_gamess.py`, which needs only numpy.
Residual: each orbital the plugin draws (parser -> MODialog.get_engine ->
BasisSetEngine.evaluate_mo_on_grid) is least-squares fitted with the PySCF
orbitals within 2e-3 Eh of GAMESS's printed orbital energy;
residual = |fit - plugin| / |plugin| over the points.
