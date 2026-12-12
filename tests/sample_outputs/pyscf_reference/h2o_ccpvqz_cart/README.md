# PySCF reference: H2O RHF/cc-pVQZ, Cartesian

GAMESS job: `mo_reference/gamess_h2o/h2o_ccpvqz_cart.out` (ISPHER=-1, 140 MOs
over 140 Cartesian AOs, including Cartesian g).

PySCF 2.15.1: `scf.RHF`, basis `cc-pvqz`, cart=True, conv_tol 1e-11.

Measured: all 140 MOs, max residual 2.19e-5, median 1.9e-6; orbital energies
within 5.0e-5 Eh; E(PySCF) - E(GAMESS) = 2.3e-11 Eh. Test tolerances:
residual 5e-5, energy 1e-9 Eh, orbital energies 1e-4 Eh.

Files: `make_h2o_ccpvqz_cart.py` (regenerates `h2o_ccpvqz_cart.npz`; needs PySCF, uses the shared
`../pyscf_make_common.py` and the plugin parser), `h2o_ccpvqz_cart.npz` (compressed numpy
archive: `points_bohr` 2000 x 3, `values_<set>` 2000 x n_MO float32,
`mo_energy_<set>`, `mo_occ_<set>`, `e_tot`, `atoms`, `coords_bohr`, `sets`,
`method`, `basis`, `ecp`, `cart`, `grid`, `pyscf_version`, `source_log`).

Points: 1200 atom-centred (radius log-uniform 0.005-8 bohr, split evenly
over the atoms) plus 800 uniform in the molecule's box +-6 bohr, seed
20261212. Geometry: the plugin's parsed coordinates divided by the MO
engine's 0.529177249, given to PySCF in Bohr, so both sides share the
basis centres exactly.

Regenerate (PySCF installed, from any directory):

    OMP_NUM_THREADS=1 python3 tests/sample_outputs/pyscf_reference/h2o_ccpvqz_cart/make_h2o_ccpvqz_cart.py

Checked by `tests/test_pyscf_reference_gamess.py`, which needs only numpy.
Residual: each orbital the plugin draws (parser -> MODialog.get_engine ->
BasisSetEngine.evaluate_mo_on_grid) is least-squares fitted with the PySCF
orbitals within 2e-3 Eh of GAMESS's printed orbital energy;
residual = |fit - plugin| / |plugin| over the points.
