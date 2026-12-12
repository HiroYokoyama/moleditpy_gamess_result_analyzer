# PySCF reference: HI R-B3LYP/def2-TZVP with the def2 ECP

GAMESS job: `mo_reference/gamess_hi_ecp/hi_ecp_gamess.out.gz` (ISPHER=1,
56 MOs, 28 core electrons of I in the ECP).

PySCF 2.15.1: `dft.RKS`, xc `B3LYP5`, basis `def2-tzvp`, ecp
`{"I": "def2-tzvp"}`, grid `atom_grid=(99, 590)`, conv_tol 1e-11.
GAMESS's B3LYP is the VWN5 one (its log: "CORRELATION FUNCTIONAL=LYP88&VWN5",
grid 96 x 302); PySCF's plain `B3LYP` is libxc's VWN-RPA (Gaussian) flavour,
so `B3LYP5` is the match.

Close to a self-check for the basis: the GAMESS input's def2-TZVP and ECP
were written from PySCF's own basis data. The ECP integrals, the DFT and
the plugin's reading of the log are independent.

Measured: all 56 MOs (18 degenerate pi pairs fitted as pairs), max residual
9.99e-5, median 3.1e-6; the .dat vectors give the same 9.9e-5, and the
worst orbitals stay within 1e-5 of it with PySCF grids (96, 302) or
(200, 974), so this is the two programs' DFT/ECP integration (GAMESS's
grid integrates 26.0000010 electrons), not the coefficient print. Orbital
energies within 1.7e-4 Eh; E(PySCF) - E(GAMESS) = -2.54e-7 Eh. Test
tolerances: residual 3e-4, energy 1e-6 Eh, orbital energies 5e-4 Eh.

Files: `make_hi_ecp.py` (regenerates `hi_ecp.npz`; needs PySCF, uses the shared
`../pyscf_make_common.py` and the plugin parser), `hi_ecp.npz` (compressed numpy
archive: `points_bohr` 2000 x 3, `values_<set>` 2000 x n_MO float32,
`mo_energy_<set>`, `mo_occ_<set>`, `e_tot`, `atoms`, `coords_bohr`, `sets`,
`method`, `basis`, `ecp`, `cart`, `grid`, `pyscf_version`, `source_log`).

Points: 1200 atom-centred (radius log-uniform 0.005-8 bohr, split evenly
over the atoms) plus 800 uniform in the molecule's box +-6 bohr, seed
20261212. Geometry: the plugin's parsed coordinates divided by the MO
engine's 0.529177249, given to PySCF in Bohr, so both sides share the
basis centres exactly.

Regenerate (PySCF installed, from any directory):

    OMP_NUM_THREADS=1 python3 tests/sample_outputs/pyscf_reference/hi_ecp/make_hi_ecp.py

Checked by `tests/test_pyscf_reference_gamess.py`, which needs only numpy.
Residual: each orbital the plugin draws (parser -> MODialog.get_engine ->
BasisSetEngine.evaluate_mo_on_grid) is least-squares fitted with the PySCF
orbitals within 2e-3 Eh of GAMESS's printed orbital energy;
residual = |fit - plugin| / |plugin| over the points.
