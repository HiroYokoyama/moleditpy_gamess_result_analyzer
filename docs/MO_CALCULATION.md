# How Molecular Orbitals Are Evaluated

Reference for `gamess_result_analyzer/mo_engine.py`, which evaluates molecular orbitals parsed from GAMESS `.out`/`.log` (and `.dat`) outputs on a 3-D grid and writes Gaussian `.cube` files.

The goal is that anyone changing the MO engine or parser can verify correctness numerically against independent references rather than by eye — see [Verification and reference agreement](#5-verification-and-reference-agreement-s-through-i).

## 1. Overview and supported shells

A molecular orbital is evaluated as a linear combination of atom-centred contracted Gaussian basis functions:

```
psi_i(r) = sum_mu  C[mu][i] * phi_mu(r)
```

`C` comes from GAMESS's `EIGENVECTORS` / `MOLECULAR ORBITALS` table (`parser_electronic.parse_mo_coeffs`), and each `phi_mu` is a contracted Gaussian built from the `ATOMIC BASIS SET` block (`parser_electronic.parse_basis_set`). `BasisSetEngine.evaluate_mo_on_grid` evaluates `psi_i(r)` over the 3-D grid.

### Supported shell types (`S` through `I`)

GAMESS always prints MO coefficients in the **Cartesian** AO basis — even when `ISPHER=1` is set (which removes contaminant combinations from the MO count while keeping Cartesian AO rows). `_precompute_shells` folds contraction coefficients, primitive normalizations, and angular weights into one coefficient array per component:

| `type` | Shell | Count | Order (GAMESS Cartesian print order) |
|---|---|---|---|
| 0 | S | 1 | — |
| 1 | P | 3 | `X, Y, Z` |
| 2 | D (Cartesian) | 6 | `XX, YY, ZZ, XY, XZ, YZ` |
| 3 | F (Cartesian) | 10 | `XXX, YYY, ZZZ, XXY, XXZ, YYX, YYZ, ZZX, ZZY, XYZ` |
| 4 | G (Cartesian) | 15 | `XXXX, YYYY, ZZZZ, XXXY, XXXZ, YYYX, YYYZ, ZZZX, ZZZY, XXYY, XXZZ, YYZZ, XXYZ, YYXZ, ZZXY` |
| 5 | H (Cartesian) | 21 | `XXXXX, YYYYY, ZZZZZ, XXXXY, …, YYZZX` |
| 6 | I (Cartesian) | 28 | `X6, Y6, Z6, X5Y, …, X2Y2Z2` |

`L` (`SP`) shells are split into one `S` shell and one `P` shell. Each Cartesian function is unit-normalized on its own (`XX` and `XY` both have norm 1). Spherical definitions (`S` through `I`, order `m = 0, +1, −1, …`) are also retained in `mo_engine.py` for parity with the sibling analyzers.

### Refusing unsupported basis sets

Shells beyond `I` (`K` and higher, `l >= 7`) are not supported:

- `_precompute_shells` raises `UnsupportedBasisError` instead of skipping the shell (skipping leaves `start_idx` misaligned and silently shifts every later MO coefficient).
- `mo_analysis` also checks `len(coeffs) == engine.n_basis` and refuses mismatches with an explicit dialog rather than silently truncating the vector.

## 2. Mathematical formulation

### Cartesian Gaussian primitives

A Cartesian Gaussian primitive of angular momentum `(l, m, n)` with `L = l + m + n` is

```
g(r) = N(alpha, l, m, n) * x^l y^m z^n * exp(-alpha * r^2)
```

`_normalization_prefactor` computes `N` so that `integral |g|^2 dV = 1`:

```
N = (2*alpha/pi)^(3/4) * sqrt( (8*alpha)^L * l! m! n! / ((2l)! (2m)! (2n)!) )
```

equivalent to `(2*alpha/pi)^(3/4) * (4*alpha)^(L/2) / sqrt((2l-1)!! (2m-1)!! (2n-1)!!)`. Because `N` depends on how `L` is split across axes (e.g. `N(0,0,3) / N(2,0,1) = 1 / sqrt(5)`), each Cartesian component carries its own per-primitive normalization.

### Spherical solid harmonics (`_build_sph_defs`)

For spherical definitions (`d` through `i`), `_build_sph_defs` divides raw real-solid-harmonic polynomial coefficients by `N_cart_part(l, m, n)` and normalizes against the closed-form intra-shell overlap `_angular_overlap`:

```
S(a, b) = 2^L * (A-1)!! (B-1)!! (C-1)!! * N_cart_part(a) * N_cart_part(b)
```

where `A = a_x + b_x` (zero if any of `A, B, C` is odd). The `d` table uses exact `np.sqrt(3) / 2` for `d(x^2-y^2)`.

## 3. GAMESS-specific conventions

### Numberless 8-column `h` and `i` AO labels

GAMESS allocates 8 columns for the atom number + AO label in the MO table. Five-letter `h` labels (`XXXXX…YYZZX`) and compact digit-bearing `i` labels (`X6, X5Y, …, X2Y2Z2`) leave no room for the atom number column. `_MO_ROW` and `_row_atom` in `parser_electronic.py` recognize these numberless rows and inherit the atom index of the preceding row on the same element symbol.

### Shell centres and final geometry

Each shell is centred on `data["coords"]`, which must match the geometry at which the printed orbitals were computed:

- **Unconverged optimizations**: GAMESS prints `"THE NEXT PREDICTED SET OF COORDINATES FOLLOWS. THEIR ENERGY AND GRADIENT IS UNKNOWN"` after failure. That predicted table is skipped so shells sit on the last computed point.
- **DRC trajectories**: GAMESS prints final orbitals at the last DRC step, so `data["coords"]` and shell centres follow the last step rather than the starting geometry.
- **IRC and MEX runs**: Orbitals, charges, bond orders, and dipoles printed at an earlier saddle point or starting geometry are never attached to a different final point where GAMESS did not print them.

## 4. Grid and cube output

- `CalcWorker` builds a padded bounding box around the molecule, evaluates the MO on it, and writes a Gaussian `.cube` file in **Bohr** (Z-fastest / C order; `vis._build_grid` reshapes to X-fastest / F order for PyVista `StructuredGrid`).
- Every Bohr ↔ Angstrom conversion across `parser_structure.py`, `mo_engine.py`, `mo_analysis.get_engine`, and `vis.py` uses `0.529177249` (matching GAMESS's `0.52917724924` to 9 digits).
- A negative voxel count on the `NX` line indicates Angstrom grid spacing; `vis._build_grid` honours that flag rather than converting unconditionally.

## 5. Verification and reference agreement (`s` through `i`)

Changes to basis functions or MO parsing must be verified numerically, never by eye:

1. **Angular shape (`tests/test_mo_engine.py`)**: Every spherical component (`d` through `i`) is compared against `scipy.special.sph_harm_y` on random unit vectors (cosine similarity = `1.000000`).
2. **Exact normalization (`tests/test_mo_engine.py`, `tests/test_port_gamess.py`)**: Quadrature check plus closed-form `_angular_overlap` check to `1e-12`.
3. **Closed-form nodal cones (`tests/test_mo_engine.py`)**: `f(z^3)` at `39.23°` and `g(z^4)` at `30.56°` and `70.12°`.
4. **Analytic `C^T S C = I` and PySCF cross-checks (`tests/test_mo_reference_gamess*.py`, `tests/test_pyscf_reference_gamess.py`)**:

| Job | Basis / shells | Cartesian AOs / MOs | `max \|C^T S C - I\|` | Cross-program grid check |
|---|---|---|---|---|
| `gamess_h2o` | `cc-pVQZ` (`ISPHER=1` & Cart, `d`–`g`) | 140 / 115, 140 / 140 | `<= 3.9e-6` | PySCF 2.15.1 max residual `1.7e-5` / `2.2e-5` |
| `ch2_triplet` (UHF & ROHF) | `cc-pVTZ` (open-shell) | 58 / 58 | `3.3e-8` (`.dat`) | PySCF 2.15.1 `3.6e-5` (UHF) / `3.3e-6` (ROHF) |
| `hi_ecp` | `def2-TZVP` + def2 ECP (B3LYP) | 56 / 56 | `< 1e-5` | PySCF 2.15.1 `1.0e-4`; ORCA LUMO `1-cos = 5.2e-7` |
| `gms_h2o_631gd` / `gms_ch2t_631gd_uhf` | `6-31G(d)` Pople `L` (`SP`) + `6D` (RHF & UHF) | 19 / 19 | `1.9e-6` – `2.7e-6` | — |
| `gms_h2o_6311pg2df2p` | `6-311+G(2df,2p)` `L` + `ISPHER=1` | 57 / 52 | `3.4e-6` | — |
| `gms_h2o_ccpv5z` | `cc-pV5Z` (`GBASIS=CC5`, `21H` `XXXXX…YYZZX`) | 266 / 201 | `6.3e-6` | — |
| `gms_h2o_ccpv6z` | `cc-pV6Z` (`GBASIS=CC6`, `21H` + `28I` `X6…X2Y2Z2`) | 462 / 322 | `5.0e-6` | — |

All deviations sit at the rounding floor of GAMESS's 6-decimal MO table print (and `< 1e-7` with `.dat` 9-digit vectors).

## 6. Historical bugs

Recorded so regressions in subtle, visually plausible failure modes stay visible:

- **Numberless `h` and `i` MO table rows (fixed in 1.8.0)**: Five-letter `h` labels and digit-bearing `i` labels overwrite the atom-number column, causing the old regex to truncate the MO table at the first `h` or `i` function.
- **IRC and MEX geometry/orbital mismatch (fixed in 1.6.2)**: IRC runs showed the saddle point's orbitals, charges, bond orders, and dipole on the last IRC point; MEX searches showed the starting geometry's properties on the converged crossing point.
- **Bohr-to-Angstrom constant mismatch (fixed in 1.6.1, #41)**: Logs printed in Bohr were converted with `0.52917721067` instead of `0.529177249`, scaling the molecule by `7.3e-8` (`C^T S C` on Cartesian `cc-pVQZ` moved from `4.54e-6` to `3.90e-6`).
- **Unconverged optimization & DRC shell centres (fixed in 1.6.0, #27/#28)**: Unconverged optimizations placed basis functions on the uncomputed "next predicted" coordinates (`0.017 Å` off on oxygen); DRCs placed them on the starting geometry (`0.047 Å` off on hydrogen).
- **Fractional HOMO/LUMO, Hartree-to-eV constant, and `d(x^2-y^2)` rounding (fixed in 1.6.0, #37/#39)**: Energy diagram misidentified HOMO/LUMO for GVB/MCSCF fractional occupations; `27.2114` was used instead of `27.211386`; `d(x^2-y^2)` used `0.866025` instead of `sqrt(3)/2` (norm `0.9999991`).
- **TD-DFT transition numbering mismatch (fixed in 1.3.1)**: Transition orbital numbers were 1-based while the MO table is 0-based. Since 2.5.2 every table, cube name and transition shows GAMESS's number, from 1; ids and keys inside the package stay 0-based.
- **Inherited `f`/`g` spherical normalization and silent shell skipping (fixed before 1.0.0 in the shared engine)**: Old hand-typed `f`/`g` tables distorted `f(z^3)` and `g` relative norms, and unsupported shells were skipped without advancing `current_idx`.
