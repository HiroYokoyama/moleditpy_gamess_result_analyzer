"""Shared code of the make_<case>.py scripts: PySCF orbitals at fixed points.

Each script reruns one GAMESS reference job (tests/sample_outputs/mo_reference/)
in PySCF at the same method, basis and geometry, and writes the PySCF orbitals'
values at a fixed point set to <case>/<case>.npz. The test
tests/test_pyscf_reference_gamess.py compares the plugin's orbitals with them;
it needs numpy only, so CI runs it without PySCF.

The geometry is the plugin's parsed one (Angstrom), converted to Bohr with the
MO engine's own 0.529177249 and given to PySCF in Bohr, so the basis centres
of both sides coincide exactly (PySCF's own Bohr radius differs by 7e-8).

Run from anywhere with PySCF installed, e.g.
    OMP_NUM_THREADS=1 python3 tests/sample_outputs/pyscf_reference/h2o_ccpvqz_sph/make_h2o_ccpvqz_sph.py
"""

import gzip
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
TESTS = os.path.dirname(os.path.dirname(HERE))
MO_REFERENCE = os.path.join(TESTS, "sample_outputs", "mo_reference")
BOHR_TO_ANG = 0.529177249  # mo_engine.py
N_ATOM_POINTS = 1200
N_BOX_POINTS = 800
SEED = 20261212


def parsed_log(folder, name):
    """The plugin's parsed data of one reference log (plain or .gz)."""
    sys.path.insert(0, TESTS)
    from _parser_loader import load_standalone_parser

    path = os.path.join(MO_REFERENCE, folder, name)
    opener = gzip.open if name.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8") as handle:
        text = handle.read()
    parser = load_standalone_parser().GAMESSParser()
    parser.load_from_memory(text, name.removesuffix(".gz"))
    return parser.data


def evaluation_points(xyz_bohr, seed=SEED):
    """Atom-centred points (radius log-uniform in 0.005-8 bohr) plus a box +-6 bohr."""
    rng = np.random.default_rng(seed)
    chunks = []
    per_atom = N_ATOM_POINTS // len(xyz_bohr)
    for centre in xyz_bohr:
        radius = np.exp(rng.uniform(np.log(0.005), np.log(8.0), per_atom))
        direction = rng.normal(size=(per_atom, 3))
        direction /= np.linalg.norm(direction, axis=1)[:, None]
        chunks.append(centre + radius[:, None] * direction)
    chunks.append(
        rng.uniform(
            xyz_bohr.min(axis=0) - 6.0, xyz_bohr.max(axis=0) + 6.0, (N_BOX_POINTS, 3)
        )
    )
    return np.vstack(chunks)


def run(case, folder, log, kind, basis, spin, cart=False, xc=None, ecp=None, grid=None):
    """Run PySCF for one job and write <case>/<case>.npz; return the SCF object."""
    import pyscf
    from pyscf import dft, gto, lib, scf

    lib.num_threads(int(os.environ.get("OMP_NUM_THREADS", "1")))
    data = parsed_log(folder, log)
    xyz = np.array(data["coords"], dtype=float) / BOHR_TO_ANG
    mol = gto.M(
        atom=[(sym, tuple(c)) for sym, c in zip(data["atoms"], xyz)],
        unit="Bohr",
        basis=basis,
        ecp=ecp or {},
        spin=spin,
        charge=data.get("charge") or 0,
        cart=cart,
        verbose=0,
    )
    if xc is None:
        mf = {"rhf": scf.RHF, "uhf": scf.UHF, "rohf": scf.ROHF}[kind](mol)
    else:
        mf = {"rhf": dft.RKS, "uhf": dft.UKS, "rohf": dft.ROKS}[kind](mol)
        mf.xc = xc
        mf.grids.atom_grid = grid
    mf.conv_tol = 1e-11
    mf.conv_tol_grad = 1e-7
    mf.kernel()
    if not mf.converged:
        raise RuntimeError(f"{case}: PySCF SCF did not converge")

    points = evaluation_points(xyz)
    ao = mol.eval_gto("GTOval_cart" if cart else "GTOval_sph", points)
    if kind == "uhf":
        sets = {
            "alpha": (mf.mo_coeff[0], mf.mo_energy[0], mf.mo_occ[0]),
            "beta": (mf.mo_coeff[1], mf.mo_energy[1], mf.mo_occ[1]),
        }
    else:
        sets = {"restricted": (mf.mo_coeff, mf.mo_energy, mf.mo_occ)}
    out = {
        "points_bohr": points,
        "atoms": np.array(data["atoms"]),
        "coords_bohr": xyz,
        "sets": np.array(list(sets)),
        "e_tot": np.float64(mf.e_tot),
        "method": np.array(
            type(mf).__name__ if xc is None else f"{type(mf).__name__} {xc}"
        ),
        "basis": np.array(basis),
        "ecp": np.array(str(ecp or "")),
        "cart": np.bool_(cart),
        "grid": np.array(str(grid or "")),
        "pyscf_version": np.array(pyscf.__version__),
        "source_log": np.array(f"mo_reference/{folder}/{log}"),
    }
    for name, (coeff, energy, occ) in sets.items():
        out[f"values_{name}"] = (ao @ coeff).astype(np.float32)
        out[f"mo_energy_{name}"] = np.asarray(energy, dtype=np.float64)
        out[f"mo_occ_{name}"] = np.asarray(occ, dtype=np.float64)
    target = os.path.join(HERE, case, f"{case}.npz")
    np.savez_compressed(target, **out)
    print(
        f"{case}: E = {mf.e_tot:.10f} Eh (GAMESS {data['scf_energy']:.10f}, "
        f"dE {mf.e_tot - data['scf_energy']:.2e}), {len(points)} points, "
        f"{os.path.getsize(target)} bytes"
    )
    return mf
