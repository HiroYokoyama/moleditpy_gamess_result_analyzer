"""Electron and spin density from the printed orbitals.

mo_engine.py is kept identical to the other analyzers' copy, so the density is
an engine of its own here: CalcWorker evaluates it as it would an orbital.
"""

import hashlib

import numpy as np


class IncompleteOrbitalsError(ValueError):
    """The output does not list the orbitals that the density needs."""


def _occupation(orbital):
    return orbital.get("occ", orbital.get("occupation", 0.0)) or 0.0


def occupied_orbitals(mo_coeffs, orbital_energies, spin_density=False):
    """(coefficient rows, weights) of the occupied orbitals.

    A weight is the occupation, negative for beta orbitals in a spin density.
    Raises IncompleteOrbitalsError when electrons would be missing.
    """
    if spin_density and not any(
        orbital.get("spin") == "beta" for orbital in (mo_coeffs or {}).values()
    ):
        raise IncompleteOrbitalsError(
            "The spin density needs separate alpha and beta orbitals, and this "
            "output lists one set."
        )
    rows, weights = [], []
    for orbital in (mo_coeffs or {}).values():
        occ = _occupation(orbital)
        if abs(occ) < 1e-6:
            continue
        rows.append([c["coeff"] for c in orbital.get("coeffs") or []])
        beta = spin_density and orbital.get("spin") == "beta"
        weights.append(-occ if beta else occ)
    listed = sum(_occupation(o) for o in orbital_energies or [])
    found = sum(abs(w) for w in weights)
    if not rows or not all(rows) or (listed and abs(found - listed) > 0.01):
        raise IncompleteOrbitalsError(
            "The density needs the coefficients of every occupied orbital, "
            "and this output does not list them all."
        )
    return rows, weights


def fingerprint(engine, matrix, weights, atoms, coords):
    """Short digest of all that a density or potential depends on, for its files."""
    digest = hashlib.sha256(repr(list(atoms)).encode())
    arrays = [coords, matrix, weights]
    for shell in engine.shells:
        arrays += [shell["center"], shell["exps"]]
        arrays += [c["coeffs"] for f in shell["basis_data"] for c in f]
    for array in arrays:
        digest.update(np.ascontiguousarray(array, dtype=float).tobytes())
    return digest.hexdigest()[:16]


class DensityEngine:
    """Evaluates the weighted sum of squared orbitals through CalcWorker's interface.

    *matrix* is (n_basis, K) in the canonical order of *engine*.
    """

    def __init__(self, engine, matrix, weights):
        self.engine = engine
        self.matrix = np.asarray(matrix, dtype=float)
        self.weights = np.asarray(weights, dtype=float)
        self.n_basis = engine.n_basis

    def evaluate_mo_on_grid(self, _label, grid_coords, _mo_coeffs=None):
        """The density at *grid_coords* (N, 3) in Bohr, in electrons per cubic Bohr."""
        orbitals = self.engine.evaluate_mos_on_grid(grid_coords, self.matrix)
        return (orbitals**2) @ self.weights
