"""What a GAMESS log gives for the isotropic EPR spectrum, and why it may not.

GAMESS prints the spin density at each nucleus but no coupling constant. The Fermi
contact coupling follows from it with physical constants alone:

    A = (2/3) mu0 g_e muB g_N muN rho / (h a0^3)    for one unpaired electron

which is the coupling ORCA and Gaussian print for the same density.
"""

from .parser_structure import ELEMENTS

_MU0 = 1.25663706127e-6  # CODATA 2022, SI units
_G_E = 2.00231930436
_MU_B = 9.2740100657e-24
_MU_N = 5.0507837393e-27
_H = 6.62607015e-34
_A0 = 5.29177210544e-11
#: MHz per a.u. of spin density and unit of nuclear g factor, for S = 1/2.
MHZ_PER_AU = 2 / 3 * _MU0 * _G_E * _MU_B * _MU_N / (_H * _A0**3) * 1e-6

#: Magnetic isotope with the largest abundance: (mass, spin, nuclear g factor).
_ISOTOPES = {
    "H": (1, 0.5, 5.58569468),
    "He": (3, 0.5, -4.25499544),
    "Li": (7, 1.5, 2.170951),
    "Be": (9, 1.5, -0.78495),
    "B": (11, 1.5, 1.7924326),
    "C": (13, 0.5, 1.4048236),
    "N": (14, 1.0, 0.403761),
    "O": (17, 2.5, -0.757516),
    "F": (19, 0.5, 5.257736),
    "Ne": (21, 1.5, -0.441198),
    "Na": (23, 1.5, 1.478348),
    "Mg": (25, 2.5, -0.34218),
    "Al": (27, 2.5, 1.4566028),
    "Si": (29, 0.5, -1.11058),
    "P": (31, 0.5, 2.2632),
    "S": (33, 1.5, 0.429214),
    "Cl": (35, 1.5, 0.5479162),
    "K": (39, 1.5, 0.26098),
    "Ca": (43, 3.5, -0.37637),
    "Sc": (45, 3.5, 1.35899),
    "Ti": (47, 2.5, -0.31539),
    "V": (51, 3.5, 1.47106),
    "Cr": (53, 1.5, -0.31636),
    "Mn": (55, 2.5, 1.3813),
    "Fe": (57, 0.5, 0.1809),
    "Co": (59, 3.5, 1.322),
    "Ni": (61, 1.5, -0.50001),
    "Cu": (63, 1.5, 1.4824),
    "Zn": (67, 2.5, 0.350192),
    "Ga": (69, 1.5, 1.34439),
    "Ge": (73, 4.5, -0.1954373),
    "As": (75, 1.5, 0.95965),
    "Se": (77, 0.5, 1.07008),
    "Br": (79, 1.5, 1.404267),
    "Kr": (83, 4.5, -0.215704),
    "Rb": (85, 2.5, 0.541192),
    "Sr": (87, 4.5, -0.24284),
    "Y": (89, 0.5, -0.2748308),
    "Zr": (91, 2.5, -0.521448),
    "Nb": (93, 4.5, 1.3712),
    "Mo": (95, 2.5, -0.3657),
    "Tc": (99, 4.5, 1.2632),
    "Ru": (101, 2.5, -0.288),
    "Rh": (103, 0.5, -0.1768),
    "Pd": (105, 2.5, -0.257),
    "Ag": (107, 0.5, -0.22714),
    "Cd": (111, 0.5, -1.18977),
    "In": (115, 4.5, 1.2313),
    "Sn": (119, 0.5, -2.09456),
    "Sb": (121, 2.5, 1.3454),
    "Te": (125, 0.5, -1.7770102),
    "I": (127, 2.5, 1.12531),
    "Xe": (129, 0.5, -1.55595),
}


def epr_values(data):
    """Values for the spectrum window, the couplings converted from spin densities.

    ``reasons`` is not empty when no spectrum can be drawn from calculated values
    alone. GAMESS calculates no g, so that ``g`` is empty. ``missing`` maps a reason
    to the (index, symbol) of the nuclei without a usable coupling.
    """
    source = data.get("spin_density_source") or {}
    atoms = {
        i: symbol
        for i, symbol in enumerate(data.get("atoms") or [], start=1)
        if symbol in ELEMENTS[1:]
    }
    ghosts = data.get("atom_ghost") or []
    charges = data.get("nuclear_charges") or []
    nuclei, no_core, no_moment = [], [], []
    uncovered = {
        i: symbol
        for i, symbol in atoms.items()
        if not (i <= len(ghosts) and ghosts[i - 1])
    }
    for row in (data.get("nuclear_properties") or {}).get("spin_density") or []:
        index, density = int(row["atom"].split()[0]), row["values"][0]
        if density is None or index not in uncovered:
            continue
        symbol = uncovered.pop(index)
        if index <= len(charges) and charges[index - 1] < ELEMENTS.index(symbol):
            no_core.append((index, symbol))
        elif symbol not in _ISOTOPES:
            no_moment.append((index, symbol))
        else:
            mass, spin, g_n = _ISOTOPES[symbol]
            nuclei.append(
                {
                    "index": index,
                    "symbol": symbol,
                    "isotope": f"{mass}{symbol}",
                    "spin": spin,
                    "a_mhz": MHZ_PER_AU * g_n * density,
                }
            )
    missing = {
        "No calculated spin density, no splitting drawn": list(uncovered.items()),
        "Core replaced by an ECP, no splitting drawn": no_core,
        "No nuclear g factor at hand, no splitting drawn": no_moment,
    }
    density = source.get("density")
    return {
        "reasons": _reasons(data, source, nuclei),
        "g": [],
        "nuclei": nuclei,
        "missing": {k: v for k, v in missing.items() if v},
        "label": "A(iso) converted from the printed spin density",
        "source": "A(iso) converted from the spin density at the nucleus that GAMESS "
        f"printed{f' ({density} density)' if density else ''}, with physical constants "
        "and the nuclear g factor of the isotope shown.",
    }


def _reasons(data, source, nuclei):
    if not nuclei:
        return [
            "This output has no spin density at the nuclei to calculate a coupling "
            "from. GAMESS prints it for the ground state of an open-shell calculation."
        ]
    reasons = []
    if data.get("mult") != 2:
        reasons.append(
            f"The spin density belongs to a state of multiplicity {data.get('mult')}. "
            "The spectrum is that of one unpaired electron (S = 1/2)."
        )
    if source.get("reference") != "UHF":
        reasons.append(
            f"The calculation is not spin-unrestricted (SCFTYP="
            f"{source.get('reference') or 'not found'}). A restricted wavefunction has "
            "no spin polarization, so that its isotropic couplings are not meaningful."
        )
    if source.get("run_type") == "MEX":
        reasons.append(
            "The output is a search for a crossing of two states of different spin."
        )
    if source.get("outdated"):
        reasons.append(
            "The spin density was printed for an earlier structure than the last one."
        )
    return reasons
