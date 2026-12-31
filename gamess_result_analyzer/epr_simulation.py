"""Lines and curve of an isotropic (solution) EPR spectrum of S = 1/2, without Qt.

First-order hyperfine splitting: the lines lie at sum(a_i m_i) from the centre. The
curve is built in Fourier space, where each nucleus is one factor, so its cost grows
with the number of nuclei and not with the number of lines.

This file and epr_spectrum.py are the same in the ORCA, Gaussian and GAMESS result
analyzers; epr_values.py holds what differs between the programs.
"""

import math

import numpy as np

#: h / mu_B in mT per GHz (CODATA 2022).
MT_PER_GHZ = 6.62607015e-34 / 9.2740100657e-24 * 1e12

#: Elements whose magnetic isotopes together make up less than half of the atoms in
#: nature: most molecules have none, so the main spectrum has no splitting from them.
MOSTLY_NONMAGNETIC = frozenset(
    "He C O Ne Mg Si S Ar Ca Ti Cr Fe Ni Zn Ge Se Kr Sr Zr Mo Ru Pd Cd Sn Te Xe Ba Ce "
    "Nd Sm Gd Dy Er Yb Hf W Os Pt Hg Pb Th U".split()
)

#: Points per line width; the Fourier transform of either shape has decayed by then.
_POINTS_PER_WIDTH = 32
_MAX_POINTS = 2**19
#: Line widths of margin on each side.
_MARGIN = 200
#: Line lists longer than this are binned.
_MAX_LINES = 4000


def resonance_field(frequency_ghz, g):
    """Centre of the spectrum in mT."""
    return MT_PER_GHZ * frequency_ghz / g


def mt_per_mhz(g):
    """Field in mT that shifts the resonance by 1 MHz."""
    return MT_PER_GHZ * 1e-3 / g


def atom_names(atoms):
    """'C (0-5), O (6, 7)' for (index, symbol) pairs."""
    found = {}
    for index, symbol in sorted(atoms):
        runs = found.setdefault(symbol, [])
        if runs and runs[-1][1] == index - 1:
            runs[-1][1] = index
        else:
            runs.append([index, index])
    parts = []
    for symbol, runs in found.items():
        texts = []
        for first, last in runs:
            if last - first > 1:
                texts.append(f"{first}-{last}")
            else:
                texts += [str(k) for k in range(first, last + 1)]
        parts.append(f"{symbol} ({', '.join(texts)})")
    return ", ".join(parts)


def _projections(spin):
    return np.arange(int(round(2 * spin)) + 1) - spin


def half_extent(nuclei):
    """Distance from the centre to the outermost line; *nuclei* are (a, spin) pairs."""
    return sum(abs(a) * spin for a, spin in nuclei)


def second_order_shift(center, nuclei):
    """Largest shift in mT that the first-order splitting leaves out; a in mT."""
    return sum(
        a * a * (spin * (spin + 1) - (2 * spin % 2) / 4) / (2 * center)
        for a, spin in nuclei
    )


def merge_lines(positions, weights, tolerance):
    """Join lines that lie within *tolerance* into one at their mean position."""
    order = np.argsort(positions)
    positions, weights = positions[order], weights[order]
    starts, i = [], 0
    while i < len(positions):
        starts.append(i)
        i = max(
            i + 1, np.searchsorted(positions, positions[i] + tolerance, side="right")
        )
    total = np.add.reduceat(weights, starts)
    return np.add.reduceat(weights * positions, starts) / total, total


def hyperfine_lines(center, nuclei, tolerance):
    """(fields, relative intensities) of the lines; the intensities add up to 1.

    Lines closer than *tolerance* are given as one.
    """
    offsets, weights = np.zeros(1), np.ones(1)
    width = 2 * half_extent(nuclei)
    for a, spin in nuclei:
        m = _projections(spin)
        offsets = np.add.outer(offsets, a * m).ravel()
        weights = np.multiply.outer(weights, np.full(len(m), 1 / len(m))).ravel()
        offsets, weights = merge_lines(offsets, weights, 1e-9)
        if len(offsets) > _MAX_LINES:
            offsets, weights = merge_lines(offsets, weights, width / _MAX_LINES)
    offsets, weights = merge_lines(offsets, weights, max(tolerance, 1e-9))
    return center + offsets, weights


def simulate(center, nuclei, width, low, high, gaussian=False, derivative=True):
    """(position, intensity, drawn width) between *low* and *high*, all in one unit.

    *nuclei* are (splitting, spin) pairs and *width* is the peak-to-peak width of the
    first derivative. The absorption has unit area. The drawn width is larger than
    *width* only when the range is too wide to resolve such narrow lines.
    """
    reach = half_extent(nuclei)
    start = min(low, center - reach)
    span = max(high, center + reach) - start
    # The transform repeats itself: keep the wings of the copies away.
    width = max(width, span / (_MAX_POINTS / _POINTS_PER_WIDTH - 2 * _MARGIN))
    start -= _MARGIN * width
    step = width / _POINTS_PER_WIDTH
    count = 2 ** math.ceil(math.log2((span + 2 * _MARGIN * width) / step))
    k = 2 * np.pi * np.fft.rfftfreq(count, step)
    if gaussian:
        transform = np.exp(-0.5 * (k * width / 2) ** 2)
    else:
        transform = np.exp(-k * width * math.sqrt(3) / 2)
    for a, spin in nuclei:
        transform *= np.mean([np.cos(k * a * m) for m in _projections(spin)], axis=0)
    transform = transform * np.exp(1j * k * (start - center))
    if derivative:
        transform = transform * 1j * k
    intensity = np.fft.irfft(transform, count) / step
    field = start + step * np.arange(count)
    shown = (field >= low) & (field <= high)
    return field[shown], intensity[shown], width
