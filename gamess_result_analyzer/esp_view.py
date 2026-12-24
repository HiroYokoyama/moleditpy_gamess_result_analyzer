"""Worker and 3D drawing of the electrostatic potential on a density isosurface."""

import logging
import os

import numpy as np
from PySide6.QtCore import QThread, Signal

from .esp import ElectrostaticPotential
from .vis import BOHR_TO_ANG, CubeVisualizer

ACTOR = "density_potential"
BAR_TITLE = "V (a.u.)\n"  # the line break keeps it off the labels
CANCELLED = "cancelled"
#: The choices of the Mapped Cube Viewer plugin; the first is red where negative.
COLORMAPS = (
    "jet_r", "jet", "rainbow_r", "rainbow", "bwr_r", "bwr", "seismic_r", "seismic",
    "coolwarm_r", "coolwarm", "viridis_r", "viridis", "plasma_r", "plasma",
    "magma_r", "magma", "inferno_r", "inferno",
)  # fmt: skip


class PotentialWorker(QThread):
    """Evaluates the potential at the points of a surface (Angstrom)."""

    progress_sig = Signal(int)
    finished_sig = Signal(bool, str)

    def __init__(self, engine, matrix, weights, charges, coords, points):
        super().__init__()
        self._arguments = (engine, matrix, weights, charges)
        self._nuclei = np.asarray(coords, dtype=float) / BOHR_TO_ANG
        self._points = np.asarray(points, dtype=float) / BOHR_TO_ANG
        self._is_cancelled = False
        self.values = None

    def cancel(self):
        """Stop at the next block of points."""
        self._is_cancelled = True

    def _progress(self, fraction):
        self.progress_sig.emit(int(100 * fraction))
        return not self._is_cancelled

    def run(self):
        """Compute the values, then report through finished_sig."""
        try:
            potential = ElectrostaticPotential(
                *self._arguments, self._nuclei, lambda: self._is_cancelled
            )
            workers = max(1, min(4, (os.cpu_count() or 2) - 1))
            self.values = potential.evaluate(self._points, self._progress, workers)
        except InterruptedError:
            self.finished_sig.emit(False, CANCELLED)
            return
        # worker-thread top level: an escaping exception would kill the thread silently
        except Exception as e:  # pylint: disable=broad-exception-caught
            logging.exception("MO: the electrostatic potential failed")
            self.finished_sig.emit(False, str(e))
            return
        done = self.values is not None
        self.finished_sig.emit(done, "" if done else CANCELLED)


def density_surface(mw, path, isovalue):
    """The isosurface of the density cube *path* in Angstrom, or None if empty."""
    visualizer = CubeVisualizer(mw)
    if not visualizer.load_file(path):
        return None
    surface = visualizer.current_grid.contour([isovalue], scalars="values")
    return surface if surface.n_points > 0 else None


def draw_potential(plotter, surface, values, limits, cmap, **options):
    """Draw *surface* colored by *values* between the two *limits*."""
    clear_potential(plotter)
    surface.point_data["V"] = values
    plotter.add_mesh(
        surface,
        scalars="V",
        cmap=cmap,
        clim=list(limits),
        name=ACTOR,
        scalar_bar_args={
            "title": BAR_TITLE,
            "fmt": "%.3f",
            "n_labels": 5,
            "width": 0.7,
            "position_x": 0.15,
        },
        **options,
    )
    plotter.render()


def clear_potential(plotter):
    """Remove the surface and its color bar."""
    plotter.remove_actor(ACTOR)
    try:
        plotter.remove_scalar_bar(BAR_TITLE)
    except (KeyError, IndexError, StopIteration):
        logging.debug("No color bar of the potential to remove")
