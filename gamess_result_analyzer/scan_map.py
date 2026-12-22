"""Energy map of a surface scan over two coordinates, for the trajectory window."""

from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize

COLORMAPS = (
    "viridis",
    "plasma",
    "inferno",
    "cividis",
    "turbo",
    "jet",
    "coolwarm",
    "RdYlBu_r",
    "Spectral_r",
    "gray",
)

LINE_COLORS = ("blue", "black", "red", "green", "orange", "purple", "gray")
UNITS = ("kJ/mol", "kcal/mol", "eV", "Eh")
CHOICES = {
    "unit": UNITS,
    "colormap": COLORMAPS,
    "line_color": LINE_COLORS,
    "point_color": LINE_COLORS,
}

#: Graph settings of the trajectory window; empty labels keep the automatic ones.
DEFAULT_OPTIONS = {
    "title": "",
    "xlabel": "",
    "ylabel": "",
    "unit": "kJ/mol",
    "font_size": 10,
    "marker_size": 40,
    "grid": True,
    "line_color": "blue",
    "line_width": 1.5,
    "point_color": "red",
    "colormap": "viridis",
    "levels": 24,
    "fill": True,
    "lines": True,
    "line_labels": False,
    "points": True,
    "limit_energy": False,
    "max_energy": 100.0,
    "swap_axes": False,
}
#: Belong to one file's coordinates, so they are not kept for the next.
TEXT_OPTIONS = ("title", "xlabel", "ylabel")


def merged_options(saved):
    """The defaults updated with the usable entries of a saved settings mapping."""
    options = dict(DEFAULT_OPTIONS)
    for key, default in DEFAULT_OPTIONS.items():
        value = saved.get(key)
        kinds = (int, float) if isinstance(default, float) else type(default)
        if isinstance(value, kinds) and isinstance(value, bool) == isinstance(
            default, bool
        ):
            options[key] = value
    for key, choices in CHOICES.items():
        if options[key] not in choices:
            options[key] = DEFAULT_OPTIONS[key]
    options["levels"] = min(max(options["levels"], 2), 100)
    return options


def _same(a, b):
    """Whether two printed coordinate values belong to one grid line."""
    return abs(a - b) < 2e-3


def _grid_lines(values):
    """Sorted distinct values, merging those that differ only by print noise."""
    lines = []
    for value in sorted(values):
        if not lines or not _same(lines[-1], value):
            lines.append(value)
    return lines


def _nearest(lines, value):
    """Index of the grid line closest to *value*."""
    return min(range(len(lines)), key=lambda k: abs(lines[k] - value))


def map_position(step, swap=False):
    """(horizontal, vertical) scanned coordinate of a step, or None."""
    x, y = step.get("scan_coord"), step.get("scan_coord2")
    if x is None or y is None:
        return None
    return (y, x) if swap else (x, y)


def apply_text(axes, options):
    """Put the user's title, axis labels and font size on a drawn plot."""
    for key, get, put in (
        ("title", axes.get_title, axes.set_title),
        ("xlabel", axes.get_xlabel, axes.set_xlabel),
        ("ylabel", axes.get_ylabel, axes.set_ylabel),
    ):
        size = options["font_size"] + (2 if key == "title" else 0)
        put(options[key] or get(), fontsize=size)
    axes.tick_params(labelsize=options["font_size"])


def is_two_dimensional(steps):
    """Whether the steps span a grid of at least two values along both coordinates."""
    points = [p for p in map(map_position, steps) if p is not None]
    return all(len(_grid_lines([p[k] for p in points])) > 1 for k in (0, 1))


def coordinate_repeats(steps):
    """Whether scan points share a coordinate value, as in a scan over several."""
    values = [s["scan_coord"] for s in steps if s.get("scan_coord") is not None]
    return len(_grid_lines(values)) < len(values)


def coordinate_text(step, separator="\n"):
    """The step's coordinate(s) for a label, or an empty string."""
    value = step.get("scan_coord")
    if value is None:
        value = step.get("dist")
    if value is None:
        return ""
    second = step.get("scan_coord2")
    if second is None:
        return f"Coord: {value:.6f}"
    return f"Coord 1: {value:.6f}{separator}Coord 2: {second:.6f}"


def draw_profile(axes, x, y, options, log_scale=False):
    """Draw the energy against one axis; returns the scatter of its points."""
    if log_scale:
        y = [max(value, 1e-7) for value in y]
        axes.set_yscale("log")
    if options["lines"]:
        axes.plot(
            x,
            y,
            "-",
            color=options["line_color"],
            linewidth=options["line_width"],
            label="Energy",
            picker=5,
        )
    # Without points the scatter stays, unseen, for clicking and hovering.
    scatter = axes.scatter(
        x,
        y,
        c=options["point_color"],
        s=options["marker_size"],
        alpha=None if options["points"] else 0.0,
        picker=5,
        zorder=5,
    )
    if options["grid"]:
        axes.grid(True, which="both", ls="-", alpha=0.3)
    if options["limit_energy"]:
        axes.set_ylim(top=min(y) + options["max_energy"])
    return scatter


def draw_scan_map(fig, axes, steps, energies, energy_label, options=None):
    """Draw the map; returns (scatter, step index of each scatter point, colorbar).

    Where several steps share a grid point, the last one, the relaxed one, is drawn.
    """
    options = options or DEFAULT_OPTIONS
    swap = options["swap_axes"]
    at = [(i, map_position(s, swap)) for i, s in enumerate(steps)]
    at = [(i, p) for i, p in at if p is not None]
    xs = _grid_lines([p[0] for _i, p in at])
    ys = _grid_lines([p[1] for _i, p in at])
    cells = {(_nearest(xs, p[0]), _nearest(ys, p[1])): i for i, p in at}
    indices = sorted(cells.values())
    low = min(energies[i] for i in indices)
    top = max(energies[i] for i in indices)
    high = min(top, low + options["max_energy"]) if options["limit_energy"] else top
    cmap = options["colormap"]
    if high > low and len(xs) > 1 and len(ys) > 1:
        _draw_contours(axes, xs, ys, cells, energies, (low, high, top), options)
    positions = [map_position(steps[i], swap) for i in indices]
    # Without points the scatter stays, unseen, for clicking and hovering.
    shown = options["points"]
    scatter = axes.scatter(
        [p[0] for p in positions],
        [p[1] for p in positions],
        c=[energies[i] for i in indices],
        cmap=cmap,
        vmin=low,
        vmax=high,
        s=options["marker_size"],
        edgecolors="black" if shown else "none",
        alpha=None if shown else 0.0,
        clip_on=False,
        picker=5,
        zorder=5,
    )
    labels = steps[indices[0]].get("scan_labels") or ("Coordinate 1", "Coordinate 2")
    axes.set_xlabel(labels[1 if swap else 0])
    axes.set_ylabel(labels[0 if swap else 1])
    axes.set_title("Energy Map")
    mappable = ScalarMappable(Normalize(low, high), cmap)
    mappable.axes = axes  # lets colorbar.remove() give the plot its width back
    colorbar = fig.colorbar(
        mappable,
        ax=axes,
        extend="max" if high < top else "neither",
    )
    colorbar.set_label(energy_label, fontsize=options["font_size"])
    colorbar.ax.tick_params(labelsize=options["font_size"])
    return scatter, indices, colorbar


def _draw_contours(axes, xs, ys, cells, energies, energy_range, options):
    """Filled and line contours over the grid; missing points leave a gap."""
    low, high, top = energy_range
    nan = float("nan")
    grid = [
        [energies[cells[c, r]] if (c, r) in cells else nan for c in range(len(xs))]
        for r in range(len(ys))
    ]
    count = options["levels"]
    levels = [low + (high - low) * k / count for k in range(count + 1)]
    if options["fill"]:
        axes.contourf(
            xs,
            ys,
            grid,
            levels=levels,
            cmap=options["colormap"],
            vmin=low,
            vmax=high,
            extend="max" if high < top else "neither",
        )
    if options["lines"]:
        lines = axes.contour(
            xs,
            ys,
            grid,
            levels=levels[1:-1],
            linewidths=0.6,
            **(
                {"colors": "white", "alpha": 0.7}
                if options["fill"]
                else {"cmap": options["colormap"], "vmin": low, "vmax": high}
            ),
        )
        if options["line_labels"]:
            axes.clabel(lines, fontsize=max(options["font_size"] - 2, 6), fmt="%.4g")
