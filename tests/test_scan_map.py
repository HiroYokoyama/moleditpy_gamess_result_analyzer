"""The 2D scan map, its graph settings and the trajectory window that shows them."""

import os
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gui_harness as H  # noqa: E402

try:
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    Figure().add_subplot(111).scatter([0, 1], [0, 1])
    HAS_MATPLOTLIB = isinstance(FigureCanvasAgg, type)
except Exception:  # a stub left by another test module
    HAS_MATPLOTLIB = False

M = H.load_isolated("scan_map")
D = H.load_isolated("scan_map_dialog")


def grid_steps(xs=(1.3, 1.4, 1.5), ys=(90.0, 110.0)):
    """Relaxed points of a 2D scan; the energy tells the point apart."""
    return [
        {
            "energy": -1.0 + 0.1 * i + 0.01 * j,
            "scan_step_id": i * len(ys) + j,
            "scan_coord": x,
            "scan_coord2": y,
            "scan_labels": ("R", "D"),
        }
        for i, x in enumerate(xs)
        for j, y in enumerate(ys)
    ]


class TestCoordinates(unittest.TestCase):
    def test_a_grid_is_two_dimensional(self):
        self.assertTrue(M.is_two_dimensional(grid_steps()))

    def test_one_varying_coordinate_is_not(self):
        self.assertFalse(M.is_two_dimensional(grid_steps(ys=(90.0,))))

    def test_steps_without_a_second_coordinate_are_not(self):
        self.assertFalse(M.is_two_dimensional([{"scan_coord": 1.0}, {"scan_coord": 2}]))

    def test_print_noise_does_not_make_a_second_grid_line(self):
        self.assertFalse(M.is_two_dimensional(grid_steps(ys=(90.0, 90.0004))))

    def test_repeated_coordinates_are_noticed(self):
        self.assertTrue(M.coordinate_repeats(grid_steps()))
        self.assertFalse(M.coordinate_repeats(grid_steps(ys=(90.0,))))

    def test_position_can_be_swapped(self):
        step = {"scan_coord": 0.0, "scan_coord2": 5.0}
        self.assertEqual(M.map_position(step), (0.0, 5.0))
        self.assertEqual(M.map_position(step, swap=True), (5.0, 0.0))

    def test_text_names_both_coordinates(self):
        text = M.coordinate_text({"scan_coord": 0.0, "scan_coord2": 5.0}, ", ")
        self.assertEqual(text, "Coord 1: 0.000000, Coord 2: 5.000000")
        self.assertEqual(M.coordinate_text({"dist": 0.0}), "Coord: 0.000000")
        self.assertEqual(M.coordinate_text({}), "")


class TestOptions(unittest.TestCase):
    def test_unusable_saved_values_fall_back(self):
        got = M.merged_options(
            {"colormap": "nope", "levels": 0, "fill": 1, "font_size": True, "x": 3}
        )
        self.assertEqual(got["colormap"], "viridis")
        self.assertEqual(got["levels"], 2)
        self.assertIs(got["fill"], True)
        self.assertEqual(got["font_size"], 10)
        self.assertNotIn("x", got)

    def test_usable_saved_values_are_kept(self):
        got = M.merged_options({"colormap": "turbo", "levels": 7, "max_energy": 50})
        self.assertEqual(
            (got["colormap"], got["levels"], got["max_energy"]), ("turbo", 7, 50)
        )


@unittest.skipUnless(HAS_MATPLOTLIB, "matplotlib is not installed")
class TestDrawing(unittest.TestCase):
    def setUp(self):
        self.fig = Figure()
        FigureCanvasAgg(self.fig)
        self.axes = self.fig.add_subplot(111)

    def draw(self, steps, energies=None, **options):
        energies = energies or [s["energy"] for s in steps]
        return M.draw_scan_map(
            self.fig, self.axes, steps, energies, "E", {**M.DEFAULT_OPTIONS, **options}
        )

    def test_every_point_is_drawn_at_its_coordinates(self):
        steps = grid_steps()
        scatter, indices, _bar = self.draw(steps)
        self.assertEqual(indices, list(range(6)))
        self.assertEqual(
            [tuple(p) for p in scatter.get_offsets()],
            [(s["scan_coord"], s["scan_coord2"]) for s in steps],
        )
        self.assertEqual((self.axes.get_xlabel(), self.axes.get_ylabel()), ("R", "D"))

    def test_the_last_step_of_a_point_is_the_one_drawn(self):
        steps = grid_steps()
        steps.insert(0, {**steps[0], "energy": 9.0})
        scatter, indices, _bar = self.draw(steps)
        self.assertEqual(indices, [1, 2, 3, 4, 5, 6])
        self.assertLess(max(scatter.get_array()), 0.0)

    def test_an_unfinished_grid_is_drawn_with_a_gap(self):
        _scatter, indices, _bar = self.draw(grid_steps()[:-1])
        self.assertEqual(len(indices), 5)

    def test_equal_energies_draw_without_contours(self):
        steps = grid_steps()
        self.draw(steps, [1.0] * len(steps))
        self.assertEqual(self.axes.get_xlabel(), "R")

    def test_swapped_axes_swap_points_and_labels(self):
        scatter, _indices, _bar = self.draw(grid_steps(), swap_axes=True)
        self.assertEqual(tuple(scatter.get_offsets()[0]), (90.0, 1.3))
        self.assertEqual(self.axes.get_xlabel(), "D")

    def test_the_energy_limit_caps_the_colors(self):
        scatter, _indices, bar = self.draw(
            grid_steps(), limit_energy=True, max_energy=0.05
        )
        self.assertAlmostEqual(scatter.get_clim()[1], -0.95)
        self.assertEqual(bar.extend, "max")

    def test_hidden_points_can_still_be_picked(self):
        scatter, _indices, _bar = self.draw(grid_steps(), points=False)
        self.assertEqual(scatter.get_alpha(), 0.0)
        self.assertEqual(len(scatter.get_offsets()), 6)

    def test_redrawing_keeps_the_width_of_the_plot(self):
        widths = []
        for _ in range(4):
            bar = self.draw(grid_steps(), line_labels=True, fill=False)[2]
            widths.append(self.axes.get_position().width)
            bar.remove()
            self.axes.clear()
        self.assertAlmostEqual(widths[0], widths[-1])

    def test_a_profile_follows_its_options(self):
        options = {**M.DEFAULT_OPTIONS, "line_color": "green", "line_width": 3.0}
        options.update(limit_energy=True, max_energy=2.0)
        scatter = M.draw_profile(self.axes, [0, 1, 2], [1.0, 9.0, 0.0], options)
        (line,) = self.axes.get_lines()
        self.assertEqual((line.get_color(), line.get_linewidth()), ("green", 3.0))
        self.assertAlmostEqual(self.axes.get_ylim()[1], 2.0)
        self.assertEqual(len(scatter.get_offsets()), 3)

    def test_a_profile_without_its_line_keeps_the_points(self):
        options = {**M.DEFAULT_OPTIONS, "lines": False}
        M.draw_profile(self.axes, [0, 1], [0.0, 1.0], options, log_scale=True)
        self.assertEqual(len(self.axes.get_lines()), 0)
        self.assertEqual(self.axes.get_yscale(), "log")

    def test_own_labels_replace_the_automatic_ones(self):
        self.draw(grid_steps())
        M.apply_text(self.axes, {**M.DEFAULT_OPTIONS, "title": "Mine"})
        self.assertEqual(self.axes.get_title(), "Mine")
        self.assertEqual(self.axes.get_xlabel(), "R")


class TestSettingsDialog(unittest.TestCase):
    def setUp(self):
        self.changes = []

    def dialog(self):
        return D.GraphSettingsDialog(None, dict(M.DEFAULT_OPTIONS), self.changes.append)

    def test_it_shows_the_options_it_was_given(self):
        shown = self.dialog().options()
        # The unit has its own control in the trajectory window.
        self.assertEqual({**shown, "unit": "kJ/mol"}, M.DEFAULT_OPTIONS)
        self.assertEqual(self.changes, [])

    def test_a_change_reaches_the_plot(self):
        dialog = self.dialog()
        dialog._widgets["levels"].setValue(8)
        dialog._changed()
        self.assertEqual(self.changes[-1]["levels"], 8)

    def test_reset_returns_the_defaults(self):
        dialog = self.dialog()
        dialog._widgets["fill"].setChecked(False)
        dialog.reset()
        self.assertIs(self.changes[-1]["fill"], True)


class TestTrajectoryWindow(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.T = H.load_isolated("traj_analysis")
        self.T.__file__ = os.path.join(self.tmp.name, "traj_analysis.py")

    def window(self, steps):
        return self.T.TrajectoryResultDialog(None, steps)

    def test_a_two_dimensional_scan_opens_as_a_relative_map(self):
        window = self.window(grid_steps())
        self.assertTrue(window.show_map)
        self.assertTrue(window.show_relative)
        self.assertFalse(window.show_coord_x)

    def test_a_one_dimensional_scan_opens_on_its_coordinate(self):
        steps = grid_steps(ys=(90.0,))
        for step in steps:
            del step["scan_coord2"]
        window = self.window(steps)
        self.assertFalse(window.show_map)
        self.assertTrue(window.show_coord_x)

    def test_repeated_coordinates_open_on_the_step_axis(self):
        steps = grid_steps()
        for step in steps:
            del step["scan_coord2"]
        window = self.window(steps)
        self.assertFalse(window.show_map)
        self.assertFalse(window.show_coord_x)

    def test_changed_settings_are_kept_but_not_the_labels(self):
        window = self.window(grid_steps())
        window.on_graph_options_changed({"colormap": "turbo", "title": "Mine"})
        self.assertEqual(window.graph_options["title"], "Mine")
        again = self.window(grid_steps())
        self.assertEqual(again.graph_options["colormap"], "turbo")
        self.assertEqual(again.graph_options["title"], "")

    def test_the_unit_is_kept(self):
        self.window(grid_steps()).on_unit_changed("eV")
        again = self.window(grid_steps())
        self.assertEqual(again.current_unit, "eV")
        self.assertAlmostEqual(again.display_energies[1], 0.01 * 27.211386246)

    def test_unselect_lasts_until_a_step_is_picked(self):
        window = self.window(grid_steps())
        self.assertIsNotNone(window._highlight_marker)
        window.clear_selection()
        window.plot_data()
        window.on_step_changed(0)
        self.assertIsNone(window._highlight_marker)
        window.on_step_selected(2)
        self.assertIsNotNone(window._highlight_marker)


if __name__ == "__main__":
    unittest.main()
