"""Window of the isotropic EPR spectrum of the calculated g and A values.

Splittings and intensities come from the calculation alone: without a
calculated g the axis is the offset from the centre in MHz, until the user turns on
a g of their own. Everything that is chosen in the window, such as that g, is named in
the picture and in the exported data.
"""

import os
import textwrap

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDoubleSpinBox,
    QFileDialog,
    QHBoxLayout,
    QLabel,
    QMessageBox,
    QPushButton,
    QVBoxLayout,
)

from . import epr_simulation as sim
from .bond_analysis import _make_table
from .curve_analysis import _CurveDialog
from .result_tables import write_csv
from .settings import load_section, save_section
from .utils import get_default_export_path, notify

_SETTINGS_KEY = "epr_spectrum"
_OFFSET = "MHz"
#: Units of the axis with a g value, and their decimals.
_FIELD_UNITS = (("mT", 4), ("G", 3), (_OFFSET, 3))
#: Line width of the first window: (setting, value) on a field and on an MHz axis.
_FIELD_WIDTH, _OFFSET_WIDTH = ("width_mt", 0.05), ("width_mhz", 1.4)
#: Start of the entry for a g of the user, which is off until it is ticked.
_FREE_ELECTRON_G = 2.00232
_SPLITTING_COLUMN = 4
_AVERAGE_COLUMN = 5


def average_couplings(nuclei):
    """Couplings in MHz, those of one ``group`` replaced by their mean."""
    groups = {}
    for n in nuclei:
        if n["group"]:
            groups.setdefault(n["group"], []).append(n["a_mhz"])
    return [
        sum(groups[n["group"]]) / len(groups[n["group"]]) if n["group"] else n["a_mhz"]
        for n in nuclei
    ]


class EprSpectrumDialog(_CurveDialog):
    """Lines of the solution spectrum, with an optional broadened curve."""

    def __init__(self, parent, values, source=None):
        super().__init__(parent, "EPR Spectrum (isotropic)", source, "_epr")
        self.resize(900, 860)
        self.root.setStretch(0, 1)  # the plot takes the spare height
        self.settings_file = os.path.join(os.path.dirname(__file__), "settings.json")
        self.g_values = values["g"]
        self.missing = values["missing"]
        self.source_text = values["source"]
        self.coupling_label = values["label"]
        self.nuclei = [
            dict(n, used=n["symbol"] not in sim.MOSTLY_NONMAGNETIC, group=0)
            for n in values["nuclei"]
        ]
        self.units = _FIELD_UNITS if self.g_values else _FIELD_UNITS[-1:]
        self._unit = 0
        self._g = self.g_values[-1][1] if self.g_values else None

        self.controls.addWidget(QLabel("Axis:"))
        self.combo_unit = self._combo([u[0] for u in self.units], self.on_unit)
        self.combo_g = self.chk_g = self.spin_g = None
        self.spin_frequency = self._spin("Microwave (GHz):", 9.5, 0.1, 2000.0, 4)
        self.spin_frequency.setSingleStep(0.1)
        if not self.g_values:
            self.spin_frequency.setEnabled(False)
            self._add_own_g()
        if len(self.g_values) > 1:
            self.controls.addWidget(QLabel("g-matrix:"))
            self.combo_g = self._combo(
                [name for name, _g in self.g_values],
                self.on_g,
                len(self.g_values) - 1,
            )
        self.chk_auto = QCheckBox("Auto range")
        self.chk_auto.setChecked(True)
        self.chk_auto.toggled.connect(self.on_auto)
        self.controls.addWidget(self.chk_auto)
        self.spin_min = self._spin("From:", 0.0, -1e7, 1e7, 4)
        self.spin_max = self._spin("to:", 0.0, -1e7, 1e7, 4)
        self.controls.addStretch()

        self.controls = QHBoxLayout()
        self.root.addLayout(self.controls)
        self.chk_curve = QCheckBox("Broadened curve")
        self.chk_curve.setToolTip(
            "Give every line a width and shape of your choice. They are not calculated."
        )
        self.chk_curve.toggled.connect(self.on_curve)
        self.controls.addWidget(self.chk_curve)
        self.spin_width = self._spin("Line width ΔBpp:", 1.4, 0.0, 1e5, 4)
        self.spin_width.setToolTip(
            "Peak-to-peak width of the first derivative of one line."
        )
        self.combo_shape = self._combo(("Lorentzian", "Gaussian"))
        self.combo_mode = self._combo(("First derivative", "Absorption"))
        self.controls.addStretch()

        self.lbl_values = QLabel()
        self.lbl_values.setWordWrap(True)
        self.root.addWidget(self.lbl_values)
        self._add_table()
        self._add_export_buttons()
        self.load_settings()
        self.on_curve(self.chk_curve.isChecked())
        self.on_auto(True)

    # -- controls ----------------------------------------------------------

    def _spin(self, label, value, low, high, decimals):
        self.controls.addWidget(QLabel(label))
        spin = QDoubleSpinBox()
        spin.setKeyboardTracking(False)
        spin.setDecimals(decimals)
        spin.setRange(low, high)
        spin.setValue(value)
        spin.valueChanged.connect(self.redraw)
        self.controls.addWidget(spin)
        return spin

    def _add_own_g(self):
        """A g value of the user for an output without one, off at first."""
        self.chk_g = QCheckBox("Choose g:")
        self.chk_g.setToolTip(
            "The output has no calculated g. Use the value entered here for a magnetic "
            "field axis; it starts at that of the free electron. The picture names it "
            "as chosen."
        )
        self.controls.addWidget(self.chk_g)
        self.spin_g = QDoubleSpinBox()
        self.spin_g.setKeyboardTracking(False)
        self.spin_g.setDecimals(5)
        self.spin_g.setRange(0.5, 20.0)
        self.spin_g.setSingleStep(0.0001)
        self.spin_g.setValue(_FREE_ELECTRON_G)
        self.spin_g.setEnabled(False)
        self.controls.addWidget(self.spin_g)
        self.chk_g.toggled.connect(self.on_choose_g)
        self.spin_g.valueChanged.connect(self.on_own_g)

    def _combo(self, names, slot=None, start=0):
        combo = QComboBox()
        combo.addItems(list(names))
        combo.setCurrentIndex(start)
        combo.currentIndexChanged.connect(slot or self.redraw)
        self.controls.addWidget(combo)
        return combo

    def _add_table(self):
        headers = ["Atom", "Isotope", "I", "A(iso) (MHz)", "", "Averaged"]
        rows = [
            [
                f"{n['index']} {n['symbol']}",
                n["isotope"],
                f"{n['spin']:g}",
                f"{n['a_mhz']:.4f}",
                "",
                "",
            ]
            for n in self.nuclei
        ]
        self.table = _make_table(headers, rows)
        # Rules for items would hide the ticks in the Windows 11 style.
        self.table.setStyleSheet(
            "QTableWidget { selection-background-color: #cfe5ff; selection-color: #000; }"
        )
        self.table.verticalHeader().setDefaultSectionSize(24)
        for r, n in enumerate(self.nuclei):
            item = self.table.item(r, 0)
            item.setFlags(
                Qt.ItemFlag.ItemIsEnabled
                | Qt.ItemFlag.ItemIsSelectable
                | Qt.ItemFlag.ItemIsUserCheckable
            )
            item.setCheckState(
                Qt.CheckState.Checked if n["used"] else Qt.CheckState.Unchecked
            )
        self.table.setMaximumHeight(190)
        self.table.itemChanged.connect(self.on_item_changed)
        row = QHBoxLayout()
        row.addWidget(self.table)
        column = QVBoxLayout()
        for text, tip, slot in (
            (
                "Include Selected",
                "Let the selected nuclei split the lines.",
                lambda: self.set_used(True),
            ),
            (
                "Leave Out Selected",
                "Draw the spectrum without the selected nuclei.",
                lambda: self.set_used(False),
            ),
            (
                "Average Selected",
                "Use the mean coupling of the selected nuclei, for nuclei that a fast "
                "motion makes equivalent.",
                self.average_selected,
            ),
            (
                "Undo Average",
                "Use the calculated coupling of each selected nucleus again.",
                self.separate_selected,
            ),
        ):
            button = QPushButton(text)
            button.setToolTip(tip)
            button.clicked.connect(slot)
            column.addWidget(button)
        column.addStretch()
        row.addLayout(column)
        self.root.addLayout(row)

    def _add_export_buttons(self):
        buttons = QHBoxLayout()
        for label, slot in (
            ("Save PNG", self.save_png),
            ("Save Lines (CSV)", self.save_lines),
            ("Save Curve (CSV)", self.save_csv),
        ):
            button = QPushButton(label)
            button.clicked.connect(slot)
            buttons.addWidget(button)
        self.btn_curve = button
        buttons.addStretch()
        button = QPushButton("Close")
        button.clicked.connect(self.close)
        buttons.addWidget(button)
        self.root.addLayout(buttons)

    def _selected(self):
        return sorted({index.row() for index in self.table.selectedIndexes()})

    def on_item_changed(self, item):
        """Follow the check box of a nucleus."""
        if item.column() == 0:
            checked = item.checkState() == Qt.CheckState.Checked
            self.nuclei[item.row()]["used"] = checked
            self.redraw()

    def set_used(self, used):
        """Tick or untick the selected nuclei."""
        self.table.blockSignals(True)
        for r in self._selected():
            self.nuclei[r]["used"] = used
            self.table.item(r, 0).setCheckState(
                Qt.CheckState.Checked if used else Qt.CheckState.Unchecked
            )
        self.table.blockSignals(False)
        self.redraw()

    def average_selected(self, _checked=False):
        """Give the selected nuclei their mean coupling."""
        rows = self._selected()
        if len(rows) < 2 or len({self.nuclei[r]["isotope"] for r in rows}) > 1:
            QMessageBox.information(
                self, "Average", "Select two or more nuclei of the same isotope."
            )
            return
        group = max(n["group"] for n in self.nuclei) + 1
        for r in rows:
            self.nuclei[r]["group"] = group
        self.redraw()

    def separate_selected(self, _checked=False):
        """Return the selected nuclei to their own couplings."""
        for r in self._selected():
            self.nuclei[r]["group"] = 0
        self.redraw()

    def _change_axis(self, g, units, unit):
        """Use another g or unit and keep the line width and range."""
        width = self.spin_width.value() / self._scale()
        ends = [self._offset(s.value()) for s in (self.spin_min, self.spin_max)]
        self._g, self.units, self._unit = g, units, unit
        self._show_width(width)
        self._show_range(*ends)
        self.redraw()

    def on_unit(self, index):
        """Show the same line width and range in the other unit."""
        self._change_axis(self._g, self.units, index)

    def on_g(self, index):
        """Use another g-matrix of the output for the field axis."""
        self._change_axis(self.g_values[index][1], self.units, self._unit)

    def on_choose_g(self, checked):
        """Offer the field axis for a g of the user, or only the offset."""
        units = _FIELD_UNITS if checked else _FIELD_UNITS[-1:]
        self.combo_unit.blockSignals(True)
        self.combo_unit.clear()
        self.combo_unit.addItems([u[0] for u in units])
        self.combo_unit.setCurrentIndex(0)
        self.combo_unit.blockSignals(False)
        self.spin_g.setEnabled(checked)
        self.spin_frequency.setEnabled(checked)
        self._change_axis(self.spin_g.value() if checked else None, units, 0)

    def on_own_g(self, value):
        """Use another g of the user for the field axis."""
        if self.chk_g.isChecked():
            self._change_axis(value, self.units, self._unit)

    def on_curve(self, checked):
        """Show or hide the broadened curve."""
        for widget in (
            self.spin_width,
            self.combo_shape,
            self.combo_mode,
            self.btn_curve,
        ):
            widget.setEnabled(checked)
        self.redraw()

    def on_auto(self, checked):
        """Choose the range from the lines, or leave it to the user."""
        self.spin_min.setEnabled(not checked)
        self.spin_max.setEnabled(not checked)
        self.redraw()

    @staticmethod
    def _set_silently(spin, value, decimals, step):
        spin.blockSignals(True)
        spin.setDecimals(decimals)
        spin.setSingleStep(step)
        spin.setValue(value)
        spin.blockSignals(False)

    def _show_width(self, width_mhz):
        scale, decimals = self._scale(), self.units[self._unit][1]
        step = {"mT": 0.01, "G": 0.1}.get(self.units[self._unit][0], 0.1)
        value = max(width_mhz * scale, 10.0**-decimals)
        self._set_silently(self.spin_width, value, decimals, step)

    def _show_range(self, low_mhz, high_mhz):
        decimals = self.units[self._unit][1]
        for spin, offset in ((self.spin_min, low_mhz), (self.spin_max, high_mhz)):
            self._set_silently(spin, self._position(offset), decimals, 1.0)

    # -- units ---------------------------------------------------------------

    def _in_field(self):
        """Whether the axis is a field, which needs a g value."""
        return self.units[self._unit][0] != _OFFSET

    def _scale(self):
        """Axis units per MHz."""
        name = self.units[self._unit][0]
        if name == _OFFSET:
            return 1.0
        return sim.mt_per_mhz(self._g) * (10.0 if name == "G" else 1.0)

    def _center(self):
        """The centre of the spectrum on the axis."""
        if not self._in_field():
            return 0.0
        return self.spin_frequency.value() * 1e3 * self._scale()

    def _position(self, offset_mhz):
        return self._center() + offset_mhz * self._scale()

    def _offset(self, position):
        return (position - self._center()) / self._scale()

    # -- settings ----------------------------------------------------------

    def load_settings(self):
        """Restore the choices of the last window."""
        saved = load_section(self.settings_file, _SETTINGS_KEY)

        def number(key, default):
            value = saved.get(key)
            return value if isinstance(value, (int, float)) else default

        controls = (
            self.combo_unit,
            self.combo_shape,
            self.combo_mode,
            self.chk_curve,
            self.spin_frequency,
        )
        for control in controls:
            control.blockSignals(True)
        for key, combo in (
            ("axis", self.combo_unit),
            ("shape", self.combo_shape),
            ("mode", self.combo_mode),
        ):
            position = combo.findText(str(saved.get(key)))
            if position >= 0:
                combo.setCurrentIndex(position)
        self._unit = self.combo_unit.currentIndex()
        self.chk_curve.setChecked(saved.get("curve") is True)
        self.spin_frequency.setValue(number("frequency_ghz", 9.5))
        for control in controls:
            control.blockSignals(False)
        key, default = _FIELD_WIDTH if self._in_field() else _OFFSET_WIDTH
        to_mhz = sim.mt_per_mhz(self._g) if self._in_field() else 1.0
        self._show_width(number(key, default) / to_mhz)

    def save_settings(self):
        """Remember what does not depend on the molecule, so not a chosen g."""
        saved = load_section(self.settings_file, _SETTINGS_KEY)
        saved.update(
            shape=self.combo_shape.currentText(),
            mode=self.combo_mode.currentText(),
            curve=self.chk_curve.isChecked(),
        )
        width = self.spin_width.value()
        if self._in_field():
            saved["width_mt"] = width / (10.0 if self.combo_unit.currentIndex() else 1)
        else:
            saved["width_mhz"] = width
        saved["frequency_ghz"] = self.spin_frequency.value()
        if self.g_values:  # else the window opened without this choice
            saved["axis"] = self.combo_unit.currentText()
        save_section(self.settings_file, _SETTINGS_KEY, saved)

    def reject(self):
        """Route Esc through close() so that the settings are saved."""
        self.close()

    def closeEvent(self, event):
        """Save the settings."""
        self.save_settings()
        event.accept()

    # -- spectrum ----------------------------------------------------------

    def _model(self):
        """(splitting in MHz, spin) of the ticked nuclei."""
        return [
            (a, n["spin"])
            for n, a in zip(self.nuclei, average_couplings(self.nuclei))
            if n["used"]
        ]

    def _range(self):
        """Ends of the axis as offsets in MHz."""
        if not self.chk_auto.isChecked():
            low, high = sorted(
                self._offset(s.value()) for s in (self.spin_min, self.spin_max)
            )
            return low, max(high, low + 1e-3)
        reach = sim.half_extent(self._model())
        margin = 0.15 * reach or 10.0
        if self.chk_curve.isChecked():
            margin = max(margin, 8 * self.spin_width.value() / self._scale())
        self._show_range(-reach - margin, reach + margin)
        return -reach - margin, reach + margin

    def lines(self, tolerance_mhz=0.0):
        """(positions on the axis, intensities with a maximum of 1)."""
        offsets, heights = sim.hyperfine_lines(0.0, self._model(), tolerance_mhz)
        return self._position(offsets), heights / heights.max()

    def _curve(self):
        """(positions on the axis, intensity with a maximum of 1, drawn width in MHz)."""
        low, high = self._range()
        offsets, intensity, width = sim.simulate(
            0.0,
            self._model(),
            self.spin_width.value() / self._scale(),
            low,
            high,
            gaussian=self.combo_shape.currentIndex() == 1,
            derivative=self.combo_mode.currentIndex() != 1,
        )
        peak = abs(intensity).max() if len(intensity) else 0.0
        return (
            self._position(offsets),
            intensity / peak if peak > 0 else intensity,
            width,
        )

    def axis_label(self):
        """Quantity and unit of the axis."""
        if self._in_field():
            return f"Magnetic field ({self.units[self._unit][0]})"
        return "Offset from the centre (MHz)"

    def curves(self):
        """The axis and the broadened curve."""
        position, intensity, _width = self._curve()
        return (
            [self.axis_label(), f"{self.combo_mode.currentText()} (arb. units)"],
            [position, intensity],
        )

    def notes(self, curve):
        """What is calculated, what was chosen and what is missing, one line each."""
        texts = []
        if self.g_values:
            texts.append(f"Calculated: {self.coupling_label}, g(iso) = {self._g:.5f}")
        else:
            texts.append(f"Calculated: {self.coupling_label}; g not calculated")
        chosen = []
        if self._in_field():
            if not self.g_values:
                chosen.append(f"g = {self._g:.7g}")
            chosen.append(f"microwave frequency {self.spin_frequency.value():g} GHz")
        if curve:
            unit = self.units[self._unit][0]
            chosen.append(
                f"{self.combo_shape.currentText()} lines, ΔBpp = "
                f"{self.spin_width.value():g} {unit}"
            )
        if chosen:
            texts.append(f"Chosen, not calculated: {', '.join(chosen)}")
        groups = {}
        for n in self.nuclei:
            if n["group"]:
                groups.setdefault(n["group"], []).append((n["index"], n["symbol"]))
        if groups:
            names = "; ".join(sim.atom_names(g) for g in groups.values())
            texts.append(f"Averaged couplings: {names}")
        for reason, atoms in self.missing.items():
            texts.append(f"{reason}: {sim.atom_names(atoms)}")
        left_out = [(n["index"], n["symbol"]) for n in self.nuclei if not n["used"]]
        if left_out:
            texts.append(f"Left out: {sim.atom_names(left_out)}")
        return texts

    def redraw(self, _value=None):
        """Recompute and draw the spectrum and update the texts."""
        low, high = self._range()
        # Lines that the plot cannot separate are drawn as one, with their sum.
        lines, heights = self.lines((high - low) / 500)
        curve = self.chk_curve.isChecked()
        axes = self.canvas.axes
        axes.clear()
        base, bottom, top, drawn = 0.0, 0.0, 1.08, None
        if curve:
            x, y, drawn = self._curve()
            axes.plot(x, y, color="#1f5fa8", lw=1.3)
            bottom = -1.08 if self.combo_mode.currentIndex() != 1 else -0.04
            # The lines get a strip of their own below the curve.
            strip = 0.2 * (top - bottom)
            base = bottom = bottom - strip
            heights = 0.9 * strip * heights
        axes.vlines(lines, base, base + heights, color="#c0392b", lw=1.2)
        axes.set_ylim(bottom, top)
        axes.set_xlim(self._position(low), self._position(high))
        axes.set_yticks([])
        axes.ticklabel_format(axis="x", useOffset=False)
        axes.set_xlabel(self.axis_label())
        axes.set_ylabel(
            f"{self.combo_mode.currentText()} (arb. units)"
            if curve
            else "Relative intensity"
        )
        notes = [part for n in self.notes(curve) for part in textwrap.wrap(n, 110)]
        axes.set_title("\n".join(notes), fontsize=8, loc="left", color="#444444")
        self._update_texts(drawn)
        self.canvas.draw_idle()

    def _update_texts(self, drawn):
        unit, decimals = self.units[self._unit]
        scale = self._scale()
        text = f"{self.source_text} First-order positions"
        if self._in_field():
            to_mt = sim.mt_per_mhz(self._g)
            shift = sim.second_order_shift(
                sim.resonance_field(self.spin_frequency.value(), self._g),
                [(a * to_mt, spin) for a, spin in self._model()],
            )
            shift *= scale / to_mt
            text += (
                f"; second-order shifts, here up to {shift:.2g} {unit}, are left out"
            )
        text += "."
        if any(n["symbol"] in sim.MOSTLY_NONMAGNETIC for n in self.nuclei):
            text += (
                " Nuclei of elements whose magnetic isotopes are rare in nature, such as "
                "13C and 17O, are left out until you tick them."
            )
        if drawn and drawn * scale > self.spin_width.value() * 1.001:
            text += (
                f" The range is too large for the chosen width: lines are drawn "
                f"{drawn * scale:.{decimals}f} {unit} wide."
            )
        self.lbl_values.setText(text)
        self.table.blockSignals(True)
        self.table.horizontalHeaderItem(_SPLITTING_COLUMN).setText(
            f"Splitting ({unit})"
        )
        for r, (n, a) in enumerate(zip(self.nuclei, average_couplings(self.nuclei))):
            self.table.item(r, _SPLITTING_COLUMN).setText(
                f"{abs(a) * scale:.{decimals}f}"
            )
            self.table.item(r, _AVERAGE_COLUMN).setText(
                f"{a:.4f} MHz (group {n['group']})" if n["group"] else ""
            )
        self.table.blockSignals(False)

    # -- export --------------------------------------------------------------

    def _write(self, suffix, headers, columns, curve):
        path, _ = QFileDialog.getSaveFileName(
            self,
            "Save Data",
            get_default_export_path(self._source, suffix, ".csv"),
            "CSV Files (*.csv)",
        )
        if not path:
            return
        notes = [[f"# {text}"] for text in self.notes(curve)]
        rows = [[f"{v:.8g}" for v in row] for row in zip(*columns)]
        if write_csv(self, path, notes[0], notes[1:] + [headers] + rows):
            notify(self, f"Data saved to: {os.path.basename(path)}", 5000)

    def save_lines(self, _checked=False):
        """Save position and relative intensity of every line."""
        headers = [self.axis_label(), "Relative intensity"]
        self._write("_epr_lines", headers, self.lines(), False)

    def save_csv(self, _checked=False):
        """Save the broadened curve."""
        self._write("_epr_curve", *self.curves(), True)
