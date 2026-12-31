"""Windows that show parsed results as tables, one tab per section of the output.

``*_tabs`` functions turn ``GamessParser.data`` into ``(title, headers, rows)``
tuples and return [] when the output has no such section, which is also how the
main window decides whether a menu entry is available.
"""

import csv
import logging
import os

from PySide6.QtWidgets import (
    QDialog,
    QFileDialog,
    QHBoxLayout,
    QLabel,
    QMessageBox,
    QPushButton,
    QTabWidget,
    QVBoxLayout,
)

from .bond_analysis import _make_table
from .utils import get_default_export_path, notify

#: Atomic units of energy in kcal/mol, CODATA 2018.
HARTREE_TO_KCAL = 627.5096080305927


def _rotational_tab(data):
    constants = data.get("rotational_constants") or []
    if not constants:
        return []
    names = "ABC" if len(constants) == 3 else ["B"] * len(constants)
    rows = [
        [name, "" if v is None else f"{v:.7f}".rstrip("0").rstrip(".") or "0"]
        for name, v in zip(names, constants)
    ]
    return [("Rotational Constants", ["Constant", "GHz"], rows)]


def _multipole_tab(data):
    rows = [
        [
            moment["title"],
            name,
            "" if value is None else f"{value + 0.0:.10g}",
            moment["unit"],
        ]
        for moment in data.get("multipoles") or []
        for name, value in moment["components"]
    ]
    if not rows:
        return []
    return [("Multipole Moments", ["Moment", "Component", "Value", "Unit"], rows)]


def electric_tabs(data):
    """Rotational constants, multipoles and polarizabilities."""
    tabs = _rotational_tab(data) + _multipole_tab(data)
    rows, higher = [], []
    for p in data.get("polarizabilities") or []:
        name = f"{p['method']}, ω = {p['frequency']:g} a.u."
        unit = p["unit"]
        for axis, values in zip("XYZ", p["tensor"]):
            rows.append([name, axis] + [f"{v + 0.0:.10g}" for v in values] + [unit])
        if p["isotropic"] is not None:
            rows.append([name, "isotropic", f"{p['isotropic']:.10g}", "", "", unit])
        for key, columns in (("beta", "X Y Z"), ("gamma", "XX YY ZZ")):
            for axis, values in p.get(key, []):
                for column, value in zip(columns.split(), values):
                    higher.append(
                        [
                            p["method"],
                            key.capitalize(),
                            axis + column,
                            f"{value + 0.0:.10g}",
                        ]
                    )
    if rows:
        headers = ["Calculation", "", "X", "Y", "Z", "Unit"]
        tabs.append(("Polarizability", headers, rows))
    if higher:
        headers = ["Calculation", "Quantity", "Component", "a.u."]
        tabs.append(("Hyperpolarizability", headers, higher))
    return tabs


def nuclear_tabs(data):
    """Spin density, density, potential and field gradient at the nuclei."""
    tables = data.get("nuclear_properties") or {}
    tabs = []
    for key, title, headers in (
        (
            "spin_density",
            "Spin Density",
            ["Atom", "Spin (a.u.)", "Alpha (a.u.)", "Beta (a.u.)"],
        ),
        ("density", "Electron Density", ["Point", "Density (a.u.)"]),
        (
            "potential",
            "Electrostatic Potential",
            ["Point", "Electronic (a.u.)", "Nuclear (a.u.)", "Total (a.u.)"],
        ),
        (
            "efg",
            "Electric Field / Gradient (a.u.)",
            ["Point", "EX", "EY", "EZ", "|E|", "XX", "YY", "ZZ", "XY", "XZ", "YZ"],
        ),
    ):
        rows = [
            [row["atom"]]
            + ["***" if v is None else f"{v + 0.0:.10g}" for v in row["values"]]
            for row in tables.get(key, [])
        ]
        if rows:
            # Without IEFLD=2 the field is printed alone.
            width = max(len(row) for row in rows)
            tabs.append((title, headers[:width], rows))
    return tabs


def solvation_tabs(data):
    """The PCM or SMD summary as GAMESS prints it."""
    solvation = data.get("solvation")
    if not solvation:
        return []
    tabs = [
        (title, ["Term", unit], [list(row) for row in solvation[key]])
        for key, title, unit in (
            ("kcal", "Energies (kcal/mol)", "kcal/mol"),
            ("hartree", "Energies (Eh)", "Eh"),
        )
        if solvation[key]
    ]
    names = {"SOLVNT": "Solvent", "EPS": "Dielectric constant (EPS)"}
    rows = [[names.get(k, k), v] for k, v in solvation["settings"]]
    tabs.append(("Model", ["Setting", "Value"], rows))
    return tabs


def interaction_tabs(data):
    """Terms of the LMOEDA, CMOEDA and Kitaura-Morokuma analyses."""
    return [
        (
            table["title"],
            ["Term", "Eh", "kcal/mol"],
            [[label, eh or "", kcal or ""] for label, eh, kcal in table["rows"]],
        )
        for table in data.get("interaction") or []
    ]


def soc_tabs(data):
    """Spin-mixed levels and the coupling constants between CI roots."""
    soc = data.get("soc")
    if not soc:
        return []
    tabs = []
    rows = [
        [k, f"{cm:.4f}", f"{eh:.10f}"]
        for k, (cm, eh) in enumerate(soc["levels"], start=1)
    ]
    if rows:
        headers = ["State", "Relative energy (cm⁻¹)", "Energy (Eh)"]
        tabs.append(("Spin-Mixed States", headers, rows))
    rows = [
        [
            f"CI {c['ci'][0]} root {c['root'][0]} (mult. {c['mult'][0]})",
            f"CI {c['ci'][1]} root {c['root'][1]} (mult. {c['mult'][1]})",
            f"{c['full']:.2f}",
            f"{c['one_electron']:.2f}",
        ]
        for c in soc["couplings"]
    ]
    if rows:
        headers = ["State 1", "State 2", "Full (cm⁻¹)", "One-electron only (cm⁻¹)"]
        tabs.append(("Coupling Constants", headers, rows))
    return tabs


class ResultTableDialog(QDialog):
    """A window of tables that can be copied, or exported one tab at a time.

    *action* is the (label, slot) of one more button.
    """

    def __init__(self, parent, title, tabs, source=None, action=None):
        super().__init__(parent)
        self.setWindowTitle(title)
        self.resize(860, 520)
        self._tabs = list(tabs)
        self._source = source

        layout = QVBoxLayout(self)
        self.tab_widget = QTabWidget()
        for name, headers, rows in self._tabs:
            self.tab_widget.addTab(_make_table(headers, rows), name)
        layout.addWidget(self.tab_widget)
        layout.addWidget(QLabel("Ctrl+C copies the selection."))

        buttons = QHBoxLayout()
        btn_csv = QPushButton("Export Tab (CSV)")
        btn_csv.clicked.connect(self.save_csv)
        buttons.addWidget(btn_csv)
        if action:
            btn_action = QPushButton(action[0])
            btn_action.clicked.connect(action[1])
            buttons.addWidget(btn_action)
        buttons.addStretch()
        btn_close = QPushButton("Close")
        btn_close.clicked.connect(self.close)
        buttons.addWidget(btn_close)
        layout.addLayout(buttons)

    def save_csv(self, _checked=False):
        """Export the current tab."""
        index = self.tab_widget.currentIndex()
        if not 0 <= index < len(self._tabs):
            return
        _name, headers, rows = self._tabs[index]
        path, _ = QFileDialog.getSaveFileName(
            self,
            "Export Table",
            get_default_export_path(self._source, suffix="_table", extension=".csv"),
            "CSV Files (*.csv)",
        )
        if path and write_csv(self, path, headers, rows):
            notify(self, f"Table saved to: {os.path.basename(path)}", 5000)


def write_csv(owner, path, headers, rows):
    """Write a table to *path*; reports a failure and returns whether it worked."""
    try:
        # The BOM makes Excel read the units in the headers as UTF-8.
        with open(path, "w", newline="", encoding="utf-8-sig") as fh:
            writer = csv.writer(fh)
            writer.writerow(headers)
            writer.writerows(rows)
    except OSError as e:
        logging.warning("Could not write %s: %s", path, e)
        QMessageBox.critical(owner, "Export Error", f"Could not save the table:\n{e}")
        return False
    return True
