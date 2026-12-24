"""Properties panel: scalar / global quantities from an GAMESS result.

Collects values that do not warrant a dedicated analysis panel (energy,
charge/multiplicity, dispersion correction, <S**2> spin contamination, ...).
"""

from PySide6.QtWidgets import (
    QDialog,
    QVBoxLayout,
    QHBoxLayout,
    QPushButton,
    QTabWidget,
)

from .bond_analysis import _make_table
from .result_tables import electric_tabs


class PropertiesDialog(QDialog):
    """Dialog listing scalar/global result properties (energy, charge, spin, ...)."""

    def __init__(self, parent, data):
        super().__init__(parent)
        self.setWindowTitle("Properties")
        self.resize(640, 440)

        rows = []
        energy = data.get("scf_energy")
        if energy is not None:
            rows.append(["SCF Energy (Eh)", f"{energy:.8f}"])
        elif data.get("scf_unconverged"):
            rows.append(["SCF Energy (Eh)", "SCF not converged"])
        rows.append(["Charge", str(data.get("charge", 0))])
        rows.append(["Multiplicity", str(data.get("mult", 1))])
        if data.get("version"):
            rows.append(["GAMESS Version", str(data["version"])])
        steps = data.get("scan_steps") or []
        if any(s.get("type") == "opt_cycle" for s in steps):
            rows.append(
                ["Optimization converged", "Yes" if data.get("converged") else "No"]
            )

        disp = data.get("dispersion")
        if disp is not None:
            rows.append(["Dispersion correction (Eh)", f"{disp:.8f}"])

        s2 = data.get("spin_s2")
        if s2 and s2.get("actual") is not None:
            rows.append(["⟨S²⟩", f"{s2['actual']:.4f}"])
            if s2.get("ideal") is not None:
                rows.append(["Ideal S(S+1)", f"{s2['ideal']:.4f}"])
            if s2.get("contamination") is not None:
                rows.append(["Spin contamination", f"{s2['contamination']:+.4f}"])

        layout = QVBoxLayout(self)
        tabs = QTabWidget()
        tabs.addTab(_make_table(["Property", "Value"], rows), "General")
        for title, headers, tab_rows in electric_tabs(data):
            tabs.addTab(_make_table(headers, tab_rows), title)
        layout.addWidget(tabs)

        btn_row = QHBoxLayout()
        btn_row.addStretch()
        btn_close = QPushButton("Close")
        btn_close.clicked.connect(self.close)
        btn_row.addWidget(btn_close)
        layout.addLayout(btn_row)
