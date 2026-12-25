"""The features the GAMESS analyzer claims, with the real output that shows each."""

# Every claimed window: (fixture, main-window slot, window class).
CLAIMS = [
    ("basic/water_rhf_mo", "show_scf_trace", "SCFTraceDialog"),
    ("basic/o2_uhf_opt", "show_scf_trace", "SCFTraceDialog"),
    ("basic/water_rhf_mo", "show_mo_analyzer", "MODialog"),
    ("basic/h2co_cct_mo", "show_mo_analyzer", "MODialog"),
    ("basic/water_ccq_mo", "show_mo_analyzer", "MODialog"),
    ("basic/o2_uhf_opt", "show_mo_analyzer", "MODialog"),
    ("basic/water_c2v_mo", "show_mo_analyzer", "MODialog"),
    ("basic/water_opt_freq", "show_trajectory", "TrajectoryResultDialog"),
    ("basic/hcn_irc", "show_trajectory", "TrajectoryResultDialog"),
    ("basic/water_drc", "show_trajectory", "TrajectoryResultDialog"),
    ("basic/methylene_mex", "show_trajectory", "TrajectoryResultDialog"),
    ("basic/water_casscf", "show_mo_analyzer", "MODialog"),
    ("basic/methylene_gvb", "show_mo_analyzer", "MODialog"),
    ("basic/water_dimer_fmo", "show_forces", "ForceViewerDialog"),
    ("basic/water_transitn", "show_tddft", "TDDFTDialog"),
    ("basic/water_gradient", "show_forces", "ForceViewerDialog"),
    ("basic/water_opt_freq", "show_forces", "ForceViewerDialog"),
    ("basic/water_rhf_mo", "show_charges", "ChargeDialog"),
    ("basic/water_pdc", "show_charges", "ChargeDialog"),
    ("basic/water_rhf_mo", "show_dipole", "DipoleDialog"),
    ("basic/water_raman", "show_freq", "FrequencyDialog"),
    ("basic/water_opt_freq", "show_freq", "FrequencyDialog"),
    ("basic/water_opt_freq", "show_thermal", "ThermalTableDialog"),
    ("basic/h2co_tddft", "show_tddft", "TDDFTDialog"),
    ("basic/ch3_utddft", "show_tddft", "TDDFTDialog"),
    ("basic/h2co_cis", "show_tddft", "TDDFTDialog"),
    ("basic/h2co_eomccsd", "show_tddft", "TDDFTDialog"),
    ("basic/methylene_spnflp", "show_tddft", "TDDFTDialog"),
    ("basic/methylene_mrsf", "show_tddft", "TDDFTDialog"),
    ("basic/water_surface2d", "show_trajectory", "TrajectoryResultDialog"),
    ("basic/methanol_nmr", "show_nmr", "NMRDialog"),
    ("basic/water_rhf_mo", "show_bond_analysis", "BondAnalysisDialog"),
    ("basic/water_mp2", "show_energy_components", "EnergyComponentsDialog"),
    ("basic/water_ccsdt", "show_energy_components", "EnergyComponentsDialog"),
    ("basic/water_d3", "show_properties", "PropertiesDialog"),
    ("basic/water_rhf_mo", "show_properties", "PropertiesDialog"),
    ("result_tables/tdhf", "show_properties", "PropertiesDialog"),
    ("result_tables/finite_field", "show_properties", "PropertiesDialog"),
    ("result_tables/nuclei", "show_density", "DensityDialog"),
    ("basic/water_rhf_mo", "show_density", "DensityDialog"),
    ("result_tables/nuclei", "show_dos", "DosDialog"),
    ("basic/water_rhf_mo", "show_dos", "DosDialog"),
    ("result_tables/nuclei", "show_nuclei", "ResultTableDialog"),
    ("result_tables/soc", "show_soc", "ResultTableDialog"),
    ("result_tables/smd", "show_solvation", "ResultTableDialog"),
    ("result_tables/pcm", "show_solvation", "ResultTableDialog"),
    ("result_tables/lmoeda", "show_interaction", "ResultTableDialog"),
    ("result_tables/lmoeda_dft", "show_interaction", "ResultTableDialog"),
    ("result_tables/morokuma", "show_interaction", "ResultTableDialog"),
]

# (fixture, slot, controls that must be there, controls that must not).
CONTROLS = [
    (
        "basic/water_opt_freq",
        "show_trajectory",
        {"Play", "Save GIF"},
        {"Load MEP TRJ", "Scan Points", "Coordinate"},
    ),
    ("basic/h2co_tddft", "show_tddft", {"Export Sticks (CSV)"}, {"CD", "Absorption"}),
    ("basic/methanol_nmr", "show_nmr", {"Export CSV"}, {"Simulate Coupling"}),
    (
        "basic/water_raman",
        "show_freq",
        {"Open IR/Raman Spectrum..."},
        {"Show Dipole Change"},
    ),
]

TABS = [
    ("basic/water_rhf_mo", "show_bond_analysis", "Mayer", "NBO"),
    ("basic/water_raman", "show_freq", "Mode Vectors", "Dipole"),
    ("result_tables/tdhf", "show_properties", "Polarizability", "Hyperpolarizability"),
    ("result_tables/nuclei", "show_nuclei", "Spin Density", "Mössbauer"),
]

# (fixture, slot, list column that must be there, list column that must not).
COLUMNS = [
    ("basic/water_raman", "show_freq", "Depol. ratio", None),
    ("basic/water_opt_freq", "show_freq", None, "Depol. ratio"),
]

# (fixture, button attribute): a job that has the result enables the button.
BUTTONS = [
    ("basic/water_rhf_mo", "btn_scf"),
    ("basic/water_rhf_mo", "btn_mo"),
    ("basic/water_opt_freq", "btn_traj"),
    ("basic/hcn_irc", "btn_traj"),
    ("basic/water_casscf", "btn_mo"),
    ("basic/water_transitn", "btn_tddft"),
    ("basic/water_gradient", "btn_forces"),
    ("basic/water_rhf_mo", "btn_charge"),
    ("basic/water_rhf_mo", "btn_dipole"),
    ("basic/water_raman", "btn_freq"),
    ("basic/water_opt_freq", "btn_therm"),
    ("basic/h2co_tddft", "btn_tddft"),
    ("basic/methanol_nmr", "btn_nmr"),
]

# (fixture, button attribute): a job without the result leaves it disabled.
DISABLED = [
    ("basic/water_rhf_mo", "btn_freq"),
    ("basic/water_rhf_mo", "btn_tddft"),
    ("basic/water_rhf_mo", "btn_nmr"),
    ("basic/water_rhf_mo", "btn_traj"),
    ("basic/water_rhf_mo", "btn_forces"),
    ("basic/water_rhf_mo", "btn_therm"),
    ("basic/methanol_nmr_abnormal", "btn_mo"),
]
