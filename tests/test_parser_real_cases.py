"""Parser cases found by running GAMESS's own example inputs through it.

Each fixture is a small job written for this suite that shows the same output
layout: atoms named in words, an effective core potential, a saddle point,
GVB and MCSCF orbitals, FMO, IRC, DRC, MEX and TRANSITN runs.
"""

import importlib
import os
import sys
import types
import unittest

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
_SAMPLES = os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "sample_outputs", "basic"
)
_PKG = "_gamess_parser_cases"


def _module(name):
    if _PKG not in sys.modules:
        package = types.ModuleType(_PKG)
        package.__path__ = [os.path.join(_ROOT, "gamess_result_analyzer")]
        package.PLUGIN_VERSION = "test"
        sys.modules[_PKG] = package
    return importlib.import_module(f"{_PKG}.{name}")


def _parse(name):
    parser = _module("parser").GAMESSParser()
    with open(os.path.join(_SAMPLES, name + ".out"), encoding="utf-8") as handle:
        parser.load_from_memory(handle.read(), name + ".out")
    return parser.data


def _text(name):
    with open(os.path.join(_SAMPLES, name + ".out"), encoding="utf-8") as handle:
        return handle.read()


def _parse_text(text):
    parser = _module("parser").GAMESSParser()
    parser.load_from_memory(text, "edited.out")
    return parser.data


class TestAtomsNamedInWords(unittest.TestCase):
    """$DATA may call an atom OXYGEN or N1; most tables print that name."""

    def test_the_fixture_prints_the_names(self):
        with open(
            os.path.join(_SAMPLES, "water_named_hessian.out"), encoding="utf-8"
        ) as f:
            self.assertIn("1 OXYGEN ", f.read())

    def test_gradient(self):
        gradients = _parse("water_named_hessian")["gradients"]
        self.assertEqual([g["atom_sym"] for g in gradients], ["O", "H", "H"])
        self.assertAlmostEqual(gradients[0]["vector"][2], -0.060161565)

    def test_mulliken_and_lowdin_charges(self):
        charges = _parse("water_named_hessian")["charges"]
        self.assertEqual([c["atom_sym"] for c in charges["Mulliken"]], ["O", "H", "H"])
        self.assertAlmostEqual(charges["Mulliken"][0]["charge"], -0.365058)
        self.assertEqual(len(charges["Lowdin"]), 3)

    def test_fitted_charges_carry_the_element(self):
        rows = _parse("water_named_pdc")["charges"]["CHELPG"]
        self.assertEqual([r["atom_sym"] for r in rows], ["O", "H", "H"])
        self.assertAlmostEqual(rows[0]["charge"], -0.9362)

    def test_normal_modes_have_their_vectors(self):
        modes = _parse("water_named_hessian")["frequencies"]
        self.assertEqual(
            [round(m["freq"], 2) for m in modes], [2049.6, 4489.64, 4788.56]
        )
        for mode in modes:
            self.assertEqual(len(mode["vector"]), 3)
            self.assertGreater(sum(abs(v) for row in mode["vector"] for v in row), 0.1)

    def test_optimization_steps_carry_their_gradients(self):
        steps = _parse("water_named_opt")["scan_steps"]
        self.assertEqual(len(steps), 7)
        for step in steps:
            self.assertEqual(len(step["gradients"]), 3)

    def test_nmr_shieldings(self):
        rows = _parse("water_named_nmr")["nmr_shielding"]
        self.assertEqual([r["atom_sym"] for r in rows], ["O", "H", "H"])
        self.assertAlmostEqual(rows[0]["shielding"], 326.7525)
        self.assertAlmostEqual(rows[1]["shielding"], 32.7256)

    def test_names_ending_in_a_number(self):
        data = _parse("nh3_planar_hessian")
        self.assertEqual(
            [g["atom_sym"] for g in data["gradients"]], ["N", "H", "H", "H"]
        )
        self.assertEqual(len(data["charges"]["Mulliken"]), 4)


class TestSaddlePointModes(unittest.TestCase):
    """An imaginary mode comes first, so the rotations are modes 2 to 7, not 1 to 6."""

    def test_only_the_vibrations_remain(self):
        modes = _parse("nh3_planar_hessian")["frequencies"]
        self.assertEqual(
            [round(m["freq"], 2) for m in modes],
            [-1117.93, 1852.15, 1852.15, 4086.21, 4427.9, 4427.91],
        )

    def test_every_mode_moves_every_atom_row(self):
        for mode in _parse("nh3_planar_hessian")["frequencies"]:
            self.assertEqual(len(mode["vector"]), 4)


class TestEffectiveCorePotential(unittest.TestCase):
    """The orbitals hold only the electrons the potential keeps."""

    def test_restricted_occupations(self):
        orbitals = _parse("h2s_ecp_mo")["mo_coeffs"]
        occupations = [orbitals[f"{i}_restricted"]["occ"] for i in range(len(orbitals))]
        self.assertEqual(occupations[:5], [2.0, 2.0, 2.0, 2.0, 0.0])
        self.assertEqual(sum(occupations), 8.0)

    def test_the_homo_is_the_fourth_orbital(self):
        energies = _parse("h2s_ecp_mo")["orbital_energies"]
        occupied = [o for o in energies if o["type"] == "occupied"]
        self.assertEqual(len(occupied), 4)
        self.assertAlmostEqual(occupied[-1]["energy"], -0.3891)

    def test_unrestricted_occupations(self):
        orbitals = _parse("sh_ecp_uhf")["mo_coeffs"]
        alpha = sum(o["occ"] for key, o in orbitals.items() if key.endswith("_alpha"))
        beta = sum(o["occ"] for key, o in orbitals.items() if key.endswith("_beta"))
        self.assertEqual((alpha, beta), (4.0, 3.0))


class TestOrbitalEnergyColumns(unittest.TestCase):
    """Energies are F11.4: large ones touch and larger ones print as asterisks."""

    def setUp(self):
        self.read = _module("parser_electronic")._orbital_energies

    def test_ordinary_row(self):
        row = "                  -10.5650    -0.7114    -0.4428     0.2820     0.4001"
        self.assertEqual(self.read(row, 5), [-10.565, -0.7114, -0.4428, 0.282, 0.4001])

    def test_values_that_touch(self):
        row = "                65902.3036133655.2718281698.9341652464.5063***********"
        values = self.read(row, 5)
        self.assertEqual(
            values[:4], [65902.3036, 133655.2718, 281698.9341, 652464.5063]
        )
        self.assertGreaterEqual(values[4], 999999.9999)

    def test_trailing_spaces_and_a_short_last_block(self):
        self.assertEqual(
            self.read("                   -0.5932     0.1584  ", 2), [-0.5932, 0.1584]
        )

    def test_a_real_table_keeps_its_energies(self):
        orbitals = _parse("h2s_ecp_mo")["mo_coeffs"]
        energies = [orbitals[f"{i}_restricted"]["energy"] for i in range(len(orbitals))]
        self.assertEqual(energies, sorted(energies))
        self.assertAlmostEqual(energies[0], -1.005)


class TestBondOrderTable(unittest.TestCase):
    """The table ends at the valence heading, which spans two lines."""

    def test_only_the_printed_pairs_are_read(self):
        bonds = _parse("water_rhf_mo")["mayer_bond_orders"]
        self.assertEqual(
            [(b["atom_idx1"], b["atom_idx2"]) for b in bonds], [(0, 1), (0, 2)]
        )

    def test_pairs_outside_the_structure_are_dropped(self):
        parser = _module("parser").GAMESSParser()
        parser.lines = [
            "          BOND ORDER AND VALENCE ANALYSIS     BOND ORDER THRESHOLD=0.050",
            "          -------------------------------",
            "  ATOM PAIR DIST  ORDER      ATOM PAIR DIST  ORDER",
            "    1   2  0.957  0.942        4   5  0.957  0.957",
            "",
            "                       TOTAL       BONDED        FREE",
            "      ATOM            VALENCE     VALENCE     VALENCE",
            "    1 O                 1.934       1.934      -0.000",
            "    7   0  1.000  1.000",
        ]
        parser.data["atoms"] = ["O", "H", "H"]
        parser.parse_mayer_bond_orders()
        self.assertEqual(len(parser.data["mayer_bond_orders"]), 1)


class TestCorrelatedOrbitals(unittest.TestCase):
    def test_gvb_pair_orbitals_share_two_electrons(self):
        occ = [o["occ"] for o in _parse("methylene_gvb")["orbital_energies"]]
        self.assertEqual(occ[:3], [2.0, 2.0, 2.0])
        self.assertAlmostEqual(occ[3] + occ[4], 2.0, places=4)
        self.assertGreater(occ[3], 1.9)
        self.assertAlmostEqual(sum(occ), 8.0, places=4)

    def test_mcscf_natural_orbitals_carry_occupations(self):
        orbitals = _parse("water_casscf")["orbital_energies"]
        occ = [o["occ"] for o in orbitals]
        self.assertAlmostEqual(sum(occ), 10.0, places=3)
        self.assertEqual(occ[0], 2.0)
        self.assertTrue(all(0.0 < v < 2.0 for v in occ[1:7]))
        self.assertTrue(all(v == 0.0 for v in occ[7:]))
        # A canonicalized core keeps its energy; a natural orbital has none.
        self.assertLess(orbitals[0]["energy"], -20.0)
        self.assertIsNone(orbitals[3]["energy"])


class TestFMO(unittest.TestCase):
    """Each fragment prints its own SCF; the FMO properties describe the dimer."""

    def setUp(self):
        self.data = _parse("water_dimer_fmo")

    def test_energy_and_structure_of_the_whole_system(self):
        self.assertAlmostEqual(self.data["scf_energy"], -149.933304241)
        self.assertEqual(self.data["atoms"], ["O", "H", "H", "O", "H", "H"])
        self.assertEqual(self.data["coords"][3], [2.9, 0.0, 0.0])

    def test_gradient_of_every_atom(self):
        grads = self.data["gradients"]
        self.assertEqual(len(grads), 6)
        for k in range(3):
            self.assertAlmostEqual(sum(g["vector"][k] for g in grads), 0.0, places=5)

    def test_no_fragment_orbitals_or_charges(self):
        self.assertEqual(self.data["mo_coeffs"], {})
        self.assertEqual(self.data["charges"], {})


class TestPaths(unittest.TestCase):
    def test_irc_starts_at_the_saddle_point(self):
        steps = _parse("hcn_irc")["scan_steps"]
        self.assertEqual(
            [s["scan_coord"] for s in steps], [0.0, 0.29986, 0.59961, 0.89932]
        )
        self.assertAlmostEqual(steps[0]["energy"], -91.5648510305)
        self.assertAlmostEqual(steps[-1]["energy"], -91.5878383864)
        self.assertEqual([len(s["gradients"]) for s in steps], [0, 3, 3, 3])

    def test_drc_has_a_point_per_time(self):
        steps = _parse("water_drc")["scan_steps"]
        self.assertEqual(len(steps), 7)
        self.assertEqual([s["scan_coord"] for s in steps[:3]], [0.0, 0.2, 0.4])
        self.assertTrue(all(len(s["coords"]) == 3 for s in steps))
        self.assertTrue(all(len(s["gradients"]) == 3 for s in steps))

    def test_mex_steps_and_the_crossing(self):
        data = _parse("methylene_mex")
        steps = data["scan_steps"]
        self.assertGreater(len(steps), 5)
        self.assertTrue(all("energy_2" in s for s in steps))
        last = steps[-1]
        self.assertAlmostEqual(last["energy"], last["energy_2"], places=4)
        self.assertTrue(data["converged"])
        # Energy, multiplicity and <S**2> are all the first state's, a triplet.
        self.assertAlmostEqual(data["scf_energy"], last["energy"], delta=1e-7)
        self.assertEqual(data["mult"], 3)
        self.assertEqual(data["spin_s2"]["ideal"], 2.0)


class TestTransitionMoments(unittest.TestCase):
    def test_transition_from_the_lowest_state(self):
        data = _parse("water_transitn")
        self.assertAlmostEqual(data["scf_energy"], -75.0118945209)
        states = data["tddft"]
        self.assertEqual(len(states), 1)
        self.assertAlmostEqual(states[0]["energy_ev"], 16.6943, places=3)
        self.assertAlmostEqual(states[0]["osc"], 0.064135)


class TestExcitedStatesOfOtherMethods(unittest.TestCase):
    def test_cis_states(self):
        # h2co_cis.out: "1A     0.1724434522     4.6924 ...", f = 0.000000 / 0.001254
        states = _parse("h2co_cis")["tddft"]
        self.assertEqual([s["state"] for s in states], [1, 2, 3, 4])
        self.assertEqual({s["mult"] for s in states}, {1})
        for state, ev in zip(states, (4.6924, 10.0148, 10.3399, 11.6616)):
            self.assertAlmostEqual(state["energy_ev"], ev, places=3)
        self.assertEqual(
            [s["osc"] for s in states], [0.0, 0.001254, 0.209472, 0.370860]
        )
        self.assertIn("8 -> 9 (coeff: 0.98327477)", states[0]["transitions"])

    def test_unrestricted_tddft_states_have_no_symmetry_label(self):
        # ch3_utddft.out: "5   7  (ALP)  0.139207" and "4   5  (BET)  -0.989200"
        states = _parse("ch3_utddft")["tddft"]
        self.assertEqual(len(states), 4)
        self.assertEqual({s["mult"] for s in states}, {2})
        self.assertAlmostEqual(states[0]["energy_ev"], 7.287, places=3)
        self.assertAlmostEqual(states[2]["osc"], 0.000676, places=6)
        self.assertEqual(
            states[0]["transitions"][:2],
            ["5a -> 7a (coeff: 0.139207)", "4b -> 5b (coeff: -0.989200)"],
        )

    def test_eom_ccsd_states_have_no_oscillator_strength(self):
        states = _parse("h2co_eomccsd")["tddft"]
        for state, ev in zip(states, (4.171, 9.626, 10.449)):
            self.assertAlmostEqual(state["energy_ev"], ev, places=3)
            self.assertNotIn("osc", state)
        self.assertEqual(
            states[1]["transitions"],
            ["6 -> 9 (coeff: 0.6719172982)", "6 -> 13 (coeff: 0.0811733639)"],
        )

    def test_a_cis_job_shows_the_charges_and_dipole_of_its_scf_energy(self):
        # The state's own set, printed last, has C -0.472669 and 0.767046 D.
        data = _parse("h2co_cis")
        self.assertAlmostEqual(data["scf_energy"], -113.8655012743)
        self.assertEqual(data["charges"]["Mulliken"][0]["charge"], 0.134413)
        self.assertEqual(data["dipole"]["magnitude_debye"], 2.730779)

    def test_a_cis_strength_that_was_not_printed_is_not_zero(self):
        text = _text("h2co_cis").split("CIS TRANSITION DIPOLE MOMENTS AND")[0]
        states = _parse_text(text)["tddft"]
        self.assertEqual(len(states), 4)
        self.assertFalse([s for s in states if "osc" in s])

    def test_cis_strengths_in_a_column_of_the_table(self):
        text = _text("h2co_cis").split("CIS TRANSITION DIPOLE MOMENTS AND")[0]
        row = "83397.13     119.91"
        self.assertEqual(text.count(row), 1)
        states = _parse_text(text.replace(row, row + "     0.209472"))["tddft"]
        self.assertEqual([s.get("osc") for s in states], [None, None, 0.209472, None])

    def test_eom_roots_numbered_again_keep_their_amplitudes(self):
        text = _text("h2co_eomccsd")
        for number in ("2", "3"):
            text = text.replace(
                f"TOTAL ENERGY OF ROOT   {number}", "TOTAL ENERGY OF ROOT   1"
            )
        self.assertEqual(_parse_text(text)["tddft"], _parse("h2co_eomccsd")["tddft"])

    def test_spin_flip_states_carry_no_multiplicity(self):
        text = _text("ch3_utddft")
        self.assertEqual(text.count("TDDFT =EXCITE"), 1)
        states = _parse_text(text.replace("TDDFT =EXCITE", "TDDFT =SPNFLP"))["tddft"]
        self.assertEqual({s["mult"] for s in states}, {None})

    def test_a_numeric_column_is_not_taken_as_a_label(self):
        # An extra column would shift 7.287 eV into the label's place.
        text = _text("ch3_utddft")
        row = "-39.5381890685    7.287"
        self.assertEqual(text.count(row), 1)
        states = _parse_text(text.replace(row, row + "     0.754"))["tddft"]
        self.assertNotIn(1, [s["state"] for s in states])

    def test_mrsf_states_are_counted_from_the_lowest(self):
        # "1  ->  3   2.459 ... 0.0025"; the reference prints S-SQUARED = 2.000.
        data = _parse("methylene_mrsf")
        states = data["tddft"]
        self.assertEqual([s["state"] for s in states], [2, 3, 4])
        for state, ev in zip(states, (0.796, 2.459, 7.007)):
            self.assertAlmostEqual(state["energy_ev"], ev, delta=6e-4)
        self.assertEqual([s["osc"] for s in states], [0.0016, 0.0025, 0.0])
        self.assertEqual({s["mult"] for s in states}, {1})
        self.assertIn("4a -> 5b (coeff: 0.970557)", states[1]["transitions"])
        self.assertEqual(data["spin_s2"]["actual"], 2.0)

    def test_spin_flip_states_have_no_strength(self):
        # Totals -39.0949105686 (state 1) and -39.0870668057 (state 2).
        data = _parse("methylene_spnflp")
        states = data["tddft"]
        self.assertAlmostEqual(
            states[0]["energy_ev"], (39.0949105686 - 39.0870668057) * 27.2114, places=4
        )
        self.assertEqual([s["s2"] for s in states], [0.0038, 0.0088, 0.0155])
        self.assertEqual({s["mult"] for s in states}, {None})
        self.assertFalse([s for s in states if "osc" in s])
        self.assertIn("5a -> 4b (coeff: -0.975117)", states[0]["transitions"])
        self.assertEqual(data["spin_s2"]["actual"], 2.0)

    def test_a_strength_between_excited_states_is_not_the_last_states(self):
        # Every triplet "IS OPTICALLY INACTIVE" from the singlet ground state.
        text = _text("h2co_cis_triplet_block")
        head, tail = text.split("TRANSITION BETWEEN EXCITED STATES", 1)
        self.assertIn("OSCILLATOR STRENGTH =    0.000000", tail)
        tail = tail.replace(
            "OSCILLATOR STRENGTH =    0.000000", "OSCILLATOR STRENGTH =    0.500000"
        )
        states = _parse_text(head + "TRANSITION BETWEEN EXCITED STATES" + tail)["tddft"]
        self.assertEqual([s["osc"] for s in states], [0.0] * 4)
        self.assertEqual({s["mult"] for s in states}, {3})

    def test_eom_strengths_from_the_ground_state(self):
        # 9.626 eV also has 0.00008152 from the state at 4.171 eV.
        states = _parse("h2co_eom_properties_block")["tddft"]
        self.assertEqual([s["osc"] for s in states], [0.0, 0.00294976, 0.05575633])


class TestTwoDimensionalSurface(unittest.TestCase):
    def test_the_grid_points_carry_both_coordinates(self):
        data = _parse("water_surface2d")
        self.assertEqual(
            [
                (s["scan_coord"], s["scan_coord2"], s["energy"])
                for s in data["scan_steps"]
            ],
            [
                (0.0, 0.0, -76.196625),
                (0.0, 0.1, -76.190477),
                (0.1, 0.0, -76.190477),
                (0.1, 0.1, -76.184723),
            ],
        )

    def test_the_structure_shown_is_the_last_points(self):
        data = _parse("water_surface2d")
        self.assertEqual(data["coords"], data["scan_steps"][-1]["coords"])
        self.assertEqual(data["coords"][1], [0.0, 0.83626, -0.53044])
        self.assertEqual(data["coords"][2], [0.0, -0.83626, -0.53044])

    def test_a_run_cut_after_an_scf_shows_the_structure_of_that_energy(self):
        # Point 2 is done, point 3 (x of atom 2 at 1.5803 bohr) has only its SCF.
        text = _text("water_surface2d")
        end = [i for i in range(len(text)) if text.startswith("FINAL RHF", i)][2]
        data = _parse_text(text[: text.index("\n", end) + 1])
        self.assertEqual(len(data["scan_steps"]), 2)
        self.assertAlmostEqual(data["scf_energy"], -76.0002580836)
        self.assertAlmostEqual(data["coords"][1][1], 1.5802988243 * 0.529177249)
        self.assertAlmostEqual(data["coords"][2][1], -1.4309005179 * 0.529177249)
        self.assertEqual((data["charges"], data["dipole"]), ({}, None))

    def test_a_point_without_an_energy_is_left_out(self):
        text = _text("water_surface2d")
        value = "HAS ENERGY VALUE     -76.196625"
        self.assertEqual(text.count(value), 1)
        data = _parse_text(text.replace(value, "HAS ENERGY VALUE       0.000000"))
        self.assertEqual(
            [s["energy"] for s in data["scan_steps"]],
            [-76.190477, -76.190477, -76.184723],
        )

    def test_points_of_two_levels_have_their_scf_energy(self):
        # "HAS ENERGY VALUE 0.000000" at every point of a job with two levels.
        steps = _parse("water_surface_two_levels_block")["scan_steps"]
        self.assertEqual(
            [s["energy"] for s in steps],
            [-76.0105049982, -76.0002580836, -75.9797153047],
        )

    def test_an_scf_that_did_not_converge_has_no_energy(self):
        data = _parse("water_surface_unconverged_block")
        self.assertIsNone(data["scf_energy"])
        # The orbitals are those of the last point, so its structure is shown.
        listing = _text("water_surface_unconverged_block").split("HAS ENERGY VALUE")
        x, y, z = (float(v) for v in listing[-1].splitlines()[2].split()[1:4])
        self.assertEqual(list(data["coords"][1]), [x, y, z])
        self.assertEqual(data["scan_steps"], [])


class TestDisplacedGeometries(unittest.TestCase):
    """Numerical derivatives print every displaced single point in full."""

    def test_an_optimization_shows_its_last_search_point(self):
        # Displaced: FINAL -76.0098665639, CCSD(T) -76.2078077657.
        data = _parse("water_numgrad_opt_block")
        self.assertEqual(data["scf_energy"], -76.0095881804)
        components = {c["label"]: c["value"] for c in data["energy_components"]}
        self.assertEqual(components["CCSD(T) Total"], -76.2078496994)

    def test_thermochemistry_uses_the_coupled_cluster_energy(self):
        thermal = _parse("water_ccsdt_hessian_block")["thermal"]
        self.assertEqual(thermal["electronic_energy"], -76.2075320972)


class TestMp2Paths(unittest.TestCase):
    def test_the_saddle_point_of_an_irc_has_its_mp2_energy(self):
        steps = _parse("hcn_mp2_irc")["scan_steps"]
        self.assertEqual(steps[0]["scan_coord"], 0.0)
        self.assertAlmostEqual(steps[0]["energy"], -93.0674684052, places=8)
        self.assertEqual(max(s["energy"] for s in steps), steps[0]["energy"])

    def test_a_saddle_energy_that_was_not_computed_is_left_out(self):
        # TSENGY=.F.: the first FINAL energy is that of a displaced structure.
        steps = _parse("hcn_mp2_irc_noets")["scan_steps"]
        self.assertEqual([s["scan_coord"] for s in steps], [0.09999, 0.19999, 0.29998])

    def test_a_saddle_energy_of_another_level_is_left_out(self):
        # A path at a level other than RHF or MP2: neither is its saddle's energy.
        text = _text("hcn_mp2_irc")
        value = "TOTAL ENERGY            =   -93.0677807"
        self.assertEqual(text.count(value), 1)
        text = text.replace(value, "TOTAL ENERGY            =   -93.0800000")
        self.assertNotIn(
            0.0, [s["scan_coord"] for s in _parse_text(text)["scan_steps"]]
        )

    def test_a_search_after_a_numerical_hessian(self):
        data = _parse("hcn_mp2_sadpoint")
        self.assertAlmostEqual(data["scf_energy"], -92.7912612788, places=8)
        parts = {c["label"]: c["value"] for c in data["energy_components"]}
        self.assertAlmostEqual(parts["MP2 Total"], -93.0674683957, places=8)
        self.assertAlmostEqual(
            data["thermal"]["electronic_energy"], -93.0674683957, places=8
        )
        energies = [s["energy"] for s in data["scan_steps"]]
        self.assertEqual(len(energies), 3)
        self.assertAlmostEqual(energies[0], -93.0673717704, places=8)
        self.assertTrue(all(len(s["coords"]) == 3 for s in data["scan_steps"]))


class TestOpenShellNbo(unittest.TestCase):
    """ch3_nbo7_block.out: totals first, then an alpha and a beta analysis."""

    @classmethod
    def setUpClass(cls):
        cls.data = _parse("ch3_nbo7_block")

    def test_charges_and_populations_are_the_totals(self):
        charges = [c["charge"] for c in self.data["charges"]["NBO"]]
        self.assertEqual(charges, [-0.48671, 0.16224, 0.16223, 0.16223])
        carbon = self.data["nbo_population"][0]
        self.assertEqual((carbon["charge"], carbon["total"]), (-0.48671, 6.48671))

    def test_both_spin_sets_are_listed(self):
        orbitals = self.data["nbo_orbitals"]
        self.assertEqual([o["spin"] for o in orbitals], ["alpha"] * 29 + ["beta"] * 29)
        lone = [o for o in orbitals if o["type"] == "LP"]
        self.assertEqual(
            [(o["spin"], o["occupancy"], o["energy"]) for o in lone],
            [("alpha", 0.99924, -0.22738)],
        )
        bonds = [o["hybrids"][0]["s_pct"] for o in orbitals if o["type"] == "BD"]
        self.assertEqual(bonds, [33.33] * 3 + [33.29] * 3)
        self.assertEqual(
            [(p["spin"], p["e2_kcal"]) for p in self.data["nbo_perturbation"]],
            [("alpha", 0.33)] * 3,
        )

    def test_lewis_totals_per_spin(self):
        alpha, beta = self.data["nbo_totals"], self.data["nbo_totals_beta"]
        self.assertEqual((alpha["spin"], alpha["lewis"]), ("alpha", 4.99762))
        self.assertEqual((beta["spin"], beta["lewis"]), ("beta", 3.99915))

    def test_a_spin_density_is_not_an_energy(self):
        self.assertEqual({row["energy"] for row in self.data["nbo_nao"]}, {None})
        closed = _parse("water_nbo7_block")
        self.assertEqual(closed["nbo_nao"][0]["energy"], -18.75648)
        self.assertNotIn("spin", closed["nbo_orbitals"][0])
        self.assertIsNone(closed["nbo_totals_beta"])


if __name__ == "__main__":
    unittest.main()
