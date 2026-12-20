"""Chemical Engineering Design Library (ChEDL).

Utilities for process modeling. Copyright (C) 2016, Caleb Bell
<Caleb.Andrew.Bell@gmail.com> Permission is hereby granted, free of charge, to
any person obtaining a copy of this software and associated documentation files
(the "Software"), to deal in the Software without restriction, including without
limitation the rights to use, copy, modify, merge, publish, distribute,
sublicense, and/or sell copies of the Software, and to permit persons to whom
the Software is furnished to do so, subject to the following conditions: The
above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software. THE SOFTWARE IS PROVIDED "AS
IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED
TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE
FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT,
TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR
THE USE OR OTHER DEALINGS IN THE SOFTWARE.
"""
import pytest
from fluids.numerics import assert_close, assert_close1d

from chemicals.combustion import (
    AKI,
    MON,
    RON,
    HHV_modified_Dulong,
    HHV_from_LHV,
    HHV_stoichiometry,
    IDT_to_DCN,
    LHV_from_HHV,
    MON_methods,
    Perez_Boehman_MON_from_ignition_delay,
    Perez_Boehman_RON_from_ignition_delay,
    RON_methods,
    air_fuel_ratio_solver,
    combustion_data,
    combustion_products_mixture,
    combustion_spec_solver,
    combustion_stoichiometry,
    fuel_air_spec_solver,
    fuel_air_third_spec_solver,
    ignition_delay,
    is_combustible,
    octane_sensitivity,
)


def test_combustion_stoichiometry():
    # methane
    stoichiometry_calc = combustion_stoichiometry({"C": 1, "H":4})
    assert len(stoichiometry_calc) == 3
    assert_close(stoichiometry_calc["O2"], -2.0)
    assert_close(stoichiometry_calc["CO2"], 1.0)
    assert_close(stoichiometry_calc["H2O"], 2.0)

    # buckyballs!
    C60_products = combustion_stoichiometry({"C": 60})
    assert_close(C60_products["CO2"], 60)
    assert_close(C60_products["O2"], -60)

    # test with its own oxygen included
    products = combustion_stoichiometry({"C": 4, "O": 8})
    assert_close(products["CO2"], 4)
    # O2 coefficient is 0., so it shouldn't be included just like H2O
    with pytest.raises(KeyError): products["O2"]

    products = combustion_stoichiometry({"N":2})
    assert_close(products["N2"], 1)
    with pytest.raises(KeyError): products["O2"]

    # test combustion of everything except N2
    products = combustion_stoichiometry({"C":2.0, "H": 3, "P": 1, "I": 2, "Cl": 3, "F": 2, "Br": 1, "S": 5, "O": 1})
    assert_close(products["CO2"], 2)
    assert_close(products["Br2"], 0.5)
    assert_close(products["I2"], 1)
    assert_close(products["HCl"], 3)
    assert_close(products["HF"], 2)
    assert_close(products["SO2"], 5)
    assert "N2" not in products
    assert_close(products["P4O10"], 0.25)
    assert_close(products["H2O"], -1.0)
    assert_close(products["O2"], -7.25)

    # test missing elements
    # For many elements, it would be feasible to change the behavior to include additional reactions;
    # I.e. lithium burns to LiOH

    products = combustion_stoichiometry({"C":2, "H": 3, "Li": 3}, missing_handling="elemental")
    assert_close(products["Li"], 3)

    # test ash handling
    products = combustion_stoichiometry({"C":2, "H": 3, "Li": 3}, missing_handling="ash")
    assert_close(products["CO2"], 2.0)
    assert_close(products["H2O"], 1.5)
    assert_close(products["O2"], -2.75)
    assert_close(products["Ash"], 20.823)

    products = combustion_stoichiometry({"C":2, "H": 3, "Li": 3}, MW=47.86822, missing_handling="ash")
    assert_close(products["CO2"], 2.0)
    assert_close(products["H2O"], 1.5)
    assert_close(products["O2"], -2.75)
    assert_close(products["Ash"], 20.823)

    with pytest.raises(ValueError):
        combustion_stoichiometry({"C":2, "H": 3, "Li": 3}, MW=47.86822, missing_handling="BADMETHOD")

def test_HHV_stoichiometry():
    # Methane gas
    H_calc = HHV_stoichiometry({"O2": -2.0, "CO2": 1.0, "H2O": 2.0}, -74520.0)
    assert_close(H_calc, -890604.0)

    H_Nicotinic_acid = -2730506.5
    H_calc = HHV_stoichiometry(combustion_stoichiometry({"H": 5, "C": 6, "O": 2, "N": 1}), Hf=-344900)
    assert_close(H_calc, H_Nicotinic_acid)

    H_methanol = -726024.0
    H_calc = HHV_stoichiometry(combustion_stoichiometry({"H": 4.0, "C": 1, "O": 1}), Hf=-239100)
    assert_close(H_calc, H_methanol)

    # Custom example of compound, to show all lines used
    H_custom = -7090590.5
    H_calc = HHV_stoichiometry(combustion_stoichiometry({"C": 10, "H": 5.0, "N": 3, "O": 5, "S": 2, "Br": 8,
    "I":3, "Cl": 3, "F":2, "P": 3}), Hf=-300000)
    assert_close(H_calc, H_custom)

    # Custom example, with different Hf for each compound
    H_custom = -7090575.75
    H_calc = HHV_stoichiometry(combustion_stoichiometry({"C": 10, "H": 5, "N": 3, "O": 5, "S": 2, "Br": 8,
    "I":3, "Cl": 3, "F":2, "P": 3}), Hf=-300000, Hf_chemicals={"H2O": -285824, "CO2": -393473, "SO2": -296801,
                                                "Br2": 30881, "I2": 62416, "HCl": -92172, "HF": -272710,
                                                "P4O10": -3009941, "O2": 0.0, "N2": 0.0})
    assert_close(H_calc, H_custom)


    assert HHV_stoichiometry({"Ar": 1}, Hf=0) == 0.0


def test_combustion():

    ### Lower level functions ###


    # Dulong dry bituminous coal
    H_calc = HHV_modified_Dulong({"C": 0.716, "H": 0.054, "S": 0.016, "N": 0.016, "O": 0.093, "Ash": 0.105})
    assert_close(H_calc, -30403.95)

    # LHV methanol
    H_calc = LHV_from_HHV(-726024.0, 2.0)
    assert_close(H_calc, -638001.008)
    assert_close(HHV_from_LHV(H_calc, 2.0), -726024.0)

    # Methanol given formula
    cd = combustion_data("CH3OH", Hf=-239100)
    assert_close(cd.HHV, -726024.0)

    # LHV of methanol
    assert_close(cd.LHV, -638001.008)

    ### Combustion data (high level function) ###

    # Methanol given atoms (selects Stoichiometric method given Hf)
    H_Nicotinic_acid = -2730506.5
    H_calc = combustion_data({"H": 5, "C": 6, "O": 2, "N": 1}, Hf=-344900).HHV
    assert_close(H_calc, H_Nicotinic_acid)

    # Custome example to select Dulong method when no Hf is given
    H_custom = -300458.9626
    H_calc = combustion_data({"C": 0.716, "H": 0.054, "S": 0.016, "N": 0.016, "O": 0.01}).HHV
    assert_close(H_calc, H_custom)

    # Custom example to test Dulong method
    H_calc = combustion_data({"C": 0.716, "H": 0.054, "S": 0.016, "N": 0.016, "O": 0.01}, method="Dulong").HHV
    assert_close(H_calc, H_custom)

    # Example with Stoichiometric method selected
    H_methanol = -726024.0
    H_calc = combustion_data({"H": 4, "C": 1, "O": 1}, Hf=-239100.0, method="Stoichiometry").HHV
    assert_close(H_calc, H_methanol)

    # Custom example of compound, to show all lines used
    H_custom = -7090590.5
    H_calc = combustion_data({"C": 10.0, "H": 5.0, "N": 3, "O": 5, "S": 2, "Br": 8,
    "I":3, "Cl": 3, "F":2, "P": 3}, Hf=-300000.0).HHV
    assert_close(H_calc, H_custom)

    with pytest.raises(ValueError):
        combustion_data({"H": 5, "C": 6, "O": 2, "N": 1}, Hf=-344900.0, method="BADMETHOD")

    with pytest.raises(TypeError):
        combustion_data(["H"]) # Bad type

    with pytest.raises(ValueError):
        combustion_data("C6H12O6", method="Dulong") # too much oxygen

    with pytest.raises(ValueError):
        combustion_data("CH4", Hf=-74520.0, HHV=-1.0)

    with pytest.raises(ValueError):
        combustion_data("CH4", Hf=0.0, method="Dulong")

    with pytest.raises(ValueError):
        combustion_data("CH2O", Hf=0.0, method="Boie")

    with pytest.raises(ValueError):
        combustion_data("CH3OH", {"H": 4, "C": 1, "O": 1})

    with pytest.raises(ValueError):
        combustion_data()


def test_air_fuel_ratio_solver():
    Vm_air = 0.024936627188566596
    Vm_fuel = 0.024880983160354486
    MW_air = 28.850334
    MW_fuel = 17.86651
    n_fuel = 5.0
    n_air = 25.0

    strings = ["mole", "mass", "volume"]
    ratios = [n_air/n_fuel, MW_air/MW_fuel*5.0, Vm_air/Vm_fuel*5.0]

    ans_expect = [n_air, n_fuel]
    ans_expect_full = ans_expect + ratios

    for ratio, s in zip(ratios, strings):
        for air_spec, fuel_spec in zip([None, n_air], [n_fuel, None]):
            ans = air_fuel_ratio_solver(ratio=ratio, Vm_air=Vm_air, Vm_fuel=Vm_fuel,
                                        MW_air=MW_air,  MW_fuel=MW_fuel, n_air=air_spec,
                                        n_fuel=fuel_spec, basis=s)
            assert_close1d(ans, ans_expect_full)

    assert is_combustible("1333-74-0", {"H":2})

def assert_comb_dict_equal(calc, expect):
    for k, v_expect in expect.items():
        v_calc = calc[k]
        assert_close(v_expect, v_calc)

def fuel_air_spec_solver_checker(inputs, ans, func=fuel_air_spec_solver):
    # One intensive variable, one extensive variable
    for n_spec, n_name in zip(["n_fuel", "n_air", "n_out"], [ans["n_fuel"], ans["n_air"], ans["n_out"]]):
        for i_spec, i_name in zip(["O2_excess", "frac_out_O2", "frac_out_O2_dry"], [ans["O2_excess"], ans["frac_out_O2"], ans["frac_out_O2_dry"]]):
            d2 = inputs.copy()
            d2.update({n_spec: n_name, i_spec: i_name})

            calc = func(**d2)
            assert_comb_dict_equal(calc, ans)


    for n_spec, n_name in zip(["n_fuel", "n_air"], [ans["n_fuel"], ans["n_air"]]):
        for ratio_name, ratio in zip(["mass", "mole", "volume"], [ans["mass_ratio"], ans["mole_ratio"], ans["volume_ratio"]]):
            kwargs = inputs.copy()
            kwargs.update({n_spec: n_name, "ratio": ratio, "ratio_basis": ratio_name})

            calc = func(**kwargs)
            assert_comb_dict_equal(calc, ans)

#     Two extensive variables check
    for n_fuel in (None, ans["n_fuel"]):
        for n_air in (None, ans["n_air"]):
            for n_out in (None, ans["n_out"]):
                if sum(i is not None for i in (n_fuel, n_air, n_out)) == 2:

                    calc = func(n_fuel=n_fuel, n_air=n_air, n_out=n_out, **inputs)
                    assert_comb_dict_equal(calc, ans)


def test_fuel_air_spec_solver():
    ans_N7_messy_fuel = {"O2_excess": 0.5813397129186602,
 "frac_out_O2": 0.0712025316455696,
 "frac_out_O2_dry": 0.08118672947779891,
 "mass_ratio": 24.83317358818291,
 "mole_ratio": 16.0,
 "n_air": 80.0,
 "n_fuel": 5.0,
 "n_out": 85.32000000000001,
 "ns_out": [63.325, 6.074999999999999, 0.0, 0.0, 0.0, 10.492500000000001, 5.4275],
 "volume_ratio": 16.032156677022826,
 "zs_out": [0.742205813408345, 0.0712025316455696, 0.0, 0.0, 0.0, 0.12297819971870605, 0.06361345522737927]}

    inputs_N7_messy_fuel = {"CASs": ["7727-37-9",  "7782-44-7",  "74-82-8",  "74-84-0",  "74-98-6",  "7732-18-5",  "124-38-9"],
     "MW_air": 28.793413510000008,
     "MW_fuel": 18.551580390000005,
     "Vm_air": 0.024932453821680217,
     "Vm_fuel": 0.024882445274415996,
     "zs_air": [.79, .205, 0.0, 0.0, 0.0, .0045, .0005],
     "atomss": [{"N": 2},  {"O": 2},  {"C": 1, "H": 4},  {"C": 2, "H": 6},  {"C": 3, "H": 8},  {"H": 2, "O": 1}, {"C": 1, "O": 2}],
     "zs_fuel": [.025, .025, .85, .07, .029, .0005, .0005]}

    all_inputs = [inputs_N7_messy_fuel]
    all_ans = [ans_N7_messy_fuel]

    for inputs, ans in zip(all_inputs, all_ans):
        fuel_air_spec_solver_checker(inputs, ans)

def test_fuel_air_third_spec_solver():

    inputs_N7_messy_fuel = {"CASs": ["7727-37-9",  "7782-44-7",  "74-82-8",  "74-84-0",  "74-98-6",  "7732-18-5",  "124-38-9"],
         "MW_air": 28.793413510000008,
         "MW_fuel": 18.551580390000005,
         "MW_third": 22.594160765550242,
         "Vm_air": 0.024932453821680217,
         "Vm_fuel": 0.024882445274415996,
         "Vm_third": 0.024820446149354414,
         "n_third": 1.0,
         "zs_air": [.79, .205, 0.0, 0.0, 0.0, .0045, .0005],
         "zs_third": [0.1, 0.005, 0.5, 0.39, 0.0, 0.005, 0.0],
         "zs_fuel": [.025, .025, .85, .07, .029, .0005, .0005],
         "atomss": [{"N": 2},  {"O": 2},  {"C": 1, "H": 4},  {"C": 2, "H": 6},  {"C": 3, "H": 8},  {"H": 2, "O": 1}, {"C": 1, "O": 2}],
    }

    ans_N7_messy_fuel = {"O2_excess": 0.289894654701522,
     "frac_out_O2": 0.04294053054383636,
     "frac_out_O2_dry": 0.0503063746233793,
     "mass_ratio": 19.969067102685425,
     "mole_ratio": 13.333333333333334,
     "n_air": 80.0,
     "n_fuel": 5.0,
     "n_out": 86.51500000000001,
     "ns_out": [63.42500000000001,  3.7150000000000034,  0.0,  0.0,  0.0,  12.667499999999999,  6.707499999999999],
     "volume_ratio": 13.365681067247072,
     "zs_out": [0.7331098653412703,  0.04294053054383636,  0.0,  0.0,  0.0, 0.14641969600647284,  0.07752990810842048]}

    inputs_N7_messy_fuel_reactivities = inputs_N7_messy_fuel.copy()
    inputs_N7_messy_fuel_reactivities["reactivities"] = [True, True, True, False, False, True, True]

    ans_N7_messy_fuel_reactivities = {"O2_excess": 0.74,
     "frac_out_O2": 0.08174418604651168,
     "frac_out_O2_dry": 0.09233901421863204,
     "mass_ratio": 19.969067102685425,
     "mole_ratio": 13.333333333333337,
     "n_air": 80.00000000000003,
     "n_fuel": 5.0,
     "n_out": 86.00000000000003,
     "ns_out": [63.425, 7.03, 0.0, 0.74, 0.145, 9.8675, 4.7925],
     "volume_ratio": 13.365681067247069,
     "zs_out": [0.7375000000000002, 0.08174418604651168, 0.0, 0.008604651162790695, 0.001686046511627906, 0.11473837209302319, 0.055726744186046485]}

    all_inputs = [inputs_N7_messy_fuel, inputs_N7_messy_fuel_reactivities]
    all_ans = [ans_N7_messy_fuel, ans_N7_messy_fuel_reactivities]

    for func in (fuel_air_third_spec_solver, combustion_spec_solver):
        for inputs, ans in zip(all_inputs, all_ans):
            fuel_air_spec_solver_checker(inputs, ans, func=func)


def test_RON_MON_data():
    from chemicals.combustion import florian_liming_ron_experimental

    RON_sum = florian_liming_ron_experimental["RON"].sum()
    assert_close(RON_sum, 23619.699999999997)

def test_MON():
    assert_close(MON(CASRN="592-76-7", method="COMBUSTDB"), 50.7)
    assert_close(MON(CASRN="592-76-7", method="FLORIAN_LIMING"), 50.7)
    assert_close(MON(CASRN="592-76-7", method="FLORIAN_LIMING_ANN"), 50.5)
    assert_close(MON(CASRN="592-76-7", method="COMBUSTDB_PREDICTIONS"), 52.520763, atol=.1)

    for m in MON_methods("142-82-5"):
        print( MON(CASRN="142-82-5", method=m), m)
    #     assert MON(CASRN='142-82-5', method=m) == 0

def test_RON():
    assert_close(RON(CASRN="592-76-7", method="COMBUSTDB"), 54.5)
    assert_close(RON(CASRN="592-76-7", method="FLORIAN_LIMING"), 54.5)
    assert_close(RON(CASRN="64-17-5", method="FLORIAN_LIMING_ANN"), 105.8, atol=.1)
    assert_close(RON(CASRN="78-93-3", method="COMBUSTDB_PREDICTIONS"), 105.80111)


    # Force the predictions?
    for m in RON_methods("540-84-1"):
        print( RON(CASRN="540-84-1", method=m), m)
    #     assert RON(CASRN='540-84-1', method=m) == 100



def test_Perez_Boehman_RON_from_ignition_delay():
    assert_close(Perez_Boehman_RON_from_ignition_delay(1/150), 56.948)

def test_Perez_Boehman_MON_from_ignition_delay():
    assert_close(Perez_Boehman_MON_from_ignition_delay(1/150), 53.7205)

def test_octane_sensitivity():
    assert octane_sensitivity(10, 5) == 5

def test_IDT_to_DCN():
    assert_close(IDT_to_DCN(3.2e-3), 62.772499999999994, rtol=1e-12)
    assert_close(IDT_to_DCN(3.0e-3), 68.20985154830585, rtol=1e-12)

    # The edges don't ome together, not suitable for inversing
    IDT_to_DCN(3.1e-3*(1+1e-14))/IDT_to_DCN(3.1e-3*(1-1e-14))

    IDT_to_DCN(6.5e-3*(1+1e-14))/IDT_to_DCN(6.5e-3*(1-1e-14))


def test_ignition_delay():
    assert_close(ignition_delay(CASRN="110-54-3"), 0.0043)


def test_AKI():
    assert_close(AKI(RON=90, MON=74), 82.0, rtol=1e-13)


def test_combustion_products_mixture():
    # Case where numerically the combustion amounts were going negative
    atomss = [{"N": 2}, {"O": 2}, {"Ar": 1}, {"C": 1, "O": 2}, {"H": 2, "O": 1}, {"C": 1, "H": 4}, {"C": 2, "H": 6}]
    ns_to_combust = [10620.767245335102, 2854.1540390358546, 135.18529443867303, 0.0, 7.631427911860575, 1427.0770195179275, 0.0]
    reactivities= [True, True, True, True, True, True, True]
    CASs = ["7727-37-9", "7782-44-7", "7440-37-1", "124-38-9", "7732-18-5", "74-82-8", "74-84-0"]
    combustion_stoichiometries = [{"N2": 1.0}, {"O2": 1.0}, {"Ar": 1}, {"CO2": 1}, {"H2O": 1.0}, {"CO2": 1, "O2": -2.0, "H2O": 2.0}, {"CO2": 2, "O2": -3.5, "H2O": 3.0}]
    res = combustion_products_mixture(atomss, ns_to_combust, reactivities, CASs, combustion_stoichiometries=combustion_stoichiometries)
    assert res["O2"] == 0.0


def test_combustion_data_Hf_sign_and_stoichiometry_only():
    # Dulong Hf sign must roundtrip through HHV_stoichiometry
    cd_dulong = combustion_data({"C": 0.05961, "H": 0.053571, "S": 0.000499, "N": 0.001142, "O": 0.005813, "Ash": 0.105})
    assert_close(HHV_stoichiometry(cd_dulong.stoichiometry, cd_dulong.Hf), cd_dulong.HHV, rtol=1e-12)
    assert cd_dulong.Hf < 0.0

    # Boie Hf sign must roundtrip through HHV_stoichiometry
    cd_boie = combustion_data({"C": 1, "H": 4, "O": 1}, method="Boie")
    assert_close(HHV_stoichiometry(cd_boie.stoichiometry, cd_boie.Hf), cd_boie.HHV, rtol=1e-12)
    assert cd_boie.Hf < 0.0

    # Stoichiometry provided without formula or MW
    cd_stoic = combustion_data(stoichiometry={"CO2": 1, "O2": -1.5, "H2O": 2.0}, Hf=-239100.0)
    assert_close(cd_stoic.MW, 32.04186, rtol=1e-6)
    assert_close(cd_stoic.HHV, -726024.0, rtol=1e-9)

    for bad_kwargs in (
        {"stoichiometry": {"CO2": 1, "O2": -1.5, "H2O": 2.0}},
        {"stoichiometry": {"CO2": 1, "O2": -1.5, "H2O": 2.0}, "method": "Dulong"},
        {"stoichiometry": {"CO2": 1, "O2": -1.5, "H2O": 2.0}, "method": "Boie"},
    ):
        with pytest.raises(ValueError):
            combustion_data(**bad_kwargs)


def test_IDT_to_DCN_domain_guard():
    for bad_idt in (0.001, 0.001512, 0.0, -0.001):
        with pytest.raises(ValueError):
            IDT_to_DCN(bad_idt)


def test_ignition_delay_methods_and_getattr():
    from chemicals import combustion
    from chemicals.combustion import ignition_delay_methods

    methods = ignition_delay_methods("110-54-3")
    assert isinstance(methods, list)
    assert methods == ["DAHMEN_MARQUARDT"]

    for attr in ("dahmen_marquardt_iqt", "RON_sources", "MON_sources", "ignition_delay_sources", "florian_liming_mon_experimental"):
        assert getattr(combustion, attr) is not None


def test_fuel_air_spec_solver_hydrogen_free():
    ans = fuel_air_spec_solver(
        zs_air=[0.79, 0.21, 0.0, 0.0, 0.0],
        zs_fuel=[0.0, 0.0, 1.0, 0.0, 0.0],
        CASs=["7727-37-9", "7782-44-7", "630-08-0", "124-38-9", "7732-18-5"],
        atomss=[{"N": 2}, {"O": 2}, {"C": 1, "O": 1}, {"C": 1, "O": 2}, {"H": 2, "O": 1}],
        n_air=10.0, frac_out_O2_dry=0.05,
        MW_air=28.85, MW_fuel=28.01, Vm_air=0.0249, Vm_fuel=0.0249,
    )
    assert_close(ans["frac_out_O2_dry"], 0.05, rtol=1e-12)
