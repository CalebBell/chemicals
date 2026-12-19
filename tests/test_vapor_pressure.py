"""Chemical Engineering Design Library (ChEDL). Utilities for process modeling.
Copyright (C) 2016, Caleb Bell <Caleb.Andrew.Bell@gmail.com>

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
"""

from math import e, exp, log, log10

import numpy as np
from fluids.numerics import assert_close, assert_close1d, assert_close2d, derivative, jacobian

from chemicals.vapor_pressure import (
    Ambrose_Walton,
    Antoine,
    Antoine_AB_coeffs_from_point,
    Antoine_coeffs_from_point,
    Antoine_fitting_jacobian,
    Arrhenius_extrapolation,
    Arrhenius_parameters,
    DIPPR101_ABC_coeffs_from_point,
    Edalat,
    Lee_Kesler,
    Psat_data_AntoineExtended,
    Psat_data_AntoinePoling,
    Psat_data_Perrys2_8,
    Psat_data_VDI_PPDS_3,
    Psat_data_WagnerMcGarry,
    Psat_data_WagnerPoling,
    Psat_IAPWS,
    Psub_Clapeyron,
    Sanjari,
    TDE_PVExpansion,
    TRC_Antoine_extended,
    TRC_Antoine_extended_fitting_jacobian,
    Tsat_IAPWS,
    Wagner,
    Wagner_fitting_jacobian,
    Wagner_original,
    Wagner_original_fitting_jacobian,
    Yaws_Psat,
    Yaws_Psat_fitting_jacobian,
    boiling_critical_relation,
    d2Antoine_dT2,
    d2Arrhenius_extrapolation_dT2,
    d2TRC_Antoine_extended_dT2,
    d2Wagner_dT2,
    d2Wagner_original_dT2,
    d2Yaws_Psat_dT2,
    d3Arrhenius_extrapolation_dT3,
    dAntoine_dT,
    dArrhenius_extrapolation_dT,
    dPsat_IAPWS_dT,
    dTRC_Antoine_extended_dT,
    dWagner_dT,
    dWagner_original_dT,
    dYaws_Psat_dT,
)

### Regression equations

def test_Wagner_original():
    # Methane, coefficients from [2]_, at 100 K
    Psat = Wagner_original(100.0, 190.53, 4596420., -6.00435, 1.1885, -0.834082, -1.22833)
    assert_close(Psat, 34520.44601450496)


    for T in (0.0, 1e-100, 1e-15, 1e-7, 1.0):
        assert 0 == Wagner_original(T, 190.53, 4596420., a=-6.00435, b=1.1885, c=-0.834082, d=-1.22833)

    # First derivative
    dPsat_dT_numerical = derivative(Wagner_original, 100.0, dx=1e-3, args=(190.53, 4596420., -6.00435, 1.1885, -0.834082, -1.22833))
    dPsat_dT_analytical = dWagner_original_dT(100, 190.53, 4596420., -6.00435, 1.1885, -0.834082, -1.22833)
    assert_close(dPsat_dT_analytical, 3593.707832837502, rtol=1e-13)
    assert_close(dPsat_dT_numerical, dPsat_dT_analytical, rtol=1e-8)

    assert dWagner_original_dT(1.0, 190.53, 4596420., a=-6.00435, b=1.1885, c=-0.834082, d=-1.22833) < 1e-100

    for T in (0.0, 1e-150, 1e-200, 1e-250, 1e-300, 1e-100, 1e-400, 1e-308, 1e-307):
        assert dWagner_original_dT(T, 190.53, 4596420., -6.00435, 1.1885, -0.834082, -1.22833) == 0.0

    # Second derivative
    d2Psat_dT2_numerical = derivative(dWagner_original_dT, 100.0, dx=1e-3, args=(190.53, 4596420., -6.00435, 1.1885, -0.834082, -1.22833))
    d2Psat_dT2_analytical = d2Wagner_original_dT2(100, 190.53, 4596420., -6.00435, 1.1885, -0.834082, -1.22833)
    assert_close(d2Psat_dT2_analytical, 296.87593368224003, rtol=1e-13)
    assert_close(d2Psat_dT2_numerical, d2Psat_dT2_analytical, rtol=1e-8)

    for T in (0.0, 1e-150, 1e-200, 1e-250, 1e-300, 1e-100, 1e-400, 1e-308, 1e-307):
        assert d2Wagner_original_dT2(T, 190.53, 4596420., -6.00435, 1.1885, -0.834082, -1.22833) == 0.0

    over_kwargs = {"T": 657.9000000000001, "Tc": 657.9, "Pc": 2806700.0, "a": -8.11413, "b": 1.77697, "c": -4.4396, "d": -1.47477}
    assert_close(Wagner_original(**over_kwargs), over_kwargs["Pc"], rtol=1e-12)


def test_Wagner():
    # Methane, coefficients from [2]_, at 100 K.
    Psat = Wagner(100., 190.551, 4599200, -6.02242, 1.26652, -0.5707, -1.366)
    assert_close(Psat, 34415.00476263708)

    # First derivative
    dPsat_dT_numerical = derivative(Wagner, 100.0, dx=1e-3, args=(190.551, 4599200, -6.02242, 1.26652, -0.5707, -1.366))
    dPsat_dT_analytical = dWagner_dT(100, 190.551, 4599200, -6.02242, 1.26652, -0.5707, -1.366)
    assert_close(dPsat_dT_analytical, 3587.2910498076, rtol=1e-13)
    assert_close(dPsat_dT_numerical, dPsat_dT_analytical, rtol=1e-8)

    for T in (0.0, 1e-150, 1e-200, 1e-250, 1e-300, 1e-100, 1e-400, 1e-308, 1e-307):
        assert dWagner_dT(T, 190.551, 4599200, -6.02242, 1.26652, -0.5707, -1.366) == 0.0

    # Second derivative
    d2Psat_dT2_numerical = derivative(dWagner_dT, 100.0, dx=1e-3, args=(190.551, 4599200, -6.02242, 1.26652, -0.5707, -1.366))
    d2Psat_dT2_analytical = d2Wagner_dT2(100, 190.551, 4599200, -6.02242, 1.26652, -0.5707, -1.366)
    assert_close(d2Psat_dT2_analytical, 296.7091513877964, rtol=1e-13)
    assert_close(d2Psat_dT2_numerical, d2Psat_dT2_analytical, rtol=1e-8)

    for T in (0.0, 1e-150, 1e-200, 1e-250, 1e-300, 1e-100, 1e-400, 1e-308, 1e-307):
        assert d2Wagner_dT2(T, 190.551, 4599200, -6.02242, 1.26652, -0.5707, -1.366) == 0.0


    high_T_kwargs = {"T": 449.05000000000007, "Tc": 449.05, "Pc": 5990000.0, "a": -7.49333, "b": 1.78753, "c": -4.04253, "d": 8.50574}
    assert_close(Wagner(**high_T_kwargs), high_T_kwargs["Pc"], rtol=1e-13)

def test_TRC_Antoine_extended():
    # Tetrafluoromethane, coefficients from [1]_, at 180 K:
    near_bad_Ts = [0, 1e-10, 1, 12, 13, 14, 15, 15.95, 15.96, 15.94, 16, 17]
    Psat = TRC_Antoine_extended(180.0, 227.51, -120., 8.95894, 510.595, -15.95, 2.41377, -93.74, 7425.9)
    assert_close(Psat, 706317.0898414153)

    # Test x is restricted to 0
    Psat = TRC_Antoine_extended(120.0, 227.51, -120., 8.95894, 510.595, -15.95, 2.41377, -93.74, 7425.9)
    assert_close(Psat, 11265.018958511126)

    # Confirm that at low x, reverts to the Antoine expression
    assert_close(TRC_Antoine_extended(T=100.0, Tc=227.51, to=-120., A=8.95894, B=510.595, C=-15.95, n=2.41377, E=-93.74, F=7425.9),
                 Antoine(T=100.0, A=8.95894, B=510.595, C=-15.95), rtol=1e-13)


    dPsat_dT_numerical = derivative(TRC_Antoine_extended, 180.0, dx=1e-3, args=(227.51, -120., 8.95894, 510.595, -15.95, 2.41377, -93.74, 7425.9))
    dPsat_dT_analytical = dTRC_Antoine_extended_dT(180.0, 227.51, -120., 8.95894, 510.595, -15.95, 2.41377, -93.74, 7425.9)
    assert_close(dPsat_dT_analytical, 31219.606126382252, rtol=1e-13)
    assert_close(dPsat_dT_numerical, dPsat_dT_analytical, rtol=1e-8)

    for T in [0.0, 1e-150, 1e-200, 1e-250, 1e-300, 1e-100, 1e-400, 1e-308, 1e-307] + near_bad_Ts:
        assert dTRC_Antoine_extended_dT(T, 227.51, -120., 8.95894, 510.595, -15.95, 2.41377, -93.74, 7425.9) == 0.0

    d2Psat_dT2_numerical = derivative(dTRC_Antoine_extended_dT, 180.0, dx=1e-3, args=(227.51, -120., 8.95894, 510.595, -15.95, 2.41377, -93.74, 7425.9))
    d2Psat_dT2_analytical = d2TRC_Antoine_extended_dT2(180.0, 227.51, -120., 8.95894, 510.595, -15.95, 2.41377, -93.74, 7425.9)
    assert_close(d2Psat_dT2_analytical, 1022.5503689444175, rtol=1e-13)
    assert_close(d2Psat_dT2_numerical, d2Psat_dT2_analytical, rtol=1e-8)

    for T in [0.0, 1e-150, 1e-200, 1e-250, 1e-300, 1e-100, 1e-400, 1e-308, 1e-307] + near_bad_Ts:
        assert d2TRC_Antoine_extended_dT2(T, 227.51, -120., 8.95894, 510.595, -15.95, 2.41377, -93.74, 7425.9) == 0.0


    for T in near_bad_Ts:
        assert 0 == TRC_Antoine_extended(T=T, Tc=227.51, to=-120., A=8.95894,  B=510.595, C=-15.95, n=2.41377, E=-93.74, F=7425.9)

def test_Antoine():
    # Methane, coefficients from [1]_, at 100 K:
    Psat = Antoine(100.0, 8.7687, 395.744, -6.469)
    assert_close(Psat, 34478.367349639906)

    # Tetrafluoromethane, coefficients from [1]_, at 180 K
    Psat = Antoine(180, A=8.95894, B=510.595, C=-15.95)
    assert_close(Psat, 702271.0518579542)

    # Oxygen at 94.91 K, with coefficients from [3]_ in units of °C, mmHg, log10,
    # showing the conversion of coefficients A (mmHg to Pa) and C (°C to K)
    Psat = Antoine(94.91, 6.83706+2.1249, 339.2095, 268.70-273.15)
    assert_close(Psat, 162978.88655572367)

    # Extremely low temperature checks
    Psat = Antoine(T=60, A=3.45604+5, B=1044.038, C=-53.893)
    assert Psat < 1e-100
    assert Psat > 0.0

    assert Antoine(T=53, A=3.45604+5, B=1044.038, C=-53.893) == 0.0
    assert Antoine(T=53.893, A=3.45604+5, B=1044.038, C=-53.893) == 0.0
    assert Antoine(T=50, A=3.45604+5, B=1044.038, C=-53.893) == 0.0

    dPsat_dT = dAntoine_dT(100.0, 8.7687, 395.744, -6.469)
    assert_close(dPsat_dT, 3591.4147747481156, rtol=1e-13)
    assert_close(dPsat_dT,
                 derivative(Antoine, 100.0, dx=100*1e-7, args=(8.7687, 395.744, -6.469)),
                 rtol=1e-9)

    # Extremely low temperature derivative check
    assert dAntoine_dT(5, 8.7687, 395.744, -6.469) == 0.0


    d2Psat_dT = d2Antoine_dT2(100, 8.7687, 395.744, -6.469)
    d2Psat_dT_num = derivative(dAntoine_dT,  100.0,dx=.01, args=(8.7687, 395.744, -6.469))
    assert_close(d2Psat_dT, 297.30093799054947, rtol=1e-13)
    assert_close(d2Psat_dT, d2Psat_dT_num, rtol=1e-7)

    # Low T values
    for T in (0, 1e-10, 1e-100, 10, 53, 53.893, 54):
        assert 0 == d2Antoine_dT2(T=T, A=3.45604+5, B=1044.038, C=-53.893)

def test_Antoine_fit_extrapolate():
    T = 178.01
    A, B, C =  (24.0989474955895, 4346.793091137991, -18.96968471040141)
    Psat, dPsat_dT, d2Psat_dT2 = (0.03946094565666715, 0.006781441203850251, 0.0010801244983894853)

    assert_close(Psat, Antoine(T, A, B, C, base=e), rtol=1e-10)
    dPsat_dT_num = derivative(lambda T: Antoine(T, A, B, C, base=e), T, dx=T*1e-9)
    assert_close(dPsat_dT_num, dPsat_dT, rtol=1e-7)
    d2Psat_dT2_num = derivative(lambda T: Antoine(T, A, B, C, base=e), T, dx=T*1e-7, n=2, order=13)
    d2Psat_dT2_analytical = B*(B/(C + T) - 2)*exp(A - B/(C + T))/(C + T)**3
    assert_close(d2Psat_dT2_num, d2Psat_dT2, rtol=2e-4)
    assert_close(d2Psat_dT2_analytical, d2Psat_dT2, rtol=1e-10)

def test_Antoine_coeffs_from_point():
    T = 178.01
    A, B, C = (24.0989474955895, 4346.793091137991, -18.96968471040141)
    Psat = Antoine(T, A, B, C, base=exp(1))
    dPsat_dT, d2Psat_dT2 = (0.006781441203850251, 0.0010801244983894853)
    new_coeffs = Antoine_coeffs_from_point(T, Psat, dPsat_dT, d2Psat_dT2, base=exp(1))
    assert_close1d(new_coeffs, [A, B, C], rtol=1e-9)

def test_test_Antoine_AB():
    T = 178.01
    A, B = (27.358925161569008, 5445.569591293226)
    Psat = Antoine(T, A, B, C=0, base=e)
    dPsat_dT = B*e**(A - B/T)*log(e)/T**2
    AB = Antoine_AB_coeffs_from_point(T, Psat, dPsat_dT, base=exp(1))
    assert_close(A, AB[0])
    assert_close(B, AB[1])

    # Nasty overflow point
    kwargs = {"T": 159.10000000000002, "Psat": 0.0007352199499947608, "dPsat_dT": 0.004770694513544764, "base": 2.718281828459045}
    AB = Antoine_AB_coeffs_from_point(**kwargs)
    # Validated with mpmath
    assert_close1d(AB, (1025.1525881065513, 164249.7374972777), rtol=1e-13)



def test_Antoine_AB_fit_extrapolate():
    T = 178.01
    Psat, dPsat_dT, d2Psat_dT2 = (0.03946094565666715, 0.006781441203850251, 0.0010801244983894853)

    A, B = (27.358925161569008, 5445.569591293226)
    C = 0.0
    assert_close(Psat, Antoine(T, A, B, C, base=e), rtol=1e-10)
    dPsat_dT_num = derivative(lambda T: Antoine(T, A, B, C, base=e), T, dx=T*1e-9)
    assert_close(dPsat_dT_num, dPsat_dT, rtol=1e-7)
    # d2Psat_dT2_num = derivative(lambda T: Antoine(T, A, B, C, base=e), T, dx=T*1e-7, n=2, order=13)

    d2Psat_dT2_analytical = B*(B/T - 2)*exp(A - B/T)/T**3

    # Second derivative does not match, but is similar - small jump
    assert_close(d2Psat_dT2, d2Psat_dT2_analytical, rtol=1e-2)

def test_DIPPR101_ABC_coeffs_from_point():
    from chemicals.dippr import EQ101
    T = 178.01
    Psat, dPsat_dT, d2Psat_dT2 = (0.03946094565666715, 0.006781441203850251, 0.0010801244983894853)
    ABC = DIPPR101_ABC_coeffs_from_point(T, Psat, dPsat_dT, d2Psat_dT2)
    assert_close1d(ABC, (72.47169926642722, -6744.620564969687, -7.2976291987890844))


    # Case with infinity second derivative
    a, b, c, d, Pc, Tc, Tmin = -7.29343 , 1.083950 ,-1.63882 ,-2.306770 ,6586100.0 ,408.00 ,184.0
    T = Tc*(1-1e-15)
    d2Psat_dT2 = d2Wagner_original_dT2(T, Tc, Pc, a, b, c, d)
    dPsat_dT = dWagner_original_dT(T, Tc, Pc, a, b, c, d)
    Psat = Wagner_original(T, Tc, Pc, a, b, c, d)

    A, B, C = DIPPR101_ABC_coeffs_from_point(T, Psat, dPsat_dT, float("inf"))
    assert EQ101(Tc*2, A, B, C) > EQ101(Tc, A, B, C)
    assert EQ101(Tc*20, A, B, C) > EQ101(Tc*10, A, B, C)
    assert EQ101(Tc*200, A, B, C) > EQ101(Tc*100, A, B, C)
    assert EQ101(Tc*200000, A, B, C) > EQ101(Tc*100, A, B, C)



### Data integrity
def test_WagnerMcGarry_data():
    sums_calc = [Psat_data_WagnerMcGarry[i].abs().sum() for i in ["A", "B", "C", "D", "Pc", "Tc", "Tmin"]]
    sums = [1889.3027499999998, 509.57053652899992, 1098.2766456999998, 1258.0866876, 1005210819, 129293.19100000001, 68482]
    assert_close1d(sums_calc, sums)

    assert Psat_data_WagnerMcGarry.shape == (245, 8)


def test_AntoinePoling_data():
    sums_calc =  [Psat_data_AntoinePoling[i].abs().sum() for i in ["A", "B", "C", "Tmin", "Tmax"]]
    sums = [2959.75131, 398207.29786, 18532.246009999995, 86349.09, 120340.66]
    assert_close1d(sums_calc, sums)

    assert Psat_data_AntoinePoling.shape == (325, 6)

def test_WagnerPoling_data():
    sums_calc =  [Psat_data_WagnerPoling[i].abs().sum() for i in ["A", "B", "C", "D", "Tmin", "Tmax", "Tc", "Pc"]]
    sums = [894.39071999999999, 271.76480999999995, 525.8134399999999, 538.25393000000008, 24348.006000000001, 59970.149999999994, 63016.021000000001, 357635500]
    assert_close1d(sums_calc, sums)

    assert Psat_data_WagnerPoling.shape == (104, 9)


def test_AntoineExtended_data():
    sums_calc = [Psat_data_AntoineExtended[i].abs().sum() for i in ["A", "B", "C", "Tc", "to", "n", "E", "F", "Tmin", "Tmax"]]
    sums = [873.55827000000011, 107160.285, 4699.9650000000001, 47592.470000000001, 7647, 241.56537999999998, 22816.815000000002, 1646509.79, 33570.550000000003, 46510.849999999999]
    assert_close1d(sums_calc, sums)

    assert Psat_data_AntoineExtended.shape == (97, 11)

def test_VDI_PPDS_3_data():
    """I believe there are no errors here.

    Average temperature deviation
    0.144% vs tabulated values.
    """
    tots_calc = [Psat_data_VDI_PPDS_3[i].abs().sum() for i in ["A", "B", "C", "D", "Tc", "Pc", "Tm"]]
    tots = [2171.4607300000002, 694.38631999999996, 931.3604499999999, 919.88944000000004, 150225.16000000003, 1265565000, 56957.849999999991]
    assert_close1d(tots_calc, tots)

    assert Psat_data_VDI_PPDS_3.shape == (275, 8)

def test_Perrys2_8_data():
    tots_calc = [Psat_data_Perrys2_8[i].abs().sum() for i in ["C1", "C2", "C3", "C4", "C5", "Tmin", "Tmax"]]
    tots = [30288.457300000002, 2574584.506, 3394.9677, 1.1357374248600194, 1223.7, 70399.92, 187558.921]
    assert_close1d(tots_calc, tots)

    assert Psat_data_Perrys2_8.shape == (340, 8)

### CSP relationships
def test_boiling_critical_relation():
    P = boiling_critical_relation(347.2, 409.3, 617.1, 36E5)
    assert_close(P, 15209.467273093938)


def test_Lee_Kesler():
    # Example from [2]_; ethylbenzene at 347.2 K.
    # Their result is 0.132 bar.
    P = Lee_Kesler(347.2, 617.1, 36E5, 0.299)
    assert_close(P, 13078.694162949312)


def test_Ambrose_Walton():
    # Example from [2]_; ethylbenzene at 347.25 K.
    # Their result is 0.1329 bar.
    Psat = Ambrose_Walton(347.25, 617.15, 36.09E5, 0.304)
    assert_close(Psat, 13278.878504306222)


    # Add limit on omega with this test
    low_T_kwargs = {"T": 0.010000000000218279, "Tc": 4287.0, "Pc": 19252000.0, "omega": -0.7998}
    Psat = Ambrose_Walton(**low_T_kwargs)
    assert_close(Psat, 0, atol=1e-30)


def test_Edalat():
    # No check data, but gives the same results as the other CSP relationships
    Psat = Edalat(347.2, 617.1, 36E5, 0.299)
    assert_close(Psat, 13461.273080743307)

def test_Sanjari():
    P = Sanjari(347.2, 617.1, 36E5, 0.299)
    assert_close(P, 13651.916109552498)

    Ts_dat = [125.45, 126.54775, 127.6455, 128.74325, 129.841, 130.93875, 132.0365, 133.13425, 134.232, 135.32975, 136.4275, 137.52525, 138.623, 139.72075, 140.8185, 141.91625, 143.014, 144.11175, 145.2095, 146.30725, 147.405, 148.50275, 149.6005, 150.69825, 151.796, 152.89375, 153.9915, 155.08925, 156.187, 157.28475, 158.3825, 159.48025, 160.578, 161.67575, 162.7735, 163.87125, 164.969, 166.06675, 167.1645, 168.26225, 169.36, 170.45775, 171.5555, 172.65325, 173.751, 174.84875, 175.9465, 177.04425, 178.142, 179.23975, 180.3375, 181.43525, 182.533, 183.63075, 184.7285, 185.82625, 186.924, 188.02175, 189.1195, 190.21725, 191.315, 192.41275, 193.5105, 194.60825, 195.706, 196.80375, 197.9015, 198.99925, 200.097, 201.19475, 202.2925, 203.39025, 204.488, 205.58575, 206.6835, 207.78125, 208.879, 209.97675, 211.0745, 212.17225, 213.27, 214.36775, 215.4655, 216.56325, 217.661, 218.75875, 219.8565, 220.95425, 222.052, 223.14975, 224.2475, 225.34525, 226.443, 227.54075, 228.6385, 229.73625, 230.834, 231.93175, 233.0295, 234.12725, 235.225, 236.32275, 237.4205, 238.51825, 239.616, 240.71375, 241.8115, 242.90925, 244.007, 245.10475, 246.2025, 247.30025, 248.398, 249.49575, 250.5935, 251.69125, 252.789, 253.88675, 254.9845, 256.08225, 257.18, 258.27775, 259.3755, 260.47325, 261.571, 262.66875, 263.7665, 264.86425, 265.962, 267.05975, 268.1575, 269.25525, 270.353, 271.45075, 272.5485, 273.64625, 274.744, 275.84175, 276.9395, 278.03725, 279.135, 280.23275, 281.3305, 282.42825, 283.526, 284.62375, 285.7215, 286.81925, 287.917, 289.01475, 290.1125, 291.21025, 292.308, 293.40575, 294.5035, 295.60125, 296.699, 297.79675, 298.8945, 299.99225, 301.09, 302.18775, 303.2855, 304.38325, 305.481, 306.57875, 307.6765, 308.77425, 309.872, 310.96975, 312.0675, 313.16525, 314.263, 315.36075, 316.4585, 317.55625, 318.654, 319.75175, 320.8495, 321.94725, 323.045, 324.14275, 325.2405, 326.33825, 327.436, 328.53375, 329.6315, 330.72925, 331.827, 332.92475, 334.0225, 335.12025, 336.218, 337.31575, 338.4135, 339.51125, 340.609, 341.70675, 342.8045, 343.90225]
    Ps_dat = [2.01857353521E-006, 0.000002517, 3.12468960653E-006, 3.86254620966E-006, 4.75480477553E-006, 5.82952636953E-006, 7.11906108993E-006, 8.66057817586E-006, 1.04966307916E-005, 1.2675775303E-005, 1.52532334366E-005, 1.82916090268E-005, 2.18616534529E-005, 2.60430842891E-005, 3.0925458133E-005, 3.66090963473E-005, 4.32060629106E-005, 5.08412011933E-005, 5.96532246339E-005, 6.97958540095E-005, 0.000081439, 9.47700963623E-005, 0.0001099952, 0.0001273406, 0.0001470541, 0.0001694061, 0.000194692, 0.0002232326, 0.0002553766, 0.0002915015, 0.0003320157, 0.00037736, 0.0004280092, 0.0004844737, 0.0005473018, 0.0006170807, 0.0006944384, 0.0007800461, 0.0008746188, 0.0009789181, 0.0010937533, 0.0012199834, 0.0013585185, 0.0015103219, 0.0016764114, 0.0018578609, 0.0020558023, 0.0022714268, 0.0025059864, 0.0027607955, 0.0030372323, 0.0033367399, 0.0036608279, 0.0040110736, 0.0043891231, 0.0047966926, 0.0052355691, 0.0057076118, 0.0062147529, 0.0067589985, 0.0073424292, 0.0079672011, 0.0086355463, 0.0093497735, 0.0101122685, 0.0109254949, 0.011791994, 0.0127143855, 0.0136953675, 0.0147377169, 0.0158442892, 0.0170180188, 0.0182619187, 0.0195790806, 0.0209726748, 0.0224459497, 0.0240022316, 0.0256449245, 0.0273775098, 0.0292035452, 0.0311266652, 0.0331505797, 0.0352790737, 0.0375160069, 0.0398653126, 0.0423309973, 0.0449171398, 0.0476278905, 0.0504674705, 0.0534401708, 0.0565503513, 0.0598024404, 0.0632009333, 0.0667503919, 0.0704554433, 0.074320779, 0.078351154, 0.0825513859, 0.0869263538, 0.0914809975, 0.0962203163, 0.1011493683, 0.1062732693, 0.111597192, 0.1171263649, 0.1228660716, 0.1288216497, 0.1349984903, 0.1414020366, 0.1480377837, 0.1549112773, 0.1620281134, 0.1693939372, 0.1770144428, 0.1848953722, 0.1930425148, 0.2014617071, 0.2101588319, 0.219139818, 0.2284106396, 0.2379773164, 0.2478459127, 0.2580225378, 0.2685133453, 0.2793245335, 0.2904623449, 0.3019330665, 0.3137430302, 0.3258986125, 0.3384062351, 0.3512723653, 0.3645035164, 0.3781062484, 0.3920871688, 0.4064529329, 0.4212102456, 0.4363658616, 0.4519265872, 0.4678992814, 0.4842908574, 0.5011082844, 0.5183585892, 0.5360488584, 0.5541862404, 0.5727779482, 0.5918312616, 0.6113535304, 0.6313521773, 0.6518347014, 0.6728086819, 0.6942817823, 0.7162617546, 0.7387564438, 0.7617737937, 0.785321852, 0.8094087764, 0.8340428416, 0.8592324462, 0.8849861205, 0.9113125351, 0.9382205104, 0.9657190263, 0.9938172336, 1.0225244661, 1.0518502533, 1.0818043358, 1.1123966802, 1.1436374973, 1.1755372609, 1.2081067294, 1.2413569686, 1.2752993784, 1.3099457208, 1.3453081525, 1.3813992602, 1.4182321006, 1.4558202448, 1.4941778289, 1.5333196103, 1.573261032, 1.614018295, 1.6556084416, 1.6980494505, 1.7413603456, 1.7855613233, 1.8306738995, 1.8767210817, 1.9237275734, 1.9717200158, 2.0207272795, 2.0707808186, 2.1219151068, 2.1741681851, 2.2275823605, 2.2822051216, 2.338090372, 2.3953001459, 2.4539070606, 2.5139977584, 2.575676075]

    AARD_calc = sum([abs(Sanjari(T, 345.0, 26.40E5, 0.3170)-P*1E6)/(P*1E6) for T, P in zip(Ts_dat, Ps_dat)])/len(Ts_dat)
    assert_close(AARD_calc, 0.006445800342803334)

    # Supposed to be 1.387 %, small difference
    # Functions are identical- data simply must be different.
    # Or different method sof calculating AARD. No worries.
    AARD_calc = sum([abs(Lee_Kesler(T, 345.0, 26.40E5, 0.3170)-P*1E6)/(P*1E6) for T, P in zip(Ts_dat, Ps_dat)])/len(Ts_dat)
    assert_close(AARD_calc, 0.01370923047231833)

    # Supposed to be 0.785 %, small difference; plus formula matches
    AARD_calc = sum([abs(Ambrose_Walton(T, 345.0, 26.40E5, 0.3170)-P*1E6)/(P*1E6) for T, P in zip(Ts_dat, Ps_dat)])/len(Ts_dat)
    assert_close(AARD_calc, 0.00841629399152493)

def test_Psat_IAPWS():
    Psat = Psat_IAPWS(300.)
    assert_close(Psat, 3536.5894130130105, rtol=1e-12)
    Psat = Psat_IAPWS(500.)
    assert_close(Psat, 2638897.7562732217, rtol=1e-12)
    Psat = Psat_IAPWS(600.)
    assert_close(Psat, 12344314.578376647, rtol=1e-12)

    # Points obtained with CoolProp
    assert_close(dPsat_IAPWS_dT(300.0), 207.88388134164325327, rtol=5e-15)
    assert_close(dPsat_IAPWS_dT(500.0), 49008.859762957346618, rtol=5e-15)
    assert_close(dPsat_IAPWS_dT(600.0), 160315.50500711359916, rtol=5e-15)
    assert_close(dPsat_IAPWS_dT(100.0), -0.094715356431800557785, rtol=5e-15)

def test_Tsat_IAPWS():
    # 3 checks from book
    Tsat = Tsat_IAPWS(1E5)
    assert_close(Tsat, 372.7559186113376, rtol=1e-13)
    Tsat = Tsat_IAPWS(1E6)
    assert_close(Tsat, 453.0356323914666, rtol=1e-13)
    Tsat = Tsat_IAPWS(1E7)
    assert_close(Tsat, 584.1494879985282, rtol=1e-13)

    assert_close(Tsat_IAPWS(Psat_IAPWS(553.123521)), 553.123521, rtol=1e-13)

    T_min = 159.77353993926621
    assert_close(Tsat_IAPWS(Psat_IAPWS(T_min)), T_min, rtol=1e-13)

def test_Psub_Clapeyron():
    Psub = Psub_Clapeyron(250.0, Tt=273.15, Pt=611.0, Hsub_t=51100.0)
    assert_close(Psub, 76.06457150831804)

def test_Wagner_original_fitting_jacobian():
    T, Tc, Pc, a, b, c, d = 100.0, 475.03, 2980000.0, -8.32915, 2.37044, -3.75113, -4.6033
    der_num = [derivative(lambda a: Wagner_original(T, Tc, Pc, a, b, c, d), a, dx=a*1e-5),
     derivative(lambda b: Wagner_original(T, Tc, Pc, a, b, c, d), b, dx=b*1e-5),
     derivative(lambda c: Wagner_original(T, Tc, Pc, a, b, c, d), c, dx=c*1e-5),
     derivative(lambda d: Wagner_original(T, Tc, Pc, a, b, c, d), d, dx=d*1e-5)]

    der_expect = [[6.38493817686558e-10, 5.67321421625625e-10, 3.9796661447548854e-10, 1.9583105182859243e-10]]
    der_analytical = Wagner_original_fitting_jacobian([T], Tc, Pc, a, b, c, d)
    assert_close1d(der_expect, der_analytical, rtol=1e-13)
    assert_close1d(der_analytical, [der_num], rtol=1e-7)

def test_Wagner_fitting_jacobian():
    T, Tc, Pc, a, b, c, d = 100.0, 475.03, 2980000.0, -8.32915, 2.37044, -3.75113, -4.6033
    der_num = [derivative(lambda a: Wagner(T, Tc, Pc, a, b, c, d), a, dx=a*1e-5),
     derivative(lambda b: Wagner(T, Tc, Pc, a, b, c, d), b, dx=b*1e-5),
     derivative(lambda c: Wagner(T, Tc, Pc, a, b, c, d), c, dx=c*1e-5),
     derivative(lambda d: Wagner(T, Tc, Pc, a, b, c, d), d, dx=d*1e-5)]

    der_expect = [[5.1791400515036586e-11, 4.601825445175529e-11, 3.633081272138977e-11, 2.0120443215711467e-11]]
    der_analytical = Wagner_fitting_jacobian([T], Tc, Pc, a, b, c, d)
    assert_close1d(der_expect, der_analytical, rtol=1e-13)
    assert_close1d(der_analytical, [der_num], rtol=1e-7)

def test_Antoine_fitting_jacobian():

    T, A, B, C = 100.0, 8.7687, 395.744, -6.469
    der_num = [derivative(lambda A: Antoine(T, A, B, C), A, dx=A*1e-5),
     derivative(lambda B: Antoine(T, A, B, C), B, dx=B*1e-5),
     derivative(lambda C: Antoine(T, A, B, C), C, dx=C*1e-5)]
    der_expect =  [[79389.37469005348, -848.802800034785, 3591.414774748115]]
    der_analytical = Antoine_fitting_jacobian([T], A, B, C)
    assert_close1d(der_analytical, [der_num], rtol=1e-7)
    assert_close1d(der_expect, der_analytical, rtol=1e-13)

    # Zero point
    T, A, B, C = 30, 3.45604+5, 1044.038, -53.893
    der_num = [derivative(lambda A: Antoine(T, A, B, C), A, dx=A*1e-5),
     derivative(lambda B: Antoine(T, A, B, C), B, dx=B*1e-5),
     derivative(lambda C: Antoine(T, A, B, C), C, dx=C*1e-5)]
    der_expect =  [[0.0, 0.0, 0.0]]
    der_analytical = Antoine_fitting_jacobian([T], A, B, C)
    assert_close1d(der_analytical, [der_num], rtol=1e-7)
    assert_close1d(der_expect, der_analytical, rtol=1e-13)

def test_Yaws_Psat():
    assert_close(Yaws_Psat(T=400.0, A=28.588+ log10(101325/760), B=-2469, C=-7.351, D=2.8025E-10, E=2.7361E-6), 708657.0891069275, rtol=1e-14)

    dPsat_analytical = dYaws_Psat_dT(T=400.0, A=28.588+ log10(101325/760), B=-2469, C=-7.351, D=2.8025E-10, E=2.7361E-6)
    assert_close(dPsat_analytical, 15728.182983674578, rtol=1e-13)

    dPsat_num = derivative(lambda T: Yaws_Psat(T=T, A=28.588+ log10(101325/760), B=-2469, C=-7.351, D=2.8025E-10, E=2.7361E-6),
               400.0, dx=400.0*1e-6)

    assert_close(dPsat_num, dPsat_analytical, rtol=1e-9)

    d2Psat_analytical = d2Yaws_Psat_dT2(T=400.0, A=28.588+ log10(101325/760), B=-2469, C=-7.351, D=2.8025E-10, E=2.7361E-6)
    assert_close(d2Psat_analytical, 264.6651867661574, rtol=1e-13)
    d2Psat_num = derivative(lambda T: dYaws_Psat_dT(T=T, A=28.588+ log10(101325/760), B=-2469, C=-7.351, D=2.8025E-10, E=2.7361E-6),
               400.0, dx=400.0*1e-6)
    assert_close(d2Psat_num, d2Psat_analytical, rtol=1e-9)


    T, A, B, C, D, E = 400.0, 28.588+ log10(101325/760), -2469, -7.351, 2.8025E-10, 2.7361E-6
    der_num = [derivative(lambda A: Yaws_Psat(T, A, B, C, D, E), A, dx=A*1e-5),
         derivative(lambda B: Yaws_Psat(T, A, B, C, D, E), B, dx=B*1e-5),
         derivative(lambda C: Yaws_Psat(T, A, B, C, D, E), C, dx=C*1e-5),
         derivative(lambda D: Yaws_Psat(T, A, B, C, D, E), D, dx=D*3e-4), # This derivative is not tight but sympy checks it out
         derivative(lambda E: Yaws_Psat(T, A, B, C, D, E), E, dx=E*1e-5),]

    der_expect = [[1631743.2494221947, 4079.3581235554866, 4245893.825440976, 652697299.7688779, 261078919907.55115]]
    der_analytical = Yaws_Psat_fitting_jacobian([T], A, B, C, D, E)
    assert_close1d(der_expect, der_analytical, rtol=1e-13)
    assert_close1d(der_analytical, [der_num], rtol=1e-6)


    # Overflow catch
    Yaws_Psat(T=20000.0, A=39.7918+3, B=-2965.83, C=-12.073, D=0.0033269, E=1.58609e-6)




def test_TDE_PVExpansion():
    assert_close(TDE_PVExpansion(T=273.16, a1=23.7969+log(1000), a2=-11422, a3=0.177978), 4.062206573980815e-05, rtol=1e-14)

    # overflow
    TDE_PVExpansion(T=203.65, a1=1.0, a2=1.0, a3=1.0, a4=0.0, a5=1.0, a6=0, a7=0, a8=0)


def test_TRC_Antoine_extended_fitting_jacobian():
    T, Tc = 180.0, 227.51
    args_in = [-120., 8.95894, 510.595, -15.95, 2.41377, -93.74, 7425.9]
    TRC_Antoine_extended(T, Tc, *args_in)

    def to_jac(args):
        return TRC_Antoine_extended(T, Tc, *args)

    jac_num = jacobian(to_jac, args_in, scalar=True, perturbation=1e-6)
    jac_analytical = TRC_Antoine_extended_fitting_jacobian([T], Tc, *args_in)
    jac_expect = [[-363.615682458313, 1626355.201995779, -9913.777519023339, 30855.99044392394, -8683.023631650121, 0.0612020261205086, 1.1872467742453418e-05]]
    jac_sympy = [[-363.615682458313801, 1626355.20199577895, -9913.77751902333938, 30855.9904439239311, -8683.02363165013643, 0.0612020261205090756, 0.0000118724677424535564]]

    assert_close2d([jac_num], jac_analytical, rtol=4e-3)
    assert_close2d(jac_analytical, jac_expect, rtol=1e-12)
    assert_close2d(jac_analytical, jac_sympy, rtol=1e-13)

    T = 120
    # x = 0
    jac_num = jacobian(to_jac, args_in, scalar=True, perturbation=1e-8)
    jac_sympy_medium = [[0, 25938.6647261630280, -249.290386604161739, 1223.31979767565516, 0, 0, 0]]
    jac_analytical_expect = [[0.0, 25938.66472616303, -249.2903866041618, 1223.3197976756558, 0.0, 0.0, 0.0]]
    jac_analytical = TRC_Antoine_extended_fitting_jacobian([T], Tc, *args_in)
    assert_close2d([jac_num], jac_analytical, rtol=1e-6)
    assert_close2d(jac_analytical, jac_analytical_expect, rtol=1e-12)
    assert_close2d(jac_analytical, jac_sympy_medium, rtol=1e-13)

    T = 10
    # Hard zeros
    jac_analytical = TRC_Antoine_extended_fitting_jacobian([T], Tc, *args_in)
    jac_num = jacobian(to_jac, args_in, scalar=True, perturbation=1e-8)
    jac_expect = [[0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]]
    assert_close2d([jac_num], jac_analytical, rtol=0, atol=0)
    assert_close2d(jac_expect, jac_analytical, rtol=0, atol=0)



    # Slow test case, for timing
    args =(np.array([203.65, 209.55, 212.45, 234.05, 237.04, 243.25, 249.35, 253.34,
           257.25, 262.12, 264.5 , 267.05, 268.95, 269.74, 272.95, 273.46,
           275.97, 276.61, 277.23, 282.03, 283.06, 288.94, 291.49, 293.15,
           293.15, 293.85, 294.25, 294.45, 294.6 , 294.63, 294.85, 297.05,
           297.45, 298.15, 298.15, 298.15, 298.15, 298.15, 299.86, 300.75,
           301.35, 303.15, 303.15, 304.35, 304.85, 305.45, 306.25, 308.15,
           308.15, 308.15, 308.22, 308.35, 308.45, 308.85, 309.05, 311.65,
           311.85, 311.85, 311.95, 312.25, 314.68, 314.85, 317.75, 317.85,
           318.05, 318.15, 318.66, 320.35, 320.35, 320.45, 320.65, 322.55,
           322.65, 322.85, 322.95, 322.95, 323.35, 323.55, 324.65, 324.75,
           324.85, 324.85, 325.15, 327.05, 327.15, 327.2 , 327.25, 327.35,
           328.22, 328.75, 328.85, 333.73, 338.95]), np.float64(508.1), np.float64(67.0), np.float64(8.94), np.float64(1130.0), np.float64(-44.0), np.float64(2.5), np.float64(333.0), np.float64(-24950.0))

    TRC_Antoine_extended_fitting_jacobian(*args)



def test_Arrhenius_parameters():
    T, P, dP_dT = 400.0, 1E5, 1E3
    result = Arrhenius_parameters(T, P, dP_dT)
    expect = (400.0, 100000.0, -1600.0)
    assert_close1d(result, expect, rtol=1e-13)

def test_Arrhenius_extrapolation():
    result = Arrhenius_extrapolation(300.0, 400.0, 1E5, -1600)
    assert_close(result, 26359.71381157267, rtol=1e-12)


def test_Arrhenius_extrapolation_derivatives():
    # Test conditions
    T, T_ref, P_ref, slope = 300.0, 400.0, 1E5, -1600

    # First derivative test
    dP_dT_analytical = dArrhenius_extrapolation_dT(T, T_ref, P_ref, slope)
    assert_close(dP_dT_analytical, 468.61713442795866, rtol=1e-13)
    dP_dT_numerical = derivative(lambda T: Arrhenius_extrapolation(T, T_ref, P_ref, slope), T, dx=T*1e-6)
    assert_close(dP_dT_analytical, dP_dT_numerical, rtol=1e-8)

    # Second derivative test
    d2P_dT2_analytical = d2Arrhenius_extrapolation_dT2(T, T_ref, P_ref, slope)
    assert_close(d2P_dT2_analytical, 5.206857049199541, rtol=1e-13)
    d2P_dT2_numerical = derivative(lambda T: dArrhenius_extrapolation_dT(T, T_ref, P_ref, slope), T, dx=T*1e-6)
    assert_close(d2P_dT2_analytical, d2P_dT2_numerical, rtol=1e-8)

    # Third derivative test
    d3P_dT3_analytical = d3Arrhenius_extrapolation_dT3(T, T_ref, P_ref, slope)
    assert_close(d3P_dT3_analytical, 0.012727872786932212, rtol=1e-13)
    d3P_dT3_numerical = derivative(lambda T: d2Arrhenius_extrapolation_dT2(T, T_ref, P_ref, slope), T, dx=T*1e-6)
    assert_close(d3P_dT3_analytical, d3P_dT3_numerical, rtol=1e-8)


def test_vapor_pressure_edge_guards_and_getattr():
    import math
    from chemicals import vapor_pressure as vp

    assert vp.Psub_data_Landolt_Antoine.shape[0] > 0

    assert_close(
        dTRC_Antoine_extended_dT(273.15, 227.51, 0.0, 8.95894, 510.595, -15.95, 2.41377, -93.74, 7425.9),
        dAntoine_dT(273.15, 8.95894, 510.595, -15.95, base=10.0),
        rtol=1e-13,
    )
    assert_close(
        d2TRC_Antoine_extended_dT2(273.15, 227.51, 0.0, 8.95894, 510.595, -15.95, 2.41377, -93.74, 7425.9),
        d2Antoine_dT2(273.15, 8.95894, 510.595, -15.95, base=10.0),
        rtol=1e-13,
    )
    jac0 = TRC_Antoine_extended_fitting_jacobian([273.15], 227.51, 0.0, 8.95894, 510.595, -15.95, 2.41377, -93.74, 7425.9)
    assert all(math.isfinite(val) for val in jac0[0])

    assert dWagner_dT(200.0, 190.551, 4599200, -6.02242, 1.26652, -0.5707, -1.366) == 0.0
    assert d2Wagner_dT2(200.0, 190.551, 4599200, -6.02242, 1.26652, -0.5707, -1.366) == 0.0
    assert dWagner_original_dT(200.0, 190.53, 4596420., -6.00435, 1.1885, -0.834082, -1.22833) == 0.0
    assert d2Wagner_original_dT2(200.0, 190.53, 4596420., -6.00435, 1.1885, -0.834082, -1.22833) == 0.0
    assert math.isinf(d2Wagner_dT2(190.551, 190.551, 4599200, -6.02242, 1.26652, -0.5707, -1.366))
    assert math.isinf(d2Wagner_original_dT2(190.53, 190.53, 4596420., -6.00435, 1.1885, -0.834082, -1.22833))
