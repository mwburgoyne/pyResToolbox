#!/usr/bin/env python3
"""
Tests for every documented code example in the RST documentation files.
Ensures that documented API calls actually work and return expected results.
Run with: PYTHONPATH=/home/mark/projects python3 -m pytest tests/test_doc_examples.py -v
Or standalone: PYTHONPATH=/home/mark/projects python3 tests/test_doc_examples.py
"""

import sys
import os
import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..'))
import pyrestoolbox.gas as gas
import pyrestoolbox.oil as oil
import pyrestoolbox.brine as brine
import pyrestoolbox.layer as layer
import pyrestoolbox.nodal as nodal
import pyrestoolbox.simtools as simtools
import pyrestoolbox.library as library

RTOL = 1e-6  # Relative tolerance for floating point comparisons

# =============================================================================
# Gas Module Documentation Examples (docs/gas.rst)
# =============================================================================

def test_doc_gas_z_dak_pmc():
    """gas.rst: gas_z with DAK/PMC for sg=0.68"""
    result = gas.gas_z(p=2350, sg=0.68, degf=180, zmethod='DAK', cmethod='PMC')
    assert isinstance(result, float)
    assert abs(result - 0.8785390925376578) / 0.8785390925376578 < RTOL

def test_doc_gas_z_bur_co2():
    """gas.rst: gas_z for pure CO2 with BNS method"""
    result = gas.gas_z(p=2350, sg=0.68, degf=180, co2=1.0, zmethod='BNS', cmethod='BNS')
    assert isinstance(result, float)
    assert abs(result - 0.5258309021348752) / 0.5258309021348752 < RTOL

def test_doc_gas_sg():
    """gas.rst: gas_sg for mixture with H2"""
    result = gas.gas_sg(hc_mw=19.0, co2=0.05, h2s=0.10, n2=0, h2=0.20)
    assert isinstance(result, float)
    assert abs(result - 0.6338246461857093) / 0.6338246461857093 < RTOL

def test_doc_gas_z_bur_mixture():
    """gas.rst: gas_z BNS for complex mixture"""
    gsg = gas.gas_sg(hc_mw=19.0, co2=0.05, h2s=0.10, n2=0, h2=0.20)
    result = gas.gas_z(p=2350, sg=gsg, degf=180, co2=0.05, h2s=0.10, n2=0, h2=0.20, zmethod='BNS', cmethod='BNS')
    assert isinstance(result, float)
    assert abs(result - 0.9048153036714465) / 0.9048153036714465 < RTOL

def test_doc_gas_tc_pc_pmc():
    """gas.rst: gas_tc_pc with PMC defaults"""
    tc, pc = gas.gas_tc_pc(sg=0.7, co2=0.15)
    assert abs(tc - 363.9387708314338) / 363.9387708314338 < RTOL
    assert abs(pc - 738.3190067714969) / 738.3190067714969 < RTOL

def test_doc_gas_tc_pc_sut_fixed_tc():
    """gas.rst: gas_tc_pc with SUT and fixed tc"""
    tc, pc = gas.gas_tc_pc(sg=0.7, co2=0.15, tc=365, cmethod='SUT')
    assert tc == 365  # Should be returned unchanged
    assert abs(pc - 709.2356299485114) / 709.2356299485114 < RTOL

def test_doc_gas_z_n2_co2():
    """gas.rst: gas_z with N2 and CO2"""
    result = gas.gas_z(p=1000, sg=0.75, degf=160, n2=0.02, co2=0.17)
    assert isinstance(result, float)
    assert abs(result - 0.9138558878125714) / 0.9138558878125714 < RTOL

def test_doc_gas_z_hy():
    """gas.rst: gas_z with HY method"""
    result = gas.gas_z(p=1000, sg=0.75, degf=160, n2=0.02, co2=0.17, zmethod='HY')
    assert isinstance(result, float)
    assert abs(result - 0.9141985338249619) / 0.9141985338249619 < RTOL

def test_doc_gas_z_sut_array():
    """gas.rst: gas_z array with SUT"""
    result = gas.gas_z(p=[1000, 2000], sg=0.75, degf=160, cmethod='SUT', n2=0.02, co2=0.17)
    assert isinstance(result, np.ndarray)
    assert len(result) == 2
    expected = np.array([0.91900003, 0.87160514])
    np.testing.assert_allclose(result, expected, rtol=RTOL)

def test_doc_gas_ug_hy_sut():
    """gas.rst: gas_ug with HY/SUT"""
    result = gas.gas_ug(p=1000, sg=0.75, degf=180, zmethod='HY', cmethod='SUT')
    assert isinstance(result, float)
    assert abs(result - 0.014116800815086943) / 0.014116800815086943 < RTOL

def test_doc_gas_ug_default():
    """gas.rst: gas_ug with defaults"""
    result = gas.gas_ug(p=1000, sg=0.75, degf=180)
    assert isinstance(result, float)
    assert abs(result - 0.014107936105490536) / 0.014107936105490536 < RTOL

def test_doc_gas_cg_scalar():
    """gas.rst: gas_cg scalar"""
    result = gas.gas_cg(p=2000, sg=0.68, degf=120, co2=0.05)
    assert isinstance(result, float)
    assert abs(result - 0.0005376199398706931) / 0.0005376199398706931 < RTOL

def test_doc_gas_cg_array():
    """gas.rst: gas_cg array"""
    result = gas.gas_cg(p=np.array([1000, 2000]), sg=0.68, degf=120, co2=0.05)
    assert isinstance(result, np.ndarray)
    expected = np.array([0.00110415, 0.00053762])
    np.testing.assert_allclose(result, expected, rtol=RTOL)

def test_doc_gas_bg_scalar():
    """gas.rst: gas_bg scalar"""
    result = gas.gas_bg(p=3000, sg=0.78, degf=240)
    assert isinstance(result, float)
    assert abs(result - 0.005927563975073749) / 0.005927563975073749 < RTOL

def test_doc_gas_bg_array_inverse():
    """gas.rst: 1/gas_bg array"""
    result = 1 / gas.gas_bg(p=[3000, 5000], sg=0.78, degf=240)
    assert isinstance(result, np.ndarray)
    expected = np.array([168.70336688, 249.54573283])
    np.testing.assert_allclose(result, expected, rtol=RTOL)

def test_doc_gas_den():
    """gas.rst: gas_den with impurities"""
    result = gas.gas_den(p=2000, sg=0.75, degf=150, zmethod='HY', cmethod='SUT', n2=0.02, co2=0.15, h2s=0.02)
    assert isinstance(result, float)
    assert abs(result - 7.7365671662831526) / 7.7365671662831526 < RTOL

def test_doc_gas_thermal_field():
    """gas.rst: gas_thermal field units with CO2"""
    r = gas.gas_thermal(p=3000, sg=0.75, degf=200, co2=0.1)
    assert abs(r['Cp'] - 13.83976426974385) / 13.83976426974385 < RTOL
    assert abs(r['JT'] - 0.017781089107395787) / 0.017781089107395787 < RTOL

def test_doc_gas_thermal_array():
    """gas.rst: gas_thermal array of pressures"""
    r = gas.gas_thermal(p=[1000, 3000, 6000], sg=0.65, degf=180)
    expected = np.array([0.03955315, 0.01665755, 0.00185701])
    np.testing.assert_allclose(r['JT'], expected, rtol=1e-5)

def test_doc_gas_thermal_metric():
    """gas.rst: gas_thermal metric units"""
    r = gas.gas_thermal(p=200, sg=0.75, degf=90, co2=0.1, metric=True)
    assert abs(r['Cp'] - 57.9386394857566) / 57.9386394857566 < RTOL
    assert abs(r['JT'] - 1.5177952095464358) / 1.5177952095464358 < RTOL

def test_doc_gas_water_content():
    """gas.rst: gas_water_content"""
    result = gas.gas_water_content(p=1500, degf=165)
    assert isinstance(result, float)
    assert abs(result - 0.6474226409378979) / 0.6474226409378979 < RTOL

def test_doc_gas_water_content_salinity():
    """gas.rst: gas_water_content with salinity"""
    result = gas.gas_water_content(p=1500, degf=165, salinity=5)
    assert isinstance(result, float)
    assert result < gas.gas_water_content(p=1500, degf=165)  # salinity reduces water content
    assert abs(result - 0.628635730743162) / 0.628635730743162 < RTOL

def test_doc_gas_sg_pure_methane():
    """gas.rst: gas_sg for pure methane"""
    result = gas.gas_sg(hc_mw=16.043, co2=0, h2s=0, n2=0, h2=0)
    assert isinstance(result, float)
    assert abs(result - 0.5537797721781152) / 0.5537797721781152 < RTOL

def test_bns_recommended_for_high_inerts():
    """gas.rst: BNS method is strongly recommended for high CO2/H2S/N2/H2 gases.

    Standard correlations (DAK/HY with PMC/SUT) were developed for sweet natural
    gas and become unreliable at high impurity concentrations. The BNS method (tuned
    5-component Peng-Robinson EOS) handles the full range from pure hydrocarbon to
    100% inerts. This test demonstrates the BNS method working correctly for:
    - Pure CO2 (z should be << 1 at moderate pressure, sub-critical)
    - Pure H2S (should produce valid z-factor)
    - Pure N2 (should be near 1.0 at moderate conditions)
    - High H2 blend (auto-selects BNS when h2 > 0)
    - Mixed high-inert gas (50%+ inerts)

    Standard methods will either fail or produce unreliable results for these cases.
    """
    # Pure CO2 at 2000 psia, 150 degF - BNS handles supercritical CO2 correctly
    z_co2 = gas.gas_z(p=2000, sg=0.65, degf=150, co2=1.0, zmethod='BNS', cmethod='BNS')
    assert 0.2 < z_co2 < 0.8, f"Pure CO2 Z-factor should be well below 1.0, got {z_co2}"

    # Pure H2S at 2000 psia, 200 degF
    z_h2s = gas.gas_z(p=2000, sg=0.65, degf=200, h2s=1.0, zmethod='BNS', cmethod='BNS')
    assert 0.2 < z_h2s < 0.9, f"Pure H2S Z-factor should be well below 1.0, got {z_h2s}"

    # Pure N2 at 2000 psia, 150 degF - N2 is supercritical, z near 1
    z_n2 = gas.gas_z(p=2000, sg=0.65, degf=150, n2=1.0, zmethod='BNS', cmethod='BNS')
    assert 0.8 < z_n2 < 1.2, f"Pure N2 Z-factor should be near 1.0, got {z_n2}"

    # High H2 blend (20% H2) - auto-selects BNS when h2 > 0
    gsg = gas.gas_sg(hc_mw=19.0, co2=0.05, h2s=0.10, n2=0, h2=0.20)
    z_h2_blend = gas.gas_z(p=2000, sg=gsg, degf=180, co2=0.05, h2s=0.10, n2=0, h2=0.20)
    assert 0.5 < z_h2_blend < 1.1, f"H2 blend Z-factor should be reasonable, got {z_h2_blend}"

    # Mixed high-inert gas: 30% CO2, 10% H2S, 15% N2 = 55% inerts
    gsg_mix = gas.gas_sg(hc_mw=18.0, co2=0.30, h2s=0.10, n2=0.15, h2=0)
    z_mix = gas.gas_z(p=3000, sg=gsg_mix, degf=200, co2=0.30, h2s=0.10, n2=0.15, zmethod='BNS', cmethod='BNS')
    assert 0.3 < z_mix < 1.0, f"High-inert mix Z-factor should be valid, got {z_mix}"

    # Verify BNS viscosity also works for these cases (LBC correlation)
    ug_co2 = gas.gas_ug(p=2000, sg=0.65, degf=150, co2=1.0, zmethod='BNS', cmethod='BNS')
    assert ug_co2 > 0, "BNS viscosity for pure CO2 must be positive"

    ug_h2_blend = gas.gas_ug(p=2000, sg=gsg, degf=180, co2=0.05, h2s=0.10, n2=0, h2=0.20, zmethod='BNS', cmethod='BNS')
    assert ug_h2_blend > 0, "BNS viscosity for H2 blend must be positive"

def test_doc_gas_ponz2p_scalar():
    """gas.rst: gas_ponz2p scalar"""
    result = gas.gas_ponz2p(poverz=2500, sg=0.75, degf=165)
    assert isinstance(result, float)
    assert abs(result - 2081.5489292144775) / 2081.5489292144775 < RTOL

def test_doc_gas_ponz2p_array():
    """gas.rst: gas_ponz2p array"""
    result = gas.gas_ponz2p(poverz=[2500, 5000], sg=0.75, degf=165)
    assert isinstance(result, np.ndarray)
    expected = np.array([2081.54892921, 4856.97983205])
    np.testing.assert_allclose(result, expected, rtol=RTOL)

def test_doc_gas_grad2sg():
    """gas.rst: gas_grad2sg"""
    result = gas.gas_grad2sg(grad=0.0657, p=2500, degf=175)
    assert isinstance(result, float)
    assert abs(result - 0.7495803994806547) / 0.7495803994806547 < RTOL

def test_doc_gas_dmp_positive():
    """gas.rst: gas_dmp positive (p1 < p2)"""
    result = gas.gas_dmp(p1=1000, p2=2000, degf=185, sg=0.78, zmethod='HY', cmethod='SUT', n2=0.05, co2=0.1, h2s=0.02)
    assert isinstance(result, float)
    assert result > 0
    assert abs(result - 213751374.11416614) / 213751374.11416614 < RTOL

def test_doc_gas_dmp_negative():
    """gas.rst: gas_dmp negative (p1 > p2) with fixed tc/pc"""
    result = gas.gas_dmp(p1=2000, p2=1000, degf=185, sg=0.78, tc=371, pc=682)
    assert isinstance(result, float)
    assert result < 0
    assert abs(result - (-213774563.18665993)) / 213774563.18665993 < RTOL

def test_doc_gas_fws_sg():
    """gas.rst: gas_fws_sg"""
    result = gas.gas_fws_sg(sg_g=0.855, cgr=30, api_st=53)
    assert isinstance(result, float)
    assert abs(result - 0.937116010334538) / 0.937116010334538 < RTOL

def test_doc_gas_rate_radial_scalar():
    """gas.rst: gas_rate_radial scalar"""
    result = gas.gas_rate_radial(k=5, h=50, pr=2000, pwf=750, r_w=0.3, r_ext=1500, degf=180, sg=0.75, D=0.01, S=5)
    assert isinstance(result, float)
    assert abs(result - 2079.247245762053) / 2079.247245762053 < RTOL

def test_doc_gas_rate_radial_array():
    """gas.rst: gas_rate_radial array"""
    result = gas.gas_rate_radial(k=1, h=50, pr=[2000, 1000], pwf=750, r_w=0.3, r_ext=1500, degf=180, sg=0.75, D=0.01, S=5)
    assert isinstance(result, np.ndarray)
    expected = np.array([704.4284481946929, 135.06896739343182])
    np.testing.assert_allclose(result, expected, rtol=RTOL)

def test_doc_gas_rate_linear_scalar():
    """gas.rst: gas_rate_linear scalar"""
    result = gas.gas_rate_linear(k=0.1, area=50, length=200, pr=2000, pwf=250, degf=180, sg=0.8)
    assert isinstance(result, float)
    assert abs(result - 1.3057674900081304) / 1.3057674900081304 < RTOL

def test_doc_gas_rate_linear_array():
    """gas.rst: gas_rate_linear array"""
    result = gas.gas_rate_linear(k=0.1, area=50, length=200, pr=[2000, 1000, 500], pwf=250, degf=180, sg=0.8)
    assert isinstance(result, np.ndarray)
    expected = np.array([1.3057674900081304, 0.33536123924681194, 0.06793847327634946])
    np.testing.assert_allclose(result, expected, rtol=RTOL)

# =============================================================================
# Oil Module Documentation Examples (docs/oil.rst)
# =============================================================================

def test_doc_oil_ja_sg():
    """oil.rst: oil_ja_sg"""
    result = oil.oil_ja_sg(mw=150, ja=0.5)
    assert isinstance(result, float)
    assert abs(result - 0.8583666666666667) / 0.8583666666666667 < RTOL

def test_doc_oil_twu_props():
    """oil.rst: oil_twu_props"""
    result = oil.oil_twu_props(mw=225, ja=0.5)
    assert isinstance(result, tuple)
    assert len(result) == 5
    expected = (0.8954444444444445, 1068.3961103813851, 1422.4620493584146, 264.23402773211745, 13.498328588856445)
    for r, e in zip(result, expected):
        assert abs(float(r) - e) / abs(e) < RTOL

def test_doc_oil_rs_st():
    """oil.rst: oil_rs_st"""
    result = oil.oil_rs_st(psp=114.7, degf_sp=80, api=38)
    assert isinstance(result, float)
    assert abs(result - 65.13473727262924) / 65.13473727262924 < RTOL

def test_doc_oil_pbub_valmc():
    """oil.rst: oil_pbub with VALMC default"""
    result = oil.oil_pbub(api=43, degf=185, rsb=2350, sg_g=0.72)
    assert isinstance(result, float)
    assert abs(result - 5199.2406069808885) / 5199.2406069808885 < RTOL

def test_doc_oil_pbub_stan():
    """oil.rst: oil_pbub with Standing via sg_sp"""
    result = oil.oil_pbub(api=43, degf=185, rsb=2350, sg_sp=0.72, pbmethod='STAN')
    assert isinstance(result, float)
    assert abs(result - 6375.585894698239) / 6375.585894698239 < RTOL

def test_doc_oil_pbub_class_object():
    """oil.rst: oil_pbub using class object"""
    result = oil.oil_pbub(api=43, degf=185, rsb=2350, sg_g=0.72, pbmethod=oil.pb_method.STAN)
    assert isinstance(result, float)
    assert result > 0

def test_doc_oil_pbub_metric():
    """oil.rst: oil_pbub metric example"""
    result = oil.oil_pbub(api=43, degf=85, rsb=418.8, sg_g=0.72, metric=True)
    assert abs(result - 358.5685338835858) / 358.5685338835858 < RTOL

def test_doc_oil_rs_bub():
    """oil.rst: oil_rs_bub"""
    result = oil.oil_rs_bub(api=43, degf=185, pb=5179.5, sg_sp=0.72)
    assert isinstance(result, float)
    assert abs(result - 1872.666133282599) / 1872.666133282599 < RTOL

def test_doc_oil_rs_with_pb_rsb():
    """oil.rst: oil_rs with both pb and rsb"""
    result = oil.oil_rs(api=43, degf=185, sg_sp=0.72, p=3000, pb=5179.5, rsb=2370)
    assert isinstance(result, float)
    assert abs(result - 1017.9424383646037) / 1017.9424383646037 < RTOL

def test_doc_oil_rs_with_rsb_only():
    """oil.rst: oil_rs with rsb only"""
    result = oil.oil_rs(api=43, degf=185, sg_sp=0.72, p=3000, rsb=2370)
    assert isinstance(result, float)
    assert abs(result - 1010.0669567201218) / 1010.0669567201218 < RTOL

def test_doc_oil_rs_with_pb_only():
    """oil.rst: oil_rs with pb only"""
    result = oil.oil_rs(api=43, degf=185, sg_sp=0.72, p=3000, pb=5180)
    assert isinstance(result, float)
    assert abs(result - 1009.3659245027709) / 1009.3659245027709 < RTOL

def test_doc_oil_rs_stan():
    """oil.rst: oil_rs with Standing method"""
    result = oil.oil_rs(api=43, degf=185, sg_sp=0.72, p=3000, pb=5180, rsmethod='STAN')
    assert isinstance(result, float)
    assert abs(result - 1222.433183517944) / 1222.433183517944 < RTOL

def test_doc_oil_co_above_pb():
    """oil.rst: oil_co above bubble point"""
    result = oil.oil_co(p=6000, api=47, degf=180, sg_sp=0.72, rsb=2750, pb=4945)
    assert isinstance(result, float)
    assert abs(result - 3.63915926110187e-05) / 3.63915926110187e-05 < RTOL

def test_doc_oil_co_below_pb():
    """oil.rst: oil_co below bubble point"""
    result = oil.oil_co(p=2000, api=47, degf=180, sg_sp=0.72, rsb=2750, pb=4945)
    assert isinstance(result, float)
    assert abs(result - 1.0122640715155418e-05) / 1.0122640715155418e-05 < RTOL

def test_doc_oil_deno():
    """oil.rst: oil_deno"""
    result = oil.oil_deno(p=2000, degf=165, rs=1000, rsb=2000, sg_g=0.72, api=38)
    assert isinstance(result, float)
    assert abs(result - 40.98349866963842) / 40.98349866963842 < RTOL

def test_doc_oil_bo_mcain():
    """oil.rst: oil_bo with McCain default"""
    result = oil.oil_bo(p=2000, pb=3000, degf=165, rs=1000, rsb=2000, sg_o=0.8, sg_g=0.68)
    assert isinstance(result, float)
    assert abs(result - 1.5075107735318138) / 1.5075107735318138 < RTOL

def test_doc_oil_bo_stan():
    """oil.rst: oil_bo with Standing"""
    result = oil.oil_bo(p=2000, pb=3000, degf=165, rs=1000, rsb=2000, sg_o=0.8, sg_g=0.68, bomethod='STAN')
    assert isinstance(result, float)
    assert abs(result - 1.5393786735904431) / 1.5393786735904431 < RTOL

def test_doc_oil_viso():
    """oil.rst: oil_viso"""
    result = oil.oil_viso(p=2000, api=38, degf=165, pb=3500, rs=1000)
    assert isinstance(result, float)
    assert abs(result - 0.416858469042502) / 0.416858469042502 < RTOL

def test_doc_sg_evolved_gas():
    """oil.rst: sg_evolved_gas"""
    result = oil.sg_evolved_gas(p=2000, degf=185, rsb=2370, api=43, sg_sp=0.72)
    assert isinstance(result, float)
    assert abs(result - 0.7872810977386344) / 0.7872810977386344 < RTOL

def test_doc_sg_st_gas():
    """oil.rst: sg_st_gas"""
    result = oil.sg_st_gas(114.7, rsp=1500, api=42, sg_sp=0.72, degf_sp=80)
    assert isinstance(result, float)
    assert abs(result - 1.1923932340625523) / 1.1923932340625523 < RTOL

def test_doc_sgg_wt_avg():
    """oil.rst: sgg_wt_avg"""
    result = oil.sgg_wt_avg(sg_sp=0.72, rsp=1000, sg_st=1.1, rst=5)
    assert isinstance(result, float)
    assert abs(result - 0.7218905472636816) / 0.7218905472636816 < RTOL

def test_doc_oil_api():
    """oil.rst: oil_api"""
    result = oil.oil_api(sg_value=0.82)
    assert isinstance(result, float)
    assert abs(result - 41.0609756097561) / 41.0609756097561 < RTOL

def test_doc_oil_sg():
    """oil.rst: oil_sg"""
    result = oil.oil_sg(api_value=45)
    assert isinstance(result, float)
    assert abs(result - 0.8016997167138811) / 0.8016997167138811 < RTOL

def test_doc_oil_rate_radial_scalar():
    """oil.rst: oil_rate_radial scalar with Vogel"""
    result = oil.oil_rate_radial(k=20, h=20, pr=1500, pwf=250, r_w=0.3, r_ext=1500, uo=0.8, bo=1.4, vogel=True, pb=1800)
    assert isinstance(result, float)
    assert abs(result - 256.21602502158214) / 256.21602502158214 < RTOL

def test_doc_oil_rate_radial_array():
    """oil.rst: oil_rate_radial array with Vogel"""
    result = oil.oil_rate_radial(k=20, h=20, pr=[1500, 2000], pwf=250, r_w=0.3, r_ext=1500, uo=0.8, bo=1.4, vogel=True, pb=1800)
    assert isinstance(result, np.ndarray)
    expected = np.array([256.21602502, 376.58731835])
    np.testing.assert_allclose(result, expected, rtol=RTOL)

def test_doc_oil_rate_linear_scalar():
    """oil.rst: oil_rate_linear scalar"""
    result = oil.oil_rate_linear(k=0.1, area=15000, pr=3000, pwf=500, length=500, uo=0.4, bo=1.5)
    assert isinstance(result, float)
    assert abs(result - 14.08521246363274) / 14.08521246363274 < RTOL

def test_doc_oil_rate_linear_array():
    """oil.rst: oil_rate_linear array"""
    result = oil.oil_rate_linear(k=[0.1, 1, 5, 10], area=15000, pr=3000, pwf=500, length=500, uo=0.4, bo=1.5)
    assert isinstance(result, np.ndarray)
    expected = np.array([14.08521246, 140.85212464, 704.26062318, 1408.52124636])
    np.testing.assert_allclose(result, expected, rtol=RTOL)

def test_doc_make_bot_og():
    """oil.rst: make_bot_og returns correct structure"""
    results = oil.make_bot_og(pvto=False, pi=4000, api=38, degf=175, sg_g=0.68, pmax=5500, pb=4500, nrows=10, export=False)
    assert isinstance(results, dict)
    for key in ['bot', 'deno', 'deng', 'denw', 'cw', 'uw', 'pb', 'rsb', 'rsb_scale', 'vis_frac', 'usat']:
        assert key in results, f"Missing key: {key}"
    assert results['pb'] == 4500
    assert results['bot'].shape[0] == 10

def test_doc_oil_harmonize_pb_only():
    """oil.rst: oil_harmonize with pb only — calculate rsb"""
    pb, rsb, frac, vf = oil.oil_harmonize(pb=3500, degf=175, api=38, sg_g=0.68)
    assert pb == 3500
    assert abs(rsb - 863.2858730417738) < 1  # Rsb ~863 scf/stb (VALMC inverse at pb)
    assert frac == 1.0
    assert vf == 1.0

def test_doc_oil_harmonize_both():
    """oil.rst: oil_harmonize with both pb and rsb"""
    pb, rsb, frac, vf = oil.oil_harmonize(pb=3500, rsb=1200, degf=175, api=38, sg_sp=0.68, sg_g=0.68)
    assert abs(frac - 1.3807) < 0.001

def test_doc_oil_harmonize_viscosity():
    """oil.rst: oil_harmonize with viscosity target"""
    pb, rsb, frac, vf = oil.oil_harmonize(pb=3000, rsb=500, degf=200, api=35, sg_sp=0.75, sg_g=0.75, uo_target=1.0, p_uo=3000)
    assert abs(vf - 1.7675) < 0.001

def test_doc_oilpvt_from_harmonize_pb_only():
    """nodal.rst: OilPVT.from_harmonize with pb only"""
    opvt = oil.OilPVT.from_harmonize(degf=200, api=35, sg_g=0.75, pb=3000)
    rs_val = opvt.rs(2000, 200)
    vis_val = opvt.viscosity(2000, 200)
    assert abs(rs_val - 477.43697613289464) / 477.43697613289464 < RTOL
    assert abs(vis_val - 0.5794890274515275) / 0.5794890274515275 < RTOL

def test_doc_oilpvt_from_harmonize_full():
    """nodal.rst: OilPVT.from_harmonize with Pb, Rsb, and viscosity target"""
    opvt = oil.OilPVT.from_harmonize(degf=200, api=35, sg_sp=0.75, sg_g=0.75,
                                      pb=3000, rsb=500, uo_target=1.0, p_uo=3000)
    assert abs(opvt.vis_frac - 1.7675446945) / 1.7675446945 < RTOL
    assert abs(opvt.rsb_frac - 0.7130969275743666) / 0.7130969275743666 < RTOL

# =============================================================================
# Brine Module Documentation Examples (docs/brine.rst)
# =============================================================================

def test_doc_make_pvtw_table():
    """brine.rst: make_pvtw_table"""
    result = brine.make_pvtw_table(pi=3000, degf=200, wt=0, ch4_sat=0)
    assert isinstance(result, dict)
    assert abs(result['bw_ref'] - 1.027589195773527) / 1.027589195773527 < RTOL
    assert isinstance(result['cw_ref'], list) and len(result['cw_ref']) == 2, "cw_ref should be [usat, sat] list"
    assert abs(result['cw_ref'][0] - 3.0887176266534516e-06) / 3.0887176266534516e-06 < RTOL
    # RE-PINNED 3.7.3 with the new gas-free viscosity base (was
    # 0.30791821315761636 on the Mao-Duan chain; freshwater, so +0.069%).
    assert abs(result['visw_ref'] - 0.308131761431705) / 0.308131761431705 < RTOL
    assert 'table' in result

def test_doc_brine_props():
    """brine.rst: brine_props"""
    bw, lsg, visw, cw, rsw = brine.brine_props(p=160, degf=135, wt=1.5, ch4_sat=1.0)
    assert abs(bw - 1.015195299546271) / 1.015195299546271 < RTOL
    assert abs(lsg - 0.995013829171151) / 0.995013829171151 < RTOL
    # RE-PINNED 3.7.4: brine_props now applies the dissolved-CH4 viscosity
    # correction it had always omitted (+0.739% here at ch4_sat=1.0); 0.5047732519299403
    # until methane solubility came from Soreide-Whitson (Rsw 1.2567682353688225). Was
    # 0.5010724777812223 in 3.7.3 and 0.49829396877490323 before that.
    assert abs(visw - 0.5047246298320731) / 0.5047246298320731 < RTOL
    assert isinstance(cw, list) and len(cw) == 2, f"Cw should be [usat, sat] list, got {cw}"
    assert abs(cw[0] - 2.96963787711429e-06) / 2.96963787711429e-06 < RTOL  # Undersaturated Cw
    assert abs(cw[1] - 0.00013975438736827438) / 0.00013975438736827438 < RTOL  # Saturated Cw
    assert abs(rsw - 1.2384280389677467) / 1.2384280389677467 < RTOL

def test_doc_co2_brine_field():
    """brine.rst: CO2_Brine_Mixture field units"""
    # Re-pinned 2026-12-19 for the SP2010 Eq. 18 salt prefactor (1 + 2m/55.508);
    # was bw[0] 1.1090966489093108, x[0] 0.02431474274865895.
    mix = brine.CO2_Brine_Mixture(pres=5000, temp=275, ppm=30000, metric=False)
    assert isinstance(mix.bw, list)
    assert len(mix.bw) == 3
    assert abs(float(mix.bw[0]) - 1.108545360908702) / 1.108545360908702 < RTOL
    assert isinstance(mix.x, np.ndarray)
    assert abs(mix.x[0] - 0.024076000448575007) / 0.024076000448575007 < RTOL

def test_doc_co2_brine_metric():
    """brine.rst: CO2_Brine_Mixture metric units"""
    mix = brine.CO2_Brine_Mixture(pres=175, temp=85, metric=True)
    assert abs(mix.Rs - 24.769912141615826) / 24.769912141615826 < RTOL

def test_doc_make_pvtw_table_keys():
    """brine.rst: make_pvtw_table result keys"""
    result = brine.make_pvtw_table(pi=3000, degf=200, wt=0, ch4_sat=0)
    assert isinstance(result, dict)
    for key in ['table', 'pref', 'bw_ref', 'cw_ref', 'visw_ref', 'rsw_ref', 'den_ref']:
        assert key in result, f"Missing key: {key}"
    assert abs(result['bw_ref'] - 1.027589195773527) / 1.027589195773527 < RTOL

def test_doc_sw_pure_co2_field():
    """brine.rst: SoreideWhitson pure CO2 field units"""
    # Re-pinned 2026-11-12 (3.10.0) for the procedure-1 S&W solve and refit;
    # was bDen[0] 0.9730093241255896, Rs 151.45551874473742, bw[0] 1.1008729259876717.
    mix = brine.SoreideWhitson(pres=5000, temp=275, ppm=30000, y_CO2=1.0, metric=False)
    assert isinstance(mix.bDen, list) and len(mix.bDen) == 3
    # Re-pinned 2026-09-06 for the CO2 shift refit with McBride-Wright (2015)
    # in calibration (was 0.9738595754362946 from 2026-08-19).
    assert abs(mix.bDen[0] - 0.9737495400683142) / 0.9737495400683142 < RTOL
    assert abs(mix.Rs['CO2'] - 175.11151469652475) / 175.11151469652475 < RTOL
    # Re-pinned 2026-08-19 (was 1.0964191153239935, and 1.096613263262556
    # before the 2026-07-25 V_phi route change): published framework is now the
    # default. bw is the reciprocal of the density shift above.
    assert abs(mix.bw[0] - 1.108123758654722) / 1.108123758654722 < RTOL

def test_doc_sw_pure_ch4_field():
    """brine.rst: SoreideWhitson pure CH4 field units"""
    mix = brine.SoreideWhitson(pres=5000, temp=275, ppm=30000, y_CO2=0, sg=0.554, metric=False)
    assert abs(mix.Rs['CH4'] - 23.730041532474416) / 23.730041532474416 < RTOL
    # Re-pinned 2026-08-19 (was 0.9642344204009531).
    assert abs(mix.bDen[0] - 0.9637253265757386) / 0.9637253265757386 < RTOL

def test_doc_sw_mixed_gas_metric():
    """brine.rst: SoreideWhitson mixed gas metric"""
    mix = brine.SoreideWhitson(pres=200, temp=80, ppm=10000, y_CO2=0.1, y_H2S=0.05, sg=0.7, metric=True)
    assert abs(mix.Rs_total - 8.854387480089079) / 8.854387480089079 < RTOL
    # Re-pinned 2026-09-06 for the CO2 shift refit (was 0.9854888113586086 from
    # 2026-08-19). This case carries H2S.
    assert abs(mix.bDen[0] - 0.9853534989991483) / 0.9853534989991483 < RTOL
    assert 'CO2' in mix.gas_comp and 'H2S' in mix.gas_comp and 'CH4' in mix.gas_comp

def test_doc_sw_co2_freshwater_cw_sat():
    """brine.rst: SoreideWhitson pure CO2 freshwater with Cf_sat"""
    mix = brine.SoreideWhitson(pres=175, temp=85, ppm=0, y_CO2=1.0, metric=True, cw_sat=True)
    assert abs(mix.Rs_total - 26.091648372872093) / 26.091648372872093 < RTOL
    # Re-pinned 2026-09-06 for the CO2 shift refit (was 0.00016187484271371722
    # from 2026-09-01). Cf_sat is a difference of two densities, so it amplifies
    # whatever moves the density.
    assert abs(mix.Cf_sat - 0.00017903544562664252) / 0.00017903544562664252 < RTOL
    assert isinstance(mix.water_content, dict)
    assert abs(mix.water_content['stb_mmscf'] - 1.8877077204528097) / 1.8877077204528097 < RTOL

# =============================================================================
# Layer Module Documentation Examples (docs/layer.rst)
# =============================================================================

def test_doc_lorenz2b_lang():
    """layer.rst: lorenz2b with Langmuir"""
    result = layer.lorenz2b(0.75, lrnz_method='LANG')
    assert abs(result - 16.139495254539547) / 16.139495254539547 < RTOL

def test_doc_lorenz2b_exp():
    """layer.rst: lorenz2b with Exponential default"""
    result = layer.lorenz2b(0.75)
    assert abs(result - 7.978108090962671) / 7.978108090962671 < RTOL

def test_doc_lorenzfromb_lang():
    """layer.rst: lorenzfromb with Langmuir"""
    result = layer.lorenzfromb(16.139495254539547, lrnz_method='LANG')
    assert abs(result - 0.750000182307895) / 0.750000182307895 < RTOL

def test_doc_lorenzfromb_exp():
    """layer.rst: lorenzfromb with Exponential default"""
    result = layer.lorenzfromb(7.978108090962671)
    assert abs(result - 0.7500000108799212) / 0.7500000108799212 < RTOL

def test_doc_lorenz_from_flow_fraction():
    """layer.rst: lorenz_from_flow_fraction"""
    result = layer.lorenz_from_flow_fraction(kh_frac=0.6, phih_frac=0.15)
    assert abs(result - 0.6759312029093838) / 0.6759312029093838 < RTOL

def test_doc_lorenz_2_flow_frac():
    """layer.rst: lorenz_2_flow_frac"""
    result = layer.lorenz_2_flow_frac(lorenz=0.6759312029093838, phih_frac=0.15)
    assert abs(result - 0.6000001346893536) / 0.6000001346893536 < RTOL

def test_doc_lorenz_2_layers_nlayers():
    """layer.rst: lorenz_2_layers with nlayers"""
    result = layer.lorenz_2_layers(lorenz=0.67, nlayers=5, k_avg=10, shuffle=False)
    assert isinstance(result, np.ndarray)
    assert len(result) == 5
    # With shuffle=False, should be sorted descending
    assert all(result[i] >= result[i+1] for i in range(len(result)-1))
    # Average should be close to 10
    assert abs(np.mean(result) - 10) / 10 < 0.01
    expected = np.array([34.9323596, 10.58944038, 3.21009656, 0.9731128, 0.29499066])
    np.testing.assert_allclose(result, expected, rtol=RTOL)

def test_doc_lorenz_2_layers_phi_h_fracs():
    """layer.rst: lorenz_2_layers with phi_h_fracs"""
    result = layer.lorenz_2_layers(lorenz=0.67, k_avg=10, phi_h_fracs=[0.05, 0.5])
    assert isinstance(result, np.ndarray)
    assert len(result) == 3
    expected = np.array([51.72990694, 14.12556056, 0.77938749])
    np.testing.assert_allclose(result, expected, rtol=RTOL)

# =============================================================================
# SimTools Module Documentation Examples (docs/simtools.rst)
# =============================================================================

def test_doc_rel_perm_table_sgof():
    """simtools.rst: rel_perm_table SGOF with LET"""
    df = simtools.rel_perm_table(rows=25, krtable='SGOF', krfamily='LET', kromax=1, krgmax=1, swc=0.2, sorg=0.15, Lo=2.5, Eo=1.25, To=1.75, Lg=1.2, Eg=1.5, Tg=2.0)
    assert 'Sg' in df.columns
    assert 'Krgo' in df.columns
    assert 'Krog' in df.columns
    assert df.shape[0] >= 25

def test_doc_rel_perm_table_swof():
    """simtools.rst: rel_perm_table SWOF with Corey"""
    df = simtools.rel_perm_table(rows=25, krtable='SWOF', kromax=1, krwmax=0.25, swc=0.15, swcr=0.2, sorw=0.15, no=2.5, nw=1.5)
    assert 'Sw' in df.columns
    assert 'Krwo' in df.columns
    assert 'Krow' in df.columns
    assert df.shape[0] == 25

def test_doc_rr_solver():
    """simtools.rst: rr_solver"""
    n_it, yi, xi, V, L = simtools.rr_solver(zi=np.array([0.7, 0.15, 0.1, 0.05]), ki=np.array([50, 5, 0.5, 0.01]))
    assert n_it == 6
    assert abs(V - 0.9440279802330239) / 0.9440279802330239 < RTOL
    assert abs(L - 0.05597201976697608) / 0.05597201976697608 < RTOL
    expected_yi = np.array([0.7406252, 0.1570315, 0.09469948, 0.00764382])
    expected_xi = np.array([0.0148125, 0.0314063, 0.18939896, 0.76438224])
    np.testing.assert_allclose(yi, expected_yi, rtol=RTOL)
    np.testing.assert_allclose(xi, expected_xi, rtol=RTOL)

# =============================================================================
# Library Module Documentation Examples (docs/library.rst)
# =============================================================================

def test_doc_library_prop_pc():
    """library.rst: library.prop for CH4 Pc_psia"""
    result = library.prop(comp='CH4', prop='Pc_psia')
    assert result == 667.029

def test_doc_library_prop_vtran_pr79():
    """library.rst: library.prop for C3 VTran PR79"""
    result = library.prop(comp='C3', prop='VTran')
    assert result == -0.06381

def test_doc_library_prop_vtran_srk():
    """library.rst: library.prop for C3 VTran SRK"""
    result = library.prop(comp='C3', prop='VTran', model='SRK')
    assert result == 0.09075

def test_doc_library_components():
    """library.rst: library.components is a list with CH4"""
    assert isinstance(library.components, list)
    assert 'CH4' in library.components

def test_doc_library_property_list():
    """library.rst: library.property_list"""
    assert isinstance(library.property_list, list)
    assert 'MW' in library.property_list
    assert 'Tc_R' in library.property_list
    assert library.property_list == ['Name', 'MW', 'Tc_R', 'Pc_psia', 'Zc', 'Pchor',
                                     'Vc_cuft_per_lbmol', 'Acentric', 'VTran', 'Tb_F', 'SpGr']

def test_doc_library_models():
    """library.rst: library.models"""
    assert library.models == ['PR79', 'PR77', 'SRK', 'RK']


# =============================================================================
# Nodal Module Documentation Examples (docs/nodal.rst)
# =============================================================================

def test_doc_oil_rate_radial_with_pvt():
    """oil.rst: oil_rate_radial using OilPVT object"""
    opvt = oil.OilPVT(api=35, sg_sp=0.65, pb=2500, rsb=500)
    result = oil.oil_rate_radial(k=20, h=20, pr=3000, pwf=2000, r_w=0.3, r_ext=1500, oil_pvt=opvt, degf=180)
    assert abs(result - 420.49733120045767) / 420.49733120045767 < RTOL

def test_doc_oil_rate_radial_with_vis_tuned_pvt():
    """oil.rst: oil_rate_radial using viscosity-tuned OilPVT"""
    opvt = oil.OilPVT(api=35, sg_sp=0.65, pb=2500, rsb=500, degf=180, uo_target=1.0, p_uo=2500)
    result = oil.oil_rate_radial(k=20, h=20, pr=3000, pwf=2000, r_w=0.3, r_ext=1500, oil_pvt=opvt, degf=180)
    assert abs(result - 268.9284434885802) / 268.9284434885802 < RTOL

def test_doc_oil_rate_linear_with_pvt():
    """oil.rst: oil_rate_linear using OilPVT object"""
    opvt = oil.OilPVT(api=35, sg_sp=0.65, pb=2500, rsb=500)
    result = oil.oil_rate_linear(k=0.1, area=15000, pr=3000, pwf=500, length=500, oil_pvt=opvt, degf=180)
    assert abs(result - 7.298542998867421) / 7.298542998867421 < RTOL

def test_doc_oilpvt_auto_harmonize_pb_only():
    """oil.rst: OilPVT auto-harmonization with pb only"""
    opvt = oil.OilPVT(api=35, sg_sp=0.75, pb=3000, degf=200)
    assert abs(opvt.rsb - 701.1669681383416) / 701.1669681383416 < RTOL
    assert abs(opvt.rs(2000, 200) - 479.77327451045835) / 479.77327451045835 < RTOL

def test_doc_oilpvt_auto_harmonize_both():
    """oil.rst: OilPVT auto-harmonization with pb and rsb"""
    opvt = oil.OilPVT(api=35, sg_sp=0.75, pb=3000, rsb=500, degf=200)
    assert abs(opvt.rsb_frac - 0.7130969275743666) / 0.7130969275743666 < RTOL

def test_doc_oilpvt_auto_harmonize_with_vis():
    """oil.rst: OilPVT auto-harmonization with viscosity target"""
    opvt = oil.OilPVT(api=35, sg_sp=0.75, pb=3000, rsb=500, degf=200, uo_target=1.0, p_uo=3000)
    assert abs(opvt.vis_frac - 1.767544694464309) / 1.767544694464309 < RTOL

def test_doc_gas_rate_radial_with_pvt():
    """gas.rst: gas_rate_radial using GasPVT object"""
    gpvt = gas.GasPVT(sg=0.75, co2=0.05)
    result = gas.gas_rate_radial(k=5, h=50, pr=2000, pwf=750, r_w=0.3, r_ext=1500, degf=180, gas_pvt=gpvt, S=5, D=0.01)
    assert abs(result - 2073.009199664824) / 2073.009199664824 < RTOL

def test_doc_gas_rate_linear_with_pvt():
    """gas.rst: gas_rate_linear using GasPVT object"""
    gpvt = gas.GasPVT(sg=0.8)
    result = gas.gas_rate_linear(k=0.1, area=50, length=200, pr=2000, pwf=250, degf=180, gas_pvt=gpvt)
    assert abs(result - 1.3057674900081304) / 1.3057674900081304 < RTOL

# =============================================================================
# Gas Hydrate Documentation Examples (docs/gas.rst)
# =============================================================================

def test_doc_gas_hydrate_basic():
    """gas.rst: gas_hydrate basic Towler example (default)"""
    r = gas.gas_hydrate(p=1000, degf=60, sg=0.65)
    assert abs(r.hft - 62.918902535978695) / 62.918902535978695 < RTOL
    assert abs(r.hfp - 814.0829443359373) / 814.0829443359373 < RTOL
    assert abs(r.subcooling - 2.9189025359786953) / 2.9189025359786953 < RTOL
    assert r.in_hydrate_window is True

def test_doc_gas_hydrate_motiee():
    """gas.rst: gas_hydrate with Motiee method"""
    r = gas.gas_hydrate(p=1000, degf=60, sg=0.65, hydmethod='MOTIEE')
    assert abs(r.hft - 60.151725150000026) / 60.151725150000026 < RTOL

def test_doc_gas_hydrate_meg_inhibitor():
    """gas.rst: gas_hydrate with MEG 25wt%"""
    r = gas.gas_hydrate(p=2000, degf=50, sg=0.7, hydmethod='MOTIEE', inhibitor_type='MEG', inhibitor_wt_pct=25)
    assert abs(r.inhibited_hft - 57.11794760529469) / 57.11794760529469 < RTOL
    assert abs(r.inhibitor_depression - 13.99363534001407) / 13.99363534001407 < RTOL
    assert abs(r.required_inhibitor_wt_pct - 33.6568143160645) / 33.6568143160645 < RTOL

def test_doc_gas_hydrate_metric():
    """gas.rst: gas_hydrate with metric units"""
    r = gas.gas_hydrate(p=100, degf=20, sg=0.7, metric=True)
    assert abs(r.hft - 21.017623569244456) / 21.017623569244456 < RTOL
    assert abs(r.hfp - 87.78593833339396) / 87.78593833339396 < RTOL

def test_doc_gas_hydrate_meoh_capped():
    """gas.rst: gas_hydrate with MEOH inhibitor capping and injection rate"""
    r = gas.gas_hydrate(p=2000, degf=40, sg=0.7, hydmethod='MOTIEE', inhibitor_type='MEOH',
                         p_res=4000, degf_res=250)
    assert r.inhibitor_underdosed is False
    assert abs(r.required_inhibitor_wt_pct - 29.197810323745266) / 29.197810323745266 < RTOL
    assert r.max_inhibitor_wt_pct == 43.3
    assert abs(r.water_condensed - 1.6332263666472937) / 1.6332263666472937 < RTOL
    assert abs(r.inhibitor_mass_rate - 235.86642146637018) / 235.86642146637018 < RTOL
    assert abs(r.inhibitor_vol_rate - 35.73075931122035) / 35.73075931122035 < RTOL
    r = gas.gas_hydrate(p=2000, degf=0, sg=0.7, hydmethod='MOTIEE', inhibitor_type='MEOH',
                        p_res=4000, degf_res=250)
    assert (r.inhibitor_underdosed, r.required_inhibitor_wt_pct) == (True, 43.3)

def test_doc_gas_hydrate_composition():
    """gas.rst: gas_hydrate with CO2 composition and reservoir P,T"""
    r = gas.gas_hydrate(p=1000, degf=50, sg=0.65, hydmethod='MOTIEE', inhibitor_type='MEG', co2=0.05,
                         p_res=3000, degf_res=200)
    assert abs(r.water_vaporized_res - 0.9082325561391081) / 0.9082325561391081 < RTOL
    assert abs(r.water_condensed - 0.8773620144888628) / 0.8773620144888628 < RTOL
    assert abs(r.required_inhibitor_wt_pct - 19.445109531719257) / 19.445109531719257 < RTOL
    assert r.inhibitor_underdosed is False

def test_doc_gas_hydrate_reservoir_pt():
    """gas.rst: gas_hydrate with reservoir P,T for water balance"""
    r = gas.gas_hydrate(p=500, degf=40, sg=0.7, hydmethod='MOTIEE', inhibitor_type='MEG',
                         p_res=4000, degf_res=250)
    assert abs(r.water_vaporized_res - 1.651022101177945) / 1.651022101177945 < RTOL
    assert abs(r.inhibitor_mass_rate - 207.95747131785018) / 207.95747131785018 < RTOL
    assert r.inhibitor_underdosed is False

# =============================================================================
# Gas/Oil Module GasPVT/OilPVT Documentation Examples (docs/gas.rst, docs/oil.rst)
# =============================================================================

def test_doc_gas_pvt_z():
    """gas.rst: GasPVT z-factor"""
    gpvt = gas.GasPVT(sg=0.65, co2=0.1)
    result = gpvt.z(2000, 180)
    assert abs(result - 0.9026719828498643) / 0.9026719828498643 < RTOL

def test_doc_gas_pvt_viscosity():
    """gas.rst: GasPVT viscosity"""
    gpvt = gas.GasPVT(sg=0.65, co2=0.1)
    result = gpvt.viscosity(2000, 180)
    assert abs(result - 0.016661668850740583) / 0.016661668850740583 < RTOL

def test_doc_gas_pvt_density():
    """gas.rst: GasPVT density"""
    gpvt = gas.GasPVT(sg=0.65, co2=0.1)
    result = gpvt.density(2000, 180)
    assert abs(result - 6.077743278791424) / 6.077743278791424 < RTOL

def test_doc_gas_pvt_bg():
    """gas.rst: GasPVT bg"""
    gpvt = gas.GasPVT(sg=0.65, co2=0.1)
    result = gpvt.bg(2000, 180)
    assert abs(result - 0.008164459661048012) / 0.008164459661048012 < RTOL

def test_doc_gas_pvt_metric_z():
    """gas.rst: GasPVT metric z-factor"""
    gpvt_m = gas.GasPVT(sg=0.65, co2=0.1, metric=True)
    result = gpvt_m.z(137.9, 82.2)
    assert abs(result - 0.9026433033953588) / 0.9026433033953588 < RTOL

def test_doc_gas_pvt_metric_density():
    """gas.rst: GasPVT metric density"""
    gpvt_m = gas.GasPVT(sg=0.65, co2=0.1, metric=True)
    result = gpvt_m.density(137.9, 82.2)
    assert abs(result - 97.36871728783241) / 97.36871728783241 < RTOL

def test_doc_gas_hvf_beta_fk():
    """gas.rst: gas_hvf_beta default FK, 100 md"""
    assert abs(gas.gas_hvf_beta(100.0) - 86071589.04028143) / 86071589.04028143 < 1e-6

def test_doc_gas_hvf_beta_jones():
    """gas.rst: gas_hvf_beta Jones 1987"""
    assert abs(gas.gas_hvf_beta(100.0, method='JONES') - 48851186.4355433) / 48851186.4355433 < 1e-6

def test_doc_gas_hvf_beta_tck():
    """gas.rst: gas_hvf_beta Tek-Coats-Katz 1962"""
    assert abs(gas.gas_hvf_beta(100.0, method='TCK', phi=0.25) - 49193495.50499537) / 49193495.50499537 < 1e-6

def test_doc_gas_hvf_beta_metric():
    """gas.rst: gas_hvf_beta metric (1/m)"""
    assert abs(gas.gas_hvf_beta(100.0, metric=True) - 282387103.1505296) / 282387103.1505296 < 1e-4

def test_doc_gas_non_darcy_skin_basic():
    """gas.rst: gas_non_darcy_skin default FK example"""
    r = gas.gas_non_darcy_skin(qg=10000, k=100, h_perf=100, rw=0.33, mug=0.025, sg=0.7)
    assert round(r['beta'], 0) == 86071589.0
    assert round(r['D'] * 1e5, 4) == 1.6227
    assert round(r['S_hvf'], 4) == 0.1623

def test_doc_gas_non_darcy_skin_damaged_tck():
    """gas.rst: gas_non_darcy_skin damaged-zone TCK example"""
    r = gas.gas_non_darcy_skin(qg=10000, k=100, h_perf=100, rw=0.33,
                                mug=0.025, sg=0.7, krg=0.7,
                                beta_method='TCK', phi=0.22)
    assert round(r['S_hvf'], 4) == 0.1594

def test_doc_gas_non_darcy_skin_metric():
    """gas.rst: gas_non_darcy_skin metric example (same well as field)"""
    r = gas.gas_non_darcy_skin(qg=283168.5, k=100, h_perf=30.48, rw=0.1006,
                                mug=0.025, sg=0.7, metric=True)
    assert round(r['S_hvf'], 4) == 0.1622

def test_doc_gas_partial_penetration_skin_field():
    """gas.rst: gas_partial_penetration_skin field-unit example"""
    sp = gas.gas_partial_penetration_skin(htot=164.04, htop=32.81, hbot=147.64,
                                          rw=0.3543, kh_kv=8.0)
    assert abs(sp - 2.155398050852645) < 1e-6

def test_doc_gas_partial_penetration_skin_metric():
    """gas.rst: gas_partial_penetration_skin metric-unit equivalent"""
    sp = gas.gas_partial_penetration_skin(htot=50.0, htop=10.0, hbot=45.0,
                                          rw=0.108, kh_kv=8.0)
    assert abs(sp - 2.155481748242132) < 1e-6

def test_doc_gas_partial_penetration_skin_full():
    """gas.rst: gas_partial_penetration_skin fully perforated => ~0"""
    sp = gas.gas_partial_penetration_skin(htot=100, htop=0, hbot=100, rw=0.33)
    assert abs(sp) < 1e-9

def test_doc_gaspvt_non_darcy_skin():
    """gas.rst: GasPVT.non_darcy_skin convenience method"""
    gpvt = gas.GasPVT(sg=0.70)
    r = gpvt.non_darcy_skin(qg=10000, p=3000, degf=200,
                            k=100, h_perf=100, rw=0.33, krg=0.7)
    assert round(r['S_hvf'], 4) == 0.3046

def test_doc_gaspvt_partial_penetration_skin():
    """gas.rst: GasPVT.partial_penetration_skin convenience method"""
    gpvt = gas.GasPVT(sg=0.70)
    sp = gpvt.partial_penetration_skin(htot=50, htop=10, hbot=45,
                                       rw=0.108, kh_kv=8)
    assert round(sp, 4) == 2.1555

def test_doc_nodal_gas_pvt_z():
    """nodal.rst: GasPVT z-factor"""
    gpvt = gas.GasPVT(sg=0.65, co2=0.1)
    result = gpvt.z(2000, 180)
    assert abs(result - 0.9026719828498643) / 0.9026719828498643 < RTOL

def test_doc_nodal_gas_pvt_viscosity():
    """nodal.rst: GasPVT viscosity"""
    gpvt = gas.GasPVT(sg=0.65, co2=0.1)
    result = gpvt.viscosity(2000, 180)
    assert abs(result - 0.016661668850740583) / 0.016661668850740583 < RTOL

def test_doc_nodal_gas_pvt_density():
    """nodal.rst: GasPVT density"""
    gpvt = gas.GasPVT(sg=0.65, co2=0.1)
    result = gpvt.density(2000, 180)
    assert abs(result - 6.077743278791424) / 6.077743278791424 < RTOL

def test_doc_nodal_gas_pvt_bg():
    """nodal.rst: GasPVT bg"""
    gpvt = gas.GasPVT(sg=0.65, co2=0.1)
    result = gpvt.bg(2000, 180)
    assert abs(result - 0.008164459661048012) / 0.008164459661048012 < RTOL

def test_doc_nodal_oil_pvt_rs():
    """nodal.rst: OilPVT rs"""
    opvt = oil.OilPVT(api=35, sg_sp=0.65, pb=2500, rsb=500)
    result = opvt.rs(2000, 180)
    assert abs(result - 403.58333168879415) / 403.58333168879415 < RTOL

def test_doc_nodal_oil_pvt_bo():
    """nodal.rst: OilPVT bo"""
    opvt = oil.OilPVT(api=35, sg_sp=0.65, pb=2500, rsb=500)
    result = opvt.bo(2000, 180)
    assert abs(result - 1.22370082673546) / 1.22370082673546 < RTOL

def test_doc_nodal_oil_pvt_density():
    """nodal.rst: OilPVT density"""
    opvt = oil.OilPVT(api=35, sg_sp=0.65, pb=2500, rsb=500)
    result = opvt.density(2000, 180)
    assert abs(result - 46.23700811760461) / 46.23700811760461 < RTOL

def test_doc_nodal_oil_pvt_viscosity():
    """nodal.rst: OilPVT viscosity"""
    opvt = oil.OilPVT(api=35, sg_sp=0.65, pb=2500, rsb=500)
    result = opvt.viscosity(2000, 180)
    assert abs(result - 0.7187504436478858) / 0.7187504436478858 < RTOL

def test_doc_nodal_gas_pvt_metric_z():
    """nodal.rst: GasPVT metric z-factor"""
    gpvt_m = gas.GasPVT(sg=0.65, co2=0.1, metric=True)
    result = gpvt_m.z(137.9, 82.2)
    assert abs(result - 0.9026433033953588) / 0.9026433033953588 < RTOL

def test_doc_nodal_gas_pvt_metric_density():
    """nodal.rst: GasPVT metric density"""
    gpvt_m = gas.GasPVT(sg=0.65, co2=0.1, metric=True)
    result = gpvt_m.density(137.9, 82.2)
    assert abs(result - 97.36871728783241) / 97.36871728783241 < RTOL

def test_doc_nodal_oil_pvt_metric_rs():
    """nodal.rst: OilPVT metric rs"""
    opvt_m = oil.OilPVT(api=35, sg_sp=0.65, pb=172.4, rsb=89, metric=True)
    result = opvt_m.rs(137.9, 82.2)
    assert abs(result - 71.82727018664512) / 71.82727018664512 < RTOL

def test_doc_nodal_oil_pvt_metric_density():
    """nodal.rst: OilPVT metric density"""
    opvt_m = oil.OilPVT(api=35, sg_sp=0.65, pb=172.4, rsb=89, metric=True)
    result = opvt_m.density(137.9, 82.2)
    assert abs(result - 740.7086089268661) / 740.7086089268661 < RTOL

def test_doc_nodal_completion_basic():
    """nodal.rst: Completion with no casing"""
    c = nodal.Completion(tid=2.441, length=10000, tht=100, bht=200)
    assert c.has_casing_section == False

def test_doc_nodal_completion_casing():
    """nodal.rst: Completion with casing section"""
    c2 = nodal.Completion(tid=2.441, length=9000, tht=100, bht=200, cid=6.184, mpd=10000)
    assert c2.has_casing_section == True
    assert c2.casing_length == 1000

def test_doc_nodal_reservoir():
    """nodal.rst: Reservoir constructor"""
    r = nodal.Reservoir(pr=3000, degf=200, k=10, h=50, re=1500, rw=0.35, S=2, D=0.001)
    assert r.pr == 3000

def test_doc_nodal_fbhp_gas():
    """nodal.rst: fbhp gas well HB"""
    c = nodal.Completion(tid=2.441, length=10000, tht=100, bht=200)
    result = nodal.fbhp(thp=500, completion=c, vlpmethod='HB', well_type='gas',
                        qg_mscfd=5000, gsg=0.65, cgr=10, qw_bwpd=10, api=45, oil_vis=1.0)
    assert abs(result - 965.3414462159694) / 965.3414462159694 < RTOL

def test_doc_nodal_fbhp_gas_wg():
    """nodal.rst: fbhp gas well WG"""
    c = nodal.Completion(tid=2.441, length=10000, tht=100, bht=200)
    result = nodal.fbhp(thp=500, completion=c, vlpmethod='WG', well_type='gas',
                        qg_mscfd=5000, gsg=0.65, cgr=10, qw_bwpd=10, api=45, oil_vis=1.0)
    assert abs(result - 1120.5652575284198) / 1120.5652575284198 < RTOL

def test_doc_nodal_fbhp_gas_gray():
    """nodal.rst: fbhp gas well GRAY"""
    c = nodal.Completion(tid=2.441, length=10000, tht=100, bht=200)
    result = nodal.fbhp(thp=500, completion=c, vlpmethod='GRAY', well_type='gas',
                        qg_mscfd=5000, gsg=0.65, cgr=10, qw_bwpd=10, api=45, oil_vis=1.0)
    assert abs(result - 1075.776466424163) / 1075.776466424163 < RTOL

def test_doc_nodal_fbhp_gas_bb():
    """nodal.rst: fbhp gas well BB"""
    c = nodal.Completion(tid=2.441, length=10000, tht=100, bht=200)
    result = nodal.fbhp(thp=500, completion=c, vlpmethod='BB', well_type='gas',
                        qg_mscfd=5000, gsg=0.65, cgr=10, qw_bwpd=10, api=45, oil_vis=1.0)
    assert abs(result - 1224.752495937629) / 1224.752495937629 < RTOL

def test_doc_nodal_fbhp_oil():
    """nodal.rst: fbhp oil well HB"""
    c = nodal.Completion(tid=2.441, length=8000, tht=100, bht=180)
    result = nodal.fbhp(thp=200, completion=c, vlpmethod='HB', well_type='oil',
                        qt_stbpd=2000, gor=800, wc=0.3, gsg=0.65,
                        pb=2500, rsb=500, sgsp=0.65, api=35)
    assert abs(result - 1971.2200036957206) / 1971.2200036957206 < RTOL

def test_doc_nodal_fbhp_oil_pvt():
    """nodal.rst: fbhp oil well with OilPVT"""
    c = nodal.Completion(tid=2.441, length=8000, tht=100, bht=180)
    opvt = oil.OilPVT(api=35, sg_sp=0.65, pb=2500, rsb=500)
    result = nodal.fbhp(thp=200, completion=c, vlpmethod='HB', well_type='oil',
                        oil_pvt=opvt, qt_stbpd=2000, gor=800, wc=0.3, gsg=0.65)
    assert abs(result - 1972.2422954725614) / 1972.2422954725614 < RTOL

def test_doc_nodal_outflow_curve():
    """nodal.rst: outflow_curve gas"""
    c = nodal.Completion(tid=2.441, length=10000, tht=100, bht=200)
    result = nodal.outflow_curve(thp=500, completion=c, vlpmethod='HB',
                                  well_type='gas', rates=[2000, 5000, 10000, 15000, 20000], gsg=0.65)
    assert result['rates'] == [2000, 5000, 10000, 15000, 20000]
    expected_bhp = [681.7, 935.6, 1514.3, 2142.2, 2784.1]
    for actual, expected in zip(result['bhp'], expected_bhp):
        assert abs(round(actual, 1) - expected) < 0.2, f"BHP mismatch: {round(actual, 1)} vs {expected}"

def test_doc_nodal_ipr_curve():
    """nodal.rst: ipr_curve gas"""
    r = nodal.Reservoir(pr=3000, degf=200, k=10, h=50, re=1500, rw=0.35, S=2, D=0.001)
    ipr = nodal.ipr_curve(r, well_type='gas', gsg=0.65, n_points=5)
    expected_pwf = [14.7, 761.0, 1507.4, 2253.7, 3000.0]
    for actual, expected in zip(ipr['pwf'], expected_pwf):
        assert abs(round(actual, 1) - expected) < 0.2
    expected_rate = [13458.9, 12814.7, 10863.4, 7292.7, 0.0]
    for actual, expected in zip(ipr['rate'], expected_rate):
        assert abs(round(actual, 1) - expected) < 0.2

def test_doc_nodal_fbhp_profile_decomposition():
    """nodal.rst: fbhp return_profile decomposition and friction_mult"""
    c = nodal.Completion(tid=2.441, length=8000, tht=100, bht=180)
    kw = dict(thp=200, completion=c, vlpmethod='BB', well_type='oil', qt_stbpd=2000,
              gor=800, wc=0.3, pb=2500, rsb=500, api=35)
    p = nodal.fbhp(return_profile=True, **kw)
    assert round(p['bhp'], 1) == 2174.6
    assert (round(p['dp_gravity'].sum(), 1), round(p['dp_friction'].sum(), 1),
            round(p['dp_acceleration'].sum(), 2)) == (1666.1, 306.7, 1.77)
    assert sorted(set(p['regime'])) == ['distributed', 'intermittent']
    assert round(nodal.fbhp(friction_mult=1.2, **kw), 1) == 2259.9

def test_doc_nodal_vlp_calibrate():
    """nodal.rst: vlp_calibrate both and friction-only"""
    c = nodal.Completion(tid=2.992, length=8500, tht=110, bht=205)
    tests = [dict(thp=250, qt_stbpd=800, bhp=2731), dict(thp=250, qt_stbpd=1600, bhp=2751),
             dict(thp=300, qt_stbpd=2400, bhp=2916), dict(thp=300, qt_stbpd=3200, bhp=3005)]
    common = dict(gor=450, wc=0.4, pb=2600, rsb=450, api=34)
    r = nodal.vlp_calibrate(tests, c, vlpmethod='BB', well_type='oil', fit='both', common=common)
    assert (round(r['gravity_mult'], 3), round(r['friction_mult'], 3)) == (0.97, 1.183)
    assert (round(r['rms'], 2), round(r['loo_rms'], 2), round(r['correlation'], 2),
            r['identifiable']) == (0.15, 0.31, -0.83, True)
    r1 = nodal.vlp_calibrate(tests, c, vlpmethod='BB', well_type='oil', fit='friction',
                             common=common)
    assert (round(r1['friction_mult'], 3), round(r1['rms'], 1),
            round(r1['loo_rms'], 1)) == (0.566, 53.8, 57.8)

def test_doc_nodal_operating_point_gas():
    """nodal.rst: operating_point gas"""
    c = nodal.Completion(tid=2.441, length=10000, tht=100, bht=200)
    r = nodal.Reservoir(pr=3000, degf=200, k=10, h=50, re=1500, rw=0.35, S=2, D=0.001)
    result = nodal.operating_point(thp=500, completion=c, reservoir=r,
                                    vlpmethod='HB', well_type='gas', gsg=0.65)
    assert abs(round(result['rate'], 1) - 10575.8) < 0.2
    assert abs(round(result['bhp'], 1) - 1585.4) < 0.2

def test_doc_nodal_operating_point_oil():
    """nodal.rst: operating_point oil"""
    c = nodal.Completion(tid=2.441, length=8000, tht=100, bht=180)
    r = nodal.Reservoir(pr=3000, degf=180, k=50, h=30, re=1000, rw=0.35)
    opvt = oil.OilPVT(api=35, sg_sp=0.65, pb=2500, rsb=500)
    result = nodal.operating_point(thp=200, completion=c, reservoir=r,
                                    vlpmethod='HB', well_type='oil',
                                    oil_pvt=opvt, gor=800, wc=0.3, gsg=0.65)
    assert abs(round(result['rate'], 1) - 2294.6) < 1.0
    assert abs(round(result['bhp'], 1) - 2068.8) < 1.0

def test_doc_nodal_operating_point_injectors():
    """nodal.rst: operating_point gas injector and water injector"""
    c = nodal.Completion(tid=2.992, length=8000, tht=90, bht=200)
    r = nodal.Reservoir(pr=4000, degf=200, k=0.5, h=50, re=1500, rw=0.35)
    result = nodal.operating_point(thp=5000, completion=c, reservoir=r, vlpmethod='BB',
                                   well_type='gas', injection=True)
    assert abs(result['rate'] - 2456.5) < 0.1
    assert abs(result['bhp'] - 5861.7) < 0.1
    r = nodal.Reservoir(pr=4000, degf=200, k=30, h=50, re=1500, rw=0.35)
    result = nodal.operating_point(thp=1000, completion=c, reservoir=r, vlpmethod='BB',
                                   well_type='oil', wc=1, wsg=1.03, uo=0.4, bo=1.02,
                                   injection=True)
    assert abs(result['rate'] - 1864.2) < 0.1
    assert abs(result['bhp'] - 4545.2) < 0.1



def test_doc_nodal_wellsegment_vertical():
    """nodal.rst: WellSegment vertical tvd"""
    seg = nodal.WellSegment(md=10000, id=2.441, deviation=0)
    assert round(seg.tvd, 1) == 10000.0

def test_doc_nodal_wellsegment_deviated():
    """nodal.rst: WellSegment 45-degree tvd"""
    seg = nodal.WellSegment(md=10000, id=2.441, deviation=45)
    assert round(seg.tvd, 1) == 7071.1

def test_doc_nodal_completion_segments():
    """nodal.rst: Completion with segments and total_md/total_tvd"""
    segs = [nodal.WellSegment(md=5000, id=2.441, deviation=0),
            nodal.WellSegment(md=3000, id=2.441, deviation=45),
            nodal.WellSegment(md=2000, id=2.441, deviation=60)]
    c3 = nodal.Completion(segments=segs, tht=100, bht=250)
    assert c3.total_md == 10000
    assert round(c3.total_tvd, 1) == 8121.3

def test_doc_nodal_geometry_at_md_deviated():
    """nodal.rst: geometry_at_md on multi-segment deviated well"""
    segs = [nodal.WellSegment(md=5000, id=2.441, deviation=0),
            nodal.WellSegment(md=3000, id=2.441, deviation=45),
            nodal.WellSegment(md=2000, id=4.0, deviation=60)]
    c = nodal.Completion(segments=segs, tht=100, bht=250)
    g = c.geometry_at_md(6500)
    assert round(g['tvd'], 1) == 6060.7
    assert g['id'] == 2.441
    assert g['deviation'] == 45

def test_doc_nodal_geometry_at_md_casing():
    """nodal.rst: geometry_at_md on legacy completion with casing"""
    c2 = nodal.Completion(tid=2.441, length=9000, tht=100, bht=200, cid=6.184, mpd=10000)
    g2 = c2.geometry_at_md(9500)
    assert g2['id'] == 6.184
    assert g2['tvd'] == 9500.0

def test_doc_nodal_profile_deviated():
    """nodal.rst: profile on multi-segment deviated well"""
    segs = [nodal.WellSegment(md=5000, id=2.441, deviation=0),
            nodal.WellSegment(md=3000, id=2.441, deviation=45),
            nodal.WellSegment(md=2000, id=4.0, deviation=60)]
    c = nodal.Completion(segments=segs, tht=100, bht=250)
    df = c.profile()
    assert len(df) == 6
    assert list(df.columns) == ['MD', 'TVD', 'Deviation', 'ID', 'Roughness']

def test_doc_nodal_profile_casing():
    """nodal.rst: profile on legacy completion with casing"""
    c2 = nodal.Completion(tid=2.441, length=9000, tht=100, bht=200, cid=6.184, mpd=10000)
    df2 = c2.profile()
    assert len(df2) == 4
    assert df2['ID'].iloc[1] == 2.441
    assert df2['ID'].iloc[2] == 6.184

def test_doc_nodal_fbhp_deviated():
    """nodal.rst: fbhp deviated well using WellSegment"""
    segs = [nodal.WellSegment(md=5000, id=2.441, deviation=0),
            nodal.WellSegment(md=5000, id=2.441, deviation=45)]
    c_dev = nodal.Completion(segments=segs, tht=100, bht=200)
    result = nodal.fbhp(thp=500, completion=c_dev, vlpmethod='HB', well_type='gas',
                        qg_mscfd=5000, gsg=0.65, cgr=10, qw_bwpd=10, api=45, oil_vis=1.0)
    assert abs(result - 916.1351290364438) < 0.01


# =============================================================================
# DCA Module Documentation Examples (docs/dca.rst)
# =============================================================================

import pyrestoolbox.dca as dca

def test_doc_dca_arps_rate_exp():
    """dca.rst: arps_rate exponential"""
    result = dca.arps_rate(qi=1000, di=0.1, b=0, t=10)
    assert abs(result - 367.87944117144235) / 367.87944117144235 < RTOL

def test_doc_dca_arps_rate_hyp():
    """dca.rst: arps_rate hyperbolic"""
    result = dca.arps_rate(qi=1000, di=0.1, b=0.5, t=10)
    assert abs(result - 444.44444444444446) / 444.44444444444446 < RTOL

def test_doc_dca_arps_rate_har():
    """dca.rst: arps_rate harmonic"""
    result = dca.arps_rate(qi=1000, di=0.1, b=1.0, t=10)
    assert abs(result - 500.0) / 500.0 < RTOL

def test_doc_dca_arps_rate_array():
    """dca.rst: arps_rate array input"""
    result = dca.arps_rate(qi=1000, di=0.1, b=0, t=[0, 5, 10])
    expected = np.array([1000., 606.53065971, 367.87944117])
    np.testing.assert_allclose(result, expected, rtol=RTOL)

def test_doc_dca_arps_cum_exp():
    """dca.rst: arps_cum exponential"""
    result = dca.arps_cum(qi=1000, di=0.1, b=0, t=10)
    assert abs(result - 6321.205588285577) / 6321.205588285577 < RTOL

def test_doc_dca_arps_cum_har():
    """dca.rst: arps_cum harmonic"""
    result = dca.arps_cum(qi=1000, di=0.1, b=1.0, t=10)
    assert abs(result - 6931.471805599453) / 6931.471805599453 < RTOL

def test_doc_dca_arps_rate_super_hyp():
    """dca.rst: arps_rate super-hyperbolic (b > 1)"""
    result = dca.arps_rate(qi=1000, di=0.005, b=2.0, t=100)
    assert abs(result - 707.1067811865474) / 707.1067811865474 < RTOL

def test_doc_dca_mh_rate_hyperbolic_segment():
    """dca.rst: mh_rate before the switch (default b=2)"""
    result = dca.mh_rate(qi=1000, di=0.005, t=100, dterm=0.0005)
    assert abs(result - 707.1067811865474) / 707.1067811865474 < RTOL

def test_doc_dca_mh_rate_exponential_segment():
    """dca.rst: mh_rate after the switch"""
    result = dca.mh_rate(qi=1000, di=0.005, t=2000, dterm=0.0005)
    assert abs(result - 182.44754964045953) / 182.44754964045953 < RTOL

def test_doc_dca_mh_rate_array():
    """dca.rst: mh_rate array input"""
    result = dca.mh_rate(qi=1000, di=0.005, t=[100, 900, 2000], dterm=0.0005)
    expected = np.array([707.10678119, 316.22776602, 182.44754964])
    np.testing.assert_allclose(result, expected, rtol=RTOL)

def test_doc_dca_mh_cum():
    """dca.rst: mh_cum"""
    result = dca.mh_cum(qi=1000, di=0.005, t=2000, dterm=0.0005)
    assert abs(result - 700015.9647864327) / 700015.9647864327 < RTOL

def test_doc_dca_mh_eur():
    """dca.rst: mh_eur"""
    result = dca.mh_eur(qi=1000, di=0.005, q_min=5.0, dterm=0.0005)
    assert abs(result - 1054911.0640673516) / 1054911.0640673516 < RTOL

def test_doc_dca_fit_decline_mh():
    """dca.rst: fit_decline modified hyperbolic"""
    t = np.arange(15, 2900, 30.0)
    q = dca.mh_rate(1200, 0.008, t, b=1.6, dterm=0.0006)
    result = dca.fit_decline(t, q, method='mh')
    assert result.method == 'mh'
    assert abs(result.qi - 1200.0) / 1200.0 < 0.01
    assert abs(result.di - 0.008) / 0.008 < 0.01
    assert abs(result.b - 1.6) / 1.6 < 0.01
    assert abs(result.dterm - 0.0006) / 0.0006 < 0.01
    assert result.r_squared > 0.9999

def test_doc_dca_hyp2_rate_first_segment():
    """dca.rst: hyp2_rate before the transition (defaults b1=2, b2=0.5)"""
    result = dca.hyp2_rate(qi=1000, di=0.005, t=100, telf=730)
    assert abs(result - 707.1067811865474) / 707.1067811865474 < RTOL

def test_doc_dca_hyp2_rate_second_segment():
    """dca.rst: hyp2_rate after the transition"""
    result = dca.hyp2_rate(qi=1000, di=0.005, t=2000, telf=730)
    assert abs(result - 181.59828808766977) / 181.59828808766977 < RTOL

def test_doc_dca_hyp2_rate_array():
    """dca.rst: hyp2_rate array input"""
    result = dca.hyp2_rate(qi=1000, di=0.005, t=[100, 730, 2000], telf=730)
    expected = np.array([707.10678119, 347.10506725, 181.59828809])
    np.testing.assert_allclose(result, expected, rtol=RTOL)

def test_doc_dca_hyp2_cum():
    """dca.rst: hyp2_cum"""
    result = dca.hyp2_cum(qi=1000, di=0.005, t=2000, telf=730)
    assert abs(result - 695047.0925841478) / 695047.0925841478 < RTOL

def test_doc_dca_hyp2_eur():
    """dca.rst: hyp2_eur"""
    result = dca.hyp2_eur(qi=1000, di=0.005, q_min=10.0, telf=730)
    assert abs(result - 1332983.3654469885) / 1332983.3654469885 < RTOL

def test_doc_dca_hyp2_from_eur():
    """dca.rst: hyp2_from_eur telf mode"""
    r = dca.hyp2_from_eur(1.5e6, 1500.0, 100.0, telf=730)
    assert abs(r.di - 0.00520362) / 0.00520362 < 1e-4
    eur_check = dca.hyp2_eur(r.qi, r.di, 100.0, r.telf, r.b, r.b2)
    assert abs(eur_check - 1.5e6) / 1.5e6 < 1e-9

def test_doc_dca_fit_decline_hyp2():
    """dca.rst: fit_decline two-segment hyperbolic"""
    t = np.arange(15, 2900, 30.0)
    q = dca.hyp2_rate(1500.0, 0.0052, t, 730.0, b1=1.8, b2=0.5)
    result = dca.fit_decline(t, q, method='hyp2')
    assert result.method == 'hyp2'
    assert abs(result.qi - 1500.0) / 1500.0 < 0.01
    assert abs(result.di - 0.0052) / 0.0052 < 0.01
    assert abs(result.b - 1.8) / 1.8 < 0.02
    assert abs(result.b2 - 0.5) / 0.5 < 0.02
    assert abs(result.telf - 730.0) / 730.0 < 0.02
    assert result.r_squared > 0.9999

def test_doc_dca_duong_rate_t1():
    """dca.rst: duong_rate at t=1"""
    result = dca.duong_rate(qi=500, a=1.5, m=1.2, t=1.0)
    assert abs(result - 500.0) / 500.0 < RTOL

def test_doc_dca_duong_rate_t10():
    """dca.rst: duong_rate at t=10"""
    result = dca.duong_rate(qi=500, a=1.5, m=1.2, t=10.0)
    assert abs(result - 502.3644755843416) / 502.3644755843416 < RTOL

def test_doc_dca_eur_exp():
    """dca.rst: eur exponential"""
    result = dca.eur(qi=1000, di=0.1, b=0, q_min=10)
    assert abs(result - 9900.0) / 9900.0 < RTOL

def test_doc_dca_eur_hyp():
    """dca.rst: eur hyperbolic"""
    result = dca.eur(qi=1000, di=0.1, b=0.5, q_min=10)
    assert abs(result - 18000.0) / 18000.0 < RTOL

def test_doc_dca_fit_decline():
    """dca.rst: fit_decline exponential"""
    t = np.arange(1, 51, dtype=float)
    q = 1000 * np.exp(-0.05 * t)
    result = dca.fit_decline(t, q, method='exponential')
    assert result.method == 'exponential'
    assert abs(result.qi - 1000.0000000000007) / 1000.0 < RTOL
    assert abs(result.di - 0.05000000000000006) / 0.05 < RTOL
    assert abs(result.r_squared - 1.0) < RTOL

def test_doc_dca_fit_decline_cum():
    """dca.rst: fit_decline_cum exponential"""
    qi, di = 1000.0, 0.05
    t = np.arange(1, 51, dtype=float)
    q = qi * np.exp(-di * t)
    Np = np.array([float(dca.arps_cum(qi, di, 0, ti)) for ti in t])
    result = dca.fit_decline_cum(Np, q, method='exponential')
    assert result.method == 'exponential'
    assert abs(result.qi - 1000.0) / 1000.0 < 0.01
    assert abs(result.di - 0.05) / 0.05 < 0.01
    assert result.r_squared > 0.999

def test_doc_dca_fit_ratio():
    """dca.rst: fit_ratio linear"""
    x = np.arange(1, 51, dtype=float)
    ratio = 0.5 + 0.02 * x
    rr = dca.fit_ratio(x, ratio, method='linear', domain='cum')
    assert rr.method == 'linear'
    assert abs(rr.a - 0.5000000000000001) / 0.5 < RTOL
    assert abs(rr.b - 0.019999999999999993) / 0.02 < RTOL
    assert abs(rr.r_squared - 1.0) < RTOL

def test_doc_dca_ratio_forecast():
    """dca.rst: ratio_forecast"""
    rr = dca.RatioResult(method='linear', a=1.0, b=0.5, domain='cum')
    result = dca.ratio_forecast(rr, 10.0)
    assert abs(result - 6.0) / 6.0 < RTOL

def test_doc_dca_forecast():
    """dca.rst: forecast basic"""
    dr = dca.DeclineResult(method='exponential', qi=1000, di=0.05, b=0)
    fc = dca.forecast(dr, t_end=50, dt=1.0)
    assert abs(fc.eur - 18358.300027522022) / 18358.300027522022 < RTOL

def test_doc_dca_forecast_uptime():
    """dca.rst: forecast with uptime"""
    dr = dca.DeclineResult(method='exponential', qi=1000, di=0.05, b=0)
    fc = dca.forecast(dr, t_end=50, dt=1.0, uptime=0.8)
    assert abs(fc.eur - 14686.640022017618) / 14686.640022017618 < RTOL

def test_doc_dca_forecast_ratio():
    """dca.rst: forecast with ratio"""
    dr = dca.DeclineResult(method='exponential', qi=1000, di=0.05, b=0)
    rr = dca.RatioResult(method='linear', a=0.5, b=0.001, domain='cum')
    fc = dca.forecast(dr, t_end=50, dt=1.0, ratios={'GOR': rr})
    assert fc.secondary is not None
    assert abs(fc.secondary['GOR']['ratio'][0] - 1.4754115099857197) / 1.4754115099857197 < RTOL

def test_doc_dca_fit_decline_windowed():
    """dca.rst: fit_decline windowed example"""
    t = np.arange(1, 101, dtype=float)
    q = 1000 * np.exp(-0.05 * t)
    result = dca.fit_decline(t, q, method='exponential', t_start=20, t_end=60)
    assert abs(result.qi - 367.87944117144156) / 367.87944117144156 < RTOL
    assert abs(result.di - 0.049999999999999975) / 0.05 < RTOL
    assert abs(result.r_squared - 1.0) < RTOL

def test_doc_dca_fit_decline_cum_windowed():
    """dca.rst: fit_decline_cum windowed example"""
    t = np.arange(1, 101, dtype=float)
    q = 1000 * np.exp(-0.05 * t)
    Np = np.array([float(dca.arps_cum(1000, 0.05, 0, ti)) for ti in t])
    result = dca.fit_decline_cum(Np, q, method='exponential', Np_start=5000, Np_end=15000)
    assert abs(result.qi - 740.8182206817182) / 740.8182206817182 < RTOL
    assert abs(result.di - 0.05000000000000003) / 0.05 < RTOL
    assert abs(result.r_squared - 1.0) < RTOL


# =============================================================================
# Material Balance Module Documentation Examples (docs/matbal.rst)
# =============================================================================

import pyrestoolbox.matbal as matbal

def test_doc_matbal_gas():
    """matbal.rst: gas_matbal"""
    r = matbal.gas_matbal(
        p=[3000, 2700, 2400, 2100, 1800],
        Gp=[0, 5, 12, 22, 35],
        degf=200, sg=0.65
    )
    assert abs(r.ogip - 87.60264634235111) / 87.60264634235111 < RTOL
    assert abs(r.z_initial - 0.9163202021564056) / 0.9163202021564056 < RTOL
    assert abs(r.r_squared - 0.9734793606102145) / 0.9734793606102145 < RTOL

def test_doc_matbal_oil():
    """matbal.rst: oil_matbal"""
    r = matbal.oil_matbal(
        p=[4000, 3500, 3000, 2500],
        Np=[0, 1e6, 3e6, 6e6],
        degf=220, api=35, sg_sp=0.75,
        pb=3500, rsb=500, cf=3e-6, sw_i=0.2, cw=3e-6
    )
    assert abs(r.ooip - 57244701.589534335) / 57244701.589534335 < RTOL
    assert abs(r.drive_indices['DDI'][1] - 0.3149045515580967) / 0.3149045515580967 < RTOL
    assert [round(x / 1e6, 1) for x in r.ooip_points[1:]] == [129.2, 63.6, 55.6]
    assert [round(float(x), 3) for x in sum(r.drive_indices.values())[1:]] == [0.443, 0.9, 1.03]

def test_doc_matbal_oil_aquifer():
    """matbal.rst: oil_matbal water-drive (We)"""
    r = matbal.oil_matbal(
        p=[4000, 3500, 3000, 2500],
        Np=[0, 1e6, 3e6, 6e6],
        degf=220, api=35, sg_sp=0.75,
        pb=3500, rsb=500, cf=3e-6, sw_i=0.2, cw=3e-6,
        We=[0, 3e5, 1.2e6, 3.0e6]
    )
    assert abs(r.ooip - 35077977.022075504) / 35077977.022075504 < RTOL
    assert abs(r.drive_indices['WDI'][-1] - 0.4055063920332815) / 0.4055063920332815 < RTOL

def test_doc_matbal_gas_cole():
    """matbal.rst: gas_matbal Cole plot example"""
    r = matbal.gas_matbal(
        p=[3000, 2700, 2400, 2100, 1800],
        Gp=[0, 5, 12, 22, 35],
        degf=200, sg=0.65
    )
    assert r.method == 'pz'
    assert abs(r.cole_F_over_Et[1] - 53.342120020574896) / 53.342120020574896 < RTOL
    assert abs(r.cole_F_over_Et[2] - 62.641251784427226) / 62.641251784427226 < RTOL

def test_doc_matbal_gas_havlena_odeh():
    """matbal.rst: gas_matbal Havlena-Odeh example"""
    r = matbal.gas_matbal(
        p=[3000, 2700, 2400, 2100, 1800],
        Gp=[0, 5e9, 12e9, 22e9, 35e9],
        degf=200, sg=0.65,
        We=[0, 5e6, 15e6, 35e6, 60e6]
    )
    assert r.method == 'havlena_odeh'
    assert abs(r.ogip - 67036355572.60765) / 67036355572.60765 < RTOL

def test_doc_matbal_gas_pvt_z_table():
    """matbal.rst: gas_matbal tabulated PVT (Z) example"""
    import pyrestoolbox.gas as gas_mod
    p_table = list(range(1500, 3501, 50))
    Z_table = [gas_mod.gas_z(pi, 0.65, 200) for pi in p_table]
    r = matbal.gas_matbal(
        p=[3000, 2700, 2400, 2100, 1800],
        Gp=[0, 5, 12, 22, 35],
        degf=200, sg=0.65,
        pvt_table={'p': p_table, 'Z': Z_table}
    )
    assert abs(r.ogip - 87.60264634235111) / 87.60264634235111 < RTOL
    assert abs(r.z_initial - 0.9163202021564056) / 0.9163202021564056 < RTOL

def test_doc_matbal_oil_regression():
    """matbal.rst: oil_matbal regression example"""
    with pytest.warns(UserWarning, match='ended on its bound'):
        r = matbal.oil_matbal(
            p=[4000, 3500, 3000, 2500],
            Np=[0, 500000, 1200000, 2100000],
            degf=200, api=35, sg_sp=0.65,
            pb=3500, rsb=500,
            m=0, cf=0, sw_i=0.2, cw=3e-6,
            regress={'m': (0, 2), 'cf': (1e-7, 50e-6)}
        )
    assert (round(r.regressed['m'], 3), round(r.regressed['cf'] * 1e6, 2)) == (2.0, 50.0)
    assert r.regress_report['identifiable'] is False
    assert abs(r.ooip - 1427566.2426175773) / 1427566.2426175773 < RTOL

def test_doc_matbal_oil_pvt_table():
    """matbal.rst: oil_matbal tabulated PVT example"""
    import pyrestoolbox.oil as oil_mod
    import pyrestoolbox.gas as gas_mod
    from pyrestoolbox.constants import CUFTperBBL
    api, sg_sp, pb, rsb, degf = 35, 0.75, 3500, 500, 220
    sg_o = 141.5 / (api + 131.5)
    p_table = list(range(2000, 5001, 100))
    Rs_t = [oil_mod.oil_rs(api, degf, sg_sp, pi, pb=pb, rsb=rsb) for pi in p_table]
    Bo_t = [oil_mod.oil_bo(pi, pb, degf, rs, rsb, sg_o, sg_sp=sg_sp) for pi, rs in zip(p_table, Rs_t)]
    Bg_t = [gas_mod.gas_bg(pi, sg_sp, degf) / CUFTperBBL for pi in p_table]
    r = matbal.oil_matbal(
        p=[4000, 3500, 3000, 2500], Np=[0, 1e6, 3e6, 6e6], degf=degf,
        pb=pb, rsb=rsb, cf=3e-6, sw_i=0.2, cw=3e-6,
        pvt_table={'p': p_table, 'Rs': Rs_t, 'Bo': Bo_t, 'Bg': Bg_t}
    )
    assert abs(r.ooip - 57244701.589534335) / 57244701.589534335 < RTOL


# =============================================================================
# Recommend Module Documentation Examples (docs/recommend.rst)
# =============================================================================

import pyrestoolbox.recommend as recommend

def test_doc_recommend_gas_defaults():
    """recommend.rst: recommend_gas_methods defaults"""
    r = recommend.recommend_gas_methods()
    assert r['zmethod'].recommended == 'DAK'
    assert r['cmethod'].recommended == 'PMC'
    assert r['zmethod'].alternatives == ['HY', 'BNS']

def test_doc_recommend_gas_h2():
    """recommend.rst: recommend_gas_methods with H2"""
    r = recommend.recommend_gas_methods(h2=0.1)
    assert r['zmethod'].recommended == 'BNS'
    assert r['zmethod'].mandatory == True

def test_doc_recommend_gas_high_inerts():
    """recommend.rst: recommend_gas_methods high inerts"""
    r = recommend.recommend_gas_methods(co2=0.3, n2=0.3)
    assert r['zmethod'].recommended == 'BNS'

def test_doc_recommend_oil():
    """recommend.rst: recommend_oil_methods"""
    r = recommend.recommend_oil_methods(api=35)
    assert r['pbmethod'].recommended == 'VELAR'
    assert r['rsmethod'].recommended == 'VELAR'
    assert r['bomethod'].recommended == 'MCAIN'
    assert r['pbmethod'].alternatives == ['VALMC', 'STAN']

def test_doc_recommend_vlp_vertical():
    """recommend.rst: recommend_vlp_method vertical"""
    r = recommend.recommend_vlp_method(deviation=0)
    assert r['vlp_method'].recommended == 'BB'
    assert r['vlp_method'].alternatives == ['HB', 'WG', 'GRAY']

def test_doc_recommend_vlp_deviated():
    """recommend.rst: recommend_vlp_method deviated"""
    r = recommend.recommend_vlp_method(deviation=60)
    assert r['vlp_method'].recommended == 'BB'
    assert r['vlp_method'].alternatives == ['WG']

def test_doc_recommend_methods_combined():
    """recommend.rst: recommend_methods combined"""
    r = recommend.recommend_methods(sg=0.7, co2=0.05, api=30, deviation=45)
    assert sorted(r.keys()) == ['bomethod', 'cmethod', 'pbmethod', 'rsmethod', 'vlp_method', 'zmethod']
    assert r['zmethod'].recommended == 'DAK'
    assert r['vlp_method'].recommended == 'BB'
    assert r['vlp_method'].alternatives == ['WG']


# =============================================================================
# Sensitivity Module Documentation Examples (docs/sensitivity.rst)
# =============================================================================

import pyrestoolbox.sensitivity as sensitivity

def test_doc_sensitivity_sweep():
    """sensitivity.rst: sweep gas_z vs pressure"""
    s = sensitivity.sweep(
        func=gas.gas_z,
        base_kwargs=dict(p=2000, sg=0.7, degf=200),
        vary_param='p',
        vary_values=[1000, 2000, 3000, 4000]
    )
    assert s.param == 'p'
    assert abs(s.results[0] - 0.9260188251531628) / 0.9260188251531628 < RTOL
    assert abs(s.results[3] - 0.9411603827082226) / 0.9411603827082226 < RTOL

def test_doc_sensitivity_tornado():
    """sensitivity.rst: tornado gas_z"""
    t = sensitivity.tornado(
        func=gas.gas_z,
        base_kwargs=dict(p=2000, sg=0.7, degf=200),
        ranges={'p': (1000, 4000), 'sg': (0.6, 0.8), 'degf': (150, 250)},
    )
    assert abs(t.base_result - 0.8886670011404194) / 0.8886670011404194 < RTOL
    assert t.entries[0].param == 'sg'
    assert abs(t.entries[0].sensitivity - 0.08864075121672557) / 0.08864075121672557 < RTOL
    assert t.entries[1].param == 'degf'
    assert t.entries[2].param == 'p'


# =============================================================================
# oil_co co_sat doc examples
# =============================================================================

def test_doc_oil_co_sat_below_pb():
    """oil.rst: oil_co with co_sat=True below bubble point"""
    result = oil.oil_co(p=2000, api=47, degf=180, sg_sp=0.72, rsb=2750, pb=4945, co_sat=True)
    assert isinstance(result, list)
    assert len(result) == 2
    assert abs(result[0] - 1.0122640715155418e-05) / 1.0122640715155418e-05 < RTOL
    assert abs(result[1] - 0.0002315283893081275) / 0.0002315283893081275 < RTOL

# =============================================================================
# oil_bt doc examples
# =============================================================================

def test_doc_oil_bt_below_pb():
    """oil.rst: oil_bt below bubble point"""
    result = oil.oil_bt(p=2000, api=47, degf=180, sg_sp=0.72, rsb=2750, pb=4945)
    assert isinstance(result, float)
    assert abs(result - 4.162163176179142) / 4.162163176179142 < RTOL

def test_doc_oil_bt_above_pb():
    """oil.rst: oil_bt above bubble point"""
    result = oil.oil_bt(p=6000, api=47, degf=180, sg_sp=0.72, rsb=2750, pb=4945)
    assert isinstance(result, float)
    assert abs(result - 2.291191400872878) / 2.291191400872878 < RTOL


# =============================================================================
# Plyasunov Module Documentation Examples (docs/plyasunov.rst)
# =============================================================================

def test_doc_plyasunov_v_phi():
    """plyasunov.rst: V_phi for CO2, CH4 and H2"""
    import pyrestoolbox.plyasunov as plyasunov
    assert abs(plyasunov.V_phi('CO2', 373.15, 20.0) - 37.60783904679587) / 37.60783904679587 < RTOL
    assert abs(plyasunov.V_phi('CH4', 350.0, 10.0) - 38.77012223993382) / 38.77012223993382 < RTOL
    assert abs(plyasunov.V_phi('H2', 298.15, 10.0) - 25.966076587141185) / 25.966076587141185 < RTOL

def test_doc_plyasunov_v2_inf_alias():
    """plyasunov.rst: V2_inf returns same value as V_phi"""
    import pyrestoolbox.plyasunov as plyasunov
    assert plyasunov.V2_inf('CO2', 373.15, 20.0) == plyasunov.V_phi('CO2', 373.15, 20.0)

def test_doc_plyasunov_b12():
    """plyasunov.rst: B12 for CO2 and CH4"""
    import pyrestoolbox.plyasunov as plyasunov
    assert abs(plyasunov.B12('CO2', 373.15) - (-98.40309129210485)) / 98.40309129210485 < RTOL
    assert abs(plyasunov.B12('CH4', 298.15) - (-55.12819074948947)) / 55.12819074948947 < RTOL

def test_doc_plyasunov_a12_inf():
    """plyasunov.rst: A12_inf for CO2 at prescribed water density"""
    import pyrestoolbox.plyasunov as plyasunov
    assert abs(plyasunov.A12_inf('CO2', 373.15, 958.35) - 25.353028387016067) / 25.353028387016067 < RTOL

def test_doc_plyasunov_gas_mw():
    """plyasunov.rst: gas_mw lookup, case-insensitive, ValueError on unknown"""
    import pyrestoolbox.plyasunov as plyasunov
    assert plyasunov.gas_mw('CO2') == 44.0095
    assert plyasunov.gas_mw('nc4h10') == 58.122
    try:
        plyasunov.gas_mw('XENON')
        assert False, "expected ValueError"
    except ValueError:
        pass


# =============================================================================
# Runtime docs locator (docs shipped in wheel)
# =============================================================================

def test_docs_dir_locator():
    """__init__.py: docs_dir() resolves to the shipped docs directory"""
    import pyrestoolbox
    d = pyrestoolbox.docs_dir()
    assert os.path.isdir(d)
    for fname in ('index.rst', 'gas.rst', 'oil.rst', 'examples.ipynb'):
        assert os.path.isfile(os.path.join(d, fname)), f"missing {fname} in docs_dir()"


# =============================================================================
# Main runner
# =============================================================================

if __name__ == '__main__':
    import traceback
    tests = [(k, v) for k, v in sorted(globals().items()) if k.startswith('test_') and callable(v)]
    passed = failed = 0
    errors = []
    for name, func in tests:
        try:
            func()
            passed += 1
            print(f"  PASS: {name}")
        except Exception as e:
            failed += 1
            errors.append((name, str(e)))
            print(f"  FAIL: {name}")
            print(f"        {e}")
            traceback.print_exc()

    print(f"\n{'='*60}")
    print(f"TOTAL: {passed} passed, {failed} failed out of {passed + failed}")
    if errors:
        print(f"\nFailed tests:")
        for name, msg in errors:
            print(f"  - {name}: {msg}")
    print("="*60)

# =============================================================================
# README.rst examples (README is NOT under the RST doc-example contract, so
# printed outputs there drift silently unless pinned here. Found stale by the
# 2026-08-19 audit: oil_pbub was 0.38% off, matbal/dca stale in last digits.
# ANY value printed in README.rst must have a matching assertion below.)
# =============================================================================

def test_readme_oil_pbub():
    """README.rst: front-page oil_pbub example"""
    result = oil.oil_pbub(api=43, degf=185, rsb=2350, sg_g=0.72, pbmethod='VALMC')
    assert abs(result - 5199.2406069808885) / 5199.2406069808885 < RTOL

def test_readme_dca_fit_and_eur():
    """README.rst: fit_decline + eur example"""
    t = np.arange(1, 51, dtype=float)
    q = 1000 * np.exp(-0.05 * t)
    result = dca.fit_decline(t, q, method='exponential')
    assert abs(result.qi - 999.9999999999953) < 1e-6
    assert abs(result.di - 0.049999999999999885) < 1e-9
    e = dca.eur(qi=result.qi, di=result.di, b=0, q_min=10)
    assert abs(e - 19799.999999999953) < 1e-6

def test_readme_gas_matbal():
    """README.rst: gas_matbal example"""
    r = matbal.gas_matbal(p=[3000, 2700, 2400, 2100, 1800],
                          Gp=[0, 5, 12, 22, 35], degf=200, sg=0.65)
    assert abs(r.ogip - 87.60264634235122) / 87.60264634235122 < RTOL
    assert abs(r.r_squared - 0.9734793606102145) / 0.9734793606102145 < RTOL


def test_readme_make_bot_og_printed_outputs():
    """README.rst: make_bot_og examples (black-oil table and PVTO). These printed
    values were stale and unpinned until 2026-09-25."""
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        r = simtools.make_bot_og(pi=4000, api=38, degf=175, sg_g=0.68, pmax=5000, pb=3900,
                                 rsb=2300, nrows=50)
        r2 = simtools.make_bot_og(pvto=True, pi=4000, api=38, degf=175, sg_g=0.68,
                                  pmax=5500, pb=4500, nrows=25, export=False)
    for res in (r, r2):
        assert abs(res['deno'] - 52.06448672566371) / 52.06448672566371 < RTOL
        assert abs(res['deng'] - 0.05204687045843109) / 0.05204687045843109 < RTOL
        assert abs(res['denw'] - 61.37100825498743) / 61.37100825498743 < RTOL
        assert abs(res['cw'] - 2.930237693350768e-06) / 2.930237693350768e-06 < RTOL
        assert abs(res['uw'] - 0.36386395924173587) / 0.36386395924173587 < RTOL
    df = r2['bot']
    i = df['Pressure (psia)'].tolist().index(4500)
    for col, val in (('Bo (rb/stb)', 1.5372158966466267), ('Rs (mscf/stb)', 1.137900924344287),
                     ('uo (cP)', 0.36663121233374113), ('Co (1/psi)', 2.0042955593519084e-05)):
        assert abs(df[col].iloc[i] - val) / val < RTOL, col
    assert abs(r2['rsb_scale'] - 1.0362710951888936) / 1.0362710951888936 < RTOL


def test_doc_darcy_gas():
    """gas.rst: darcy_gas radial from a gas_dmp pseudopressure difference"""
    dmp = gas.gas_dmp(p1=1000, p2=3000, degf=200, sg=0.75)
    result = gas.darcy_gas(delta_mp=dmp, k=10, h=50, degf=200, l1=0.3, l2=1500, S=0, D=0, radial=True)
    assert abs(result - 35059.14281619598) / 35059.14281619598 < RTOL


def test_doc_nodal_critical_gas_rate():
    """nodal.rst: critical_gas_rate examples"""
    r = nodal.critical_gas_rate([150, 1200], degf=120, sg=0.65, tid=2.441)
    assert [round(q, 1) for q in r['q_crit']] == [584.4, 1722.4]
    r = nodal.critical_gas_rate(150, 120, 0.65, 2.441, method='COLEMAN', liquid='condensate')
    assert round(r['q_crit'], 1) == 334.7

def test_doc_nodal_erosional_velocity():
    """nodal.rst: erosional_velocity examples"""
    r = nodal.erosional_velocity(1000, degf=140, sg=0.7, glr=1500, tid=2.441)
    assert (round(r['ve'], 2), round(r['q_liq_max'], 1)) == (25.64, 2544.8)
    r = nodal.erosional_velocity(3000, degf=180, sg=0.7, tid=3.958)
    assert round(r['q_gas_max'], 1) == 43830.4

def test_doc_nodal_choke_flow():
    """nodal.rst: choke_flow examples"""
    assert round(nodal.choke_flow(glr=1200, q_liq=800, size=24)['p_up'], 1) == 960.3
    assert round(nodal.choke_flow(glr=1200, p_up=450, q_liq=800, method='ACHONG')['size'], 2) == 32.72

def test_doc_gas_deliverability():
    """gas.rst: gas_deliverability examples (Ahmed Example 8-2 data)"""
    pwf, qg = [1700, 1500, 1300], [2624.6, 4154.7, 5425.1]
    r = gas.gas_deliverability(pwf, qg, pr=1952, pseudo=False, method='CN')
    assert (round(r.c, 5), round(r.n, 4), round(r.aof, 1)) == (0.017, 0.87, 9033.5)
    r = gas.gas_deliverability(pwf, qg, pr=1952, degf=180, sg=0.7)
    assert (round(r.a, 1), round(r.b, 4), round(r.aof, 1), round(r.rate(1000), 1)) == \
        (21055.2, 1.2658, 8765.6, 6845.4)

def test_doc_index_task_table_names_resolve():
    """index.rst: every module.function in the task table exists"""
    import importlib, re
    from pyrestoolbox import docs_dir
    with open(os.path.join(docs_dir(), 'index.rst'), encoding='utf-8') as f:
        text = f.read()
    table = text.split('Find a function by task')[1].split('Module documentation')[0]
    names = re.findall(r'\b([a-z]+)\.([A-Za-z_][A-Za-z0-9_]*)\b', table)
    assert len(names) > 50
    for mod, fn in names:
        if mod in ('rst', 'module'):
            continue
        assert hasattr(importlib.import_module(f'pyrestoolbox.{mod}'), fn), f'{mod}.{fn}'

def test_doc_matbal_pz_curvature_and_aquifer_influx():
    """matbal.rst: pz_curvature on the P/Z example; aquifer_influx (Ahmed Example 10-9)"""
    import pyrestoolbox.matbal as matbal
    r = matbal.gas_matbal(p=[3000, 2700, 2400, 2100, 1800], Gp=[0, 5, 12, 22, 35], degf=200, sg=0.65)
    assert round(r.pz_curvature, 4) == 0.1391
    r = matbal.aquifer_influx(t=[0, 182.5, 365, 547.5, 730], p=[2500, 2490, 2472, 2444, 2408],
                              B=20.4, td_per_t=0.9888)
    assert [round(x) for x in r['We']] == [0, 12223, 44429, 106088, 203972]

def test_doc_matbal_aquifer_constants():
    """matbal.rst: aquifer_constants, field and metric, feeding aquifer_influx"""
    import pyrestoolbox.matbal as matbal
    c = matbal.aquifer_constants(phi=0.25, ct=7e-6, h=100, ro=3000, k=50, mu=0.5, theta=180)
    assert (round(c['B'], 2), round(c['td_per_t'], 6)) == (881.28, 0.04018)
    r = matbal.aquifer_influx(t=[0, 182.5, 365, 547.5, 730], p=[2500, 2490, 2472, 2444, 2408], **c)
    assert [round(x) for x in r['We']] == [0, 42544, 149971, 349715, 659711]
    m = matbal.aquifer_constants(phi=0.25, ct=1.015e-4, h=30.48, ro=914.4, k=50, mu=0.5, theta=180, metric=True)
    assert (round(m['B'], 2), round(m['td_per_t'], 6)) == (2031.62, 0.04019)

def test_doc_dca_decline_b_range():
    """dca.rst: decline_b_range example"""
    import pyrestoolbox.dca as dca
    q = [726.0, 668.2, 602.1, 544.0, 509.6, 465.0, 446.7, 433.0, 383.8, 358.7, 348.8, 327.5]
    r = dca.decline_b_range(list(range(1, 13)), q, q_min=5)
    assert (r['b_best'], r['b_min'], r['b_max'], r['at_grid_edge']) == (0.86, 0.73, 0.95, True)
    assert (round(r['eur_min']), round(r['eur_best']), round(r['eur_max'])) == (20985, 25833, 30404)

def test_doc_pipeline_gas_pipeline():
    """pipeline.rst: gas_pipeline examples"""
    from pyrestoolbox import pipeline
    kw = dict(d=17.5, length=105600, degf=70, sg=0.6)
    r = pipeline.gas_pipeline(p1=1014.7, qg=150000, **kw)
    assert (round(r['p2'], 2), round(r['z'], 4), round(r['transmission_factor'], 2)) == (960.07, 0.879, 19.44)
    r = pipeline.gas_pipeline(p1=1014.7, qg=150000, method='PANHANDLE_B', efficiency=0.95, **kw)
    assert round(r['p2'], 2) == 970.33
    assert round(pipeline.gas_pipeline(p1=1014.7, p2=900, **kw)['qg']) == 214949
    r = pipeline.gas_pipeline(p2=900, qg=150000, dz=1500, **kw)
    assert (round(r['p1'], 2), round(r['s'], 5)) == (991.45, 0.07212)

def test_doc_crm_examples():
    """crm.rst: crm_fit recovery and forecast, crm_oil_cut_fit"""
    import numpy as np
    from pyrestoolbox import crm
    t = np.arange(0, 720, 30.0)
    inj = np.column_stack([1000 + 400 * np.sin(t / 90), 800 + 300 * np.cos(t / 60)])
    f, tau = np.array([[0.6, 0.3], [0.2, 0.7]]), np.array([45.0, 120.0])
    q = np.zeros((len(t), 2)); q[0] = [600, 500]
    for k in range(1, len(t)):
        a = np.exp(-30 / tau); q[k] = q[k - 1] * a + (1 - a) * (inj[k] @ f)
    r = crm.crm_fit(t, inj, q)
    assert np.round(r.f, 3).tolist() == [[0.6, 0.3], [0.2, 0.7]]
    assert np.round(r.tau, 1).tolist() == [45.0, 120.0]
    future = np.vstack([inj, [1500, 0], [1500, 0]])
    assert np.round(r.predict(np.r_[t, 720, 750], future)[-2:], 1).tolist() == [[927.2, 774.7], [914.0, 702.9]]
    r = crm.crm_oil_cut_fit([1e5, 3e5, 1e6, 3e6], [0.5, 0.33, 0.2, 0.12])
    assert (round(r['alpha'], 6), round(r['beta'], 4), round(r['r_squared'], 4)) == (0.001249, 0.5833, 0.9987)

def test_doc_nodal_choke_flow_sachdeva():
    """nodal.rst: choke_flow_sachdeva examples"""
    from pyrestoolbox import nodal
    kw = dict(p_down=100, degf=120, glr=800, sg=0.7, sg_liq=0.85)
    r = nodal.choke_flow_sachdeva(p_up=400, size=32, **kw)
    assert (round(r['q_liq'], 1), r['critical'], round(r['y_crit'], 4)) == (742.4, True, 0.5929)
    assert round(nodal.choke_flow_sachdeva(p_up=400, size=32, **dict(kw, p_down=350))['q_liq'], 1) == 503.6
    assert round(nodal.choke_flow_sachdeva(q_liq=1000, size=32, **kw)['p_up'], 2) == 540.78


def test_doc_nodal_choke_flow_perkins():
    """nodal.rst: choke_flow_perkins examples"""
    from pyrestoolbox import nodal
    kw = dict(p_down=100, degf=120, glr=800, api=35, sg=0.7, wc=0.2)
    r = nodal.choke_flow_perkins(p_up=400, size=32, **kw)
    assert (round(r['q_liq'], 1), r['critical'], round(r['y_crit'], 4)) == (783.0, True, 0.5774)
    assert round(nodal.choke_flow_perkins(p_up=400, size=32, **dict(kw, p_down=330))['q_liq'], 1) == 637.9
    assert round(nodal.choke_flow_perkins(p_up=400, size=32, d_down=1.0, **dict(kw, p_down=330))['q_liq'], 1) == 710.5
    assert round(nodal.choke_flow_perkins(q_liq=1000, size=32, **kw)['p_up'], 2) == 505.64
