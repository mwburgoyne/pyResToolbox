#!/usr/bin/env python3
"""
Tests for pyRestoolbox nodal module (VLP/IPR/Nodal Analysis).
"""

import sys
import os
import math
import numpy as np
import pytest

# Ensure project parent is on path
project_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(project_root))

from pyrestoolbox.gas import GasPVT, gas_z, gas_ug, gas_den, gas_bg, gas_rate_radial
from pyrestoolbox.oil import OilPVT, oil_rs, oil_bo, oil_deno, oil_rs_bub, oil_viso
from pyrestoolbox.nodal import (
    WellSegment, Completion, Reservoir, fbhp, fthp, outflow_curve, ipr_curve, operating_point
)
from pyrestoolbox.constants import MSCF_TO_SM3, STB_TO_SM3, PSI_TO_BAR


# ============================================================================
#  GasPVT Tests
# ============================================================================

def test_gas_pvt_z_matches_direct():
    """GasPVT.z() must match gas_z() for same inputs."""
    gpvt = GasPVT(sg=0.75, co2=0.01, h2s=0.02)
    z_obj = gpvt.z(2000, 200)
    z_direct = gas_z(2000, 0.75, 200, co2=0.01, h2s=0.02)
    assert abs(z_obj - z_direct) < 1e-10, f"Z mismatch: {z_obj} vs {z_direct}"


def test_gas_pvt_viscosity_matches_direct():
    """GasPVT.viscosity() must match gas_ug() for same inputs."""
    gpvt = GasPVT(sg=0.65)
    vis_obj = gpvt.viscosity(3000, 250)
    vis_direct = gas_ug(3000, 0.65, 250)
    assert abs(vis_obj - vis_direct) < 1e-10, f"Viscosity mismatch: {vis_obj} vs {vis_direct}"


def test_gas_pvt_density_matches_direct():
    """GasPVT.density() must match gas_den() for same inputs."""
    gpvt = GasPVT(sg=0.7)
    den_obj = gpvt.density(1500, 180)
    den_direct = gas_den(1500, 0.7, 180)
    assert abs(den_obj - den_direct) < 1e-10, f"Density mismatch: {den_obj} vs {den_direct}"


def test_gas_pvt_bg_matches_direct():
    """GasPVT.bg() must match gas_bg() for same inputs."""
    gpvt = GasPVT(sg=0.65)
    bg_obj = gpvt.bg(2000, 200)
    bg_direct = gas_bg(2000, 0.65, 200)
    assert abs(bg_obj - bg_direct) < 1e-10, f"Bg mismatch: {bg_obj} vs {bg_direct}"


def test_gas_pvt_h2_auto_selects_bns():
    """GasPVT with h2>0 should auto-select BNS method."""
    gpvt = GasPVT(sg=0.5, h2=0.1)
    assert gpvt.zmethod.name == 'BNS', f"Expected BNS, got {gpvt.zmethod.name}"
    assert gpvt.cmethod.name == 'BNS', f"Expected BNS, got {gpvt.cmethod.name}"


def test_gas_pvt_precomputed_tc_pc():
    """GasPVT should pre-compute tc and pc in constructor."""
    gpvt = GasPVT(sg=0.75)
    assert gpvt.tc > 0, "tc should be positive"
    assert gpvt.pc > 0, "pc should be positive"


# ============================================================================
#  OilPVT Tests
# ============================================================================

def test_oil_pvt_rs_matches_direct():
    """OilPVT.rs() must match oil_rs() for same inputs."""
    opvt = OilPVT(api=35, sg_sp=0.65, pb=2500, rsb=500)
    rs_obj = opvt.rs(2000, 180)
    rs_direct = oil_rs(api=35, degf=180, sg_sp=0.65, p=2000, pb=2500, rsb=500)
    assert abs(rs_obj - rs_direct) < 1e-6, f"Rs mismatch: {rs_obj} vs {rs_direct}"


def test_oil_pvt_bo_matches_direct():
    """OilPVT.bo() must match oil_bo() for same inputs."""
    opvt = OilPVT(api=35, sg_sp=0.65, pb=2500, rsb=500)
    p, degf = 2000, 180
    rs = opvt.rs(p, degf)
    bo_obj = opvt.bo(p, degf, rs=rs)
    bo_direct = oil_bo(p=p, pb=2500, degf=degf, rs=rs, rsb=500,
                       sg_o=opvt.sg_o, sg_sp=0.65)
    assert abs(bo_obj - bo_direct) < 1e-6, f"Bo mismatch: {bo_obj} vs {bo_direct}"


def test_oil_pvt_viscosity_matches_direct():
    """OilPVT.viscosity() must match oil_viso() for same inputs."""
    opvt = OilPVT(api=30, sg_sp=0.7, pb=3000, rsb=600)
    p, degf = 2500, 200
    rs = opvt.rs(p, degf)
    vis_obj = opvt.viscosity(p, degf, rs=rs)
    vis_direct = oil_viso(p=p, api=30, degf=degf, pb=3000, rs=rs)
    assert abs(vis_obj - vis_direct) < 1e-8, f"Viscosity mismatch: {vis_obj} vs {vis_direct}"


def test_oil_pvt_above_pb():
    """OilPVT.rs() above Pb should return rsb."""
    opvt = OilPVT(api=35, sg_sp=0.65, pb=2500, rsb=500)
    rs = opvt.rs(3000, 200)
    assert abs(rs - 500) < 1e-6, f"Rs above Pb should equal rsb: {rs}"


def test_oil_pvt_sg_o():
    """OilPVT should correctly compute sg_o from API."""
    opvt = OilPVT(api=35, sg_sp=0.65, pb=2500, rsb=500)
    expected = 141.5 / (35 + 131.5)
    assert abs(opvt.sg_o - expected) < 1e-10, f"sg_o mismatch: {opvt.sg_o} vs {expected}"


# ============================================================================
#  Completion Tests
# ============================================================================

def test_completion_basic():
    """Basic Completion properties."""
    c = Completion(tid=2.441, length=10000, tht=100, bht=200)
    assert c.tid == 2.441
    assert c.length == 10000
    assert c.mpd == 10000  # Default mpd = length
    assert not c.has_casing_section
    assert c.casing_length == 0


def test_completion_with_casing():
    """Completion with casing section below tubing."""
    c = Completion(tid=2.441, length=8000, tht=100, bht=250,
                   cid=4.892, crough=0.001, mpd=10000)
    assert c.has_casing_section
    assert c.casing_length == 2000
    expected_temp = 100 + (250 - 100) * 8000 / 10000
    assert abs(c.tubing_end_temperature - expected_temp) < 0.01


def test_completion_no_casing_if_mpd_equals_length():
    """No casing section when mpd == length even if cid > 0."""
    c = Completion(tid=2.441, length=10000, tht=100, bht=200,
                   cid=4.892, mpd=10000)
    assert not c.has_casing_section


# ============================================================================
#  Reservoir Tests
# ============================================================================

def test_reservoir_basic():
    """Basic Reservoir properties."""
    r = Reservoir(pr=3000, degf=200, k=10, h=50, re=1500, rw=0.35)
    assert r.pr == 3000
    assert r.S == 0
    assert r.D == 0


# ============================================================================
#  VLP Gas Well Tests
# ============================================================================

_GAS_COMP = Completion(tid=2.441, length=10000, tht=100, bht=200)
_GAS_PARAMS = dict(
    thp=500, completion=_GAS_COMP, well_type='gas',
    qg_mscfd=5000, cgr=10, qw_bwpd=10, oil_vis=1.0, api=45, gsg=0.65
)


def test_vlp_gas_hb_bhp_gt_thp():
    """HB gas: BHP should exceed THP for production."""
    bhp = fbhp(vlpmethod='HB', **_GAS_PARAMS)
    assert bhp > 500, f"BHP {bhp} should exceed THP 500"


def test_vlp_gas_wg_bhp_gt_thp():
    """WG gas: BHP should exceed THP for production."""
    bhp = fbhp(vlpmethod='WG', **_GAS_PARAMS)
    assert bhp > 500, f"BHP {bhp} should exceed THP 500"


def test_vlp_gas_gray_bhp_gt_thp():
    """Gray gas: BHP should exceed THP for production."""
    bhp = fbhp(vlpmethod='GRAY', **_GAS_PARAMS)
    assert bhp > 500, f"BHP {bhp} should exceed THP 500"


def test_vlp_gas_bb_bhp_gt_thp():
    """BB gas: BHP should exceed THP for production."""
    bhp = fbhp(vlpmethod='BB', **_GAS_PARAMS)
    assert bhp > 500, f"BHP {bhp} should exceed THP 500"


def test_vlp_gas_bhp_increases_with_rate():
    """Gas BHP should increase with increasing rate (friction effect)."""
    bhp_low = fbhp(vlpmethod='HB', **{**_GAS_PARAMS, 'qg_mscfd': 2000})
    bhp_high = fbhp(vlpmethod='HB', **{**_GAS_PARAMS, 'qg_mscfd': 10000})
    assert bhp_high > bhp_low, f"BHP should increase with rate: {bhp_low} vs {bhp_high}"


def test_vlp_gas_zero_rate_static_column():
    """Zero gas rate should return static column pressure."""
    c = Completion(tid=2.441, length=10000, tht=100, bht=200)
    bhp = fbhp(vlpmethod='HB', thp=500, completion=c, well_type='gas',
               qg_mscfd=0, cgr=0, qw_bwpd=0, oil_vis=1.0, api=45, gsg=0.65)
    # Static column should give BHP > THP
    assert bhp > 500, f"Static BHP {bhp} should exceed THP 500"
    # Gas column ~ 0.01-0.03 psi/ft * 10000 ft + 500 ~ 600-800 psia
    assert bhp < 1000, f"Static gas BHP {bhp} too high"


def test_vlp_gas_methods_within_range():
    """All 4 gas VLP methods should produce BHP within reasonable range of each other."""
    bhps = []
    for method in ['HB', 'WG', 'GRAY', 'BB']:
        bhps.append(fbhp(vlpmethod=method, **_GAS_PARAMS))
    # All should be within 500-3000 for this case
    for bhp in bhps:
        assert 500 < bhp < 3000, f"Gas BHP {bhp} outside reasonable range"


# ============================================================================
#  VLP Oil Well Tests
# ============================================================================

_OIL_COMP = Completion(tid=2.441, length=8000, tht=100, bht=180)
_OIL_PARAMS = dict(
    thp=200, completion=_OIL_COMP, well_type='oil',
    qt_stbpd=1000, gor=800, wc=0.3, pb=2500, rsb=500,
    sgsp=0.65, gsg=0.65, api=35
)


def test_vlp_oil_hb_bhp_gt_thp():
    """HB oil: BHP should exceed THP for production."""
    bhp = fbhp(vlpmethod='HB', **_OIL_PARAMS)
    assert bhp > 200, f"BHP {bhp} should exceed THP 200"


def test_vlp_oil_wg_bhp_gt_thp():
    """WG oil: BHP should exceed THP."""
    bhp = fbhp(vlpmethod='WG', **_OIL_PARAMS)
    assert bhp > 200, f"BHP {bhp} should exceed THP 200"


def test_vlp_oil_gray_bhp_gt_thp():
    """Gray oil: BHP should exceed THP."""
    bhp = fbhp(vlpmethod='GRAY', **_OIL_PARAMS)
    assert bhp > 200, f"BHP {bhp} should exceed THP 200"


def test_vlp_oil_bb_bhp_gt_thp():
    """BB oil: BHP should exceed THP."""
    bhp = fbhp(vlpmethod='BB', **_OIL_PARAMS)
    assert bhp > 200, f"BHP {bhp} should exceed THP 200"


def test_vlp_oil_bhp_increases_with_rate():
    """Oil BHP should increase with increasing rate."""
    bhp_low = fbhp(vlpmethod='HB', **{**_OIL_PARAMS, 'qt_stbpd': 500})
    bhp_high = fbhp(vlpmethod='HB', **{**_OIL_PARAMS, 'qt_stbpd': 3000})
    assert bhp_high > bhp_low, f"BHP should increase with rate: {bhp_low} vs {bhp_high}"


def test_vlp_oil_zero_rate_static_column():
    """Zero oil rate should return static column pressure."""
    bhp = fbhp(vlpmethod='HB', **{**_OIL_PARAMS, 'qt_stbpd': 0.0})
    assert bhp > 200, f"Static BHP {bhp} should exceed THP 200"


def test_vlp_oil_methods_within_range():
    """All 4 oil VLP methods should produce BHP within reasonable range."""
    bhps = []
    for method in ['HB', 'WG', 'GRAY', 'BB']:
        bhps.append(fbhp(vlpmethod=method, **_OIL_PARAMS))
    for bhp in bhps:
        assert 200 < bhp < 5000, f"Oil BHP {bhp} outside reasonable range"


# ============================================================================
#  Two-Section (Casing) Tests
# ============================================================================

def test_vlp_casing_section_increases_bhp():
    """Adding a casing section below tubing should increase BHP."""
    comp_tubing_only = Completion(tid=2.441, length=8000, tht=100, bht=200)
    comp_with_casing = Completion(tid=2.441, length=8000, tht=100, bht=250,
                                  cid=4.892, mpd=10000)
    bhp_tubing = fbhp(thp=500, completion=comp_tubing_only, vlpmethod='HB',
                      well_type='gas', qg_mscfd=5000, gsg=0.65, cgr=10,
                      qw_bwpd=10, api=45, oil_vis=1.0)
    bhp_casing = fbhp(thp=500, completion=comp_with_casing, vlpmethod='HB',
                      well_type='gas', qg_mscfd=5000, gsg=0.65, cgr=10,
                      qw_bwpd=10, api=45, oil_vis=1.0)
    assert bhp_casing > bhp_tubing, f"Casing BHP {bhp_casing} should exceed tubing-only {bhp_tubing}"


# ============================================================================
#  Outflow Curve Tests
# ============================================================================

def test_outflow_curve_gas_returns_dict():
    """outflow_curve should return dict with rates and bhp."""
    c = Completion(tid=2.441, length=10000, tht=100, bht=200)
    result = outflow_curve(thp=500, completion=c, vlpmethod='HB',
                           well_type='gas', n_rates=5, max_rate=20.0,
                           gsg=0.65, cgr=10, qw_bwpd=10, api=45, oil_vis=1.0)
    assert 'rates' in result
    assert 'bhp' in result
    assert len(result['rates']) == 5
    assert len(result['bhp']) == 5


def test_outflow_curve_gas_bhp_increasing():
    """Gas outflow curve BHP should generally increase with rate at moderate rates."""
    c = Completion(tid=2.441, length=10000, tht=100, bht=200)
    rates = [2000.0, 5000.0, 10000.0, 15000.0, 20000.0]
    result = outflow_curve(thp=500, completion=c, vlpmethod='HB',
                           well_type='gas', rates=rates,
                           gsg=0.65, cgr=0, qw_bwpd=0, api=45, oil_vis=1.0)
    # BHP should increase monotonically at moderate-to-high rates
    for i in range(1, len(result['bhp'])):
        assert result['bhp'][i] > result['bhp'][i-1], \
            f"BHP should increase: rate {rates[i]}: {result['bhp'][i]} <= {result['bhp'][i-1]}"


def test_outflow_curve_oil_returns_dict():
    """outflow_curve for oil should return correct structure."""
    c = Completion(tid=2.441, length=8000, tht=100, bht=180)
    result = outflow_curve(thp=200, completion=c, vlpmethod='HB',
                           well_type='oil', n_rates=5, max_rate=5000.0,
                           gsg=0.65, gor=800, wc=0.3, pb=2500, rsb=500,
                           sgsp=0.65, api=35)
    assert len(result['rates']) == 5
    assert len(result['bhp']) == 5


# ============================================================================
#  IPR Curve Tests
# ============================================================================

def test_ipr_gas_rate_decreases_with_pwf():
    """Gas IPR: rate should decrease as pwf increases toward Pr."""
    r = Reservoir(pr=3000, degf=200, k=10, h=50, re=1500, rw=0.35)
    gpvt = GasPVT(sg=0.65)
    result = ipr_curve(reservoir=r, well_type='gas', gas_pvt=gpvt, n_points=10)
    assert 'pwf' in result
    assert 'rate' in result
    # At Pr, rate should be ~0
    assert abs(result['rate'][-1]) < 1.0, f"Rate at Pr should be ~0, got {result['rate'][-1]}"
    # Rate should be highest at lowest Pwf
    assert result['rate'][0] > result['rate'][-1], "Rate should be highest at min Pwf"


def test_ipr_oil_darcy():
    """Oil IPR without Pb info should give linear Darcy IPR."""
    r = Reservoir(pr=3000, degf=200, k=50, h=30, re=1000, rw=0.35)
    result = ipr_curve(reservoir=r, well_type='oil', n_points=5, bo=1.2, uo=2.0)
    # Linear: rate should be proportional to (Pr - Pwf)
    assert result['rate'][-1] < 1.0, f"Rate at Pr should be ~0"
    assert result['rate'][0] > 0, "Rate at min Pwf should be positive"


def test_ipr_oil_with_vogel():
    """Oil IPR with OilPVT and Pb should use Vogel below Pb."""
    r = Reservoir(pr=2000, degf=180, k=50, h=30, re=1000, rw=0.35)
    opvt = OilPVT(api=35, sg_sp=0.65, pb=2500, rsb=500)
    result = ipr_curve(reservoir=r, well_type='oil', oil_pvt=opvt, n_points=10)
    # Since Pr < Pb, Vogel applies - rate should be positive at min Pwf
    assert result['rate'][0] > 0, "Rate at min Pwf should be positive"


def test_ipr_gas_with_default_sg():
    """Gas IPR should work without explicit GasPVT."""
    r = Reservoir(pr=3000, degf=200, k=10, h=50, re=1500, rw=0.35)
    result = ipr_curve(reservoir=r, well_type='gas', n_points=5, gsg=0.65)
    assert len(result['rate']) == 5


# ============================================================================
#  Operating Point Tests
# ============================================================================

def test_operating_point_gas():
    """Gas operating point should return valid intersection."""
    c = Completion(tid=2.441, length=10000, tht=100, bht=200)
    r = Reservoir(pr=3000, degf=200, k=10, h=50, re=1500, rw=0.35)
    gpvt = GasPVT(sg=0.65)
    result = operating_point(thp=500, completion=c, reservoir=r,
                             vlpmethod='HB', well_type='gas',
                             gas_pvt=gpvt, gsg=0.65, cgr=0,
                             qw_bwpd=0, api=45, oil_vis=1.0)
    assert 'rate' in result
    assert 'bhp' in result
    assert result['rate'] > 0, f"Operating rate should be positive: {result['rate']}"
    assert result['bhp'] > 500, f"Operating BHP should exceed THP: {result['bhp']}"
    assert result['bhp'] < 3000, f"Operating BHP should be less than Pr: {result['bhp']}"


def test_operating_point_oil():
    """Oil operating point should return valid intersection."""
    c = Completion(tid=2.441, length=8000, tht=100, bht=180)
    r = Reservoir(pr=3000, degf=180, k=50, h=30, re=1000, rw=0.35)
    opvt = OilPVT(api=35, sg_sp=0.65, pb=2500, rsb=500)
    result = operating_point(thp=200, completion=c, reservoir=r,
                             vlpmethod='HB', well_type='oil',
                             oil_pvt=opvt, gor=800, wc=0.3, gsg=0.65)
    assert result['rate'] > 0, f"Operating rate should be positive: {result['rate']}"
    assert result['bhp'] > 200, f"Operating BHP should exceed THP: {result['bhp']}"


def test_operating_point_returns_curves():
    """Operating point should include VLP and IPR curves."""
    c = Completion(tid=2.441, length=10000, tht=100, bht=200)
    r = Reservoir(pr=3000, degf=200, k=10, h=50, re=1500, rw=0.35)
    result = operating_point(thp=500, completion=c, reservoir=r,
                             vlpmethod='HB', well_type='gas',
                             gsg=0.65, cgr=0, qw_bwpd=0, api=45, oil_vis=1.0)
    assert 'vlp' in result
    assert 'ipr' in result
    assert len(result['vlp']['rates']) > 0
    assert len(result['ipr']['pwf']) > 0


# ============================================================================
#  Injection Test
# ============================================================================

def test_vlp_gas_injection():
    """Injection should give lower BHP than production at same rate."""
    c = Completion(tid=2.441, length=5000, tht=100, bht=150)
    bhp_prod = fbhp(thp=1000, completion=c, vlpmethod='HB', well_type='gas',
                    qg_mscfd=2000, gsg=0.65, cgr=0, qw_bwpd=0,
                    api=45, oil_vis=1.0, injection=False)
    bhp_inj = fbhp(thp=1000, completion=c, vlpmethod='HB', well_type='gas',
                   qg_mscfd=2000, gsg=0.65, cgr=0, qw_bwpd=0,
                   api=45, oil_vis=1.0, injection=True)
    # Injection friction opposes gravity, so BHP should be lower
    assert bhp_inj < bhp_prod, f"Injection BHP {bhp_inj} should be less than production {bhp_prod}"


# ============================================================================
#  fthp reverse solve
# ============================================================================

def test_fthp_roundtrip_gas():
    """fthp(fbhp(thp)) should recover the original THP within bisect tolerance."""
    c = Completion(tid=2.441, length=8000, tht=100, bht=180)
    thp_in = 1200.0
    bhp = fbhp(thp=thp_in, completion=c, vlpmethod='HB', well_type='gas',
               qg_mscfd=3000, gsg=0.65, cgr=0, qw_bwpd=0,
               api=45, oil_vis=1.0)
    thp_out = fthp(bhp=bhp, completion=c, vlpmethod='HB', well_type='gas',
                   qg_mscfd=3000, gsg=0.65, cgr=0, qw_bwpd=0,
                   api=45, oil_vis=1.0)
    assert abs(thp_out - thp_in) < 1.0, f"THP roundtrip failed: {thp_in} -> {bhp} -> {thp_out}"


def test_fthp_roundtrip_oil():
    """fthp should work for oil wells too."""
    c = Completion(tid=2.441, length=6000, tht=100, bht=170)
    thp_in = 400.0
    bhp = fbhp(thp=thp_in, completion=c, vlpmethod='HB', well_type='oil',
               qt_stbpd=1500, gor=700, wc=0.2, gsg=0.65,
               pb=2500, rsb=500, sgsp=0.65, api=35)
    thp_out = fthp(bhp=bhp, completion=c, vlpmethod='HB', well_type='oil',
                   qt_stbpd=1500, gor=700, wc=0.2, gsg=0.65,
                   pb=2500, rsb=500, sgsp=0.65, api=35)
    assert abs(thp_out - thp_in) < 1.0


def test_fthp_validates_inputs():
    """fthp validates well_type / vlpmethod / bhp up front, like fbhp."""
    c = Completion(tid=2.441, length=6000, tht=100, bht=170)
    with pytest.raises(ValueError):
        fthp(bhp=1500, completion=c, vlpmethod='HB', well_type='banana',
             qg_mscfd=3000)
    with pytest.raises(ValueError):
        fthp(bhp=1500, completion=c, vlpmethod='NOSUCH', well_type='gas',
             qg_mscfd=3000)
    with pytest.raises(ValueError):
        fthp(bhp=-1.0, completion=c, vlpmethod='HB', well_type='gas',
             qg_mscfd=3000)


# ============================================================================
#  return_profile pressure traverse
# ============================================================================

def test_fbhp_return_profile_shape_and_bounds():
    """return_profile=True yields md/tvd/p arrays with matching length and BHP match."""
    segments = [
        WellSegment(md=3000, id=2.441, deviation=0),
        WellSegment(md=2000, id=2.441, deviation=60),
    ]
    c = Completion(segments=segments, tht=100, bht=200)
    thp_in = 600.0
    bhp_scalar = fbhp(thp=thp_in, completion=c, vlpmethod='HB', well_type='gas',
                      qg_mscfd=2000, gsg=0.65, cgr=0, qw_bwpd=0,
                      api=45, oil_vis=1.0)
    profile = fbhp(thp=thp_in, completion=c, vlpmethod='HB', well_type='gas',
                   qg_mscfd=2000, gsg=0.65, cgr=0, qw_bwpd=0,
                   api=45, oil_vis=1.0, return_profile=True)
    assert len(profile['md']) == 3  # THP + 2 segment boundaries
    assert len(profile['tvd']) == 3
    assert len(profile['p']) == 3
    assert profile['md'][0] == 0.0
    assert profile['tvd'][0] == 0.0
    assert abs(profile['p'][0] - thp_in) < 1e-9
    assert abs(profile['bhp'] - bhp_scalar) < 1e-9


def test_operating_point_reports_converged_flag():
    """operating_point should expose a 'converged' boolean in the result dict."""
    c = Completion(tid=2.441, length=10000, tht=100, bht=200)
    r = Reservoir(pr=3000, degf=200, k=10, h=50, re=1500, rw=0.35)
    result = operating_point(thp=500, completion=c, reservoir=r,
                             vlpmethod='HB', well_type='gas',
                             gsg=0.65, cgr=0, qw_bwpd=0, api=45, oil_vis=1.0)
    assert 'converged' in result
    assert result['converged'] is True
    assert result['stable'] is True
    assert len(result['crossings']) == 1
    assert result['crossings'][0]['rate'] == result['rate']


def test_operating_point_reports_unstable_crossing():
    """An oil well whose VLP turns up at low rate crosses the IPR twice: the
    higher-rate crossing is the stable operating point, the lower one unstable.
    Both crossings must lie on the IPR and the VLP (residual check), metric too."""
    c = Completion(tid=2.441, length=8000, tht=100, bht=180)
    r = Reservoir(pr=2000, degf=180, k=50, h=30, re=1500, rw=0.35, S=0, D=0.0)
    kw = dict(thp=100, completion=c, reservoir=r, vlpmethod='BB', well_type='oil',
              gor=1500, wc=0.0, api=35, pb=1900, rsb=1500, n_points=40)
    res = operating_point(**kw)
    assert res['converged'] and res['stable'] is True
    xs = res['crossings']
    assert len(xs) == 2
    assert xs[0]['rate'] == res['rate'] and xs[0]['stable'] is True
    assert xs[1]['stable'] is False and xs[1]['rate'] < xs[0]['rate']
    for x in xs:
        vlp = fbhp(thp=100, completion=c, vlpmethod='BB', well_type='oil',
                   qt_stbpd=x['rate'], gor=1500, wc=0.0, api=35, pb=1900, rsb=1500)
        assert abs(vlp - x['bhp']) < 1e-6
    rm = operating_point(**dict(kw, thp=100 / 14.5038, pb=1900 / 14.5038,
                                gor=1500 * 0.178108, rsb=1500 * 0.178108,
                                reservoir=Reservoir(pr=2000 / 14.5038, degf=(180 - 32) / 1.8,
                                                    k=50, h=30 / 3.28084, re=1500 / 3.28084,
                                                    rw=0.35 / 3.28084, S=0, D=0.0, metric=True),
                                completion=Completion(tid=2.441 * 25.4, length=8000 / 3.28084,
                                                      tht=(100 - 32) / 1.8, bht=(180 - 32) / 1.8,
                                                      metric=True),
                                metric=True))
    assert [x['stable'] for x in rm['crossings']] == [True, False]


def _well_with_a_narrow_window(pr, n_points=25):
    """35 API oil through 8000 ft of 2.992 in tubing, index 1.5 STB/d/psi, half water."""
    rsb = oil_rs_bub(api=35, degf=200, pb=2500, sg_sp=0.75, sg_g=0.75, rsmethod='VALMC')
    h = 1.5 * 1.2 * (np.log(1000 / 0.35) - 0.75) / (0.00708 * 100)
    return operating_point(
        200, Completion(tid=2.992, length=8000, tht=100, bht=200, rough=0.0006),
        Reservoir(pr=pr, degf=200, k=100, h=h, re=1000, rw=0.35), vlpmethod='BB',
        well_type='oil', gor=600, wc=0.5, api=35, gsg=0.75, sgsp=0.75, pb=2500, rsb=rsb,
        bo=1.2, uo=1.0, wsg=1.07, water_ipr='fixed', n_points=n_points)


def test_operating_point_two_crossings_between_two_scan_points():
    """The stable and the unstable crossing 26 psi apart lay between two points of the scan,
    and the well was reported dead; 2 psi more reservoir pressure gave 645 STB/d."""
    for n in (25, 40):
        res = _well_with_a_narrow_window(2791, n)
        assert res['converged'] and res['stable'] is True
        assert [x['stable'] for x in res['crossings']] == [True, False]
        # 637.0 and 558.3 STB/d at 2578.6 and 2604.9 psia from a scan of 400 points
        assert abs(res['crossings'][0]['rate'] - 637.1) < 1 and abs(res['bhp'] - 2578.6) < 0.5
        assert abs(res['crossings'][1]['rate'] - 558.3) < 1
        assert abs(res['crossings'][1]['bhp'] - 2604.9) < 0.5


def _well_with_three_crossings(n_points=25):
    return operating_point(
        700, Completion(tid=3.958, length=11400, tht=90, bht=261, rough=0.0006),
        Reservoir(pr=5458, degf=261, k=26.7, h=50, re=1500, rw=0.35), vlpmethod='BB',
        well_type='oil', gor=669, wc=0.684, api=35, gsg=0.75, sgsp=0.75, pb=2893, rsb=582,
        bo=1.2, uo=1.0, n_points=n_points)


def test_operating_point_two_crossings_beside_a_third():
    """Two crossings between two points of the scan, next to the interval with the third:
    the stable one at the high rate must not be lost."""
    fine = _well_with_three_crossings(400)
    for res in (fine, _well_with_three_crossings()):
        assert [x['stable'] for x in res['crossings']] == [True, False, True]
        assert abs(res['rate'] - 1302.9) < 1 and abs(res['bhp'] - 5060.0) < 0.5
        for x, y in zip(res['crossings'], fine['crossings']):
            assert abs(x['bhp'] - y['bhp']) < 0.01


def test_operating_point_three_crossings_in_one_interval():
    """All three crossings between two points of the scan, which shows one change of sign."""
    kw = dict(vlpmethod='HB', well_type='oil', gor=343, wc=0.404, api=35, gsg=0.75, sgsp=0.75,
              pb=2623, rsb=628, bo=1.2, uo=1.0)
    c = Completion(tid=1.995, length=5510, tht=90, bht=173, rough=0.0006)
    r = Reservoir(pr=2596, degf=173, k=41.5, h=50, re=1500, rw=0.35)
    fine = operating_point(479, c, r, n_points=400, **kw)
    res = operating_point(479, c, r, **kw)
    assert [x['stable'] for x in res['crossings']] == [True, False, True]
    assert abs(res['rate'] - 264.9) < 0.5 and abs(res['bhp'] - 2497.8) < 0.5
    for x, y in zip(res['crossings'], fine['crossings']):
        assert abs(x['bhp'] - y['bhp']) < 0.05


def test_operating_point_without_a_crossing_warns():
    with pytest.warns(RuntimeWarning, match='does not flow at this wellhead pressure'):
        res = _well_with_a_narrow_window(2650)
    assert res['rate'] == 0 and res['converged'] is False and res['crossings'] == []


def test_crossings_python_and_compiled_take_the_same_steps():
    from pyrestoolbox.nodal._crossings import _crossings_py, crossings
    xs = [100.0 * i for i in range(11)]
    cases = [
        (lambda x: (x - 440) * (x - 455), None, [(440, True), (455, False)]),
        (lambda x: -(x - 440) * (x - 455), None, [(440, False), (455, True)]),
        (lambda x: (x - 447) ** 2 + 1, None, []),
        (lambda x: 5.0 if x < 333.3 else -7.0, None, [(333.3, True)]),
        (lambda x: x - 200, None, [(200, False)]),
        (lambda x: (540 - x if x < 580 else x - 620 if x < 660 else 0.2 * (860 - x)), None,
         [(540, True), (620, False), (860, True)]),
        # three between 400 and 500
        (lambda x: 420 - x if x < 440 else x - 460 if x < 470 else 0.5 * (490 - x), None,
         [(420, True), (460, False), (490, True)]),
        (lambda x: 1099 - x, (1099.9, 1100.0), [(1099, True)]),
        (lambda x: float('nan') if x < 150 else (x - 240) * (x - 260), None,
         [(240, True), (260, False)]),
    ]
    for f, beyond, want in cases:
        scan, seen = [(x, f(x)) for x in xs], {}
        for name, search in (('py', _crossings_py), ('used', crossings)):
            steps = seen[name] = []
            got = search(scan, beyond, lambda x: steps.append(x) or f(x))
            assert len(got) == len(want), (name, want, got)
            for (x, falling, _), (x_w, falling_w) in zip(got, want):
                assert abs(x - x_w) < 1e-4 and falling is falling_w
        np.testing.assert_allclose(seen['py'], seen['used'], rtol=1e-12)

    def stops(_x):
        raise KeyError('stop')
    with pytest.raises(KeyError):
        crossings([(0.0, 1.0), (1.0, -1.0)], None, stops)


# ============================================================================
#  OilPVT integration with fbhp
# ============================================================================

def test_fbhp_oil_with_oil_pvt_object():
    """fbhp() should accept OilPVT and extract parameters."""
    c = Completion(tid=2.441, length=8000, tht=100, bht=180)
    opvt = OilPVT(api=35, sg_sp=0.65, pb=2500, rsb=500)
    bhp = fbhp(thp=200, completion=c, vlpmethod='HB', well_type='oil',
               qt_stbpd=1000, gor=800, wc=0.3, oil_pvt=opvt, gsg=0.65)
    assert bhp > 200, f"BHP {bhp} should exceed THP 200"


# ============================================================================
#  Bad input Tests
# ============================================================================

def test_vlp_method_validation():
    """Invalid VLP method should raise ValueError."""
    c = Completion(tid=2.441, length=10000, tht=100, bht=200)
    try:
        fbhp(thp=500, completion=c, vlpmethod='INVALID', well_type='gas',
             qg_mscfd=5000, gsg=0.65)
        assert False, "Should have raised ValueError"
    except ValueError:
        pass


# ============================================================================
#  WellSegment and Multi-Segment Tests
# ============================================================================

def test_wellsegment_vertical():
    """Vertical WellSegment has TVD == MD and theta == pi/2."""
    seg = WellSegment(md=10000, id=2.441, deviation=0)
    assert abs(seg.tvd - 10000.0) < 0.01
    assert abs(seg.theta - math.pi / 2.0) < 1e-10


def test_wellsegment_horizontal():
    """Horizontal WellSegment has TVD ~0 and theta ~0."""
    seg = WellSegment(md=5000, id=2.441, deviation=90)
    assert abs(seg.tvd) < 0.01
    assert abs(seg.theta) < 1e-10


def test_wellsegment_deviated():
    """45-degree deviation gives TVD = MD * cos(45)."""
    seg = WellSegment(md=10000, id=2.441, deviation=45)
    expected_tvd = 10000 * math.cos(math.radians(45))
    assert abs(seg.tvd - expected_tvd) < 0.01
    expected_theta = math.pi / 4.0
    assert abs(seg.theta - expected_theta) < 1e-10


def test_completion_segments_mode():
    """Completion constructed with segments list."""
    segs = [WellSegment(md=5000, id=2.441), WellSegment(md=3000, id=4.0)]
    c = Completion(segments=segs, tht=100, bht=250)
    assert len(c.segments) == 2
    assert abs(c.total_md - 8000.0) < 0.01
    assert abs(c.total_tvd - 8000.0) < 0.01
    assert c.tht == 100
    assert c.bht == 250


def test_completion_legacy_builds_segments():
    """Legacy Completion constructor builds internal segments list."""
    c = Completion(tid=2.441, length=10000, tht=100, bht=200)
    assert len(c.segments) == 1
    assert abs(c.segments[0].md - 10000) < 0.01
    assert abs(c.segments[0].id - 2.441) < 0.001


def test_completion_legacy_casing_builds_two_segments():
    """Legacy Completion with casing builds two segments."""
    c = Completion(tid=2.441, length=8000, tht=100, bht=250,
                   cid=6.0, crough=0.001, mpd=10000)
    assert len(c.segments) == 2
    assert abs(c.segments[0].md - 8000) < 0.01
    assert abs(c.segments[1].md - 2000) < 0.01
    assert abs(c.segments[1].id - 6.0) < 0.01


def test_single_segment_matches_legacy_gas():
    """Single vertical WellSegment gives same BHP as legacy Completion for all 4 methods."""
    legacy = Completion(tid=2.441, length=10000, tht=100, bht=200)
    seg_comp = Completion(segments=[WellSegment(md=10000, id=2.441)], tht=100, bht=200)
    for method in ['HB', 'WG', 'GRAY', 'BB']:
        bhp_legacy = fbhp(thp=500, completion=legacy, vlpmethod=method,
                          well_type='gas', qg_mscfd=5000, cgr=10, qw_bwpd=10,
                          gsg=0.65, wsg=1.07)
        bhp_seg = fbhp(thp=500, completion=seg_comp, vlpmethod=method,
                       well_type='gas', qg_mscfd=5000, cgr=10, qw_bwpd=10,
                       gsg=0.65, wsg=1.07)
        assert abs(bhp_legacy - bhp_seg) < 0.01, \
            f"Method {method}: legacy={bhp_legacy:.4f} vs seg={bhp_seg:.4f}"


def test_single_segment_matches_legacy_oil():
    """Single vertical WellSegment gives same BHP as legacy Completion for oil wells."""
    legacy = Completion(tid=2.441, length=10000, tht=120, bht=220)
    seg_comp = Completion(segments=[WellSegment(md=10000, id=2.441)], tht=120, bht=220)
    for method in ['HB', 'WG', 'GRAY', 'BB']:
        bhp_legacy = fbhp(thp=200, completion=legacy, vlpmethod=method,
                          well_type='oil', qt_stbpd=1000, gor=500, wc=0.3,
                          gsg=0.65, wsg=1.07, api=35, pb=3000, rsb=500, sgsp=0.65)
        bhp_seg = fbhp(thp=200, completion=seg_comp, vlpmethod=method,
                       well_type='oil', qt_stbpd=1000, gor=500, wc=0.3,
                       gsg=0.65, wsg=1.07, api=35, pb=3000, rsb=500, sgsp=0.65)
        assert abs(bhp_legacy - bhp_seg) < 0.01, \
            f"Method {method}: legacy={bhp_legacy:.4f} vs seg={bhp_seg:.4f}"


def test_deviated_less_than_vertical_gas():
    """45-degree deviated well gives lower BHP than vertical (less hydrostatic)."""
    vert = Completion(segments=[WellSegment(md=10000, id=2.441, deviation=0)],
                      tht=100, bht=200)
    dev = Completion(segments=[WellSegment(md=10000, id=2.441, deviation=45)],
                     tht=100, bht=200)
    for method in ['HB', 'GRAY', 'BB']:
        bhp_vert = fbhp(thp=500, completion=vert, vlpmethod=method,
                         well_type='gas', qg_mscfd=5000, cgr=10, qw_bwpd=10,
                         gsg=0.65, wsg=1.07)
        bhp_dev = fbhp(thp=500, completion=dev, vlpmethod=method,
                        well_type='gas', qg_mscfd=5000, cgr=10, qw_bwpd=10,
                        gsg=0.65, wsg=1.07)
        assert bhp_dev < bhp_vert, \
            f"Method {method}: deviated BHP {bhp_dev:.2f} should be < vertical {bhp_vert:.2f}"


def test_horizontal_near_thp_gas():
    """Horizontal well BHP should be close to THP (minimal hydrostatic, mostly friction)."""
    horiz = Completion(segments=[WellSegment(md=5000, id=2.441, deviation=90)],
                       tht=150, bht=150)
    vert = Completion(segments=[WellSegment(md=5000, id=2.441, deviation=0)],
                      tht=150, bht=150)
    bhp_horiz = fbhp(thp=500, completion=horiz, vlpmethod='HB',
                     well_type='gas', qg_mscfd=5000, cgr=10, qw_bwpd=10,
                     gsg=0.65, wsg=1.07)
    bhp_vert = fbhp(thp=500, completion=vert, vlpmethod='HB',
                    well_type='gas', qg_mscfd=5000, cgr=10, qw_bwpd=10,
                    gsg=0.65, wsg=1.07)
    # Horizontal should have significantly lower BHP than vertical (no hydrostatic head)
    assert bhp_horiz < bhp_vert, \
        f"Horizontal BHP {bhp_horiz:.2f} should be < vertical BHP {bhp_vert:.2f}"
    assert bhp_horiz > 490, f"Horizontal BHP {bhp_horiz:.2f} should not be below THP"


def test_multi_segment_gas_all_methods():
    """Multi-segment completion runs without error for all methods."""
    segs = [
        WellSegment(md=3000, id=2.441, deviation=0),    # vertical
        WellSegment(md=4000, id=2.441, deviation=30),   # build section
        WellSegment(md=3000, id=2.441, deviation=60),   # near-horizontal
    ]
    comp = Completion(segments=segs, tht=100, bht=250)
    for method in ['HB', 'WG', 'GRAY', 'BB']:
        bhp = fbhp(thp=500, completion=comp, vlpmethod=method,
                   well_type='gas', qg_mscfd=5000, cgr=10, qw_bwpd=10,
                   gsg=0.65, wsg=1.07)
        assert bhp > 500, f"Method {method}: BHP {bhp:.2f} should exceed THP"


def test_multi_segment_oil_all_methods():
    """Multi-segment completion runs without error for oil wells."""
    segs = [
        WellSegment(md=5000, id=2.441, deviation=0),
        WellSegment(md=3000, id=4.0, deviation=0, roughness=0.001),
    ]
    comp = Completion(segments=segs, tht=120, bht=220)
    for method in ['HB', 'WG', 'GRAY', 'BB']:
        bhp = fbhp(thp=200, completion=comp, vlpmethod=method,
                   well_type='oil', qt_stbpd=1000, gor=500, wc=0.3,
                   gsg=0.65, wsg=1.07, api=35, pb=3000, rsb=500, sgsp=0.65)
        assert bhp > 200, f"Method {method}: BHP {bhp:.2f} should exceed THP"


# ============================================================================
#  geometry_at_md() Tests
# ============================================================================

def test_geometry_at_md_single_segment():
    """Single vertical segment: geometry at surface, midpoint, and bottom."""
    c = Completion(tid=2.441, length=10000, tht=100, bht=200)
    # Surface
    g0 = c.geometry_at_md(0)
    assert abs(g0['md']) < 1e-10
    assert abs(g0['tvd']) < 1e-10
    assert abs(g0['id'] - 2.441) < 1e-6
    assert g0['deviation'] == 0
    # Midpoint
    g5 = c.geometry_at_md(5000)
    assert abs(g5['md'] - 5000) < 1e-6
    assert abs(g5['tvd'] - 5000) < 1e-6  # vertical: tvd == md
    assert abs(g5['id'] - 2.441) < 1e-6
    # Bottom
    g10 = c.geometry_at_md(10000)
    assert abs(g10['md'] - 10000) < 1e-6
    assert abs(g10['tvd'] - 10000) < 1e-6


def test_geometry_at_md_multi_segment():
    """3-segment deviated well: geometry within each segment and at crossovers."""
    segs = [
        WellSegment(md=3000, id=2.441, deviation=0),    # vertical
        WellSegment(md=4000, id=2.441, deviation=45),   # build section
        WellSegment(md=3000, id=4.0, deviation=60),     # near-horizontal
    ]
    c = Completion(segments=segs, tht=100, bht=250)
    # Within first segment (md=1500)
    g1 = c.geometry_at_md(1500)
    assert abs(g1['tvd'] - 1500) < 0.1  # vertical
    assert abs(g1['id'] - 2.441) < 1e-6
    assert g1['deviation'] == 0
    # At crossover point (md=3000 — end of first, start of second)
    g2 = c.geometry_at_md(3000)
    assert abs(g2['tvd'] - 3000) < 0.1
    assert abs(g2['id'] - 2.441) < 1e-6
    assert g2['deviation'] == 0  # still in first segment
    # Within second segment (md=5000 — 2000 ft into 45-degree segment)
    g3 = c.geometry_at_md(5000)
    expected_tvd = 3000 + 2000 * math.cos(math.radians(45))
    assert abs(g3['tvd'] - expected_tvd) < 0.1
    assert g3['deviation'] == 45
    # Within third segment (md=8000 — 1000 ft into 60-degree segment)
    g4 = c.geometry_at_md(8000)
    tvd_seg1 = 3000
    tvd_seg2 = 4000 * math.cos(math.radians(45))
    tvd_seg3_partial = 1000 * math.cos(math.radians(60))
    expected_tvd = tvd_seg1 + tvd_seg2 + tvd_seg3_partial
    assert abs(g4['tvd'] - expected_tvd) < 0.1
    assert abs(g4['id'] - 4.0) < 1e-6
    assert g4['deviation'] == 60
    # At total_md (md=10000)
    g5 = c.geometry_at_md(10000)
    total_tvd = tvd_seg1 + tvd_seg2 + 3000 * math.cos(math.radians(60))
    assert abs(g5['tvd'] - total_tvd) < 0.1


def test_geometry_at_md_out_of_range():
    """md < 0 and md > total_md should raise ValueError."""
    c = Completion(tid=2.441, length=10000, tht=100, bht=200)
    try:
        c.geometry_at_md(-1)
        assert False, "Should have raised ValueError for md < 0"
    except ValueError:
        pass
    try:
        c.geometry_at_md(10001)
        assert False, "Should have raised ValueError for md > total_md"
    except ValueError:
        pass


def test_geometry_at_md_metric():
    """Metric Completion: input and output should be in metric units."""
    segs = [WellSegment(md=3000, id=62, deviation=0, metric=True),
            WellSegment(md=2000, id=100, deviation=45, metric=True)]
    c = Completion(segments=segs, tht=50, bht=90, metric=True)
    # Query at 1000 m (within first segment)
    g = c.geometry_at_md(1000)
    assert abs(g['md'] - 1000) < 0.1
    assert abs(g['tvd'] - 1000) < 0.1  # vertical
    assert abs(g['id'] - 62) < 0.1  # mm
    assert g['deviation'] == 0
    # Query at 4000 m (within second segment, 1000 m into it)
    g2 = c.geometry_at_md(4000)
    expected_tvd = 3000 + 1000 * math.cos(math.radians(45))
    assert abs(g2['tvd'] - expected_tvd) < 0.5
    assert abs(g2['id'] - 100) < 0.1
    assert g2['deviation'] == 45


# ============================================================================
#  profile() Tests
# ============================================================================

def test_profile_single_segment():
    """Single segment profile has 2 rows: top and bottom."""
    c = Completion(tid=2.441, length=10000, tht=100, bht=200)
    df = c.profile()
    assert len(df) == 2
    assert abs(df['MD'].iloc[0]) < 1e-10
    assert abs(df['TVD'].iloc[0]) < 1e-10
    assert abs(df['MD'].iloc[1] - 10000) < 1e-6
    assert abs(df['TVD'].iloc[1] - 10000) < 1e-6
    assert abs(df['ID'].iloc[0] - 2.441) < 1e-6
    assert abs(df['ID'].iloc[1] - 2.441) < 1e-6
    assert 'Roughness' in df.columns
    assert abs(df['Roughness'].iloc[0] - 0.0006) < 1e-8
    assert abs(df['Roughness'].iloc[1] - 0.0006) < 1e-8


def test_profile_multi_segment():
    """3-segment well: crossover rows have same MD/TVD but different ID/deviation."""
    segs = [
        WellSegment(md=3000, id=2.441, deviation=0),
        WellSegment(md=4000, id=2.441, deviation=45),
        WellSegment(md=3000, id=4.0, deviation=60),
    ]
    c = Completion(segments=segs, tht=100, bht=250)
    df = c.profile()
    # 3 segments: top + (bottom + crossover_top)*2 + bottom = 1 + 2 + 2 + 1 = 6 rows
    # Actually: top(0), bottom(0)/top(1) = 2 rows, bottom(1)/top(2) = 2 rows, bottom(2) = 1 row
    # Total = 1 + 2 + 2 + 1 = 6? Let's count:
    #   i=0: top of seg0, bottom of seg0, top of seg1 = 3 rows
    #   i=1: bottom of seg1, top of seg2 = 2 rows
    #   i=2: bottom of seg2 = 1 row
    # Total = 3 + 2 + 1 = 6
    assert len(df) == 6, f"Expected 6 rows, got {len(df)}"
    # Check crossover at md=3000: rows 1 and 2 should have same MD/TVD but different deviation
    assert abs(df['MD'].iloc[1] - df['MD'].iloc[2]) < 1e-6
    assert abs(df['TVD'].iloc[1] - df['TVD'].iloc[2]) < 1e-6
    assert df['Deviation'].iloc[1] == 0   # end of segment 0
    assert df['Deviation'].iloc[2] == 45  # start of segment 1
    # Check crossover at md=7000: rows 3 and 4
    assert abs(df['MD'].iloc[3] - df['MD'].iloc[4]) < 1e-6
    assert df['Deviation'].iloc[3] == 45  # end of segment 1
    assert df['Deviation'].iloc[4] == 60  # start of segment 2
    assert abs(df['ID'].iloc[4] - 4.0) < 1e-6


def test_profile_legacy_with_casing():
    """Legacy completion with casing section shows tubing->casing transition."""
    c = Completion(tid=2.441, length=8000, tht=100, bht=250,
                   cid=6.0, crough=0.001, mpd=10000)
    df = c.profile()
    # 2 segments -> top, bottom/crossover_top, bottom = 4 rows
    assert len(df) == 4, f"Expected 4 rows, got {len(df)}"
    # Crossover at 8000 ft
    assert abs(df['MD'].iloc[1] - 8000) < 1e-6
    assert abs(df['ID'].iloc[1] - 2.441) < 1e-6  # tubing
    assert abs(df['MD'].iloc[2] - 8000) < 1e-6
    assert abs(df['ID'].iloc[2] - 6.0) < 1e-6    # casing
    # Bottom at 10000 ft
    assert abs(df['MD'].iloc[3] - 10000) < 1e-6
    assert abs(df['ID'].iloc[3] - 6.0) < 1e-6
    # Roughness: tubing=0.0006, casing=0.001
    assert abs(df['Roughness'].iloc[0] - 0.0006) < 1e-8
    assert abs(df['Roughness'].iloc[2] - 0.001) < 1e-8


def test_profile_metric():
    """Metric Completion profile should have values in metric units."""
    segs = [WellSegment(md=3000, id=62, deviation=0, metric=True),
            WellSegment(md=2000, id=100, deviation=45, metric=True)]
    c = Completion(segments=segs, tht=50, bht=90, metric=True)
    df = c.profile()
    # Check first row is surface in metric
    assert abs(df['MD'].iloc[0]) < 1e-6
    assert abs(df['TVD'].iloc[0]) < 1e-6
    assert abs(df['ID'].iloc[0] - 62) < 0.1  # mm
    # Check last row total MD ~ 5000 m
    assert abs(df['MD'].iloc[-1] - 5000) < 0.5
    # Check ID of second segment ~ 100 mm
    assert abs(df['ID'].iloc[-1] - 100) < 0.1
    # Roughness should be in mm (default 0.01524 mm)
    assert abs(df['Roughness'].iloc[0] - 0.01524) < 0.001


# ============================================================================
#  vis_frac tests
# ============================================================================

def test_fbhp_oil_vis_frac():
    """Higher vis_frac should increase BHP (more friction from higher viscosity)."""
    c = Completion(tid=2.441, length=8000, tht=100, bht=180)
    opvt_base = OilPVT(api=35, sg_sp=0.65, pb=2500, rsb=500)
    opvt_high = OilPVT(api=35, sg_sp=0.65, pb=2500, rsb=500, vis_frac=3.0)
    bhp_base = fbhp(thp=200, completion=c, vlpmethod='HB', well_type='oil',
                    oil_pvt=opvt_base, qt_stbpd=2000, gor=800, wc=0.3, gsg=0.65)
    bhp_high = fbhp(thp=200, completion=c, vlpmethod='HB', well_type='oil',
                    oil_pvt=opvt_high, qt_stbpd=2000, gor=800, wc=0.3, gsg=0.65)
    assert bhp_high > bhp_base, \
        f"Higher vis_frac should increase BHP: base={bhp_base}, high={bhp_high}"


def test_vlp_oil_velarde_out_of_range_raises():
    """A rich-gas high-Pb oil must be refused before the march, not marched with
    a negative Rs. The Rust marches cannot raise from inside the segment loop -
    they return NaN - so the guard sits in _prepare_flow_inputs and this test
    must hold on both paths."""
    params = dict(_OIL_PARAMS, pb=6000, rsb=4700, sgsp=1.0, api=45)
    for method in ('HB', 'WG', 'GRAY', 'BB'):
        with pytest.raises(ValueError, match='out of range'):
            fbhp(vlpmethod=method, **params)


def test_vlp_oil_velarde_in_range_unaffected():
    """The guard must not touch ordinary oil VLPs."""
    for method in ('HB', 'WG', 'GRAY', 'BB'):
        bhp = fbhp(vlpmethod=method, **_OIL_PARAMS)
        assert bhp > 200, f"{method} BHP {bhp} should exceed THP 200"



# ============================================================================
#  Water phase viscosity: the library's gas-free brine chain
# ============================================================================

def test_water_viscosity_equals_brine_props_gas_free():
    """nodal water viscosity == brine_props' gas-free viscosity at the
    McCain salinity implied by wsg (gamma_w = 1 + 0.695e-6 * ppm)."""
    from pyrestoolbox.nodal import nodal as _nodal
    from pyrestoolbox.brine import brine_props
    for p, degf, wsg in [(14.7, 100.0, 1.0), (1500.0, 150.0, 1.03),
                         (3000.0, 200.0, 1.07), (6000.0, 250.0, 1.12),
                         (10000.0, 300.0, 1.18)]:
        ppm = (wsg - 1.0) / 0.695e-6
        ref = brine_props(p=p, degf=degf, wt=ppm / 1e4, ch4_sat=0)[2]
        got = _nodal._water_viscosity(p, degf, _nodal._nacl_molality_from_wsg(wsg))
        assert abs(got / ref - 1.0) < 1e-12, (p, degf, wsg, got, ref)


def test_water_viscosity_magnitude():
    """Fresh water at 100 degF, 1 atm is ~0.68 cP (the pre-3.8.0 helper gave
    0.054 cP by evaluating a natural-log degC fit as log10 in degF)."""
    from pyrestoolbox.nodal import nodal as _nodal
    mu = _nodal._water_viscosity(14.7, 100.0, 0.0)
    assert 0.67 < mu < 0.69, mu
    # Salt raises it; heat lowers it
    m = _nodal._nacl_molality_from_wsg(1.07)
    assert _nodal._water_viscosity(14.7, 100.0, m) > mu
    assert _nodal._water_viscosity(14.7, 300.0, 0.0) < 0.2


def test_nacl_molality_from_wsg():
    from pyrestoolbox.nodal import nodal as _nodal
    assert _nodal._nacl_molality_from_wsg(1.0) == 0.0
    assert _nodal._nacl_molality_from_wsg(0.98) == 0.0
    # 1.07 -> 100,719 ppm -> 10.07 wt% -> 1.916 mol/kg
    assert abs(_nodal._nacl_molality_from_wsg(1.07) - 1.9164037) < 1e-6
    # Clamped at 260,000 ppm
    assert _nodal._nacl_molality_from_wsg(1.5) == _nodal._nacl_molality_from_wsg(1.19)
    # Out-of-region segment conditions are clamped rather than raising
    assert _nodal._water_viscosity(16000.0, 700.0, 1.0) > 0.0


if __name__ == '__main__':
    import traceback
    tests = [(k, v) for k, v in list(globals().items()) if k.startswith('test_') and callable(v)]
    passed, failed = 0, 0
    for name, func in sorted(tests):
        try:
            func()
            passed += 1
            print(f"  PASS: {name}")
        except Exception as e:
            failed += 1
            print(f"  FAIL: {name}")
            print(f"        {e}")
            traceback.print_exc()
    print(f"\n{passed} passed, {failed} failed out of {passed + failed}")


def test_fthp_roundtrip_metric():
    """fthp(metric=True) converts rates and ratios, not just pressures (sweep 2026-09-25)."""
    from pyrestoolbox import nodal
    c = nodal.Completion(tid=62.0, length=2400, tht=30, bht=90, metric=True)
    gas_kw = dict(completion=c, vlpmethod='WG', well_type='gas', qg_mscfd=141584,
                  cgr=2.8e-4, qw_bwpd=10, gsg=0.7, metric=True)
    bhp = nodal.fbhp(thp=70, **gas_kw)
    assert abs(nodal.fthp(bhp=bhp, **gas_kw) - 70) < 1e-3
    oil_kw = dict(completion=c, vlpmethod='BB', well_type='oil', qt_stbpd=300, gor=150,
                  wc=0.2, api=35, pb=200, rsb=150, sgsp=0.75, metric=True)
    bhp = nodal.fbhp(thp=20, **oil_kw)
    assert abs(nodal.fthp(bhp=bhp, **oil_kw) - 20) < 1e-3


def test_fbhp_gas_pvt_impurities_reach_the_vlp():
    """fbhp used only gas_pvt.sg, so sour and inert-rich gas gave the sweet answer (sweep 2026-09-25)."""
    from pyrestoolbox import nodal, gas
    c = nodal.Completion(tid=2.441, length=12000, tht=100, bht=280)
    kw = dict(thp=2500, completion=c, vlpmethod='BB', well_type='gas', qg_mscfd=5000, cgr=10, qw_bwpd=10)
    sweet = nodal.fbhp(gas_pvt=gas.GasPVT(sg=0.8), **kw)
    # Without gas_pvt the march is Hall-Yarborough on Sutton; an HY/SUT GasPVT
    # reproduces it (gas_z's HY solve differs by about 4e-5 at 4400 psia)
    hy = nodal.fbhp(gas_pvt=gas.GasPVT(sg=0.8, zmethod='HY', cmethod='SUT'), **kw)
    assert abs(hy / nodal.fbhp(gsg=0.8, **kw) - 1) < 1e-4
    assert nodal.fbhp(gas_pvt=gas.GasPVT(sg=0.8, n2=0.3), **kw) < sweet - 50
    assert nodal.fbhp(gas_pvt=gas.GasPVT(sg=0.8, co2=0.1, h2s=0.2), **kw) > sweet + 20


@pytest.mark.parametrize("method", ["HB", "WG", "GRAY", "BB"])
def test_fbhp_uses_gas_pvt_z_method(method):
    """The march took only SG and Sutton Tc/Pc from gas_pvt and always ran
    Hall-Yarborough; it now evaluates gas_pvt's own Z and viscosity."""
    from pyrestoolbox import nodal, gas
    c = nodal.Completion(tid=2.441, length=5000, tht=80, bht=200, rough=0.0018)
    kw = dict(thp=1000, completion=c, vlpmethod=method, well_type='gas',
              qg_mscfd=5000, qw_bwpd=100, oil_vis=0.5, api=50, pr=3000, wsg=1.0)
    bns = nodal.fbhp(gas_pvt=gas.GasPVT(sg=0.65, zmethod='BNS', cmethod='BNS'), **kw)
    dak = nodal.fbhp(gas_pvt=gas.GasPVT(sg=0.65), **kw)
    # BNS Z is 1.3-2.5% below DAK here: denser gas, higher BHP
    assert bns > dak + 0.4
    # Zero-rate static column: p rises by the integral of rho_g = MW p / (Z R T)
    g = gas.GasPVT(sg=0.65, zmethod='BNS', cmethod='BNS')
    p_static = nodal.fbhp(gas_pvt=g, **dict(kw, qg_mscfd=0.0001, qw_bwpd=0))
    p = 1000.0
    for i in range(50):
        t = 80 + 120 * (i + 0.5) / 50
        p += 28.97 * 0.65 * p / (float(g.z(max(p, 14.7), t)) * 10.7316 * (t + 459.67)) / 144 * 100
    assert abs(p_static / p - 1) < 1e-4


def test_gray_single_phase_liquid_uses_dry_roughness():
    """Gray applied wet-film roughness to water-only flow, +147 psi vs the others (sweep 2026-09-25)."""
    from pyrestoolbox import nodal
    c = nodal.Completion(tid=2.441, length=9000, tht=100, bht=220)
    kw = dict(thp=200, completion=c, well_type='oil', qt_stbpd=2000, gor=0, wc=1.0,
              gsg=0.7, pb=0, rsb=0, sgsp=0.7, api=35)
    assert abs(nodal.fbhp(vlpmethod='GRAY', **kw) / nodal.fbhp(vlpmethod='BB', **kw) - 1) < 1e-4


def test_gray_no_friction_spike_at_low_velocity():
    """Gray wet-film eps/D was uncapped and Serghides is singular near 3.7: 33,442 psia
    at 74.5 STB/d against ~2,500-2,900 at neighbouring rates (review 2026-10-31)."""
    import numpy as np
    from pyrestoolbox import nodal
    c = nodal.Completion(tid=2.441, length=8000, tht=90, bht=200, rough=0.0006)
    oil = [nodal.fbhp(thp=150, completion=c, vlpmethod='GRAY', well_type='oil', qt_stbpd=q,
                      gor=600, wc=0.3, pb=2800, rsb=600, api=32)
           for q in np.arange(70.0, 80.01, 0.5)]
    assert max(oil) < 2500 and np.abs(np.diff(oil)).max() < 10
    c2 = nodal.Completion(tid=2.441, length=10000, tht=90, bht=250, rough=0.0006)
    gas = [nodal.fbhp(thp=200, completion=c2, vlpmethod='GRAY', well_type='gas', qg_mscfd=q,
                      qw_bwpd=5) for q in np.arange(140.0, 160.01, 1.0)]
    assert max(gas) < 1000 and np.abs(np.diff(gas)).max() < 10


def test_operating_point_converges_across_vlp_step():
    """Beggs-Brill BHP stepped 0.8 psi at 1389.50 STB/d and the inflow line crossed inside the
    step (0.11 psi or less near here since the march has its second error estimate, 3.10.5). The residual-only bisection stop never reached 1e-4 psi
    and operating_point returned rate 0, converged=False (review 2026-10-31)."""
    from pyrestoolbox import nodal
    c = nodal.Completion(tid=2.441, length=8000, tht=90, bht=200, rough=0.0006)
    r = nodal.Reservoir(pr=3000, degf=200, k=30.221, h=50, re=1500, rw=0.35)
    res = nodal.operating_point(thp=150, completion=c, reservoir=r, vlpmethod='BB',
                                well_type='oil', gor=600, wc=0.3, pb=2800, rsb=600, api=32)
    assert res['converged']
    assert abs(res['rate'] - 1389.39) < 0.02


def test_hb_chart_fits_held_at_chart_limits():
    """The Hagedorn-Brown CNL fit fell past N_L 0.4 where the chart is flat; holding the
    chart inputs at their limits moves this 15 API case from 3118.5 to 3175.2 psia
    (3174.2 with Churchill transition friction; 3218.5 with the holdup charts refitted to
    the 1965 paper, 3216.5 with the density-difference gas-oil IFT, December 2026)."""
    from pyrestoolbox import nodal
    c = nodal.Completion(tid=2.992, length=8000, tht=100, bht=200)
    bhp = nodal.fbhp(thp=200, completion=c, vlpmethod='HB', well_type='oil', qt_stbpd=1000,
                     gor=100, wc=0, pb=3000, rsb=100, api=15)
    assert abs(bhp - 3216.46) < 0.5


# Hagedorn and Brown (1965) chart readings (Figs 12, 13, 9), from a digitisation of the
# paper's 300 dpi scan, 15-point median smoothed. Reading uncertainty about 0.007 log10
# CNL, 0.005-0.01 H_L/psi and 0.005 psi.
_HB_FIG12 = [(0.002, 0.00195), (0.005, 0.00216), (0.01, 0.00243), (0.03, 0.00326),
             (0.1, 0.00653), (0.2, 0.00918), (0.4, 0.01106)]
_HB_FIG13 = [(3e-6, 0.067), (1e-5, 0.149), (3e-5, 0.21), (1e-4, 0.338), (3e-4, 0.545),
             (1e-3, 0.832), (3e-3, 0.962)]
_HB_FIG9 = [(0.015, 1.021), (0.02, 1.1), (0.03, 1.398), (0.04, 1.594), (0.05, 1.685),
            (0.06, 1.742), (0.07, 1.78), (0.08, 1.808)]


def test_hb_chart_fits_match_paper():
    """The holdup chart fits reproduce Hagedorn and Brown (1965) Figs 12, 13 and 9 to
    within reading accuracy (the uncited fits they replace were 0.05 log10 CNL, 0.04
    H_L/psi and 0.06 psi off)."""
    import math
    from pyrestoolbox.nodal import nodal as nd
    for nl, cnl in _HB_FIG12:
        assert abs(nd._hb_cnl_log(math.log10(nl) + 3.0) - math.log10(cnl)) < 0.007
    for x1, hl in _HB_FIG13:
        assert abs(nd._hb_yl_psi(math.log10(x1) + 6.0) - hl) < 0.007
    for x2, psi in _HB_FIG9:
        assert abs(nd._hb_psi(x2) - psi) < 0.012


def test_hb_chart_fits_smooth_beyond_chart_ends():
    """No clamps or joins: each chart function rises everywhere and levels off by itself,
    CNL between 0.00172 and 0.0120, H_L/psi from 0 to 1, and psi from exactly 1 at X2 = 0
    to at most 1.866. Far-out arguments do not overflow."""
    import numpy as np
    from pyrestoolbox.nodal import nodal as nd
    cnl = [nd._hb_cnl_log(x) for x in np.linspace(-6.0, 9.0, 3000)]
    assert np.all(np.diff(cnl) >= -1e-15)
    assert abs(10 ** cnl[0] - 0.001722) < 1e-6 and abs(10 ** cnl[-1] - 0.012034) < 1e-6
    for x, low, high in ((-1e4, nd._CNL_A0, 0.0), (1e4, nd._CNL_A0 + nd._CNL_A1 + nd._CNL_A2, 1.0)):
        assert abs(nd._hb_cnl_log(x) - low) < 1e-12 and abs(nd._hb_yl_psi(x) - high) < 1e-12
    assert min(nd._YL_W1, nd._YL_W2, nd._YL_W3) > 0.0
    yl = [nd._hb_yl_psi(x) for x in np.linspace(-4.0, 8.0, 2000)]
    assert np.all(np.diff(yl) >= -1e-15) and 0.0 <= yl[0] < 1e-4 and 0.9999 < yl[-1] <= 1.0
    psi = [nd._hb_psi(x) for x in np.linspace(0.0, 2.0, 4001)]
    assert np.all(np.diff(psi) >= 0) and abs(psi[0] - 1.0) < 1e-15 and psi[-1] < 1.866


def _hb_state(v_sg, v_sl, diam_ft=0.2, rho_l=55.0, rho_g=5.0, mu_l=2.0):
    import math
    area = math.pi * diam_ft ** 2 / 4.0
    return {'v_sg': v_sg, 'v_sl': v_sl, 'sigma': 25.0, 'rho_l': rho_l, 'rho_g': rho_g,
            'injection': False, 'theta': math.pi / 2, 'diam_ft': diam_ft, 'mu_l': mu_l,
            'mu_g': 0.015, 'ql_loc': 1.0, 'p_avg': 1500.0,
            'lambda_l': v_sl / (v_sg + v_sl), 'mflow_l': rho_l * v_sl * area,
            'mflow_g': rho_g * v_sg * area, 'rough': 0.0006, 'tid': diam_ft * 12.0, 'options': 0}


def test_hb_bubble_blend_is_continuous():
    """The Griffith bubble and HB gradients are blended across v_sg/v_m in L_B (1 -/+ 0.1):
    the total gradient has no step there (it jumped at L_B before)."""
    import numpy as np
    from pyrestoolbox.nodal import nodal as nd
    v_m = 3.0
    lb = max(nd._ORK_LB_A + nd._ORK_LB_B * v_m ** 2 / 0.2, nd._ORK_LB_MIN)
    tot = []
    for b in np.linspace(lb * 0.8, lb * 1.2, 801):
        g, f, ek, yl, _ = nd._hb_gradient_gas(_hb_state(b * v_m, (1 - b) * v_m))
        tot.append((g + f) / (1 - ek))
    steps = np.abs(np.diff(tot))
    assert steps.max() < 5 * np.median(steps) + 1e-12
    w = [nd._hb_bubble_weight(b * v_m, v_m, 0.2) for b in (lb * 0.9, lb, lb * 1.1)]
    assert w[0] == 1.0 and abs(w[1] - 0.5) < 1e-12 and w[2] == 0.0


def test_hb_bubble_flow_liquid_only_friction():
    """Inside bubble flow the gradient is Orkiszewski (1967) Eqs C-1 to C-3: Griffith
    holdup, friction 2 f rho_L v_L^2/(g_c D) on v_L = v_sL/H_L at the liquid Reynolds
    number, and no kinetic term."""
    import math
    from pyrestoolbox.nodal import nodal as nd
    s = _hb_state(0.3, 2.7)
    g, f, ek, yl, regime = nd._hb_gradient_gas(s)
    v_m, vs = 3.0, nd._ORK_VS
    hl = 1.0 - 0.5 * (1.0 + v_m / vs - math.sqrt((1.0 + v_m / vs) ** 2 - 4.0 * 0.3 / vs))
    v_l = 2.7 / hl
    re_l = 55.0 * v_l * 0.2 / (2.0 * 6.7197e-4)
    ff = nd._serghides_fanning(re_l, 0.0006 / 2.4)
    assert abs(yl - hl) < 1e-12 and ek == 0.0 and regime == nd._REGIME_HB_BUBBLE
    assert abs(f - 2.0 * ff * 55.0 * v_l ** 2 / (32.174 * 0.2) / 144.0) < 1e-12
    assert abs(g - (hl * 55.0 + (1 - hl) * 5.0) / 144.0) < 1e-12

def _wiggins_case():
    from pyrestoolbox import nodal, oil
    r = nodal.Reservoir(pr=3000, degf=180, k=50, h=30, re=1000, rw=0.35)
    return r, oil.OilPVT(api=35, sg_sp=0.65, pb=2500, rsb=500)


def test_ipr_water_wiggins_below_pb_fixed_above():
    """Wiggins (1994) water inflow: identical to the fixed water cut above Pb; below
    it water follows 1 - 0.72x - 0.28x^2 (x = pwf/Pb) joined with continuous slope, oil
    keeps Vogel, and the water cut rises with drawdown (0.30 -> 0.357 at 14.7 psia)."""
    import numpy as np
    from pyrestoolbox import nodal
    r, opvt = _wiggins_case()
    pw = [14.7, 600.0, 1200.0, 2000.0, 2499.0, 2501.0, 2800.0]
    wig = nodal.ipr_curve(r, well_type='oil', oil_pvt=opvt, wc=0.3, n_points=2, min_pwf=2800)
    assert abs(wig['wc'][0] - 0.3) < 1e-12
    from pyrestoolbox.nodal.nodal import _oil_ipr_rates
    args = (r.pr, r.degf, r.k, r.h, r.re, r.rw, r.S, opvt, 1.2, 1.0, 0.3)
    q_w, wc_w = _oil_ipr_rates(pw, *args, water_ipr='wiggins')
    q_f, wc_f = _oil_ipr_rates(pw, *args, water_ipr='fixed')
    q_w, wc_w, q_f = np.array(q_w), np.array(wc_w), np.array(q_f)
    qo_w, qo_f = q_w * (1 - wc_w), q_f * 0.7
    assert np.allclose(qo_w, qo_f, rtol=1e-12)                       # oil: Vogel either way
    assert np.allclose(q_w[5:], q_f[5:], rtol=1e-12) and np.allclose(wc_w[5:], 0.3)
    assert np.all(np.diff(wc_w[:5]) < 0) and abs(wc_w[0] - 0.357) < 1e-3
    # water below Pb: the Wiggins shape on top of the linear part above Pb
    qw = q_w * wc_w
    jw_pb = (qw[5] - qw[6]) / (2800.0 - 2501.0) * 2500.0               # J_w Pb
    qw_lin = qw[6] + jw_pb / 2500.0 * (2800.0 - 2500.0)               # water at Pb
    for k in range(4):
        x = pw[k] / 2500.0
        assert abs(qw[k] - qw_lin - jw_pb / 1.28 * (1 - 0.72 * x - 0.28 * x * x)) < 1e-6 * qw[k]
    # continuous slope through Pb
    qa, wa = _oil_ipr_rates([2500 - 1e-3, 2500 + 1e-3], *args, water_ipr='wiggins')
    qb, wb = _oil_ipr_rates([2500 - 2e-3, 2500 + 2e-3], *args, water_ipr='wiggins')
    s_below = (qb[0] * wb[0] - qa[0] * wa[0]) / -1e-3
    s_above = (qa[1] * wa[1] - qb[1] * wb[1]) / -1e-3
    assert abs(s_below / s_above - 1) < 1e-4


def test_operating_point_wiggins_water_cut_consistent():
    """operating_point evaluates the VLP at the inflow's own water cut: the reported
    BHP is fbhp at the reported rate and 'wc', and wc is above the input below Pb."""
    from pyrestoolbox import nodal
    r, opvt = _wiggins_case()
    c = nodal.Completion(tid=2.441, length=8000, tht=100, bht=180)
    kw = dict(thp=200, completion=c, reservoir=r, vlpmethod='HB', well_type='oil',
              oil_pvt=opvt, gor=800, wc=0.3, gsg=0.65)
    w = nodal.operating_point(**kw)
    f = nodal.operating_point(water_ipr='fixed', **kw)
    assert w['bhp'] < 2500 and 0.3 < w['wc'] < 0.31 and abs(f['wc'] - 0.3) < 1e-12
    for res in (w, f):
        bhp = nodal.fbhp(thp=200, completion=c, vlpmethod='HB', well_type='oil',
                         qt_stbpd=res['rate'], gor=800, wc=res['wc'], gsg=0.65, oil_pvt=opvt)
        assert abs(bhp - res['bhp']) < 1e-9
    assert w['rate'] > f['rate']

def test_friction_continuous_through_transition():
    """Fanning f jumped 60% at Re 2100 (16/Re to Colebrook); Churchill (1977) now covers
    Re < 4000, laminar 16/Re is kept and turbulent Serghides values are unchanged."""
    from pyrestoolbox.nodal.nodal import _serghides_fanning as f
    assert abs(f(1000, 1e-4) * 1000 / 16 - 1) < 1e-6
    assert abs(f(2101, 1e-4) / f(2099, 1e-4) - 1) < 1e-3
    assert abs(f(3999.999, 1e-4) / f(4000, 1e-4) - 1) < 0.02
    assert abs(f(1e5, 1e-4) * 4 - 0.0185136) < 1e-6


@pytest.mark.parametrize('vlpmethod', ['HB', 'WG', 'GRAY', 'BB'])
@pytest.mark.parametrize('well_type', ['gas', 'oil'])
def test_fbhp_profile_parts_sum_to_bhp(vlpmethod, well_type):
    """return_profile steps: gravity + friction + acceleration sum to BHP - THP, the
    profile BHP equals the scalar BHP, and step depths end at the completion depth."""
    import numpy as np
    from pyrestoolbox import nodal
    c = nodal.Completion(segments=[nodal.WellSegment(md=4000, id=2.441),
                                   nodal.WellSegment(md=5000, id=2.441, deviation=30)],
                         tht=90, bht=220)
    kw = (dict(qg_mscfd=4000, qw_bwpd=10, cgr=15) if well_type == 'gas'
          else dict(qt_stbpd=1500, gor=500, wc=0.3, pb=2800, rsb=500, api=33))
    kw.update(thp=400, completion=c, vlpmethod=vlpmethod, well_type=well_type)
    r = nodal.fbhp(return_profile=True, **kw)
    parts = r['dp_gravity'].sum() + r['dp_friction'].sum() + r['dp_acceleration'].sum()
    assert abs(400 + parts - r['bhp']) < 1e-8
    assert r['bhp'] == nodal.fbhp(**kw)
    assert abs(r['step_md'][-1] - 9000) < 1e-9 and abs(r['step_tvd'][-1] - c.total_tvd) < 1e-9
    assert np.all((r['holdup'] >= 0) & (r['holdup'] <= 1))
    assert np.all(r['dp_acceleration'] >= 0)   # every method has a kinetic term
    if vlpmethod == 'BB':
        assert set(r['regime']) <= {'segregated', 'intermittent', 'distributed', 'transition'}


def test_fbhp_adaptive_step_near_wellhead():
    """A 25 MMscf/d gas well in 1.995 in tubing at THP 50 psia: the gradient changes
    fastest just below the wellhead, so the first steps are short (never below the
    0.1 ft floor) and the BHP lands within 0.1% of a march converged at 1e-6 relative
    tolerance (4941.57 psia; 4993.17 with iftmethod='AM'). The former fixed 100-step march gave 4735.7 psia.
    THP 50 psia is below the critical exit pressure at this rate (Ek > 1 in the top
    feet), so fbhp warns; the value is unchanged by the warning."""
    import numpy as np
    from pyrestoolbox import nodal
    c = nodal.Completion(tid=1.995, length=10000, tht=100, bht=200)
    with pytest.warns(RuntimeWarning, match='critical'):
        r = nodal.fbhp(thp=50, completion=c, vlpmethod='HB', well_type='gas',
                       qg_mscfd=25000, qw_bwpd=20, cgr=10, return_profile=True)
    h = np.diff(np.r_[0.0, r['step_md']])
    assert h.min() >= 0.1 - 1e-9 and h.max() <= 500.0 + 1e-9
    assert h[0] < 10.0 and abs(h.sum() - 10000) < 1e-6
    assert abs(r['bhp'] - 4941.57) / 4941.57 < 1e-3


def test_fbhp_smooth_where_a_step_crosses_into_bubble_flow():
    """Between these rates the BHP falls evenly by 1.3 psi per STB/d. With the error estimate
    of the pair alone, a long step across the change to bubble flow was accepted at the middle
    rate only, and the BHP there was 3.8 psi too high."""
    c = Completion(tid=2.992, length=5170, tht=90, bht=168, rough=0.0006)
    kw = dict(vlpmethod='HB', well_type='oil', api=35, gsg=0.75, sgsp=0.75, gor=570, wc=0.5,
              pb=1856, rsb=405)
    low, mid, high = (fbhp(100, c, qt_stbpd=q, **kw) for q in (263.35937, 263.70947579, 264.05954))
    assert abs(mid - 1188.845) < 0.05
    assert abs(mid - (low + high) / 2) < 0.05


def test_fbhp_adaptive_step_grows_on_smooth_case():
    """An ordinary oil well: steps grow to the 500 ft cap, so the march takes far
    fewer than the former 100 steps."""
    import numpy as np
    from pyrestoolbox import nodal
    c = nodal.Completion(tid=2.441, length=8000, tht=100, bht=200)
    r = nodal.fbhp(thp=300, completion=c, vlpmethod='HB', well_type='oil', qt_stbpd=1000,
                   gor=400, wc=0.2, pb=2500, rsb=400, api=35, return_profile=True)
    h = np.diff(np.r_[0.0, r['step_md']])
    assert len(h) < 40 and abs(h.max() - 500.0) < 1e-9


def test_fbhp_gravity_friction_multipliers():
    """Zero multipliers remove their parts; the defaults equal the unscaled march."""
    import numpy as np
    from pyrestoolbox import nodal
    c = nodal.Completion(tid=2.441, length=8000, tht=100, bht=200)
    kw = dict(thp=300, completion=c, vlpmethod='HB', well_type='oil', qt_stbpd=1000,
              gor=400, wc=0.2, pb=2500, rsb=400, api=35)
    assert nodal.fbhp(gravity_mult=1.0, friction_mult=1.0, **kw) == nodal.fbhp(**kw)
    assert nodal.fbhp(gravity_mult=0.0, friction_mult=0.0, **kw) == 300.0
    r = nodal.fbhp(friction_mult=0.0, return_profile=True, **kw)
    assert np.all(r['dp_friction'] == 0) and r['bhp'] > 300
    assert nodal.fbhp(friction_mult=1.2, **kw) > nodal.fbhp(**kw)
    with pytest.raises(ValueError, match="gravity_mult"):
        nodal.fbhp(gravity_mult=-1.0, **kw)


def test_ipr_curve_oil_rate_is_total_liquid_at_water_cut():
    """ipr_curve ignored wc while operating_point treated its rate as total liquid."""
    from pyrestoolbox import nodal
    r = nodal.Reservoir(pr=3000, degf=180, k=50, h=30, re=1000, rw=0.35)
    dry = nodal.ipr_curve(r, well_type='oil', n_points=4, wc=0, bo=1.2, uo=1.0)['rate']
    wet = nodal.ipr_curve(r, well_type='oil', n_points=4, wc=0.5, bo=1.2, uo=1.0)['rate']
    assert all(abs(w - 2 * d) < 1e-9 for d, w in zip(dry, wet))


def test_qg_mmscfd_deprecated_alias():
    """Gas rates are Mscf/d from 3.8.0; qg_mmscfd converts with a DeprecationWarning."""
    import warnings
    from pyrestoolbox import nodal
    c = nodal.Completion(tid=2.441, length=10000, tht=100, bht=200)
    kw = dict(thp=500, completion=c, vlpmethod='HB', well_type='gas', gsg=0.65, cgr=10, qw_bwpd=10)
    new = nodal.fbhp(qg_mscfd=5000, **kw)
    with pytest.warns(DeprecationWarning, match="qg_mscfd"):
        old = nodal.fbhp(qg_mmscfd=5.0, **kw)
    assert old == new
    with pytest.raises(ValueError, match="not both"):
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            nodal.fbhp(qg_mscfd=5000, qg_mmscfd=5.0, **kw)


def test_gas_pvt_user_tc_pc_reaches_vlp():
    """A GasPVT tc/pc override is honoured by the VLP march."""
    from pyrestoolbox import nodal, gas
    c = nodal.Completion(tid=2.441, length=10000, tht=100, bht=200)
    kw = dict(thp=500, completion=c, vlpmethod='BB', well_type='gas', qg_mscfd=5000)
    assert abs(nodal.fbhp(gas_pvt=gas.GasPVT(sg=0.8, tc=430, pc=650), **kw)
               - nodal.fbhp(gsg=0.8, **kw)) > 1.0


def test_bb_injection_uses_downhill_holdup():
    """Beggs-Brill injection used the uphill correlation; downhill holdup is lower (sweep 2026-09-25)."""
    from pyrestoolbox import nodal
    c = nodal.Completion(tid=2.441, length=9000, tht=80, bht=200)
    kw = dict(thp=2000, completion=c, vlpmethod='BB', well_type='gas', qg_mscfd=1000, qw_bwpd=200, gsg=0.7)
    assert abs(nodal.fbhp(**kw) - 4377.5) < 0.2                      # producer unchanged by the fix
    assert abs(nodal.fbhp(injection=True, **kw) - 3174.3) < 0.2     # 4355.9 with the uphill set


# ---------------------------------------------------------------------------
# Oil stream mass balance and Beggs-Brill holdup order (28 December 2026)
# ---------------------------------------------------------------------------

def test_bb_holdup_order_by_hand():
    """Eq. 11 and Table 1 of Beggs and Brill (1973) worked by hand, vertical, N_LV = N_FR = 1.

    lambda 0.3: HL(0) = 0.845 x 0.3^0.5351 = 0.44367, C = 0.7 ln(2.96 x 0.3^0.305) = 0.50258,
    psi = 1.15037, x 0.924 = 0.47160. lambda 0.7: HL(0) = 0.69819 is below no-slip, so 0.7;
    C = 0.29292, psi = 1.08764, x 0.924 = 0.70349 (0.76135 with the floor after the factor).
    """
    from pyrestoolbox.nodal import nodal as n
    for lam, expected in ((0.3, 0.47160), (0.7, 0.70349)):
        hl0 = n._bb_horizontal_holdup(lam, 1.0, n._BB_INTERMITTENT)
        hl = n._bb_inclination_correction(hl0, lam, 1.0, 1.0, n._BB_INTERMITTENT)
        assert abs(hl - expected) < 2e-5


def test_bb_holdup_continuous_at_the_transition_boundaries():
    """Holdup at the L2 and L3 lines has no jump, also where HL(0) falls below no-slip."""
    from pyrestoolbox.nodal import nodal as n

    def holdup(lam, froude):
        diam, v_m = 0.25, math.sqrt(froude * n._G_FT * 0.25)
        s = dict(v_m=v_m, diam_ft=diam, lambda_l=lam, injection=False, theta=math.pi / 2,
                 sigma=20.0, rho_l=50.0, rho_g=5.0, rho_ns=50.0 * lam + 5.0 * (1 - lam),
                 v_sl=lam * v_m, v_sg=(1 - lam) * v_m, mu_l=1.0, mu_g=0.02, rough_ft=5e-5, p_avg=1000.0)
        return n._bb_gradient_gas(s)[3]

    for lam in (0.05, 0.3, 0.7, 0.8):
        for line in (n._BB_L2_A * lam ** n._BB_L2_B, n._BB_L3_A * lam ** n._BB_L3_B):
            assert abs(holdup(lam, line * (1 + 1e-9)) - holdup(lam, line * (1 - 1e-9))) < 1e-6


@pytest.mark.parametrize('method', ['HB', 'WG', 'GRAY', 'BB'])
def test_oil_holds_no_more_gas_than_the_stream_brings(method):
    """All gas in solution: the well equals one whose own bubble point has the stream's GOR.

    At 150 degF Velarde's Rs reaches 200 scf/STB at pb200 for the oil of 500 scf/STB
    at 2500 psia. Above it both descriptions are the same undersaturated oil.
    """
    pb200 = 2500.0
    lo, hi = 14.7, 2500.0
    for _ in range(80):
        pb200 = 0.5 * (lo + hi)
        if oil_rs(35, 150, 0.65, pb200, pb=2500, rsb=500, rsmethod='VELAR') < 200:
            lo = pb200
        else:
            hi = pb200
    comp = Completion(tid=2.992, length=5000, tht=150, bht=150)
    kw = dict(thp=2600, completion=comp, vlpmethod=method, well_type='oil', qt_stbpd=1000,
              gor=200, wc=0, api=35, gsg=0.65, sgsp=0.65)
    lean = fbhp(pb=2500, rsb=500, **kw)
    assert abs(lean - fbhp(pb=pb200, rsb=200, **kw)) < 0.01
    # and it is heavier than the oil that carries 500 scf/STB
    assert lean > fbhp(pb=2500, rsb=500, **{**kw, 'gor': 500}) + 50


@pytest.mark.parametrize('method', ['HB', 'WG', 'GRAY', 'BB'])
def test_oil_water_column_is_mass_over_volume(method):
    """Slow oil-water flow above the bubble point: gravity is total mass over total volume.

    Per STB of oil at water cut 0.5: mass = 350.51 (0.84985 + 1.07) + 0.0764 x 0.65 x 500 lb.
    Volume = (oil mass / oil density) + 5.6146 ft3 of water, the density from oil_deno.
    """
    comp = Completion(tid=2.992, length=100, tht=150, bht=150)
    p = 4000.0
    out = fbhp(thp=p, completion=comp, vlpmethod=method, well_type='oil', qt_stbpd=200, gor=500, wc=0.5,
               api=35, gsg=0.65, sgsp=0.65, pb=2500, rsb=500, wsg=1.07, return_profile=True)
    m_oil = 350.51 * 0.84985 + 0.0764 * 0.65 * 500
    rho_oil = oil_deno(p=p + 20, degf=150, rs=500, rsb=500, sg_g=0.65, sg_sp=0.65, pb=2500, api=35)
    volume = m_oil / rho_oil + 5.6146
    expected = (m_oil + 350.51 * 1.07) / volume * 100 / 144
    assert abs(sum(out['dp_gravity']) - expected) < 0.02


def test_oil_stream_gas_mass_is_the_same_dissolved_or_free():
    """Mass rate per STB of oil: 350.51 x 0.84985 + 0.0764 x 0.75 x 500 = 326.53 lb at any pressure."""
    from pyrestoolbox.nodal import nodal as n
    seen = []

    def gradient(s):
        seen.append(s['mflow_total'] * 86400 / s['qo_loc'])
        return 0.35, 0.0, 0.0, 1.0, 0

    n._segment_march_oil(100, 35, 0.75, 2.992, 0.0006, 9000, 150, 150, 1.07, 1000, 500, 0,
                         2500, 500, 0.65, 1.0, False, math.pi / 2, gradient)
    assert max(seen) - min(seen) < 1e-3  # 1e-9 MMscf/d floor on free gas
    assert abs(seen[0] - 326.53) < 0.1   # the march rounds the standard densities


# ---------------------------------------------------------------------------
# Vanishing liquid: every VLP method must approach its dry-gas answer
# continuously (a trace of water moved WG +62, Gray +10, BB up to +197 psi
# before _LOW_LIQ_LAMBDA), and BHP must not fall as liquid rises from zero.
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("method", ["HB", "WG", "GRAY", "BB"])
@pytest.mark.parametrize("injection", [False, True])
def test_vlp_trace_liquid_continuous_with_dry_gas(method, injection):
    comp = Completion(tid=2.441, length=5000, tht=80, bht=200, rough=0.0018)

    def bhp(qw):
        return fbhp(thp=1000, completion=comp, vlpmethod=method, well_type='gas',
                    qg_mmscfd=5, cgr=0, qw_bwpd=qw, oil_vis=0.5, api=50,
                    pr=3000, gsg=0.65, wsg=1.0, injection=injection)

    dry = bhp(0.0)
    assert abs(bhp(1e-9) - dry) < 0.01
    assert abs(bhp(1e-6) - dry) < 0.01
    if not injection:
        rates = [0.0, 1e-6, 1e-3, 0.1, 1.0, 10.0, 30.0]
        values = [bhp(q) for q in rates]
        for lo, hi in zip(values, values[1:]):
            assert hi >= lo - 0.05


# Critical (sonic) flow: Ek >= 1 on an accepted march step. Inputs from the netsolve
# BB downhill report (19 November 2026): THP 450 psia, 6000 ft at 5 deg below
# horizontal, 4.892 in tubing.
def _bb_down_injector(qt):
    seg = WellSegment(md=6000, id=4.892, deviation=85, roughness=0.0006)
    comp = Completion(segments=[seg], tht=100, bht=150)
    return fbhp(thp=450, completion=comp, vlpmethod='BB', well_type='oil', qt_stbpd=qt,
                gor=2000, wc=0.1, api=38, gsg=0.74, sgsp=0.72, pb=2800, rsb=900,
                wsg=1.07, injection=True)


def test_injector_critical_flow_raises():
    """The march used to run through Ek > 1 on the 0.1 floor and return BHPs from the
    choke pressure down to 1 psia (38.35 psia at 6048.5 STB/d). It now raises; rates
    below the choke are unchanged."""
    assert abs(_bb_down_injector(6000) - 97.270772) < 1e-5
    for qt in (6048.5, 9000):
        with pytest.raises(RuntimeError, match='critical'):
            _bb_down_injector(qt)


def test_fthp_injector_with_choked_low_bracket():
    """At THP 14.7 the injector chokes; fthp treats that end as zero BHP and solves
    (it used to fail to bracket)."""
    seg = WellSegment(md=6000, id=4.892, deviation=85, roughness=0.0006)
    comp = Completion(segments=[seg], tht=100, bht=150)
    kw = dict(vlpmethod='BB', well_type='oil', qt_stbpd=6000, gor=2000, wc=0.1, api=38,
              gsg=0.74, sgsp=0.72, pb=2800, rsb=900, injection=True)
    thp = fthp(200, comp, **kw)
    assert abs(fbhp(thp=thp, completion=comp, **kw) - 200) < 0.01


def test_producer_critical_flow_warns_once():
    """A gas producer below the critical exit THP warns and still returns the BHP;
    above it, no warning (critical exit THP about 170 psia here since the December 2026
    holdup refit, below 100 before). outflow_curve reports one summary warning."""
    import warnings
    comp = Completion(tid=1.995, length=10000, tht=100, bht=250)
    kw = dict(vlpmethod='HB', well_type='gas', cgr=10, qw_bwpd=10)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter('always')
        b50 = fbhp(thp=50, completion=comp, qg_mscfd=10000, **kw)
        b200 = fbhp(thp=200, completion=comp, qg_mscfd=10000, **kw)
    crit = [x for x in w if 'critical' in str(x.message)]
    assert len(crit) == 1
    assert abs(b50 - 1877.0424) < 1e-3 and abs(b200 - 1884.3923) < 1e-3
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter('always')
        outflow_curve(thp=100, completion=comp, rates=[2000, 8000, 15000, 25000], **kw)
    crit = [str(x.message) for x in w if 'critical' in str(x.message)]
    assert len(crit) == 1 and crit[0].startswith('3 of 4 ')   # 2 of 4 before the 2026-12 HB refit


@pytest.mark.parametrize('kw', [
    dict(sg=0.65, zmethod='HY', cmethod='SUT'),
    dict(sg=1.0, co2=0.4, zmethod='BNS', cmethod='BNS'),
    dict(sg=0.7, tc=380, pc=650),
])
def test_gas_inflow_uses_the_methods_of_its_gas_pvt(kw):
    """Inflow took composition from the GasPVT but always DAK with PMC, so inflow and
    lift of one operating point stood on different gases (-23% rate for 40% CO2 with BNS
    at 7000 psia)."""
    pvt = GasPVT(**kw)
    r = Reservoir(pr=7000, degf=220, k=5, h=60, re=1500, rw=0.35, S=2, D=0.0002)
    ipr = ipr_curve(r, well_type='gas', gas_pvt=pvt, n_points=5)
    for pwf, rate in zip(ipr['pwf'], ipr['rate']):
        want = float(gas_rate_radial(k=5, h=60, pr=7000, pwf=pwf, r_w=0.35, r_ext=1500,
                                     degf=220, S=2, D=0.0002, gas_pvt=pvt))
        assert abs(rate - want) <= 1e-9 * max(want, 1)


# Injectors: the reservoir takes fluid at a pwf above its own pressure. The producer's
# inflow was used until 3.10.5.
_INJ_TUBING = dict(tid=2.992, length=8000, tht=90, bht=200, rough=0.0006)


def _gas_injector(thp, metric=False, D=0.0, **kw):
    """4000 psia, 0.5 mD x 50 ft gas injector through 8000 ft of 2.992 in tubing."""
    if metric:
        c = Completion(tid=2.992 * 25.4, length=8000 * 0.3048, tht=(90 - 32) / 1.8,
                       bht=(200 - 32) / 1.8, rough=0.0006 * 25.4, metric=True)
        r = Reservoir(pr=4000 * PSI_TO_BAR, degf=(200 - 32) / 1.8, k=0.5, h=50 * 0.3048,
                      re=1500 * 0.3048, rw=0.35 * 0.3048, S=1, D=D / MSCF_TO_SM3, metric=True)
        thp = thp * PSI_TO_BAR
    else:
        c = Completion(**_INJ_TUBING)
        r = Reservoir(pr=4000, degf=200, k=0.5, h=50, re=1500, rw=0.35, S=1, D=D)
    return operating_point(thp, c, r, vlpmethod='BB', well_type='gas', injection=True,
                           metric=metric, **kw)


def _water_injector(thp, reservoir=None, metric=False, **kw):
    if metric:
        c = Completion(tid=2.992 * 25.4, length=8000 * 0.3048, tht=(90 - 32) / 1.8,
                       bht=(200 - 32) / 1.8, rough=0.0006 * 25.4, metric=True)
        r = Reservoir(pr=4000 * PSI_TO_BAR, degf=(200 - 32) / 1.8, k=30, h=50 * 0.3048,
                      re=1500 * 0.3048, rw=0.35 * 0.3048, S=1, metric=True)
        thp = thp * PSI_TO_BAR
    else:
        c = Completion(**_INJ_TUBING)
        r = reservoir or Reservoir(pr=4000, degf=200, k=30, h=50, re=1500, rw=0.35, S=1)
    kw = dict(dict(wc=1.0, wsg=1.03, uo=0.4, bo=1.02), **kw)
    return operating_point(thp, c, r, vlpmethod='BB', well_type='oil', injection=True,
                           metric=metric, **kw)


def test_gas_injector_operating_point_above_reservoir_pressure():
    """THP 5000 psia: a static column of some 5865 psia against 4000 psia in the reservoir.
    The producer's inflow gave rate 0, converged False."""
    from scipy.integrate import quad
    D = 1e-3
    res = _gas_injector(5000, D=D)
    assert res['converged'] and res['stable'] is None and len(res['crossings']) == 1
    q, pwf = res['rate'], res['bhp']
    static = fbhp(5000, Completion(**_INJ_TUBING), vlpmethod='BB', qg_mscfd=0, injection=True)
    assert 4000 < pwf < static
    # The tubing: BHP at the rate returned
    assert abs(fbhp(5000, Completion(**_INJ_TUBING), vlpmethod='BB', qg_mscfd=q, pr=4000,
                    injection=True) - pwf) < 1e-3
    # The reservoir, by its own arithmetic: k h dm = 1422 T q (ln(re/rw) - 0.75 + S + D q)
    dm, _ = quad(lambda p: 2 * p / (gas_z(p=p, sg=0.65, degf=200) * gas_ug(p=p, sg=0.65, degf=200)),
                 4000, pwf, epsrel=1e-10)
    lhs = 0.5 * 50 * dm
    rhs = 1422 * (200 + 459.67) * q * (np.log(1500 / 0.35) - 0.75 + 1 + D * q)
    assert abs(lhs / rhs - 1) < 1e-3


def test_gas_injector_without_the_pressure_takes_nothing():
    """THP 1000 psia: the column gives 1198 psia. The old result was 2909.5 Mscf/d (S = 0) at
    a pwf of 1180 psia, 2820 psi below reservoir pressure."""
    for thp in (1000, 2500):
        with pytest.warns(RuntimeWarning, match='the well takes no injection'):
            res = _gas_injector(thp)
        assert res['rate'] == 0 and res['bhp'] == 4000 and res['converged'] is False
        assert res['crossings'] == [] and res['stable'] is None
        assert res['ipr']['pwf'][0] == 4000 and res['ipr']['rate'][0] == 0


def test_injection_rate_rises_with_thp():
    for well, thps in ((_gas_injector, (3500, 4000, 4500, 5000)),
                       (_water_injector, (500, 1000, 2000, 3000))):
        res = [well(t) for t in thps]
        assert all(r['converged'] and r['bhp'] > 4000 for r in res)
        for a, b in zip(res, res[1:]):
            assert b['rate'] > a['rate'] > 0 and b['bhp'] > a['bhp']


def test_injector_curves_meet_at_the_operating_point():
    """The curves returned are the injection inflow and the lift curve that were solved."""
    for res in (_gas_injector(4500), _water_injector(1500)):
        ipr, vlp = res['ipr'], res['vlp']
        assert ipr['pwf'][0] == 4000 and ipr['rate'][0] == 0
        assert np.all(np.diff(ipr['pwf']) > 0) and np.all(np.diff(ipr['rate']) > 0)
        assert ipr['pwf'][-1] > res['bhp'] and ipr['rate'][-1] > res['rate']
        assert abs(np.interp(res['bhp'], ipr['pwf'], ipr['rate']) / res['rate'] - 1) < 2e-3
        assert abs(np.interp(res['rate'], vlp['rate'], vlp['bhp']) - res['bhp']) < 0.5


def test_water_injector_inflow_is_linear():
    """q = 0.00708 k h (pwf - pr) / (uo bo (ln(re/rw) - 0.75 + S)), also below a bubble
    point: Vogel's curve has no meaning above reservoir pressure. The old code raised
    RuntimeError here with wc just below 1, and ValueError at 1."""
    res = _water_injector(1000)
    j = 0.00708 * 30 * 50 / (0.4 * 1.02 * (np.log(1500 / 0.35) - 0.75 + 1))
    assert res['converged'] and res['bhp'] > 4000 and res['wc'] == 1.0
    assert abs(res['rate'] / (j * (res['bhp'] - 4000)) - 1) < 1e-6
    kw = dict(vlpmethod='BB', well_type='oil', wc=1.0, wsg=1.03, injection=True)
    assert abs(fbhp(1000, Completion(**_INJ_TUBING), qt_stbpd=res['rate'], **kw)
               - res['bhp']) < 1e-3


def test_oil_injector_takes_its_properties_from_the_oil_pvt():
    pvt = OilPVT(api=35, sg_sp=0.65, pb=4500, rsb=900)   # above reservoir pressure
    res = _water_injector(2500, wc=0.0, gor=100, oil_pvt=pvt, uo=99.0, bo=99.0)
    rs = pvt.rs(4000, 200)
    j = 0.00708 * 30 * 50 / (pvt.viscosity(4000, 200, rs=rs) * pvt.bo(4000, 200, rs=rs)
                             * (np.log(1500 / 0.35) - 0.75 + 1))
    assert res['converged'] and res['bhp'] > 4000
    assert abs(res['rate'] / (j * (res['bhp'] - 4000)) - 1) < 1e-6
    with pytest.raises(ValueError, match='leave oil_pvt out'):
        _water_injector(2500, oil_pvt=pvt)


def test_injector_metric_equals_field():
    for well, thp, q_conv in ((_gas_injector, 5000, MSCF_TO_SM3), (_water_injector, 1000, STB_TO_SM3)):
        kw = dict(D=1e-3) if well is _gas_injector else {}
        f, m = well(thp, **kw), well(thp, metric=True, **kw)
        assert f['bhp'] > 4000 and m['converged']
        assert abs(m['rate'] / (f['rate'] * q_conv) - 1) < 1e-5
        assert abs(m['bhp'] / (f['bhp'] * PSI_TO_BAR) - 1) < 1e-6
        assert abs(m['ipr']['rate'][-1] / (f['ipr']['rate'][-1] * q_conv) - 1) < 1e-5
        assert abs(m['ipr']['pwf'][0] / (4000 * PSI_TO_BAR) - 1) < 1e-9
        assert abs(m['crossings'][0]['rate'] - m['rate']) < 1e-9
    with pytest.warns(RuntimeWarning, match='takes no injection'):
        m = _gas_injector(1000, metric=True)
    assert m['rate'] == 0 and abs(m['bhp'] / (4000 * PSI_TO_BAR) - 1) < 1e-9


def test_injector_limited_by_critical_flow_in_the_tubing():
    """The well of _bb_down_injector passes no more than some 6048 STB/d, at a BHP of about
    51 psia. A reservoir that would take that rate at a lower pressure has no operating
    point; one at 100 psia has."""
    c = Completion(segments=[WellSegment(md=6000, id=4.892, deviation=85, roughness=0.0006)],
                   tht=100, bht=150)
    kw = dict(vlpmethod='BB', well_type='oil', gor=2000, wc=0.1, api=38, gsg=0.74, sgsp=0.72,
              pb=2800, rsb=900, wsg=1.07, injection=True)

    def well(pr):
        return operating_point(450, c, Reservoir(pr=pr, degf=150, k=30000, h=50, re=1500, rw=0.35),
                               **kw)
    res = well(100)
    assert res['converged'] and res['bhp'] > 100 and res['rate'] < 6048.5
    with pytest.warns(RuntimeWarning, match='critical flow'):
        res = well(20)
    assert res['rate'] == 0 and res['converged'] is False


# ---------------------------------------------------------------------------
# Method options: iftmethod, hbcharts, uusmethod (docs/correlation_fits.rst)
# ---------------------------------------------------------------------------

_OPTION_WELLS = [
    dict(well_type='oil', thp=200, qt_stbpd=1500, gor=700, wc=0.3, pb=2500, rsb=500, api=33),
    dict(well_type='gas', thp=600, qg_mscfd=4000, cgr=60, qw_bwpd=20, pr=5000, api=50),
]


@pytest.mark.parametrize('vlp', ['HB', 'WG', 'GRAY', 'BB'])
@pytest.mark.parametrize('well', _OPTION_WELLS, ids=['oil', 'gas'])
def test_method_options_reach_the_march(vlp, well):
    """Each option moves the BHP where its relationship is used and nowhere else."""
    c = Completion(tid=2.441, length=9000, tht=90, bht=220)
    base = fbhp(completion=c, vlpmethod=vlp, **well)
    assert fbhp(completion=c, vlpmethod=vlp, iftmethod='DENS', hbcharts='CURVES',
                uusmethod='STAN', **well) == base
    assert abs(fbhp(completion=c, vlpmethod=vlp, iftmethod='AM', **well) - base) > 1e-3
    assert (fbhp(completion=c, vlpmethod=vlp, hbcharts='POLY', **well) != base) == (vlp == 'HB')


def test_uusmethod_comes_from_the_oil_pvt_unless_given():
    from pyrestoolbox import oil
    c = Completion(tid=2.441, length=9000, tht=90, bht=220)
    kw = dict(thp=1500, completion=c, vlpmethod='BB', well_type='oil', qt_stbpd=3000, gor=400, wc=0)
    pvt = {m: oil.OilPVT(api=33, sg_sp=0.75, pb=1800, rsb=400, uusmethod=m) for m in ('STAN', 'PF')}
    stan, pf = (fbhp(oil_pvt=pvt[m], **kw) for m in ('STAN', 'PF'))
    assert pf > stan + 0.1
    assert fbhp(oil_pvt=pvt['PF'], uusmethod='STAN', **kw) == stan
    assert fbhp(oil_pvt=pvt['STAN'], uusmethod='PF', **kw) == pf


def test_method_options_rust_equals_python():
    """All eight combinations of the options, oil and gas."""
    from pyrestoolbox.nodal import nodal as nd
    from pyrestoolbox._accelerator import RUST_AVAILABLE
    if not RUST_AVAILABLE:
        pytest.skip('no Rust extension')
    oil = dict(thp=1500., api=33., gsg=.75, tid=2.441, rough=.0006, length=7000., tht=90., bht=220.,
               wsg=1.05, qt_stbpd=2500., gor=600., wc=.3, pb=2600., rsb=500., sgsp=.75, rsb_scale=1.,
               injection=False, theta=1.5, vis_frac=1., rsb_frac=1.)
    gas = dict(thp=800., api=50., gsg=.7, tid=2.441, rough=.0006, length=7000., tht=90., bht=220.,
               wsg=1.05, qg_mmscfd=4., cgr=60., qw_bwpd=30., oil_vis=1., pr=5000.,
               injection=False, theta=1.5)
    for options in range(8):
        for fn, kw in ((nd._hb_fbhp_oil, oil), (nd._hb_fbhp_gas, gas)):
            rust, py = fn(options=options, **kw)[0], fn._python_fn(options=options, **kw)[0]
            assert abs(rust / py - 1) < 1e-12, options


@pytest.mark.parametrize('kw', [dict(iftmethod='X'), dict(hbcharts='X'), dict(uusmethod='X')])
def test_method_options_refuse_unknown_names(kw):
    c = Completion(tid=2.441, length=9000, tht=90, bht=220)
    with pytest.raises(ValueError):
        fbhp(completion=c, vlpmethod='HB', **_OPTION_WELLS[0], **kw)


def test_earlier_methods_keep_their_released_values():
    """The options are the formulas of 3.10.3: values computed with that version's code."""
    from pyrestoolbox.nodal import nodal as nd
    from pyrestoolbox import oil
    for (api, t, rs), ref in {
            (35, 150, 100): 18.021295886907318,
            (35, 150, 280): 11.303216635773342,
            (35, 150, 281): 9.968309811239928,
            (45, 80, 900): 2.730623556032759}.items():
        assert abs(nd._gas_oil_ift_am(api, t, rs) - ref) < 1e-10
    for state, ref in {
            (5.0, 20.0, 40.0, 0.01, 1500.0): 0.28703231465614265,
            (0.2, 60.0, 30.0, 0.003, 800.0): 0.026368711032214737,
            (1.0, 300.0, 30.0, 1.0, 3000.0): 0.3264659591584645}.items():
        assert abs(nd._hb_chart_holdup(*state, options=nd._OPT_HB_POLY) - ref) < 1e-12
    for (p, api, t, pb, rs), ref in {
            (5000, 35, 200, 2500, 500): 0.7136874940450444,
            (9000, 55, 280, 3500, 4000): 0.25222191614992406,
            (3000, 20, 120, 500, 60): 30.14358983504792}.items():
        assert abs(oil.oil_viso(p=p, api=api, degf=t, pb=pb, rs=rs, uusmethod='PF') - ref) < 1e-10


def test_density_difference_ift_against_measured_methane_pentane():
    """Satherley et al. (2017): liquid and gas density (g/cc) and tension (mN/m), scaled from
    pure pentane (0.6055 g/cc, 13.85 mN/m)."""
    from pyrestoolbox.nodal import nodal as nd
    data = [(0.5944, 0.0167, 12.0), (0.5810, 0.0272, 10.13), (0.5588, 0.0400, 7.61),
            (0.5331, 0.0593, 5.37), (0.5018, 0.0862, 3.26), (0.4663, 0.1160, 1.68),
            (0.4315, 0.1514, 0.761)]
    for rho_l, rho_g, sigma in data:
        assert abs(13.85 * ((rho_l - rho_g) / 0.6055) ** nd._IFT_DENS_EXP - sigma) < 0.45


def test_gas_oil_ift_falls_smoothly_to_its_floor():
    """The dead-oil tension at no gas, falling with pressure and never rising from the floor,
    also where Standing's Rs passes the range of the density correlation."""
    import numpy as np
    from pyrestoolbox.nodal import nodal as nd
    for api, t, sg in ((30, 200, 0.7), (45, 70, 0.56), (65, 70, 0.56), (75, 150, 1.0)):
        tc, pc = nd._sutton_tc_pc(sg)
        sigma = []
        for p in np.r_[14.7, np.arange(100, 15001, 100)]:
            z = nd._z_factor(sg, t, p, tc=tc, pc=pc)
            rho_g = nd._MW_AIR * sg * p / (z * nd._R_GAS * (t + 459.67))
            sigma.append(nd._condensate_ift(api, 141.5 / (api + 131.5), sg, t, p,
                                            nd._standing_rs(sg, p, t, api), rho_g, 0))
        assert np.all(np.isfinite(sigma)) and np.all(np.diff(sigma) <= 1e-9) and sigma[-1] == 1.0
        assert abs(sigma[0] / nd._dead_oil_ift(api, t) - 1) < 0.02
