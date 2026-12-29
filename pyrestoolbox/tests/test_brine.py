#!/usr/bin/env python3
"""
Validation tests for brine module.
Run with: PYTHONPATH=/home/mark/projects python3 -m pytest tests/ -v
Or standalone: PYTHONPATH=/home/mark/projects python3 tests/test_brine.py
"""

import sys
import os
import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..'))
import pyrestoolbox.brine as brine

# =============================================================================
# CH4-Saturated Brine Tests (Spivey correlation)
# =============================================================================

def test_brine_props_freshwater():
    """Freshwater properties at moderate conditions"""
    bw, lden, visw, cw, rsw = brine.brine_props(p=3000, degf=200, wt=0, ch4_sat=0)
    assert 0.98 < bw < 1.15, f"Bw = {bw}, outside expected range"
    assert 0.9 < lden < 1.1, f"Brine density SG = {lden}, outside expected range"
    assert 0.1 < visw < 2.0, f"Brine viscosity = {visw} cP, outside expected range"
    assert isinstance(cw, list) and len(cw) == 2, f"Cw should be [usat, sat] list, got {cw}"
    assert all(0 < abs(c) < 0.001 for c in cw), f"Brine compressibility = {cw}, outside expected range"
    assert cw[1] >= cw[0], f"Saturated Cw ({cw[1]}) should be >= undersaturated ({cw[0]})"
    assert rsw >= 0, f"Brine gas solubility should be non-negative"

def test_brine_props_saline():
    """Saline brine properties"""
    bw, lden, visw, cw, rsw = brine.brine_props(p=3000, degf=200, wt=10, ch4_sat=0)
    # Saline brine should be denser than freshwater
    bw_fw, lden_fw, *_ = brine.brine_props(p=3000, degf=200, wt=0, ch4_sat=0)
    assert lden > lden_fw, f"Saline brine ({lden}) should be denser than freshwater ({lden_fw})"
    # Saline brine should be more viscous
    assert visw > 0, "Viscosity should be positive"

def test_brine_props_ch4_saturated():
    """Methane-saturated brine"""
    bw, lden, visw, cw, rsw = brine.brine_props(p=3000, degf=200, wt=0, ch4_sat=1.0)
    bw_dry, _, _, _, rsw_dry = brine.brine_props(p=3000, degf=200, wt=0, ch4_sat=0.0)
    assert rsw > rsw_dry, "CH4-saturated brine should have higher Rsw"
    assert bw > bw_dry * 0.99, "CH4-saturated Bw should be >= dry brine Bw"

def test_brine_bw_increases_with_temp():
    """Bw should generally increase with temperature"""
    bw_low, _, _, _, _ = brine.brine_props(p=3000, degf=100, wt=0, ch4_sat=0)
    bw_high, _, _, _, _ = brine.brine_props(p=3000, degf=300, wt=0, ch4_sat=0)
    assert bw_high > bw_low, f"Bw should increase with T: Bw(100)={bw_low}, Bw(300)={bw_high}"

def test_brine_viscosity_decreases_with_temp():
    """Brine viscosity should decrease with temperature"""
    _, _, vis_low, _, _ = brine.brine_props(p=3000, degf=100, wt=0, ch4_sat=0)
    _, _, vis_high, _, _ = brine.brine_props(p=3000, degf=300, wt=0, ch4_sat=0)
    assert vis_high < vis_low, f"Viscosity should decrease with T: vis(100)={vis_low}, vis(300)={vis_high}"

# =============================================================================
# CO2-Brine Mixture Tests (Spycher-Pruess)
# =============================================================================

def test_co2_brine_basic():
    """Basic CO2-brine mixture at moderate conditions"""
    mix = brine.CO2_Brine_Mixture(pres=200, temp=80, ppm=0, metric=True)
    assert 0 < mix.x[0] < 0.05, f"xCO2 = {mix.x[0]}, outside expected range"
    assert 0.95 < mix.y[0] <= 1.0, f"yCO2 = {mix.y[0]}, outside expected range"
    assert mix.rhoGas > 0, "Gas density should be positive"
    assert mix.bDen[0] > 0.9, f"CO2-laden brine density = {mix.bDen[0]}"

def test_co2_brine_field_units():
    """CO2-brine in field units"""
    mix = brine.CO2_Brine_Mixture(pres=5000, temp=275, ppm=30000, metric=False)
    assert 0 < mix.x[0] < 0.05
    assert mix.Rs > 0, f"Rs should be positive, got {mix.Rs}"
    assert mix.bw[0] > 1.0, f"Bw should be > 1.0 for CO2-laden brine"

def test_co2_brine_xco2_increases_with_pressure():
    """CO2 solubility should increase with pressure"""
    mix_low = brine.CO2_Brine_Mixture(pres=50, temp=80, ppm=0, metric=True)
    mix_high = brine.CO2_Brine_Mixture(pres=300, temp=80, ppm=0, metric=True)
    assert mix_high.x[0] > mix_low.x[0], \
        f"xCO2 should increase with P: xCO2(50)={mix_low.x[0]}, xCO2(300)={mix_high.x[0]}"

def test_co2_brine_salt_reduces_solubility():
    """Salt should reduce CO2 solubility (salting out)"""
    mix_fresh = brine.CO2_Brine_Mixture(pres=200, temp=80, ppm=0, metric=True)
    mix_saline = brine.CO2_Brine_Mixture(pres=200, temp=80, ppm=100000, metric=True)
    assert mix_saline.x[0] < mix_fresh.x[0], \
        f"Salt should reduce xCO2: fresh={mix_fresh.x[0]}, saline={mix_saline.x[0]}"


@pytest.mark.parametrize('temp', [25, 60, 95])
@pytest.mark.parametrize('ppm', [28400, 100000, 200000])
def test_co2_brine_molality_salting_sp2010_eq18(monkeypatch, temp, ppm):
    """Spycher & Pruess (2010) Eq. 18 on the molality scale: at equal CO2 gas
    fugacity and dilute CO2, m_CO2(fresh) / m_CO2(brine) = exp(2*lambda*m +
    xi*m^2). The mole-fraction prefactor must count Na+ and Cl- (1 + 2m/55.508);
    the old (1 + m/55.508) broke this by 0.9-6.7% over this grid. Python path,
    which exposes the gas fugacity coefficient."""
    from pyrestoolbox.brine import brine as bmod
    monkeypatch.setattr(bmod, '_RUST_AVAILABLE', False)

    def m_over_f(ppm_):
        s = brine.CO2_Brine_Mixture(pres=2.0, temp=temp, ppm=ppm_, metric=True)
        m_co2 = s.x[0] * (bmod.CONMOLA + 2 * s.molaL) / (1 - s.x[0])   # Eq B-6
        return m_co2 / (s.fugPi[0] * s.y[0] * s.pBar), s.molaL

    r_fresh, _ = m_over_f(0)
    r_brine, m = m_over_f(ppm)
    tk = temp + 273.15
    lam = 0.0002217 * tk + 1.074 / tk + 2648.0 / tk ** 2     # Eq 19, Table 1
    xi = 0.000013 * tk - 20.12 / tk + 5259.0 / tk ** 2
    # residual at 2 bar is the finite-CO2 term, <= 7e-4 on this grid
    assert abs(r_fresh / r_brine / np.exp(2 * lam * m + xi * m * m) - 1) < 1.5e-3


def test_co2_brine_saline_rust_python_parity(monkeypatch):
    """The Eq. 18 salt prefactor lives in both paths; saline Rs must agree."""
    from pyrestoolbox.brine import brine as bmod
    if not bmod._RUST_AVAILABLE:
        pytest.skip("Rust extension not available")
    rust = brine.CO2_Brine_Mixture(pres=200, temp=80, ppm=150000, metric=True)
    monkeypatch.setattr(bmod, '_RUST_AVAILABLE', False)
    py = brine.CO2_Brine_Mixture(pres=200, temp=80, ppm=150000, metric=True)
    assert abs(rust.x[0] / py.x[0] - 1) < 1e-6
    assert np.allclose(np.asarray(rust.Rs), np.asarray(py.Rs), rtol=1e-6, atol=0)

def test_co2_brine_density_greater_than_pure():
    """CO2-laden brine should be denser than pure brine"""
    mix = brine.CO2_Brine_Mixture(pres=200, temp=80, ppm=0, metric=True)
    assert mix.bDen[0] >= mix.bDen[1] * 0.99, \
        f"CO2-laden density ({mix.bDen[0]}) should be >= pure brine ({mix.bDen[1]})"

def test_co2_brine_viscosity_positive():
    """Brine viscosity should be positive"""
    mix = brine.CO2_Brine_Mixture(pres=200, temp=80, ppm=0, metric=True)
    assert mix.bVis[0] > 0, f"CO2-laden viscosity should be positive"
    assert mix.bVis[1] > 0, f"Pure brine viscosity should be positive"

def test_co2_brine_saturated_compressibility():
    """Saturated compressibility calculation"""
    mix = brine.CO2_Brine_Mixture(pres=200, temp=80, ppm=0, metric=True, cw_sat=True)
    assert mix.Cf_sat is not None, "Cf_sat should be calculated when cw_sat=True"
    assert mix.Cf_sat > 0, f"Saturated compressibility should be positive, got {mix.Cf_sat}"

def test_co2_brine_cw_sat_no_state_leak():
    """cw_sat pre-pass must not leave stale state behind in the real solve.

    The cw_sat=True path solves once at pBar + 0.5 first. That pre-pass can flip
    the CO2-rich root class and leave the repeat flag set, which used to make the
    real solve skip its K-value/mixing-rule/cubic block and reuse a stale molar
    volume (74.65 instead of 167.73 cm3/mol at 72 bar / 32.35 degC).
    """
    plain = brine.CO2_Brine_Mixture(pres=72.0, temp=32.35, ppm=0, metric=True)
    with_cw = brine.CO2_Brine_Mixture(pres=72.0, temp=32.35, ppm=0, metric=True,
                                      cw_sat=True)
    assert abs(with_cw.MolarVol / plain.MolarVol - 1) < 1e-9, \
        f"MolarVol differs: cw_sat={with_cw.MolarVol}, plain={plain.MolarVol}"
    assert abs(with_cw.y[1] / plain.y[1] - 1) < 1e-9, \
        f"Gas water content differs: cw_sat={with_cw.y[1]}, plain={plain.y[1]}"
    assert abs(with_cw.x[0] / plain.x[0] - 1) < 1e-9, \
        f"xCO2 differs: cw_sat={with_cw.x[0]}, plain={plain.x[0]}"

def test_co2_brine_liquid_root_kvalues_consistent():
    """Below 31 degC and above CO2 Psat the liquid-CO2 K-value set must be used.

    K_CO2 is evaluated before the cubic that decides the root class, so the block
    has to repeat once the cubic reports liquid CO2. Without that repeat the
    liquid K0 set (Spycher & Pruess 2010 Table 2, footnote b) is unreachable.
    """
    mix = brine.CO2_Brine_Mixture(pres=50, temp=12, ppm=0, metric=True)
    assert mix.CO2_sat is True, "Liquid CO2 expected at 50 bar / 12 degC"
    assert mix.MolarVol < 100, \
        f"Liquid CO2 molar volume expected, got {mix.MolarVol} cm3/gmol"
    assert 0 < mix.y[1] < 0.01, f"Gas water content {mix.y[1]} outside range"
    assert 0 < mix.x[0] < 0.05, f"xCO2 {mix.x[0]} outside range"

def test_co2_brine_converged_flag():
    """Converged flag should be True for well-behaved inputs"""
    mix = brine.CO2_Brine_Mixture(pres=200, temp=80, ppm=0, metric=True)
    assert mix.converged is True, "Spycher iteration should converge at 200 bar / 80 C"


def test_sw_framework_and_salinity_method_exposed():
    """SoreideWhitson should accept framework + salinity_method kwargs and store them."""
    mix = brine.SoreideWhitson(pres=200, temp=80, ppm=30000, y_CO2=1.0,
                               metric=True, framework='default',
                               salinity_method='gamma_phi')
    assert mix.framework == 'default'
    assert mix.salinity_method == 'gamma_phi'


def test_sw_accepts_legacy_framework_aliases():
    """'dropin' (pre-3.7.5 name of the default framework) still maps to
    'default'. 'mc3' and its legacy name 'proposed' were removed in 3.10.0
    (no procedure-1 fit) and must raise rather than fall back silently."""
    kwargs = dict(pres=200, temp=80, ppm=30000, y_CO2=1.0, metric=True,
                  salinity_method='gamma_phi')
    legacy = brine.SoreideWhitson(framework='dropin', **kwargs)
    current = brine.SoreideWhitson(framework='default', **kwargs)
    assert legacy.framework == 'default'
    assert legacy.Rs_total == current.Rs_total
    for removed in ('mc3', 'proposed'):
        with pytest.raises(ValueError, match='removed in pyrestoolbox 3.10.0'):
            brine.SoreideWhitson(framework=removed, **kwargs)


def test_sw_rejects_invalid_framework():
    import pytest
    with pytest.raises(ValueError, match='framework'):
        brine.SoreideWhitson(pres=200, temp=80, ppm=0, metric=True, framework='bogus')


def test_sw_rejects_invalid_salinity_method():
    import pytest
    with pytest.raises(ValueError, match='salinity_method'):
        brine.SoreideWhitson(pres=200, temp=80, ppm=0, metric=True,
                             salinity_method='bogus')


def test_brine_props_rejects_both_wt_and_ppm():
    import pytest
    with pytest.raises(ValueError, match='not both'):
        brine.brine_props(p=3000, degf=200, wt=5.0, ppm=50000)


def test_co2_brine_rejects_both_wt_and_ppm():
    import pytest
    with pytest.raises(ValueError, match='not both'):
        brine.CO2_Brine_Mixture(pres=200, temp=80, wt=5.0, ppm=50000, metric=True)


def test_sw_rejects_both_wt_and_ppm():
    import pytest
    with pytest.raises(ValueError, match='not both'):
        brine.SoreideWhitson(pres=200, temp=80, wt=5.0, ppm=50000, metric=True)

# =============================================================================
# Regression baselines
# =============================================================================

# Hard-coded regression baselines - frozen reference values
# If any of these change, it means a code modification has altered computational results.
# Do NOT update these values without explicit review and approval.
# Frozen baselines captured 2026-02-27
_FROZEN_BASELINES = {
    'bw_3000_200_fresh': 1.027589195773527,
    'lden_3000_200_fresh': 0.972276768415092,
    # RE-PINNED 3.7.3: the gas-free viscosity base moved from Mao-Duan to
    # IAPWS-2008 water x ion-additive Jones-Dole salt ratio x Kestin's measured
    # pressure factor. This is freshwater, so the +0.069% here is the WATER leg
    # alone (0.30791821315761636 before). Brine cases move more - up to 1.36%.
    'visw_3000_200_fresh': 0.308131761431705,
    'cw_3000_200_fresh': 3.0887176266534516e-06,
    'co2_xco2_200_80': 0.02036714644979853,
    'co2_rs_200_80': 26.169293981508943,  # 3.8.0: g/cm3->kg/m3 factor 1000 (was 998.98), +0.106%
}

def test_regression_brine_freshwater():
    bw, lden, visw, cw, rsw = brine.brine_props(p=3000, degf=200, wt=0, ch4_sat=0)
    assert abs(bw - _FROZEN_BASELINES['bw_3000_200_fresh']) / _FROZEN_BASELINES['bw_3000_200_fresh'] < 1e-8, \
        f"Brine Bw changed: {bw} vs frozen {_FROZEN_BASELINES['bw_3000_200_fresh']}"
    assert abs(lden - _FROZEN_BASELINES['lden_3000_200_fresh']) / _FROZEN_BASELINES['lden_3000_200_fresh'] < 1e-8, \
        f"Brine density changed: {lden} vs frozen {_FROZEN_BASELINES['lden_3000_200_fresh']}"
    assert abs(visw - _FROZEN_BASELINES['visw_3000_200_fresh']) / _FROZEN_BASELINES['visw_3000_200_fresh'] < 1e-8, \
        f"Brine viscosity changed: {visw} vs frozen {_FROZEN_BASELINES['visw_3000_200_fresh']}"
    assert isinstance(cw, list) and len(cw) == 2, f"Cw should be [usat, sat] list, got {cw}"

def test_regression_co2_xco2():
    mix = brine.CO2_Brine_Mixture(pres=200, temp=80, ppm=0, metric=True)
    expected = _FROZEN_BASELINES['co2_xco2_200_80']
    assert abs(mix.x[0] - expected) / expected < 1e-6, \
        f"CO2 xCO2 changed: {mix.x[0]} vs frozen {expected}"

def test_regression_co2_rs():
    """CO2 brine Rs must match frozen baseline"""
    mix = brine.CO2_Brine_Mixture(pres=200, temp=80, ppm=0, metric=True)
    expected = _FROZEN_BASELINES['co2_rs_200_80']
    assert abs(mix.Rs - expected) / expected < 1e-6, \
        f"CO2 Rs changed: {mix.Rs} vs frozen {expected}"


# =============================================================================
# make_pvtw_table Tests
# =============================================================================

def test_make_pvtw_table_basic():
    """Result has expected keys and correct row count"""
    result = brine.make_pvtw_table(pi=3000, degf=200, wt=0, ch4_sat=0, nrows=10)
    expected_keys = {'table', 'pref', 'bw_ref', 'cw_ref', 'visw_ref', 'rsw_ref', 'den_ref'}
    assert expected_keys == set(result.keys()), f"Missing keys: {expected_keys - set(result.keys())}"
    # nrows=10 plus pi if not already in grid
    assert len(result['table']) >= 10, f"Expected at least 10 rows, got {len(result['table'])}"
    assert result['pref'] == 3000, f"pref should be 3000, got {result['pref']}"

def test_make_pvtw_table_bw_range():
    """Bw values should be in reasonable range (0.9 - 1.2)"""
    result = brine.make_pvtw_table(pi=3000, degf=200, wt=0, ch4_sat=0)
    bw_vals = result['table']['Bw (rb/stb)'].values
    assert all(0.9 < bw < 1.2 for bw in bw_vals), f"Bw values outside 0.9-1.2: {bw_vals}"

def test_make_pvtw_table_ref_vs_direct():
    """Reference properties should match direct brine_props() call"""
    pi, degf, wt, ch4_sat = 3000, 200, 5, 0.5
    result = brine.make_pvtw_table(pi=pi, degf=degf, wt=wt, ch4_sat=ch4_sat)
    bw, lden, visw, cw, rsw = brine.brine_props(p=pi, degf=degf, wt=wt, ch4_sat=ch4_sat)
    assert abs(result['bw_ref'] - bw) < 1e-10, f"bw_ref mismatch: {result['bw_ref']} vs {bw}"
    assert abs(result['den_ref'] - lden) < 1e-10, f"den_ref mismatch"
    assert abs(result['visw_ref'] - visw) < 1e-10, f"visw_ref mismatch"
    assert isinstance(result['cw_ref'], list) and len(result['cw_ref']) == 2, "cw_ref should be [usat, sat] list"
    assert abs(result['cw_ref'][0] - cw[0]) < 1e-10, f"cw_ref[0] mismatch"
    assert abs(result['cw_ref'][1] - cw[1]) < 1e-10, f"cw_ref[1] mismatch"
    assert abs(result['rsw_ref'] - rsw) < 1e-10, f"rsw_ref mismatch"

def test_make_pvtw_table_pi_included():
    """pi should appear in the pressure grid"""
    pi = 3333
    result = brine.make_pvtw_table(pi=pi, degf=200, wt=0, ch4_sat=0)
    pressures = result['table']['Pressure (psia)'].values
    assert pi in pressures, f"pi={pi} not found in pressure grid: {pressures}"

def test_make_pvtw_table_saline():
    """Saline brine density should be greater than freshwater density"""
    result_fresh = brine.make_pvtw_table(pi=3000, degf=200, wt=0, ch4_sat=0)
    result_saline = brine.make_pvtw_table(pi=3000, degf=200, wt=10, ch4_sat=0)
    assert result_saline['den_ref'] > result_fresh['den_ref'], \
        f"Saline density ({result_saline['den_ref']}) should exceed freshwater ({result_fresh['den_ref']})"

# =============================================================================
# SoreideWhitson Tests
# =============================================================================

def test_soreide_whitson_pure_co2():
    """SoreideWhitson with pure CO2 should produce positive density, viscosity, and Rs"""
    mix = brine.SoreideWhitson(pres=5000, temp=275, ppm=30000, y_CO2=1.0, metric=False)
    # Density: gas-saturated should be greater than gas-free (CO2 increases brine density)
    assert mix.bDen[0] > mix.bDen[1], f"CO2-saturated density {mix.bDen[0]} should exceed gas-free {mix.bDen[1]}"
    # Viscosity: gas-saturated should be greater than gas-free (CO2 increases viscosity)
    assert mix.bVis[0] > mix.bVis[1], f"CO2-saturated viscosity {mix.bVis[0]} should exceed gas-free {mix.bVis[1]}"
    # Rs should be positive
    assert mix.Rs_total > 0, f"Rs_total should be positive, got {mix.Rs_total}"
    # Bw should be > 1 (dissolved gas expands brine)
    assert mix.bw[0] > 1.0, f"Gas-saturated Bw should exceed 1.0, got {mix.bw[0]}"
    # x should have CO2 key with positive value
    assert 'CO2' in mix.x, f"x should contain CO2, got {mix.x}"
    assert mix.x['CO2'] > 0, f"xCO2 should be positive, got {mix.x['CO2']}"


def test_soreide_whitson_pure_ch4():
    """SoreideWhitson with pure CH4 should produce physically reasonable results"""
    mix = brine.SoreideWhitson(pres=5000, temp=275, ppm=30000, y_CO2=0, sg=0.554, metric=False)
    # CH4 decreases brine density
    assert mix.bDen[0] < mix.bDen[1], f"CH4-saturated density {mix.bDen[0]} should be less than gas-free {mix.bDen[1]}"
    # Rs should be positive
    assert mix.Rs_total > 0, f"Rs_total should be positive, got {mix.Rs_total}"
    # Should contain CH4 in dissolved gases
    assert 'CH4' in mix.x, f"x should contain CH4, got {mix.x}"


def test_soreide_whitson_mixed_gas():
    """SoreideWhitson with mixed gas should return per-gas details"""
    mix = brine.SoreideWhitson(pres=200, temp=80, ppm=10000, y_CO2=0.1, y_H2S=0.05, sg=0.7, metric=True)
    # Should have multiple gases in results
    assert len(mix.x) >= 2, f"Should have at least 2 dissolved gases, got {len(mix.x)}"
    assert len(mix.Rs) >= 2, f"Should have at least 2 Rs entries, got {len(mix.Rs)}"
    # Gas composition should be normalized
    total_y = sum(mix.gas_comp.values())
    assert abs(total_y - 1.0) < 1e-10, f"Gas composition should sum to 1.0, got {total_y}"
    # All densities should be positive
    for d in mix.bDen:
        assert d > 0, f"All densities should be positive, got {mix.bDen}"


def test_soreide_whitson_bad_gas_fractions():
    """SoreideWhitson should raise ValueError if non-HC fractions exceed 1.0"""
    try:
        brine.SoreideWhitson(pres=200, temp=80, y_CO2=0.6, y_H2S=0.5, metric=True)
        assert False, "Expected ValueError for fractions > 1.0"
    except ValueError:
        pass


def test_soreide_whitson_rejects_out_of_range_fraction():
    """Each dry-gas fraction is guarded on its own (input-guard parity with the
    brine_gas reference code): a negative fraction must not pass because the
    sum of the four still lands inside [0, 1]."""
    import pytest
    with pytest.raises(ValueError, match='y_H2S must be between 0 and 1'):
        brine.SoreideWhitson(pres=200, temp=80, y_CO2=0.9, y_H2S=-0.5, metric=True)
    with pytest.raises(ValueError, match='y_N2 must be between 0 and 1'):
        brine.SoreideWhitson(pres=200, temp=80, y_N2=1.2, metric=True)
    # The boundary values are legal.
    brine.SoreideWhitson(pres=200, temp=80, y_CO2=1.0, metric=True)
    brine.SoreideWhitson(pres=200, temp=80, y_CO2=0.0, metric=True)


def test_garcia_density_no_singularity_at_xco2_one():
    """Garcia mixing rule (Eq 18) should produce finite density as xCO2 -> 1.

    The original formulation had 1/(1-xCO2) in both numerator and denominator
    and went to NaN/Inf as xCO2 approached 1. The algebraic reformulation
    (multiply top/bot by xNotCO2*MwB) gives the same answer for low xCO2 and
    a finite mathematical limit at xCO2 = 1.
    """
    import numpy as np
    MwB = 18.015        # MW water (g/mol)
    MwG = 44.01         # MW CO2
    rho_brine = 1.0     # g/cm3, pure brine density
    vPhi = 35.0         # cm3/mol, partial molar volume

    def old_form(xCO2):
        xNotCO2 = 1.0 - xCO2
        xRat = xCO2 / xNotCO2
        mRat = MwG / MwB
        return (1.0 + mRat * xRat) / (vPhi * xRat / MwB + 1.0 / rho_brine)

    def new_form(xCO2):
        xNotCO2 = 1.0 - xCO2
        mRat = MwG / MwB
        return MwB * (xNotCO2 + mRat * xCO2) / (vPhi * xCO2 + MwB * xNotCO2 / rho_brine)

    # Agreement across the well-defined region
    for xco2 in [0.001, 0.01, 0.05, 0.1, 0.3, 0.5, 0.9]:
        assert abs(old_form(xco2) - new_form(xco2)) < 1e-10, \
            f"Forms disagree at xCO2={xco2}"

    # New form is finite near and at the singularity
    for xco2 in [0.99, 0.999, 0.9999, 1.0]:
        rho = new_form(xco2)
        assert np.isfinite(rho), f"rho is {rho} at xCO2={xco2}"
        assert rho > 0, f"rho should be positive, got {rho} at xCO2={xco2}"

    # At xCO2=1 limit equals MwG/vPhi (pure-CO2 partial molar density)
    assert abs(new_form(1.0) - MwG / vPhi) < 1e-10


# =============================================================================
# Salinity-method routing regression tests (item 1)
# =============================================================================
from pyrestoolbox.brine._lib_vle_engine import (
    calc_gas_brine_equilibrium as _cge, SWMultiComponentFlash as _SWFlash,
)


def _xch4_flash(framework, salinity_method, wt):
    x, _ = _cge(salinity_wt_pct=wt, temperature_F=200, pressure_psia=3000,
                y_CH4=1.0, method='flash', salinity_method=salinity_method,
                framework=framework)
    return x['CH4']


def test_sw_salinity_method_aliases_resolve():
    """'sechenov' is gamma_phi; 'auto' resolves to the route each framework was
    fitted with. Neither may be left unresolved, which would silently skip
    salting-out altogether."""
    import warnings
    def run(sm, fw):
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            m = brine.SoreideWhitson(pres=3000, temp=200, ppm=200000, y_CO2=0,
                                     sg=0.554, metric=False, framework=fw,
                                     salinity_method=sm)
        return m.salinity_method, m.x.get('CH4', 0.0)
    # 'sechenov' is gamma_phi on any framework
    for fw in ('default', 'sw_original'):
        base_norm, base_x = run('gamma_phi', fw)
        norm, x = run('sechenov', fw)
        assert norm == 'gamma_phi', f"sechenov should be gamma_phi on {fw}, got {norm}"
        assert abs(x - base_x) < 1e-15
    # 'auto' takes the fitted route: embedded for both frameworks
    for fw, expected in (('default', 'embedded'), ('sw_original', 'embedded')):
        norm, x = run('auto', fw)
        assert norm == expected, f"auto on {fw} should be {expected}, got {norm}"
        assert x > 0, f"auto on {fw} produced no dissolved CH4"


def test_engine_rejects_unimplemented_salinity_method():
    """calc_equilibrium must raise on a string it does not implement."""
    import pytest
    flash = _SWFlash(['H2O', 'CH4'])
    with pytest.raises(ValueError, match='salinity_method'):
        flash.calc_equilibrium(373.15, 1e7, np.array([0.95, 0.05]),
                               salinity_method='auto')


def test_sw_original_gamma_phi_matches_embedded():
    """sw_original + gamma_phi must equal embedded-only (no double salting-out).

    Embedded-salinity CH4 kij already carries the salt effect; the Sechenov
    gamma must be skipped. Salting ratio at 20 wt% NaCl is ~0.24, not ~0.08.
    """
    x_fresh = _xch4_flash('sw_original', 'gamma_phi', 0.0)
    x_gp = _xch4_flash('sw_original', 'gamma_phi', 20.0)
    x_emb = _xch4_flash('sw_original', 'embedded', 20.0)
    assert abs(x_gp - x_emb) < 1e-12, f"gamma_phi {x_gp} != embedded {x_emb}"
    ratio = x_gp / x_fresh
    assert 0.20 < ratio < 0.30, f"salting ratio {ratio} not ~0.24 (double-counted?)"


def test_dropin_embedded_applies_delta_kij():
    """dropin + embedded must reduce CH4 solubility with salinity (delta-kij wired)."""
    x_fresh = _xch4_flash('dropin', 'embedded', 0.0)
    x_sal = _xch4_flash('dropin', 'embedded', 20.0)
    assert x_sal < x_fresh, f"dropin embedded: 20wt% {x_sal} not < fresh {x_fresh}"


# =============================================================================
# Spycher-Pruess 99-109 C blend continuity (item 2)
# =============================================================================

def test_spycher_blend_continuity():
    """xCO2 must be continuous across the 99 and 109 degC blend boundaries."""
    def xco2(degC):
        return brine.CO2_Brine_Mixture(pres=150, temp=degC, ppm=10000,
                                       metric=True).x[0]
    for lo, hi in [(98.9, 99.1), (108.9, 109.1)]:
        a, b = xco2(lo), xco2(hi)
        jump = abs(a - b) / max(abs(a), 1e-30)
        assert jump < 3e-3, f"xCO2 jump {jump:.4%} across {lo}->{hi} degC"


# =============================================================================
# Methane solubility of brine_props (ch4method)
# =============================================================================

def _rsw(p_bar, degc, wt=0.0, **kw):
    return brine.brine_props(p=p_bar, degf=degc, wt=wt, ch4_sat=1.0, metric=True, **kw)[4]


def _rsw_from_molality(mch4, wt=0.0):
    """sm3/sm3 from g-mol/kg water, by hand: ideal gas at 60 degF and 1 atm, brine density at 15 degC."""
    density = brine.brine_props(p=1.01325, degf=15.0, wt=wt, metric=True)[1]
    return mch4 * (1 - wt / 100) * density * 8.314462 * 288.7056 / 101.325 * 0.998


@pytest.mark.parametrize("degc, cm3, p_bar", [(5, 49.48, 1.0220), (15, 38.49, 1.0303), (25, 31.35, 1.0449), (35, 26.51, 1.0695)])
def test_brine_props_ch4_wen_hung(degc, cm3, p_bar):
    """Wen & Hung (1970), J. Phys. Chem. 74:170: cm3 of methane (0 degC, 1 atm) in a kg of water under 1 atm of methane."""
    want = _rsw_from_molality(cm3 / 22414)
    assert abs(_rsw(p_bar, degc) / want - 1) < 0.03
    assert _rsw(p_bar, degc, ch4method='DUAN') / want < 0.70


@pytest.mark.parametrize("degc, p_bar, molal, x", [
    (51.5, 101.33, 1.0, 0.001095), (51.5, 607.95, 1.0, 0.003125), (102.5, 203.66, 1.0, 0.001723), (125.0, 309.04, 4.0, 0.001077)])
def test_brine_props_ch4_in_brine(degc, p_bar, molal, x):
    """O'Sullivan & Smith (1970), J. Phys. Chem. 74:1460, mole fraction as moles of methane per mole of methane and water."""
    wt = 100 * molal * 58.4428 / (1000 + molal * 58.4428)
    want = _rsw_from_molality(x / (1 - x) * 55.508, wt)
    assert abs(_rsw(p_bar, degc, wt) / want - 1) < 0.12


def test_brine_props_ch4_equals_soreide_whitson():
    mix = brine.SoreideWhitson(pres=200, temp=90, ppm=50000, sg=0.5537, metric=True)
    assert abs(_rsw(200, 90, 5.0) / mix.Rs_total - 1) < 0.01


def test_brine_props_ch4_near_vapour_pressure():
    """No methane at the vapour pressure of water, no step at the join with the flash, no failure close to it."""
    psat = 14.7101  # psia at 212 degF, steam tables
    r = [brine.brine_props(p=psat * f, degf=212, wt=0, ch4_sat=1.0)[4] for f in (0.9, 1.0001, 1.5, 1.9999, 2.002, 3.0)]
    assert r[0] == 0 and all(a < b for a, b in zip(r, r[1:]))
    assert r[4] / r[3] - 1 < 0.01


def test_brine_props_ch4_duan_is_the_earlier_default():
    bw, lden, visw, cw, rsw = brine.brine_props(p=160, degf=135, wt=1.5, ch4_sat=1.0, ch4method='DUAN')
    want = (1.0152005799432318, 0.9950108380379709, 0.5047732519299403, 2.9696277255527504e-06, 0.0001539877228225709, 1.2567682353688225)
    assert (bw, lden, visw, *cw, rsw) == pytest.approx(want, rel=2e-6)


def test_brine_props_ch4_tables_take_the_method():
    from pyrestoolbox import simtools
    a, b = (simtools.make_pvtw_table(pi=3000, degf=200, wt=5, ch4_sat=1, ch4method=m)['rsw_ref'] for m in ('SW', 'DUAN'))
    assert a != b and b == brine.brine_props(p=3000, degf=200, wt=5, ch4_sat=1, ch4method='DUAN')[4]
    c, d = (simtools.make_bot_og(pi=3000, api=35, degf=200, sg_g=0.7, pmax=4000, pb=2000, wt=5, ch4_sat=1, ch4method=m) for m in ('SW', 'DUAN'))
    assert c['denw'] != d['denw']


def test_brine_props_ch4_method_refused():
    with pytest.raises(ValueError, match="ch4method"):
        brine.brine_props(p=3000, degf=200, wt=0, ch4_sat=1, ch4method='HENRY')


if __name__ == '__main__':
    print("=" * 70)
    print("BRINE MODULE VALIDATION TESTS")
    print("=" * 70)

    tests = [v for k, v in globals().items() if k.startswith('test_')]
    passed = 0
    failed = 0

    for test in tests:
        try:
            test()
            passed += 1
            print(f"  PASS: {test.__name__}")
        except Exception as e:
            failed += 1
            print(f"  FAIL: {test.__name__}: {e}")

    print(f"\n{'=' * 70}")
    print(f"Results: {passed} passed, {failed} failed out of {passed + failed}")
    print("=" * 70)
    sys.exit(1 if failed > 0 else 0)


def test_dissolved_gas_viscosity_coefficients():
    """Pin the dissolved-gas viscosity corrections to their calibration sources.

    These had no value-level coverage before 2026-07-25: the suite only asserted
    that gas-laden viscosity was positive and larger than gas-free.
    """
    from pyrestoolbox.brine.brine import (
        _CAL_E1, _CAL_E2, _CAL_T0, _CH4_A, _CH4_B, _CH4_K, _H2S_A,
    )
    import numpy as np

    # Calabrese (2019) Eq. 25 for CO2: the headline claim is that the
    # temperature-independent Islam-Carlson slope of 4.65 overstates it by
    # 1.7x at 122 degF, 3.5x at 200 degF and 9.4x at 302 degF.
    for degf, expected in ((122, 1.7), (200, 3.5), (302, 9.4)):
        T_K = (degf - 32.0) / 1.8 + 273.15
        slope = _CAL_E1 * np.exp(-_CAL_E2 * (T_K / _CAL_T0 - 1.0))
        assert abs(4.65 / slope - expected) < 0.15

    # CH4: unified Arrhenius x Langmuir fitted to all 23 SPE 14211 measurements
    # (Tables 1a-1c). Spot-check against three of the measured points.
    def ch4(x, degf):
        T_K = (degf - 32.0) / 1.8 + 273.15
        return 1.0 + _CH4_A * np.exp(_CH4_B / T_K) * x / (_CH4_K + x)

    for degf, rsw, meas in ((100, 14.0, 1.05862), (150, 21.5, 1.04517),
                            (250, 30.5, 1.02653)):
        n_gas = rsw / 379.48
        x = n_gas / (n_gas + 350.15 / 18.015)
        assert abs(ch4(x, degf) - meas) < 0.01

    # Saturates in x and decays in T, with a linear dilute limit
    xs = [ch4(x, 150) for x in (1e-4, 1e-3, 1e-2, 1e-1)]
    assert all(a < b for a, b in zip(xs, xs[1:]))
    ts = [ch4(0.003, t) for t in range(60, 520, 20)]
    assert all(a > b for a, b in zip(ts, ts[1:])) and ts[-1] > 1.0
    assert abs((ch4(2e-9, 150) - 1) / (ch4(1e-9, 150) - 1) - 2.0) < 1e-4

    # H2S, our own fit to Murphy & Gaines
    # Re-pinned 2026-07-31 when the exponent was set to unity (1.0134 was
    # borrowed from Islam-Carlson's CO2 fit, never fitted to H2S; the five
    # points cannot distinguish exponents). Previously re-pinned 2026-07-25
    # (1.051235 at a_H2S = 1.79 with the borrowed exponent).
    # Re-based 2026-10-21 onto S&W loading, all five points, LS through origin.
    assert abs((1.0 + _H2S_A * 0.03) - 1.0399) < 1e-9

    assert abs(_CH4_K - 1.52860547e-03) < 1e-10


# --- sweep 2026-09-25: CO2_Brine_Mixture near water Psat, SW no-split, input guards ---

def test_co2_brine_below_water_psat_raises():
    with pytest.raises(ValueError, match="below the water saturation pressure"):
        brine.CO2_Brine_Mixture(pres=50, temp=270, ppm=0, metric=True)


def test_co2_brine_just_above_water_psat_is_not_trivial():
    """290-300 degC a few bar above Psat returned x = 1e-8 (Py) or Rs 6.5e10 (Rust), flagged converged."""
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        xs = [brine.CO2_Brine_Mixture(pres=p, temp=300, ppm=0, metric=True) for p in (90, 100, 110)]
    x = [m.x[0] for m in xs]
    assert all(m.converged for m in xs)
    assert 1e-3 < x[0] < x[1] < x[2] < 1e-2


def test_soreide_whitson_warns_when_no_two_phase_split():
    with pytest.warns(RuntimeWarning, match="no two-phase gas-brine split"):
        brine.SoreideWhitson(pres=900, temp=340, y_CO2=1, metric=True)


def test_brine_input_guards():
    with pytest.raises(ValueError, match="ppm"):
        brine.CO2_Brine_Mixture(pres=200, temp=60, ppm=999999 * 2, metric=True)
    with pytest.raises(ValueError, match="ppm"):
        brine.CO2_Brine_Mixture(pres=200, temp=60, ppm=-5, metric=True)
    with pytest.raises(ValueError, match="ch4_sat"):
        brine.brine_props(p=3000, degf=200, wt=3, ch4_sat=2)


def test_co2_brine_high_t_matches_spycher_pruess_2010_fig2():
    """High-T solve reproduces S&P 2010 Fig 1/2 (pure water); it collapsed at 275-300 degC, 400-600 bar
    once V was re-solved with the symmetric k_ij in Eq A-8 (sweep 2026-09-25). Digitised values +-0.2/0.5 mol%."""
    import warnings
    fig = {(250, 400): (5.5, 28), (275, 400): (6.6, 37), (300, 300): (4.9, 49), (300, 500): (13.8, 51)}
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        for (T, P), (x_pct, y_pct) in fig.items():
            m = brine.CO2_Brine_Mixture(pres=P, temp=T, ppm=0, metric=True)
            assert m.converged
            assert abs(100 * m.x[0] - x_pct) < 0.4 and abs(100 * m.y[1] - y_pct) < 1.0, (T, P, m.x[0], m.y[1])


def test_flash_tp_resolves_trivial_collapse_by_stability(monkeypatch):
    """Issue #5: successive substitution collapses onto K = 1 for feeds far
    from saturation, and reported V = 1 for 1 kg water with 5e-7 mol each H2
    and CH4 (1 mol/kg NaCl, 45 degC, 100 bar). A tangent-plane stability test
    now settles those exits: stable feeds come back single phase and
    converged, unstable ones are re-flashed from the trial's K."""
    from pyrestoolbox.brine import _lib_vle_engine as vle
    verdicts = []
    resolve = _SWFlash._resolve_trivial
    def spy(self, *a, **k):
        r = resolve(self, *a, **k)
        verdicts.append(None if r is None else r[0])
        return r
    monkeypatch.setattr(_SWFlash, '_resolve_trivial', spy)

    # Undersaturated brine: single-phase aqueous, x = feed
    flash = _SWFlash(['H2O', 'H2', 'CH4'], salinity_molal=1.0,
                     framework='default', salinity_method='embedded')
    feed = np.array([1000.0 / vle.COMPONENTS['H2O'].MW, 5e-7, 5e-7])
    z = feed / feed.sum()
    V, x, y, converged = flash.flash_tp(318.15, 1e7, z)
    assert (V, converged) == (0.0, True)
    assert np.allclose(x, z, rtol=0, atol=1e-15)

    # Trace water in methane: single-phase vapour, y = feed
    flash = _SWFlash(['H2O', 'CH4'], framework='default', salinity_method='embedded')
    z = np.array([1e-6, 1.0 - 1e-6])
    V, x, y, converged = flash.flash_tp(280.0, 1e5, z)
    assert (V, converged) == (1.0, True)
    assert np.allclose(y, z, rtol=0, atol=1e-15)
    # The spy only sees the Python path; Rust resolves internally. Since the
    # procedure-1 flash (3.10.0) the undersaturated brine no longer collapses
    # onto K = 1 (its incipient vapour root carries kij_NA, the brine kij_AQ),
    # so SS itself returns V = 0; only the methane case needs the test.
    python_path = not vle._RUST_AVAILABLE
    assert verdicts == (['stable'] if python_path else [])

    # Brine 10% above its methane saturation: the flash must find the split.
    # Before 3.10.0 SS collapsed here and the stability test reseeded it; on
    # procedure 1 SS converges directly, so no verdict is asserted.
    _, x_sat, _, _ = flash.flash_tp(280.0, 1e7, np.array([0.5, 0.5]))
    z = x_sat.copy()
    z[1] *= 1.1
    z[0] = 1.0 - z[1]
    V, x, y, converged = flash.flash_tp(280.0, 1e7, z)
    assert converged and 0.0 < V < 1.0
    assert abs(x[1] - x_sat[1]) < 1e-6 * x_sat[1]


def test_henry_route_removed():
    """The binary dry-vapour 'henry' route (procedure 0) was removed in 3.10.0;
    asking for it must raise, not fall back."""
    with pytest.raises(ValueError, match="'henry'"):
        _cge(salinity_wt_pct=0, temperature_F=200, pressure_psia=1000,
             method='henry', y_CH4=1.0)


# Procedure-1 equilibrium check values from the S&W refresh refit
# (github.com/mwburgoyne/SW_Framework_Refresh, tag procedure1-2026-11,
# procedure1_refit/results/check_values.csv; N2 brine row from set V1.1, tag
# brine-basis-2026-12, brine_basis_refit/results/check_values_v11.csv): gas, T degC, P bar, m NaCl,
# kij_AQ, x_gas, y_H2O. Independent implementation (p1_solver.py).
_P1_CHECK = [
    ('CO2', 80, 100, 0.0, -5.152160e-02, 1.502273e-02, 1.029166e-02),
    ('CO2', 150, 300, 0.0, 1.103012e-02, 2.676163e-02, 5.808266e-02),
    ('CO2', 80, 100, 2.0, -2.479503e-02, 9.929649e-03, 9.600217e-03),
    ('H2S', 150, 300, 0.0, 5.888720e-02, 8.570484e-02, 1.066951e-01),
    ('H2S', 80, 100, 2.0, 2.819173e-02, 3.264386e-02, 3.005893e-02),
    ('CH4', 150, 300, 0.0, 8.299541e-03, 3.812144e-03, 2.612455e-02),
    ('N2', 80, 100, 2.0, -3.819310e-01, 4.627907e-04, 5.449029e-03),
    ('H2', 150, 300, 0.0, -3.449859e-01, 5.964519e-03, 2.147956e-02),
    ('C2H6', 80, 100, 0.0, -6.169656e-02, 7.365275e-04, 5.586771e-03),
    ('C3H8', 80, 100, 0.0, -1.041245e-01, 2.504517e-04, 3.244081e-03),
    ('He', 150, 300, 0.0, 2.415916e-01, 3.846183e-03, 2.268890e-02),
]


@pytest.mark.parametrize('gas,T_C,P_bar,m,kij,x_ref,y_ref', _P1_CHECK)
def test_procedure1_check_values(gas, T_C, P_bar, m, kij, x_ref, y_ref):
    """The default framework reproduces the S&W refresh procedure-1 check
    values (kij_AQ incl. embedded delta, x_gas and y_H2O) to the printed
    7 significant figures, on whichever path (Rust or Python) is active."""
    from pyrestoolbox.brine import _lib_vle_engine as vle
    T = T_C + 273.15
    k = vle.get_kij_aq(gas, T) + vle.calc_embedded_delta_kij(gas, T, m)
    assert abs(k - kij) < 1e-7
    flash = vle.SWMultiComponentFlash(['H2O', gas], salinity_molal=m,
                                      framework='default', salinity_method='embedded')
    V, x, y, converged = flash.flash_tp(T, P_bar * 1e5, np.array([0.5, 0.5]))
    assert converged and 0.0 < V < 1.0
    assert abs(x[1] / x_ref - 1) < 1e-6, x[1]
    assert abs(y[0] / y_ref - 1) < 1e-6, y[0]


def test_helium_vle_and_rust_parity(monkeypatch):
    """Helium (NIST Tc 5.1953 K, default-framework kij_AQ, embedded delta_kij,
    surrogate kij_NA 0.468). Procedure-1 solubility against Gardiner & Smith
    (1972) Table VI, 50 degC and 200 atm, X2 = 1.363e-3; then the Rust flash
    against the Python flash for a He-bearing gas."""
    from pyrestoolbox.brine import _lib_vle_engine as vle
    flash = vle.SWMultiComponentFlash(['H2O', 'He'], framework='default',
                                      salinity_method='embedded')
    x = flash.flash_tp(323.15, 200 * 101325.0, np.array([0.5, 0.5]))[1][1]
    assert abs(x / 1.363e-3 - 1) < 0.03, x

    names = ['H2O', 'N2', 'CO2', 'CH4', 'He']
    z = np.array([0.5, 0.05, 0.05, 0.3, 0.1])
    cases = [('default', 'embedded', m) for m in (0.0, 2.0)]

    def run():
        out = []
        for fw, method, m in cases:
            flash = vle.SWMultiComponentFlash(names, salinity_molal=m, framework=fw, salinity_method=method)
            V, x, y, converged = flash.flash_tp(373.15, 300e5, z)
            assert converged
            out.append(np.r_[V, x, y])
        return out

    first = run()
    if not vle._RUST_AVAILABLE:
        pytest.skip("Rust extension not available; parity half not exercised")
    monkeypatch.setattr(vle, '_RUST_AVAILABLE', False)
    for r, p in zip(first, run()):
        assert np.allclose(r, p, rtol=1e-10, atol=1e-14), (r, p)


def test_flash_rust_python_agree_for_default_framework_salinity_methods(monkeypatch):
    """The Rust 'default' kernel always applies the embedded delta_kij, so the
    first Rust gate in flash_tp must only take default-framework flashes whose
    salinity_method is 'embedded' (or that carry no salt). With the class
    defaults ('default' + 'gamma_phi') at 2 m NaCl the two paths used to put
    dissolved CH4 35% apart."""
    from pyrestoolbox.brine import _lib_vle_engine as vle
    if not vle._RUST_AVAILABLE:
        pytest.skip("Rust extension not available")
    z = np.array([0.5, 0.5])

    def run():
        out = []
        for method in ('gamma_phi', 'embedded'):
            flash = vle.SWMultiComponentFlash(['H2O', 'CH4'], salinity_molal=2.0,
                                              framework='default', salinity_method=method)
            V, x, y, converged = flash.flash_tp(348.15, 300e5, z)
            out.append(np.r_[V, x, y])
        return out

    first = run()
    monkeypatch.setattr(vle, '_RUST_AVAILABLE', False)
    for r, p in zip(first, run()):
        assert np.allclose(r, p, rtol=1e-10, atol=1e-14), (r, p)


def test_soreide_whitson_helium():
    """y_He (keyword-only): helium dissolves, lightens brine (V_phi from the PR
    route with VSHIFT -0.302941 anchored on 24.6 cm3/mol at 298.15 K), leaves
    viscosity at the gas-free value (no data, no correction) and is validated
    like the other non-HC fractions."""
    from pyrestoolbox.brine import pr_vphi
    assert abs(pr_vphi.V2_inf('He', 298.15, 0.101325) - 24.6) < 1e-3
    he = brine.SoreideWhitson(pres=3000, temp=150, ppm=50000, y_He=1.0)
    assert set(he.x) == {'He'} and 5e-5 < he.x['He'] < 5e-3
    assert he.bDen[0] < he.bDen[1]              # gas-saturated lighter than gas-free
    assert he.bVis[0] == he.bVis[1]             # no helium viscosity correction
    assert he.Rs['He'] > 0 and he.Rs_total == he.Rs['He']
    mix = brine.SoreideWhitson(pres=3000, temp=150, ppm=50000, sg=0.65, y_He=0.05)
    assert abs(mix.gas_comp['He'] - 0.05) < 1e-12 and 'CH4' in mix.gas_comp
    with pytest.raises(ValueError):
        brine.SoreideWhitson(pres=3000, temp=150, y_He=1.2)
    with pytest.raises(ValueError):
        brine.SoreideWhitson(pres=3000, temp=150, y_CO2=0.6, y_He=0.6)
    # the low-level entry point takes y_He last
    from pyrestoolbox.brine import _lib_vle_engine as vle
    x, w = vle.calc_gas_brine_equilibrium(5.0, 150.0, 3000.0, y_CH4=0.9, y_He=0.1)
    assert x['He'] > 0 and x['CH4'] > 0
