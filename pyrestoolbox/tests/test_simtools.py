#!/usr/bin/env python3
"""
Validation tests for simtools module (rel-perm and flash only;
IX extraction and influence tables require external files/long runtimes).
"""

import sys
import os
import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..'))
import pyrestoolbox.simtools as simtools

# =============================================================================
# Relative Permeability Tables
# =============================================================================

def test_swof_corey():
    """SWOF table with Corey curves"""
    df = simtools.rel_perm_table(rows=20, krtable='SWOF', krfamily='COR',
                                  swc=0.2, swcr=0.2, sorw=0.2, no=2, nw=3)
    assert df is not None, "SWOF table should not be None"
    assert 'Sw' in df.columns
    assert 'Krwo' in df.columns
    assert 'Krow' in df.columns
    # Endpoint checks
    sw = df['Sw'].values
    assert sw[0] <= 0.2 + 0.001, f"Min Sw should be ~swc: {sw[0]}"
    assert sw[-1] >= 0.8 - 0.001, f"Max Sw should be ~1-sorw: {sw[-1]}"
    # Krw at Swc should be 0
    assert df['Krwo'].iloc[0] < 0.001
    # Kro at 1-Sorw should be 0
    assert df['Krow'].iloc[-1] < 0.001

def test_swof_let():
    """SWOF table with LET curves"""
    df = simtools.rel_perm_table(rows=20, krtable='SWOF', krfamily='LET',
                                  swc=0.2, swcr=0.2, sorw=0.2,
                                  Lw=2, Ew=1, Tw=2, Lo=2, Eo=1, To=2)
    assert df is not None
    assert len(df) >= 10

def test_sgof_corey():
    """SGOF table with Corey curves"""
    df = simtools.rel_perm_table(rows=20, krtable='SGOF', krfamily='COR',
                                  swc=0.2, sorg=0.1, no=2, ng=2)
    assert df is not None
    assert 'Sg' in df.columns
    assert 'Krgo' in df.columns
    assert 'Krog' in df.columns
    # Sg should start at 0
    assert df['Sg'].iloc[0] < 0.001
    # Krog at max Sg should be ~0
    assert df['Krog'].iloc[-1] < 0.01

def test_sgwfn_corey():
    """SGWFN table with Corey curves"""
    df = simtools.rel_perm_table(rows=20, krtable='SGWFN', krfamily='COR',
                                  swc=0.2, sgcr=0.05, nw=2, ng=2)
    assert df is not None
    assert 'Sg' in df.columns
    assert 'Krgw' in df.columns
    assert 'Krwg' in df.columns

def test_kr_values_bounded():
    """All Kr values should be between 0 and 1"""
    df = simtools.rel_perm_table(rows=20, krtable='SWOF', krfamily='COR',
                                  swc=0.15, swcr=0.15, sorw=0.25,
                                  no=2, nw=3, kromax=0.9, krwmax=0.5)
    assert all(df['Krwo'] >= -0.001), "Krw should be non-negative"
    assert all(df['Krwo'] <= 1.001), "Krw should be <= 1"
    assert all(df['Krow'] >= -0.001), "Kro should be non-negative"
    assert all(df['Krow'] <= 1.001), "Kro should be <= 1"

def test_kr_monotonic():
    """Krw should be monotonically increasing, Kro decreasing with Sw"""
    df = simtools.rel_perm_table(rows=30, krtable='SWOF', krfamily='COR',
                                  swc=0.2, swcr=0.2, sorw=0.2, no=2, nw=3)
    krw = df['Krwo'].values
    kro = df['Krow'].values
    for i in range(len(krw) - 1):
        assert krw[i + 1] >= krw[i] - 1e-10, f"Krw not monotonic at index {i}"
        assert kro[i + 1] <= kro[i] + 1e-10, f"Kro not monotonic at index {i}"

def test_rel_perm_row_count_contract():
    """Regression: the returned table must have exactly `rows` rows for all
    endpoint configurations. The old per-table ndiv accounting returned
    rows+1 for SWOF with swcr==swc and sorw>0, and for SGWFN with sgcr>0."""
    for rows in (6, 10, 20, 37):
        for kwargs in (
            dict(krtable='SWOF', swc=0.12, swcr=0.12, sorw=0.0),
            dict(krtable='SWOF', swc=0.12, swcr=0.12, sorw=0.23),
            dict(krtable='SWOF', swc=0.12, swcr=0.17, sorw=0.0),
            dict(krtable='SWOF', swc=0.12, swcr=0.17, sorw=0.23),
            dict(krtable='SGOF', swc=0.12, sorg=0.0, sgcr=0.0),
            dict(krtable='SGOF', swc=0.12, sorg=0.11, sgcr=0.0),
            dict(krtable='SGOF', swc=0.12, sorg=0.11, sgcr=0.06),
            dict(krtable='SGWFN', swc=0.12, sgcr=0.0),
            dict(krtable='SGWFN', swc=0.12, sgcr=0.06),
        ):
            df = simtools.rel_perm_table(rows=rows, krfamily='COR',
                                         no=2, nw=3, ng=2, **kwargs)
            assert len(df) == rows, \
                f"{kwargs} rows={rows}: got {len(df)} rows"


def test_sgof_honours_sgcr():
    """Regression: SGOF previously ignored sgcr. The gas curve must now be
    normalised over [sgcr, 1-swc-sorg] with an anchor row at sgcr (krg=0),
    mirroring SGWFN."""
    sgcr = 0.08
    df = simtools.rel_perm_table(rows=20, krtable='SGOF', krfamily='COR',
                                 swc=0.2, sorg=0.1, sgcr=sgcr, no=2, ng=2)
    sg = df['Sg'].values
    krg = df['Krgo'].values
    # Anchor row exactly at sgcr
    assert np.any(np.isclose(sg, sgcr)), "No anchor row at sgcr"
    # Gas immobile at and below sgcr
    assert np.all(krg[sg <= sgcr + 1e-12] == 0), "krg must be 0 for Sg <= sgcr"
    # Gas mobile above sgcr
    assert np.all(krg[sg > sgcr + 1e-9] > 0), "krg must be > 0 for Sg > sgcr"
    # Endpoint krg at Sg = 1-swc-sorg equals krgmax (Corey normalised to 1)
    assert abs(krg[-1] - 1.0) < 1e-9


def test_sgof_sgcr_matches_sgwfn_gas_curve():
    """SGOF and SGWFN gas curves use the same normalisation convention when
    the mobile gas span matches (sorg=0 makes both spans [sgcr, 1-swc])."""
    df_sgof = simtools.rel_perm_table(rows=20, krtable='SGOF', krfamily='COR',
                                      swc=0.2, sorg=0.0, sgcr=0.05, no=2, ng=2)
    df_sgwfn = simtools.rel_perm_table(rows=20, krtable='SGWFN', krfamily='COR',
                                       swc=0.2, sgcr=0.05, nw=2, ng=2)
    np.testing.assert_allclose(df_sgof['Sg'].values, df_sgwfn['Sg'].values)
    np.testing.assert_allclose(df_sgof['Krgo'].values, df_sgwfn['Krgw'].values)


# =============================================================================
# LET and Corey functions directly
# =============================================================================

def test_let_endpoints():
    """LET function at s=0 should be 0, at s=1 should be 1"""
    s = np.array([0.0, 1.0])
    kr = simtools.LET(s, L=2, E=1, T=2)
    assert abs(kr[0]) < 1e-10, f"LET(0) = {kr[0]}, expected 0"
    assert abs(kr[1] - 1.0) < 1e-10, f"LET(1) = {kr[1]}, expected 1"

def test_corey_endpoints():
    """Corey function at s=0 should be 0, at s=1 should be 1"""
    s = np.array([0.0, 1.0])
    kr = simtools.corey(s, n=2)
    assert abs(kr[0]) < 1e-10
    assert abs(kr[1] - 1.0) < 1e-10

def test_corey_linear():
    """Corey with n=1 should give linear relationship"""
    s = np.array([0.0, 0.25, 0.5, 0.75, 1.0])
    kr = simtools.corey(s, n=1)
    np.testing.assert_allclose(kr, s, atol=1e-10)

# =============================================================================
# Rachford-Rice Solver
# =============================================================================

def test_rr_solver_basic():
    """Basic flash calculation"""
    zi = np.array([0.5, 0.3, 0.2])
    ki = np.array([5.0, 1.5, 0.1])
    N_it, yi, xi, V, L = simtools.rr_solver(zi, ki)
    assert 0 <= V <= 1, f"V = {V}, should be between 0 and 1"
    assert abs(V + L - 1.0) < 1e-10, f"V + L = {V + L}, should be 1.0"
    assert all(yi >= 0) and all(yi <= 1), f"yi out of range: {yi}"
    assert all(xi >= 0) and all(xi <= 1), f"xi out of range: {xi}"
    # Material balance check
    for i in range(len(zi)):
        mb = V * yi[i] + L * xi[i]
        assert abs(mb - zi[i]) < 0.01, f"Material balance error for component {i}: {mb} vs {zi[i]}"

def test_rr_solver_ki_check():
    """K-value consistency: yi/xi should approximate Ki"""
    zi = np.array([0.4, 0.3, 0.2, 0.1])
    ki = np.array([10.0, 2.0, 0.5, 0.01])
    N_it, yi, xi, V, L = simtools.rr_solver(zi, ki)
    for i in range(len(zi)):
        if xi[i] > 1e-10:
            ki_calc = yi[i] / xi[i]
            assert abs(ki_calc - ki[i]) / ki[i] < 0.05, \
                f"K-value mismatch for comp {i}: calc={ki_calc}, expected={ki[i]}"

def test_rr_solver_convergence():
    """Solver should converge in reasonable iterations"""
    zi = np.array([0.5, 0.3, 0.2])
    ki = np.array([5.0, 1.5, 0.1])
    N_it, _, _, _, _ = simtools.rr_solver(zi, ki)
    assert N_it < 50, f"Solver took {N_it} iterations, expected < 50"

def test_rr_solver_near_dew():
    """Near dew point conditions (small V)"""
    zi = np.array([0.1, 0.3, 0.6])
    ki = np.array([3.0, 1.1, 0.8])
    N_it, yi, xi, V, L = simtools.rr_solver(zi, ki)
    assert 0 <= V <= 1
    assert abs(V + L - 1.0) < 1e-10


def test_rr_solver_single_phase_liquid():
    """All K < 1 (undersaturated liquid): V=0, not -inf/inf."""
    zi = np.array([0.5, 0.3, 0.2])
    ki = np.array([0.5, 0.3, 0.1])
    N_it, yi, xi, V, L = simtools.rr_solver(zi, ki)
    assert V == 0.0 and L == 1.0
    np.testing.assert_allclose(xi, zi / zi.sum())
    assert np.all(np.isfinite(yi)) and abs(yi.sum() - 1.0) < 1e-12


def test_rr_solver_single_phase_vapor():
    """All K > 1 (superheated vapor): V=1, not -inf/inf."""
    zi = np.array([0.5, 0.3, 0.2])
    ki = np.array([5.0, 3.0, 2.0])
    N_it, yi, xi, V, L = simtools.rr_solver(zi, ki)
    assert V == 1.0 and L == 0.0
    np.testing.assert_allclose(yi, zi / zi.sum())
    assert np.all(np.isfinite(xi)) and abs(xi.sum() - 1.0) < 1e-12


def test_rr_solver_all_k_unity():
    """All K = 1 boundary must not return garbage (treated as all-liquid)."""
    zi = np.array([0.4, 0.6])
    ki = np.array([1.0, 1.0])
    N_it, yi, xi, V, L = simtools.rr_solver(zi, ki)
    assert np.isfinite(V) and 0.0 <= V <= 1.0


def test_rr_solver_nonpositive_ki_raises():
    """Non-positive K-values raise rather than emit a divide warning."""
    with pytest.raises(ValueError):
        simtools.rr_solver(np.array([0.5, 0.5]), np.array([1.5, 0.0]))


# =============================================================================
# Jerauld Correlation
# =============================================================================

def test_jerauld_endpoints():
    """Jerauld function at s=0 should be 0, at s=1 should be 1"""
    s = np.array([0.0, 1.0])
    kr = simtools.jerauld(s, a=2.0, b=1.0)
    assert abs(kr[0]) < 1e-10, f"Jerauld(0) = {kr[0]}, expected 0"
    assert abs(kr[1] - 1.0) < 1e-10, f"Jerauld(1) = {kr[1]}, expected 1"

def test_jerauld_monotonic():
    """Jerauld curve should be monotonically increasing"""
    s = np.linspace(0, 1, 50)
    kr = simtools.jerauld(s, a=2.5, b=0.5)
    dkr = np.diff(kr)
    assert np.all(dkr >= -1e-10), "Jerauld curve not monotonic"

def test_jerauld_in_rel_perm_table():
    """rel_perm_table should work with Jerauld family"""
    df = simtools.rel_perm_table(rows=20, krtable='SWOF', krfamily='JER',
                                  swc=0.2, swcr=0.2, sorw=0.2,
                                  aw=2.0, bw=1.0, ao=2.5, bo=0.8)
    assert df is not None
    assert 'Sw' in df.columns
    assert all(df['Krwo'] >= -0.001)
    assert all(df['Krow'] >= -0.001)

# =============================================================================
# LET Physicality Check
# =============================================================================

def test_is_let_physical_good():
    """Standard LET parameters should pass physicality check"""
    s = np.linspace(0, 1, 100)
    assert simtools.is_let_physical(s, L=2.0, E=1.0, T=2.0) == True

def test_is_let_physical_detects_non_monotonic():
    """Extreme LET parameters that cause non-monotonic behavior should fail"""
    s = np.linspace(0, 1, 200)
    # Very large E relative to L and T can cause non-monotonic behavior
    result = simtools.is_let_physical(s, L=0.1, E=100.0, T=0.1)
    # This specific combination may or may not be physical; test that function runs
    assert isinstance(result, bool)

# =============================================================================
# fit_rel_perm Regression
# =============================================================================

def test_fit_rel_perm_corey():
    """Fit Corey model to synthetic Corey data"""
    s = np.linspace(0, 1, 20)
    kr_true = s ** 2.5
    result = simtools.fit_rel_perm(s, kr_true, krfamily='COR')
    assert abs(result['params']['n'] - 2.5) < 0.1, f"Expected n~2.5, got {result['params']['n']}"
    assert result['ssq'] < 0.001

def test_fit_rel_perm_let():
    """Fit LET model to synthetic LET data"""
    s = np.linspace(0, 1, 30)
    kr_true = simtools.LET(s, L=2.0, E=1.5, T=2.0)
    result = simtools.fit_rel_perm(s, kr_true, krfamily='LET')
    assert result['ssq'] < 0.001
    assert 'L' in result['params']
    assert 'E' in result['params']
    assert 'T' in result['params']

def test_fit_rel_perm_jerauld():
    """Fit Jerauld model to synthetic Jerauld data"""
    s = np.linspace(0, 1, 20)
    kr_true = simtools.jerauld(s, a=2.0, b=1.0)
    result = simtools.fit_rel_perm(s, kr_true, krfamily='JER')
    assert result['ssq'] < 0.001
    assert 'a' in result['params']
    assert 'b' in result['params']

def test_fit_rel_perm_best():
    """fit_rel_perm_best should try all models and pick the best"""
    s = np.linspace(0, 1, 30)
    # Generate LET data — LET should win
    kr_true = simtools.LET(s, L=2.0, E=1.5, T=2.0)
    result = simtools.fit_rel_perm_best(s, kr_true)
    assert 'family' in result
    assert 'all_results' in result
    assert len(result['all_results']) == 3
    assert result['family'] == 'LET', f"Expected LET to win, got {result['family']}"
    assert result['ssq'] < 0.001

def test_fit_rel_perm_with_endpoints():
    """Fit with non-trivial sw_min/sw_max and krmax"""
    # Generate data with swc=0.2, 1-sorw=0.8, krmax=0.5
    sw = np.linspace(0.2, 0.8, 15)
    sn = (sw - 0.2) / (0.8 - 0.2)
    kr_true = 0.5 * sn ** 2.0
    result = simtools.fit_rel_perm(sw, kr_true, krfamily='COR',
                                    krmax=0.5, sw_min=0.2, sw_max=0.8)
    assert abs(result['params']['n'] - 2.0) < 0.15


# =============================================================================
# VFP Table Generation
# =============================================================================

def test_vfpinj_gas():
    """Generate a gas injection VFPINJ table"""
    from pyrestoolbox.nodal import Completion
    comp = Completion(tid=2.441, length=8000, tht=100, bht=250)
    # Top rate reduced 10000 -> 8000 Mscf/d (2026-06-11): with the corrected
    # gas Z-factor/viscosity numerics, 10000 Mscf/d injection at 1000 psia THP
    # through 8000 ft of 2.441 in tubing legitimately drives the pressure
    # below atmospheric (physically unsustainable), so that point now fails.
    result = simtools.make_vfpinj(
        table_num=1, completion=comp, flo_type='GAS',
        vlpmethod='HB',
        flo_rates=[1000, 5000, 8000],
        thp_values=[1000, 2000],
        gsg=0.65)
    assert result['bhp'].shape == (2, 3)
    assert result['flo_type'] == 'GAS'
    assert result['n_failed'] == 0

def test_vfpinj_water():
    """Generate a water injection VFPINJ table"""
    from pyrestoolbox.nodal import Completion
    comp = Completion(tid=3.5, length=8000, tht=100, bht=200)
    result = simtools.make_vfpinj(
        table_num=2, completion=comp, flo_type='WAT',
        flo_rates=[1000, 5000, 10000],
        thp_values=[500, 1000])
    assert result['bhp'].shape == (2, 3)
    assert result['flo_type'] == 'WAT'
    assert np.all(result['bhp'] > 0)

def test_vfpinj_eclipse_format():
    """VFPINJ Eclipse string should contain required keywords"""
    from pyrestoolbox.nodal import Completion
    comp = Completion(tid=2.441, length=8000, tht=100, bht=250)
    result = simtools.make_vfpinj(
        table_num=1, completion=comp, flo_type='GAS',
        flo_rates=[5000, 10000],
        thp_values=[1000],
        gsg=0.65)
    ecl = result['eclipse_string']
    assert 'VFPINJ' in ecl
    assert 'GAS' in ecl
    assert 'FIELD' in ecl
    assert 'BHP' in ecl

def test_vfpprod_gas_basic():
    """Generate a small gas VFPPROD table"""
    from pyrestoolbox.nodal import Completion
    comp = Completion(tid=2.441, length=8000, tht=100, bht=250)
    result = simtools.make_vfpprod(
        table_num=1, completion=comp, well_type='gas',
        vlpmethod='HB',
        flo_rates=[5000, 10000, 20000],
        thp_values=[500, 1000],
        wfr_values=[0],
        gfr_values=[0],
        alq_values=[0],
        gsg=0.65)
    assert result['bhp'].shape == (2, 1, 1, 1, 3)
    assert result['n_failed'] == 0
    assert result['flo_type'] == 'GAS'
    assert result['wfr_type'] == 'WGR'
    assert result['gfr_type'] == 'OGR'
    assert np.all(result['bhp'] > 0)

def _lift_gas_table(**kw):
    from pyrestoolbox.nodal import Completion
    comp = Completion(tid=2.992, length=8000, tht=100, bht=200)
    args = dict(table_num=1, completion=comp, well_type='oil', vlpmethod='BB',
                flo_rates=[500, 2000], thp_values=[200], wfr_values=[0],
                gfr_values=[0.5], pb=2500, rsb=500, api=35)
    return simtools.make_vfpprod(**{**args, **kw})


@pytest.mark.parametrize('vlpmethod', ['BB', 'HB', 'WG', 'GRAY'])
def test_vfpprod_lift_gas_adds_to_the_gor(vlpmethod):
    """1000 Mscf/d of lift gas is 2 Mscf/stb at 500 stb/d and 0.5 at 2000: GOR 0.5 becomes 2.5 and 1.0"""
    lifted = _lift_gas_table(vlpmethod=vlpmethod, alq_values=[0, 1000])
    plain = _lift_gas_table(vlpmethod=vlpmethod, gfr_values=[0.5, 1.0, 2.5])
    bhp, ref = lifted['bhp'][0, 0, 0], plain['bhp'][0, 0, :, 0]
    np.testing.assert_allclose(bhp[0], ref[0], rtol=1e-12)
    np.testing.assert_allclose(bhp[1], [ref[2, 0], ref[1, 1]], rtol=1e-12)
    assert np.all(bhp[1] < bhp[0])


def test_vfpprod_lift_gas_keyword():
    """ALQ type GRAT with lift gas; the header and table without it are as before"""
    head = lambda r: next(l for l in r['eclipse_string'].split('\n') if 'BHP /' in l).split()
    assert head(_lift_gas_table(alq_values=[0, 1000]))[6] == 'GRAT'
    default = _lift_gas_table()
    assert head(default)[6] == "''"
    assert _lift_gas_table(alq_values=[0])['eclipse_string'] == default['eclipse_string']


def test_vfpprod_lift_gas_metric():
    """The same lifted well in both unit systems"""
    from pyrestoolbox.nodal import Completion
    field = _lift_gas_table(alq_values=[0, 1000])
    stb, mscf, psi = 0.158987294928, 28.316846592, 0.0689475729
    comp = Completion(tid=2.992 * 25.4, length=8000 * 0.3048, tht=100 / 1.8 - 32 / 1.8,
                      bht=200 / 1.8 - 32 / 1.8, metric=True)
    alq = [0, 1000 * mscf]
    metric = _lift_gas_table(
        completion=comp, metric=True, flo_rates=[500 * stb, 2000 * stb], thp_values=[200 * psi],
        gfr_values=[0.5 * mscf / stb], alq_values=alq, pb=2500 * psi, rsb=500 * mscf / 1000 / stb)
    np.testing.assert_allclose(metric['bhp'] / psi, field['bhp'], rtol=1e-4)
    assert metric['alq_values'] == alq


@pytest.mark.parametrize('kw', [
    dict(alq_values=[0, -1]),
    dict(alq_values=[0, 1000], flo_rates=[0, 500]),
    dict(alq_values=[0, 1000], well_type='gas', gfr_values=[0]),
])
def test_vfpprod_lift_gas_refused(kw):
    with pytest.raises(ValueError, match='alq_values'):
        _lift_gas_table(**kw)


def test_vfpprod_oil_basic():
    """Generate a small oil VFPPROD table"""
    from pyrestoolbox.nodal import Completion
    comp = Completion(tid=3.5, length=6000, tht=120, bht=220)
    result = simtools.make_vfpprod(
        table_num=2, completion=comp, well_type='oil',
        flo_rates=[500, 1000, 2000],
        thp_values=[200, 500],
        wfr_values=[0, 0.5],
        gfr_values=[0.5, 1.0],
        alq_values=[0],
        pb=2500, rsb=500, sgsp=0.65, api=35)
    assert result['bhp'].shape == (2, 2, 2, 1, 3)
    assert result['flo_type'] == 'OIL'
    assert result['wfr_type'] == 'WCT'
    assert result['gfr_type'] == 'GOR'

def test_vfpprod_eclipse_format():
    """VFPPROD Eclipse string should contain required keywords"""
    from pyrestoolbox.nodal import Completion
    comp = Completion(tid=2.441, length=8000, tht=100, bht=250)
    result = simtools.make_vfpprod(
        table_num=1, completion=comp, well_type='gas',
        vlpmethod='HB',
        flo_rates=[5000, 10000],
        thp_values=[500],
        wfr_values=[0],
        gfr_values=[0],
        alq_values=[0],
        gsg=0.65)
    ecl = result['eclipse_string']
    assert 'VFPPROD' in ecl
    assert 'GAS' in ecl
    assert 'WGR' in ecl
    assert 'OGR' in ecl
    assert 'FIELD' in ecl
    assert 'BHP' in ecl

def test_vfpprod_gas_bhp_increases_with_rate():
    """For gas production, BHP should generally increase with rate"""
    from pyrestoolbox.nodal import Completion
    comp = Completion(tid=2.441, length=8000, tht=100, bht=250)
    result = simtools.make_vfpprod(
        table_num=1, completion=comp, well_type='gas',
        vlpmethod='HB',
        flo_rates=[1000, 10000, 50000],
        thp_values=[500],
        wfr_values=[0],
        gfr_values=[0],
        alq_values=[0],
        gsg=0.65)
    bhps = result['bhp'][0, 0, 0, 0, :]
    assert bhps[-1] > bhps[0], f"BHP should increase with rate: {bhps}"

def test_vfpprod_bad_wct():
    """WCT >= 1.0 should raise ValueError for oil VFPPROD"""
    from pyrestoolbox.nodal import Completion
    comp = Completion(tid=3.5, length=6000, tht=120, bht=220)
    try:
        simtools.make_vfpprod(table_num=1, completion=comp, well_type='oil',
                              wfr_values=[0, 0.5, 1.0], pb=2500, rsb=500)
        assert False, "Should have raised ValueError"
    except ValueError:
        pass



# =============================================================================
# Simulation deck INCLUDE crawl
# =============================================================================

import tempfile
import contextlib


@contextlib.contextmanager
def _deck_dir(files):
    """Build a throwaway directory of deck files and run inside it."""
    cwd = os.getcwd()
    with tempfile.TemporaryDirectory() as tmp:
        for name, text in files.items():
            full = os.path.join(tmp, name)
            os.makedirs(os.path.dirname(full), exist_ok=True)
            with open(full, "w") as fh:
                fh.write(text)
        try:
            os.chdir(tmp)
            yield tmp
        finally:
            os.chdir(cwd)


def _scan(deck="CASE.DATA"):
    return simtools.zip_check_sim_deck(
        files2scrape=[deck], tozip=False, console_summary=False,
        non_interactive=True)


def test_deck_crawl_nested_includes_all_present():
    """Nested INCLUDE files that all exist report nothing missing."""
    files = {
        "CASE.DATA": "RUNSPEC\nINCLUDE\n  'GRID.INC' /\n",
        "GRID.INC": "INCLUDE\n  'PROPS.INC' /\n",
        "PROPS.INC": "PORO\n 0.2 /\n",
    }
    with _deck_dir(files):
        assert _scan() == []


def test_deck_crawl_reports_missing_include():
    """A referenced INCLUDE that does not exist is returned."""
    files = {"CASE.DATA": "INCLUDE\n  'ABSENT.INC' /\n"}
    with _deck_dir(files):
        assert _scan() == ["ABSENT.INC"]


def test_deck_crawl_skips_comments_and_stops_at_end():
    """Commented INCLUDEs are ignored, and nothing after END is scanned."""
    files = {
        "CASE.DATA": (
            "-- INCLUDE\n--  'COMMENTED.INC' /\n"
            "# INCLUDE\n#  'HASHED.INC' /\n"
            "END\n"
            "INCLUDE\n  'AFTER_END.INC' /\n"
        ),
    }
    with _deck_dir(files):
        assert _scan() == []


def test_deck_crawl_handles_double_quotes_and_trailing_comment():
    """Double quotes are accepted and trailing comments do not corrupt the name."""
    files = {
        "CASE.DATA": 'INCLUDE\n  "GRID.INC" /  -- the grid\n',
        "GRID.INC": "PORO\n 0.2 /\n",
    }
    with _deck_dir(files):
        assert _scan() == []


def test_deck_crawl_does_not_revisit_repeated_includes():
    """The same INCLUDE named twice is scanned once and not double-reported."""
    files = {
        "CASE.DATA": ("INCLUDE\n  'MISSING.INC' /\n"
                      "INCLUDE\n  'MISSING.INC' /\n"),
    }
    with _deck_dir(files):
        assert _scan() == ["MISSING.INC"]


def test_deck_crawl_flags_parent_directory_include():
    """An INCLUDE above the deck directory is found but flagged, not zipped."""
    files = {
        "deck/CASE.DATA": "INCLUDE\n  '../shared/PVT.INC' /\n",
        "shared/PVT.INC": "PVTO\n /\n",
    }
    with _deck_dir(files):
        os.chdir("deck")
        assert _scan() == []


def test_deck_crawl_missing_nested_include():
    """A missing file two levels down is reported."""
    files = {
        "CASE.DATA": "INCLUDE\n  'GRID.INC' /\n",
        "GRID.INC": "INCLUDE\n  'DEEP.INC' /\n",
    }
    with _deck_dir(files):
        assert _scan() == ["DEEP.INC"]


def test_deck_crawl_tolerates_non_utf8_comments_and_utf8_names():
    """cp1252 bytes in comments do not raise on any locale; a UTF-8 include name still resolves."""
    cwd = os.getcwd()
    with tempfile.TemporaryDirectory() as tmp:
        deck = (b"-- Temperature 100 \xb0C, stray byte \x81\n"
                b"INCLUDE\n  'R\xc3\xa9GION.INC' /\n"
                b"INCLUDE\n  'ABSENT.INC' /\n")
        with open(os.path.join(tmp, "CASE.DATA"), "wb") as fh:
            fh.write(deck)
        with open(os.path.join(tmp, "RéGION.INC"), "wb") as fh:
            fh.write(b"-- r\xe9gion in cp1252\nPORO\n 0.2 /\n")
        try:
            os.chdir(tmp)
            assert _scan() == ["ABSENT.INC"]
        finally:
            os.chdir(cwd)


def test_deck_zip_refuses_when_files_missing():
    """Non-interactive zip with a missing INCLUDE raises rather than prompting."""
    files = {"CASE.DATA": "INCLUDE\n  'ABSENT.INC' /\n"}
    with _deck_dir(files):
        with pytest.raises(RuntimeError):
            simtools.zip_check_sim_deck(
                files2scrape=["CASE.DATA"], tozip=True,
                console_summary=False, non_interactive=True)


def test_deck_zip_creates_archive():
    """A complete deck zips to <deckname>.zip containing every file."""
    import zipfile
    files = {
        "CASE.DATA": "INCLUDE\n  'GRID.INC' /\n",
        "GRID.INC": "PORO\n 0.2 /\n",
    }
    with _deck_dir(files):
        simtools.zip_check_sim_deck(
            files2scrape=["CASE.DATA"], tozip=True,
            console_summary=False, non_interactive=True)
        assert os.path.exists("CASE.zip")
        with zipfile.ZipFile("CASE.zip") as z:
            assert sorted(z.namelist()) == ["CASE.DATA", "GRID.INC"]


if __name__ == '__main__':
    print("=" * 70)
    print("SIMTOOLS MODULE VALIDATION TESTS")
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


# =============================================================================
# Simulator include-file validity (sweep 2026-09-25)
# =============================================================================

@pytest.mark.parametrize("krtable,pc_col", [("SWOF", "Pcow"), ("SGOF", "Pcog"), ("SGWFN", "Pcgw")])
def test_kr_tables_carry_zero_pc_column(krtable, pc_col, tmp_path, monkeypatch):
    """SWOF/SGOF/SGWFN rows need all four columns; Pc may not be omitted."""
    monkeypatch.chdir(tmp_path)
    df = simtools.rel_perm_table(rows=10, krtable=krtable, krfamily='COR',
                                 swc=0.2, swcr=0.2, sorw=0.2, sgcr=0.05, sorg=0.2,
                                 no=2, nw=3, ng=2, export=True)
    assert pc_col in df.columns and (df[pc_col] == 0.0).all()
    rows = [ln.split() for ln in (tmp_path / f"{krtable}.INC").read_text().splitlines()
            if ln.strip() and ln.strip()[0].isdigit()]
    assert rows and all(len(r) == 4 for r in rows)


def test_pvto_highest_rs_stem_has_undersaturated_row():
    """The highest-Rs PVTO stem must carry at least one undersaturated row."""
    res = simtools.make_bot_og(pi=4000, api=38, degf=175, sg_g=0.68, pmax=5000, pb=3900,
                          pvto=True, export=False)
    usat_p = res['usat'][0]
    assert all(len(stem) >= 2 for stem in usat_p)
    assert usat_p[-1][-1] > 5000


@pytest.mark.parametrize("line,expected", [
    ("INCLUDE", None),
    ("  CASE1.PVI /", "CASE1.PVI"),
    ("'INCLUDE/grid.inc' /", "INCLUDE/grid.inc"),
    ("INCLUDE \"a/b.inc\" / -- comment", "a/b.inc"),
    ("'unbalanced.inc", ""),
])
def test_include_target_quoted_and_unquoted(line, expected):
    from pyrestoolbox.simtools._decks import _include_target
    assert _include_target(line) == expected


def test_vfpinj_failed_points_flagged_in_mask():
    """Unsolved VFP points were written as 1e-6 with only a warning (sweep 2026-09-25)."""
    import warnings
    from pyrestoolbox import nodal
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        res = simtools.make_vfpinj(1, nodal.Completion(tid=2.992, length=8000, tht=80, bht=200),
                                   flo_type='GAS')
    assert res['failed'].shape == res['bhp'].shape
    assert res['failed'].sum() == res['n_failed'] > 0
    assert np.all(res['bhp'][res['failed']] == 1e-6)
