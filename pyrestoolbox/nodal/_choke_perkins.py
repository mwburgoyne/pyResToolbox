"""
Perkins (1993) mechanistic multiphase choke model: isentropic flow of a gas, oil and
water mixture through a choke, critical and subcritical, from the general energy
equation.

Perkins, T.K. (1993), Critical and Subcritical Flow of Multiphase Mixtures Through
Chokes, SPE Drilling & Completion 8(4), 271-276, doi:10.2118/20633-PA.
"""

import math
import warnings
from dataclasses import dataclass

import pyrestoolbox.gas as gas
from pyrestoolbox.constants import (R, psc, tscr, degF2R, MW_AIR, WDEN, CUFTperBBL,
                                    BAR_TO_PSI, PSI_TO_BAR, degc_to_degf, MM_TO_IN,
                                    MSCF_TO_SM3, STB_TO_SM3, SM3_TO_STB,
                                    SM3_PER_SM3_TO_SCF_PER_STB)
from pyrestoolbox.shared_fns import validate_pe_inputs

__all__ = ['choke_flow_perkins']

# Average discharge coefficient K = w_actual / w_isentropic over the paper's 1,432
# critical and subcritical data sets (Table 3; 15.41% standard deviation). Per-set best
# values ranged 0.777-0.899.
_PERKINS_CD = 0.826
# Eq. 2 (after Lasater 1958): gas solubility in oil, scf/STB,
# Rs = [p gamma_g / (T + 460) / (0.023 gamma_o^3.8)]^1.17647, T in degF
_PK_RS_A, _PK_RS_GO_EXP, _PK_RS_EXP, _PK_T_ABS = 0.023, 3.8, 1.17647, 460.0
# Eq. 3: oil FVF, Bo = [1 + 0.00033 (T - 60) / gamma_o^1.8297] [1 + 0.00048 Rs]
_PK_BO_T, _PK_BO_GO_EXP, _PK_BO_RS = 0.00033, 1.8297, 0.00048
# Eq. 4 (after Dodson & Standing 1944): gas solubility in pure water, scf/bbl,
# Rsw = [0.013 - 3e-5 T] p - 2.8e-5 p^1.6
_PK_RSW = (0.013, 3e-5, 2.8e-5, 1.6)
# Eqs. 5-6: water FVF, Bw = 0.999 / gamma_w - 1e-6 p,
# gamma_w = 1.004 - 1.366e-5 T - 9.503e-7 T^2
_PK_BW = (0.999, 1e-6)
_PK_GW = (1.004, 1.366e-5, 9.503e-7)
# Water heat capacity, Btu/(lbm degF): the paper's constant Cvw = 778 ft-lbf/(lbm degF)
_PK_CVW = 1.0
# Oil heat capacity, Btu/(lbm degF): Cragoe (1929), Thermal Properties of Petroleum
# Products, US Bureau of Standards Misc. Publ. 97, c = (0.388 + 0.00045 T) / sqrt(gamma_o),
# the relation behind Kern's (1950) chart that the paper's Eq. 1 linearises in API. Eq. 1
# as printed carries a temperature coefficient (0.0051 + 1.167e-5 API) about ten times
# Cragoe's (it gives 0.97 Btu/(lbm degF) for a 35 API oil at 100 degF, Cragoe 0.47), so
# Cragoe's form is used.
_CRAGOE_A, _CRAGOE_B = 0.388, 0.00045
# Eq. 7: pressure recovery downstream of the throat (Perry 1950 orifice loss),
# p3 = p1 - (p1 - p4) / [1 - (dc / dd)^1.85]
_PK_RECOVERY_EXP = 1.85
_BTU_TO_FTLBF = 778.169
_GC = 32.174                         # lbm ft / (lbf s^2)
_R_BTU = 1.98588                     # Btu / (lbmol degR)
_SQIN_PER_SQFT = 144.0
_SEC_PER_DAY = 86400.0
_KG_PER_LBM = 0.45359237
# Fixed-point iteration on n at the mean pressure and temperature (Appendix C, steps 5-7)
_PK_N_TOL, _PK_N_MAXIT = 1e-10, 50


@dataclass
class _PerkinsFluid:
    """Upstream state per lbm of flowing mixture (frozen composition through the choke)."""
    fg: float           # free-gas mass fraction
    vg1: float          # free-gas volume per lbm mixture at p1, ft3/lbm (f_g v1)
    vl: float           # liquid volume per lbm mixture, ft3/lbm (f_o/rho_o + f_w/rho_w)
    cl: float           # liquid heat capacity per lbm mixture, Btu/(lbm degF) (f_o Cvo + f_w Cvw)
    mw: float           # gas molecular weight
    t1r: float          # upstream temperature, degR
    mass_per_stb: float  # lbm of mixture per STB of total liquid


def _oil_props(p, degf, gamma_o, sg, gas_avail):
    """Dissolved gas (scf/STB oil), oil FVF and Cragoe heat capacity, Eqs. 2-3."""
    rs_sat = (p * sg / (degf + _PK_T_ABS) / (_PK_RS_A * gamma_o ** _PK_RS_GO_EXP)) ** _PK_RS_EXP
    rs = min(rs_sat, gas_avail)
    bo = (1.0 + _PK_BO_T * (degf - 60.0) / gamma_o ** _PK_BO_GO_EXP) * (1.0 + _PK_BO_RS * rs)
    cvo = (_CRAGOE_A + _CRAGOE_B * degf) / math.sqrt(gamma_o)
    return rs, bo, cvo


def _water_props(p, degf):
    """Gas solubility in water (scf/bbl) and water FVF, Eqs. 4-6."""
    a, b, c, e = _PK_RSW
    rsw = max(0.0, (a - b * degf) * p - c * p ** e)
    gamma_w = _PK_GW[0] - _PK_GW[1] * degf - _PK_GW[2] * degf ** 2
    return rsw, _PK_BW[0] / gamma_w - _PK_BW[1] * p


def _perkins_fluid(p1, degf, glr, wc, api, sg, zkw):
    """Phase split and specific volumes at upstream conditions, per lbm of mixture."""
    gamma_o = 141.5 / (api + 131.5)
    mw = sg * MW_AIR
    rho_gsc = psc * mw / (R * tscr)                  # lbm/scf
    q_o, q_w = 1.0 - wc, wc                          # STB per STB of liquid
    rs, bo, cvo = _oil_props(p1, degf, gamma_o, sg, glr / q_o if q_o > 0 else 0.0)
    gas_o = rs * q_o
    rsw, bw = _water_props(p1, degf)
    gas_w = min(rsw * q_w, glr - gas_o)
    free = max(0.0, glr - gas_o - gas_w)
    m_o = q_o * CUFTperBBL * gamma_o * WDEN + gas_o * rho_gsc
    m_w = q_w * CUFTperBBL * WDEN + gas_w * rho_gsc
    m_g = free * rho_gsc
    m = m_o + m_w + m_g
    vg1 = 0.0
    if m_g > 0:
        z1 = float(gas.gas_z(p=p1, sg=sg, degf=degf, **zkw))
        vg1 = m_g / m * z1 * R * (degf + degF2R) / (p1 * mw)
    vl = (q_o * bo + q_w * bw) * CUFTperBBL / m
    return _PerkinsFluid(fg=m_g / m, vg1=vg1, vl=vl, cl=(m_o * cvo + m_w * _PK_CVW) / m,
                         mw=mw, t1r=degf + degF2R, mass_per_stb=m)


def _gas_cv_ratio(p, degf, sg, zkw):
    """Gas Cv (Btu/(lbm degF), Eq. A-17 with the real-gas Cp/Cv) and F = Cp/Cv."""
    th = gas.gas_thermal(p=p, sg=sg, degf=degf, **zkw)
    f = float(th['Cp'] / th['Cv'])
    z = float(gas.gas_z(p=p, sg=sg, degf=degf, zmethod='BNS', cmethod='BNS', **zkw))
    return z * _R_BTU / (sg * MW_AIR * (f - 1.0)), f


def _polytropic_n(fl, cvg, f):
    """Polytropic expansion exponent, Eq. A-19."""
    num = fl.fg * f * cvg + fl.cl
    den = fl.fg * cvg + fl.cl
    return num / den if den > 0 else 1.0


def _isentropic_flux(pr, p1, fl, cvg, n, area_ratio):
    """Isentropic mass flux at the throat, lbm/(ft2 s), Eqs. A-26 and A-27.

    Written with phase volumes per lbm of mixture (f_g v1 and f_o/rho_o + f_w/rho_w), so
    the gas-free limit stays finite: lambda 144 p1 v1 = 144 p1 f_g v1 + (sum f Cv) T1.
    """
    c_mix = (fl.fg * cvg + fl.cl) * _BTU_TO_FTLBF          # ft-lbf/(lbm degR)
    expo = (n - 1.0) / n
    energy = ((_SQIN_PER_SQFT * p1 * fl.vg1 + c_mix * fl.t1r) * (1.0 - pr ** expo)
              + _SQIN_PER_SQFT * p1 * fl.vl * (1.0 - pr))
    v2 = fl.vg1 * pr ** (-1.0 / n) + fl.vl
    approach = 1.0 - area_ratio ** 2 * ((fl.vg1 + fl.vl) / v2) ** 2
    return math.sqrt(2.0 * _GC * max(energy, 0.0) / approach) / v2


def _critical_ratio(p1, fl, cvg, n, area_ratio):
    """Throat ratio maximising the isentropic flux at fixed n (Eq. A-29)."""
    from scipy.optimize import minimize_scalar
    if fl.fg <= 0:
        return 0.0          # incompressible: flux rises to pr = 0, never critical
    res = minimize_scalar(lambda pr: -_isentropic_flux(pr, p1, fl, cvg, n, area_ratio),
                          bounds=(1e-8, 1.0 - 1e-10), method='bounded',
                          options={'xatol': 1e-13})
    return float(res.x)


def _perkins_state(p1, p4, degf, fluid_at, geom, zkw):
    """Critical ratio, throat ratio used, n and isentropic flux at upstream pressure p1.

    Appendix C: the critical ratio solves Eq. A-29 with n evaluated at the mean of the
    upstream and throat pressures and temperatures (T2 from Eq. C-1), iterated.
    """
    fl = fluid_at(p1)
    area_ratio, d_ratio = geom
    sg = fl.mw / MW_AIR
    cvg, f = _gas_cv_ratio(p1, degf, sg, zkw) if fl.fg > 0 else (0.0, 1.0)
    n = _polytropic_n(fl, cvg, f)
    yc = _critical_ratio(p1, fl, cvg, n, area_ratio)
    for _ in range(_PK_N_MAXIT if fl.fg > 0 else 0):
        t2r = fl.t1r * yc ** ((n - 1.0) / n)
        p_bar, t_bar = 0.5 * p1 * (1.0 + yc), 0.5 * (fl.t1r + t2r) - degF2R
        cvg, f = _gas_cv_ratio(p_bar, t_bar, sg, zkw)
        n_new = _polytropic_n(fl, cvg, f)
        yc = _critical_ratio(p1, fl, cvg, n_new, area_ratio)
        if abs(n_new - n) < _PK_N_TOL:
            n = n_new
            break
        n = n_new
    p3 = p1 - (p1 - p4) / (1.0 - d_ratio ** _PK_RECOVERY_EXP)
    critical = p3 <= yc * p1
    pr = yc if critical else p3 / p1
    return {'yc': yc, 'pr': pr, 'critical': critical, 'n': n, 'fluid': fl,
            'flux': _isentropic_flux(pr, p1, fl, cvg, n, area_ratio)}


def _perkins_rate(p1, p4, size, degf, fluid_at, dims, cd, zkw):
    """Total liquid rate (STB/d) through a size/64 in choke, and the state behind it."""
    d_up, d_down = dims
    dc = size / 64.0
    geom = (0.0 if d_up is None else (dc / d_up) ** 2,
            0.0 if d_down is None else dc / d_down)
    st = _perkins_state(p1, p4, degf, fluid_at, geom, zkw)
    area = math.pi / 4.0 * (dc / 12.0) ** 2
    st['w'] = cd * st['flux'] * area                        # lbm/s, Eq. 8 / C-4
    return st['w'] * _SEC_PER_DAY / st['fluid'].mass_per_stb, st


def _perkins_inputs(p_up, p_down, q_liq, glr, degf, d_up, d_down, metric):
    """Field-unit conversion and checks for choke_flow_perkins."""
    if metric:
        p_up = None if p_up is None else p_up * BAR_TO_PSI
        p_down = p_down * BAR_TO_PSI
        q_liq = None if q_liq is None else q_liq * SM3_TO_STB
        glr = glr * SM3_PER_SM3_TO_SCF_PER_STB
        degf = degc_to_degf(degf)
        d_up = None if d_up is None else d_up * MM_TO_IN
        d_down = None if d_down is None else d_down * MM_TO_IN
    if glr < 0:
        raise ValueError(f"glr must not be negative, got {glr}")
    if q_liq is not None and q_liq <= 0:
        raise ValueError(f"q_liq must be positive, got {q_liq}")
    for name, d in (('d_up', d_up), ('d_down', d_down)):
        if d is not None and d <= 0:
            raise ValueError(f"{name} must be positive, got {d}")
    validate_pe_inputs(p=p_down, degf=degf)
    if p_up is not None:
        validate_pe_inputs(p=p_up)
        if p_up <= p_down:
            raise ValueError(f"p_up ({p_up:.6g} psia) must exceed p_down ({p_down:.6g} psia)")
    return p_up, p_down, q_liq, glr, degf, d_up, d_down


def _check_fluid_args(wc, api, cd, size, d_up, d_down, metric):
    if not 0 <= wc <= 1:
        raise ValueError(f"wc must be in [0, 1], got {wc}")
    if wc < 1 and not 0 < api < 100:
        raise ValueError(f"api must be in (0, 100), got {api}")
    if not 0 < cd <= 1.0:
        raise ValueError(f"Need 0 < cd <= 1, got {cd}")
    if size is not None:
        if size <= 0:
            raise ValueError(f"size must be positive, got {size}")
        scale = MM_TO_IN if metric else 1.0
        d_min = min(d for d in (d_up, d_down, math.inf) if d is not None) * scale
        if size / 64.0 >= d_min:
            raise ValueError(f"Choke ({size / 64.0:.4g} in) must be smaller than the pipe "
                             f"({d_min:.4g} in)")


def choke_flow_perkins(p_down, degf, glr, p_up=None, q_liq=None, size=None, wc=0.0,
                       api=45.0, sg=0.65, d_up=None, d_down=None, cd=_PERKINS_CD,
                       co2=0, h2s=0, n2=0, h2=0, metric=False):
    """Perkins (1993) mechanistic multiphase choke model, critical and subcritical.

    Isentropic flow of a gas, oil and water mixture from the general energy equation
    (SPE Drilling & Completion 8(4) 271, doi:10.2118/20633-PA). Give exactly two of
    p_up, q_liq and size; the third is solved. Each phase has its own heat capacity in
    the polytropic exponent n (Eq. A-19); the critical throat ratio is the one that
    maximises the isentropic mass flux (Eq. A-29), with n evaluated at the mean
    upstream-throat pressure and temperature and iterated (Appendix C). The throat
    pressure for subcritical flow comes from the downstream pressure through the
    pressure-recovery relation of Eq. 7 when d_down is given (otherwise p3 = p_down);
    flow is critical when that falls at or below the critical throat pressure. The
    rate is the isentropic rate times cd (Eq. 8).

    glr is the total producing gas-liquid ratio: gas dissolved in oil (Eq. 2) and water
    (Eq. 4) at upstream conditions is subtracted, and phase composition is frozen
    through the choke. Oil FVF, water FVF and the water heat capacity are the paper's
    Eqs. 3, 5-6 and 778 ft-lbf/(lbm degF); oil heat capacity is Cragoe (1929), since
    the paper's Eq. 1 is misprinted. Gas Z and Cp/Cv come from the BNS EOS
    (gas.gas_z, gas.gas_thermal) in place of the paper's methane-only Vennix-Kobayashi
    equation and Johnson tables; Cv follows Eq. A-17.

    p_down: Recovered downstream pressure (psia | barsa)
    degf: Upstream temperature (deg F | deg C)
    glr: Total producing gas-liquid ratio, free plus dissolved (scf/STB | sm3/sm3)
    p_up: Upstream pressure (psia | barsa)
    q_liq: Total liquid rate, oil plus water at stock-tank conditions (STB/d | sm3/d)
    size: Choke diameter in 64ths of an inch (both unit systems)
    wc: Water cut, fraction of q_liq (default 0)
    api: Stock-tank oil gravity, deg API (default 45)
    sg: Gas SG relative to air (default 0.65)
    d_up: Upstream pipe ID (in | mm); None (default) neglects the approach velocity
    d_down: Downstream pipe ID (in | mm); None (default) takes the throat-exit pressure
        as p_down (no recovery)
    cd: Discharge coefficient (default 0.826, the paper's average over 1,432 data sets)
    co2, h2s, n2, h2: Mole fractions in the gas
    metric: If True, inputs and outputs in Eclipse METRIC units

    Returns dict with 'p_up' (psia | barsa), 'q_liq', 'q_oil', 'q_water' (STB/d |
    sm3/d), 'q_gas' (total gas, Mscf/d | sm3/d), 'size' (64ths), 'critical' (bool),
    'y_crit' (critical throat/upstream pressure ratio), 'y' (throat ratio used),
    'p_throat' (psia | barsa), 'n' (polytropic exponent), 'x' (free-gas mass
    fraction upstream) and 'mass_rate' (lbm/s | kg/s).
    """
    if sum(v is None for v in (p_up, q_liq, size)) != 1:
        raise ValueError("Give exactly two of p_up, q_liq and size")
    _check_fluid_args(wc, api, cd, size, d_up, d_down, metric)
    p_up, p_down, q_liq, glr, degf, d_up, d_down = _perkins_inputs(
        p_up, p_down, q_liq, glr, degf, d_up, d_down, metric)
    validate_pe_inputs(sg=sg, co2=co2, h2s=h2s, n2=n2, h2=h2)
    zkw = dict(co2=co2, h2s=h2s, n2=n2, h2=h2)
    zkw_z = dict(zkw, zmethod='BNS', cmethod='BNS')
    dims = (d_up, d_down)

    def fluid_at(p1):
        return _perkins_fluid(p1, degf, glr, wc, api, sg, zkw_z)

    def rate(p1, s):
        return _perkins_rate(p1, p_down, s, degf, fluid_at, dims, cd, zkw)

    if q_liq is None:
        q_liq, st = rate(p_up, size)
    elif size is None:
        size = _perkins_size(q_liq, p_up, rate, d_up, d_down)
        q_liq, st = rate(p_up, size)
    else:
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            p_up = _perkins_p_up(p_down, q_liq, lambda p1: rate(p1, size)[0])
        q_liq, st = rate(p_up, size)
    return _perkins_output(p_up, q_liq, size, glr, wc, st, metric)


def _perkins_output(p_up, q_liq, size, glr, wc, st, metric):
    out = {'p_up': p_up, 'q_liq': q_liq, 'q_oil': q_liq * (1.0 - wc), 'q_water': q_liq * wc,
           'q_gas': q_liq * glr / 1000.0, 'size': size, 'critical': st['critical'],
           'y_crit': st['yc'], 'y': st['pr'], 'p_throat': st['pr'] * p_up, 'n': st['n'],
           'x': st['fluid'].fg, 'mass_rate': st['w']}
    if metric:
        for key in ('p_up', 'p_throat'):
            out[key] *= PSI_TO_BAR
        for key in ('q_liq', 'q_oil', 'q_water'):
            out[key] *= STB_TO_SM3
        out['q_gas'] *= MSCF_TO_SM3
        out['mass_rate'] *= _KG_PER_LBM
    return out


def _perkins_size(q_liq, p_up, rate, d_up, d_down):
    """Choke size (64ths) delivering q_liq; the rate rises with size."""
    from scipy.optimize import brentq
    d_min = min(d for d in (d_up, d_down, math.inf) if d is not None)
    hi = 64.0 * d_min * (1.0 - 1e-6) if math.isfinite(d_min) else 64.0
    while not math.isfinite(d_min) and rate(p_up, hi)[0] < q_liq:
        hi *= 2.0
        if hi > 64.0 * 1e3:
            raise ValueError(f"No choke size delivers {q_liq:.6g} STB/d")
    if rate(p_up, hi)[0] < q_liq:
        raise ValueError(f"{q_liq:.6g} STB/d needs a choke larger than the pipe")
    return brentq(lambda s: rate(p_up, s)[0] - q_liq, 1e-6, hi, xtol=1e-12, rtol=1e-13)


def _perkins_p_up(p_down, q_liq, rate_of_p1):
    """Upstream pressure delivering q_liq; the rate rises with p_up at fixed p_down."""
    from scipy.optimize import brentq
    lo, hi = p_down * (1.0 + 1e-9), 2.0 * p_down
    while rate_of_p1(hi) < q_liq:
        if hi > 1e5:
            raise ValueError(f"No upstream pressure below 100,000 psia delivers {q_liq:.6g} STB/d")
        hi *= 2.0
    return brentq(lambda p1: rate_of_p1(p1) - q_liq, lo, hi, xtol=1e-10, rtol=1e-12)
