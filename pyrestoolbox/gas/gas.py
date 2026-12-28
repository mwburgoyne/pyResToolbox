#!/usr/bin/python3
# -*- coding: utf-8 -*-

"""
    pyResToolbox - A collection of Reservoir Engineering Utilities
              Copyright (C) 2022, Mark Burgoyne

    This program is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    This program is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    The GNU General Public License can be found in the LICENSE directory,
    and at  <https://www.gnu.org/licenses/>.

          Contact author at mark.w.burgoyne@gmail.com

Gas PVT and flow rate calculations.

Functions
---------
gas_z           Z-factor (DAK, HY, or BNS methods)
gas_ug          Gas viscosity (cP)
gas_thermal     Enthalpy, Cp, Cv and Joule-Thomson coefficient (BNS only)
gas_bg          Gas formation volume factor (rcf/scf)
gas_cg          Gas compressibility (1/psi)
gas_den         Gas density (lb/cuft)
gas_sg          Gas specific gravity from composition
gas_tc_pc       Pseudocritical temperature & pressure
gas_dmp         Gas pseudopressure difference
gas_ponz2p      Convert P/Z to pressure
gas_grad2sg     Invert gas gradient to SG
gas_fws_sg      Fresh-water-saturated gas SG
gas_water_content  Equilibrium water content of gas
gas_rate_radial Radial gas flow rate (Mscf/d)
gas_rate_linear Linear gas flow rate (Mscf/d)
darcy_gas       Darcy gas rate from pseudopressure difference
gas_hydrate     Gas hydrate formation prediction and inhibitor calculations
gas_hvf_beta    Forchheimer β via Firoozabadi-Katz / Jones / Tek-Coats-Katz
gas_non_darcy_skin          Rate-dependent (HVF) skin S_hvf = D·q_g
gas_partial_penetration_skin  Streltsova-Adams partial-penetration pseudoskin

Classes
-------
GasPVT          Convenience wrapper storing gas composition & method choices
HydrateResult   Dataclass returned by gas_hydrate()
"""

__all__ = [
    'gas_z', 'gas_ug', 'gas_thermal', 'gas_bg', 'gas_cg', 'gas_den', 'gas_sg',
    'gas_tc_pc', 'gas_dmp', 'gas_ponz2p', 'gas_grad2sg', 'gas_fws_sg',
    'gas_water_content', 'gas_rate_radial', 'gas_rate_linear', 'darcy_gas',
    'gas_hydrate', 'gas_deliverability',
    'gas_hvf_beta', 'gas_non_darcy_skin', 'gas_partial_penetration_skin',
    'GasPVT', 'HydrateResult', 'DeliverabilityResult',
    # Enum classes re-exported for convenience (gas.z_method.DAK, etc.)
    'z_method', 'c_method', 'hyd_method', 'inhibitor',
]

import math
import warnings
import numpy as np
import numpy.typing as npt
from typing import Tuple
from dataclasses import dataclass

from pyrestoolbox.classes import z_method, c_method, hyd_method, inhibitor
from pyrestoolbox.shared_fns import convert_to_numpy, process_output, check_2_inputs, bisect_solve, validate_pe_inputs
from pyrestoolbox.validate import validate_methods
from pyrestoolbox.constants import (R, psc, tsc, degF2R, scf_per_mol, CUFTperBBL, WDEN, MW_CO2, MW_H2S, MW_N2, MW_AIR, MW_H2, MW_HE,
    BAR_TO_PSI, PSI_TO_BAR, degc_to_degf, degf_to_degc,
    M_TO_FT, SQM_TO_SQFT,
    LBCUFT_TO_KGM3, INVPSI_TO_INVBAR,
    PSI2CP_TO_BAR2CP, BARM_TO_PSIFT,
    MSCF_TO_SM3, STB_PER_MMSCF_TO_SM3_PER_SM3,
    SM3_PER_SM3_TO_STB_PER_MMSCF,
    D_PER_SM3_TO_D_PER_MSCF,
    LB_PER_MMSCF_TO_KG_PER_SM3, GAL_PER_MMSCF_TO_L_PER_SM3)

# Hydrate prediction lives in _hydrate.py; re-exported here so the public API
# (pyrestoolbox.gas.gas_hydrate / HydrateResult) is unchanged. _hydrate imports
# gas_water_content lazily, so there is no circular import.
from pyrestoolbox.gas._hydrate import gas_hydrate, HydrateResult
# Deliverability-test fits live in _deliverability.py (gas_dmp imported lazily there).
from pyrestoolbox.gas._deliverability import gas_deliverability, DeliverabilityResult

# Precomputed Gauss-Legendre nodes/weights for pseudopressure integration
_GL7_NODES, _GL7_WEIGHTS = np.polynomial.legendre.leggauss(7)
_GL10_NODES, _GL10_WEIGHTS = np.polynomial.legendre.leggauss(10)

# gas_grad2sg bisection bounds. Lower = pure H2 SG (physical minimum for
# H2-blend support); upper = 3.0 covers pure CO2 (SG ~1.53) with margin.
_Z_EXIT_RESIDUAL = 1e-4  # DAK residual above this at exit means no single-phase root
_GRAD2SG_SG_LO = MW_H2 / MW_AIR


def _rust_cmethod(cmethod):
    """Critical-property method name to hand the Rust batch paths.

    Rust implements SUT and BNS. For SUT and PMC the caller has already
    resolved the mixture tc/pc, which Rust takes as final for DAK/HY, so PMC
    runs there as 'SUT' with PMC's tc/pc (identical to 5e-16).
    """
    return 'BNS' if cmethod.name in ('BNS', 'BUR') else 'SUT'


def _inert_sg(co2, h2s, n2, h2, he=0):
    """Specific gravity contributed by the non-hydrocarbon fractions alone."""
    return (co2 * MW_CO2 + h2s * MW_H2S + n2 * MW_N2 + h2 * MW_H2 + he * MW_HE) / MW_AIR


def _check_sg_vs_inerts(sg, co2, h2s, n2, h2, he=0):
    """Raise if the mixture sg leaves a non-positive hydrocarbon sg.

    sg includes the inerts, so it cannot be at or below what they alone
    contribute: SUT/PMC would return a negative Tc (Z ~ -1e8) and BNS would
    silently clamp the hydrocarbon to methane.
    """
    inert_sg = _inert_sg(co2, h2s, n2, h2, he)
    if (co2 + h2s + n2 + h2 + he) < 1.0 - 1e-6 and sg <= inert_sg:
        raise ValueError(
            f"Gas sg={sg} is not consistent with the stated inert fractions: the inerts "
            f"alone contribute sg {inert_sg:.4f}, leaving a non-positive hydrocarbon sg. "
            f"sg is the whole-mixture gravity, inerts included."
        )
_GRAD2SG_SG_HI = 3.0

# =============================================================================
# Correlation coefficients — named constants with paper citations
# =============================================================================

# --- Piper, McCain & Corredor (1999) ---
# Eqs 2.4-2.6, 'Petroleum Reservoir Fluid Property Correlations', McCain et al.
_PMC_ALPHA = np.array([0.11582, -0.4582, -0.90348, -0.66026, 0.70729, -0.099397])
_PMC_BETA = np.array([3.8216, -0.06534, -0.42113, -0.91249, 17.438, -3.2191])
_PMC_TCI = np.array([0, 672.35, 547.58, 239.26])   # H2S, CO2, N2 critical T (deg R)
_PMC_PCI = np.array([0, 1306.0, 1071.0, 507.5])    # H2S, CO2, N2 critical P (psia)

# --- Sutton (1985) with Wichert & Aziz (1972) corrections ---
# Eqs 3.47a-b, 3.52-3.54, McCain et al.
_SUT_TPC = (169.2, 349.5, -74.0)           # Tpc = a + b*sg + c*sg^2 (deg R)
_SUT_PPC = (756.8, -131.0, -3.6)           # Ppc = a + b*sg + c*sg^2 (psia)
_SUT_WA = (120.0, 0.9, 1.6, 15.0, 0.5, 4.0)  # Wichert-Aziz epsilon coefficients
# Component critical properties for SUT/PMC mixing (N2, CO2, H2S) — deg R and psia
_IMPUR_TC = (239.26, 547.58, 672.35)       # N2, CO2, H2S critical T (deg R)
_IMPUR_PC = (507.5, 1071.0, 1306.0)        # N2, CO2, H2S critical P (psia)

# --- BNS pseudo-critical fits (Burgoyne, 2025) ---
_BNS_TC_AG = (2695.14765, 274.341701, 343.008)   # Associated gas Tc Michaelis-Menten
_BNS_TC_GC = (1098.10948, 101.529237, 343.008)   # Gas condensate Tc Michaelis-Menten
_BNS_VC_INTERCEPT = 5.518525872412144             # Vc/Zc intercept for pc_fn
_BNS_VC_SLOPE_AG = 0.177497835                    # Associated gas Vc slope
_BNS_VC_SLOPE_GC = 0.170931432                    # Gas condensate Vc slope
_BNS_CH4_MW = 16.0425                             # Methane MW for BNS fits
_BNS_SG_METHANE = _BNS_CH4_MW / MW_AIR             # Methane SG lower bound (16.0425/28.97, as in the reference BNS code)
_BNS_VCVIS_HC = (0.0576710, 1.44383)              # HC Vc linear fit: slope, intercept

# --- Dranchuk & Abou-Kassem (1975) ---
# Eqs 2.7-2.8, 'Petroleum Reservoir Fluid Property Correlations', McCain et al.
_DAK_A = (0.3265, -1.0700, -0.5339, 0.01569, -0.05165,
          0.5475, -0.7361, 0.1844, 0.1056, 0.6134, 0.7210)
_DAK_LEADING = 0.27  # Leading coefficient in DAK reduced density equation

# --- Hall & Yarborough (1973) ---
_HY_COEFFS = (0.06125, -1.2, 14.76, -9.76, 4.58, 90.7, -242.2, 42.4, 2.18, 2.82)

# --- Lee, Gonzalez & Eakin (1966) ---
_LBFT3_PER_GCC = 62.428  # lb/ft3 per g/cm3 (62.42796); not the 62.367 60 degF water density used before 3.8.0
# Eqs 2.14-2.17, 'Petroleum Reservoir Fluid Property Correlations', McCain et al.
_LGE = (3.448, 986.4, 0.01009,    # b coefficients (Eq 2.16)
        2.447, 0.2224,              # c coefficients (Eq 2.17)
        9.379, 0.01607, 209.2, 19.26,  # a coefficients (Eq 2.15)
        0.0001)                     # output scale factor (Eq 2.14)

# --- Stiel-Thodos dilute gas viscosity ---
_ST_LOW = (34e-5, 0.94)              # Low-Tr: coeff, exponent
_ST_HIGH = (17.78e-5, 4.58, -1.67)   # High-Tr: coeff, slope, intercept
_ST_TR_THRESH = 1.5                   # Tr threshold between low/high

# --- Lohrenz-Bray-Clark (LBC) residual viscosity ---
_LBC_POLY = np.array([0.1023, 0.023364, 0.058533, -0.0392852, 0.00926279])
_LBC_OFFSET = 1e-4

# --- Darcy gas flow equation ---
_DARCY_GAS_CONST = 1422  # Field-unit conversion factor for radial gas pseudopressure flow
# Linear-flow constant: the radial pseudopressure solution
# q = k*h*dmp / (1422*T*(ln(re/rw) - 0.75 + S)) embeds the 2*pi of radial
# geometry inside the 1422 factor (1422 = 50300*psc/(pi*tsc) in field units).
# The linear steady-state pseudopressure solution q = k*A*dmp / (C*T*L) has
# no such geometric factor, so the equivalent field-unit constant is
# C = 2*pi*1422 ~ 8934. See e.g. Lee, J. 'Well Testing' (SPE Textbook
# Series Vol. 1) for the radial form; the linear form follows by integrating
# Darcy's law in one dimension with the same unit conversions.
_DARCY_GAS_CONST_LINEAR = 2 * np.pi * _DARCY_GAS_CONST  # ~8934.07

# --- Danesh water content correlation ---
# 'PVT and Phase Behaviour Of Petroleum Reservoir Fluids', Danesh
_DANESH_WC = (47484.0, 69.103501, -13064.76, -7.3037, 0.0000012856,  # vapour pressure term
              -3083.87, 6.69449,                                        # empirical second term
              0.00492, 0.00017672,                                      # salinity correction
              8.32, 42.0)                                               # unit conversion: lb/gal, gal/bbl

# --- Standing condensate MW correlation ---
_STANDING_COND_MW = (240.0, 2.22)  # MW = a - b * API

# --- Non-Darcy / high-velocity-flow skin correlations ---
# "FK": simple log-log fit of the consolidated-rock β(k) data published by
# Firoozabadi & Katz (1979) "An Analysis of High-Velocity Gas Flow Through
# Porous Media," JPT Feb 1979, pp.211-216 (SPE-6827):
#   β[1/ft] = _FK_A * k^(-_FK_N), k in md
_FK_A = 2.172e10
_FK_N = 1.201

# Jones, S.C. (1987) "Using the Inertial Coefficient b to Characterize
# Heterogeneity in Reservoir Rock," SPE-16949:
#   β[1/ft] = _JONES_A * k^(-_JONES_N), k in md
_JONES_A = 6.15e10
_JONES_N = 1.55

# Tek, M.R., Coats, K.H., Katz, D.L. (1962) "The Effect of Turbulence on
# Flow of Natural Gas through Porous Reservoirs," JPT July 1962, pp.799-806:
#   β[1/ft] = _TCK_A / (k^_TCK_NK * φ^_TCK_NPHI), k in md, φ fraction (p. 800;
#   the paper's own worked values, 6.2e7 1/ft at 100 md and φ 0.18, confirm it).
#   Before 3.8.0 this held 1.88e10 / (k^1.47 φ^0.53), a different, unsourced form.
_TCK_A = 5.5e9
_TCK_NK = 1.25
_TCK_NPHI = 0.75

# Non-Darcy coefficient in field units -- Jones (1987) SPE-16949; also
# derivable from Odeh, Moreland & Schueler (1975) "Characterization of a
# Gas Well From One Flow-Test Sequence," JPT Dec 1975, pp.1501-1504.
#   D[day/MSCF] = _D_COATS_KATZ * β[1/ft] * γg * k[md] / (μg[cp] * h[ft] * rw[ft])
_D_COATS_KATZ = 2.222e-15

# Streltsova-Adams partial-penetration series: sum up to _SP_MAX_N terms.
# K_0 decays exponentially for large n·π·rD, but rD ≈ rw/h is typically ~1e-3
# for gas wells, so convergence can require tens of thousands of terms.
# Vectorised evaluation makes this sub-millisecond even at the cap.
_SP_MAX_N = 20000
_SP_CONV_TOL = 1.0e-6  # relative tail-block tolerance used to emit a warning

# Valid β-correlation tags
_BETA_METHODS = ('FK', 'JONES', 'TCK')

def _lge_viscosity(p, t_degr, sg, zee):
    """Lee-Gonzalez-Eakin gas viscosity (cP) at p (psia, scalar or array) and t_degr (deg R)."""
    m = MW_AIR * sg
    rho = m * p / (t_degr * zee * R * _LBFT3_PER_GCC)  # LGE takes rho_g in g/cm3
    b = _LGE[0] + (_LGE[1] / t_degr) + (_LGE[2] * m)  # 2.16
    c = _LGE[3] - (_LGE[4] * b)  # 2.17
    a = ((_LGE[5] + (_LGE[6] * m)) * np.power(t_degr, 1.5) / (_LGE[7] + (_LGE[8] * m) + t_degr))  # 2.15
    return a * _LGE[9] * np.exp(b * np.power(rho, c))  # 2.14

def _h2_method_override(h2, zmethod, cmethod, he=0):
    """Force BNS method when hydrogen or helium is present (only BNS carries them)."""
    if h2 > 0 or he > 0:
        return 'BNS', 'BNS'
    return zmethod, cmethod

def _is_bns_method(method):
    """True if method is BNS/BUR (Enum, string, or legacy alias)."""
    if hasattr(method, 'name'):
        return method.name in ('BNS', 'BUR')
    if isinstance(method, str):
        return method.upper() in ('BNS', 'BUR')
    return False

def _method_label(method):
    """Printable label for a method arg (Enum.name or string)."""
    if hasattr(method, 'name'):
        return method.name
    return str(method)

def _resolve_methods(zmethod, cmethod, h2=0, he=0):
    """Resolve z/c methods with BNS coupling and return validated Enums.

    Policy:
      1. h2 > 0 or he > 0 forces both methods to 'BNS' (documented auto-selection, no warning).
      2. If either method is BNS, force both to BNS and emit UserWarning naming
         the overruled counterpart. Non-BNS methods are not coupled.

    User-supplied tc/pc are always respected within the resulting method:
    for BNS they replace the hydrocarbon pseudo-component Tc/Pc (inert Tc/Pc
    remain BNS internal constants); for SUT/PMC they replace the mixture Tc/Pc.
    """
    if h2 > 0 or he > 0:
        zmethod, cmethod = 'BNS', 'BNS'
    else:
        z_is_bns = _is_bns_method(zmethod)
        c_is_bns = _is_bns_method(cmethod)
        if z_is_bns != c_is_bns:
            if z_is_bns:
                overruled = f"cmethod={_method_label(cmethod)!r}"
                cmethod = 'BNS'
            else:
                overruled = f"zmethod={_method_label(zmethod)!r}"
                zmethod = 'BNS'
            warnings.warn(
                f"BNS coupling: {overruled} overruled to 'BNS' because the "
                f"counterpart method is BNS. When any of zmethod/cmethod is BNS, "
                f"both are forced to BNS for thermodynamic consistency.",
                UserWarning,
                stacklevel=3,
            )
    return validate_methods(["zmethod", "cmethod"], [zmethod, cmethod])

def _metric_to_field_pvt(p, degf, tc, pc, metric):
    """Convert gas PVT inputs from metric (barsa, degC, K, barsa) to field (psia, degF, degR, psia)."""
    if not metric:
        return p, degf, tc, pc
    p = np.asarray(p) * BAR_TO_PSI if not isinstance(p, (int, float)) else p * BAR_TO_PSI
    degf = degc_to_degf(degf)
    if tc > 0:
        tc = tc * 1.8  # K to deg R
    if pc > 0:
        pc = pc * BAR_TO_PSI
    return p, degf, tc, pc

# Optional Rust acceleration
from pyrestoolbox._accelerator import RUST_AVAILABLE, _rust_module

def _compute_delta_mp(pr, pwf, degf, sg, zmethod, cmethod, tc, pc, n2, co2, h2s, h2, he=0, ag=False):
    """Compute pseudopressure difference and flow direction for gas rate calculations.

    Handles scalar and array inputs for pr and pwf.
    Returns (direction, delta_mp) where direction encodes flow sign.
    """
    if pr.size > 1 and pwf.size > 1:
        raise ValueError("Only one of pr/pwf may be an array; the other must be a scalar")
    direction = 1
    if pr.size + pwf.size == 2:  # Single set of pressures
        if pr < pwf:
            direction = -1
        delta_mp = abs(
            gas_dmp(
                p1=pwf, p2=pr, degf=degf, sg=sg,
                zmethod=zmethod, cmethod=cmethod, tc=tc, pc=pc,
                n2=n2, co2=co2, h2s=h2s, h2=h2, he=he, ag=ag,
            )
        )
    else:
        if pr.size > 1:  # Multiple Pr's
            direction = 2 * np.array([p > pwf for p in pr]) - 1
            delta_mp = np.absolute(np.array([
                gas_dmp(p1=p, p2=pwf, degf=degf, sg=sg,
                        zmethod=zmethod, cmethod=cmethod, tc=tc, pc=pc,
                        n2=n2, co2=co2, h2s=h2s, h2=h2, he=he, ag=ag)
                for p in pr
            ]))
        else:  # Multiple BHFP's
            direction = 2 * np.array([pr > bhfp for bhfp in pwf]) - 1
            delta_mp = np.absolute(np.array([
                gas_dmp(p1=pr, p2=bhfp, degf=degf, sg=sg,
                        zmethod=zmethod, cmethod=cmethod, tc=tc, pc=pc,
                        n2=n2, co2=co2, h2s=h2s, h2=h2, he=he, ag=ag)
                for bhfp in pwf
            ]))
    return direction, delta_mp

def _prepare_gas_rate_inputs(degf, sg, co2, h2s, n2, h2, zmethod, cmethod, tc, pc, he=0, ag=False):
    """Validate inputs, apply H2 auto-selection, resolve methods and critical properties."""
    validate_pe_inputs(degf=degf, sg=sg, co2=co2, h2s=h2s, n2=n2, h2=h2, he=he)
    zmethod, cmethod = _resolve_methods(zmethod, cmethod, h2=h2, he=he)
    tc, pc = gas_tc_pc(sg, co2, h2s, n2, h2, cmethod.name, tc, pc, he=he, ag=ag)
    return zmethod, cmethod, tc, pc

def gas_rate_radial(
    k: npt.ArrayLike,
    h: npt.ArrayLike,
    pr: npt.ArrayLike,
    pwf: npt.ArrayLike,
    r_w: float,
    r_ext: float,
    degf: float,
    zmethod: z_method = z_method.DAK,
    cmethod: c_method = c_method.PMC,
    S: float = 0,
    D: float = 0,
    sg: float = 0.75,
    co2: float = 0,
    h2s: float = 0,
    n2: float = 0,
    h2: float = 0,
    tc: float = 0,
    pc: float = 0,
    gas_pvt = None,
    metric: bool = False, he: float = 0, ag: bool = False
) -> np.ndarray:
    """ Returns gas rate for radial flow (mscf/day) using Darcy pseudo steady state equation & gas pseudopressure
        k: Permeability (mD)
        h: Net flow height (ft | m)
        pr: Reservoir pressure (psia | barsa)
        pwf: BHFP (psia | barsa)
        r_w: Wellbore Radius (ft | m)
        r_ext: External Reservoir Radius (ft | m)
        degf: Reservoir Temperature (deg F | deg C)
        zmethod: Method for calculating Z-Factor
                 'DAK' Dranchuk & Abou-Kassem (1975) using from Equations 2.7-2.8 from 'Petroleum Reservoir Fluid Property Correlations' by W. McCain et al.
                 'HY' Hall & Yarborough (1973)
                 'BNS' Tuned 5 component Peng Robinson EOS model, Burgoyne, Nielsen and Stanko (2025), SPE-229932-MS
                 defaults to 'DAK' if not specified, or to 'BNS' if h2 mole fraction is specified
        cmethod: Method for calculating critical properties
               'SUT' for Sutton with Wichert & Aziz non-hydrocarbon corrections, or
               'PMC' for Piper, McCain & Corredor (1999) correlation, using equations 2.4 - 2.6 from 'Petroleum Reservoir Fluid Property Correlations' by W. McCain et al.
               'BNS' for Burgoyne, Nielsen and Stanko method (2025). If h2 > 0, then 'BNS' will be used
               Defaults to 'PMC'
                S: Skin. Defaults to zero if undefined
        D: Non Darcy Skin Factor (day/mscf). Defaults to zero if undefined
        sg: Gas SG relative to air, Defaults to 0.75 if undefined
        co2: Molar fraction of CO2. Defaults to zero if undefined
        h2s: Molar fraction of H2S. Defaults to zero if undefined
        n2: Molar fraction of Nitrogen. Defaults to zero if undefined
        h2: Molar fraction of Hydrogen. Defaults to zero if undefined. If > 0, will change zmethod to 'BNS'
        tc: Critical gas temperature (deg R | K). Uses cmethod correlation if not specified. For BNS, overrides only the hydrocarbon pseudo-component Tc (inert Tc stay at BNS internal constants)
        pc: Critical gas pressure (psia | barsa). Uses cmethod correlation if not specified. For BNS, overrides only the hydrocarbon pseudo-component Pc (inert Pc stay at BNS internal constants)
        gas_pvt: GasPVT object. If provided, sg/co2/h2s/n2/h2/zmethod/cmethod/tc/pc are extracted from it
        metric: If True, input/output in Eclipse METRIC units (barsa, degC, m, sm3/d). Defaults to False (FIELD)
    """
    if gas_pvt is not None:
        sg = gas_pvt.sg
        co2, h2s, n2, h2, he, ag = gas_pvt.co2, gas_pvt.h2s, gas_pvt.n2, gas_pvt.h2, gas_pvt.he, getattr(gas_pvt, "ag", False)
        zmethod, cmethod = gas_pvt.zmethod, gas_pvt.cmethod
        tc, pc = gas_pvt.tc, gas_pvt.pc  # already in oilfield units
    if metric:
        pr = np.asarray(pr) * BAR_TO_PSI if not isinstance(pr, (int, float)) else pr * BAR_TO_PSI
        pwf = np.asarray(pwf) * BAR_TO_PSI if not isinstance(pwf, (int, float)) else pwf * BAR_TO_PSI
        h = np.asarray(h) * M_TO_FT if not isinstance(h, (int, float)) else h * M_TO_FT
        degf = degc_to_degf(degf)
        r_w = r_w * M_TO_FT
        r_ext = r_ext * M_TO_FT
        if D > 0:
            D = D * D_PER_SM3_TO_D_PER_MSCF  # day/sm3 -> day/Mscf
        if gas_pvt is None:  # tc/pc from gas_pvt are already oilfield units
            if tc > 0:
                tc = tc * 1.8  # K to deg R
            if pc > 0:
                pc = pc * BAR_TO_PSI
    if r_w <= 0:
        raise ValueError("Wellbore radius r_w must be positive")
    if r_ext <= r_w:
        raise ValueError("External radius r_ext must be greater than wellbore radius r_w")

    k, h, pr, pwf = np.asarray(k), np.asarray(h), np.asarray(pr), np.asarray(pwf)
    validate_pe_inputs(p=pr)
    validate_pe_inputs(p=pwf)
    if gas_pvt is None:
        zmethod, cmethod, tc, pc = _prepare_gas_rate_inputs(degf, sg, co2, h2s, n2, h2, zmethod, cmethod, tc, pc, he, ag)
    direction, delta_mp = _compute_delta_mp(pr, pwf, degf, sg, zmethod, cmethod, tc, pc, n2, co2, h2s, h2, he, ag)

    qg = darcy_gas(delta_mp, k, h, degf, r_w, r_ext, S, D, radial=True)
    result = direction * qg
    if metric:
        return result * MSCF_TO_SM3  # Mscf/d -> sm3/d
    return result

def gas_rate_linear(
    k: npt.ArrayLike,
    pr: npt.ArrayLike,
    pwf: npt.ArrayLike,
    area: npt.ArrayLike,
    length: float,
    degf: float,
    zmethod: z_method = z_method.DAK,
    cmethod: c_method = c_method.PMC,
    sg: float = 0.75,
    co2: float = 0,
    h2s: float = 0,
    n2: float = 0,
    h2: float = 0,
    tc: float = 0,
    pc: float = 0,
    gas_pvt = None,
    metric: bool = False, he: float = 0, ag: bool = False
) -> np.ndarray:
    """ Returns gas rate for linear flow (mscf/day) using Darcy steady state equation & gas pseudopressure
        k: Permeability (mD)
        pr: Reservoir pressure (psia | barsa)
        pwf: BHFP (psia | barsa)
        area: Net cross sectional area perpendicular to direction of flow (ft2 | m2).
        length: Length over which flow takes place (ft | m)
        zmethod: Method for calculating Z-Factor
                 'DAK' Dranchuk & Abou-Kassem (1975) using from Equations 2.7-2.8 from 'Petroleum Reservoir Fluid Property Correlations' by W. McCain et al.
                 'HY' Hall & Yarborough (1973)
                 'BNS' Tuned 5 component Peng Robinson EOS model, Burgoyne, Nielsen and Stanko (2025), SPE-229932-MS
                 defaults to 'DAK' if not specified, or to 'BNS' if h2 mole fraction is specified
        cmethod: Method for calculting critical properties
               'SUT' for Sutton with Wichert & Aziz non-hydrocarbon corrections, or
               'PMC' for Piper, McCain & Corredor (1999) correlation, using equations 2.4 - 2.6 from 'Petroleum Reservoir Fluid Property Correlations' by W. McCain et al.
               'BNS' for Burgoyne, Nielsen and Stanko method (2025). If h2 > 0, then 'BNS' will be used
               Defaults to 'PMC' if not specified
                sg: Gas SG relative to air, Defaults to 0.75 if not specified
        degf: Reservoir Temperature (deg F | deg C).
        co2: Molar fraction of CO2. Defaults to zero if not specified
        h2s: Molar fraction of H2S. Defaults to zero if not specified
        n2: Molar fraction of Nitrogen. Defaults to zero if not specified
        h2: Molar fraction of Hydrogen. Defaults to zero if not specified
        tc: Critical gas temperature (deg R | K). Uses cmethod correlation if not specified. For BNS, overrides only the hydrocarbon pseudo-component Tc (inert Tc stay at BNS internal constants)
        pc: Critical gas pressure (psia | barsa). Uses cmethod correlation if not specified. For BNS, overrides only the hydrocarbon pseudo-component Pc (inert Pc stay at BNS internal constants)
        gas_pvt: GasPVT object. If provided, sg/co2/h2s/n2/h2/zmethod/cmethod/tc/pc are extracted from it
        metric: If True, input/output in Eclipse METRIC units (barsa, degC, m, m2, sm3/d). Defaults to False (FIELD)
    """
    if gas_pvt is not None:
        sg = gas_pvt.sg
        co2, h2s, n2, h2, he, ag = gas_pvt.co2, gas_pvt.h2s, gas_pvt.n2, gas_pvt.h2, gas_pvt.he, getattr(gas_pvt, "ag", False)
        zmethod, cmethod = gas_pvt.zmethod, gas_pvt.cmethod
        tc, pc = gas_pvt.tc, gas_pvt.pc  # already in oilfield units
    if metric:
        pr = np.asarray(pr) * BAR_TO_PSI if not isinstance(pr, (int, float)) else pr * BAR_TO_PSI
        pwf = np.asarray(pwf) * BAR_TO_PSI if not isinstance(pwf, (int, float)) else pwf * BAR_TO_PSI
        area = np.asarray(area) * SQM_TO_SQFT if not isinstance(area, (int, float)) else area * SQM_TO_SQFT
        degf = degc_to_degf(degf)
        length = length * M_TO_FT
        if gas_pvt is None:  # tc/pc from gas_pvt are already oilfield units
            if tc > 0:
                tc = tc * 1.8  # K to deg R
            if pc > 0:
                pc = pc * BAR_TO_PSI
    if length <= 0:
        raise ValueError("Flow length must be positive")

    k, area, pr, pwf = np.asarray(k), np.asarray(area), np.asarray(pr), np.asarray(pwf)
    validate_pe_inputs(p=pr)
    validate_pe_inputs(p=pwf)
    if gas_pvt is None:
        zmethod, cmethod, tc, pc = _prepare_gas_rate_inputs(degf, sg, co2, h2s, n2, h2, zmethod, cmethod, tc, pc, he, ag)
    direction, delta_mp = _compute_delta_mp(pr, pwf, degf, sg, zmethod, cmethod, tc, pc, n2, co2, h2s, h2, he, ag)

    qg = darcy_gas(delta_mp, k, 1, degf, area, length, 0, 0, radial=False)
    result = direction * qg
    if metric:
        return result * MSCF_TO_SM3  # Mscf/d -> sm3/d
    return result

def darcy_gas(
    delta_mp: npt.ArrayLike,
    k: npt.ArrayLike,
    h: npt.ArrayLike,
    degf: float,
    l1: float,
    l2: float,
    S: float,
    D: float,
    radial: bool,
) -> np.ndarray:
    """ Returns Darcy gas rate (Mscf/day) from a pseudopressure difference.
        Used by gas_rate_radial (radial=True) and gas_rate_linear (radial=False).
        delta_mp: Pseudopressure difference (psi**2/cP)
        k: Permeability (mD)
        h: Net height (ft). Use 1 for linear flow (area carried in l1)
        degf: Gas temperature (deg F)
        l1: Wellbore radius r_w (ft) if radial, else flow area (ft**2)
        l2: External radius r_ext (ft) if radial, else flow length (ft)
        S: Skin (dimensionless). Ignored for linear flow
        D: Non-Darcy skin coefficient (day/mscf). Ignored for linear flow
        radial: True for radial flow geometry, False for linear
    """
    validate_pe_inputs(degf=degf)
    tr = degf + degF2R
    if radial:
        a = k * h * delta_mp
        b = _DARCY_GAS_CONST * tr
        c = np.log(l2 / l1) - 0.75 + S
        if D > 1e-9:  # Solve analytically for rate with non-Darcy factor by rearranging into root of a quadratic equation.
            return (np.sqrt(4 * a * b * D + (b * b * c * c)) - (b * c)) / (2 * b * D)
    else:
        a = k * h * l1 * delta_mp
        b = _DARCY_GAS_CONST_LINEAR * tr
        c = l2
    # Else, ignore non-Darcy skin
    return a / (b * c)

def gas_tc_pc(
    sg: float,
    co2: float = 0,
    h2s: float = 0,
    n2: float = 0,
    h2: float = 0,
    cmethod: str = "PMC",
    tc: float = 0,
    pc: float = 0,
    metric: bool = False, he: float = 0, ag: bool = False
) -> Tuple:
    """ Returns a Tuple of critical temperature (deg R) and critical pressure (psia).
        For SUT and PMC, this returns an equivalent set of critical parameters for the mixture
        (full gas including inerts). For BNS, this returns critical parameters for the
        *inert-free* hydrocarbon gas only: the supplied inert fractions (co2, h2s, n2, h2)
        are used solely to back out the inert-free hydrocarbon specific gravity from the
        overall mixture sg, and the BNS pseudo-critical correlation is then applied to that
        hydrocarbon sg. The returned Tc/Pc therefore describe the pure hydrocarbon pseudo-
        component; the BNS 5-component PR-EOS handles the inert species' Tc/Pc separately
        via its own per-component internal constants (CO2, H2S, N2, H2).
        sg: Specific gravity of reservoir gas (relative to air)
        co2: Molar fraction of CO2. Defaults to zero if undefined
        h2s: Molar fraction of H2S. Defaults to zero if undefined
        n2: Molar fraction of Nitrogen. Defaults to zero if undefined
        h2: Molar fraction of Hydrogen. Defaults to zero if undefined
        cmethod: 'SUT' for Sutton with Wichert & Aziz non-hydrocarbon corrections,
                 'PMC' for Piper, McCain & Corredor (1999) correlation, using equations 2.4 - 2.6 from 'Petroleum Reservoir Fluid Property Correlations' by W. McCain et al.
                 'BNS' for Burgoyne, Nielsen and Stanko method (2025). If h2 > 0, then 'BNS' will be used
        tc: Critical gas temperature (deg R | K). Uses cmethod correlation if not specified. For BNS, overrides only the hydrocarbon pseudo-component Tc (inert Tc stay at BNS internal constants)
        pc: Critical gas pressure (psia | barsa). Uses cmethod correlation if not specified. For BNS, overrides only the hydrocarbon pseudo-component Pc (inert Pc stay at BNS internal constants)
        metric: If True, input/output in Eclipse METRIC units (K, barsa). Defaults to False (FIELD)
    """
    validate_pe_inputs(sg=sg, co2=co2, h2s=h2s, n2=n2, h2=h2, he=he)
    if metric:
        if tc > 0:
            tc = tc * 1.8  # K to deg R
        if pc > 0:
            pc = pc * BAR_TO_PSI
    if tc * pc > 0:  # Critical properties have both been user specified
        if metric:
            return (tc / 1.8, pc * PSI_TO_BAR)  # deg R -> K, psia -> barsa
        return (tc, pc)

    _check_sg_vs_inerts(sg, co2, h2s, n2, h2, he)

    _, cmethod = _h2_method_override(h2, 'DAK', cmethod, he)
    cmethod = validate_methods(["cmethod"], [cmethod])

    if cmethod.name == "PMC":  # Piper, McCain & Corredor (1999)
        y = np.array([0, h2s, co2, n2])
        alpha = _PMC_ALPHA
        beta = _PMC_BETA
        tci = _PMC_TCI
        pci = _PMC_PCI
        j = alpha[0] + (alpha[4] * sg) + (alpha[5] * sg * sg)  # 2.5
        k = beta[0] + (beta[4] * sg) + (beta[5] * sg * sg)  # 2.6
        j += sum([alpha[i] * y[i] * tci[i] / pci[i] for i in range(1, 4)])
        k += sum(
            [beta[i] * y[i] * tci[i] / np.sqrt(pci[i]) for i in range(1, 4)]
        )
        tpc = k * k / j  # 2.4
        ppc = (k * k / j) / j

    elif (cmethod.name == "SUT"):  # Sutton equations with Wichert & Aziz corrections
        hc_frac = 1 - n2 - co2 - h2s
        if hc_frac <= 1e-6:
            raise ValueError("SUT method requires hydrocarbon fraction > 0 (n2 + co2 + h2s must be < 1.0)")
        sg_hc = (sg - (n2 * 28.01 + co2 * 44.01 + h2s * 34.1) / MW_AIR) / hc_frac  # Eq 3.53
        ppc_hc = _SUT_PPC[0] + _SUT_PPC[1] * sg_hc + _SUT_PPC[2] * sg_hc ** 2  # Eq 3.47b
        tpc_hc = _SUT_TPC[0] + _SUT_TPC[1] * sg_hc + _SUT_TPC[2] * sg_hc ** 2  # Eq 3.47a

        # Wichert & Aziz non-hydrocarbon corrections from monograph
        eps = _SUT_WA[0] * ((co2 + h2s) ** _SUT_WA[1] - (co2 + h2s) ** _SUT_WA[2]) + _SUT_WA[3] * (
            h2s ** _SUT_WA[4] - h2s ** _SUT_WA[5]
        )  # Eq 3.52c
        ppc_star = (
            (1 - n2 - co2 - h2s) * ppc_hc
            + n2 * _IMPUR_PC[0]
            + co2 * _IMPUR_PC[1]
            + h2s * _IMPUR_PC[2]
        )  # Eq 3.54a
        tpc_star = (
            (1 - n2 - co2 - h2s) * tpc_hc
            + n2 * _IMPUR_TC[0]
            + co2 * _IMPUR_TC[1]
            + h2s * _IMPUR_TC[2]
        )  # Eq 3.54b
        tpc = tpc_star - eps  # Eq 3.52a
        ppc = (
            ppc_star * (tpc_star - eps) / (tpc_star + h2s * (1 - h2s) * eps)
        )  # Eq. 3.52b


    elif cmethod.name in ("BUR", "BNS"):
        def tc_ag(x):
            a, b, c = _BNS_TC_AG
            return a * x / (b + x) + c
        
        def tc_gc(x):
            a, b, c = _BNS_TC_GC
            return a * x / (b + x) + c
        
        def pc_fn(x, vc_slope, tc_p):
            vc_on_zc = vc_slope * x + _BNS_VC_INTERCEPT
            return R * tc_p / vc_on_zc
        
        def pseudo_critical(sg_hc, AG = False):
            """
            Calculates pseudo-critical temperature and pressure for the pseudo-hydrocarbon component.
            - Uses custom linear fits for gas condensates (AG = False) and associated gas (AG = True) (Burgoyne, 2025).
            - These relations are derived from property fitting and may differ from literature.
            """
            x = max(0, MW_AIR * sg_hc - _BNS_CH4_MW)
            if AG:
                tpc_hc = tc_ag(x)
                vc_slope = _BNS_VC_SLOPE_AG
            else:
                tpc_hc = tc_gc(x)
                vc_slope = _BNS_VC_SLOPE_GC
            ppc_hc = pc_fn(x, vc_slope, tpc_hc)
            return tpc_hc, ppc_hc   
            
        if co2 + h2s + n2 + h2 + he < 1.0: # If not 100% Inerts, then calculate hydrocarbon MW
            hydrocarbon_specific_gravity = ((sg - (co2 * MW_CO2 + h2s * MW_H2S + n2 * MW_N2 + h2 * MW_H2 + he * MW_HE) / MW_AIR)
                                            / (1 - co2 - h2s - n2 - h2 - he))
        else:
            hydrocarbon_specific_gravity = 0.75 # Use default value if 100% inerts to avoid numerical problems
        hydrocarbon_specific_gravity = np.max([_BNS_SG_METHANE, hydrocarbon_specific_gravity])  # Methane is lower limit
        tpc, ppc = pseudo_critical(hydrocarbon_specific_gravity, AG=ag)

    else:
        raise ValueError("Incorrect cmethod specified")

    if tc > 0:
        tpc = tc
    if pc > 0:
        ppc = pc
    if metric:
        return (tpc / 1.8, ppc * PSI_TO_BAR)  # deg R -> K, psia -> barsa
    return (tpc, ppc)

# EOS parameters for BNS Peng-Robinson model (shared by gas_z and gas_ug)
# Component order: [CO2, H2S, N2, H2, He, Gas]
#
# !!! HELIUM USES A DELIBERATELY NON-STANDARD CRITICAL TEMPERATURE - NOT A TYPO !!!
# He Tc = 6.35 degR here, versus NIST 9.35 degR (5.195 K). In this model Tc also feeds
# the Stiel-Thodos dilute-gas viscosity inside LBC, which is ~25% low for helium at the
# true Tc and cannot be repaired through VcVis; the density fit is insensitive to Tc
# (VSHIFT and AF absorb it). Against 29,400 NIST points (60-300 degF, 14.7-14,990 psia):
# density 0.31% mean / 0.84% max, viscosity 0.70% / 3.1% (true Tc: 18.6% / 57% on
# viscosity). He Tc, AF, VSHIFT and VCVIS are one regressed set (Burgoyne, 2026); all He
# BIPs are zero. H2's 47.43 degR is the same kind of effective constant.
_BNS_MWS = np.array([44.01, 34.082, 28.014, 2.016, 4.003, 0])
_BNS_TCS = np.array([547.416, 672.120, 227.160, 47.430, 6.350, 1])  # H2 and He Tc are effective values
_BNS_PCS = np.array([1069.51, 1299.97, 492.84, 187.5300, 32.9236, 1])
_BNS_ACF = np.array([0.12253, 0.04909, 0.037, -0.21700, -0.17984, -0.03899])
_BNS_VSHIFT = np.array([-0.27607, -0.22901, -0.21066, -0.36270, -0.078082, -0.19076])
_BNS_OMEGAA = np.array([0.427671, 0.436725, 0.457236, 0.457236, 0.457236, 0.457236])
_BNS_OMEGAB = np.array([0.0696397, 0.0724345, 0.0777961, 0.0777961, 0.0777961, 0.0777961])
_BNS_VCVIS = np.array([1.46352, 1.46808, 1.35526, 0.68473, 0.76778, 0.0])  # cuft/lbmol

# BIP precomputed matrices: kij[i,j] = _BIP_CONST[i,j] + _BIP_SLOPE_TC[i,j] / degR
# Component order: [CO2=0, H2S=1, N2=2, H2=3, He=4, Gas=5]; every He BIP is zero
# Gas column/row uses tpc_hc at runtime; stored slopes in _BIP_GAS_SLOPES
_BIP_CONST = np.array([
    [ 0.      ,  0.248638, -0.25    , -0.247153, 0., -0.145561],
    [ 0.248638,  0.      , -0.204414,  0.      , 0.,  0.16852 ],
    [-0.25    , -0.204414,  0.      , -0.166253, 0., -0.108   ],
    [-0.247153,  0.      , -0.166253,  0.      , 0., -0.0620119],
    [ 0.      ,  0.      ,  0.      ,  0.      , 0.,  0.      ],
    [-0.145561,  0.16852 , -0.108   , -0.0620119, 0.,  0.      ]])

_BIP_SLOPE_TC = np.array([
    [  0.        , -75.64467996,  63.51120432,  89.65031832, 0., 0.],
    [-75.64467996,   0.        , 157.55635404,   0.        , 0., 0.],
    [ 63.51120432, 157.55635404,   0.        ,  17.90313836, 0., 0.],
    [ 89.65031832,   0.        ,  17.90313836,   0.        , 0., 0.],
    [  0.        ,   0.        ,   0.        ,   0.        , 0., 0.],
    [  0.        ,   0.        ,   0.        ,   0.        , 0., 0.]])

_BIP_GAS_SLOPES = np.array([0.276572, -0.122378, 0.0605506, 0.0427873, 0.0])

def _bip_slope_matrix(tpc_hc):
    """6x6 matrix of the 1/T BIP slopes, with the hydrocarbon row/column filled in."""
    slope_tc = _BIP_SLOPE_TC.copy()
    slope_tc[-1, :-1] = _BIP_GAS_SLOPES * tpc_hc
    slope_tc[:-1, -1] = slope_tc[-1, :-1]
    return slope_tc

def _calc_bips_fast(degR, tpc_hc):
    """Compute 6x6 BIP matrix using precomputed constants."""
    return _BIP_CONST + _bip_slope_matrix(tpc_hc) / degR

def _calc_bip_derivs(degR, tpc_hc):
    """First and second temperature derivatives of the BNS BIP matrix.

    kij = const + slope/T, so dkij/dT = -slope/T**2 and d2kij/dT2 = 2*slope/T**3.
    These terms are needed for departure enthalpy and Cp; omitting them leaves Z
    unchanged but makes the caloric properties wrong.
    """
    slope_tc = _bip_slope_matrix(tpc_hc)
    return -slope_tc / degR**2, 2.0 * slope_tc / degR**3

# --- BNS caloric parameters (Burgoyne, Nielsen & Stanko 2025, SPE-229932-MS) ---
# Ideal-gas Cp as a Riazi-form polynomial in T(K), Cp/R = sum(coeff * T**i).
# Fitted to zero-pressure NIST heat capacities. Order [CO2, H2S, N2, H2, He, Gas(C1+)].
_BNS_CP_POLY = np.array([
    [2.725473196,  0.004103751,  1.5602E-05, -4.19321E-08,  3.10542E-11],  # CO2
    [4.446031265, -0.005296052,  2.0533E-05, -2.58993E-08,  1.25555E-11],  # H2S
    [3.423811591,  0.001007461, -4.58491E-06,  8.4252E-09, -4.38083E-12],  # N2
    [1.421468418,  0.018192108, -6.04285E-05,  9.08033E-08, -5.18972E-11],  # H2
    [2.5,          0.0,          0.0,          0.0,          0.0],           # He (monatomic, Cp/R = 5/2)
    [5.369051342, -0.014851371,  4.86358E-05, -3.70187E-08,  1.80641E-12],  # C1+
])
# Quadratic scaling applied to the C1+ Cp coefficients as its MW rises above methane
_BNS_CP_SCALE_A0 = np.array([7.8570E-04, 1.3123E-03, 9.8133E-04, 1.6463E-03, 1.7306E-02])
_BNS_CP_SCALE_A1 = np.array([-8.1649E-03, 5.5485E-03, 8.3258E-02, 2.0635E-01, 2.5551E+00])
# Reference enthalpy per component at 60 degF and 14.696 psia (Btu/lb-mol)
_BNS_H0 = np.array([-16.6022, -21.5512, -3.57757, 0.008054, 0.425547, 0.0])
_BNS_H0_HC = (-0.015774, -0.646645, -8.2551915)   # quadratic in (hc_mw - mw_CH4)
_BNS_T_REF_F = 60.0            # enthalpy reference temperature (deg F)
_BNS_P_REF_PSIA = 14.696       # enthalpy reference pressure (psia)
R_THERMO = 1.98588             # Btu/(lb-mol.degR)
FT3_PSIA_TO_BTU = 5.403        # ft3.psia -> Btu

def _bns_cp_poly(hc_mw):
    """Ideal-gas Cp polynomial coefficients with the C1+ row scaled for its MW."""
    x = hc_mw - _BNS_CH4_MW
    cp = _BNS_CP_POLY.copy()
    cp[-1, :] *= _BNS_CP_SCALE_A0 * x**2 + _BNS_CP_SCALE_A1 * x + 1.0
    return cp

def _cardano_cubic(c2, c1, c0, flag=0):
    """Analytic Cardano solver for monic cubic Z^3 + c2*Z^2 + c1*Z + c0 = 0.
    flag=1: max root, flag=-1: min root, flag=0: all real roots."""
    p = (3 * c1 - c2**2) / 3
    q = (2 * c2**3 - 9 * c2 * c1 + 27 * c0) / 27
    root_diagnostic = q**2 / 4 + p**3 / 27

    if root_diagnostic < 0:
        m = 2 * np.sqrt(-p / 3)
        qpm = np.clip(3 * q / p / m, -1.0, 1.0)
        theta1 = np.arccos(qpm) / 3
        roots = np.array([m * np.cos(theta1),
                          m * np.cos(theta1 + 4 * np.pi / 3),
                          m * np.cos(theta1 + 2 * np.pi / 3)])
        Zs = roots - c2 / 3
    else:
        P = (-q / 2 + np.sqrt(root_diagnostic))
        if P >= 0:
            P = P ** (1 / 3)
        else:
            P = -(-P) ** (1 / 3)
        Q = (-q / 2 - np.sqrt(root_diagnostic))
        if Q >= 0:
            Q = Q ** (1 / 3)
        else:
            Q = -(-Q) ** (1 / 3)
        Zs = np.array([P + Q]) - c2 / 3

    if flag == -1:
        return min(Zs)
    if flag == 1:
        return max(Zs)
    return Zs

def _halley_cubic_vec(c2, c1, c0, A, B, max_iter=50, tol=1e-12):
    """Vectorized Halley solver: solve Z^3+c2*Z^2+c1*Z+c0=0 for max root (vapor Z).
    c2, c1, c0 are 1D arrays of length N. Returns 1D array of Z values.
    Solves in Z* = Z - B space (per Aaron Zick's reformulation) where all
    physical roots lie in (0, 1], giving more robust convergence.
    Falls back to _cardano_cubic for any bad elements."""

    # Z* = Z - B reformulation: Z*³ + d2·Z*² + d1·Z* + d0 = 0
    # f*(0) = -2B² < 0, f*(1) = A >= 0, so largest root in (0, 1]
    d2 = 4.0 * B - 1.0
    d1 = A + 2.0 * B * (B - 2.0)
    d0 = -2.0 * B * B

    # Start at Z* = 1 (above largest root since f*(1) = A >= 0)
    Zs = np.ones_like(c2)

    for _ in range(max_iter):
        f = Zs**3 + d2 * Zs**2 + d1 * Zs + d0
        fp = 3.0 * Zs**2 + 2.0 * d2 * Zs + d1
        fpp = 6.0 * Zs + 2.0 * d2
        safe_fp = np.where(np.abs(fp) < 1e-30, 1e-30, fp)
        dZ = f / safe_fp
        denom = safe_fp - 0.5 * dZ * fpp
        denom = np.where(np.abs(denom) < 1e-30, 1e-30, denom)
        dZ = f / denom
        Zs -= dZ
        if np.max(np.abs(dZ)) < tol:
            break

    # The iteration has succeeded where it ended inside the physical range, Z* > 0,
    # and the cubic closes there. Every other element is solved in closed form.
    closure = ((Zs + d2) * Zs + d1) * Zs + d0
    converged = np.logical_and(Zs > 0.0, np.abs(closure) <= 1e-6)
    Z = Zs + B
    for i in np.flatnonzero(~converged):
        Z[i] = _cardano_cubic(c2[i], c1[i], c0[i], flag=1)

    return Z

def _bns_z_eos(A, B, c2, c1_coeff, c0):
    """Untranslated BNS PR root, vectorised over pressure.

    Takes the vapour root, then where three real roots exist selects the phase with
    the lower fugacity coefficient (Gibbs criterion), so the liquid branch is picked
    up when it is the stable one. Shared by gas_z and gas_thermal so both always
    resolve to the same root.
    """
    Z_raw = _halley_cubic_vec(c2, c1_coeff, c0, A=A, B=B)

    # Discriminant of the depressed cubic: disc < 0 means three real roots
    p_d = (3.0 * c1_coeff - c2**2) / 3.0
    q_d = (2.0 * c2**3 - 9.0 * c2 * c1_coeff + 27.0 * c0) / 27.0
    disc = q_d**2 / 4.0 + p_d**3 / 27.0
    three_roots = disc < -1e-15

    if np.any(three_roots):
        idx = three_roots
        Z_max_s = Z_raw[idx]
        A_s, B_s = A[idx], B[idx]

        # Deflate the cubic by Z_max to get the quadratic for the remaining roots
        b_q = c2[idx] + Z_max_s
        c_q = c1_coeff[idx] + Z_max_s * b_q
        det = np.maximum(b_q**2 - 4.0 * c_q, 0.0)
        Z_min = (-b_q - np.sqrt(det)) / 2.0

        sqrt2 = np.sqrt(2.0)
        s2p1, s2m1 = 1.0 + sqrt2, sqrt2 - 1.0

        def _ln_phi(Zv):
            return ((Zv - 1.0) - np.log(Zv - B_s)
                    - A_s / (2.0 * sqrt2 * B_s)
                    * np.log((Zv + s2p1 * B_s) / (Zv - s2m1 * B_s)))

        # Only compare where the min root is physically valid (Z > B)
        valid = Z_min > B_s
        Z_min_safe = np.where(valid, Z_min, Z_max_s)
        use_min = valid & (_ln_phi(Z_min_safe) < _ln_phi(Z_max_s))
        Z_raw[idx] = np.where(use_min, Z_min, Z_max_s)

    return Z_raw

def gas_z(
    p: npt.ArrayLike,
    sg: float,
    degf: float,
    zmethod: str = "DAK",
    cmethod: str = "PMC",
    co2: float = 0,
    h2s: float = 0,
    n2: float = 0,
    h2: float = 0,
    tc: float = 0,
    pc: float = 0,
    metric: bool = False, he: float = 0, ag: bool = False
) -> np.ndarray:
    """ Returns real-gas deviation factor (Z). Returning either single float, or numpy array depending upon
        whether single pressure of list/array or pressures has been specified.
        p: Gas pressure (psia | barsa)
        sg: Gas SG relative to air. Single float only
        degf: Gas Temperature (deg F | deg C)
        zmethod: Method for calculating Z-Factor
                 'DAK' Dranchuk & Abou-Kassem (1975) using from Equations 2.7-2.8 from 'Petroleum Reservoir Fluid Property Correlations' by W. McCain et al.
                 'HY' Hall & Yarborough (1973)
                 'BNS' Tuned 5 component Peng Robinson EOS model, Burgoyne, Nielsen and Stanko (2025), SPE-229932-MS
                 defaults to 'DAK' if not specified, or to 'BNS' if h2 mole fraction is specified
        cmethod: Method for calculting critical properties
               'SUT' for Sutton with Wichert & Aziz non-hydrocarbon corrections, or
               'PMC' for Piper, McCain & Corredor (1999) correlation, using equations 2.4 - 2.6 from 'Petroleum Reservoir Fluid Property Correlations' by W. McCain et al.
               'BNS' for Burgoyne, Nielsen and Stanko method (2025). If h2 > 0, then 'BNS' will be used
               Defaults to 'PMC'
        co2: Molar fraction of CO2. Defaults to zero if undefined
        h2s: Molar fraction of H2S. Defaults to zero if undefined
        n2: Molar fraction of Nitrogen. Defaults to zero if undefined
        h2: Molar fraction of Hydrogen. Defaults to zero if undefined
        tc: Critical gas temperature (deg R | K). Uses cmethod correlation if not specified. For BNS, overrides only the hydrocarbon pseudo-component Tc (inert Tc stay at BNS internal constants)
        pc: Critical gas pressure (psia | barsa). Uses cmethod correlation if not specified. For BNS, overrides only the hydrocarbon pseudo-component Pc (inert Pc stay at BNS internal constants)
        metric: If True, input/output in Eclipse METRIC units (barsa, degC, K). Defaults to False (FIELD)
    """
    p, degf, tc, pc = _metric_to_field_pvt(p, degf, tc, pc, metric)
    validate_pe_inputs(p=p, degf=degf, sg=sg, co2=co2, h2s=h2s, n2=n2, h2=h2, he=he)

    tolerance = 1e-6
    p, is_list = convert_to_numpy(p)

    zmethod, cmethod = _resolve_methods(zmethod, cmethod, h2=h2, he=he)

    tc, pc = gas_tc_pc(sg, co2, h2s, n2, h2, cmethod.name, tc, pc, he=he, ag=ag)
    tr = (degf + degF2R) / tc
    pprs = np.array(p/pc)

    # Correlation validity range warnings (non-blocking)
    zname = zmethod.name
    if zname == 'DAK':
        if tr < 1.05 or tr > 3.0:
            warnings.warn(f"DAK Z-factor: Tr={tr:.3f} outside calibration range [1.05, 3.0]", stacklevel=2)
        if np.any(pprs < 0.2) or np.any(pprs > 30):
            warnings.warn(f"DAK Z-factor: Ppr outside calibration range [0.2, 30]", stacklevel=2)
    elif zname == 'HY':
        if tr < 1.15 or tr > 3.0:
            warnings.warn(f"HY Z-factor: Tr={tr:.3f} outside calibration range [1.15, 3.0]", stacklevel=2)
        if np.any(pprs > 24):
            warnings.warn(f"HY Z-factor: Ppr outside calibration range [0, 24]", stacklevel=2)

    def zdak(pprs, tr):
        # DAK from Equations 2.7-2.8 from 'Petroleum Reservoir Fluid Property Correlations' by W. McCain et al.
        # Vectorized Newton-Raphson on reduced density rhor
        A1, A2, A3, A4, A5, A6, A7, A8, A9, A10, A11 = _DAK_A

        R1 = A1 + A2 / tr + A3 / tr**3 + A4 / tr**4 + A5 / tr**5
        R2 = _DAK_LEADING * pprs / tr  # Array
        R3 = A6 + A7 / tr + A8 / tr**2
        R4 = A9 * (A7 / tr + A8 / tr**2)
        R5 = A10 / tr**3

        rhor = _DAK_LEADING * pprs / tr  # Initial guess (array)
        rhor = np.maximum(rhor, 1e-10)

        converged = False
        for _ in range(100):
            r2 = rhor ** 2
            r5 = rhor ** 5
            exp_term = np.exp(-A11 * r2)
            f_val = (R1 * rhor - R2 / rhor + R3 * r2 - R4 * r5 +
                     R5 * r2 * (1 + A11 * r2) * exp_term + 1)
            # d/drhor of R5*rhor^2*(1+A11*rhor^2)*exp(-A11*rhor^2)
            # = 2*R5*rhor*exp(-A11*rhor^2) * (1 + A11*rhor^2 - (A11*rhor^2)^2)
            fp_val = (R1 + R2 / r2 + 2 * R3 * rhor - 5 * R4 * rhor**4 +
                      2 * R5 * rhor * exp_term *
                      (1 + A11 * r2 - (A11 * r2) ** 2))
            fp_val = np.where(np.abs(fp_val) < 1e-30, 1e-30, fp_val)
            # Converge on both function value and step size (matching original scalar logic)
            if np.all(np.abs(f_val) < tolerance):
                converged = True
                break
            step = f_val / fp_val
            rhor_new = rhor - step
            rhor_new = np.maximum(rhor_new, 1e-10)
            if np.all(np.abs(rhor - rhor_new) < tolerance):
                rhor = rhor_new
                converged = True
                break
            rhor = rhor_new

        if not converged:
            warnings.warn("DAK Z-factor: Newton-Raphson did not converge within 100 iterations; "
                          "result may be inaccurate", stacklevel=2)

        zout = _DAK_LEADING * pprs / (rhor * tr)
        # Below Tr ~1.0 in the two-phase region there is no single-phase gas
        # root: Newton collapses rhor towards its floor and the step test then
        # reports convergence on a Z of order 1e8. Re-check the residual at exit.
        r2 = rhor ** 2
        f_exit = (R1 * rhor - R2 / rhor + R3 * r2 - R4 * rhor ** 5 +
                  R5 * r2 * (1 + A11 * r2) * np.exp(-A11 * r2) + 1)
        no_root = np.abs(f_exit) > _Z_EXIT_RESIDUAL
        if np.any(no_root):
            warnings.warn("DAK Z-factor: no single-phase gas root (Tr below ~1.0 in the "
                          "two-phase region); affected values returned as NaN", stacklevel=2)
            zout = np.where(no_root, np.nan, zout)
        return process_output(zout, is_list)

    # Hall & Yarborough — Vectorized Newton-Raphson
    def z_hy(pprs, tr):

        tpr_inv = 1/tr  # Reciprocal reduced temperature
        t2 = tpr_inv ** 2
        _a0, _a1, _b0, _b1, _b2, _c0, _c1, _c2, _d0, _d1 = _HY_COEFFS
        a = _a0 * tpr_inv * np.exp(_a1 * (1 - tpr_inv) ** 2)
        b = tpr_inv * (_b0 + _b1 * tpr_inv + _b2 * t2)
        c = tpr_inv * (_c0 + _c1 * tpr_inv + _c2 * t2)
        D = _d0 + _d1 * tpr_inv

        # Initial guess for reduced density y from Z = 1 (classic HY starting point)
        y = np.maximum(a * pprs, 1e-10)

        converged = False
        for _ in range(100):
            # Newton-Raphson step on y, then compare successive iterates
            y_safe = np.clip(y, 1e-10, 0.99)
            omy3 = (1 - y_safe) ** 3
            omy4 = (1 - y_safe) ** 4
            f_val = ((y_safe + y_safe**2 + y_safe**3 - y_safe**4) / omy3) - a * pprs - b * y_safe**2 + c * y_safe**D
            df_val = ((1 + 4*y_safe + 4*y_safe**2 - 4*y_safe**3 + y_safe**4) / omy4) - 2*b*y_safe + c*D * y_safe**(D-1)
            df_val = np.where(np.abs(df_val) < 1e-30, 1e-30, df_val)
            y_new = np.maximum(y_safe - f_val / df_val, 1e-10)
            rel_err = np.abs(y_new - y) / np.maximum(np.abs(y_new), 1e-10)
            y = y_new
            if np.all(rel_err <= 0.0005):
                converged = True
                break

        y = np.maximum(y, 1e-30)
        zout = a * pprs / y
        if not converged:
            # Elements still cycling at exit have no single-phase root (Tr below
            # ~1.0); their last iterate is exactly Z = 1.0, so return NaN instead
            warnings.warn("HY Z-factor: no single-phase gas root (Newton did not converge; "
                          "Tr below ~1.0 in the two-phase region); affected values "
                          "returned as NaN", stacklevel=2)
            zout = np.where(rel_err > 0.0005, np.nan, zout)
        return process_output(zout, is_list)

    mws, tcs, pcs = _BNS_MWS.copy(), _BNS_TCS.copy(), _BNS_PCS.copy()
    ACF, VSHIFT = _BNS_ACF, _BNS_VSHIFT
    OmegaA, OmegaB, VCVIS = _BNS_OMEGAA, _BNS_OMEGAB, _BNS_VCVIS

    # BNS tuned Peng Robinson EOS
    # More information about formulation and applicability can be found here; https://github.com/mwburgoyne/5_Component_PengRobinson_Z-Factor
    def z_bur(psias, degf):
        degR = degf + degF2R

        z = np.array([co2, h2s, n2, h2, he, 1 - co2 - h2s - n2 - h2 - he])

        tcs[-1], pcs[-1] = tc, pc  # Hydrocarbon Tc and Pc from SG using BNS correlation
        trs = degR / tcs

        m = 0.37464 + 1.54226 * ACF - 0.26992 * ACF**2
        alpha = (1 + m * (1 - np.sqrt(trs)))**2

        kij = _calc_bips_fast(degR, tc)

        # Vectorized across all pressures (N = len(psias))
        prs = psias[:, None] / pcs[None, :]            # (N, 5)
        Ai = OmegaA * alpha * prs / trs**2             # (N, 5)
        Bi = OmegaB * prs / trs                        # (N, 5)

        # Mixing rule A: A = sum_ij z_i*z_j*sqrt(Ai_i*Ai_j)*(1-kij)
        sqrt_Ai = np.sqrt(Ai)                          # (N, 5)
        w = z * sqrt_Ai                                # (N, 5)
        onemk = 1.0 - kij                              # (5, 5)
        A = np.sum((w @ onemk) * w, axis=1)            # (N,)

        # Mixing rule B
        B = Bi @ z                                      # (N,)

        # Cubic coefficients: Z^3 + c2*Z^2 + c1*Z + c0 = 0
        c2 = -(1.0 - B)
        c1_coeff = A - 3.0 * B**2 - 2.0 * B
        c0 = -(A * B - B**2 - B**3)

        # Solve all cubics at once, with Gibbs-criterion root selection
        Z_raw = _bns_z_eos(A, B, c2, c1_coeff, c0)               # (N,)

        # Volume translation
        vshift = np.sum(z * VSHIFT * Bi, axis=1)       # (N,)
        zout = Z_raw - vshift

        return process_output(zout, is_list)
        
    zfuncs = {"DAK": zdak, "HY": z_hy, "BNS": z_bur}

    # Rust acceleration dispatch (batch — single FFI call for all pressures).
    # The effective tc/pc (computed once via gas_tc_pc above, honouring any
    # single-sided user override) are forwarded unconditionally as
    # tc_user/pc_user. For BNS they override only the HC pseudo-component
    # (inert Tc/Pc stay at BNS internal constants).
    if RUST_AVAILABLE:
        if zmethod.name in ('BNS', 'BUR'):
            zout = np.array(_rust_module.bns_zfactor_batch(
                p.tolist(), float(degf), float(sg),
                float(co2), float(h2s), float(n2), float(h2),
                float(tc), float(pc), he_frac=float(he),
            ))
            return process_output(zout, is_list)
        elif zmethod.name == 'DAK':
            zout = np.array(_rust_module.dak_zfactor_batch(
                p.tolist(), float(degf), float(sg),
                float(co2), float(h2s), float(n2),
                float(tc), float(pc),
            ))
            return process_output(zout, is_list)
        elif zmethod.name == 'HY':
            zout = np.array(_rust_module.hy_zfactor_batch(
                p.tolist(), float(degf), float(sg),
                float(co2), float(h2s), float(n2),
                float(tc), float(pc),
            ))
            return process_output(zout, is_list)

    if zmethod.name in ('BNS', 'BUR'):
        return zfuncs["BNS"](p, degf)
    else:
        return zfuncs[zmethod.name](pprs, tr)

def gas_ug(
    p: npt.ArrayLike,
    sg: float,
    degf: float,
    zmethod: z_method = z_method.DAK,
    cmethod: c_method = c_method.PMC,
    co2: float = 0,
    h2s: float = 0,
    n2: float = 0,
    h2: float = 0,
    tc: float = 0,
    pc: float = 0,
    zee: float = 0,
    ugz = False,
    metric: bool = False, he: float = 0, ag: bool = False
) -> np.ndarray:
    """ Returns Gas Viscosity (cP) or Gas Viscosity * Z-Factor
        Uses Lee, Gonzalez & Eakin (1966) Correlation using equations 2.14-2.17 from 'Petroleum Reservoir Fluid Property Correlations' by W. McCain et al.
        Except if 'BNS' Z-Factor method chosen, in which case tuned LBC viscosity model will be used instead

          p: Gas pressure (psia | barsa)
          sg: Gas SG relative to air
          degf: Reservoir Temperature (deg F | deg C).
          zmethod: Method for calculating Z-Factor
                   'DAK' Dranchuk & Abou-Kassem (1975) using from Equations 2.7-2.8 from 'Petroleum Reservoir Fluid Property Correlations' by W. McCain et al.
                   'HY' Hall & Yarborough (1973)
                   'BNS' Tuned 5 component Peng Robinson EOS model, Burgoyne, Nielsen and Stanko (2025), SPE-229932-MS
                    defaults to 'DAK' if not specified, or to 'BNS' if h2 mole fraction is specified
          cmethod: Method for calculting critical properties
                   'SUT' for Sutton with Wichert & Aziz non-hydrocarbon corrections, or
                   'PMC' for Piper, McCain & Corredor (1999) correlation, using equations 2.4 - 2.6 from 'Petroleum Reservoir Fluid Property Correlations' by W. McCain et al.
                   'BNS' for Burgoyne, Nielsen and Stanko method (2025). If h2 > 0, then 'BNS' will be used
                   Defaults to 'PMC'
          co2: Molar fraction of CO2. Defaults to zero if undefined
          h2s: Molar fraction of H2S. Defaults to zero if undefined
          n2: Molar fraction of Nitrogen. Defaults to zero if undefined
          h2: Molar fraction of Hydrogen. Defaults to zero if undefined
          tc: Critical gas temperature (deg R | K). Calculates using cmethod if not specified. For BNS, overrides only the hydrocarbon pseudo-component Tc (inert Tc stay at BNS internal constants)
          pc: Critical gas pressure (psia | barsa). Calculates using cmethod if not specified. For BNS, overrides only the hydrocarbon pseudo-component Pc (inert Pc stay at BNS internal constants)
          zee: Gas Z-Factor. If undefined, will trigger Z-Factor calculation.
          ugz: Boolean flag that if True returns ugZ instead of ug
          metric: If True, input/output in Eclipse METRIC units (barsa, degC). Defaults to False (FIELD)
    """
    if metric:
        p = np.asarray(p) * BAR_TO_PSI if not isinstance(p, (int, float)) else p * BAR_TO_PSI
        degf = degc_to_degf(degf)
        if isinstance(tc, (int, float)) and tc > 0:
            tc = tc * 1.8  # K to deg R
        if isinstance(pc, (int, float)) and pc > 0:
            pc = pc * BAR_TO_PSI
    zee_provided = not (isinstance(zee, (int, float, bool)) and not zee)
    p, is_list = convert_to_numpy(p)
    zee, _ = convert_to_numpy(zee)

    zmethod, cmethod = _resolve_methods(zmethod, cmethod, h2=h2, he=he)
    # Effective tc/pc resolved once via gas_tc_pc (honours single-sided user
    # overrides); forwarded to gas_z and the Rust batch viscosity paths.
    tc, pc = gas_tc_pc(sg, co2, h2s, n2, h2, cmethod.name, tc, pc, he=he, ag=ag)

    t = degf + degF2R
    m = MW_AIR * sg

    if not zee_provided or not check_2_inputs(zee, p): # Need to calculate Z-Factors if not same length / type as p
         zee = gas_z(p, sg, degf, zmethod, cmethod, co2, h2s, n2, h2, tc, pc, he=he, ag=ag)

    # Rust-accelerated viscosity (batch — single FFI call for all pressures).
    # For BNS, the effective tc/pc is forwarded as HC-only override (inert
    # Tc/Pc stay at BNS internal constants).
    if RUST_AVAILABLE:
        if zmethod.name not in ('BNS', 'BUR'):
            ug_list = np.array(_rust_module.gas_ug_lge_batch(
                p.tolist(), zee.tolist(), sg, degf
            ))
            ug = process_output(ug_list, is_list)
        else:
            ug_list = np.array(_rust_module.gas_ug_lbc_batch(
                p.tolist(), zee.tolist(), sg, degf, co2, h2s, n2, h2,
                float(tc), float(pc), he=float(he),
            ))
            ug = process_output(ug_list, is_list)
        if ugz:
            return process_output(ug * zee, is_list)
        else:
            return process_output(ug, is_list)

    if zmethod.name not in ('BNS', 'BUR'):
        ug = process_output(_lge_viscosity(p, t, sg, zee), is_list)
    else:
        # Vectorized LBC viscosity for BNS method
        # From https://wiki.whitson.com/bopvt/visc_correlations/
        mws_lbc = _BNS_MWS.copy()
        tcs_lbc = _BNS_TCS.copy()
        pcs_lbc = _BNS_PCS.copy()
        VCVIS_lbc = _BNS_VCVIS.copy()  # Copy to avoid mutating module-level array

        degR = degf + degF2R
        zi = np.array([co2, h2s, n2, h2, he, 1 - co2 - h2s - n2 - h2 - he])
        if n2 + co2 + h2s + h2 + he < 1:
            sg_hc = ((sg - (co2 * mws_lbc[0] + h2s * mws_lbc[1] + n2 * mws_lbc[2] + h2 * mws_lbc[3] + he * mws_lbc[4]) / MW_AIR)
                     / (1 - co2 - h2s - n2 - h2 - he))
        else:
            sg_hc = 0.75

        sg_hc = max(sg_hc, _BNS_SG_METHANE)
        hc_gas_mw = sg_hc * MW_AIR

        mws_lbc[-1] = hc_gas_mw
        # Effective HC pseudo-component Tc/Pc resolved once at entry (user
        # overrides, including single-sided, already applied by gas_tc_pc).
        tcs_lbc[-1], pcs_lbc[-1] = tc, pc
        VCVIS_lbc[-1] = _BNS_VCVIS_HC[0] * (hc_gas_mw - _BNS_CH4_MW) + _BNS_VCVIS_HC[1]

        # Vectorized Stiel-Thodos
        Tr = degR / tcs_lbc
        Tc_K = tcs_lbc * 5.0 / 9.0
        Pc_atm = pcs_lbc / psc
        eta_st = Tc_K**(1.0/6.0) / (mws_lbc**0.5 * Pc_atm**(2.0/3.0))
        ui_low = _ST_LOW[0] * Tr**_ST_LOW[1] / eta_st
        ui_high = _ST_HIGH[0] * np.maximum(_ST_HIGH[1] * Tr + _ST_HIGH[2], 1e-30)**(5.0/8.0) / eta_st
        ui = np.where(Tr <= _ST_TR_THRESH, ui_low, ui_high)

        # Herning-Zippener dilute gas mixture viscosity
        sqrt_mws = np.sqrt(mws_lbc)
        u0_val = np.sum(zi * ui * sqrt_mws) / np.sum(zi * sqrt_mws)

        # LBC mixture parameters
        a_lbc = _LBC_POLY
        rhoc = 1.0 / np.sum(VCVIS_lbc * zi)
        eta_mix = np.abs(np.sum(zi * Tc_K))**(1.0/6.0) / (np.abs(np.sum(zi * mws_lbc))**0.5 * np.abs(np.sum(zi * Pc_atm))**(2.0/3.0))

        # Vectorized over pressures (zee already converted to numpy above)
        rhor = p / (zee * R * degR * rhoc)
        lhs = a_lbc[0] + rhor * (a_lbc[1] + rhor * (a_lbc[2] + rhor * (a_lbc[3] + rhor * a_lbc[4])))
        ug = process_output((lhs**4 - _LBC_OFFSET) / eta_mix + u0_val, is_list)
    if ugz:
        return process_output(ug * zee, is_list)
    else:
        return process_output(ug, is_list)

def gas_thermal(
    p: npt.ArrayLike,
    sg: float,
    degf: float,
    co2: float = 0,
    h2s: float = 0,
    n2: float = 0,
    h2: float = 0,
    tc: float = 0,
    pc: float = 0,
    metric: bool = False, he: float = 0, ag: bool = False
) -> dict:
    """ Returns gas enthalpy, heat capacities and Joule-Thomson coefficient from the BNS
        tuned 5-component Peng Robinson EOS (Burgoyne, Nielsen & Stanko 2025, SPE-229932-MS).

        Only the BNS method is supported; DAK and HY are Z-factor correlations and carry no
        caloric information.

        Returns a dict of {'H', 'Cp', 'Cv', 'JT'}, each a float or numpy array matching the
        shape of p:
            'H'  : Enthalpy relative to 60 degF and 14.696 psia (Btu/lb-mol | kJ/kmol)
            'Cp' : Isobaric heat capacity                       (Btu/(lb-mol.degR) | kJ/(kmol.K))
            'Cv' : Isochoric heat capacity                      (Btu/(lb-mol.degR) | kJ/(kmol.K))
            'JT' : Joule-Thomson coefficient                    (degF/psi | degC/MPa)

        p: Gas pressure (psia | barsa)
        sg: Gas SG relative to air. Single float only
        degf: Gas temperature (deg F | deg C)
        co2: Molar fraction of CO2. Defaults to zero
        h2s: Molar fraction of H2S. Defaults to zero
        n2: Molar fraction of N2. Defaults to zero
        h2: Molar fraction of H2. Defaults to zero
        tc: Overrides the hydrocarbon pseudo-component Tc (deg R | K). Inert Tc stay at BNS
            internal constants
        pc: Overrides the hydrocarbon pseudo-component Pc (psia | barsa). Inert Pc stay at BNS
            internal constants
        metric: If True, input/output in Eclipse METRIC units. Defaults to False (FIELD)

        Accuracy, measured against CoolProp reference EOS over 60-300 degF and
        100-10,000 psia, single phase (see docs):
            Pure CO2: Cp within 4.3% mean, JT within 4.1% mean
            Pure CH4: Cp within 0.8% mean, JT within 9.5% mean
        Worst Cp errors (about -24%) occur close to the CO2 critical point, where a cubic
        cannot represent the heat-capacity ridge. Use a reference EOS for dense-phase CO2.
        Departure enthalpy for lean hydrocarbon gas carries a systematic bias of about -11%
        against the reference and should be treated with caution.
    """
    p, degf, tc_in, pc_in = _metric_to_field_pvt(p, degf, tc, pc, metric)
    validate_pe_inputs(p=p, degf=degf)
    psias, is_list = np.asarray(p, dtype=float).reshape(-1), isinstance(p, (list, tuple, np.ndarray))
    degR = degf + degF2R

    # Hydrocarbon pseudo-component critical properties from the BNS correlation,
    # honouring a user override exactly as gas_z does
    tc_hc, pc_hc = gas_tc_pc(sg=sg, co2=co2, h2s=h2s, n2=n2, h2=h2, he=he, ag=ag, cmethod='BNS',
                             tc=tc_in, pc=pc_in)

    zf = np.array([co2, h2s, n2, h2, he, 1 - co2 - h2s - n2 - h2 - he])
    if zf[-1] < 0:
        raise ValueError("Inert mole fractions sum to more than 1.0")

    tcs, pcs, mws = _BNS_TCS.copy(), _BNS_PCS.copy(), _BNS_MWS.copy()
    tcs[-1], pcs[-1] = tc_hc, pc_hc
    if co2 + h2s + n2 + h2 + he < 1.0:
        hc_sg = (sg - (co2 * MW_CO2 + h2s * MW_H2S + n2 * MW_N2 + h2 * MW_H2 + he * MW_HE) / MW_AIR) \
                / (1 - co2 - h2s - n2 - h2 - he)
    else:
        hc_sg = 0.75
    hc_mw = max(_BNS_SG_METHANE, hc_sg) * MW_AIR
    mws[-1] = hc_mw

    ACF, VSHIFT = _BNS_ACF, _BNS_VSHIFT
    OmegaA, OmegaB = _BNS_OMEGAA, _BNS_OMEGAB
    trs, prs = degR / tcs, psias[:, None] / pcs[None, :]

    m_i = 0.37464 + 1.54226 * ACF - 0.26992 * ACF**2
    sqrt_tr = np.sqrt(trs)
    alpha = (1.0 + m_i * (1.0 - sqrt_tr))**2
    a_c_i = OmegaA * R**2 * tcs**2 / pcs
    a_i = a_c_i * alpha
    b_i = OmegaB * R * tcs / pcs

    kij = _calc_bips_fast(degR, tc_hc)
    dkij_dT, d2kij_dT2 = _calc_bip_derivs(degR, tc_hc)

    # Temperature derivatives of alpha, and hence of a_i
    d_alpha_dT = (-m_i * (1.0 + m_i * (1.0 - sqrt_tr)) / sqrt_tr) / tcs
    d2_alpha_dT2 = (2.0 * (-m_i / (2.0 * sqrt_tr))**2
                    + 2.0 * (1.0 + m_i * (1.0 - sqrt_tr)) * (m_i / (4.0 * trs**1.5))) / tcs**2
    da_i_dT, d2a_i_dT2 = a_c_i * d_alpha_dT, a_c_i * d2_alpha_dT2

    # Mixture a and its temperature derivatives. The dkij/dT and d2kij/dT2 terms are
    # required because the BNS BIPs are temperature dependent.
    sqrt_aij = np.sqrt(np.outer(a_i, a_i))
    N_ij = da_i_dT[:, None] * a_i[None, :] + a_i[:, None] * da_i_dT[None, :]
    aij = sqrt_aij * (1.0 - kij)
    daij_dT = -dkij_dT * sqrt_aij + (1.0 - kij) * 0.5 * (N_ij / sqrt_aij)
    d2a_term = (d2a_i_dT2[:, None] * a_i[None, :]
                + 2.0 * da_i_dT[:, None] * da_i_dT[None, :]
                + a_i[:, None] * d2a_i_dT2[None, :])
    d2aij_dT2 = (-(N_ij / sqrt_aij) * dkij_dT
                 + (1.0 - kij) * 0.5 * (d2a_term / sqrt_aij - N_ij**2 / (2.0 * sqrt_aij**3))
                 - sqrt_aij * d2kij_dT2)

    zzT = np.outer(zf, zf)
    a_mix = float(np.sum(zzT * aij))
    da_mix_dT = float(np.sum(zzT * daij_dT))
    d2a_mix_dT2 = float(np.sum(zzT * d2aij_dT2))
    b_mix = float(np.dot(zf, b_i))

    RT = R * degR
    A = a_mix * psias / RT**2
    B = b_mix * psias / RT
    c2 = -(1.0 - B)
    c1_coeff = A - 3.0 * B**2 - 2.0 * B
    c0 = -(A * B - B**2 - B**3)
    z_eos = _bns_z_eos(A, B, c2, c1_coeff, c0)

    # Peneloux translation as a constant molar volume offset (cuft/lb-mol). The p/T
    # dependence of Bi cancels against RT/p exactly, so c_mix is constant. A constant
    # translation leaves Cp, Cv and entropy unchanged, but shifts enthalpy by -c_mix*p
    # and the Joule-Thomson coefficient by +c_mix/Cp.
    c_mix = float(np.dot(zf, VSHIFT * b_i))

    # Ideal-gas Cp and its integral from the reference temperature
    cp_poly = _bns_cp_poly(hc_mw)
    T_K, T_ref_K = degR * 5.0 / 9.0, (_BNS_T_REF_F + degF2R) * 5.0 / 9.0
    Cp_IG = float(np.dot(zf, np.array([np.polyval(cp_poly[i, ::-1], T_K) for i in range(len(zf))]))) * R_THERMO
    H_IG = R_THERMO * 9.0 / 5.0 * float(np.dot(zf, sum(
        cp_poly[:, k] / (k + 1) * (T_K**(k + 1) - T_ref_K**(k + 1)) for k in range(5))))

    H0_ = _BNS_H0.copy()
    x_hc = hc_mw - _BNS_CH4_MW
    H0_[-1] = _BNS_H0_HC[0] * x_hc**2 + _BNS_H0_HC[1] * x_hc + _BNS_H0_HC[2]
    H0 = float(np.dot(zf, H0_))

    # PR departure enthalpy
    sqrt2 = np.sqrt(2.0)
    Bdim = b_mix * psias / RT
    log_arg = (z_eos + (sqrt2 + 1.0) * Bdim) / (z_eos - (sqrt2 - 1.0) * Bdim)
    X = (degR * da_mix_dT - a_mix) / (2.0 * sqrt2 * b_mix)
    H_dep = (R * degR * (z_eos - 1.0) + X * np.log(log_arg)) / FT3_PSIA_TO_BTU
    H_vshift = -c_mix * (psias - _BNS_P_REF_PSIA) / FT3_PSIA_TO_BTU
    H_total = H_IG + H_dep + H_vshift - H0

    # dZ/dT at constant p, by implicit differentiation of the cubic
    dB_dT = -B / degR
    dA_dT = psias / RT**2 * da_mix_dT - 2.0 * a_mix * psias / (R**2 * degR**3)
    dF_dz = 3.0 * z_eos**2 - 2.0 * (1.0 - B) * z_eos + (A - 3.0 * B**2 - 2.0 * B)
    dF_dA = z_eos - B
    dF_dB = z_eos**2 - (6.0 * B + 2.0) * z_eos - A + 2.0 * B + 3.0 * B**2
    dz_dT = -(dF_dA * dA_dT + dF_dB * dB_dT) / dF_dz

    # Cp = Cp_ideal + d(H_departure)/dT at constant p
    dBdim_dT = -Bdim / degR
    Nn, Dd = z_eos + (sqrt2 + 1.0) * Bdim, z_eos - (sqrt2 - 1.0) * Bdim
    dln_dT = (dz_dT + (sqrt2 + 1.0) * dBdim_dT) / Nn - (dz_dT - (sqrt2 - 1.0) * dBdim_dT) / Dd
    dX_dT = degR * d2a_mix_dT2 / (2.0 * sqrt2 * b_mix)
    dHdep_dT = (R * (z_eos - 1.0) + R * degR * dz_dT
                + dX_dT * np.log(Nn / Dd) + X * dln_dT) / FT3_PSIA_TO_BTU
    Cp_total = Cp_IG + dHdep_dT

    # Cv and JT. Cp and Cv are evaluated on the untranslated EOS deliberately: a constant
    # translation leaves U(T,V) and S(T,p) unchanged, so both heat capacities are invariant
    # under it. Only the volume itself is translated, which is what JT sees.
    V = z_eos * RT / psias
    V_shifted = V - c_mix
    dV_dT = (R / psias) * (z_eos + degR * dz_dT)
    dP_dV_T = (-RT / (V - b_mix)**2
               + 2.0 * a_mix * (V + b_mix) / (V**2 + 2.0 * b_mix * V - b_mix**2)**2)
    Cv_total = Cp_total + (degR * dV_dT**2 * dP_dV_T) / FT3_PSIA_TO_BTU
    JT = (degR * dV_dT - V_shifted) / (Cp_total * FT3_PSIA_TO_BTU)

    result = {'H': H_total, 'Cp': Cp_total, 'Cv': Cv_total, 'JT': JT}
    if metric:
        result['H'] = result['H'] * 2.326            # Btu/lb-mol -> kJ/kmol
        result['Cp'] = result['Cp'] * 4.186800585    # Btu/(lb-mol.degR) -> kJ/(kmol.K)
        result['Cv'] = result['Cv'] * 4.186800585
        result['JT'] = result['JT'] * 80.576521      # degF/psi -> degC/MPa
    return {k: process_output(v, is_list) for k, v in result.items()}

def gas_cg(
    p: npt.ArrayLike,
    sg: float,
    degf: float,
    co2: float = 0,
    h2s: float = 0,
    n2: float = 0,
    h2: float = 0,
    tc: float = 0,
    pc: float = 0,
    zmethod: z_method = z_method.DAK,
    cmethod: c_method = c_method.PMC,
    metric: bool = False, he: float = 0, ag: bool = False
) -> np.ndarray:
    """ Returns gas compressibility (1/psi) using the 'DAK' Dranchuk & Abou-Kassem (1975) Z-Factor &
        Critical property correlation values if not explicitly specified
        If h2 > 0, will use the 'BNS' Z-Factor method
        p: Gas pressure (psia | barsa)
        sg: Gas SG relative to air
        degf: Gas Temperature (deg F | deg C)
        co2: Molar fraction of CO2. Defaults to zero if undefined
        h2s: Molar fraction of H2S. Defaults to zero if undefined
        n2: Molar fraction of Nitrogen. Defaults to zero if undefined
        h2: Molar fraction of Hydrogen. Defaults to zero if undefined
        tc: Critical gas temperature (deg R | K). Uses cmethod correlation if not specified. For BNS, overrides only the hydrocarbon pseudo-component Tc (inert Tc stay at BNS internal constants)
        pc: Critical gas pressure (psia | barsa). Uses cmethod correlation if not specified. For BNS, overrides only the hydrocarbon pseudo-component Pc (inert Pc stay at BNS internal constants)
        zmethod: Method for calculating Z-Factor
                   'DAK' Dranchuk & Abou-Kassem (1975) using from Equations 2.7-2.8 from 'Petroleum Reservoir Fluid Property Correlations' by W. McCain et al.
                   'HY' Hall & Yarborough (1973)
                   'BNS' Tuned 5 component Peng Robinson EOS model, Burgoyne, Nielsen and Stanko (2025), SPE-229932-MS
                    defaults to 'DAK' if not specified, or to 'BNS' if h2 mole fraction is specified
        cmethod: Method for calculating Tc and Pc
                 'SUT' for Sutton with Wichert & Aziz non-hydrocarbon corrections, or
                 'PMC' for Piper, McCain & Corredor (1999) correlation, using equations 2.4 - 2.6 from 'Petroleum Reservoir Fluid Property Correlations' by W. McCain et al.
                 'BNS' for Burgoyne, Nielsen and Stanko method (2025). If h2 > 0, then 'BNS' will be used
                 Defaults to 'PMC'
          metric: If True, input/output in Eclipse METRIC units (barsa, degC, 1/barsa). Defaults to False (FIELD)
    """
    p, degf, tc, pc = _metric_to_field_pvt(p, degf, tc, pc, metric)
    zmethod, cmethod = _resolve_methods(zmethod, cmethod, h2=h2, he=he)

    p, is_list = convert_to_numpy(p)
    tc, pc = gas_tc_pc(sg=sg, co2=co2, h2s=h2s, n2=n2, h2 = h2, he=he, ag=ag, tc=tc, pc=pc, cmethod=cmethod)

    degR = (degf + degF2R)
    dp = np.maximum(p * 1e-4, 0.01)  # Relative step, floor at 0.01 psi
    p_both = np.concatenate([p, p + dp])
    zee_both = gas_z(p=p_both, sg=sg, degf=degf, zmethod=zmethod, cmethod=cmethod, co2=co2, h2s=h2s, n2=n2, h2=h2, he=he, ag=ag, tc=tc, pc=pc)
    n = len(p)
    zee1 = zee_both[:n]
    zee2 = zee_both[n:]

    vol1 = zee1*R*degR/p
    vol2 = zee2*R*degR/(p+dp)

    result = process_output((vol1 - vol2)/((vol1 + vol2)/2) / dp, is_list) # 1/psi
    if metric:
        return result * INVPSI_TO_INVBAR  # 1/psi -> 1/barsa
    return result

def gas_bg(
    p: npt.ArrayLike,
    sg: float,
    degf: float,
    zmethod: z_method = z_method.DAK,
    cmethod: c_method = c_method.PMC,
    co2: float = 0,
    h2s: float = 0,
    n2: float = 0,
    h2: float = 0,
    tc: float = 0,
    pc: float = 0,
    metric: bool = False, he: float = 0, ag: bool = False
) -> np.ndarray:
    """ Returns Bg (gas formation volume factor) for natural gas (rcf/scf)
        p: Gas pressure (psia | barsa)
        sg: Gas SG relative to air
        degf: Reservoir Temperature (deg F | deg C)
        zmethod: Method for calculating Z-Factor
                 'DAK' Dranchuk & Abou-Kassem (1975) using from Equations 2.7-2.8 from 'Petroleum Reservoir Fluid Property Correlations' by W. McCain et al.
                 'HY' Hall & Yarborough (1973)
                 'BNS' Tuned 5 component Peng Robinson EOS model, Burgoyne, Nielsen and Stanko (2025), SPE-229932-MS
                 defaults to 'DAK' if not specified, or to 'BNS' if h2 mole fraction is specified
        cmethod: Method for calculting critical properties
                 'SUT' for Sutton with Wichert & Aziz non-hydrocarbon corrections, or
                 'PMC' for Piper, McCain & Corredor (1999) correlation, using equations 2.4 - 2.6 from 'Petroleum Reservoir Fluid Property Correlations' by W. McCain et al.
                 'BNS' for Burgoyne, Nielsen and Stanko method (2025). If h2 > 0, then 'BNS' will be used
                 Defaults to 'PMC'
          co2: Molar fraction of CO2. Defaults to zero if undefined
          h2s: Molar fraction of H2S. Defaults to zero if undefined
          n2: Molar fraction of Nitrogen. Defaults to zero if undefined
          h2: Molar fraction of Hydrogen. Defaults to zero if undefined
          tc: Critical gas temperature (deg R | K). Calculates using cmethod if not specified. For BNS, overrides only the hydrocarbon pseudo-component Tc (inert Tc stay at BNS internal constants)
          pc: Critical gas pressure (psia | barsa). Calculates using cmethod if not specified. For BNS, overrides only the hydrocarbon pseudo-component Pc (inert Pc stay at BNS internal constants)
          metric: If True, input/output in Eclipse METRIC units (barsa, degC). Defaults to False (FIELD)
    """
    p, degf, tc, pc = _metric_to_field_pvt(p, degf, tc, pc, metric)
    zmethod, cmethod = _resolve_methods(zmethod, cmethod, h2=h2, he=he)
    p, is_list = convert_to_numpy(p)

    zee = gas_z(p=p, degf=degf, sg=sg, zmethod=zmethod, cmethod=cmethod, co2=co2, h2s=h2s, n2=n2, h2 = h2, he=he, ag=ag, tc=tc, pc=pc)
    degR = (degf + degF2R)
    return process_output(zee * degR / (p * (tsc + degF2R) / psc), is_list)

def gas_sg(hc_mw: float, co2: float, h2s: float, n2: float, h2: float, he: float = 0)  -> float:
    """ Returns the specific gravity (relative to air) of a gas mixture from its
        hydrocarbon molecular weight and inert fractions.

        hc_mw: Molecular weight of the hydrocarbon fraction (lb/lbmol)
        co2, h2s, n2, h2: Mole fractions of CO2, H2S, N2 and H2 (0-1)
    """
    return (hc_mw * (1 - co2 - h2s - n2 - h2 - he)
            + (co2 * MW_CO2 + h2s * MW_H2S + n2 * MW_N2 + h2 * MW_H2 + he * MW_HE)) / MW_AIR

def gas_den(
    p: npt.ArrayLike,
    sg: float,
    degf: float,
    zmethod: z_method = z_method.DAK,
    cmethod: c_method = c_method.PMC,
    co2: float = 0,
    h2s: float = 0,
    n2: float = 0,
    h2: float = 0,
    tc: float = 0,
    pc: float = 0,
    metric: bool = False, he: float = 0, ag: bool = False
) -> np.ndarray:
    """ Returns gas density for natural gas (lb/cuft)
          p: Gas pressure (psia | barsa)
          sg: Gas SG relative to air
          degf: Reservoir Temperature (deg F | deg C)
          zmethod: Method for calculating Z-Factor
                   'DAK' Dranchuk & Abou-Kassem (1975) using from Equations 2.7-2.8 from 'Petroleum Reservoir Fluid Property Correlations' by W. McCain et al.
                   'HY' Hall & Yarborough (1973)
                   'BNS' Tuned 5 component Peng Robinson EOS model, Burgoyne, Nielsen and Stanko (2025), SPE-229932-MS
                   defaults to 'DAK' if not specified, or to 'BNS' if h2 mole fraction is specified
          cmethod: Method for calculting critical properties
                   'SUT' for Sutton with Wichert & Aziz non-hydrocarbon corrections, or
                   'PMC' for Piper, McCain & Corredor (1999) correlation, using equations 2.4 - 2.6 from 'Petroleum Reservoir Fluid Property Correlations' by W. McCain et al.
                   'BNS' for Burgoyne, Nielsen and Stanko method (2025). If h2 > 0, then 'BNS' will be used
                   Defaults to 'PMC'
          co2: Molar fraction of CO2. Defaults to zero if undefined
          h2s: Molar fraction of H2S. Defaults to zero if undefined
          n2: Molar fraction of Nitrogen. Defaults to zero if undefined
          h2: Molar fraction of Hydrogen. Defaults to zero if undefined
          tc: Critical gas temperature (deg R | K). Calculates using cmethod if not specified. For BNS, overrides only the hydrocarbon pseudo-component Tc (inert Tc stay at BNS internal constants)
          pc: Critical gas pressure (psia | barsa). Calculates using cmethod if not specified. For BNS, overrides only the hydrocarbon pseudo-component Pc (inert Pc stay at BNS internal constants)
          metric: If True, input/output in Eclipse METRIC units (barsa, degC, kg/m3). Defaults to False (FIELD)
    """
    p, degf, tc, pc = _metric_to_field_pvt(p, degf, tc, pc, metric)
    zmethod, cmethod = _resolve_methods(zmethod, cmethod, h2=h2, he=he)
    p, is_list = convert_to_numpy(p)

    zee = gas_z(p=p, degf=degf, sg=sg, zmethod=zmethod, cmethod=cmethod, co2=co2, h2s=h2s, n2=n2, h2 = h2, he=he, ag=ag, tc=tc, pc=pc)

    m = sg * MW_AIR

    if co2 == 1:
        m = 44.01
    if h2s == 1:
        m = 34.082
    if n2 == 1:
        m = 28.014
    if h2 == 1:
        m = 2.016
    degR = degf + degF2R
    rhog = p * m / (zee * R * degR)

    result = process_output(rhog, is_list)
    if metric:
        return result * LBCUFT_TO_KGM3  # lb/cuft -> kg/m3
    return result

def gas_ponz2p(
    poverz: npt.ArrayLike,
    sg: float,
    degf: float,
    zmethod: z_method = z_method.DAK,
    cmethod: c_method = c_method.PMC,
    co2: float = 0,
    h2s: float = 0,
    n2: float = 0,
    h2: float = 0,
    tc: float = 0,
    pc: float = 0,
    rtol: float = 1e-7,
    metric: bool = False, he: float = 0, ag: bool = False
) -> np.ndarray:
    """ Returns pressure corresponding to a P/Z value for natural gas (psia)
        Calculated through iterative solution method
        poverz: Gas pressure / Z-Factor (psia | barsa)
        sg: Gas SG relative to air
        degf: Reservoir Temperature (deg F | deg C).
        zmethod: Method for calculating Z-Factor
                 'DAK' Dranchuk & Abou-Kassem (1975) using from Equations 2.7-2.8 from 'Petroleum Reservoir Fluid Property Correlations' by W. McCain et al.
                 'HY' Hall & Yarborough (1973)
                 'BNS' Tuned 5 component Peng Robinson EOS model, Burgoyne, Nielsen and Stanko (2025), SPE-229932-MS
                 defaults to 'DAK' if not specified, or to 'BNS' if h2 mole fraction is specified
        cmethod: Method for calculting critical properties
                 'SUT' for Sutton with Wichert & Aziz non-hydrocarbon corrections, or
                 'PMC' for Piper, McCain & Corredor (1999) correlation, using equations 2.4 - 2.6 from 'Petroleum Reservoir Fluid Property Correlations' by W. McCain et al.
                 'BNS' for Burgoyne, Nielsen and Stanko method (2025). If h2 > 0, then 'BNS' will be used
                 Defaults to 'PMC'
          co2: Molar fraction of CO2. Defaults to zero if undefined
          h2s: Molar fraction of H2S. Defaults to zero if undefined
          n2: Molar fraction of Nitrogen. Defaults to zero if undefined
          h2: Molar fraction of Hydrogen. Defaults to zero if undefined
          tc: Critical gas temperature (deg R | K). Calculates using cmethod if not specified. For BNS, overrides only the hydrocarbon pseudo-component Tc (inert Tc stay at BNS internal constants)
          pc: Critical gas pressure (psia | barsa). Calculates using cmethod if not specified. For BNS, overrides only the hydrocarbon pseudo-component Pc (inert Pc stay at BNS internal constants)
          rtol: Relative solution tolerance. Will iterate until abs[(p - poverz * Z)/p] < rtol
          metric: If True, input/output in Eclipse METRIC units (barsa, degC). Defaults to False (FIELD)
    """
    if metric:
        poverz = np.asarray(poverz) * BAR_TO_PSI if not isinstance(poverz, (int, float)) else poverz * BAR_TO_PSI
        degf = degc_to_degf(degf)
        if tc > 0:
            tc = tc * 1.8  # K to deg R
        if pc > 0:
            pc = pc * BAR_TO_PSI

    zmethod, cmethod = _resolve_methods(zmethod, cmethod, h2=h2, he=he)
    # Effective tc/pc resolved once via gas_tc_pc (honours single-sided user
    # overrides); forwarded to the Rust path and the Python fallback alike.
    tc, pc = gas_tc_pc(sg, co2, h2s, n2, h2, cmethod.name, tc, pc, he=he, ag=ag)

    poverz, is_list = convert_to_numpy(poverz)

    def _ponz2p_err_msg(target):
        return (
            f"gas_ponz2p: no single-phase solution exists for P/Z={target:.4f} at this "
            f"temperature and composition. Target may fall in the two-phase region where "
            f"P/Z is discontinuous."
        )

    # Try Rust-accelerated batch solver for supported method combinations.
    # Effective tc/pc is honoured by the Rust path: mixture override for
    # DAK/HY+SUT, HC-only override for BNS.
    zname = zmethod.name
    if RUST_AVAILABLE:
        try:
            p_list = _rust_module.gas_ponz2p_rust(
                [float(v) for v in poverz], degf, sg,
                zname, _rust_cmethod(cmethod),
                [co2, h2s, n2, h2, he], float(tc), float(pc), rtol,
            )
            result = process_output(np.array(p_list), is_list)
            if metric:
                return result * PSI_TO_BAR
            return result
        except (ImportError, AttributeError):
            pass
        except ValueError as e:
            if "failed to converge" in str(e) or "root not bracketed" in str(e):
                raise ValueError(_ponz2p_err_msg(poverz[0])) from e
            raise

    # Python fallback: scalar bisection
    def PonZ2P_err(args, p):
        ponz, sg, degf, zmethod, cmethod, tc, pc, co2, h2s, n2, h2, he, ag = args
        zee = gas_z(p=p, degf=degf, sg=sg, zmethod=zmethod, cmethod=cmethod, co2=co2, h2s=h2s, n2=n2, h2 = h2, he=he, ag=ag, tc=tc, pc=pc)
        return (p - (ponz * zee)) / p

    p = []
    for ponz in poverz:
        args = (ponz, sg, degf, zmethod, cmethod, tc, pc, co2, h2s, n2, h2, he, ag)
        try:
            p.append(bisect_solve(args, PonZ2P_err, ponz * 0.1, ponz * 5, rtol))
        except (ValueError, RuntimeError) as e:
            raise ValueError(_ponz2p_err_msg(ponz)) from e

    result = process_output(p, is_list)
    if metric:
        return result * PSI_TO_BAR  # psia -> barsa
    return result

def gas_grad2sg(
    grad: float,
    p: float,
    degf: float,
    zmethod: z_method = z_method.DAK,
    cmethod: c_method = c_method.PMC,
    co2: float = 0,
    h2s: float = 0,
    n2: float = 0,
    h2: float = 0,
    tc: float = 0,
    pc: float = 0,
    rtol: float = 1e-7,
    metric: bool = False, he: float = 0, ag: bool = False
) -> float:
    """ Returns insitu gas specific gravity consistent with observed gas gradient. Solution iteratively calculated via bisection
        Calculated through iterative solution method. Bisection bounds span pure H2 (SG ~0.070) to 3.0 to
        accommodate H2-blend and CO2-rich compositions; results outside this range will fail.

        grad: Observed gas gradient (psi/ft | bar/m)
        p: Pressure at observation (psia | barsa)
        degf: Reservoir Temperature (deg F | deg C). Defaults to False if undefined
        zmethod: Method for calculating Z-Factor
                 'DAK' Dranchuk & Abou-Kassem (1975) using from Equations 2.7-2.8 from 'Petroleum Reservoir Fluid Property Correlations' by W. McCain et al.
                 'HY' Hall & Yarborough (1973)
                 'BNS' Tuned 5 component Peng Robinson EOS model, Burgoyne, Nielsen and Stanko (2025), SPE-229932-MS
                 defaults to 'DAK' if not specified, or to 'BNS' if h2 mole fraction is specified
        cmethod: Method for calculting critical properties
                 'SUT' for Sutton with Wichert & Aziz non-hydrocarbon corrections, or
                 'PMC' for Piper, McCain & Corredor (1999) correlation, using equations 2.4 - 2.6 from 'Petroleum Reservoir Fluid Property Correlations' by W. McCain et al.
                 'BNS' for Burgoyne, Nielsen and Stanko method (2025). If h2 > 0, then 'BNS' will be used
                 Defaults to 'PMC'
          co2: Molar fraction of CO2. Defaults to zero if undefined
          h2s: Molar fraction of H2S. Defaults to zero if undefined
          n2: Molar fraction of Nitrogen. Defaults to zero if undefined
          h2: Molar fraction of Hydrogen. Defaults to zero if undefined
          tc: Critical gas temperature (deg R | K). Calculates using cmethod if not specified. For BNS, overrides only the hydrocarbon pseudo-component Tc (inert Tc stay at BNS internal constants)
          pc: Critical gas pressure (psia | barsa). Calculates using cmethod if not specified. For BNS, overrides only the hydrocarbon pseudo-component Pc (inert Pc stay at BNS internal constants)
          rtol: Relative solution tolerance. Will iterate until abs[(grad - calculation)/grad] < rtol
          metric: If True, input/output in Eclipse METRIC units (bar/m, barsa, degC). Defaults to False (FIELD)
    """
    if metric:
        grad = grad * BARM_TO_PSIFT  # bar/m -> psi/ft
        p = p * BAR_TO_PSI
        degf = degc_to_degf(degf)
        if tc > 0:
            tc = tc * 1.8  # K to deg R
        if pc > 0:
            pc = pc * BAR_TO_PSI

    validate_pe_inputs(p=p, degf=degf, co2=co2, h2s=h2s, n2=n2, h2=h2, he=he)
    if grad <= 0:
        raise ValueError("Gas gradient must be positive")

    degR = degf + degF2R

    def grad_err(args, sg):
        grad, p, zmethod, cmethod, tc, pc, co2, h2s, n2, h2, he, ag = args
        m = sg * MW_AIR
        zee = gas_z(p=p, degf=degf, sg=sg, zmethod=zmethod, cmethod=cmethod, co2=co2, h2s=h2s, n2=n2, h2 = h2, he=he, ag=ag, tc=tc, pc=pc)
        grad_calc = p * m / (zee * R * degR) / 144
        error = (grad - grad_calc) / grad
        return error

    zmethod, cmethod = _resolve_methods(zmethod, cmethod, h2=h2, he=he)

    args = (grad, p, zmethod, cmethod, tc, pc, co2, h2s, n2, h2, he, ag)
    # Keep the bracket above the sg the inerts alone contribute (see gas_tc_pc)
    sg_lo = max(_GRAD2SG_SG_LO, _inert_sg(co2, h2s, n2, h2, he) * (1 + 1e-6) + 1e-9)
    return bisect_solve(args, grad_err, sg_lo, _GRAD2SG_SG_HI, rtol)

def gas_dmp(
    p1: float,
    p2: float,
    degf: float,
    sg: float,
    zmethod: z_method = z_method.DAK,
    cmethod: c_method = c_method.PMC,
    co2: float = 0,
    h2s: float = 0,
    n2: float = 0,
    h2: float = 0,
    tc: float = 0,
    pc: float = 0,
    metric: bool = False, he: float = 0, ag: bool = False
) -> float:
    """ Numerical integration of real-gas pseudopressure between two pressures
        Returns integral over range between p1 to p2 (psi**2/cP)
        p1: Starting (lower) pressure (psia | barsa)
        p2: Ending (upper) pressure (psia | barsa)
        degf: Gas Temperature (deg F | deg C)
        sg: Specific gravity of  gas (relative to air)
        zmethod: Method for calculating Z-Factor
                   'DAK' Dranchuk & Abou-Kassem (1975) using from Equations 2.7-2.8 from 'Petroleum Reservoir Fluid Property Correlations' by W. McCain et al.
                   'HY' Hall & Yarborough (1973)
                   'BNS' Tuned 5 component Peng Robinson EOS model, Burgoyne, Nielsen and Stanko (2025), SPE-229932-MS
                   defaults to 'DAK' if not specified, or to 'BNS' if h2 mole fraction is specified
        cmethod: Method for calculting critical properties
                 'SUT' for Sutton with Wichert & Aziz non-hydrocarbon corrections, or
                 'PMC' for Piper, McCain & Corredor (1999) correlation, using equations 2.4 - 2.6 from 'Petroleum Reservoir Fluid Property Correlations' by W. McCain et al.
                 'BNS' for Burgoyne, Nielsen and Stanko method (2025). If h2 > 0, then 'BNS' will be used
                 Defaults to 'PMC'
        co2: Molar fraction of CO2. Defaults to zero if undefined
        h2s: Molar fraction of H2S. Defaults to zero if undefined
        n2: Molar fraction of Nitrogen. Defaults to zero if undefined
        h2: Molar fraction of Hydrogen. Defaults to zero if undefined
        tc: Critical gas temperature (deg R | K). Calculates using cmethod if not specified. For BNS, overrides only the hydrocarbon pseudo-component Tc (inert Tc stay at BNS internal constants)
        pc: Critical gas pressure (psia | barsa). Calculates using cmethod if not specified. For BNS, overrides only the hydrocarbon pseudo-component Pc (inert Pc stay at BNS internal constants)
        metric: If True, input/output in Eclipse METRIC units (barsa, degC, bar^2/cP). Defaults to False (FIELD)
    """
    if metric:
        p1 = p1 * BAR_TO_PSI
        p2 = p2 * BAR_TO_PSI
        degf = degc_to_degf(degf)
        if tc > 0:
            tc = tc * 1.8  # K to deg R
        if pc > 0:
            pc = pc * BAR_TO_PSI
    if p1 < 0:
        raise ValueError(f"Pressure p1 must be non-negative, got {p1}")
    if p2 < 0:
        raise ValueError(f"Pressure p2 must be non-negative, got {p2}")
    if p1 == p2:
        return 0

    zmethod, cmethod = _resolve_methods(zmethod, cmethod, h2=h2, he=he)
    # Effective tc/pc resolved once via gas_tc_pc (honours single-sided user
    # overrides); forwarded to the Rust path and the Python fallback alike.
    tc, pc = gas_tc_pc(sg, co2, h2s, n2, h2, cmethod.name, tc, pc, he=he, ag=ag)

    # Rust-accelerated pseudopressure (entire integration in Rust — no Python round-trips).
    # Effective tc/pc is honoured by the Rust path: mixture override for
    # DAK/HY+SUT, HC-only override for BNS.
    if RUST_AVAILABLE:
        try:
            result = _rust_module.gas_dmp_rust(
                float(p1), float(p2), degf, sg,
                zmethod.name, _rust_cmethod(cmethod),
                [co2, h2s, n2, h2, he], float(tc), float(pc),
            )
            if metric:
                return result * PSI2CP_TO_BAR2CP
            return result
        except ValueError:
            pass  # Fall through to Python for unsupported method combos

    def _gl_integrate(lo, hi, nodes, weights):
        """Batch Gauss-Legendre integration of 2p/(mu*Z) over [lo, hi]."""
        p_mid = (lo + hi) * 0.5
        p_half = (hi - lo) * 0.5
        p_eval = p_mid + p_half * nodes
        zee = gas_z(p=p_eval, degf=degf, sg=sg, zmethod=zmethod, cmethod=cmethod,
                     co2=co2, h2s=h2s, n2=n2, h2=h2, he=he, ag=ag, tc=tc, pc=pc)
        mugz = gas_ug(p_eval, sg, degf, zmethod, cmethod, co2, h2s, n2, h2, tc, pc, zee, ugz=True, he=he, ag=ag)
        return p_half * np.sum(weights * 2.0 * p_eval / mugz)

    # Two-tier integration: compute with n=7 and n=10, compare for convergence
    result_7 = _gl_integrate(p1, p2, _GL7_NODES, _GL7_WEIGHTS)
    result_10 = _gl_integrate(p1, p2, _GL10_NODES, _GL10_WEIGHTS)

    if abs(result_10) < 1e-30 or abs(result_10 - result_7) / abs(result_10) < 1e-5:
        result = result_10
    else:
        # If not converged, split into two subintervals and integrate with n=10 each (batch)
        p_mid = (p1 + p2) * 0.5
        p_half_lo = (p_mid - p1) * 0.5
        p_half_hi = (p2 - p_mid) * 0.5
        p_center_lo = (p1 + p_mid) * 0.5
        p_center_hi = (p_mid + p2) * 0.5

        # Build all evaluation points for both subintervals in a single array
        p_eval = np.concatenate([p_center_lo + p_half_lo * _GL10_NODES,
                                 p_center_hi + p_half_hi * _GL10_NODES])

        zee = gas_z(p=p_eval, degf=degf, sg=sg, zmethod=zmethod, cmethod=cmethod,
                     co2=co2, h2s=h2s, n2=n2, h2=h2, he=he, ag=ag, tc=tc, pc=pc)
        mugz = gas_ug(p_eval, sg, degf, zmethod, cmethod, co2, h2s, n2, h2, tc, pc, zee, ugz=True, he=he, ag=ag)
        integrand = 2.0 * p_eval / mugz

        n = len(_GL10_NODES)
        result = (p_half_lo * np.sum(_GL10_WEIGHTS * integrand[:n]) +
                  p_half_hi * np.sum(_GL10_WEIGHTS * integrand[n:]))

    if metric:
        return result * PSI2CP_TO_BAR2CP  # psi^2/cP -> bar^2/cP
    return result

def gas_fws_sg(sg_g: float, cgr: float, api_st: float, metric: bool = False) -> float:
    """
     Estimates FWS specific gravity of gas-condensate from separator gas SG, CGR and API
     Uses Standing correlation to estimate condensate MW from API.
     Returns SG of FWS gas

     sg_g: Specific gravity of weighted average surface gas (relative to air)
     api_st: Density of stock tank liquid (API)
     cgr: Condensate gas ratio (stb/mmscf | sm3/sm3 if metric=True)
     metric: If True, cgr is in sm3/sm3. Defaults to False (FIELD: stb/mmscf)
     """
    if metric:
        cgr = cgr / STB_PER_MMSCF_TO_SM3_PER_SM3  # sm3/sm3 -> stb/mmscf
    # 1 mmscf separator gas basis with 379.482 scf/lb-mole
    cond_vol = cgr * CUFTperBBL  # cuft/mmscf surface gas
    cond_sg = 141.5 / (api_st + 131.5)
    cond_mass = cond_vol * (cond_sg * WDEN)  # lb
    surface_gas_moles = 1e6 / scf_per_mol  # lb-moles
    surface_gas_mass = sg_g * MW_AIR * surface_gas_moles  # lb
    cond_mw = _STANDING_COND_MW[0] - _STANDING_COND_MW[1] * api_st  # lb/lb-moles (Standing correlation)
    cond_moles = cond_mass / cond_mw  # lb-moles
    fws_gas_mass = cond_mass + surface_gas_mass  # lb
    fws_gas_moles = cond_moles + surface_gas_moles  # lb-moles
    fws_gas_mw = fws_gas_mass / fws_gas_moles  # lb/lb-moles
    return fws_gas_mw / MW_AIR


def gas_hvf_beta(k: float, method: str = 'FK', phi: float = 0.0, *, metric: bool = False) -> float:
    """ Returns the Forchheimer high-velocity-flow (inertial) coefficient β.

        Three correlations for β as a function of rock properties:
        'FK' -- Log-log fit of the Firoozabadi & Katz (1979) consolidated-rock
                β(k) chart: β[1/ft] = 2.172e10 * k^-1.201, k in md. Default.
                Source data: Firoozabadi, A. & Katz, D.L. "An Analysis of
                High-Velocity Gas Flow Through Porous Media," JPT Feb 1979,
                pp.211-216 (SPE-6827).
        'JONES' -- Jones, S.C. (1987) "Using the Inertial Coefficient b to
                   Characterize Heterogeneity in Reservoir Rock," SPE-16949:
                   β[1/ft] = 6.15e10 * k^-1.55, k in md.
        'TCK' -- Tek, Coats, Katz (1962) "The Effect of Turbulence on Flow of
                 Natural Gas through Porous Reservoirs," JPT July 1962,
                 pp.799-806, p. 800: β[1/ft] = 5.5e9 / (k^1.25 * φ^0.75).
                 Requires phi > 0.

        k: Permeability (md). To evaluate β at a damaged-zone permeability,
           pass k' = k * krg (absolute permeability times gas krg at critical
           oil saturation).
        method: 'FK' | 'JONES' | 'TCK'. Defaults to 'FK'.
        phi: Porosity fraction, required for 'TCK'.
        metric: If True, returns β in 1/m; else 1/ft. Defaults to False.
    """
    if k <= 0:
        raise ValueError(f"Permeability must be positive, got k={k}")
    m = method.upper()
    if m not in _BETA_METHODS:
        raise ValueError(f"beta method must be one of {_BETA_METHODS}, got '{method}'")
    if m == 'FK':
        beta_ft = _FK_A * k ** (-_FK_N)
    elif m == 'JONES':
        beta_ft = _JONES_A * k ** (-_JONES_N)
    else:  # TCK
        if phi <= 0 or phi >= 1:
            raise ValueError(f"TCK requires 0 < phi < 1, got phi={phi}")
        beta_ft = _TCK_A / (k ** _TCK_NK * phi ** _TCK_NPHI)
    if metric:
        return beta_ft * M_TO_FT  # 1/ft * ft/m = 1/m
    return beta_ft


def gas_non_darcy_skin(qg: float, k: float, h_perf: float, rw: float,
                       mug: float, sg: float,
                       krg: float = 1.0, beta_method: str = 'FK',
                       phi: float = 0.0, *, metric: bool = False) -> dict:
    """ Returns rate-dependent (high-velocity-flow) skin for a gas well.

        Computes β via the selected correlation, the non-Darcy coefficient
        D (Jones 1987 SPE-16949; see also Odeh, Moreland & Schueler 1975
        JPT Dec 1975, pp.1501-1504), and S_hvf = D * qg.

        qg: Gas rate (MSCF/D | sm3/D).
        k: Absolute permeability (md).
        h_perf: Perforated interval thickness (ft | m).
        rw: Wellbore radius (ft | m).
        mug: Gas viscosity at reservoir conditions (cP). Obtain from gas_ug
             or GasPVT.viscosity().
        sg: Gas specific gravity relative to air.
        krg: Gas relative permeability at critical oil saturation. If < 1.0,
             β is evaluated at the damaged-zone permeability k' = k * krg,
             giving a more pessimistic S_hvf estimate. Defaults to 1.0
             (undamaged).
        beta_method: β correlation -- see gas_hvf_beta. Defaults to 'FK'.
        phi: Porosity fraction. Required for beta_method='TCK'.
        metric: If True, inputs in (sm3/D, m, m) and D returned in day/sm3;
                else (MSCF/D, ft, ft) and D in day/MSCF. Defaults to False.

        Returns dict:
          'beta':  Forchheimer coefficient (1/ft or 1/m)
          'D':     non-Darcy coefficient (day/MSCF or day/sm3)
          'S_hvf': rate-dependent skin (dimensionless)
    """
    if qg <= 0:
        raise ValueError(f"Gas rate qg must be positive, got {qg}")
    if k <= 0 or h_perf <= 0 or rw <= 0 or mug <= 0 or sg <= 0:
        raise ValueError("k, h_perf, rw, mug, sg must all be positive")
    if not (0 < krg <= 1.0):
        raise ValueError(f"krg must be in (0, 1.0], got {krg}")
    validate_pe_inputs(sg=sg)

    # Internally work in oilfield units: MSCF/D, ft, ft, md, cp
    if metric:
        qg_mscf = qg * (1.0 / MSCF_TO_SM3)  # sm3/D -> MSCF/D
        h_ft = h_perf * M_TO_FT
        rw_ft = rw * M_TO_FT
    else:
        qg_mscf = qg
        h_ft = h_perf
        rw_ft = rw

    k_eff = k * krg  # damaged-zone permeability for β
    beta_ft = gas_hvf_beta(k_eff, method=beta_method, phi=phi, metric=False)

    # D in day/MSCF uses absolute permeability k; only β sees the optional
    # damaged-zone k' = k*krg.
    D_mscf = _D_COATS_KATZ * beta_ft * sg * k / (mug * h_ft * rw_ft)
    S_hvf = D_mscf * qg_mscf

    if metric:
        beta_out = beta_ft * M_TO_FT  # 1/ft -> 1/m
        D_out = D_mscf / D_PER_SM3_TO_D_PER_MSCF  # day/MSCF -> day/sm3
    else:
        beta_out = beta_ft
        D_out = D_mscf

    return {'beta': beta_out, 'D': D_out, 'S_hvf': S_hvf}


def gas_partial_penetration_skin(htot: float, htop: float, hbot: float,
                                 rw: float, kh_kv: float = 10.0) -> float:
    """ Returns partial-penetration pseudoskin S_p using the analytical
        series solution of Streltsova-Adams, T.D. (1979) "Pressure Drawdown
        in a Well with Limited Flow Entry," SPE J. Nov 1979, pp.1469-1476
        (SPE-7486). Bessel K₀ evaluated via scipy.special.k0; the series is
        summed (vectorised) over n = 1..._SP_MAX_N, dropping terms where
        n·π·rD exceeds the K₀ underflow threshold (~700). A tail-block
        diagnostic (contribution of the last 5% of terms) warns when the
        series may not be fully converged.

        All thickness and radius inputs must use a consistent length unit
        (ft or m; only ratios enter the formula).

        htot: Total formation thickness (no-flow-to-no-flow).
        htop: Distance from formation top to top of perforated interval.
        hbot: Distance from formation top to bottom of perforated interval.
        rw: Wellbore radius.
        kh_kv: Horizontal-to-vertical permeability anisotropy ratio (k_h/k_v).
               Defaults to 10.0. Set to 0 to treat vertical communication as
               perfect: kh/kv = 0 implies kv -> infinity, so flow equalises
               vertically across the full interval and no partial-penetration
               penalty exists (returns S_p = 0).
    """
    from scipy.special import k0 as _k0
    if htot <= 0 or rw <= 0:
        raise ValueError("htot and rw must be positive")
    if not (0.0 <= htop < hbot <= htot):
        raise ValueError(
            f"Must satisfy 0 <= htop < hbot <= htot; got htop={htop}, hbot={hbot}, htot={htot}")
    if kh_kv < 0:
        raise ValueError(f"kh_kv must be >= 0, got {kh_kv}")
    if kh_kv == 0:
        return 0.0  # kh/kv = 0 => kv infinite (perfect vertical communication) => no penalty

    htD = htop / htot
    hbD = hbot / htot
    rD = math.sqrt(1.0 / kh_kv) * rw / htot

    # Vectorised series sum. Drop terms where n·π·rD exceeds the K_0 underflow
    # threshold -- those contributions are negligible anyway.
    n = np.arange(1, _SP_MAX_N + 1)
    x = n * math.pi * rD
    finite = x < 700.0
    n_f = n[finite]
    x_f = x[finite]
    diff = np.sin(n_f * math.pi * hbD) - np.sin(n_f * math.pi * htD)
    terms = diff * diff * _k0(x_f) / (n_f * n_f)
    total = float(terms.sum())

    # Convergence diagnostic: last 5% of terms should contribute negligibly
    tail_start = max(1, int(len(terms) * 0.95))
    tail = float(terms[tail_start:].sum())
    if total != 0 and abs(tail / total) > _SP_CONV_TOL:
        warnings.warn(
            f"gas_partial_penetration_skin: series may not be fully converged at "
            f"N={_SP_MAX_N} (tail/total={tail/total:.2e}). Result may be accurate "
            f"to only ~{abs(tail/total)*100:.1f}%.",
            stacklevel=2)

    return 2.0 / (math.pi ** 2 * (hbD - htD) ** 2) * total


class GasPVT:
    """ Gas PVT wrapper that stores composition and method choices, pre-computes critical properties.
        Exposes z(), viscosity(), density(), bg() methods delegating to gas_z, gas_ug, gas_den, gas_bg.

        sg: Gas SG relative to air. Defaults to 0.75
        co2: Molar fraction of CO2. Defaults to zero
        h2s: Molar fraction of H2S. Defaults to zero
        n2: Molar fraction of Nitrogen. Defaults to zero
        h2: Molar fraction of Hydrogen. Defaults to zero
        zmethod: Method for calculating Z-Factor. Defaults to 'DAK', or 'BNS' if h2 > 0
        cmethod: Method for calculating critical properties. Defaults to 'PMC'
        tc: Critical gas temperature (deg R | K). Defaults to 0 = compute from cmethod.
            For BNS, overrides only the hydrocarbon pseudo-component Tc (inert Tc stay at BNS internal constants).
            May be given without pc (and vice versa); the other comes from cmethod.
        pc: Critical gas pressure (psia | barsa). Defaults to 0 = compute from cmethod.
            For BNS, overrides only the hydrocarbon pseudo-component Pc (inert Pc stay at BNS internal constants).
            May be given without tc (and vice versa); the other comes from cmethod.
        metric: If True, methods accept/return Eclipse METRIC units (barsa, degC, kg/m3). Defaults to False

        BNS coupling: if either zmethod or cmethod is BNS, both are forced to BNS for
        thermodynamic consistency (a UserWarning is emitted if this overrules a
        user-chosen non-BNS method). h2 > 0 auto-selects BNS silently.
    """
    def __init__(self, sg=0.75, co2=0, h2s=0, n2=0, h2=0,
                 zmethod='DAK', cmethod='PMC', tc=0, pc=0, metric=False, he=0, ag=False):
        self.sg = sg
        self.co2 = co2
        self.h2s = h2s
        self.n2 = n2
        self.h2 = h2
        self.he = he
        self.ag = ag
        self.metric = metric
        # Convert user-supplied metric tc/pc to oilfield units for internal storage
        if metric:
            if tc > 0:
                tc = tc * 1.8  # K -> deg R
            if pc > 0:
                pc = pc * BAR_TO_PSI
        # Whether the user overrode tc or pc: the nodal VLP march honours an
        # override but otherwise computes its own (Sutton + Wichert-Aziz) values
        self._user_tc_pc = tc > 0 or pc > 0
        self.zmethod, self.cmethod = _resolve_methods(zmethod, cmethod, h2=h2, he=he)
        # self.tc/self.pc are the effective critical properties every method uses:
        # a user-supplied value where given (either or both), else cmethod output.
        # For SUT/PMC these are mixture pseudo-critical values; for BNS they are the
        # inert-free hydrocarbon pseudo-critical values.
        self.tc, self.pc = gas_tc_pc(sg, co2, h2s, n2, h2, self.cmethod.name, tc, pc, he=he, ag=ag)

    def _convert_inputs(self, p, degf):
        """Convert metric inputs to oilfield for internal calculations."""
        if self.metric:
            p = np.asarray(p) * BAR_TO_PSI if not isinstance(p, (int, float)) else p * BAR_TO_PSI
            degf = degc_to_degf(degf)
        return p, degf

    def z(self, p, degf):
        """ Returns Z-factor at pressure p (psia | barsa) and temperature degf (deg F | deg C) """
        p, degf = self._convert_inputs(p, degf)
        tc, pc = self.tc, self.pc
        return gas_z(p=p, sg=self.sg, degf=degf, zmethod=self.zmethod,
                     cmethod=self.cmethod, co2=self.co2, h2s=self.h2s,
                     n2=self.n2, h2=self.h2, he=self.he, ag=self.ag, tc=tc, pc=pc)

    def viscosity(self, p, degf):
        """ Returns gas viscosity (cP) at pressure p (psia | barsa) and temperature degf (deg F | deg C) """
        p, degf = self._convert_inputs(p, degf)
        tc, pc = self.tc, self.pc
        return gas_ug(p=p, sg=self.sg, degf=degf, zmethod=self.zmethod,
                      cmethod=self.cmethod, co2=self.co2, h2s=self.h2s,
                      n2=self.n2, h2=self.h2, he=self.he, ag=self.ag, tc=tc, pc=pc)

    def density(self, p, degf):
        """ Returns gas density (lb/cuft | kg/m3) at pressure p (psia | barsa) and temperature degf (deg F | deg C) """
        p, degf = self._convert_inputs(p, degf)
        tc, pc = self.tc, self.pc
        result = gas_den(p=p, sg=self.sg, degf=degf, zmethod=self.zmethod,
                         cmethod=self.cmethod, co2=self.co2, h2s=self.h2s,
                         n2=self.n2, h2=self.h2, he=self.he, ag=self.ag, tc=tc, pc=pc)
        if self.metric:
            return result * LBCUFT_TO_KGM3
        return result

    def bg(self, p, degf):
        """ Returns gas FVF Bg (rcf/scf | rm3/sm3) at pressure p (psia | barsa) and temperature degf (deg F | deg C) """
        p, degf = self._convert_inputs(p, degf)
        tc, pc = self.tc, self.pc
        return gas_bg(p=p, sg=self.sg, degf=degf, zmethod=self.zmethod,
                      cmethod=self.cmethod, co2=self.co2, h2s=self.h2s,
                      n2=self.n2, h2=self.h2, he=self.he, ag=self.ag, tc=tc, pc=pc)

    def non_darcy_skin(self, qg, p, degf, k, h_perf, rw,
                       krg=1.0, beta_method='FK', phi=0.0):
        """ Rate-dependent (HVF) skin for this gas. μ_g is computed internally
            from stored PVT state at (p, degf). See gas_non_darcy_skin().

            qg: Gas rate (MSCF/D | sm3/D)
            p: Reservoir pressure (psia | barsa)
            degf: Reservoir temperature (deg F | deg C)
            k, h_perf, rw: Permeability (md), perforated thickness (ft | m),
                           wellbore radius (ft | m).
            krg, beta_method, phi: see gas_non_darcy_skin().

            Returns dict with 'beta', 'D', 'S_hvf'.
        """
        mug = self.viscosity(p, degf)
        return gas_non_darcy_skin(qg=qg, k=k, h_perf=h_perf, rw=rw, mug=mug,
                                  sg=self.sg, krg=krg, beta_method=beta_method,
                                  phi=phi, metric=self.metric)

    def partial_penetration_skin(self, htot, htop, hbot, rw, kh_kv=10.0):
        """ Partial-penetration skin (Streltsova-Adams 1979). No PVT state is
            used; delegated for API consistency. See
            gas_partial_penetration_skin().
        """
        return gas_partial_penetration_skin(htot=htot, htop=htop, hbot=hbot,
                                            rw=rw, kh_kv=kh_kv)


def gas_water_content(p: float, degf: float, salinity: float = 0, metric: bool = False) -> float:
    """ Returns saturated volume of water vapor in natural gas (stb/mmscf | sm3/sm3 if metric)
        From 'PVT and Phase Behaviour Of Petroleum Reservoir Fluids' by Ali Danesh
        degf: Water Temperature (deg F | deg C)
        p: Water pressure (psia | barsa)
        salinity: Water salinity (wt% NaCl). Defaults to 0 (freshwater)
        metric: If True, input/output in Eclipse METRIC units (barsa, degC, sm3/sm3). Defaults to False (FIELD)
    """
    if metric:
        p = p * BAR_TO_PSI
        degf = degc_to_degf(degf)
    validate_pe_inputs(p=p, degf=degf)
    t = degf
    content = (
        (
            _DANESH_WC[0]
            * (
                np.exp(
                    _DANESH_WC[1]
                    + (_DANESH_WC[2] / (t + degF2R))
                    + (_DANESH_WC[3] * np.log(t + degF2R))
                    + (_DANESH_WC[4] * ((t + degF2R) * (t + degF2R)))
                )
            )
            / (p)
            + (np.power(10, ((_DANESH_WC[5] / (t + degF2R)) + _DANESH_WC[6])))
        )
        * (1 - (_DANESH_WC[7] * salinity) - (_DANESH_WC[8] * (salinity * salinity)))
        / _DANESH_WC[9]
        / _DANESH_WC[10]
    )
    if metric:
        return content * STB_PER_MMSCF_TO_SM3_PER_SM3  # stb/MMscf -> sm3/sm3
    return content
