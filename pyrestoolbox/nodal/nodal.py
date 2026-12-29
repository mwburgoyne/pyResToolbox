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

Nodal analysis: VLP, IPR, and operating point calculations.

Classes
-------
WellSegment         Single wellbore segment with uniform geometry and deviation
Completion          Wellbore completion (legacy or multi-segment) for VLP calculations
Reservoir           Reservoir description for IPR calculations
NodalResult         Dict subclass returned by outflow_curve, ipr_curve, operating_point

Functions
---------
fbhp                Flowing bottom hole pressure via VLP correlation (HB, WG, GRAY, BB)
outflow_curve       VLP outflow curve (BHP vs rate)
ipr_curve           IPR inflow curve (rate vs Pwf)
operating_point     VLP/IPR intersection via bisection
"""

__all__ = [
    'WellSegment', 'Completion', 'Reservoir', 'NodalResult',
    'fbhp', 'fthp', 'outflow_curve', 'ipr_curve', 'operating_point',
]

import contextvars
import math
import warnings
from contextlib import contextmanager
from dataclasses import dataclass
from typing import Optional

import numpy as np

from pyrestoolbox.classes import vlp_method, class_dic
from pyrestoolbox.validate import validate_methods, validate_choice
from pyrestoolbox.shared_fns import bisect_solve, validate_pe_inputs
from pyrestoolbox.constants import (BAR_TO_PSI, PSI_TO_BAR, degc_to_degf, degf_to_degc,
                                    M_TO_FT, FT_TO_M, MM_TO_IN, IN_TO_MM,
                                    SM3_PER_SM3_TO_SCF_PER_STB, SCF_PER_STB_TO_SM3_PER_SM3,
                                    SM3_PER_SM3_TO_STB_PER_MSCF, STB_PER_MSCF_TO_SM3_PER_SM3,
                                    SM3_PER_SM3_TO_STB_PER_MMSCF, STB_PER_MMSCF_TO_SM3_PER_SM3,
                                    M3_TO_BBL, BBL_TO_M3, MSCF_TO_SM3, SM3_TO_MSCF,
                                    MMSCF_TO_SM3, SM3_TO_MMSCF,
                                    D_PER_SM3_TO_D_PER_MSCF, D_PER_MSCF_TO_D_PER_SM3,
                                    STB_TO_SM3, SM3_TO_STB)
import pyrestoolbox.gas as gas
from pyrestoolbox.gas.gas import _rust_cmethod, _lge_viscosity
import pyrestoolbox.oil as oil
from pyrestoolbox.brine.viscosity_route import brine_viscosity as _brine_viscosity
from pyrestoolbox._accelerator import RUST_AVAILABLE as _RUST_AVAILABLE, rust_accelerated
from pyrestoolbox.nodal._crossings import crossings as _crossings
from pyrestoolbox.oil._density import _cofb_mccain
from pyrestoolbox.oil._correlations import undersat_visc_slope
if _RUST_AVAILABLE:
    from pyrestoolbox import _native as _rust


# Unit conversion constants used in VLP inner loops
_CP_TO_LBFTS = 6.7197e-4          # cP -> lb/(ft*s)
_LB_TO_KG = 0.453592              # lb -> kg
_DYNCM_PER_LBM_S2 = 453.592       # dyne/cm per lbm/s^2 (1 lbm/s^2 = 453.592 dyne/cm)
_R_GAS = 10.732                   # Gas constant, psia*ft3/(lb-mol*degR)


class NodalResult(dict):
    """Dict subclass returned by outflow_curve, ipr_curve, and operating_point.

    Supports both dict-style access (result['rate']) and attribute-style
    access (result.rate). Fully backward compatible with existing code
    that treats results as plain dicts.
    """
    def __getattr__(self, key):
        try:
            return self[key]
        except KeyError:
            raise AttributeError(f"NodalResult has no attribute '{key}'")

    __setattr__ = dict.__setitem__
    __delattr__ = dict.__delitem__


# ============================================================================
#  Constants
# ============================================================================

_G_FT = 32.174          # ft/s^2
_GC = 32.174            # lbm*ft/(lbf*s^2)
_G_SI = 9.80665         # m/s^2
_P_ATM_PA = 101325.0    # Pa
_PSI_TO_PA = 6894.757
_FT_TO_M = 0.3048
_IN_TO_M = 0.0254
_LBFT3_TO_KGM3 = 16.01846
_CP_TO_PAS = 0.001
_DYNECM_TO_NM = 0.001   # dyne/cm -> N/m
_SCF_STB_TO_M3M3 = 0.178108
_LN10 = math.log(10.0)
_MW_AIR = 28.97


# ============================================================================
#  Standard Fluid & Unit Constants
# ============================================================================

_RHO_AIR_STC = 0.0765           # Air density at standard conditions (lb/scf)
_RHO_FW = 62.4                  # Freshwater density (lb/ft³)
_FT3_PER_BBL = 5.615            # ft³ per barrel
_SEC_PER_DAY = 86400.0          # seconds per day
_IN2_PER_FT2 = 144.0            # in² per ft²
_FW_GRAD = 0.433                # Freshwater pressure gradient (psi/ft)

# ============================================================================
#  IFT Correlation Constants
# ============================================================================

# Baker & Swerdloff (1956) dead oil IFT
_BS_TEMP_A = 1.11591            # Temperature coefficient (intercept)
_BS_TEMP_B = -0.00305           # Temperature coefficient (slope, per degC)
_BS_API_A = 38.085              # API coefficient (intercept)
_BS_API_B = -0.259              # API coefficient (slope, per API)

# Gas-oil IFT, iftmethod='DENS': sigma = sigma_dead ((rho_o - rho_g) / rho_dead)^3.85, the
# Macleod-Sugden density-difference law anchored on the dead-oil tension and density at the
# same temperature. The exponent is fitted to measured methane-n-pentane, methane-n-decane
# and CO2-n-decane tensions (docs/correlation_fits.rst).
_IFT_DENS_EXP = 3.85
# Condensate in gas wells: solution GOR limit for its density. Standing's Rs passes the
# range of McCain's density correlation at high pressure, where it diverges; at this limit
# the tension is already below the 1 dyne/cm floor.
_IFT_RS_MAX = 3000.0
# iftmethod='AM': Abdul-Majeed & Abu Al-Soof (2000), ratio to dead-oil IFT from Rs alone
_FR_GOR_THRESH = 50.0           # GOR threshold (m³/m³) between low/high regimes
_FR_LOW_A = 0.02549             # Low-GOR regime coefficient
_FR_LOW_B = 1.0157              # Low-GOR regime exponent
_FR_HIGH_A = 32.0436            # High-GOR regime coefficient
_FR_HIGH_B = -1.1367            # High-GOR regime exponent

# Jennings & Newman (1971) gas-water IFT
_JN_74_A = 75.0                 # 74°F coefficient (intercept)
_JN_74_B = -1.108               # 74°F coefficient (pressure slope)
_JN_74_C = 0.349                # 74°F coefficient (pressure exponent)
_JN_280_A = 53.0                # 280°F coefficient (intercept)
_JN_280_B = -0.1048             # 280°F coefficient (pressure slope)
_JN_280_C = 0.637               # 280°F coefficient (pressure exponent)
_JN_T_LO = 74.0                 # Lower reference temperature (°F)
_JN_T_HI = 280.0                # Upper reference temperature (°F)

# Default IFT values (dyne/cm)
_IFT_OW_DEFAULT = 26.0          # Oil-water IFT default
_IFT_NOPHASE_DEFAULT = 20.0     # Default IFT when no phases flow

# ============================================================================
#  Serghides (1984) Friction Factor — Colebrook-White Constants
# ============================================================================

_CW_ROUGH = 3.7                 # Roughness denominator
_CW_RE = 12.0                   # Reynolds number term (laminar iteration)
_CW_TRANS = 2.51                # Transition term coefficient
# Below this Reynolds number friction is Churchill (1977), Chem. Eng. 84(24) 91-92,
# which is continuous through laminar, transition and turbulent flow (the former
# 16/Re -> Colebrook switch at Re 2100 stepped Fanning f up 60% at eps/d 1e-4).
# Serghides is kept above it so turbulent values are unchanged.
_CHURCHILL_RE_MAX = 4000.0
_CH_LAM = 8.0                   # Laminar term (8/Re)^12
_CH_A_K = 2.457                 # A = [2.457 ln(1/((7/Re)^0.9 + 0.27 eps/d))]^16
_CH_A_RE = 7.0
_CH_A_ROUGH = 0.27
_CH_B_RE = 37530.0              # B = (37530/Re)^16

# ============================================================================
#  HB (Hagedorn-Brown 1965) Holdup Constants
# ============================================================================

# Dimensionless group coefficients (also used in BB Payne correction)
_DG_VEL = 1.938                 # Velocity number coefficient
_DG_DIAM = 120.872              # Pipe diameter number coefficient
_DG_VISC = 0.15726              # Viscosity number coefficient

# Hagedorn and Brown (1965) holdup charts: custom fits by the author (M. Burgoyne, December
# 2026), not taken from any published fit, to a digitisation of the paper's
# Figs 12, 13 and 9 (300 dpi scan, 450-700 points per curve, reading uncertainty about
# +-0.007 log10 CNL, +-0.005-0.01 H_L/psi, +-0.005 psi).
# Every fit is a sum of sigmoids, which rises everywhere and levels off by itself past the
# chart ends: no clamps or joins, so Newton-type solvers built on the gradient see no kinks.
# Fig. 12: log10 CNL is a Gompertz curve, slow to level off at the top, plus a reversed one,
# which levels off sharply: with x = log10 N_L + 3,
# A0 + A1 exp(-exp(-K1 (x - M1))) + A2 [1 - exp(-exp(K2 (x - M2)))]
# on the chart's N_L 0.00192-0.478 (max error 0.0064, mean 0.0011 log10; the columns at
# the chart's five plotted circles, where the trace follows the circle, are left out).
# Far below the chart CNL goes to 0.00172 (0.00194 at the chart start), far above it to
# 0.0120 (0.0114 at the chart end).
_CNL_A0 = -2.7639
_CNL_A1 = 0.2076
_CNL_K1 = 3.8502
_CNL_M1 = 1.8498
_CNL_A2 = 0.6367
_CNL_K2 = 1.5645
_CNL_M2 = 1.8471
_HB_EXP_MAX = 700.0             # keeps exp() finite; the sigmoid is flat long before
# Fig. 13: H_L/psi is a weighted sum of three logistic curves in x = log10 X1 + 6,
# sum_i W_i / (1 + exp(-K_i (x - M_i))), on the chart's X1 2.45e-6 to 4.82e-3 (max error
# 0.0052, mean 0.0014). The weights are positive and sum to 1, so it goes to 0 with the
# liquid rate and to 1 as the gas rate goes to zero, the paper's own limits.
_YL_W1 = 0.2139
_YL_K1 = 3.0118
_YL_M1 = 0.7522
_YL_W2 = 0.6696
_YL_K2 = 3.4328
_YL_M2 = 2.6813
_YL_W3 = 1.0 - _YL_W1 - _YL_W2
_YL_K3 = 5.4169
_YL_M3 = 1.9159
# Fig. 9: psi(X2) with X2 = N_gv N_L^0.38 / N_D^2.14, a sum of three Gompertz curves
# shifted to psi(0) = 1: psi = 1 + sum_i A_i [exp(-B_i exp(-C_i X2)) - exp(-B_i)].
# Mean error 0.001 and at most 0.006 on the traced curve clear of the plotted points.
# Monotone and bounded: 1.865 as X2 -> infinity.
_PSI_A1 = 0.4547
_PSI_B1 = 17.857
_PSI_C1 = 119.53
_PSI_A2 = 0.1316
_PSI_B2 = 5952.756
_PSI_C2 = 321.72
_PSI_A3 = 0.2793
_PSI_B3 = 7.51
_PSI_C3 = 43.55
# hbcharts='POLY': the quartic fits of 3.10.3 and earlier, held at their chart limits
_HBP_CNL = (-2.69851, 0.1584095, -0.5509976, 0.5478492, -0.1219458)
_HBP_YL = (-0.10306578, 0.617774, -0.632946, 0.29598, -0.0401)
_HBP_PSI = (0.9116257, -4.821756, 1232.25, -22253.58, 116174.3)
_HBP_NL = (0.002, 0.4)
_HBP_LF1_MAX = 3.6722855         # log10(f1) + 6 at the maximum of the H_L/psi fit
_HBP_F2 = (0.012, 0.09)
# Options of the marches, one bit each (_method_bits); 0 is every default. Must match
# src/vlp/constants.rs.
_OPT_HB_POLY, _OPT_IFT_AM, _OPT_UUS_PF = 1, 2, 4

# f1 exponents
_F1_VG_EXP = 0.575              # Gas velocity number exponent
_F1_P_ATM = 14.7                # Atmospheric pressure reference (psia)

# f2 exponents
_F2_VISC_EXP = 0.38             # Viscosity number exponent
_F2_DIAM_EXP = 2.14             # Diameter number exponent

# Orkiszewski (1967) bubble flow
_ORK_VS = 0.8                   # Bubble slip velocity (ft/s)
_ORK_LB_A = 1.071               # Bubble flow boundary coefficient
_ORK_LB_B = -0.2218             # Bubble flow boundary velocity coefficient
_ORK_LB_MIN = 0.13              # Minimum bubble flow boundary
# Neither paper defines a transition, so holdup jumps at L_B (0.24 to 0.57 seen). The
# bubble and HB gradients are blended across v_sg/v_m in L_B (1 -/+ _HB_BUBBLE_BAND) with
# the C1 smoothstep 3w^2 - 2w^3: a numerical choice, not part of either published method.
_HB_BUBBLE_BAND = 0.1

# HB Reynolds/friction dimensional constants
# Hagedorn and Brown (1965), JPT 17(4): two-phase Reynolds number
# NRe = 2.2e-2 * w / (D * muL^HL * muG^(1-HL)) with w in lbm/day.
# Mass flow here is in lbm/s, so the constant is 2.2e-2 * 86400 = 1900.8
_HB_RE_K = 1900.8               # Reynolds number dimensional constant (lbm/s basis)
_HB_FRIC_K = 7.413e10           # Friction gradient dimensional constant

# ============================================================================
#  BB (Beggs & Brill 1973) Constants
# ============================================================================

# Flow pattern boundaries (L1-L4): coefficient, exponent
_BB_L1_A, _BB_L1_B = 316.0, 0.302
_BB_L2_A, _BB_L2_B = 0.0009252, -2.4684
_BB_L3_A, _BB_L3_B = 0.10, -1.4516
_BB_L4_A, _BB_L4_B = 0.5, -6.738

# Horizontal holdup (a, b, c per regime)
_BB_HL_SEG = (0.98, 0.4846, 0.0868)
_BB_HL_INT = (0.845, 0.5351, 0.0173)
_BB_HL_DIS = (1.065, 0.5824, 0.0609)

# Inclination correction (e, f, g, h per regime)
_BB_IC_SEG = (0.011, -3.7680, 3.5390, -1.6140)
_BB_IC_INT = (2.960, 0.3050, -0.4473, 0.0978)
# Downhill, all patterns (Beggs & Brill 1973 Table 1, Eq. 25); used for injection
_BB_IC_DOWN = (4.70, -0.3692, 0.1244, -0.5056)

# Uphill holdup factor credited to Payne et al. (1979) by secondary sources (e.g.
# Brill & Mukherjee 1999); it does not appear in the 1979 paper itself. Not
# applied downhill (injection), where Beggs-Brill's own downhill fit is used.
_BB_PAYNE = 0.924

# Friction ratio S-factor polynomial
_BB_SF_C0 = -0.0523
_BB_SF_C1 = 3.182
_BB_SF_C2 = -0.8725
_BB_SF_C3 = 0.01853

# Friction S-factor clamp bounds
_BB_SF_LO = -5.0
_BB_SF_HI = 5.0

# ============================================================================
#  Gray (1974) Holdup & Roughness Constants
#  Gray, H.E. (1974), "Vertical Flow Correlation in Gas Wells", User's Manual
#  for API 14B Subsurface Controlled Safety Valve Sizing Computer Program.
#  Gas void fraction: fg = (1 - exp(A)) / (R + 1) with R = vsl/vsg,
#  A = -2.314 * (NV * (1 + 205/ND))^B,
#  B = 0.0814 * (1 - 0.0554 * ln(1 + 730*R/(R+1)))
# ============================================================================

_GRAY_A_COEF = 2.314            # Holdup exponent leading coefficient
_GRAY_B1 = 0.0814               # Exponent B coefficient
_GRAY_B2 = 0.0554               # Exponent B log coefficient
_GRAY_B3 = 730.0                # Exponent B log argument coefficient
_GRAY_ND_COEF = 205.0           # Diameter number coefficient in A

_GRAY_ROUGH_K = 28.5            # Effective roughness coefficient
_GRAY_R_THRESH = 0.007          # R threshold for roughness interpolation
_GRAY_SP_LIQ_FRAC = 1e-6        # v_sg/v_m below this is single-phase liquid (dry roughness)
# Below this no-slip liquid fraction the two-phase gradient is blended
# linearly toward the method's own zero-liquid gradient (weight lambda/_LOW_LIQ_LAMBDA).
# WG drift-flux and Gray holdup tend to finite values as liquid vanishes and
# Beggs-Brill's friction parameter y = lambda/HL^2 grows without bound, so
# without the blend a trace of liquid moved dry-gas BHP by up to 16%.
_LOW_LIQ_LAMBDA = 1e-3
# Adaptive march (_march_section, Bogacki-Shampine 3(2)): a step is accepted when the
# larger of its two error estimates is within _STEP_ATOL + _STEP_RTOL |p| psi. Steps are capped
# at _STEP_MAX_FT and floored at _STEP_MIN_FT (a floor step is accepted regardless).
# On 560 test wells rtol 1e-5 / 500 ft held BHP within 0.7 psi of converged marches
# at 0.74x the gradient evaluations of the former fixed 100-step midpoint march.
_STEP_RTOL = 1e-5
_STEP_ATOL = 1e-3
_STEP_MAX_FT = 500.0
_STEP_MIN_FT = 0.1
# Step-size update h *= clip(_STEP_SAFETY * err^(-1/3), _STEP_FAC_MIN, _STEP_FAC_MAX),
# the growth limited to 1 straight after a rejection (Hairer, Norsett & Wanner 1993,
# Solving ODEs I, sec. II.4, Eq. 4.13).
_STEP_SAFETY = 0.9
_STEP_FAC_MIN = 0.2
_STEP_FAC_MAX = 10.0
# Bogacki and Shampine (1989), Appl. Math. Lett. 2(4) 321: stage nodes, third-order
# weights, and the difference between third- and embedded second-order solutions
# (last entry multiplies the first-same-as-last stage at the step end).
_BS_C = (0.5, 0.75)
_BS_B = (2.0 / 9.0, 1.0 / 3.0, 4.0 / 9.0)
_BS_E = (-5.0 / 72.0, 1.0 / 12.0, 1.0 / 9.0, -1.0 / 8.0)
# Second estimate: h |k1 - 2 k2 + k4| / 12, the second difference of the gradient at the
# start, middle and end of the step. Where the gradient is quadratic in depth it equals
# the first. A sharp change between the 1/2 and 3/4 stages enters the first with a weight
# of only 1/9 - 1/8 = -1/72, which the smooth part can cancel; it enters this one with 1/12.
_STEP_E2 = 1.0 / 12.0
# Floor on the kinetic-energy denominator 1 - Ek (Gray, Beggs-Brill acceleration)
_EK_DENOM_MIN = 0.1
# Ek >= 1 is critical (sonic) flow: the acceleration factor 1/(1 - Ek) of Beggs & Brill
# (1973) is singular there and past it the floor above only keeps the march finite.
# An accepted step whose start or end has Ek >= _EK_CRITICAL raises for injection (the
# outlet lies past the choke point, so no BHP exists at this THP and rate) and flags a
# producer (THP below the critical exit pressure; fbhp warns, the BHP is approximate).
_EK_CRITICAL = 1.0
_DIVERGED_MSG = ("VLP march diverged: pressure fell below atmospheric - the "
                 "specified rates are not physically sustainable for this geometry")
_CRITICAL_INJ_MSG = ("VLP march reached critical (sonic) flow, Ek >= 1: the injection "
                     "rate exceeds what the tubing can pass at this THP; raise THP or "
                     "reduce the rate")
_CRITICAL_PROD_MSG = ("VLP march reached critical (sonic) flow, Ek >= 1, usually at the "
                      "wellhead: THP is below the critical exit pressure for this rate, "
                      "so the BHP is approximate (the acceleration term is capped there)")
# Flow-regime codes reported per march step (return_profile): Beggs-Brill patterns
# 0-3 (_BB_SEGREGATED .. _BB_TRANSITION), Hagedorn-Brown 4 (Orkiszewski bubble
# flow) or 5 (Hagedorn-Brown holdup); -1 where the method has no regime map.
_REGIME_NONE = -1
_REGIME_HB_BUBBLE = 4
_REGIME_HB = 5
_REGIME_NAMES = {0: 'segregated', 1: 'intermittent', 2: 'distributed', 3: 'transition',
                 4: 'bubble', 5: 'hagedorn-brown', -1: ''}
_GRAY_ROUGH_FLOOR = 2.77e-5     # Minimum effective roughness (ft)
# Upper bound on wet-film relative roughness ke/d. Duns and Ros (1963) bound the
# film roughness ratio at 0.5; uncapped, ke0 grows as 1/vm^2 at low velocity and
# drives the Colebrook argument through eps/d = 3.7, where Serghides is singular.
_GRAY_EPS_D_MAX = 0.5
# Duns and Ros (1963) friction for large relative roughness, Moody
# f = 4 [1/(4 log10(0.27 eps/d))^2 + 0.067 (eps/d)^1.73], independent of Re; used
# above eps/d 0.05, where Colebrook-type fits leave their data range.
_DR_EPS_D_MIN = 0.05
_DR_LOG_K = 0.27
_DR_ROUGH_K = 0.067
_DR_ROUGH_EXP = 1.73

# ============================================================================
#  WG (Woldesemayat-Ghajar 2007) Drift-Flux Constants
# ============================================================================

_WG_DRIFT_K = 2.9               # Zuber-Findlay drift velocity coefficient
_WG_INCL_K = 1.22               # Inclination correction coefficient

# WG Chisholm C values (Lockhart-Martinelli)
_WG_CHIS_TT = 20.0              # Turbulent-turbulent
_WG_CHIS_LT = 12.0              # Laminar-turbulent
_WG_CHIS_TL = 10.0              # Turbulent-laminar
_WG_CHIS_LL = 5.0               # Laminar-laminar

# ============================================================================
#  Vogel / Darcy IPR Constants
# ============================================================================

_DARCY_K = 0.00708              # Darcy radial flow constant
_DIETZ_CORR = 0.75              # Dietz shape factor correction
_VOGEL_AOF_DENOM = 1.8          # Vogel AOF denominator
_VOGEL_LIN = 0.2                # Vogel linear coefficient
_VOGEL_QUAD = 0.8               # Vogel quadratic coefficient
_WATER_IPR_MODELS = ('wiggins', 'fixed')
# Wiggins (1994) generalized water IPR for three-phase flow, SPE Res Eng 9(3) 181,
# Eq. 2: q_w/q_w,max = 1 - 0.72 (pwf/pr) - 0.28 (pwf/pr)^2. Its slope at pwf = pr is
# 0.72 + 2(0.28) = 1.28, so joined to a linear water PI above Pb, q_w,max = J_w Pb/1.28
# (the construction that gives Vogel's 1.8).
_WIGGINS_W_AOF_DENOM = 1.28
_WIGGINS_W_LIN = 0.72
_WIGGINS_W_QUAD = 0.28


def _log10(x):
    if isinstance(x, complex) or x <= 0:
        return -30.0
    return math.log(x) / _LN10


def _clamp(val, lo, hi):
    if isinstance(val, complex):
        val = abs(val)
    return max(lo, min(hi, val))


def _validate_oil_correlation_range(well_type, f, degf_max):
    """Raise if the oil marches would run outside a correlation's valid range.

    The marches take Rs from Velarde at every segment, but its range test
    depends only on api, sg_sp, Pb and temperature - none of which vary down
    the string except temperature - so the hot end is checked once here rather
    than per segment. This also covers the Rust marches, which cannot raise
    from inside the segment loop and would return NaN instead.
    """
    if well_type != 'oil' or degf_max is None:
        return
    if f.pb > 0 and f.rsb > 0:
        oil.check_velarde_range(f.api, degf_max, f.sgsp, f.pb, context='nodal VLP')


def _validate_rates(qg_mmscfd=0.0, qt_stbpd=0.0, qw_bwpd=0.0):
    """Raise ValueError for negative flow rates at public entry points."""
    if qg_mmscfd < 0:
        raise ValueError(f"Gas rate qg_mscfd must be non-negative, got {qg_mmscfd * 1000.0} Mscf/d")
    if qt_stbpd < 0:
        raise ValueError(f"Liquid rate qt_stbpd must be non-negative, got {qt_stbpd}")
    if qw_bwpd < 0:
        raise ValueError(f"Water rate qw_bwpd must be non-negative, got {qw_bwpd}")


def _gas_rate_mscfd(qg_mscfd, qg_mmscfd, metric):
    """Public gas rate in Mscf/d (sm3/d if metric), honouring the deprecated alias.

    Gas rates are Mscf/d throughout the library since 3.8.0 (Eclipse FIELD
    units, and what ipr_curve, gas_rate_* and the VFP tables already used).
    qg_mmscfd was MMscf/d in oilfield and already sm3/d under metric.
    """
    if qg_mmscfd is None:
        return qg_mscfd
    if qg_mscfd:
        raise ValueError("Pass qg_mscfd or the deprecated qg_mmscfd, not both")
    warnings.warn(
        "qg_mmscfd is deprecated and will be removed; pass qg_mscfd in Mscf/d "
        "(sm3/d if metric=True), e.g. qg_mscfd=5000 for 5 MMscf/d.",
        DeprecationWarning, stacklevel=3)
    return qg_mmscfd if metric else qg_mmscfd * 1000.0


@dataclass
class _FlowInputs:
    """Flow conditions in oilfield units, with any PVT object already resolved."""
    thp: float = 0.0
    pr: float = 0.0
    qg_mscfd: float = 0.0        # public gas rate (Mscf/d, or sm3/d before conversion)
    qg_mmscfd: float = 0.0       # internal march unit, set by _prepare_flow_inputs
    qt_stbpd: float = 0.0
    cgr: float = 0.0
    qw_bwpd: float = 0.0
    gor: float = 0.0
    pb: float = 0.0
    rsb: float = 0.0
    api: float = 45.0
    sgsp: float = 0.65
    gsg: float = 0.65
    vis_frac: float = 1.0
    rsb_frac: float = 1.0
    # Gas Z/viscosity spec from GasPVT (_gas_pvt_zspec); None -> Hall-Yarborough
    # on Sutton pseudo-criticals of gsg with Lee-Gonzalez-Eakin viscosity
    zspec: Optional[tuple] = None


def _gas_pvt_zspec(gas_pvt):
    """Z-factor and viscosity specification for the VLP march from a GasPVT.

    Returns (zmethod, cmethod, sg, [co2, h2s, n2, h2, he], tc, pc) with the
    object's resolved methods and effective critical properties, so the march
    evaluates Z and viscosity exactly as gas_pvt.z() and gas_pvt.viscosity()
    do (Python via gas_z/gas_ug, Rust via the same GasState as gas_dmp). PMC
    travels as 'SUT' with its already-resolved tc/pc, which gas_z treats as a
    mixture override, as the Rust batch paths do.
    """
    return (gas_pvt.zmethod.name, _rust_cmethod(gas_pvt.cmethod), float(gas_pvt.sg),
            [float(gas_pvt.co2), float(gas_pvt.h2s), float(gas_pvt.n2),
             float(gas_pvt.h2), float(getattr(gas_pvt, 'he', 0))],
            float(gas_pvt.tc), float(gas_pvt.pc))


def _method_bits(iftmethod, hbcharts, uusmethod, oil_pvt=None):
    """The marches' options argument from the three method choices; uusmethod None is
    that of oil_pvt, or 'STAN' without one."""
    if uusmethod is None:
        uusmethod = 'STAN' if oil_pvt is None else oil_pvt.uusmethod
    ift, charts, uus = validate_methods(["iftmethod", "hbcharts", "uusmethod"],
                                        [iftmethod, hbcharts, uusmethod])
    return (_OPT_HB_POLY * charts.value + _OPT_IFT_AM * ift.value + _OPT_UUS_PF * uus.value)


def _prepare_flow_inputs(well_type, metric, gas_pvt=None, oil_pvt=None,
                         degf_max=None, **kwargs):
    """Convert METRIC flow inputs to oilfield units and fold in GasPVT/OilPVT.

    fbhp, outflow_curve and operating_point each used to carry their own copy of
    this, which is how vis_frac/rsb_frac ended up honoured in fbhp alone. One
    copy means a new conversion or PVT attribute reaches all three.
    """
    f = _FlowInputs(**kwargs)
    # Public gas rates are Mscf/d (sm3/d if metric, converted below); the marches work in MMscf/d
    f.qg_mmscfd = f.qg_mscfd / 1000.0

    if metric:
        f.thp = f.thp * BAR_TO_PSI
        if f.pr > 0:
            f.pr = f.pr * BAR_TO_PSI
        if well_type == 'gas':
            f.qg_mmscfd = f.qg_mscfd * SM3_TO_MMSCF           # sm3/d -> MMscf/d
            if f.cgr > 0:
                f.cgr = f.cgr * SM3_PER_SM3_TO_STB_PER_MMSCF  # sm3/sm3 -> STB/MMscf
            if f.qw_bwpd > 0:
                f.qw_bwpd = f.qw_bwpd * SM3_TO_STB            # sm3/d -> STB/d
        else:
            if f.qt_stbpd > 0:
                f.qt_stbpd = f.qt_stbpd * SM3_TO_STB          # sm3/d -> STB/d
            if f.gor > 0:
                f.gor = f.gor * SM3_PER_SM3_TO_SCF_PER_STB    # sm3/sm3 -> scf/STB
            if f.pb > 0:
                f.pb = f.pb * BAR_TO_PSI
            if f.rsb > 0:
                f.rsb = f.rsb * SM3_PER_SM3_TO_SCF_PER_STB

    # Take gas SG from GasPVT when the caller left gsg at its default
    if gas_pvt is not None and well_type == 'gas':
        if f.gsg == 0.65:
            f.gsg = gas_pvt.sg
        f.zspec = _gas_pvt_zspec(gas_pvt)

    # OilPVT already holds oilfield units
    if oil_pvt is not None and well_type == 'oil':
        f.api = oil_pvt.api
        f.sgsp = oil_pvt.sg_sp
        f.pb = oil_pvt.pb
        f.rsb = oil_pvt.rsb
        f.vis_frac = oil_pvt.vis_frac
        f.rsb_frac = oil_pvt.rsb_frac
        if oil_pvt.sg_g > 0:
            f.gsg = oil_pvt.sg_g

    _validate_oil_correlation_range(well_type, f, degf_max)

    return f


# ============================================================================
#  Data Classes: WellSegment, Completion and Reservoir
# ============================================================================

class WellSegment:
    """Single wellbore segment with uniform geometry and deviation.

        md: Measured depth of this segment (ft | m)
        id: Internal diameter (inches | mm)
        deviation: Deviation from vertical (degrees). 0=vertical, 90=horizontal. Defaults to 0
        roughness: Pipe roughness (inches | mm). Defaults to 0.0006 in (0.01524 mm)
        metric: If True, inputs in metric units (m, mm). Default False (ft, inches).
    """
    def __init__(self, md, id, deviation=0, roughness=None, metric=False):
        if roughness is None:
            roughness = 0.01524 if metric else 0.0006  # 0.0006 in = 0.01524 mm
        _md_in, _id_in, _rough_in = md, id, roughness
        _unit_len = 'm' if metric else 'ft'
        _unit_dia = 'mm' if metric else 'in'
        if metric:
            md = md * M_TO_FT
            id = id * MM_TO_IN
            roughness = roughness * MM_TO_IN
        if md <= 0:
            raise ValueError(f"Measured depth md must be positive, got {_md_in} {_unit_len}")
        if id <= 0:
            raise ValueError(f"Internal diameter id must be positive, got {_id_in} {_unit_dia}")
        if roughness < 0:
            raise ValueError(f"Roughness must be non-negative, got {_rough_in} {_unit_dia}")
        if not (0 <= deviation <= 90):
            raise ValueError(f"Deviation must be between 0 and 90 degrees, got {deviation}")
        self.md = md  # stored in ft
        self.id = id  # stored in inches
        self.deviation = deviation
        self.roughness = roughness  # stored in inches

    @property
    def tvd(self):
        """True vertical depth contribution of this segment (ft)."""
        return self.md * math.cos(math.radians(self.deviation))

    @property
    def theta(self):
        """Angle from horizontal (radians) for multiphase correlations."""
        return math.pi / 2.0 - math.radians(self.deviation)


class Completion:
    """ Wellbore completion description for VLP calculations.

        Can be constructed in two ways:

        Legacy mode (positional):
            tid: Tubing ID (inches | mm)
            length: Tubing length (ft | m) - from wellhead to tubing shoe
            tht: Tubing head (wellhead) temperature (degF | degC)
            bht: Bottom hole temperature (degF | degC)
            rough: Tubing roughness (inches | mm). Defaults to 0.0006 in (0.01524 mm)
            cid: Casing ID (inches | mm) below tubing shoe. Defaults to 0 (no casing section)
            crough: Casing roughness (inches | mm). Defaults to 0.0006 in
            mpd: Mid-perforation depth (ft | m). Defaults to length (no casing section)

        Segment mode (keyword):
            segments: List of WellSegment objects defining the wellbore
            tht: Tubing head (wellhead) temperature (degF | degC)
            bht: Bottom hole temperature (degF | degC)

        metric: If True, inputs in metric units (m, mm, degC). Default False.
                Note: WellSegments passed in segment mode should already be constructed
                with their own metric flag. The Completion metric flag only converts
                legacy mode dimensions and temperatures.
    """
    def __init__(self, tid=None, length=None, tht=None, bht=None, rough=None,
                 cid=0, crough=None, mpd=0, segments=None, metric=False):
        # Set roughness defaults appropriate for unit system
        if rough is None:
            rough = 0.01524 if metric else 0.0006  # 0.0006 in = 0.01524 mm
        if crough is None:
            crough = 0.01524 if metric else 0.0006

        self._metric = metric

        if segments is not None:
            # Segment mode — segments already store oilfield units internally
            if tht is None or bht is None:
                raise ValueError("tht and bht are required when using segments")
            if not segments:
                raise ValueError("segments list must not be empty")
            self._segments = list(segments)
            if metric:
                tht = degc_to_degf(tht)
                bht = degc_to_degf(bht)
            self.tht = tht  # stored in degF
            self.bht = bht  # stored in degF
            # Set legacy attributes from first segment for compatibility
            self.tid = self._segments[0].id
            self.rough = self._segments[0].roughness
            self.length = self._segments[0].md
            self.cid = 0
            self.crough = crough if not metric else crough * MM_TO_IN
            self.mpd = self.total_md
        elif tid is not None and length is not None:
            # Legacy mode
            if tht is None or bht is None:
                raise ValueError("tht and bht are required")
            if metric:
                tid = tid * MM_TO_IN
                length = length * M_TO_FT
                tht = degc_to_degf(tht)
                bht = degc_to_degf(bht)
                rough = rough * MM_TO_IN
                cid = cid * MM_TO_IN if cid > 0 else 0
                crough = crough * MM_TO_IN
                mpd = mpd * M_TO_FT if mpd > 0 else 0
            self.tid = tid  # stored in inches
            self.length = length  # stored in ft
            self.tht = tht  # stored in degF
            self.bht = bht  # stored in degF
            self.rough = rough  # stored in inches
            self.cid = cid  # stored in inches
            self.crough = crough  # stored in inches
            self.mpd = mpd if mpd > 0 else length  # stored in ft
            # Build segments from legacy parameters
            segs = [WellSegment(md=length, id=tid, deviation=0, roughness=rough)]
            if cid > 0 and self.mpd > length:
                segs.append(WellSegment(md=self.mpd - length, id=cid,
                                        deviation=0, roughness=crough))
            self._segments = segs
        else:
            raise ValueError("Must provide either (tid, length, tht, bht) or (segments, tht, bht)")

    @property
    def segments(self):
        """List of WellSegment objects defining the wellbore."""
        return self._segments

    @property
    def total_md(self):
        """Total measured depth across all segments (ft)."""
        return sum(s.md for s in self._segments)

    @property
    def total_tvd(self):
        """Total true vertical depth across all segments (ft)."""
        return sum(s.tvd for s in self._segments)

    @property
    def has_casing_section(self):
        return self.cid > 0 and self.mpd > self.length

    @property
    def casing_length(self):
        if self.has_casing_section:
            return self.mpd - self.length
        return 0.0

    @property
    def tubing_end_temperature(self):
        if self.has_casing_section:
            frac = self.length / self.mpd
            return self.tht + (self.bht - self.tht) * frac
        return self.bht

    def geometry_at_md(self, md):
        """Return wellbore geometry at a given measured depth.

        Args:
            md: Measured depth from surface (ft | m, matching Completion unit system)

        Returns:
            dict with keys: 'md', 'tvd', 'id', 'deviation', 'roughness'
            Values in oilfield units (ft, inches) or metric (m, mm) matching
            Completion construction.

        Raises:
            ValueError: if md < 0 or md > total_md
        """
        # Convert metric input to internal oilfield units
        md_ft = md * M_TO_FT if self._metric else md
        total = self.total_md
        if md_ft < 0 or md_ft > total + 1e-9:
            if self._metric:
                raise ValueError(
                    f"md must be between 0 and {total * FT_TO_M:.4f} m, got {md}"
                )
            raise ValueError(
                f"md must be between 0 and {total:.4f} ft, got {md}"
            )
        # Clamp to total_md for floating-point edge case
        md_ft = min(md_ft, total)

        md_traversed = 0.0
        tvd_traversed = 0.0
        for seg in self._segments:
            if md_traversed + seg.md >= md_ft - 1e-12:
                delta_md = md_ft - md_traversed
                tvd = tvd_traversed + delta_md * math.cos(math.radians(seg.deviation))
                if self._metric:
                    return {
                        'md': md_ft * FT_TO_M,
                        'tvd': tvd * FT_TO_M,
                        'id': seg.id * IN_TO_MM,
                        'deviation': seg.deviation,
                        'roughness': seg.roughness * IN_TO_MM,
                    }
                return {
                    'md': md_ft,
                    'tvd': tvd,
                    'id': seg.id,
                    'deviation': seg.deviation,
                    'roughness': seg.roughness,
                }
            md_traversed += seg.md
            tvd_traversed += seg.tvd
        # Should not reach here due to validation above
        raise RuntimeError("Failed to locate md within segments")  # pragma: no cover

    def profile(self):
        """Return wellbore profile at all segment boundaries.

        Returns:
            pandas DataFrame with columns: 'MD', 'TVD', 'Deviation', 'ID', 'Roughness'
            One row per node: surface (top of first segment), bottom of each
            segment, and top of each subsequent segment at crossover points.
            Units match Completion construction (oilfield or metric).
        """
        import pandas as pd

        mds, tvds, devs, ids, roughs = [], [], [], [], []
        md_cum = 0.0
        tvd_cum = 0.0

        for i, seg in enumerate(self._segments):
            if i == 0:
                # Top of first segment (surface)
                mds.append(md_cum)
                tvds.append(tvd_cum)
                devs.append(seg.deviation)
                ids.append(seg.id)
                roughs.append(seg.roughness)
            # Bottom of this segment
            md_cum += seg.md
            tvd_cum += seg.tvd
            mds.append(md_cum)
            tvds.append(tvd_cum)
            devs.append(seg.deviation)
            ids.append(seg.id)
            roughs.append(seg.roughness)
            # If there's a next segment, add its top at the same depth
            if i + 1 < len(self._segments):
                next_seg = self._segments[i + 1]
                mds.append(md_cum)
                tvds.append(tvd_cum)
                devs.append(next_seg.deviation)
                ids.append(next_seg.id)
                roughs.append(next_seg.roughness)

        if self._metric:
            mds = [m * FT_TO_M for m in mds]
            tvds = [t * FT_TO_M for t in tvds]
            ids = [d * IN_TO_MM for d in ids]
            roughs = [r * IN_TO_MM for r in roughs]

        return pd.DataFrame({
            'MD': mds,
            'TVD': tvds,
            'Deviation': devs,
            'ID': ids,
            'Roughness': roughs,
        })


class Reservoir:
    """ Reservoir description for IPR calculations.

        pr: Reservoir pressure (psia | barsa)
        degf: Reservoir temperature (degF | degC)
        k: Permeability (mD) — same in both unit systems
        h: Net pay thickness (ft | m)
        re: Drainage radius (ft | m)
        rw: Wellbore radius (ft | m)
        S: Skin factor. Defaults to 0
        D: Non-Darcy coefficient (day/Mscf | day/sm3 for gas, 0 for oil). Defaults to 0
        metric: If True, inputs in metric units (barsa, degC, m, day/sm3). Default False.
    """
    def __init__(self, pr, degf, k, h, re, rw, S=0, D=0, metric=False):
        # Preserve original user-facing values for error messages
        _pr_in, _degf_in, _h_in, _re_in, _rw_in = pr, degf, h, re, rw
        _unit_len = 'm' if metric else 'ft'
        if metric:
            pr = pr * BAR_TO_PSI
            degf = degc_to_degf(degf)
            h = h * M_TO_FT
            re = re * M_TO_FT
            rw = rw * M_TO_FT
            if D != 0:
                D = D * D_PER_SM3_TO_D_PER_MSCF
        validate_pe_inputs(p=pr, degf=degf)
        if k <= 0:
            raise ValueError(f"Permeability k must be positive, got {k}")
        if h <= 0:
            raise ValueError(f"Net pay thickness h must be positive, got {_h_in} {_unit_len}")
        if rw <= 0:
            raise ValueError(f"Wellbore radius rw must be positive, got {_rw_in} {_unit_len}")
        if re <= rw:
            raise ValueError(
                f"Drainage radius re ({_re_in} {_unit_len}) must be greater than "
                f"wellbore radius rw ({_rw_in} {_unit_len})"
            )
        self.pr = pr  # stored in psia
        self.degf = degf  # stored in degF
        self.k = k  # mD (same in both systems)
        self.h = h  # stored in ft
        self.re = re  # stored in ft
        self.rw = rw  # stored in ft
        self.S = S
        self.D = D  # stored in day/Mscf


# ============================================================================
#  Simplified PVT helpers (standalone, no GasPVT/OilPVT dependency)
#  Used inside VLP segment loops for performance
# ============================================================================

def _sutton_tc_pc(sg):
    """Sutton critical properties from gas SG."""
    tpc = 169.2 + 349.5 * sg - 74.0 * sg * sg
    ppc = 756.8 - 131.0 * sg - 3.6 * sg * sg
    return tpc, ppc


def _z_factor(sg, temp_f, press_psia, tc=None, pc=None):
    """Z-factor via Hall-Yarborough (1973)."""
    if press_psia < 1.0:
        return 1.0
    if tc is None or pc is None:
        tc, pc = _sutton_tc_pc(sg)
    tr = (temp_f + 459.67) / tc
    pr = press_psia / pc

    t_inv = 1.0 / tr
    a = -0.06125 * t_inv * math.exp(-1.2 * (1.0 - t_inv) ** 2)
    b = 14.76 * t_inv - 9.76 * t_inv ** 2 + 4.58 * t_inv ** 3
    c = 90.7 * t_inv - 242.2 * t_inv ** 2 + 42.4 * t_inv ** 3
    d = 2.18 + 2.82 * t_inv

    y = _clamp(0.0125 * pr * t_inv, 1e-10, 0.9)

    for _ in range(50):
        y2, y3, y4 = y * y, y * y * y, y ** 4
        one_m_y = 1.0 - y
        if abs(one_m_y) < 1e-15:
            break
        fy = ((y + y2 + y3 - y4) / (one_m_y ** 3) + a * pr - b * y2 + c * y ** d)
        dfy = ((1.0 + 4.0 * y + 4.0 * y2 - 4.0 * y3 + y4) / (one_m_y ** 4) -
               2.0 * b * y + c * d * y ** (d - 1.0))
        if abs(dfy) < 1e-30:
            break
        dy = fy / dfy
        y -= dy
        y = _clamp(y, 1e-10, 0.99)
        if abs(dy) < 1e-12:
            break

    if abs(y) < 1e-30:
        return 1.0
    z = -a * pr / y
    return _clamp(z, 0.1, 5.0)


# McCain (1990) water-gravity slope: gamma_w = 1 + 0.695e-6 * Cs, Cs NaCl ppm
# (Properties of Petroleum Fluids, 2nd ed.; also Whitson & Brule, SPE
# Monograph 20).
_MCCAIN_SG_PER_PPM = 0.695e-6
_NACL_PPM_MAX = 260000.0          # clamp on inferred NaCl, ppm (near halite saturation)
_MW_NACL = 58.4428                # g/mol, as brine_props
_PSI_TO_MPA = 0.00689476          # psia -> MPa, the factor brine_props uses
_IF97_T_MIN_K = 273.15            # IF97 Region 1 bounds for the brine chain
_IF97_T_MAX_K = 623.15
_IF97_P_MAX_MPA = 100.0


def _nacl_molality_from_wsg(wsg):
    """NaCl molality (mol/kg water) implied by water specific gravity.

    McCain's gamma_w = 1 + 0.695e-6 * ppm, ppm clamped to [0, 260000];
    wsg <= 1 is fresh water. The molality expression is brine_props'.
    """
    ppm = min(max((wsg - 1.0) / _MCCAIN_SG_PER_PPM, 0.0), _NACL_PPM_MAX)
    wt = ppm / 1e4
    return 1000 * (wt / 100) / (_MW_NACL * (1 - (wt / 100)))


def _water_viscosity(press_psia, temp_f, molality):
    """Gas-free NaCl brine viscosity (cP) at segment conditions.

    The library's brine chain (brine.viscosity_route.brine_viscosity:
    IAPWS-2008 water x Jones-Dole salt ratio x Kestin pressure factor), the
    same gas-free viscosity brine_props reports. T is held within
    273.15-623.15 K and P capped at 100 MPa (IF97 Region 1) so a march never
    raises on an out-of-region segment.
    """
    t_k = min(max((temp_f - 32) / 1.8 + 273.15, _IF97_T_MIN_K), _IF97_T_MAX_K)
    p_mpa = min(press_psia * _PSI_TO_MPA, _IF97_P_MAX_MPA)
    return _brine_viscosity(t_k, p_mpa, m=molality)


# ============================================================================
#  Oil PVT helpers (standalone for VLP segment loops)
# ============================================================================

def _standing_rs(gsg, press_psia, temp_f, api):
    """Standing (1947) solution GOR estimate (scf/STB)."""
    exponent = 0.00091 * temp_f - 0.0125 * api
    denom = 18.2 * 10.0 ** exponent
    if denom <= 0:
        return 0.0
    return gsg * max(press_psia / denom, 0.0) ** 1.2048


def _velarde_rs(sgsp, api, temp_f, pb, rsb, press_psia):
    """Velarde (1997) solution GOR vs pressure (scf/STB)."""
    if press_psia >= pb:
        return rsb
    a1, a2, a3 = _velarde_coefs(sgsp, api, temp_f, pb)
    prr = max((press_psia - 14.7) / max(pb - 14.7, 0.1), 0.0)
    return (a1 * prr ** a2 + (1.0 - a1) * prr ** a3) * rsb


def _velarde_coefs(sgsp, api, temp_f, pb):
    a1 = (0.000000973 * sgsp ** 1.672608 * api ** 0.92987 *
          temp_f ** 0.247235 * max(pb - 14.7, 0.1) ** 1.056052)
    a2 = (0.022339 * sgsp ** (-1.004750) * api ** 0.337711 *
          temp_f ** 0.132795 * max(pb - 14.7, 0.1) ** 0.302065)
    a3 = (0.725167 * sgsp ** (-1.485480) * api ** (-0.164741) *
          temp_f ** (-0.09133) * max(pb - 14.7, 0.1) ** 0.047094)
    return a1, a2, a3


def _velarde_saturation_pressure(sgsp, api, temp_f, pb, rsb, rs):
    """Pressure (psia) at which Velarde's solution GOR is rs, for 0 < rs < rsb.

    Newton on ln(Rs/Rsb) against ln(reduced pressure), an increasing convex
    function whose slope lies between the two exponents.
    """
    a1, a2, a3 = _velarde_coefs(sgsp, api, temp_f, pb)
    target = math.log(rs / rsb)
    x = target / a3
    for _ in range(50):
        t2 = a1 * math.exp(a2 * x)
        t3 = (1.0 - a1) * math.exp(a3 * x)
        dx = (math.log(t2 + t3) - target) * (t2 + t3) / (a2 * t2 + a3 * t3)
        x -= dx
        if abs(dx) < 1e-13:
            break
    return 14.7 + max(pb - 14.7, 0.1) * math.exp(x)


def _oil_in_stream(p, temp_f, gor, api, sgsp, pb, rsb, rsb_scale, vis_frac, rsb_frac,
                   options=0):
    """Solution GOR, density (lb/ft3) and viscosity (cP) of the oil in a stream of given GOR.

    The oil cannot hold more gas than the stream brings. Where Rs(p) would
    exceed the GOR all gas is dissolved, and the oil is undersaturated above
    the pressure at which Rs equals the GOR.
    """
    rs = _velarde_rs(sgsp, api, temp_f, pb, rsb / rsb_scale, p) * rsb_scale
    if rs > gor:
        rs = max(gor, 1e-6)  # gas-free oil keeps the compressibility of its limit
        pb = _velarde_saturation_pressure(sgsp, api, temp_f, pb, rsb, rs)
        rsb = rs
    osg = 141.5 / (api + 131.5)
    rho = _oil_density_mccain(rs, sgsp, osg, min(p, pb), temp_f)
    rho *= _undersaturated_compression(api, sgsp, pb, p, rsb, temp_f)
    vis = _oil_viscosity_full(sgsp, api, temp_f, rsb, pb, p, vis_frac, rsb_frac,
                              bool(options & _OPT_UUS_PF))
    return rs, rho, vis


def _oil_density_mccain(rs, sgsp, sgsto, press_psia, temp_f):
    """Reservoir oil density via McCain iterative method (lb/ft^3)."""
    rhopo1 = 52.8 - 0.01 * rs
    for _ in range(100):
        rhoa2 = (-49.893 + 85.0149 * sgsp - 3.70373 * sgsp * rhopo1 +
                 0.0479818 * sgsp * rhopo1 ** 2 + 2.98914 * rhopo1 -
                 0.035688 * rhopo1 ** 2)
        denom = 73.71 + rs * sgsp / rhoa2 if abs(rhoa2) > 1e-30 else 73.71
        rhopo2 = (rs * sgsp + 4600.0 * sgsto) / denom
        if abs(rhopo1 - rhopo2) < 0.0003:
            break
        rhopo1 = rhopo2

    rhopo = rhopo2
    drhop = ((0.167 + 16.181 * 10.0 ** (-0.0425 * rhopo)) *
             (press_psia / 1000.0) -
             0.01 * (0.299 + 263.0 * 10.0 ** (-0.0603 * rhopo)) *
             (press_psia / 1000.0) ** 2)
    rhobs = rhopo + drhop
    dt = max(temp_f - 60.0, 0.001)
    drhot = ((0.00302 + 1.505 * rhobs ** (-0.951)) * dt ** 0.938 -
             (0.0216 - 0.0233 * 10.0 ** (-0.0161 * rhobs)) * dt ** 0.475)
    return rhobs - drhot


def _oil_viscosity_full(sgsp, api, temp_f, rsb, pb, press_psia, vis_frac=1.0, rsb_frac=1.0,
                        pf=False):
    """Oil viscosity (Beggs-Robinson + undersaturated correction) (cP)."""
    rs = _velarde_rs(sgsp, api, temp_f, pb, rsb / rsb_frac, press_psia) * rsb_frac
    c = 10.0 ** (3.0324 - 0.02023 * api) * temp_f ** (-1.163)
    mu_od = 10.0 ** c - 1.0
    a = 10.715 * (rs + 100.0) ** (-0.515)
    b = 5.44 * (rs + 150.0) ** (-0.338)
    mu_or = a * mu_od ** b

    if press_psia > pb:
        ab = 10.715 * (rsb + 100.0) ** (-0.515)
        bb = 5.44 * (rsb + 150.0) ** (-0.338)
        mu_orb = ab * mu_od ** bb
        mu_or = mu_orb + (press_psia - pb) * float(undersat_visc_slope(mu_orb, pf))

    return max(mu_or, 0.001) * vis_frac


# ============================================================================
#  IFT Correlations
# ============================================================================

def _dead_oil_ift(api, temp_f):
    temp_c = (temp_f - 32.0) / 1.8
    a = _BS_TEMP_A + _BS_TEMP_B * temp_c
    return max(a * (_BS_API_A + _BS_API_B * api), 1.0)


def _gas_oil_ift(api, temp_f, rho_o, rho_g):
    """Gas-oil IFT (dyne/cm) from the in-situ phase densities (lb/ft3)."""
    rho_dead = _oil_density_mccain(0.0, 0.65, 141.5 / (api + 131.5), 14.7, temp_f)
    ratio = max((rho_o - rho_g) / rho_dead, 0.0) ** _IFT_DENS_EXP
    return max(_dead_oil_ift(api, temp_f) * ratio, 1.0)


def _gas_oil_ift_am(api, temp_f, rs_scf_stb):
    """Gas-oil IFT (dyne/cm) of Abdul-Majeed & Abu Al-Soof (2000)."""
    sigma_od = _dead_oil_ift(api, temp_f)
    if rs_scf_stb <= 0:
        return sigma_od
    rs_m3m3 = rs_scf_stb * _SCF_STB_TO_M3M3
    if rs_m3m3 < _FR_GOR_THRESH:
        ratio = 1.0 / (1.0 + _FR_LOW_A * rs_m3m3 ** _FR_LOW_B)
    else:
        ratio = _FR_HIGH_A * rs_m3m3 ** _FR_HIGH_B
    return max(sigma_od * _clamp(ratio, 0.0, 1.0), 1.0)


def _condensate_ift(api, osg, gsg, temp_f, p, rs, rho_g, options):
    """Gas-condensate IFT (dyne/cm); the condensate is saturated at Standing's Rs."""
    if options & _OPT_IFT_AM:
        return _gas_oil_ift_am(api, temp_f, rs)
    rho_o = _oil_density_mccain(min(rs, _IFT_RS_MAX), gsg, osg, p, temp_f)
    return _gas_oil_ift(api, temp_f, rho_o, rho_g)


def _gas_water_ift(press_psia, temp_f):
    p = max(press_psia, 14.7)
    sw74 = _JN_74_A + _JN_74_B * p ** _JN_74_C
    sw280 = _JN_280_A + _JN_280_B * p ** _JN_280_C
    if temp_f <= _JN_T_LO:
        return max(sw74, 1.0)
    elif temp_f >= _JN_T_HI:
        return max(sw280, 1.0)
    return max(sw74 + (sw280 - sw74) * (temp_f - _JN_T_LO) / (_JN_T_HI - _JN_T_LO), 1.0)


def _interfacial_tension(p_avg, temp_f, sigma_og,
                         m_flow_o, m_flow_w, m_flow_g):
    sigma_wg = _gas_water_ift(p_avg, temp_f)
    sigma_ow = _IFT_OW_DEFAULT
    denom = m_flow_o * m_flow_w + m_flow_o * m_flow_g + m_flow_g * m_flow_w
    if denom <= 0:
        return _IFT_NOPHASE_DEFAULT
    return max(((m_flow_o * m_flow_w) * sigma_ow +
                (m_flow_o * m_flow_g) * sigma_og +
                (m_flow_g * m_flow_w) * sigma_wg) / denom, 1.0)


# ============================================================================
#  Serghides Friction Factor
# ============================================================================

def _serghides_fanning(re, eps_d):
    if re < 1:
        return 0.0
    if re < _CHURCHILL_RE_MAX:
        return _churchill_fanning(re, eps_d)
    a = -2.0 * _log10(eps_d / _CW_ROUGH + _CW_RE / re)
    b = -2.0 * _log10(eps_d / _CW_ROUGH + _CW_TRANS * a / re)
    c = -2.0 * _log10(eps_d / _CW_ROUGH + _CW_TRANS * b / re)
    diff = c - 2.0 * b + a
    if abs(diff) < 1e-30:
        return 0.005
    f_darcy = (a - (b - a) ** 2 / diff) ** (-2)
    return f_darcy / 4.0


# ============================================================================
#  Segment and Static Column Helpers
# ============================================================================

def _rough_fanning(eps_d):
    """Fully rough (Re-independent) Fanning friction factor: the Colebrook (1939)
    limit at infinite Re, Darcy f = 1/(-2 log10(eps_d/3.7))^2 (Nikuradse 1933)."""
    return 0.25 / (2.0 * _log10(eps_d / _CW_ROUGH)) ** 2


def _duns_ros_rough_fanning(eps_d):
    """Duns and Ros (1963) large-roughness Fanning friction factor (eps_d > 0.05)."""
    return 1.0 / (4.0 * _log10(_DR_LOG_K * eps_d)) ** 2 + _DR_ROUGH_K * eps_d ** _DR_ROUGH_EXP


def _churchill_fanning(re, eps_d):
    """Churchill (1977) Fanning friction factor, valid for all Re."""
    a = (_CH_A_K * math.log(1.0 / ((_CH_A_RE / re) ** 0.9 + _CH_A_ROUGH * eps_d))) ** 16
    b = (_CH_B_RE / re) ** 16
    f_darcy = _CH_LAM * ((_CH_LAM / re) ** 12 + (a + b) ** -1.5) ** (1.0 / 12.0)
    return f_darcy / 4.0


def _condensate_dropout(cgr, qg_mmscfd, p_avg, pr, osg, qw_bwpd, wsg):
    if pr > 14.7:
        cgr_local = cgr * max(0.0, pr - p_avg) / (pr - 14.7)
    else:
        cgr_local = cgr
    qo_local = cgr_local * qg_mmscfd
    ql_local = qo_local + qw_bwpd
    if ql_local > 0:
        lsg_local = (qo_local * osg + qw_bwpd * wsg) / ql_local
    else:
        lsg_local = osg  # No liquid; value won't be used meaningfully
    return cgr_local, qo_local, ql_local, lsg_local


def _condensate_vis(pr, cgr_local, gsg, api, temp_f, p_avg, oil_vis):
    """Viscosity (cP) of condensate dropped out in the tubing.

    The dropped liquid is in equilibrium with the gas at the local pressure, so
    it is a saturated live liquid: Beggs-Robinson live-oil viscosity at the
    Standing (1947) solution GOR at local p and T, with Pb = p. Before 3.8.1 it
    was given the dead-oil viscosity (Rs = 0), 2-5x too viscous for a light
    condensate (up to ~16 cP at low temperature).
    """
    if pr > 14.7 and cgr_local > 0.01:
        rs_sat = _standing_rs(gsg, p_avg, temp_f, api)
        return _oil_viscosity_full(gsg, api, temp_f, rsb=rs_sat, pb=p_avg,
                                   press_psia=p_avg)
    return oil_vis


def _march_gas_z_mu(gsg, temp_f, press_psia, tc, pc, zspec, viscosity=True):
    """(Z, gas viscosity cP) for the gas march.

    zspec None: Hall-Yarborough on (tc, pc) and Lee-Gonzalez-Eakin. Otherwise
    the GasPVT methods carried by zspec (see _gas_pvt_zspec). viscosity=False
    returns (Z, None).
    """
    if zspec is None:
        zee = _z_factor(gsg, temp_f, press_psia, tc=tc, pc=pc)
        mu = float(_lge_viscosity(press_psia, temp_f + 459.67, gsg, zee)) if viscosity else None
        return zee, mu
    zmethod, cmethod, sg, (co2, h2s, n2, h2, he), tc_z, pc_z = zspec
    kw = dict(p=press_psia, sg=sg, degf=temp_f, zmethod=zmethod, cmethod=cmethod,
              co2=co2, h2s=h2s, n2=n2, h2=h2, he=he, tc=tc_z, pc=pc_z)
    zee = float(gas.gas_z(**kw))
    return zee, (float(gas.gas_ug(**kw)) if viscosity else None)


def _static_gas_column_pressure(thp, length, tht, bht, gsg, theta=math.pi / 2.0, zspec=None):
    tc, pc = _sutton_tc_pc(gsg)
    n_seg = 50
    d_len = length / n_seg
    sin_theta = math.sin(theta)
    p = thp
    for i in range(n_seg):
        frac = (i + 0.5) / n_seg
        temp_local = tht + (bht - tht) * frac
        temp_r = temp_local + 459.67
        zee, _ = _march_gas_z_mu(gsg, temp_local, max(p, 14.7), tc, pc, zspec, viscosity=False)
        rho_gas = _MW_AIR * gsg * p / (zee * _R_GAS * temp_r)
        p += rho_gas / _IN2_PER_FT2 * d_len * sin_theta
    return p


def _static_oil_column_pressure(thp, length, tht, bht, wc, wsg,
                                 api, sgsp, pb, rsb, rsb_scale=1.0,
                                 theta=math.pi / 2.0):
    sgsto = 141.5 / (api + 131.5)
    rsb_for_calc = rsb / rsb_scale
    sin_theta = math.sin(theta)
    n_seg = 50
    d_len = length / n_seg
    p = thp
    for i in range(n_seg):
        frac = (i + 0.5) / n_seg
        temp_local = tht + (bht - tht) * frac
        if p < pb:
            rs = _velarde_rs(sgsp, api, temp_local, pb, rsb_for_calc, p) * rsb_scale
            rho_oil = _oil_density_mccain(rs, sgsp, sgsto, p, temp_local)
        else:
            rho_oil = (_oil_density_mccain(rsb, sgsp, sgsto, pb, temp_local)
                       * _undersaturated_compression(api, sgsp, pb, p, rsb, temp_local))
        oil_sg_local = rho_oil / _RHO_FW
        mix_sg = (1.0 - wc) * oil_sg_local + wc * wsg
        p += _FW_GRAD * mix_sg * d_len * sin_theta
    return p


# ============================================================================
#  1. HAGEDORN-BROWN VLP
# ============================================================================

def _logistic(z):
    """1 / (1 + exp(-z)), without overflow."""
    if z < 0.0:
        e = math.exp(z)
        return e / (1.0 + e)
    return 1.0 / (1.0 + math.exp(-z))


def _hb_cnl_log(x1):
    """log10 CNL from Fig. 12 (x1 = log10 N_L + 3)."""
    lower = math.exp(-math.exp(min(-_CNL_K1 * (x1 - _CNL_M1), _HB_EXP_MAX)))
    upper = 1.0 - math.exp(-math.exp(min(_CNL_K2 * (x1 - _CNL_M2), _HB_EXP_MAX)))
    return _CNL_A0 + _CNL_A1 * lower + _CNL_A2 * upper


def _hb_yl_psi(lf1):
    """H_L/psi from Fig. 13 (lf1 = log10 X1 + 6)."""
    return (_YL_W1 * _logistic(_YL_K1 * (lf1 - _YL_M1))
            + _YL_W2 * _logistic(_YL_K2 * (lf1 - _YL_M2))
            + _YL_W3 * _logistic(_YL_K3 * (lf1 - _YL_M3)))


def _psi_term(x2, a, b, c):
    return a * (math.exp(-b * math.exp(-c * x2)) - math.exp(-b))


def _hb_psi(x2):
    """Secondary correction psi from Fig. 9."""
    return 1.0 + (_psi_term(x2, _PSI_A1, _PSI_B1, _PSI_C1)
                  + _psi_term(x2, _PSI_A2, _PSI_B2, _PSI_C2)
                  + _psi_term(x2, _PSI_A3, _PSI_B3, _PSI_C3))


def _quartic(c, x):
    return c[0] + c[1] * x + c[2] * x * x + c[3] * x ** 3 + c[4] * x ** 4


def _hb_charts(options):
    """(log10 CNL, H_L/psi, psi) as functions of log10 N_L + 3, log10 X1 + 6 and X2."""
    if not options & _OPT_HB_POLY:
        return _hb_cnl_log, _hb_yl_psi, _hb_psi
    lo, hi = (_log10(v) + 3.0 for v in _HBP_NL)
    return (lambda x: _quartic(_HBP_CNL, _clamp(x, lo, hi)),
            lambda x: max(_quartic(_HBP_YL, min(x, _HBP_LF1_MAX)), 0.0),
            lambda x: _quartic(_HBP_PSI, _clamp(x, *_HBP_F2)))


def _hb_chart_holdup(nvl, nvg, nd, nl, p_avg, options=0):
    """Hagedorn and Brown (1965) holdup from Figs 12, 13 and 9 (fits above)."""
    cnl_log, yl_psi, psi = _hb_charts(options)
    cnl = 10.0 ** cnl_log(_log10(nl) + 3.0)
    nvg_safe = max(nvg, 1e-10)
    f1 = nvl * p_avg ** 0.1 * cnl / (nvg_safe ** _F1_VG_EXP * _F1_P_ATM ** 0.1 * nd)
    f2 = nvg * nl ** _F2_VISC_EXP / nd ** _F2_DIAM_EXP
    return _clamp(psi(f2) * yl_psi(_log10(f1) + 6.0), 0.0, 1.0)


def _hb_bubble_weight(v_sg, v_m, diam_ft):
    """Weight of the Griffith bubble gradient (1 inside, 0 outside, smoothstep across the band).

    Griffith and Wallis bubble boundary L_B = 1.071 - 0.2218 v_m^2/D, at least 0.13
    (Orkiszewski 1967); the band is a numerical choice (see _HB_BUBBLE_BAND).
    """
    if v_m <= 0:
        return 0.0
    lb = max(_ORK_LB_A + _ORK_LB_B * v_m * v_m / diam_ft, _ORK_LB_MIN)
    lo, hi = lb * (1.0 - _HB_BUBBLE_BAND), lb * (1.0 + _HB_BUBBLE_BAND)
    w = _clamp((hi - v_sg / v_m) / (hi - lo), 0.0, 1.0)
    return w * w * (3.0 - 2.0 * w)


def _hb_gradient_gas(s):
    """Modified Hagedorn-Brown gradient (Brill & Mukherjee 1999, s4.2.1).

    Holdup from the 1965 charts, never below the no-slip holdup; HB two-phase Reynolds
    number with Serghides friction and the Eq. 1 kinetic term. In Griffith bubble flow
    (Orkiszewski 1967, App. C) holdup is Griffith's, friction is liquid-only on the
    in-situ liquid velocity v_sL/H_L at the liquid Reynolds number, and there is no
    kinetic term; the two are blended across the bubble boundary.
    """
    ul = s['v_sl']
    ugas = s['v_sg']
    ift = s['sigma']
    rho_l = s['rho_l']
    sign = -1.0 if s['injection'] else 1.0
    sin_t = math.sin(s['theta'])

    nvl = _DG_VEL * ul * (rho_l / ift) ** 0.25
    nvg = _DG_VEL * ugas * (rho_l / ift) ** 0.25
    nd = _DG_DIAM * s['diam_ft'] * (rho_l / ift) ** 0.5

    mul = s['mu_l'] if s['ql_loc'] > 0 else 1.0

    nl = _DG_VISC * mul * (1.0 / (rho_l * ift ** 3)) ** 0.25
    if nl <= 0:
        nl = 1e-8

    # Modified HB (Brill & Mukherjee 1999, s4.2.1): holdup is never below the
    # no-slip holdup. The former mass-fraction floor x*rho_g/(rho_g+rho_l) is
    # always below lambda_l and let HB holdup fall to zero in wet-gas flow.
    yl = max(_hb_chart_holdup(nvl, nvg, nd, nl, s['p_avg'], s['options']),
             s['lambda_l'])

    # Reynolds and friction (mass-flow basis)
    mflow_pd = (s['mflow_l'] + s['mflow_g']) * _SEC_PER_DAY
    nre = _HB_RE_K * (mflow_pd / _SEC_PER_DAY) / (s['diam_ft'] *
          mul ** yl * s['mu_g'] ** (1.0 - yl))
    if nre < 2100:
        nre = 2100.0

    eond = s['rough'] / s['tid']
    f = _serghides_fanning(nre, eond)

    rho_avg = yl * rho_l + (1.0 - yl) * s['rho_g']

    fric_term = f * mflow_pd ** 2 / _HB_FRIC_K / s['diam_ft'] ** 5 / rho_avg
    vm = ugas + ul
    # Kinetic term of Hagedorn & Brown (1965) Eq. 1, rho_m d(v_m^2/2gc)/dh with the
    # holdup density of Eq. 2, in differential form: gas expansion
    # dv_m/dh = -(v_sg/p) dp/dh gives Ek = rho_m v_m v_sg/(gc p) (as Beggs & Brill 1973).
    ek = rho_avg * vm * ugas / (_GC * s['p_avg'] * _IN2_PER_FT2)
    grav = rho_avg * sin_t / _IN2_PER_FT2
    fric = sign * fric_term / _IN2_PER_FT2

    w = _hb_bubble_weight(ugas, vm, s['diam_ft'])
    disc = (1.0 + vm / _ORK_VS) ** 2 - 4.0 * ugas / _ORK_VS
    if w <= 0.0 or disc < 0 or ul <= 0:
        return grav, fric, ek, yl, _REGIME_HB

    # Griffith bubble flow, Orkiszewski (1967) Eqs C-1 to C-3
    yl_b = _clamp(1.0 - 0.5 * (1.0 + vm / _ORK_VS - math.sqrt(disc)), 1e-12, 1.0)
    rho_b = yl_b * rho_l + (1.0 - yl_b) * s['rho_g']
    v_l = ul / yl_b
    n_re_l = rho_l * v_l * s['diam_ft'] / (s['mu_l'] * _CP_TO_LBFTS)
    f_b = _serghides_fanning(n_re_l, eond)
    fric_b = sign * 2.0 * f_b * rho_l * v_l * v_l / (_GC * s['diam_ft']) / _IN2_PER_FT2

    yl_out = w * yl_b + (1.0 - w) * yl
    regime = _REGIME_HB_BUBBLE if w >= 0.5 else _REGIME_HB
    return (w * rho_b * sin_t / _IN2_PER_FT2 + (1.0 - w) * grav,
            w * fric_b + (1.0 - w) * fric,
            (1.0 - w) * ek, yl_out, regime)


@rust_accelerated('hb_fbhp_gas_rust')
def _hb_fbhp_gas(thp, api, gsg, tid, rough, length, tht, bht,
                  wsg, qg_mmscfd, cgr, qw_bwpd, oil_vis,
                  injection=False, pr=0.0, theta=math.pi / 2.0,
                  zspec=None, grav_mult=1.0, fric_mult=1.0, options=0):
    return _segment_march_gas(thp, api, gsg, tid, rough, length, tht, bht,
                              wsg, qg_mmscfd, cgr, qw_bwpd, oil_vis,
                              injection, pr, theta, _hb_gradient_gas,
                              zspec=zspec, grav_mult=grav_mult, fric_mult=fric_mult,
                              options=options)


@rust_accelerated('hb_fbhp_oil_rust')
def _hb_fbhp_oil(thp, api, gsg, tid, rough, length, tht, bht,
                  wsg, qt_stbpd, gor, wc, pb, rsb, sgsp,
                  rsb_scale=1.0, injection=False, theta=math.pi / 2.0,
                  vis_frac=1.0, rsb_frac=1.0, grav_mult=1.0, fric_mult=1.0, options=0):
    return _segment_march_oil(thp, api, gsg, tid, rough, length, tht, bht,
                              wsg, qt_stbpd, gor, wc, pb, rsb, sgsp,
                              rsb_scale, injection, theta, _hb_gradient_gas,
                              vis_frac, rsb_frac, grav_mult=grav_mult, fric_mult=fric_mult,
                              options=options)


# ============================================================================
#  2. WOLDESEMAYAT-GHAJAR VLP
# ============================================================================

def _wg_void_fraction(u_sg, u_sl, rho_g, rho_l, sigma, diam, theta, p_sys):
    if u_sg <= 0:
        return 0.0
    if u_sl <= 0:
        return 1.0
    if rho_l <= rho_g or sigma <= 0 or diam <= 0 or p_sys <= 0:
        return 0.5
    u_m = u_sg + u_sl
    lam = u_sg / u_m
    density_ratio = (rho_g / rho_l) ** 0.1
    co = lam * (1.0 + (u_sl / u_sg) ** density_ratio)
    buoy = (_G_SI * diam * sigma * (1.0 + math.cos(theta)) *
            (rho_l - rho_g) / (rho_l * rho_l))
    u_gm_base = _WG_DRIFT_K * max(buoy, 0.0) ** 0.25
    p_exp = _P_ATM_PA / p_sys
    incl_factor = (_WG_INCL_K + _WG_INCL_K * math.sin(theta)) ** p_exp
    u_gm = u_gm_base * incl_factor
    denom = co * u_m + u_gm
    if denom <= 0:
        return 0.0
    return _clamp(u_sg / denom, 0.0, 1.0)


def _wg_friction_gradient_lm(m_flow_g, m_flow_l, rho_g, rho_l,
                              mu_g, mu_l, diam, rough):
    if diam <= 0:
        return 0.0
    area_si = math.pi * diam * diam / 4.0
    if area_si <= 0:
        return 0.0
    m_total = m_flow_g + m_flow_l
    if m_total < 1e-30:
        return 0.0
    mass_flux = m_total / area_si
    x = m_flow_g / m_total
    e_over_d = rough / diam
    if x <= 0:
        re_l = mass_flux * diam / mu_l
        f_l = _serghides_fanning(re_l, e_over_d)
        return 2.0 * f_l * mass_flux ** 2 / (diam * rho_l)
    if x >= 1.0:
        re_g = mass_flux * diam / mu_g
        f_g = _serghides_fanning(re_g, e_over_d)
        return 2.0 * f_g * mass_flux ** 2 / (diam * rho_g)
    g_l = mass_flux * (1.0 - x)
    g_g = mass_flux * x
    re_l = g_l * diam / mu_l
    re_g = g_g * diam / mu_g
    f_l = _serghides_fanning(re_l, e_over_d)
    f_g = _serghides_fanning(re_g, e_over_d)
    dpdz_l = 2.0 * f_l * g_l ** 2 / (diam * rho_l)
    dpdz_g = 2.0 * f_g * g_g ** 2 / (diam * max(rho_g, 1e-30))
    x_param = math.sqrt(dpdz_l / max(dpdz_g, 1e-30))
    if x_param < 1e-30:
        return dpdz_g
    liq_turb = re_l >= 2100
    gas_turb = re_g >= 2100
    if liq_turb and gas_turb:
        chisholm_c = _WG_CHIS_TT
    elif not liq_turb and gas_turb:
        chisholm_c = _WG_CHIS_LT
    elif liq_turb and not gas_turb:
        chisholm_c = _WG_CHIS_TL
    else:
        chisholm_c = _WG_CHIS_LL
    phi2_l = 1.0 + chisholm_c / x_param + 1.0 / (x_param * x_param)
    return phi2_l * dpdz_l


def _wg_gradient_gas(s):
    """Woldesemayat-Ghajar gradient: drift-flux void fraction, Chisholm friction (SI)."""
    # Convert oilfield state to SI
    diam_m = s['tid'] * _IN_TO_M
    rough_m = s['rough'] * _IN_TO_M
    area_m2 = math.pi * diam_m ** 2 / 4.0
    rho_g_kgm3 = s['rho_g'] * _LBFT3_TO_KGM3
    rho_l_kgm3 = s['rho_l'] * _LBFT3_TO_KGM3
    mflow_g_kgs = s['mflow_g'] * _LB_TO_KG
    mflow_l_kgs = s['mflow_l'] * _LB_TO_KG
    u_sg = mflow_g_kgs / (rho_g_kgm3 * area_m2)
    u_sl = mflow_l_kgs / (rho_l_kgm3 * area_m2)
    sigma_nm = s['sigma'] * _DYNECM_TO_NM
    p_sys_pa = s['p_avg'] * _PSI_TO_PA

    alpha_g = _wg_void_fraction(u_sg, u_sl, rho_g_kgm3, rho_l_kgm3,
                                 sigma_nm, diam_m, s['theta'], p_sys_pa)
    rho_mix = alpha_g * rho_g_kgm3 + (1.0 - alpha_g) * rho_l_kgm3
    dpdz_hydro = rho_mix * _G_SI * math.sin(s['theta'])

    mu_g_pas = s['mu_g'] * _CP_TO_PAS
    mu_l_pas = s['mu_l'] * _CP_TO_PAS
    dpdz_fric = _wg_friction_gradient_lm(
        mflow_g_kgs, mflow_l_kgs, rho_g_kgm3, rho_l_kgm3,
        mu_g_pas, mu_l_pas, diam_m, rough_m)

    # Acceleration: the void-fraction correlation has none, so use the same
    # differential kinetic term as HB and BB, on the drift-flux mixture density.
    rho_mix_lbft3 = rho_mix / _LBFT3_TO_KGM3
    ek = rho_mix_lbft3 * s['v_m'] * s['v_sg'] / (_GC * s['p_avg'] * _IN2_PER_FT2)
    sign = -1.0 if s['injection'] else 1.0
    pam_per_psift = _PSI_TO_PA / _FT_TO_M
    return (dpdz_hydro / pam_per_psift, sign * dpdz_fric / pam_per_psift, ek,
            1.0 - alpha_g, _REGIME_NONE)


@rust_accelerated('wg_fbhp_gas_rust')
def _wg_fbhp_gas(thp, api, gsg, tid, rough, length, tht, bht,
                  wsg, qg_mmscfd, cgr, qw_bwpd, oil_vis,
                  injection=False, pr=0.0, theta=math.pi / 2.0,
                  zspec=None, grav_mult=1.0, fric_mult=1.0, options=0):
    return _segment_march_gas(thp, api, gsg, tid, rough, length, tht, bht,
                              wsg, qg_mmscfd, cgr, qw_bwpd, oil_vis,
                              injection, pr, theta, _wg_gradient_gas,
                              zspec=zspec, grav_mult=grav_mult, fric_mult=fric_mult,
                              options=options)


@rust_accelerated('wg_fbhp_oil_rust')
def _wg_fbhp_oil(thp, api, gsg, tid, rough, length, tht, bht,
                  wsg, qt_stbpd, gor, wc, pb, rsb, sgsp,
                  rsb_scale=1.0, injection=False, theta=math.pi / 2.0,
                  vis_frac=1.0, rsb_frac=1.0, grav_mult=1.0, fric_mult=1.0, options=0):
    return _segment_march_oil(thp, api, gsg, tid, rough, length, tht, bht,
                              wsg, qt_stbpd, gor, wc, pb, rsb, sgsp,
                              rsb_scale, injection, theta, _wg_gradient_gas,
                              vis_frac, rsb_frac, grav_mult=grav_mult, fric_mult=fric_mult,
                              options=options)


# ============================================================================
#  3. GRAY VLP
# ============================================================================

def _gray_liquid_holdup(v_sl, v_sg, rho_l, rho_g, sigma, diam, lambda_l):
    """Gray (1974) liquid holdup, API 14B form.

    R = vsl/vsg, fg = (1 - exp(A)) / (R + 1), HL = 1 - fg with
    A = -2.314 * (NV * (1 + 205/ND))^B and
    B = 0.0814 * (1 - 0.0554 * ln(1 + 730*R/(R+1))).
    NV and ND use sigma in dyne/cm; 453.592 converts dyne/cm to lbm/s^2.
    """
    if lambda_l <= 0:
        return 0.0
    if lambda_l >= 1.0:
        return 1.0
    if v_sg < 1e-10:
        return 1.0
    if sigma <= 0:
        return lambda_l

    rho_ns = rho_l * lambda_l + rho_g * (1.0 - lambda_l)
    if rho_ns <= 0:
        return lambda_l

    v_m = v_sl + v_sg
    r = v_sl / v_sg
    drho = max(rho_l - rho_g, 0.1)
    nv = (_DYNCM_PER_LBM_S2 * rho_ns ** 2 * v_m ** 4 /
          (_G_FT * sigma * drho))
    nd = _DYNCM_PER_LBM_S2 * _G_FT * drho * diam ** 2 / sigma

    b = _GRAY_B1 * (1.0 - _GRAY_B2 * math.log(1.0 + _GRAY_B3 * r / (r + 1.0)))
    a = -_GRAY_A_COEF * (nv * (1.0 + _GRAY_ND_COEF / nd)) ** b
    fg = (1.0 - math.exp(a)) / (r + 1.0)
    return _clamp(1.0 - fg, lambda_l, 1.0)


def _undersaturated_compression(api, sgsp, pb, p, rsb, degf):
    """Factor rho(p)/rho(pb) = exp(cofb (p - pb)) above Pb, else 1 (McCain Eq 3.20).

    Matches oil_deno's PGTPB branch. pb or rsb of zero (VFPINJ water and gas
    defaults) carry no bubble point, so no correction applies.
    """
    if p <= pb or pb <= 0 or rsb <= 0:
        return 1.0
    return math.exp(_cofb_mccain(api, sgsp, pb, p, rsb, degf) * (p - pb))


def _gray_effective_roughness(rough_dry, sigma, rho_ns, v_sl, v_sg):
    """Gray (1974) effective (wet film) roughness in ft, API 14B form.

    ke0 = 28.5 * sigma / (453.592 * rho_ns * vm^2) with sigma in dyne/cm.
    For R = vsl/vsg >= 0.007 use ke0; below, interpolate from the dry pipe
    roughness. Result floored at 2.77e-5 ft.
    """
    v_m = v_sl + v_sg
    if v_m < 1e-10 or rho_ns <= 0 or sigma <= 0 or v_sg < _GRAY_SP_LIQ_FRAC * v_m:
        return rough_dry   # includes single-phase liquid: no wet film to roughen
    r = v_sl / v_sg
    ke0 = _GRAY_ROUGH_K * sigma / (_DYNCM_PER_LBM_S2 * rho_ns * v_m * v_m)
    if r >= _GRAY_R_THRESH:
        ke = ke0
    else:
        ke = rough_dry + r * (ke0 - rough_dry) / _GRAY_R_THRESH
    return max(ke, _GRAY_ROUGH_FLOOR)


# ============================================================================
#  Shared Gas Segment March
# ============================================================================

def _record_step(recorder, md, p, parts, seg_len):
    """Append (md, p, holdup, regime, dp_gravity, dp_friction, dp_acceleration)
    for one march step (md from the section top, ft; pressures psi)."""
    if recorder is not None:
        _, grav, fric, accel, holdup, regime = parts[:6]
        recorder.append((md, p, holdup, regime,
                         grav * seg_len, fric * seg_len, accel * seg_len))


def _record_static(recorder, length, thp, p_static):
    """A zero-rate static column is one record, all of it elevation."""
    if recorder is not None:
        recorder.append((length, p_static, float('nan'), _REGIME_NONE,
                         p_static - thp, 0.0, 0.0))


def _segment_march_gas(thp, api, gsg, tid, rough, length, tht, bht,
                       wsg, qg_mmscfd, cgr, qw_bwpd, oil_vis,
                       injection, pr, theta, gradient_fn, zspec=None,
                       grav_mult=1.0, fric_mult=1.0, recorder=None, options=0):
    """Shared segment march for all gas VLP methods.

    gradient_fn(s) -> (gravity, friction, Ek, holdup, regime); see _gradient_parts.
        Called at each pressure iteration with a dict containing all
        computed PVT/flow properties for the current segment step.
    zspec: GasPVT Z/viscosity spec (_gas_pvt_zspec); None -> Hall-Yarborough
        on Sutton pseudo-criticals of gsg with Lee-Gonzalez-Eakin viscosity.
    options: _OPT_ bits of the methods that are not the defaults (_method_bits).
    grav_mult, fric_mult: multipliers on the elevation and friction gradients
        (flowing march only; the zero-rate static column is unscaled).
    recorder: optional list; one tuple per step is appended (see _record_step).
    Returns (p_end, critical), critical as _march_section (False for a static column).
    """
    tc, pc = _sutton_tc_pc(gsg)
    osg = 141.5 / (api + 131.5)
    total_mass = (_RHO_AIR_STC * gsg * qg_mmscfd * 1e6 +
                  osg * _RHO_FW * cgr * qg_mmscfd * _FT3_PER_BBL +
                  wsg * _RHO_FW * qw_bwpd * _FT3_PER_BBL)
    if total_mass < 1e-6 or qg_mmscfd < 0.001:
        if qg_mmscfd >= 0.001:
            warnings.warn(
                f"Gas rate {qg_mmscfd * 1000.0:.2f} Mscf/d with near-zero total mass; "
                "using static gas column pressure.",
                RuntimeWarning, stacklevel=3
            )
        elif qw_bwpd > 0 or cgr > 0:
            warnings.warn(
                f"Gas rate {qg_mmscfd * 1000.0:.2f} Mscf/d below the 1 Mscf/d "
                "threshold: returning a static dry-gas column that ignores "
                "the specified liquid rates (liquid loading not modelled).",
                RuntimeWarning, stacklevel=3
            )
        p_static = _static_gas_column_pressure(thp, length, tht, bht, gsg, theta=theta, zspec=zspec)
        _record_static(recorder, length, thp, p_static)
        return p_static, False

    diam_ft = tid / 12.0
    rough_ft = rough / 12.0
    area = math.pi * diam_ft ** 2 / 4.0

    mflow_g = _RHO_AIR_STC * gsg * qg_mmscfd * 1e6 / _SEC_PER_DAY
    mflow_w = wsg * _RHO_FW * qw_bwpd * _FT3_PER_BBL / _SEC_PER_DAY
    m_nacl = _nacl_molality_from_wsg(wsg)

    def grad(p_avg, temp_f):
        temp_r = temp_f + 459.67
        cgr_loc, qo_loc, ql_loc, lsg_loc = _condensate_dropout(
            cgr, qg_mmscfd, p_avg, pr, osg, qw_bwpd, wsg)

        mflow_o = osg * _RHO_FW * qo_loc * _FT3_PER_BBL / _SEC_PER_DAY
        mflow_l = mflow_o + mflow_w
        mflow_total = mflow_g + mflow_l

        oil_vis_loc = _condensate_vis(pr, cgr_loc, gsg, api,
                                      temp_f, p_avg, oil_vis)

        zee, mu_g = _march_gas_z_mu(gsg, temp_f, p_avg, tc, pc, zspec)

        rho_g = _MW_AIR * gsg * p_avg / (zee * _R_GAS * temp_r)
        rho_l = lsg_loc * _RHO_FW

        v_sg = (mflow_g / max(rho_g, 1e-10)) / area
        v_sl = (mflow_l / max(rho_l, 1e-10)) / area
        v_m = v_sg + v_sl
        lambda_l = v_sl / v_m if v_m > 1e-10 else 0.0
        rho_ns = rho_l * lambda_l + rho_g * (1.0 - lambda_l)

        water_visc = (_water_viscosity(p_avg, temp_f, m_nacl)
                      if qw_bwpd > 0 else 0.0)
        mu_l = ((qo_loc * oil_vis_loc + qw_bwpd * water_visc) / ql_loc
                if ql_loc > 0 else oil_vis_loc)

        rs_est = _standing_rs(gsg, p_avg, temp_f, api)
        sigma_og = (_condensate_ift(api, osg, gsg, temp_f, p_avg, rs_est, rho_g, options)
                    if mflow_o > 0 else 0.0)
        sigma = _interfacial_tension(p_avg, temp_f, sigma_og,
                                     mflow_o * _LB_TO_KG,
                                     mflow_w * _LB_TO_KG,
                                     mflow_g * _LB_TO_KG)

        s = {
            'p_avg': p_avg, 'temp_f': temp_f, 'temp_r': temp_r,
            'zee': zee, 'mu_g': mu_g, 'rho_g': rho_g, 'rho_l': rho_l,
            'rho_ns': rho_ns, 'v_sg': v_sg, 'v_sl': v_sl, 'v_m': v_m,
            'lambda_l': lambda_l, 'sigma': sigma, 'mu_l': mu_l,
            'diam_ft': diam_ft, 'rough_ft': rough_ft, 'area': area,
            'injection': injection, 'theta': theta,
            'mflow_g': mflow_g, 'mflow_l': mflow_l,
            'mflow_o': mflow_o, 'mflow_w': mflow_w,
            'mflow_total': mflow_total,
            'qo_loc': qo_loc, 'ql_loc': ql_loc, 'qw_bwpd': qw_bwpd,
            'oil_vis_loc': oil_vis_loc,
            'osg': osg, 'gsg': gsg, 'tid': tid, 'rough': rough,
            'rs_est': rs_est, 'tc': tc, 'pc': pc,
            'qg_mmscfd': qg_mmscfd, 'api': api,
            'grav_mult': grav_mult, 'fric_mult': fric_mult, 'options': options,
        }
        return _low_liquid_gradient(gradient_fn, s)

    return _march_section(thp, length, tht, bht, grad, recorder, injection)


def _march_section(thp, length, tht, bht, grad, recorder, injection=False):
    """Integrate dp/dz from the section top pressure thp over length ft with the
    Bogacki-Shampine 3(2) embedded pair and error-controlled step size. The step must
    pass the pair's own error estimate and a second one (_STEP_E2).

    grad(p_avg, temp_f) returns the gradient parts (_gradient_parts) at a pressure
    and a temperature linear in depth from tht to bht. Each accepted step records
    its pressure change split into the parts with the same stage weights, so the
    recorded gravity + friction + acceleration sum to the step's pressure change.
    Returns (p_end, critical): critical is True when an accepted step starts or ends
    at Ek >= _EK_CRITICAL (sonic flow). For injection that raises RuntimeError instead.
    """
    def g(z, p):
        return grad(max(p, 14.7), tht + (bht - tht) * z / length)

    def tol(p0, p1):
        return _STEP_ATOL + _STEP_RTOL * max(abs(p0), abs(p1))

    z, p = 0.0, thp
    k1 = g(z, p)
    h = _initial_step(lambda h0: g(h0, p + h0 * k1[0])[0], p, k1[0], tol(p, p), length)
    rejected = False
    critical = False
    while z < length:
        h = min(h, length - z)
        k2 = g(z + _BS_C[0] * h, p + _BS_C[0] * h * k1[0])
        k3 = g(z + _BS_C[1] * h, p + _BS_C[1] * h * k2[0])
        step = [sum(b * k[n] for b, k in zip(_BS_B, (k1, k2, k3))) for n in range(5)]
        p_new = p + h * step[0]
        k4 = g(z + h, p_new)
        err = abs(h * sum(e * k[0] for e, k in zip(_BS_E, (k1, k2, k3, k4))))
        err = max(err, abs(h * _STEP_E2 * (k1[0] - 2.0 * k2[0] + k4[0])))
        ratio = err / tol(p, p_new)
        floor = h <= _STEP_MIN_FT * (1.0 + 1e-12) or z + h >= length and h < _STEP_MIN_FT
        if not ratio <= 1.0 and not floor:
            h = max(h * min(_step_factor(ratio), 1.0), _STEP_MIN_FT)
            rejected = True
            continue
        z = length if z + h >= length * (1.0 - 1e-12) else z + h
        _record_step(recorder, z, p_new, (step[0], step[1], step[2], step[3], step[4],
                                          k2[5]), h)
        if max(k1[6], k4[6]) >= _EK_CRITICAL:
            if injection:
                raise RuntimeError(_CRITICAL_INJ_MSG)
            critical = True
        if not p_new >= 1.0:
            raise RuntimeError(_DIVERGED_MSG)
        p, k1 = p_new, k4
        fac = 1.0 if not math.isfinite(ratio) else _step_factor(ratio)
        h = min(max(h * (min(fac, 1.0) if rejected else fac), _STEP_MIN_FT), _STEP_MAX_FT)
        rejected = False
    return p, critical


def _initial_step(g_euler, p, g0, sc, length):
    """First march step (Hairer, Norsett & Wanner 1993, sec. II.4): the step whose
    predicted local error is 1% of tolerance sc (psi), from the top gradient g0 and
    g_euler(h0), the gradient at depth h0 after an Euler step from p."""
    d0, d1 = abs(p) / sc, abs(g0) / sc
    h0 = 0.01 * d0 / d1 if min(d0, d1) > 1e-5 else 1e-6 * length
    h0 = min(max(h0, _STEP_MIN_FT), _STEP_MAX_FT, length)
    d2 = abs(g_euler(h0) - g0) / sc / h0
    h = (0.01 / max(d1, d2)) ** (1.0 / 3.0) if max(d1, d2) > 1e-15 else 100.0 * h0
    return min(max(min(100.0 * h0, h), _STEP_MIN_FT), _STEP_MAX_FT)


def _step_factor(ratio):
    """Step-size multiplier for error ratio err/tol (third-order pair, exponent 1/3),
    clipped to [_STEP_FAC_MIN, _STEP_FAC_MAX]; _STEP_FAC_MIN for a non-finite ratio."""
    if not math.isfinite(ratio):
        return _STEP_FAC_MIN
    if ratio == 0.0:
        return _STEP_FAC_MAX
    return min(_STEP_FAC_MAX, max(_STEP_FAC_MIN, _STEP_SAFETY * ratio ** (-1.0 / 3.0)))


def _gradient_parts(gradient_fn, s):
    """Pressure gradient of one march step and its parts, all psi/ft.

    gradient_fn(s) returns (gravity, friction, Ek, holdup, regime): the elevation
    and friction gradients (friction signed: negative for injection), the
    kinetic-energy group Ek (0 for methods without an acceleration term), the
    liquid holdup and a regime code. The gravity and friction multipliers in s
    scale their parts before the acceleration factor 1/(1 - Ek).
    Returns (total, gravity, friction, acceleration, holdup, regime, Ek).
    """
    grav, fric, ek, holdup, regime = gradient_fn(s)
    grav *= s['grav_mult']
    fric *= s['fric_mult']
    total = (grav + fric) / max(1.0 - ek, _EK_DENOM_MIN)
    accel = total - grav - fric if ek else 0.0
    return total, grav, fric, accel, holdup, regime, ek


def _low_liquid_gradient(gradient_fn, s):
    """Gradient parts with a continuous approach to the dry-gas limit.

    For 0 < lambda_l < _LOW_LIQ_LAMBDA each part is g0 + (lambda_l/_LOW_LIQ_LAMBDA)(g - g0),
    where g is the method's two-phase value and g0 the same method with the
    liquid removed (its existing lambda_l = 0 path); the regime is the two-phase
    one and Ek the larger of the two (either composition may reach critical flow).
    At lambda_l = 0 and at or above _LOW_LIQ_LAMBDA this is exactly
    _gradient_parts(gradient_fn, s).
    """
    parts = _gradient_parts(gradient_fn, s)
    lam = s['lambda_l']
    if not 0.0 < lam < _LOW_LIQ_LAMBDA:
        return parts
    s0 = dict(s, mflow_l=0.0, mflow_o=0.0, mflow_w=0.0, v_sl=0.0,
              v_m=s['v_sg'], lambda_l=0.0, rho_ns=s['rho_g'],
              mflow_total=s['mflow_g'], qo_loc=0.0, ql_loc=0.0, qw_bwpd=0.0)
    parts0 = _gradient_parts(gradient_fn, s0)
    w = lam / _LOW_LIQ_LAMBDA
    return (tuple(a0 + w * (a1 - a0) for a0, a1 in zip(parts0[:5], parts[:5]))
            + (parts[5], max(parts0[6], parts[6])))


# ============================================================================
#  Shared Oil Segment March
# ============================================================================

def _segment_march_oil(thp, api, gsg, tid, rough, length, tht, bht,
                       wsg, qt_stbpd, gor, wc, pb, rsb, sgsp,
                       rsb_scale, injection, theta, gradient_fn,
                       vis_frac=1.0, rsb_frac=1.0,
                       grav_mult=1.0, fric_mult=1.0, recorder=None, options=0):
    """Shared segment march for all oil VLP methods.

    gradient_fn(s) -> (gravity, friction, Ek, holdup, regime); see _gradient_parts.
        Called at each pressure iteration with a dict containing all
        computed PVT/flow properties for the current segment step.
    grav_mult, fric_mult, recorder, return value: as _segment_march_gas.

    All gas mass, free and dissolved, is counted at gsg, while the oil density
    keeps sgsp (McCain's correlation is fitted to it). Where the two differ the
    in-situ oil volume, mass over density, shifts by the ratio of the masses:
    +1.8% at Rs 800 scf/STB, 35 API, gsg 0.80 and sgsp 0.70.
    """
    tc, pc = _sutton_tc_pc(gsg)
    wc_adj = max(wc, 1e-9)
    if qt_stbpd < 1e-7:
        p_static = _static_oil_column_pressure(
            thp, length, tht, bht, wc_adj, wsg, api, sgsp, pb, rsb, rsb_scale,
            theta=theta)
        _record_static(recorder, length, thp, p_static)
        return p_static, False

    qo = qt_stbpd * (1.0 - wc)
    qw = qt_stbpd * wc
    osg = 141.5 / (api + 131.5)
    m_nacl = _nacl_molality_from_wsg(wsg)

    diam_ft = tid / 12.0
    rough_ft = rough / 12.0
    area = math.pi * diam_ft ** 2 / 4.0

    def grad(p_avg, temp_f):
        temp_r = temp_f + 459.67
        rs_local, rho_oil, oil_vis_seg = _oil_in_stream(
            p_avg, temp_f, gor, api, sgsp, pb, rsb, rsb_scale, vis_frac, rsb_frac,
            options)
        free_gas = max(gor - rs_local, 0.0)
        qg_mmscfd = max(free_gas * qo / 1e6, 1e-9)

        zee = _z_factor(gsg, temp_f, p_avg, tc=tc, pc=pc)
        mu_g = float(_lge_viscosity(p_avg, temp_r, gsg, zee))

        rho_g = _MW_AIR * gsg * p_avg / (zee * _R_GAS * temp_r)

        # Live oil carries its dissolved gas. All gas of the stream, free and
        # dissolved, is counted at gsg, so its mass is the same at every depth.
        mflow_o = (osg * _RHO_FW * qo * _FT3_PER_BBL
                   + _RHO_AIR_STC * gsg * rs_local * qo) / _SEC_PER_DAY
        mflow_w = wsg * _RHO_FW * qw * _FT3_PER_BBL / _SEC_PER_DAY
        mflow_g = _RHO_AIR_STC * gsg * qg_mmscfd * 1e6 / _SEC_PER_DAY
        mflow_l = mflow_o + mflow_w
        mflow_total = mflow_g + mflow_l

        ql = qo + qw
        rho_w = wsg * _RHO_FW
        # In-situ liquid volume is that of the live oil plus that of the water
        rho_l = mflow_l / (mflow_o / rho_oil + mflow_w / rho_w)

        v_sg = (mflow_g / max(rho_g, 1e-10)) / area
        v_sl = (mflow_l / max(rho_l, 1e-10)) / area
        v_m = v_sg + v_sl
        lambda_l = v_sl / v_m if v_m > 1e-10 else 0.0
        rho_ns = rho_l * lambda_l + rho_g * (1.0 - lambda_l)

        water_visc = (_water_viscosity(p_avg, temp_f, m_nacl)
                      if qw > 0 else 0.0)
        mu_l = ((qo * oil_vis_seg + qw * water_visc) / ql
                if ql > 0 else oil_vis_seg)

        sigma_og = (_gas_oil_ift_am(api, temp_f, rs_local) if options & _OPT_IFT_AM
                    else _gas_oil_ift(api, temp_f, rho_oil, rho_g))
        sigma = _interfacial_tension(p_avg, temp_f, sigma_og,
                                     mflow_o * _LB_TO_KG,
                                     mflow_w * _LB_TO_KG,
                                     mflow_g * _LB_TO_KG)

        s = {
            'p_avg': p_avg, 'temp_f': temp_f, 'temp_r': temp_r,
            'zee': zee, 'mu_g': mu_g, 'rho_g': rho_g, 'rho_l': rho_l,
            'rho_ns': rho_ns, 'v_sg': v_sg, 'v_sl': v_sl, 'v_m': v_m,
            'lambda_l': lambda_l, 'sigma': sigma, 'mu_l': mu_l,
            'diam_ft': diam_ft, 'rough_ft': rough_ft, 'area': area,
            'injection': injection, 'theta': theta,
            'mflow_g': mflow_g, 'mflow_l': mflow_l,
            'mflow_o': mflow_o, 'mflow_w': mflow_w,
            'mflow_total': mflow_total,
            'qo_loc': qo, 'ql_loc': ql, 'qw_bwpd': qw,
            'oil_vis_loc': oil_vis_seg,
            'osg': osg, 'gsg': gsg, 'tid': tid, 'rough': rough,
            'rs_est': rs_local, 'tc': tc, 'pc': pc,
            'qg_mmscfd': qg_mmscfd, 'api': api,
            'grav_mult': grav_mult, 'fric_mult': fric_mult, 'options': options,
        }

        return _gradient_parts(gradient_fn, s)

    return _march_section(thp, length, tht, bht, grad, recorder, injection)


# ============================================================================
#  Gradient Callbacks
# ============================================================================

def _gray_gradient_gas(s):
    """Gray method gradient: holdup via effective roughness, acceleration term."""
    hl = _gray_liquid_holdup(s['v_sl'], s['v_sg'], s['rho_l'], s['rho_g'],
                             s['sigma'], s['diam_ft'], s['lambda_l'])
    rho_s = s['rho_l'] * hl + s['rho_g'] * (1.0 - hl)

    eps_eff = _gray_effective_roughness(s['rough_ft'], s['sigma'], s['rho_ns'],
                                        s['v_sl'], s['v_sg'])
    eps_d = min(eps_eff / s['diam_ft'], _GRAY_EPS_D_MAX)

    # Gray (1974, API RP 14B) takes friction in the fully rough regime on the
    # effective roughness, independent of Reynolds number (public restatements:
    # Moody/Chen at Re 1e7, within 1.6% of the rough limit for eps/D >= 1e-4).
    # Gas-free liquid is outside the correlation: Serghides at the actual Re there.
    if eps_d > _DR_EPS_D_MIN:
        f_moody = 4.0 * _duns_ros_rough_fanning(eps_d)
    elif s['v_sg'] >= _GRAY_SP_LIQ_FRAC * s['v_m']:   # same liquid-only test as ke
        f_moody = 4.0 * _rough_fanning(eps_d)
    else:
        mu_l_lbfts = s['mu_l'] * _CP_TO_LBFTS
        n_re = (s['rho_ns'] * s['v_m'] * s['diam_ft'] / mu_l_lbfts
                if mu_l_lbfts > 0 else 0.0)
        f_moody = 4.0 * _serghides_fanning(n_re, eps_d)

    gm = s['mflow_total'] / s['area']
    dpdz_hydro = rho_s * math.sin(s['theta']) / _IN2_PER_FT2
    dpdz_fric = (f_moody * gm ** 2 / (2.0 * _GC * s['diam_ft'] * s['rho_ns'] * _IN2_PER_FT2)
                 if s['rho_ns'] > 0 else 0.0)
    ek = gm * s['v_sg'] / (_GC * s['p_avg'] * _IN2_PER_FT2)

    sign = -1.0 if s['injection'] else 1.0
    return dpdz_hydro, sign * dpdz_fric, ek, hl, _REGIME_NONE


@rust_accelerated('gray_fbhp_gas_rust')
def _gray_fbhp_gas(thp, api, gsg, tid, rough, length, tht, bht,
                    wsg, qg_mmscfd, cgr, qw_bwpd, oil_vis,
                    injection=False, pr=0.0, theta=math.pi / 2.0,
                  zspec=None, grav_mult=1.0, fric_mult=1.0, options=0):
    return _segment_march_gas(thp, api, gsg, tid, rough, length, tht, bht,
                              wsg, qg_mmscfd, cgr, qw_bwpd, oil_vis,
                              injection, pr, theta, _gray_gradient_gas,
                              zspec=zspec, grav_mult=grav_mult, fric_mult=fric_mult,
                              options=options)


@rust_accelerated('gray_fbhp_oil_rust')
def _gray_fbhp_oil(thp, api, gsg, tid, rough, length, tht, bht,
                    wsg, qt_stbpd, gor, wc, pb, rsb, sgsp,
                    rsb_scale=1.0, injection=False, theta=math.pi / 2.0,
                    vis_frac=1.0, rsb_frac=1.0, grav_mult=1.0, fric_mult=1.0, options=0):
    return _segment_march_oil(thp, api, gsg, tid, rough, length, tht, bht,
                              wsg, qt_stbpd, gor, wc, pb, rsb, sgsp,
                              rsb_scale, injection, theta, _gray_gradient_gas,
                              vis_frac, rsb_frac, grav_mult=grav_mult, fric_mult=fric_mult,
                              options=options)


# ============================================================================
#  4. BEGGS & BRILL VLP
# ============================================================================

_BB_SEGREGATED = 0
_BB_INTERMITTENT = 1
_BB_DISTRIBUTED = 2
_BB_TRANSITION = 3


def _bb_flow_pattern(froude, lambda_l):
    if lambda_l <= 0 or lambda_l >= 1.0:
        return _BB_DISTRIBUTED, 0.0
    l1 = _BB_L1_A * lambda_l ** _BB_L1_B
    l2 = _BB_L2_A * lambda_l ** _BB_L2_B
    l3 = _BB_L3_A * lambda_l ** _BB_L3_B
    l4 = _BB_L4_A * lambda_l ** _BB_L4_B
    # Revised Beggs & Brill flow pattern map (Brill and Beggs, Two-Phase Flow
    # in Pipes, 1991 edition):
    #   Segregated:   (lambda_l <  0.01 and Fr < L1) or (lambda_l >= 0.01 and Fr < L2)
    #   Transition:    lambda_l >= 0.01 and L2 <= Fr <= L3
    #   Intermittent: (0.01 <= lambda_l < 0.4 and L3 < Fr <= L1)
    #                 or (lambda_l >= 0.4 and L3 < Fr <= L4)
    #   Distributed:  (lambda_l < 0.4 and Fr >= L1) or (lambda_l >= 0.4 and Fr > L4)
    if (lambda_l < 0.01 and froude < l1) or (lambda_l >= 0.01 and froude < l2):
        return _BB_SEGREGATED, 0.0
    if lambda_l >= 0.01 and l2 <= froude <= l3:
        a = (l3 - froude) / (l3 - l2) if l3 > l2 else 0.5
        return _BB_TRANSITION, _clamp(a, 0.0, 1.0)
    if ((0.01 <= lambda_l < 0.4 and l3 < froude <= l1) or
            (lambda_l >= 0.4 and l3 < froude <= l4)):
        return _BB_INTERMITTENT, 0.0
    if (lambda_l < 0.4 and froude >= l1) or (lambda_l >= 0.4 and froude > l4):
        return _BB_DISTRIBUTED, 0.0
    return _BB_INTERMITTENT, 0.0


def _bb_horizontal_holdup(lambda_l, froude, pattern):
    if lambda_l <= 0:
        return 0.0
    if lambda_l >= 1.0:
        return 1.0
    if froude <= 0:
        return lambda_l
    if pattern == _BB_SEGREGATED:
        a, b, c = _BB_HL_SEG
        hl0 = a * lambda_l ** b / froude ** c
    elif pattern == _BB_INTERMITTENT:
        a, b, c = _BB_HL_INT
        hl0 = a * lambda_l ** b / froude ** c
    elif pattern == _BB_DISTRIBUTED:
        a, b, c = _BB_HL_DIS
        hl0 = a * lambda_l ** b / froude ** c
    else:
        hl0 = lambda_l
    return max(hl0, lambda_l)


def _bb_inclination_correction(hl0, lambda_l, n_lv, froude, pattern,
                                theta=math.pi / 2.0, downhill=False):
    """Beggs & Brill (1973) holdup at an angle, Eq. 11 and Table 1.

    hl0 is the horizontal holdup, already held at or above no-slip as Eq. 11
    requires. The paper has no 0.924 factor (see _BB_PAYNE); here it multiplies
    the corrected holdup uphill, and the result is held between no-slip and 1.
    Downhill (flow down the pipe, e.g. injection) uses the
    single downhill C set for every pattern with a negative angle and no
    factor, and the result is bounded to [0, 1] only: downhill holdup below
    no-slip is physical (Eq. 11).
    """
    if lambda_l <= 0 or lambda_l >= 1.0:
        return hl0
    payne = 1.0 if downhill else _BB_PAYNE
    if downhill:
        e_p, f_p, g_p, h_p = _BB_IC_DOWN
        theta = -abs(theta)
    elif pattern == _BB_SEGREGATED:
        e_p, f_p, g_p, h_p = _BB_IC_SEG
    elif pattern == _BB_INTERMITTENT:
        e_p, f_p, g_p, h_p = _BB_IC_INT
    else:  # distributed: C = 0
        return max(payne * hl0, lambda_l)
    arg = (e_p * lambda_l ** f_p *
           max(n_lv, 1e-10) ** g_p *
           max(froude, 1e-10) ** h_p)
    c_corr = (1.0 - lambda_l) * math.log(arg) if arg > 0 else 0.0
    c_corr = max(c_corr, 0.0)
    sin18 = math.sin(1.8 * theta)
    psi = 1.0 + c_corr * (sin18 - 0.333 * sin18 ** 3)
    return _clamp(payne * hl0 * psi, 0.0 if downhill else lambda_l, 1.0)


def _bb_two_phase_friction(f_ns, lambda_l, hl_theta):
    if hl_theta <= 0:
        return f_ns
    y = lambda_l / (hl_theta ** 2)
    if y <= 0 or y == 1.0:
        s = 0.0
    elif 1.0 < y < 1.2:
        s = math.log(2.2 * y - 1.2)
    else:
        ln_y = math.log(y)
        denom = (_BB_SF_C0 + _BB_SF_C1 * ln_y + _BB_SF_C2 * ln_y ** 2 +
                 _BB_SF_C3 * ln_y ** 4)
        s = ln_y / denom if abs(denom) >= 1e-6 else 0.0
    s = _clamp(s, _BB_SF_LO, _BB_SF_HI)
    return f_ns * math.exp(s)


def _bb_gradient_gas(s):
    """Beggs & Brill gradient: flow pattern map, Payne correction, two-phase friction."""
    froude = s['v_m'] ** 2 / (_G_FT * s['diam_ft'])
    pattern, trans_a = _bb_flow_pattern(froude, s['lambda_l'])

    # Injection flows down the tubing: Beggs-Brill's downhill set
    down = s['injection']

    # Liquid velocity number NLV = 1.938 * vsl * (rho_l/sigma)^0.25 with sigma
    # in dyne/cm (Beggs and Brill 1973; same form and units as Hagedorn-Brown)
    n_lv = (_DG_VEL * s['v_sl'] * (s['rho_l'] / s['sigma']) ** 0.25
            if s['sigma'] > 0 else 0.0)

    def holdup(regime):
        hl0 = _bb_horizontal_holdup(s['lambda_l'], froude, regime)
        return _bb_inclination_correction(hl0, s['lambda_l'], n_lv, froude, regime,
                                          theta=s['theta'], downhill=down)

    if pattern == _BB_TRANSITION:
        hl_theta = (trans_a * holdup(_BB_SEGREGATED)
                    + (1.0 - trans_a) * holdup(_BB_INTERMITTENT))
    else:
        hl_theta = holdup(pattern)

    hl_theta = _clamp(hl_theta, 0.0 if down else s['lambda_l'], 1.0)
    rho_s = s['rho_l'] * hl_theta + s['rho_g'] * (1.0 - hl_theta)

    mu_ns = s['mu_l'] * s['lambda_l'] + s['mu_g'] * (1.0 - s['lambda_l'])
    mu_ns_lbfts = mu_ns * _CP_TO_LBFTS
    n_re = (s['rho_ns'] * s['v_m'] * s['diam_ft'] / mu_ns_lbfts
            if mu_ns_lbfts > 0 else 0.0)

    eps_d = s['rough_ft'] / s['diam_ft']
    f_ns = _serghides_fanning(n_re, eps_d)
    f_tp = _bb_two_phase_friction(f_ns, s['lambda_l'], hl_theta)

    dpdz_hydro = rho_s * math.sin(s['theta']) / _IN2_PER_FT2
    dpdz_fric = (4.0 * f_tp * s['rho_ns'] * s['v_m'] ** 2 /
                 (2.0 * _GC * s['diam_ft'] * _IN2_PER_FT2) if s['rho_ns'] > 0 else 0.0)
    ek = rho_s * s['v_m'] * s['v_sg'] / (_GC * s['p_avg'] * _IN2_PER_FT2)

    sign = -1.0 if s['injection'] else 1.0
    return dpdz_hydro, sign * dpdz_fric, ek, hl_theta, pattern


@rust_accelerated('bb_fbhp_gas_rust')
def _bb_core_gas(thp, api, gsg, tid, rough, length, tht, bht,
                 wsg, qg_mmscfd, cgr, qw_bwpd, oil_vis,
                 injection=False, pr=0.0, theta=math.pi / 2.0,
                 zspec=None, grav_mult=1.0, fric_mult=1.0, options=0):
    """Beggs & Brill core for gas wells."""
    return _segment_march_gas(thp, api, gsg, tid, rough, length, tht, bht,
                              wsg, qg_mmscfd, cgr, qw_bwpd, oil_vis,
                              injection, pr, theta, _bb_gradient_gas,
                              zspec=zspec, grav_mult=grav_mult, fric_mult=fric_mult,
                              options=options)


@rust_accelerated('bb_fbhp_oil_rust')
def _bb_core_oil(thp, api, gsg, tid, rough, length, tht, bht,
                 wsg, qt_stbpd, gor, wc, pb, rsb, sgsp,
                 rsb_scale=1.0, injection=False, theta=math.pi / 2.0,
                 vis_frac=1.0, rsb_frac=1.0, grav_mult=1.0, fric_mult=1.0, options=0):
    """Beggs & Brill core for oil wells."""
    return _segment_march_oil(thp, api, gsg, tid, rough, length, tht, bht,
                              wsg, qt_stbpd, gor, wc, pb, rsb, sgsp,
                              rsb_scale, injection, theta, _bb_gradient_gas,
                              vis_frac, rsb_frac, grav_mult=grav_mult, fric_mult=fric_mult,
                              options=options)


# ============================================================================
#  Method Dispatch Dictionaries
# ============================================================================

_GAS_METHOD_DIC = {
    "HB": _hb_fbhp_gas,
    "WG": _wg_fbhp_gas,
    "GRAY": _gray_fbhp_gas,
    "BB": _bb_core_gas,
}

_OIL_METHOD_DIC = {
    "HB": _hb_fbhp_oil,
    "WG": _wg_fbhp_oil,
    "GRAY": _gray_fbhp_oil,
    "BB": _bb_core_oil,
}
_GRADIENT_DIC = {
    "HB": _hb_gradient_gas,
    "WG": _wg_gradient_gas,
    "GRAY": _gray_gradient_gas,
    "BB": _bb_gradient_gas,
}


@rust_accelerated('vlp_profile_gas_rust')
def _vlp_profile_gas(method, thp, api, gsg, tid, rough, length, tht, bht,
                     wsg, qg_mmscfd, cgr, qw_bwpd, oil_vis,
                     injection=False, pr=0.0, theta=math.pi / 2.0,
                     zspec=None, grav_mult=1.0, fric_mult=1.0, options=0):
    """Gas march with per-step records: returns (p_end, [record, ...], critical)
    (_record_step; critical as _march_section)."""
    rec = []
    p_end, critical = _segment_march_gas(thp, api, gsg, tid, rough, length, tht, bht,
                               wsg, qg_mmscfd, cgr, qw_bwpd, oil_vis,
                               injection, pr, theta, _GRADIENT_DIC[method],
                               zspec=zspec, grav_mult=grav_mult, fric_mult=fric_mult,
                               recorder=rec, options=options)
    return p_end, rec, critical


@rust_accelerated('vlp_profile_oil_rust')
def _vlp_profile_oil(method, thp, api, gsg, tid, rough, length, tht, bht,
                     wsg, qt_stbpd, gor, wc, pb, rsb, sgsp,
                     rsb_scale=1.0, injection=False, theta=math.pi / 2.0,
                     vis_frac=1.0, rsb_frac=1.0, grav_mult=1.0, fric_mult=1.0, options=0):
    """Oil march with per-step records: returns (p_end, [record, ...], critical)
    (_record_step; critical as _march_section)."""
    rec = []
    p_end, critical = _segment_march_oil(thp, api, gsg, tid, rough, length, tht, bht,
                               wsg, qt_stbpd, gor, wc, pb, rsb, sgsp,
                               rsb_scale, injection, theta, _GRADIENT_DIC[method],
                               vis_frac, rsb_frac, grav_mult=grav_mult, fric_mult=fric_mult,
                               recorder=rec, options=options)
    return p_end, rec, critical


# Producer critical-flow flags from fbhp go to the innermost open sink instead of a
# warning, so sweeps (fthp, operating_point, outflow_curve) can decide what to report.
_critical_sink = contextvars.ContextVar('_critical_sink', default=None)


@contextmanager
def _collect_critical():
    """Within the block, fbhp appends one entry per critical-flow call to the
    yielded list rather than warning."""
    sink = []
    token = _critical_sink.set(sink)
    try:
        yield sink
    finally:
        _critical_sink.reset(token)


def _report_critical(critical, stacklevel):
    """If critical, record a producer critical-flow march in the open sink, or warn."""
    if not critical:
        return
    sink = _critical_sink.get()
    if sink is None:
        warnings.warn(_CRITICAL_PROD_MSG, RuntimeWarning, stacklevel=stacklevel + 1)
    else:
        sink.append(True)


def _is_infeasible_march(exc):
    """True for the march's no-solution errors (critical injection, divergence)."""
    return str(exc).startswith((_CRITICAL_INJ_MSG, _DIVERGED_MSG))


def _validate_multipliers(gravity_mult, friction_mult):
    for name, val in (('gravity_mult', gravity_mult), ('friction_mult', friction_mult)):
        if not (math.isfinite(val) and val >= 0):
            raise ValueError(f"{name} must be finite and non-negative, got {val}")


# ============================================================================
#  Public API: fbhp
# ============================================================================

def _profile_result(md_profile, tvd_profile, p_profile, steps, metric):
    """fbhp(return_profile=True) result from section boundaries and march steps."""
    st = np.asarray([r[:3] + r[5:] for r in steps], dtype=float).reshape(-1, 6)
    holdup = np.asarray([r[3] for r in steps], dtype=float)
    regime = np.asarray([_REGIME_NAMES[r[4]] for r in steps], dtype=object)
    lengths = np.asarray(md_profile), np.asarray(tvd_profile), st[:, 0], st[:, 1]
    pressures = np.asarray(p_profile), st[:, 2], st[:, 3], st[:, 4], st[:, 5]
    if metric:
        lengths = tuple(a * FT_TO_M for a in lengths)
        pressures = tuple(a * PSI_TO_BAR for a in pressures)
    md_arr, tvd_arr, step_md, step_tvd = lengths
    p_arr, step_p, dp_g, dp_f, dp_a = pressures
    return NodalResult({
        'md': md_arr, 'tvd': tvd_arr, 'p': p_arr, 'bhp': p_arr[-1],
        'step_md': step_md, 'step_tvd': step_tvd, 'step_p': step_p,
        'holdup': holdup, 'regime': regime,
        'dp_gravity': dp_g, 'dp_friction': dp_f, 'dp_acceleration': dp_a,
    })


def fbhp(thp: float, completion: 'Completion', vlpmethod: str = 'WG', well_type: str = 'gas',
         gas_pvt=None, oil_pvt=None,
         qg_mmscfd: Optional[float] = None, cgr: float = 0, qw_bwpd: float = 0,
         oil_vis: float = 1.0, api: float = 45, pr: float = 0,
         qt_stbpd: float = 0, gor: float = 0, wc: float = 0,
         wsg: float = 1.07, injection: bool = False,
         gsg: float = 0.65, pb: float = 0, rsb: float = 0, sgsp: float = 0.65,
         metric: bool = False, return_profile: bool = False, qg_mscfd: float = 0,
         gravity_mult: float = 1.0, friction_mult: float = 1.0,
         iftmethod: str = 'DENS', hbcharts: str = 'CURVES',
         uusmethod: Optional[str] = None):
    """ Returns flowing bottom hole pressure (psia | barsa) using specified VLP correlation.

        thp: Tubing head pressure (psia | barsa)
        completion: Completion object describing the wellbore
        vlpmethod: VLP method - 'HB' (Hagedorn-Brown), 'WG' (Woldesemayat-Ghajar), 'GRAY', or 'BB' (Beggs & Brill)
        well_type: 'gas' or 'oil'

        Gas well parameters:
            qg_mscfd: Gas rate (Mscf/d | sm3/d)
            qg_mmscfd: Deprecated alias (MMscf/d | sm3/d); converted to qg_mscfd with a DeprecationWarning
            cgr: Condensate-gas ratio (STB/MMscf | sm3/sm3)
            qw_bwpd: Water rate (STB/d | sm3/d)
            oil_vis: Oil (condensate) viscosity (cP). Defaults to 1.0
            api: Condensate API gravity. Defaults to 45
            pr: Reservoir pressure (psia | barsa) - for condensate dropout. 0 disables

        Oil well parameters:
            qt_stbpd: Total liquid rate (STB/d | sm3/d)
            gor: Producing gas-oil ratio, all gas of the stream (scf/STB | sm3/sm3). Below rsb the oil holds only this much
            wc: Water cut (fraction 0-1)

        Common parameters:
            wsg: Water specific gravity. Defaults to 1.07. Also sets the water
                 viscosity: NaCl ppm = (wsg - 1)/0.695e-6 (McCain), then the
                 gas-free brine viscosity brine_props reports, per segment.
            injection: True for injection wells. Defaults to False
            gsg: Gas specific gravity (relative to air). Defaults to 0.65
            pb: Bubble point pressure (psia | barsa). Required for oil wells
            rsb: Solution GOR at Pb (scf/STB | sm3/sm3). Required for oil wells
            sgsp: Separator gas specific gravity. Defaults to 0.65
            metric: If True, inputs/outputs in Eclipse METRIC units. Default False.

        gas_pvt: GasPVT object. If provided for gas wells and gsg is left at its
            default, the gas specific gravity is taken from gas_pvt.sg
        oil_pvt: OilPVT object. If provided for oil wells, extracts api, sgsp, pb, rsb from it
        gravity_mult, friction_mult: Multipliers on the elevation and friction
            gradients of the flowing march, applied before the acceleration factor
            (for matching measured pressures). Default 1.0. The zero-rate static
            column is not scaled.
        iftmethod: Gas-oil interfacial tension. 'DENS' (default): dead-oil tension times
            ((rho_o - rho_g)/rho_dead)^3.85. 'AM': Abdul-Majeed & Abu Al-Soof (2000), a
            function of Rs alone, the default before 3.10.5
        hbcharts: Fits to the Hagedorn-Brown (1965) holdup charts, used by 'HB' only.
            'CURVES' (default): sums of sigmoids fitted to the 1965 charts. 'POLY': the
            polynomials of 3.10.3 and earlier
        uusmethod: Oil viscosity above Pb. 'STAN': Standing (1981). 'PF': Petrosky &
            Farshad (1995), the default before 3.10.5. Default None: that of oil_pvt when
            given, else 'STAN'
        return_profile: If True, returns a NodalResult with per-segment-boundary arrays
            ``md`` (cumulative MD), ``tvd`` (cumulative TVD), ``p`` (pressure at each
            boundary, including THP at the top and BHP at the bottom), plus per march
            step arrays ``step_md``, ``step_tvd``, ``step_p`` (at the bottom of each
            step), ``holdup`` (liquid holdup used by the method), ``regime`` (flow
            regime name where the method has one, else ''), and ``dp_gravity``,
            ``dp_friction``, ``dp_acceleration`` (pressure change over the step,
            psi | bar; they sum to the step's change). Defaults to False (scalar BHP).

        Critical (sonic) flow, Ek >= 1 on a march step: an injector raises
        RuntimeError (the rate exceeds what the tubing passes at this THP); a producer
        warns (RuntimeWarning) that THP is below the critical exit pressure and returns
        an approximate BHP. A march whose pressure falls below 1 psia raises RuntimeError.
    """
    f = _prepare_flow_inputs(
        well_type, metric, gas_pvt=gas_pvt, oil_pvt=oil_pvt,
        degf_max=max(completion.tht, completion.bht),
        thp=thp, pr=pr, qg_mscfd=_gas_rate_mscfd(qg_mscfd, qg_mmscfd, metric),
        qt_stbpd=qt_stbpd, cgr=cgr,
        qw_bwpd=qw_bwpd, gor=gor, pb=pb, rsb=rsb, api=api, sgsp=sgsp, gsg=gsg)

    validate_pe_inputs(p=f.thp)
    validate_choice(well_type, ('gas', 'oil'), 'well_type')
    _validate_rates(qg_mmscfd=f.qg_mmscfd, qt_stbpd=f.qt_stbpd, qw_bwpd=f.qw_bwpd)
    vlpmethod = validate_methods(["vlpmethod"], [vlpmethod])
    _validate_multipliers(gravity_mult, friction_mult)
    options = _method_bits(iftmethod, hbcharts, uusmethod, oil_pvt)

    if well_type == 'gas' and f.qg_mmscfd < 0.001 and (f.qw_bwpd > 0 or f.cgr > 0):
        warnings.warn(
            f"Gas rate {f.qg_mmscfd * 1000.0:.3f} Mscf/d is below the 1 Mscf/d "
            "threshold: VLP falls back to a static gas column, which ignores "
            "liquid loading from the specified water and/or condensate.",
            RuntimeWarning, stacklevel=2
        )

    def _run_section(thp_in, tid, rough, length, tht_seg, bht_seg, theta, recorder=None):
        common = dict(thp=thp_in, api=f.api, gsg=f.gsg, tid=tid, rough=rough,
                      length=length, tht=tht_seg, bht=bht_seg, wsg=wsg,
                      injection=injection, theta=theta,
                      grav_mult=gravity_mult, fric_mult=friction_mult, options=options)
        if well_type == 'gas':
            kw = dict(common, qg_mmscfd=f.qg_mmscfd, cgr=f.cgr, qw_bwpd=f.qw_bwpd,
                      oil_vis=oil_vis, pr=f.pr, zspec=f.zspec)
            if recorder is None:
                return _GAS_METHOD_DIC[vlpmethod.name](**kw)
            p_end, rec, crit = _vlp_profile_gas(vlpmethod.name, **kw)
        else:
            kw = dict(common, qt_stbpd=f.qt_stbpd, gor=f.gor, wc=wc,
                      pb=f.pb, rsb=f.rsb, sgsp=f.sgsp, rsb_scale=f.rsb_frac,
                      vis_frac=f.vis_frac, rsb_frac=f.rsb_frac)
            if recorder is None:
                return _OIL_METHOD_DIC[vlpmethod.name](**kw)
            p_end, rec, crit = _vlp_profile_oil(vlpmethod.name, **kw)
        recorder.extend(rec)
        return p_end, crit

    # Loop over wellbore segments
    # Temperature interpolated over TVD (not MD) since geothermal
    # gradient is a function of vertical depth
    total_tvd = completion.total_tvd
    tvd_traversed = 0.0
    md_traversed = 0.0
    p_current = f.thp
    md_profile = [0.0]
    tvd_profile = [0.0]
    p_profile = [f.thp]
    steps = []   # (md, tvd, p, holdup, regime, dp_gravity, dp_friction, dp_acceleration)
    critical = False   # a producer march reached Ek >= 1 (injection raises instead)

    for seg in completion.segments:
        frac_start = tvd_traversed / total_tvd if total_tvd > 0 else 0.0
        frac_end = (tvd_traversed + seg.tvd) / total_tvd if total_tvd > 0 else 1.0
        tht_seg = completion.tht + (completion.bht - completion.tht) * frac_start
        bht_seg = completion.tht + (completion.bht - completion.tht) * frac_end

        rec = [] if return_profile else None
        p_current, crit = _run_section(p_current, seg.id, seg.roughness, seg.md,
                                       tht_seg, bht_seg, seg.theta, recorder=rec)
        critical |= crit
        if return_profile:
            tvd_per_md = seg.tvd / seg.md if seg.md > 0 else 0.0
            steps.extend((md_traversed + r[0], tvd_traversed + r[0] * tvd_per_md) + tuple(r[1:])
                         for r in rec)
        tvd_traversed += seg.tvd
        md_traversed += seg.md
        md_profile.append(md_traversed)
        tvd_profile.append(tvd_traversed)
        p_profile.append(p_current)

    if not math.isfinite(p_current):
        raise RuntimeError(f"VLP calculation produced non-finite BHP: {p_current}")
    _report_critical(critical, stacklevel=2)

    if return_profile:
        return _profile_result(md_profile, tvd_profile, p_profile, steps, metric)

    if metric:
        return p_current * PSI_TO_BAR

    return p_current


# ============================================================================
#  Public API: fthp
# ============================================================================

def fthp(bhp: float, completion: 'Completion', vlpmethod: str = 'WG', well_type: str = 'gas',
         gas_pvt=None, oil_pvt=None,
         qg_mmscfd: Optional[float] = None, cgr: float = 0, qw_bwpd: float = 0,
         oil_vis: float = 1.0, api: float = 45, pr: float = 0,
         qt_stbpd: float = 0, gor: float = 0, wc: float = 0,
         wsg: float = 1.07, injection: bool = False,
         gsg: float = 0.65, pb: float = 0, rsb: float = 0, sgsp: float = 0.65,
         metric: bool = False, thp_min: Optional[float] = None,
         thp_max: Optional[float] = None, tol: float = 1e-3,
         qg_mscfd: float = 0,
         gravity_mult: float = 1.0, friction_mult: float = 1.0,
         iftmethod: str = 'DENS', hbcharts: str = 'CURVES',
         uusmethod: Optional[str] = None) -> float:
    """ Solves for tubing head pressure (psia | barsa) that produces the specified BHP
        under the given VLP correlation. Inverse of fbhp.

        bhp: Target flowing bottom hole pressure (psia | barsa)
        completion, vlpmethod, well_type, gas/oil flow parameters: same as fbhp()
            (same units as fbhp: qg_mscfd Mscf/d | sm3/d, STB/d | sm3/d, scf/STB | sm3/sm3 ...;
            qg_mmscfd is the deprecated MMscf/d alias)
        thp_min: Lower bracket for THP search (psia | barsa). Defaults to
            atmospheric (14.7 psia / 1.01325 barsa) when not supplied
        thp_max: Upper bracket for THP search (psia | barsa). Defaults to
            20,000 psia (1378.95 barsa) when not supplied
        tol: Absolute convergence tolerance on THP (psia | barsa). Default 1e-3
        gravity_mult, friction_mult: Multipliers on the elevation and friction gradients,
            passed to fbhp. Default 1.0
        metric: If True, inputs and return are in Eclipse METRIC units. Default False.

        For an injector, a trial THP at which the march chokes or diverges counts as
        too low. A producer warns only if the solved THP is below the critical exit
        pressure, not for trial THPs.
    """
    # Same conversion path as fbhp/outflow_curve/operating_point, so every
    # rate/ratio/pressure reaches the internal fbhp call in oilfield units
    f = _prepare_flow_inputs(
        well_type, metric, gas_pvt=gas_pvt, oil_pvt=oil_pvt,
        degf_max=max(completion.tht, completion.bht),
        thp=0.0, pr=pr, qg_mscfd=_gas_rate_mscfd(qg_mscfd, qg_mmscfd, metric),
        qt_stbpd=qt_stbpd, cgr=cgr,
        qw_bwpd=qw_bwpd, gor=gor, pb=pb, rsb=rsb, api=api, sgsp=sgsp, gsg=gsg)

    if metric:
        bhp_oilfield = bhp * BAR_TO_PSI
        thp_min_oilfield = 14.7 if thp_min is None else thp_min * BAR_TO_PSI
        thp_max_oilfield = 20000.0 if thp_max is None else thp_max * BAR_TO_PSI
        tol_oilfield = tol * BAR_TO_PSI
    else:
        bhp_oilfield = bhp
        thp_min_oilfield = 14.7 if thp_min is None else thp_min
        thp_max_oilfield = 20000.0 if thp_max is None else thp_max
        tol_oilfield = tol

    validate_pe_inputs(p=bhp_oilfield)
    validate_choice(well_type, ('gas', 'oil'), 'well_type')
    _validate_rates(qg_mmscfd=f.qg_mmscfd, qt_stbpd=f.qt_stbpd, qw_bwpd=f.qw_bwpd)
    vlpmethod = validate_methods(["vlpmethod"], [vlpmethod])

    def _bhp(thp_trial):
        return fbhp(thp=thp_trial, completion=completion, vlpmethod=vlpmethod,
                    well_type=well_type, gas_pvt=gas_pvt, oil_pvt=oil_pvt,
                    qg_mscfd=f.qg_mmscfd * 1000.0, cgr=f.cgr, qw_bwpd=f.qw_bwpd,
                    oil_vis=oil_vis, api=f.api, pr=f.pr,
                    qt_stbpd=f.qt_stbpd, gor=f.gor, wc=wc,
                    wsg=wsg, injection=injection,
                    gsg=f.gsg, pb=f.pb, rsb=f.rsb, sgsp=f.sgsp,
                    metric=False,
                    gravity_mult=gravity_mult, friction_mult=friction_mult, iftmethod=iftmethod,
                    hbcharts=hbcharts, uusmethod=uusmethod)

    def _err(_args, thp_trial):
        try:
            calculated_bhp = _bhp(thp_trial)
        except RuntimeError as exc:
            # An injector choked or diverged at this THP: too low a THP, so treat it
            # as zero BHP and let the bisection move up
            if not (injection and _is_infeasible_march(exc)):
                raise
            calculated_bhp = 0.0
        return calculated_bhp - bhp_oilfield

    try:
        with _collect_critical():   # trial THPs below critical are not the answer
            thp_solved = bisect_solve(None, _err, thp_min_oilfield, thp_max_oilfield,
                                      tol_oilfield, xtol=tol_oilfield)
    except (RuntimeError, ValueError) as exc:
        raise RuntimeError(
            f"fthp could not bracket THP in [{thp_min_oilfield}, {thp_max_oilfield}] psi "
            f"for target BHP {bhp_oilfield} psi: {exc}"
        )
    if not injection:
        with _collect_critical() as sink:
            _bhp(thp_solved)
        _report_critical(bool(sink), stacklevel=2)

    if metric:
        return thp_solved * PSI_TO_BAR
    return thp_solved


# ============================================================================
#  Public API: outflow_curve
# ============================================================================

def outflow_curve(thp: float, completion: 'Completion', vlpmethod: str = 'WG',
                  well_type: str = 'gas',
                  gas_pvt=None, oil_pvt=None,
                  rates=None, n_points: int = 20, max_rate: Optional[float] = None,
                  cgr: float = 0, qw_bwpd: float = 0, oil_vis: float = 1.0,
                  api: float = 45, pr: float = 0,
                  gor: float = 0, wc: float = 0,
                  wsg: float = 1.07, injection: bool = False,
                  gsg: float = 0.65, pb: float = 0, rsb: float = 0, sgsp: float = 0.65,
                  metric: bool = False, n_rates: Optional[int] = None,
                  gravity_mult: float = 1.0, friction_mult: float = 1.0,
                  iftmethod: str = 'DENS', hbcharts: str = 'CURVES',
                  uusmethod: Optional[str] = None) -> 'NodalResult':
    """ Returns VLP outflow curve as a dictionary.

        thp: Tubing head pressure (psia | barsa)
        completion: Completion object
        vlpmethod: VLP method - 'HB' (Hagedorn-Brown), 'WG' (Woldesemayat-Ghajar), 'GRAY', or 'BB' (Beggs & Brill)
        well_type: 'gas' or 'oil'
        rates: List of rates to evaluate (Mscf/d | sm3/d for gas, STB/d | sm3/d for oil). If None, auto-generated.
            Gas rates were MMscf/d before 3.8.0
        n_points: Number of rate points if rates is None. Default 20.
        n_rates: Deprecated alias for n_points (kept for backward compatibility; takes precedence if both given).
        max_rate: Maximum rate for auto-generation
        gravity_mult, friction_mult: Multipliers on the elevation and friction gradients,
            passed to fbhp. Default 1.0
        iftmethod, hbcharts, uusmethod: Method choices, passed to fbhp
        Other parameters: Same as fbhp()
        metric: If True, inputs/outputs in Eclipse METRIC units. Default False.

        Returns:
            dict with keys:
                'rate': list of flow rates (Mscf/d for gas, STB/d for oil; sm3/d if metric)
                'rates': alias for 'rate' (kept for backward compatibility)
                'bhp': list of flowing BHP values (psia; barsa if metric) at each rate
    """
    validate_choice(well_type, ('gas', 'oil'), 'well_type')
    f = _prepare_flow_inputs(
        well_type, metric, gas_pvt=gas_pvt, oil_pvt=oil_pvt,
        degf_max=max(completion.tht, completion.bht),
        thp=thp, pr=pr, cgr=cgr, qw_bwpd=qw_bwpd, gor=gor,
        pb=pb, rsb=rsb, api=api, sgsp=sgsp, gsg=gsg)

    _validate_rates(qw_bwpd=f.qw_bwpd)

    if rates is None:
        if max_rate is None:
            if metric:
                # Default max rates in metric units
                max_rate = 50000.0 * MSCF_TO_SM3 if well_type == 'gas' else 10000.0 * STB_TO_SM3
            else:
                max_rate = 50000.0 if well_type == 'gas' else 10000.0
        if metric:
            min_rate = 10.0 * MSCF_TO_SM3 if well_type == 'gas' else 1.0 * STB_TO_SM3
        else:
            min_rate = 10.0 if well_type == 'gas' else 1.0
        n = n_rates if n_rates is not None else n_points
        rates = list(np.linspace(min_rate, max_rate, n))

    def _bhp_at(rate):
        if well_type == 'gas':
            # Convert rate to Mscf/d for the internal oilfield fbhp call
            rate_mscfd = rate * SM3_TO_MSCF if metric else rate
            return fbhp(thp=f.thp, completion=completion, vlpmethod=vlpmethod,
                        well_type='gas', qg_mscfd=rate_mscfd, cgr=f.cgr,
                        qw_bwpd=f.qw_bwpd, oil_vis=oil_vis, api=f.api, pr=f.pr,
                        wsg=wsg, injection=injection, gsg=f.gsg, gas_pvt=gas_pvt,
                        gravity_mult=gravity_mult, friction_mult=friction_mult, iftmethod=iftmethod,
                        hbcharts=hbcharts, uusmethod=uusmethod)
        # Convert rate to STB/d for internal fbhp call
        rate_stbpd = rate * SM3_TO_STB if metric else rate
        return fbhp(thp=f.thp, completion=completion, vlpmethod=vlpmethod,
                    well_type='oil', qt_stbpd=rate_stbpd, gor=f.gor, wc=wc,
                    wsg=wsg, injection=injection, gsg=f.gsg,
                    pb=f.pb, rsb=f.rsb, sgsp=f.sgsp, api=f.api, oil_pvt=oil_pvt,
                    gravity_mult=gravity_mult, friction_mult=friction_mult, iftmethod=iftmethod,
                    hbcharts=hbcharts, uusmethod=uusmethod)

    with _collect_critical() as sink:
        # fbhp returns psia (called without metric=True)
        bhp_list = [_bhp_at(rate) * (PSI_TO_BAR if metric else 1.0) for rate in rates]
    if sink:
        warnings.warn(
            f"{len(sink)} of {len(rates)} outflow_curve rates reach critical (sonic) flow, "
            "Ek >= 1: THP is below the critical exit pressure there, so those BHPs are "
            "approximate (the acceleration term is capped)", RuntimeWarning, stacklevel=2)

    rates_out = list(rates)
    return NodalResult({'rate': rates_out, 'rates': rates_out, 'bhp': bhp_list})


# ============================================================================
#  Public API: ipr_curve
# ============================================================================

def _saturated_ipr(j_pi, pr, pb, pwf, denom, lin, quad):
    """Linear inflow J (pr - pwf) above pb joined, with continuous slope, to the
    normalised curve 1 - lin x - quad x^2 (x = pwf/pb) below it (Vogel 1968 for oil,
    Wiggins 1994 for water). A reservoir at or below pb uses the curve throughout."""
    if pr > pb:
        q = j_pi * (pr - max(pwf, pb))
        if pwf < pb:
            x = pwf / pb
            q += j_pi * pb / denom * (1.0 - lin * x - quad * x * x)
        return q
    x = pwf / pr
    return j_pi * pr / denom * (1.0 - lin * x - quad * x * x)


def _oil_ipr_rates(pwf_list, pr, degf, k, h, re, rw, S, oil_pvt, bo, uo, wc,
                   water_ipr='wiggins'):
    """Oil-well inflow (STB/d, oilfield) at each pwf: (total liquid, local water cut).

    Oil: Darcy above Pb and Vogel below it when oil_pvt gives a bubble point, simple
    Darcy otherwise. Water: its productivity is wc/(1 - wc) times the oil's, so wc is
    the water cut at small drawdown. 'wiggins' gives water the Wiggins (1994) curve
    below Pb (water holds its mobility better than oil once gas is free, so the water
    cut rises with drawdown); 'fixed' keeps the water cut at wc at every pwf (water
    shares the oil curve). Both are the same above Pb and without a bubble point.
    """
    if oil_pvt is not None:
        pb = oil_pvt.pb
        rs_pr = oil_pvt.rs(pr, degf)
        bo_pr = oil_pvt.bo(pr, degf, rs=rs_pr)
        uo_pr = oil_pvt.viscosity(pr, degf, rs=rs_pr)
    else:
        pb = 0.0  # No bubble point specified - all Darcy
        bo_pr = bo
        uo_pr = uo

    J = _DARCY_K * k * h / (uo_pr * bo_pr * (np.log(re / rw) + S - _DIETZ_CORR))
    wor = wc / (1.0 - wc)
    rates, wcs = [], []
    for pwf in pwf_list:
        qo = _saturated_ipr(J, pr, pb, pwf, _VOGEL_AOF_DENOM, _VOGEL_LIN, _VOGEL_QUAD)
        if water_ipr == 'wiggins':
            qw = _saturated_ipr(J * wor, pr, pb, pwf, _WIGGINS_W_AOF_DENOM,
                                _WIGGINS_W_LIN, _WIGGINS_W_QUAD)
        else:
            qw = qo * wor
        q = qo + qw
        rates.append(q)
        wcs.append(qw / q if q > 0 else wc)
    return rates, wcs


def _ipr_rates(reservoir, well_type, pwf_list, gas_pvt, oil_pvt, wc, bo, uo, gsg,
               water_ipr='wiggins'):
    """Inflow at each pwf (psia): (rates, water cuts). Rates are Mscf/d gas, STB/d
    oil (total liquid) and water, oilfield; water cuts are per pwf for oil wells and
    None otherwise."""
    r = reservoir
    if well_type == 'gas':
        # A GasPVT brings its Z-factor and critical-property methods as well as its composition
        return [float(gas.gas_rate_radial(
                    k=r.k, h=r.h, pr=r.pr, pwf=pwf, r_w=r.rw, r_ext=r.re,
                    degf=r.degf, S=r.S, D=r.D, sg=gsg, gas_pvt=gas_pvt))
                for pwf in pwf_list], None
    if well_type == 'oil':
        return _oil_ipr_rates(pwf_list, r.pr, r.degf, r.k, r.h, r.re, r.rw, r.S,
                              oil_pvt, bo, uo, wc, water_ipr)
    # Water injectivity
    J = _DARCY_K * r.k * r.h / (uo * bo * (np.log(r.re / r.rw) + r.S - _DIETZ_CORR))
    return [J * (r.pr - pwf) for pwf in pwf_list], None


def ipr_curve(reservoir: 'Reservoir', well_type: str = 'gas',
              gas_pvt=None, oil_pvt=None,
              n_points: int = 20, min_pwf: Optional[float] = None,
              wc: float = 0, wsg: float = 1.07, bo: float = 1.2,
              uo: float = 1.0, gsg: float = 0.65,
              metric: bool = False, water_ipr: str = 'wiggins') -> 'NodalResult':
    """ Returns IPR curve as dict {'pwf': [...], 'rate': [...]}, plus 'wc' for oil wells.

        reservoir: Reservoir object (constructed with matching metric flag)
        well_type: 'gas', 'oil', or 'water'
        gas_pvt: GasPVT object (required for gas wells if not using defaults)
        oil_pvt: OilPVT object (optional for oil wells)
        n_points: Number of pressure points
        min_pwf: Minimum flowing BHP (psia | barsa). Defaults to 14.7 psia (1.01325 barsa)
        wc: Water cut (fraction 0-1) at small drawdown. For oil wells 'rate' is total
            liquid, the quantity fbhp/operating_point take as qt_stbpd: the oil inflow
            (Darcy above Pb, Vogel below) plus water with wc/(1 - wc) times the oil
            productivity. Must be < 1
        water_ipr: Water inflow below Pb for oil wells with oil_pvt. 'wiggins' (default):
            the Wiggins (1994) three-phase water IPR, so the water cut rises with
            drawdown below Pb (returned per point as 'wc'). 'fixed': water cut wc at
            every pwf (the behaviour before 3.10.5). Same above Pb and without oil_pvt
        wsg: Water specific gravity (accepted for signature compatibility; not used
            by the IPR)
        bo: Oil FVF (rb/stb | rm3/sm3). Used for oil/water wells if oil_pvt not provided
        uo: Oil viscosity (cP). Used for oil/water wells if oil_pvt not provided
        gsg: Gas specific gravity. Used if gas_pvt not provided
        metric: If True, inputs/outputs in Eclipse METRIC units. Default False.
    """
    validate_choice(well_type, ('gas', 'oil', 'water'), 'well_type')
    validate_choice(water_ipr, _WATER_IPR_MODELS, 'water_ipr')
    if well_type == 'oil' and not 0.0 <= wc < 1.0:
        raise ValueError(f"wc must be in [0, 1) for oil wells, got {wc} "
                         "(use well_type='water' for a water-only inflow)")
    if min_pwf is None:
        min_pwf = 1.01325 if metric else 14.7
    if metric:
        min_pwf = min_pwf * BAR_TO_PSI

    # Reservoir stores oilfield units internally (converted in constructor)
    pwf_list = list(np.linspace(min_pwf, reservoir.pr, n_points))
    rate_list, wc_list = _ipr_rates(reservoir, well_type, pwf_list, gas_pvt, oil_pvt, wc, bo,
                                    uo, gsg, water_ipr)

    # Convert outputs to metric if requested
    if metric:
        pwf_list = [p * PSI_TO_BAR for p in pwf_list]
        if well_type == 'gas':
            rate_list = [r * MSCF_TO_SM3 for r in rate_list]  # Mscf/d -> sm3/d
        elif well_type in ('oil', 'water'):
            rate_list = [r * STB_TO_SM3 for r in rate_list]  # STB/d -> sm3/d

    out = {'pwf': pwf_list, 'rate': rate_list}
    if wc_list is not None:
        out['wc'] = wc_list
    return NodalResult(out)


# ============================================================================
#  Public API: operating_point
# ============================================================================

def operating_point(thp: float, completion: 'Completion', reservoir: 'Reservoir',
                    vlpmethod: str = 'WG', well_type: str = 'gas',
                    gas_pvt=None, oil_pvt=None,
                    cgr: float = 0, qw_bwpd: float = 0, oil_vis: float = 1.0,
                    api: float = 45,
                    gor: float = 0, wc: float = 0,
                    wsg: float = 1.07, injection: bool = False,
                    gsg: float = 0.65, pb: float = 0, rsb: float = 0, sgsp: float = 0.65,
                    bo: float = 1.2, uo: float = 1.0,
                    n_points: int = 25,
                    metric: bool = False,
                    gravity_mult: float = 1.0, friction_mult: float = 1.0,
                    water_ipr: str = 'wiggins',
                    iftmethod: str = 'DENS', hbcharts: str = 'CURVES',
                    uusmethod: Optional[str] = None) -> 'NodalResult':
    """ Returns operating point as dict with 'rate', 'bhp', 'vlp', 'ipr', 'converged'.

        Finds intersection of VLP outflow curve and IPR inflow curve via bisection.

        thp: Tubing head pressure (psia | barsa)
        completion: Completion object
        reservoir: Reservoir object (constructed with matching metric flag)
        vlpmethod: VLP method - 'HB' (Hagedorn-Brown), 'WG' (Woldesemayat-Ghajar), 'GRAY', or 'BB' (Beggs & Brill)
        well_type: 'gas' or 'oil'
        injection: True for an injector. The flow in the reservoir is reversed as well as
            that in the tubing: the well takes fluid at a pwf above reservoir pressure.
            Rates are positive. Gas follows the producer's relation with the
            pseudopressure difference m(pwf) - m(pr) and the same Darcy and non-Darcy
            terms. Liquid (well_type 'oil') follows J (pwf - pr), one phase at any
            pressure: uo and bo are those of the injected liquid, or come from oil_pvt at
            reservoir pressure. For a water injector give wc=1 and the water's uo and bo,
            without oil_pvt. wc and gor describe the stream in the tubing and do not
            change the inflow; water_ipr is not used. Defaults to False.
        gravity_mult, friction_mult: Multipliers on the elevation and friction gradients,
            passed to fbhp. Default 1.0
        wc, water_ipr: Oil wells. wc is the water cut at small drawdown; with the
            default water_ipr='wiggins' the inflow water cut rises with drawdown below
            Pb (see ipr_curve), and the VLP at each trial point uses the inflow's water
            cut there, so the returned 'vlp' curve follows the inflow's water cut rate
            by rate. water_ipr='fixed' holds wc at every pwf (fixed-wc VLP and IPR)
        iftmethod, hbcharts, uusmethod: Method choices, passed to fbhp. The inflow takes
            its oil viscosity method from oil_pvt
        Other parameters: Same as fbhp() and ipr_curve()
        metric: If True, inputs/outputs in Eclipse METRIC units. Default False.

        Returns:
            rate: Operating rate (Mscf/d | sm3/d for gas, STB/d | sm3/d for oil; gas was MMscf/d before 3.8.0)
            bhp: Operating BHP (psia | barsa)
            vlp: VLP outflow curve dict
            ipr: IPR inflow curve dict
            converged: True if a VLP/IPR intersection was found; False if there is none and
                the result is a fallback (rate=0, bhp=pr) with a RuntimeWarning: the
                producer does not flow, or the injector takes nothing, at this THP.
            wc: Oil wells only, the water cut at the operating point (the wc given, for an
                injector).
            stable: True when the operating point is a stable natural-flow point (the
                VLP rises faster with rate than the IPR, d(VLP - IPR)/dq > 0), False
                when it is not, None when no point was found. Always None for an
                injector: natural flow does not apply.
            crossings: Every VLP/IPR intersection found in the pwf scan, highest rate
                first, each a dict with 'rate', 'bhp' and 'stable' (same units as
                rate and bhp). A second, lower-rate crossing is the unstable point
                below which the well loads up and dies (Economides et al. 2013,
                Petroleum Production Systems, 2nd ed.; Brown 1984, Technology of
                Artificial Lift Methods Vol. 4).
    """
    validate_choice(well_type, ('gas', 'oil'), 'well_type')
    f = _prepare_flow_inputs(
        well_type, metric, gas_pvt=gas_pvt, oil_pvt=oil_pvt,
        degf_max=max(completion.tht, completion.bht),
        thp=thp, cgr=cgr, qw_bwpd=qw_bwpd, gor=gor,
        pb=pb, rsb=rsb, api=api, sgsp=sgsp, gsg=gsg)

    _validate_rates(qw_bwpd=f.qw_bwpd)

    # Reservoir stores oilfield units internally (converted in constructor)
    pr = reservoir.pr

    # VLP BHP at a rate (Mscf/d for gas, STB/d for oil; IPR and VLP share units)
    _vlp_bhp = _lift_bhp(f, completion, vlpmethod, well_type, gas_pvt, oil_pvt, pr, wc,
                         oil_vis=oil_vis, wsg=wsg, injection=injection,
                         gravity_mult=gravity_mult, friction_mult=friction_mult,
                         iftmethod=iftmethod,
                         hbcharts=hbcharts, uusmethod=uusmethod)

    if injection:
        out = _injector_operating_point(reservoir, well_type, _vlp_bhp, n_points,
                                        gas_pvt, oil_pvt, wc, bo, uo, f.gsg)
        return _operating_point_result(out, well_type, metric)

    # Get IPR curve (in oilfield units — no metric flag)
    ipr = ipr_curve(reservoir=reservoir, well_type=well_type,
                    gas_pvt=gas_pvt, oil_pvt=oil_pvt,
                    n_points=n_points, wc=wc, wsg=wsg,
                    bo=bo, uo=uo, gsg=f.gsg, water_ipr=water_ipr)

    # Find AOF (maximum rate at minimum pwf)
    aof = max(ipr['rate'])
    if aof <= 0:
        result = {'rate': 0.0, 'bhp': pr, 'vlp': {'rate': [], 'rates': [], 'bhp': []},
                  'ipr': ipr, 'converged': False, 'stable': None, 'crossings': []}
        return _operating_point_result(result, well_type, metric)

    def _ipr_points(pwfs):
        rates, wcs = _ipr_rates(reservoir, well_type, pwfs, gas_pvt, oil_pvt, wc, bo, uo,
                                f.gsg, water_ipr)
        return rates, (wcs if wcs is not None else [wc] * len(rates))

    def _ipr_rate(pwf):
        return _ipr_points([pwf])[0][0]

    def _vlp_at_pwf(pwf):
        rates, wcs = _ipr_points([pwf])
        return _vlp_bhp(rates[0], wcs[0])

    # Solve on pwf: the inflow rate (and water cut) is evaluated directly at each trial
    # pwf, so the residual VLP_BHP(q_IPR(pwf)) - pwf carries no interpolation error.
    def _err(_args, pwf):
        if _ipr_rate(pwf) <= 0:
            return -1.0  # At zero rate, VLP BHP < IPR BHP (Pr)
        return _vlp_at_pwf(pwf) - pwf

    # VLP curves for oil wells can be non-monotonic at very low rates (spurious
    # near-shut-in high BHP from holdup correlations), so a naive bisect over the
    # whole range may miss the true crossing. Scan pwf first and take the sign
    # change at the lowest pwf (highest rate), the physical operating point.
    min_rate = 100.0 if well_type == 'gas' else 1.0
    max_rate_search = aof * 0.999

    converged = True
    scan_pwfs = list(np.linspace(14.7, pr, max(n_points, 25)))[:-1]
    scan_rates, scan_wcs = _ipr_points(scan_pwfs)
    scan = [(pw, q, w) for pw, q, w in zip(scan_pwfs, scan_rates, scan_wcs) if q >= min_rate]

    def _scan_err(pw, q, w):
        try:
            return _vlp_bhp(q, w) - pw
        except RuntimeError as exc:   # diverged: no VLP point
            if not _is_infeasible_march(exc):
                raise
            return float('nan')       # nan never forms a sign-change bracket

    with _collect_critical():   # scan and trial points are not the operating point
        scan_errs = [_scan_err(pw, q, w) for pw, q, w in scan]

    # err = VLP(q(pwf)) - pwf. Rate falls as pwf rises, so a + to - change with
    # rising pwf is d(VLP - IPR)/dq > 0: the stable crossing. Lowest pwf first.
    crossings = _vlp_ipr_crossings(scan, scan_errs, _err, _ipr_rate, pr, min_rate)

    # The operating point is the crossing at the lowest pwf (highest rate)
    if crossings and crossings[0][2] == 0:
        op_rate, op_stable, op_pwf = crossings[0][0], crossings[0][1], crossings[0][3]
    else:
        op_rate, op_stable, op_pwf = 0.0, None, pr
        converged = False
        _warn_no_crossing()

    # Calculate operating BHP
    op_bhp = _vlp_at_pwf(op_pwf) if op_rate > 0 else pr
    with _collect_critical():   # only the operating point reports critical flow
        cross_out = [{'rate': q, 'bhp': (op_bhp if k == 0 and converged else _vlp_at_pwf(pw)),
                      'stable': st} for q, st, k, pw in crossings if q > 0]

    # VLP curve for output (Mscf/d for gas, STB/d for oil)
    vlp_max = max_rate_search
    vlp_min = 100.0 if well_type == 'gas' else 1.0
    vlp_rates = list(np.linspace(vlp_min, vlp_max, n_points))
    # Oil: each VLP point at the inflow's water cut at that rate (varies with drawdown
    # under the Wiggins water IPR; constant otherwise). Gas: the plain outflow curve.
    if well_type == 'oil':
        vlp = _vlp_along_inflow_wc(vlp_rates, _ipr_points, pr, _vlp_bhp)
    else:
        vlp = outflow_curve(thp=f.thp, completion=completion, vlpmethod=vlpmethod,
                            well_type=well_type, rates=vlp_rates,
                            cgr=f.cgr, qw_bwpd=f.qw_bwpd, oil_vis=oil_vis, api=f.api,
                            pr=pr, wsg=wsg, gsg=f.gsg,
                            gas_pvt=gas_pvt, gravity_mult=gravity_mult,
                            friction_mult=friction_mult, iftmethod=iftmethod,
                            hbcharts=hbcharts, uusmethod=uusmethod)

    out = {'rate': op_rate, 'bhp': op_bhp, 'vlp': vlp, 'ipr': ipr,
           'converged': converged, 'stable': op_stable, 'crossings': cross_out}
    if well_type == 'oil':
        out['wc'] = _ipr_points([op_pwf])[1][0]
    return _operating_point_result(out, well_type, metric)


def _lift_bhp(f, completion, vlpmethod, well_type, gas_pvt, oil_pvt, pr, wc, oil_vis, **common):
    """fbhp (psia) as a function of rate (Mscf/d gas, STB/d oil) and, for oil, water cut."""
    common.update(thp=f.thp, completion=completion, vlpmethod=vlpmethod, gsg=f.gsg, api=f.api)

    def gas_bhp(rate, wc_loc=wc):
        return fbhp(well_type='gas', qg_mscfd=rate, cgr=f.cgr, qw_bwpd=f.qw_bwpd,
                    oil_vis=oil_vis, pr=pr, gas_pvt=gas_pvt, **common)

    def oil_bhp(rate, wc_loc=wc):
        return fbhp(well_type='oil', qt_stbpd=rate, gor=f.gor, wc=wc_loc, pb=f.pb,
                    rsb=f.rsb, sgsp=f.sgsp, oil_pvt=oil_pvt, **common)
    return gas_bhp if well_type == 'gas' else oil_bhp


def _operating_point_result(out, well_type, metric):
    """operating_point's result from a dict in oilfield units, converted if metric."""
    if metric:
        out['bhp'] = out['bhp'] * PSI_TO_BAR
        out['rate'] = out['rate'] * (MSCF_TO_SM3 if well_type == 'gas' else STB_TO_SM3)
        out['vlp'] = _convert_vlp_to_metric(out['vlp'], well_type)
        out['ipr'] = _convert_ipr_to_metric(out['ipr'], well_type)
        out['crossings'] = _convert_crossings_to_metric(out['crossings'], well_type)
    return NodalResult(out)


def _vlp_ipr_crossings(scan, scan_errs, err_fn, ipr_rate, pr, min_rate):
    """Every VLP/IPR crossing of a producer, highest rate first.

    scan is [(pwf, ...)] in rising pwf and scan_errs the VLP - pwf residuals there. The
    search goes on from the last scan point to the pwf at which the inflow is min_rate,
    and finds two crossings between two scan points as well (see _crossings). A residual
    going + to - with rising pwf means d(VLP - IPR)/dq > 0 at the crossing, the stable
    case (Economides et al. 2013; Brown 1984). Returns (rate, stable, bracket index, pwf)
    tuples.
    """
    if not scan:
        return []
    lo, hi = scan[-1][0], pr
    for _ in range(40):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if ipr_rate(mid) >= min_rate else (lo, mid)

    def residual(pwf):
        try:
            return float(err_fn(None, pwf))
        except (RuntimeError, ValueError):   # no VLP point there
            return float('nan')

    with _collect_critical():
        roots = _crossings([(p[0], e) for p, e in zip(scan, scan_errs)], (lo, pr), residual)
    return [(float(ipr_rate(x)), falling, k, x) for x, falling, k in roots]


def _warn_no_crossing():
    """operating_point's warning for a producer whose curves do not meet."""
    warnings.warn(
        "operating_point: the lift curve meets the inflow curve at no rate, so the "
        "well does not flow at this wellhead pressure; the result has rate 0, bhp at "
        "reservoir pressure and converged False",
        RuntimeWarning, stacklevel=3)


# Lowest rate of an injector's search (Mscf/d gas, STB/d oil). Below 1 Mscf/d fbhp takes a
# static column of gas, without the water and condensate of the stream.
_INJ_MIN_RATE = 1.0


def _injection_inflow(reservoir, well_type, gas_pvt, oil_pvt, wc, bo, uo, gsg):
    """Injection rate (positive, Mscf/d gas or STB/d liquid) as a function of pwf (psia).

    Gas: the producer's relation with the flow reversed, a q + b q^2 = m(pwf) - m(pr).
    Liquid: J (pwf - pr), one phase at the viscosity and FVF of the injected liquid. Vogel
    and Wiggins describe gas coming out of solution as pwf falls and do not apply.
    """
    if well_type == 'oil':
        if not 0.0 <= wc <= 1.0:
            raise ValueError(f"wc must be in [0, 1] for an injector, got {wc}")
        if oil_pvt is not None:
            if wc == 1.0:
                raise ValueError("an injector at wc=1 takes water only: give the water's uo "
                                 "and bo and leave oil_pvt out")
            rs = oil_pvt.rs(reservoir.pr, reservoir.degf)
            bo = oil_pvt.bo(reservoir.pr, reservoir.degf, rs=rs)
            uo = oil_pvt.viscosity(reservoir.pr, reservoir.degf, rs=rs)
    phase = 'gas' if well_type == 'gas' else 'water'   # 'water': J (pr - pwf) on bo and uo

    def rate(pwf):
        rates, _ = _ipr_rates(reservoir, phase, [pwf], gas_pvt, None, 0.0, bo, uo, gsg)
        return 0.0 - float(rates[0])   # inflow of a producer is positive
    return rate


def _nan_where_infeasible(vlp_bhp):
    """vlp_bhp with NaN where the march has no answer (critical flow, divergence)."""
    def bhp_at(rate):
        try:
            return float(vlp_bhp(rate))
        except RuntimeError as exc:
            if not _is_infeasible_march(exc):
                raise
            return float('nan')
    return bhp_at


def _injection_range(pr, inflow, residual, bhp_min_rate):
    """(lowest, highest) pwf of an injector's search, None where the well takes less than
    _INJ_MIN_RATE at the highest.

    Friction lowers the BHP as the rate rises, so the BHP at the lowest rate bounds the
    crossing. Where the BHP rises with rate instead (gas carried down in a liquid) the
    range is widened until the BHP falls short of pwf.
    """
    top = pr + 1.02 * (bhp_min_rate - pr) if bhp_min_rate > pr else 1.5 * pr
    for _ in range(12):
        if not residual(top) >= 0:   # below zero, or no VLP point
            break
        top = pr + 2.0 * (top - pr)
    if inflow(top) < _INJ_MIN_RATE:
        return None, top
    lo, hi = pr, top
    for _ in range(60):
        mid = (lo + hi) / 2
        lo, hi = (lo, mid) if inflow(mid) >= _INJ_MIN_RATE else (mid, hi)
    return hi, top


def _to_critical_rate(scan, residual):
    """The scan up to its first point without a VLP value, and one more at the highest pwf
    that has one (within 1e-4 psi): the most the tubing passes at this THP."""
    k = next((i for i, (_, e) in enumerate(scan) if math.isnan(e)), None)
    if not k:   # every point has a value, or the first has none
        return scan if k is None else []
    lo, hi = scan[k - 1], scan[k][0]
    while hi - lo[0] > 1e-4:
        mid = (lo[0] + hi) / 2
        e = residual(mid)
        if math.isnan(e):
            hi = mid
        else:
            lo = (mid, e)
    return scan[:k] + ([lo] if lo[0] > scan[k - 1][0] else [])


def _warn_no_injection(choked):
    """operating_point's warning for an injector whose curves do not meet."""
    why = ("the tubing reaches critical flow at a lower rate than the reservoir would take, so "
           "there is no operating point" if choked else
           "the lift curve meets the injection inflow at no rate, so the well takes no injection")
    warnings.warn(
        f"operating_point: {why} at this wellhead pressure; the result has rate 0, bhp at "
        "reservoir pressure and converged False", RuntimeWarning, stacklevel=4)


def _injection_curves(pr, top, passed, inflow, bhp_at, n_points):
    """The 'vlp' and 'ipr' of an injector's result: the inflow from reservoir pressure to
    top, the lift curve over the rates the tubing passes there."""
    pwfs = [float(p) for p in np.linspace(pr, top, n_points)]
    rates = []
    if passed:
        rates = [float(q) for q in np.linspace(_INJ_MIN_RATE, inflow(passed[-1][0]), n_points)]
    return ({'rate': rates, 'rates': rates, 'bhp': [bhp_at(q) for q in rates]},
            {'pwf': pwfs, 'rate': [inflow(p) for p in pwfs]})


def _injector_operating_point(reservoir, well_type, vlp_bhp, n_points, gas_pvt, oil_pvt,
                              wc, bo, uo, gsg):
    """operating_point for an injector, in oilfield units: where the lift curve meets the
    injection inflow at a pwf above reservoir pressure."""
    pr = reservoir.pr
    inflow = _injection_inflow(reservoir, well_type, gas_pvt, oil_pvt, wc, bo, uo, gsg)

    bhp_at = _nan_where_infeasible(vlp_bhp)

    def residual(pwf):
        return bhp_at(inflow(pwf)) - pwf

    low, top = _injection_range(pr, inflow, residual, bhp_at(_INJ_MIN_RATE))
    scan = []
    if low is not None:
        scan = [(float(p), residual(p)) for p in np.linspace(low, top, max(n_points, 25))]
    passed = _to_critical_rate(scan, residual)
    roots = _crossings(passed, None, residual)[::-1]   # highest pwf, so highest rate, first
    cross = [{'rate': inflow(x), 'bhp': bhp_at(inflow(x)), 'stable': None} for x, _, _ in roots]
    if not cross:
        _warn_no_injection(choked=bool(passed) and len(passed) != len(scan) and passed[-1][1] > 0)

    vlp, ipr = _injection_curves(pr, top, passed, inflow, bhp_at, n_points)
    out = {'rate': 0.0, 'bhp': pr, 'vlp': vlp, 'ipr': ipr, 'converged': bool(cross),
           'stable': None, 'crossings': cross}
    if cross:
        out.update(rate=cross[0]['rate'], bhp=cross[0]['bhp'])
    if well_type == 'oil':
        out['wc'] = wc
        ipr['wc'] = [wc] * n_points
    return out


def _vlp_along_inflow_wc(rates, ipr_points, pr, vlp_bhp):
    """VLP BHP (psia) at each oil rate, at the water cut the inflow has at that rate
    (water cut varies with drawdown under the Wiggins water IPR). The water cut is
    interpolated in rate on a 200-point inflow table."""
    pwfs = list(np.linspace(14.7, pr, 200))
    q_tab, wc_tab = ipr_points(pwfs)
    if max(wc_tab) - min(wc_tab) < 1e-15:   # fixed water cut: no interpolation
        q_tab, wc_tab = [0.0, 1.0], [wc_tab[0]] * 2
    order = np.argsort(q_tab)
    q_s, wc_s = np.asarray(q_tab)[order], np.asarray(wc_tab)[order]
    with _collect_critical() as sink:
        bhps = [vlp_bhp(q, float(np.interp(q, q_s, wc_s))) for q in rates]
    if sink:
        warnings.warn(
            f"{len(sink)} of {len(rates)} outflow_curve rates reach critical (sonic) flow, "
            "Ek >= 1: THP is below the critical exit pressure there, so those BHPs are "
            "approximate (the acceleration term is capped)", RuntimeWarning, stacklevel=3)
    rates_out = list(rates)
    return {'rate': rates_out, 'rates': rates_out, 'bhp': bhps}


def _convert_crossings_to_metric(crossings, well_type):
    """Convert operating_point crossings from oilfield to metric units."""
    q_conv = MSCF_TO_SM3 if well_type == 'gas' else STB_TO_SM3
    return [{'rate': c['rate'] * q_conv, 'bhp': c['bhp'] * PSI_TO_BAR,
             'stable': c['stable']} for c in crossings]


def _convert_vlp_to_metric(vlp, well_type):
    """Convert VLP outflow curve dict from oilfield to metric units."""
    if well_type == 'gas':
        rates = [r * MSCF_TO_SM3 for r in vlp['rate']]  # Mscf/d -> sm3/d
    else:
        rates = [r * STB_TO_SM3 for r in vlp['rate']]  # STB/d -> sm3/d
    bhps = [b * PSI_TO_BAR for b in vlp['bhp']]  # psia -> barsa
    return {'rate': rates, 'rates': rates, 'bhp': bhps}


def _convert_ipr_to_metric(ipr, well_type):
    """Convert IPR curve dict from oilfield to metric units."""
    pwfs = [p * PSI_TO_BAR for p in ipr['pwf']]  # psia -> barsa
    if well_type == 'gas':
        rates = [r * MSCF_TO_SM3 for r in ipr['rate']]  # Mscf/d -> sm3/d
    else:
        rates = [r * STB_TO_SM3 for r in ipr['rate']]  # STB/d -> sm3/d
    return {'pwf': pwfs, 'rate': rates}
