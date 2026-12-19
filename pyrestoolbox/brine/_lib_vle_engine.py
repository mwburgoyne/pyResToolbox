"""
Unified VLE Engine for Multi-Gas Phase Equilibria
==================================================
Handles H2O + any combination of H2, CO2, N2, H2S, CH4, C2H6, C3H8, nC4H10,
iC4H10, iC5H12, nC5H12, nC6H14, nC7H16, nC8H18, nC10H22 with salting-out support.

SOLUTION SCHEME (confirmed by Curtis Whitson, Feb 2026):
Two independent full-mixture flashes using Rachford-Rice:
  Flash 1: All gas-water BIPs = kij_AQ → take AQUEOUS phase (gas solubilities)
  Flash 2: All gas-water BIPs = kij_NA → take NON-AQUEOUS phase (water content)
  True K-values: K_i = y_i(Flash 2) / x_i(Flash 1)

Gas-gas BIPs from literature are used in both flashes.

For DILUTE systems (H2, natural gas), the binary decomposition + Henry's law
gives equivalent results (tested: <0.4% for H2 in 90/10 H2/CH4 mix).
For CONCENTRATED systems (acid gas), the full multi-component flash is needed.

SALINITY: Three approaches supported:
  - Gamma-phi (RECOMMENDED): Freshwater EOS + Sechenov activity coefficient
    in K-value: K_i = γ_i × φ_i^L / φ_i^V, where γ_i = 10^(ks_i × m).
    Standard electrolyte thermodynamics. One multiplication in existing
    custom flash. For dilute systems, algebraically equivalent to explicit
    Sechenov (<0.3% difference for H2).
  - Explicit Sechenov: Freshwater flash + post-solve Eq 8 correction.
  - Embedded: kij(csw) correlations (Eqs 12-15) — original S&W for HC/CO2/N2.

The Sechenov coefficient ks source is gas-dependent:
  - Hydrocarbons & H2: S&W Equation 8 with Tb as correlating parameter
  - Other gases (H2S, etc.): May need gas-specific ks correlations
  The gamma-phi FRAMEWORK is universal; the ks SOURCE is gas-dependent.

RACHFORD-RICE SOLVER:
  Uses the method of Nielsen & Lia (2022), Fluid Phase Equilibria, which
  gracefully handles catastrophic numerical roundoff errors through a
  transformed variable approach.

References:
- Soreide & Whitson, Fluid Phase Equilibria 77 (1992) 217-240 + Errata
- Burgoyne & Nielsen, Fluid Phase Equilibria (2026) 114824,
  doi:10.1016/j.fluid.2026.114824 - the refreshed framework implemented here;
  "this work" in comments below refers to this paper. Includes the H2
  correlations (A=-14.59, B=2.184, C=0.365, kij_NA=0.468), the CH4 rational
  form (A=-2.1642, B=1.7325, C=0.2105, MC-3 alpha), the embedded salinity
  BIPs and the H2S salting-out treatment.
- Yan et al., Fluid Phase Equilibria 298 (2011) 180-189 (improved CO2)
- Nielsen & Lia, Fluid Phase Equilibria (2022) - Robust RR solver

Author: Mark Burgoyne, Markus H. Nielsen
Date: 2025-2026
"""

import warnings
import numpy as np
from typing import Dict, Tuple, Optional, List, Callable
from dataclasses import dataclass

from pyrestoolbox._accelerator import RUST_AVAILABLE as _RUST_AVAILABLE
if _RUST_AVAILABLE:
    from pyrestoolbox import _native as _rust


# =============================================================================
# Constants
# =============================================================================
R_GAS = 8.314462  # J/(mol·K)
OMEGA_A = 0.45724
OMEGA_B = 0.07780
MW_NACL = 58.4428  # NaCl molar weight (matches brine.MWSAL)
# flash_tp trivial-solution test: max|ln K| below this means both labelled
# phases collapsed onto one composition (K -> 1). Gas-water K-values sit
# orders of magnitude from 1, so a genuine split never comes near it.
TRIVIAL_LNK_TOL = 1e-6
# Tangent-plane stability (Michelsen 1982, Fluid Phase Equilib. 9:1-19): a
# non-trivial stationary point with sum(Y) above 1 + this makes the feed
# unstable. The margin keeps round-off at sum(Y) = 1 from reading as a split.
STABILITY_TM_TOL = 1e-8
MW_H2O = 18.015

# H2 critical temperature for BIP correlations (manuscript value, NIST)
# This is used ONLY for reduced temperature in kij_aq_h2 correlation
# NIST H2 critical temperature used consistently for both EOS and BIP correlations
BIP_TC_H2 = 33.145  # K (NIST)


# =============================================================================
# Component Properties Database
# =============================================================================
@dataclass
class ComponentProperties:
    """Critical properties and parameters for a component."""
    name: str
    Tc: float      # Critical temperature (K)
    Pc: float      # Critical pressure (Pa)
    omega: float   # Acentric factor
    Tb: float      # Normal boiling point (K) - for Sechenov
    MW: float      # Molecular weight (g/mol)


# Component database: All S&W 1992 Table 5 gases + H2 (this work)
# Tc, Pc, omega from S&W 1992; Tb from NIST for Sechenov calculations
COMPONENTS = {
    # Water
    'H2O': ComponentProperties('Water', 647.3, 22.12e6, 0.3434, 373.15, 18.015),

    # Hydrogen (this work) - Uses Tc=33.145 K (NIST) consistently for both EOS and BIP correlations
    'H2': ComponentProperties('Hydrogen', 33.145, 1.2964e6, -0.219, 20.3, 2.016),

    # Helium (He extension, 2026-10-02) - NIST constants (Ortiz-Vega et al. 2019 EOS critical
    # point, as in CoolProp 8.0), used consistently for EOS and BIP correlations (Tr = T/5.1953).
    # NOT the 5-component Z-factor model's helium Tc (a deliberately non-standard 6.35 degR, tuned
    # for LBC dilute viscosity); the correlations below are valid only with these constants.
    'He': ComponentProperties('Helium', 5.1953, 0.228323e6, -0.38354, 4.2238, 4.002602),

    # Acid gases
    'CO2': ComponentProperties('Carbon Dioxide', 304.2, 7.38e6, 0.2273, 194.7, 44.01),
    'H2S': ComponentProperties('Hydrogen Sulfide', 373.2, 8.94e6, 0.1081, 212.8, 34.082),

    # Nitrogen
    'N2': ComponentProperties('Nitrogen', 126.1, 3.40e6, 0.0403, 77.3, 28.014),

    # Hydrocarbons (S&W 1992 Table 5)
    'CH4': ComponentProperties('Methane', 190.6, 4.60e6, 0.0108, 111.6, 16.043),
    'C2H6': ComponentProperties('Ethane', 305.4, 4.88e6, 0.0998, 184.6, 30.07),
    'C3H8': ComponentProperties('Propane', 369.8, 4.25e6, 0.1517, 231.1, 44.097),
    'iC4H10': ComponentProperties('i-Butane', 408.1, 3.65e6, 0.1770, 261.3, 58.123),
    'nC4H10': ComponentProperties('n-Butane', 425.2, 3.80e6, 0.1931, 272.7, 58.123),
    'iC5H12': ComponentProperties('i-Pentane', 460.4, 3.38e6, 0.2275, 301.0, 72.15),
    'nC5H12': ComponentProperties('n-Pentane', 469.6, 3.37e6, 0.2486, 309.2, 72.15),
    'nC6H14': ComponentProperties('n-Hexane', 507.4, 3.01e6, 0.3047, 341.9, 86.18),
    'nC7H16': ComponentProperties('n-Heptane', 540.3, 2.74e6, 0.3490, 371.6, 100.2),
    'nC8H18': ComponentProperties('n-Octane', 568.8, 2.49e6, 0.3980, 398.8, 114.2),
    'nC10H22': ComponentProperties('n-Decane', 617.7, 2.10e6, 0.4900, 447.3, 142.3),
}

# List of supported gas species (excludes water)
GAS_SPECIES = ['H2', 'CO2', 'N2', 'H2S', 'CH4', 'C2H6', 'C3H8',
               'iC4H10', 'nC4H10', 'iC5H12', 'nC5H12',
               'nC6H14', 'nC7H16', 'nC8H18', 'nC10H22', 'He']


# =============================================================================
# Alpha Functions
# =============================================================================
def alpha_water_soreide(Tr: float, salinity_molal: float = 0.0) -> float:
    """
    Soreide-Whitson modified alpha for water/brine (Equation 9).

    Args:
        Tr: Reduced temperature T/Tc_water
        salinity_molal: Salt concentration in mol/kg water

    Returns:
        Alpha parameter for water in PR EOS
    """
    Tr_safe = max(Tr, 0.01)
    sqrt_alpha = (1.0 + 0.4530 * (1.0 - Tr_safe * (1.0 - 0.0103 * salinity_molal**1.1))
                  + 0.0034 * (Tr_safe**(-3) - 1.0))
    return sqrt_alpha**2


def alpha_water_mc3(Tr: float) -> float:
    """
    Mathias-Copeman 3-parameter alpha for pure water.

    Refitted to IAPWS-95 vapor pressure data (Wagner & Pruss 2002) using
    S&W critical properties (Tc=647.3 K, Pc=221.2 bar).
    Pvap MARE = 0.006% over 20-200 deg C (vs 1.18% for S&W original).

    Args:
        Tr: Reduced temperature T/Tc_water (Tc=647.3 K)

    Returns:
        Alpha parameter for water in PR EOS
    """
    x = 1.0 - np.sqrt(max(Tr, 0.01))
    sqrt_alpha = 1.0 + 0.9110 * x - 0.2756 * x**2 + 0.2185 * x**3
    return sqrt_alpha**2


def alpha_standard_pr(Tr: float, omega: float) -> float:
    """
    Standard Peng-Robinson alpha function.

    Args:
        Tr: Reduced temperature T/Tc
        omega: Acentric factor

    Returns:
        Alpha parameter for PR EOS
    """
    m = 0.37464 + 1.54226 * omega - 0.26992 * omega**2
    return (1.0 + m * (1.0 - np.sqrt(max(Tr, 0.0))))**2


# =============================================================================
# kij_AQ Correlations (Aqueous Phase) - with errata corrections
# =============================================================================
def kij_aq_hydrocarbon(T_K: float, omega: float, Tc: float,
                       salinity_molal: float = 0.0) -> float:
    """
    Aqueous phase BIP for hydrocarbons (S&W 1992 Equations 11-12 with errata).

    General form for CH4, C2H6, C3H8, nC4H10, etc.

    Args:
        T_K: Temperature in Kelvin
        omega: Acentric factor of the hydrocarbon
        Tc: Critical temperature of the hydrocarbon (K)
        salinity_molal: Salt concentration in mol/kg water

    Returns:
        kij_AQ value
    """
    Tr = T_K / Tc
    cs = salinity_molal

    # Corrected constants from S&W errata
    A0 = 1.1120 - 1.7369 * omega**(-0.1)
    A1 = 1.1001 + 0.8360 * omega
    A2 = -0.15742 - 1.0988 * omega

    # Corrected salinity coefficients from errata
    alpha0 = 0.017407
    alpha1 = 0.033516
    alpha2 = 0.011478

    kij = (A0 * (1.0 + alpha0 * cs)
           + A1 * Tr * (1.0 + alpha1 * cs)
           + A2 * Tr**2 * (1.0 + alpha2 * cs))
    return kij


def kij_aq_ch4(T_K: float, salinity_molal: float = 0.0) -> float:
    """
    Aqueous phase BIP for CH4-water (this work).

    Rational form correlation:
        kij = (A + Tr) / (B + C*Tr)  where Tr = T/Tc, Tc = 190.60 K

    Parameters (L1-optimal fit to 109 freshwater pointwise kij values, T <= 200C,
    regressed with MC-3 alpha for water):
        A = -2.1642
        B = 1.7325
        C = 0.2105

    Valid range: 25-200C (298-473 K)

    SALINITY: Returns FRESHWATER kij only. The salinity_molal parameter
    is accepted for API consistency but is NOT used. Salinity is handled
    via gamma-phi (Sechenov) post-correction with S&W Eq 8.
    """
    Tr = T_K / 190.60
    A, B, C = -2.1642, 1.7325, 0.2105
    return (A + Tr) / (B + C * Tr)


def kij_aq_c2h6(T_K: float, salinity_molal: float = 0.0) -> float:
    """Aqueous phase BIP for C2H6-water/brine."""
    return kij_aq_hydrocarbon(T_K, COMPONENTS['C2H6'].omega,
                              COMPONENTS['C2H6'].Tc, salinity_molal)


def kij_aq_c3h8(T_K: float, salinity_molal: float = 0.0) -> float:
    """Aqueous phase BIP for C3H8-water/brine."""
    return kij_aq_hydrocarbon(T_K, COMPONENTS['C3H8'].omega,
                              COMPONENTS['C3H8'].Tc, salinity_molal)


def kij_aq_ic4h10(T_K: float, salinity_molal: float = 0.0) -> float:
    """Aqueous phase BIP for iC4H10-water/brine."""
    return kij_aq_hydrocarbon(T_K, COMPONENTS['iC4H10'].omega,
                              COMPONENTS['iC4H10'].Tc, salinity_molal)


def kij_aq_nc4h10(T_K: float, salinity_molal: float = 0.0) -> float:
    """Aqueous phase BIP for nC4H10-water/brine."""
    return kij_aq_hydrocarbon(T_K, COMPONENTS['nC4H10'].omega,
                              COMPONENTS['nC4H10'].Tc, salinity_molal)


def kij_aq_ic5h12(T_K: float, salinity_molal: float = 0.0) -> float:
    """Aqueous phase BIP for iC5H12-water/brine."""
    return kij_aq_hydrocarbon(T_K, COMPONENTS['iC5H12'].omega,
                              COMPONENTS['iC5H12'].Tc, salinity_molal)


def kij_aq_nc5h12(T_K: float, salinity_molal: float = 0.0) -> float:
    """Aqueous phase BIP for nC5H12-water/brine."""
    return kij_aq_hydrocarbon(T_K, COMPONENTS['nC5H12'].omega,
                              COMPONENTS['nC5H12'].Tc, salinity_molal)


def kij_aq_nc6h14(T_K: float, salinity_molal: float = 0.0) -> float:
    """Aqueous phase BIP for nC6H14-water/brine."""
    return kij_aq_hydrocarbon(T_K, COMPONENTS['nC6H14'].omega,
                              COMPONENTS['nC6H14'].Tc, salinity_molal)


def kij_aq_nc7h16(T_K: float, salinity_molal: float = 0.0) -> float:
    """Aqueous phase BIP for nC7H16-water/brine."""
    return kij_aq_hydrocarbon(T_K, COMPONENTS['nC7H16'].omega,
                              COMPONENTS['nC7H16'].Tc, salinity_molal)


def kij_aq_nc8h18(T_K: float, salinity_molal: float = 0.0) -> float:
    """Aqueous phase BIP for nC8H18-water/brine."""
    return kij_aq_hydrocarbon(T_K, COMPONENTS['nC8H18'].omega,
                              COMPONENTS['nC8H18'].Tc, salinity_molal)


def kij_aq_nc10h22(T_K: float, salinity_molal: float = 0.0) -> float:
    """Aqueous phase BIP for nC10H22-water/brine."""
    return kij_aq_hydrocarbon(T_K, COMPONENTS['nC10H22'].omega,
                              COMPONENTS['nC10H22'].Tc, salinity_molal)


def kij_aq_co2(T_K: float, salinity_molal: float = 0.0) -> float:
    """
    Aqueous phase BIP for CO2-water/brine (S&W 1992 Equation 14).

    Note: Near-critical CO2 conditions (T < 40C) may show larger deviations.
    """
    cs = salinity_molal
    Tr = T_K / COMPONENTS['CO2'].Tc

    term1 = -0.31092 * (1.0 + 0.15587 * cs**0.7505)
    term2 = 0.23580 * (1.0 + 0.17837 * cs**0.979) * Tr
    term3 = -21.2566 * np.exp(-6.7222 * Tr - cs)

    return term1 + term2 + term3


def kij_aq_n2(T_K: float, salinity_molal: float = 0.0) -> float:
    """Aqueous phase BIP for N2-water/brine (S&W 1992 Equation 13, with errata)."""
    Tr = T_K / COMPONENTS['N2'].Tc
    cs = salinity_molal
    kij = (-1.70235 * (1.0 + 0.025587 * cs**0.75)
           + 0.44338 * (1.0 + 0.08126 * cs**0.75) * Tr)
    return kij


def kij_aq_h2s(T_K: float, salinity_molal: float = 0.0) -> float:
    """Aqueous phase BIP for H2S-water (S&W 1992 Equation 15)."""
    Tr = T_K / COMPONENTS['H2S'].Tc
    return -0.20441 + 0.23426 * Tr


def kij_aq_h2(T_K: float, salinity_molal: float = 0.0) -> float:
    """
    Aqueous phase BIP for H2-water (this work).

    Rational form correlation:
        kij = (A + Tr) / (B + C*Tr)

    Parameters (from manuscript, fitted to Wiebe+Chabab+Torin-Ollarves data):
        A = -14.59
        B = 2.184
        C = 0.365

    Valid range: 0-165C (273-438 K)

    NOTE: Uses BIP_TC_H2=33.145 K consistently for reduced temperature.

    SALINITY: This function returns the FRESHWATER kij only.
    The salinity_molal parameter is accepted for API consistency but
    is NOT used. For H2, salinity is handled via the gamma-phi
    approach: K_i = γ_i × φ_i^L / φ_i^V where γ_i = 10^(ks × m),
    with ks from S&W Equation 8 using H2 boiling point (20.3 K).
    """
    Tr = T_K / BIP_TC_H2  # Use BIP_TC_H2 for correlation consistency
    A, B, C = -14.59, 2.184, 0.365
    return (A + Tr) / (B + C * Tr)


# Gases whose S&W original kij_AQ correlations have EMBEDDED salinity (csw terms).
# Used only in 'sw_original' framework mode.
_SW_GASES_WITH_EMBEDDED_SALINITY = {
    'CH4', 'C2H6', 'C3H8', 'iC4H10', 'nC4H10',
    'iC5H12', 'nC5H12', 'nC6H14', 'nC7H16', 'nC8H18', 'nC10H22',
    'CO2', 'N2',
}
# Backward-compatible alias
GASES_WITH_EMBEDDED_SALINITY = _SW_GASES_WITH_EMBEDDED_SALINITY


def kij_aq_ch4_sw_original(T_K: float, salinity_molal: float = 0.0) -> float:
    """CH4: S&W Eqs 11-12 with embedded salinity (passthrough)."""
    return kij_aq_hydrocarbon(T_K, COMPONENTS['CH4'].omega,
                              COMPONENTS['CH4'].Tc, salinity_molal)


# --- Default freshwater kij_AQ: procedure-1 refit (S&W alpha, freshwater only) ---
# Burgoyne & Nielsen (2026, FPE 114824) forms and data, refitted on S&W's own
# equilibrium procedure (one equilibrium, kij_AQ in the aqueous phase, kij_NA in
# the vapour carrying its water; S&W 1992 Eqs 10a/10b). Coefficients verbatim
# from SW_Framework_Refresh brine_basis_refit/results/v11_params.json (public tag
# brine-basis-2026-12, set V1.1; identical to procedure1_refit/results/p1_params.json
# except the N2 embedded row). The parameters are strongly correlated: keep every digit.
# The published (dry-vapour) coefficients they replace are not retained.
def kij_aq_co2_dropin(T_K: float, salinity_molal: float = 0.0) -> float:
    """CO2: cubic in T(K), n=606, MAE=0.0087 (procedure 1, S&W alpha)."""
    return (-1.5502105835458762 + 0.009322719516912797*T_K
            + -1.977702057788579e-05*T_K**2 + 1.527732067553674e-08*T_K**3)

def kij_aq_h2s_dropin(T_K: float, salinity_molal: float = 0.0) -> float:
    """H2S: a/T + b*exp(c/T) + d, n=405, MAE=0.0070 (procedure 1, S&W alpha)."""
    return (-82.78098013402487/T_K + 1739490.5143550164*np.exp(-8585.063329478664/T_K)
            + 0.2518306228082515)

def kij_aq_n2_dropin(T_K: float, salinity_molal: float = 0.0) -> float:
    """N2: linear in T(K), n=127, MAE=0.0104 (procedure 1, S&W alpha)."""
    return -1.6210963967981318 + 0.003295272503921554 * T_K

def kij_aq_h2_dropin(T_K: float, salinity_molal: float = 0.0) -> float:
    """H2: rational, n=154, MAE=0.0350 (procedure 1, S&W alpha)."""
    Tr = T_K / 33.145
    return (-16.019825767516267 + Tr) / (0.7312362834651882 + 0.6813619680172914 * Tr)

def kij_aq_he_dropin(T_K: float, salinity_molal: float = 0.0) -> float:
    """He: rational, n=130, MAE=0.0184 (procedure 1, S&W alpha; He extension).

    Fugacity-targeted pointwise kij from Gardiner & Smith 1972, Gerth 1983,
    Abrosimov & Lebedeva 2013 (50-80 C), Pray et al. 1952 (163 C) and Potter &
    Clynne 1978 (104, 149 C); data 20-163 C, 1-1000 bar. Not validated above 200 C.
    """
    Tr = T_K / 5.1953
    return (-71.61550493445799 + Tr) / (-0.1644070191372901 + 0.5017371389503704 * Tr)

def kij_aq_ch4_dropin(T_K: float, salinity_molal: float = 0.0) -> float:
    """CH4: rational, n=115, MAE=0.0076 (procedure 1, S&W alpha)."""
    Tr = T_K / 190.60
    return (-2.1976782374118784 + Tr) / (0.7150153669761119 + 0.8945029639230546 * Tr)

def kij_aq_c2h6_dropin(T_K: float, salinity_molal: float = 0.0) -> float:
    """C2H6: rational, n=95, MAE=0.0063 (procedure 1, S&W alpha)."""
    Tr = T_K / 305.40
    return (-1.271347888293827 + Tr) / (-0.02927136624699385 + 1.6371834535180028 * Tr)

def kij_aq_c3h8_dropin(T_K: float, salinity_molal: float = 0.0) -> float:
    """C3H8: rational, n=59, MAE=0.0015 (procedure 1, S&W alpha)."""
    Tr = T_K / 369.80
    return (-1.1567778736282177 + Tr) / (0.2089459674695665 + 1.81066287107836 * Tr)


# --- Proposed freshwater wrappers for HCs without fitted correlations ---
def _kij_aq_hc_proposed(gas: str):
    """Return a freshwater-only wrapper around kij_aq_hydrocarbon for a given HC."""
    comp = COMPONENTS[gas]
    def _fn(T_K: float, salinity_molal: float = 0.0) -> float:
        return kij_aq_hydrocarbon(T_K, comp.omega, comp.Tc, 0.0)
    _fn.__doc__ = f"{gas}: S&W Eqs 11-12 at cs=0 (no fitted proposed form)."
    return _fn


# =============================================================================
# Dual Dispatch Dictionaries
# =============================================================================
# S&W original: S&W alpha + embedded salinity in kij for HC/CO2/N2.
KIJ_AQ_SW_ORIGINAL: Dict[str, Callable] = {
    'H2': kij_aq_h2,                # Paper 1 rational (S&W had no H2)
    'He': kij_aq_he_dropin,         # He extension (S&W had no He)
    'CO2': kij_aq_co2,              # S&W Eq 14 (embedded salinity)
    'N2': kij_aq_n2,                # S&W Eq 13 (embedded salinity)
    'H2S': kij_aq_h2s,              # S&W Eq 15 (no salinity)
    'CH4': kij_aq_ch4_sw_original,  # S&W Eqs 11-12 (embedded salinity)
    'C2H6': kij_aq_c2h6,            # S&W Eqs 11-12 (embedded salinity)
    'C3H8': kij_aq_c3h8,            # S&W Eqs 11-12 (embedded salinity)
    'iC4H10': kij_aq_ic4h10,        # S&W Eqs 11-12 (embedded salinity)
    'nC4H10': kij_aq_nc4h10,        # S&W Eqs 11-12 (embedded salinity)
    'iC5H12': kij_aq_ic5h12,        # S&W Eqs 11-12 (embedded salinity)
    'nC5H12': kij_aq_nc5h12,        # S&W Eqs 11-12 (embedded salinity)
    'nC6H14': kij_aq_nc6h14,        # S&W Eqs 11-12 (embedded salinity)
    'nC7H16': kij_aq_nc7h16,        # S&W Eqs 11-12 (embedded salinity)
    'nC8H18': kij_aq_nc8h18,        # S&W Eqs 11-12 (embedded salinity)
    'nC10H22': kij_aq_nc10h22,      # S&W Eqs 11-12 (embedded salinity)
}

# Default: S&W alpha + procedure-1 freshwater kij + embedded delta.
KIJ_AQ_DEFAULT: Dict[str, Callable] = {
    'H2': kij_aq_h2_dropin,
    'He': kij_aq_he_dropin,
    'CO2': kij_aq_co2_dropin,
    'N2': kij_aq_n2_dropin,
    'H2S': kij_aq_h2s_dropin,
    'CH4': kij_aq_ch4_dropin,
    'C2H6': kij_aq_c2h6_dropin,
    'C3H8': kij_aq_c3h8_dropin,
    'iC4H10': _kij_aq_hc_proposed('iC4H10'),
    'nC4H10': _kij_aq_hc_proposed('nC4H10'),
    'iC5H12': _kij_aq_hc_proposed('iC5H12'),
    'nC5H12': _kij_aq_hc_proposed('nC5H12'),
    'nC6H14': _kij_aq_hc_proposed('nC6H14'),
    'nC7H16': _kij_aq_hc_proposed('nC7H16'),
    'nC8H18': _kij_aq_hc_proposed('nC8H18'),
    'nC10H22': _kij_aq_hc_proposed('nC10H22'),
}



# =============================================================================
# Embedded Salinity BIP Parameters (procedure-1 refit, 9 gases)
# =============================================================================
# Form: kij(T,m) = kij_fw(T) + (a0 + a1*Tr + a2*Tr^2)*m  [+ (b0 + b1*Tr)*m^2 for CO2]
# Tr = T/Tc for each gas. Fitted on procedure 1 (S&W alpha with NaCl molality,
# kij_NA vapour) to the Burgoyne & Nielsen (2026) Sechenov targets: Dubessy et al.
# 2005 - 0.011 (CO2), Akinfiev et al. 2016 + 0.019 (H2S), S&W Eq 8 otherwise
# (Tb 4.2238 K for He). Verbatim from brine_basis_refit/results/v11_params.json
# (V1.1): the N2 row is refitted to S&W Eq 8 + 0.007 after the brine data were put
# on a salt-free mole-fraction basis (was + 0.02 against molecular-basis data).
EMBEDDED_SALINITY_PARAMS_DEFAULT: Dict[str, Dict] = {
    'CO2':     {'Tc': 304.2, 'a0': 0.0408481264767325, 'a1': -0.07898609940571702, 'a2': 0.050275716341630625,
               'b0': 0.006766107309550113, 'b1': -0.007355686498441823},
    'H2S':     {'Tc': 373.2, 'a0': 0.04743797774228006, 'a1': -0.09161393978798885, 'a2': 0.049823955842864476},
    'CH4':     {'Tc': 190.6, 'a0': 0.1343908999845734, 'a1': -0.13425828898747677, 'a2': 0.040842761446578946},
    'N2':      {'Tc': 126.1, 'a0': 0.2163030609293325, 'a1': -0.1463516119186371, 'a2': 0.029488645422283494},
    'H2':      {'Tc': 33.145, 'a0': 0.37671225100706046, 'a1': -0.06473044235781623, 'a2': 0.0031554140401859033},
    'He':      {'Tc': 5.1953, 'a0': 0.36301971362904206, 'a1': -0.009639364760477095, 'a2': 7.093021514306463e-05},
    'C2H6':    {'Tc': 305.4, 'a0': 0.07776955167556454, 'a1': -0.12336029130715784, 'a2': 0.06258661601243726},
    'C3H8':    {'Tc': 369.8, 'a0': 0.05805669163435654, 'a1': -0.11105470117150809, 'a2': 0.0692266175055278},
    'nC4H10':  {'Tc': 425.2, 'a0': 0.04564160593297639, 'a1': -0.10008931089682649, 'a2': 0.07292670218334689},
}

# Paper 1 H2 embedded BIP coefficients (for sw_original mode)
_PAPER1_H2_EMBEDDED = {'Tc': 33.145, 'a0': 0.3833, 'a1': -0.06595, 'a2': 0.003321}


def calc_embedded_delta_kij(gas: str, T_K: float, salinity_molal: float,
                             params: Optional[Dict] = None) -> float:
    """
    Calculate the salinity correction delta_kij for embedded BIP approach.

    kij(T,m) = kij_fw(T) + delta_kij(T,m)
    delta_kij = (a0 + a1*Tr + a2*Tr^2)*m  [+ (b0 + b1*Tr)*m^2 for CO2]

    Args:
        gas: Gas name
        T_K: Temperature in Kelvin
        salinity_molal: NaCl molality
        params: Override parameter dict (default: EMBEDDED_SALINITY_PARAMS_DEFAULT)

    Returns:
        delta_kij value
    """
    if salinity_molal <= 0:
        return 0.0
    if params is None:
        if gas not in EMBEDDED_SALINITY_PARAMS_DEFAULT:
            return 0.0
        params = EMBEDDED_SALINITY_PARAMS_DEFAULT[gas]

    Tr = T_K / params['Tc']
    m = salinity_molal
    delta = (params['a0'] + params['a1'] * Tr + params['a2'] * Tr**2) * m
    if 'b0' in params:
        delta += (params['b0'] + params['b1'] * Tr) * m**2
    return delta

# =============================================================================
# Framework names
# =============================================================================
# 'default': the S&W water alpha, procedure-1 refitted freshwater kij_AQ
# (Burgoyne & Nielsen 2026 forms and data, refitted on S&W 1992 Eqs 10a/10b),
# and salinity carried by an additive embedded delta_kij. 'dropin' (its name
# up to 3.7.4) is still accepted. Since 3.10.0 the coefficients are the
# procedure-1 set; the paper's dry-vapour coefficients are not retained.
#
# 'sw_original': S&W 1992 as published, solved on the procedure it was fitted
# with.
#
# 'mc3' ('proposed' up to 3.7.4) was removed in 3.10.0: it had no procedure-1
# fit and the paper did not adopt it.
VALID_FRAMEWORKS = ('default', 'sw_original')
_FRAMEWORK_ALIASES = {'dropin': 'default'}
_REMOVED_FRAMEWORKS = ('mc3', 'proposed')


def normalise_framework(framework: str) -> str:
    """Canonical framework name, accepting the legacy 'dropin' name."""
    if framework in _REMOVED_FRAMEWORKS:
        raise ValueError(f"framework={framework!r} was removed in pyrestoolbox 3.10.0 "
                         "(no procedure-1 fit). Use 'default' or 'sw_original'.")
    fw = _FRAMEWORK_ALIASES.get(framework, framework)
    if fw not in VALID_FRAMEWORKS:
        raise ValueError(f"Unknown framework: {framework}. "
                         f"Use one of {list(VALID_FRAMEWORKS)}.")
    return fw


def get_kij_aq(gas: str, T_K: float, salinity_molal: float = 0.0,
               framework: str = 'default') -> float:
    """
    Get kij_AQ for any supported gas.

    Args:
        gas: Gas name (e.g., 'H2', 'CO2', 'CH4')
        T_K: Temperature in Kelvin
        salinity_molal: Salt concentration in mol/kg water
        framework: 'default' (S&W alpha + procedure-1 freshwater kij;
                   salinity via embedded delta_kij) or 'sw_original' (S&W 1992
                   as published). 'dropin' is a legacy alias for 'default'.

    Returns:
        kij_AQ value
    """
    framework = normalise_framework(framework)
    if framework == 'default':
        dispatch = KIJ_AQ_DEFAULT
        if gas not in dispatch:
            raise ValueError(f"Unknown gas: {gas}. Supported: {list(dispatch.keys())}")
        # Default mode: freshwater kij only (salinity via embedded delta)
        return dispatch[gas](T_K, 0.0)
    elif framework == 'sw_original':
        dispatch = KIJ_AQ_SW_ORIGINAL
        if gas not in dispatch:
            raise ValueError(f"Unknown gas: {gas}. Supported: {list(dispatch.keys())}")
        # S&W mode: pass salinity for embedded gases
        return dispatch[gas](T_K, salinity_molal)
    else:
        raise ValueError(f"Unknown framework: {framework}. "
                         f"Use one of {list(VALID_FRAMEWORKS)}.")


# =============================================================================
# kij_NA Values (Non-Aqueous Phase) - S&W 1992 Table 5 + this work
# =============================================================================
# Constant kij_NA values from S&W 1992 Table 5
KIJ_NA: Dict[str, Optional[float]] = {
    'H2': 0.468,       # This work
    'He': 0.468,       # SURROGATE (He extension 2026-10-02): H2 value; no He water-content data found. Unvalidated.
    'CO2': 0.1896,     # S&W 1992 (or 0.18756 from Yan 2011)
    'N2': 0.4778,      # S&W 1992
    'H2S': 0.1610,     # This work (constant; replaces S&W Eq 17)
    'CH4': 0.4850,     # S&W 1992
    'C2H6': 0.4920,    # S&W 1992
    'C3H8': 0.5525,    # S&W 1992 Table 5 (0.5070 was a transcription error)
    'iC4H10': 0.5091,  # not in S&W Table 5; set equal to nC4H10
    'nC4H10': 0.5091,  # S&W 1992 Table 5 (0.5080 was a transcription error)
    'iC5H12': 0.5000,  # Whitson & Brule 2000 Table 9.3 (C5+)
    'nC5H12': 0.5000,  # Whitson & Brule 2000 Table 9.3 (C5+)
    'nC6H14': 0.5000,  # Whitson & Brule 2000 Table 9.3 (C5+)
    'nC7H16': 0.5000,  # Whitson & Brule 2000 Table 9.3 (C5+)
    'nC8H18': 0.5000,  # Whitson & Brule 2000 Table 9.3 (C5+)
    'nC10H22': 0.5000, # Whitson & Brule 2000 Table 9.3 (C5+)
}


def kij_na_h2s(T_K: float) -> float:
    """Non-aqueous phase BIP for H2S-water.

    Returns constant 0.161 (this work, optimized against y_H2O MARE).
    Replaces S&W 1992 Equation 17 (0.19031 - 0.05965*Tr).
    """
    return 0.1610


def kij_na_h2s_sw_eq17(T_K: float) -> float:
    """Original S&W 1992 Equation 17 for H2S kij_NA (retained for comparison)."""
    Tr = T_K / COMPONENTS['H2S'].Tc
    return 0.19031 - 0.05965 * Tr


def get_kij_na(gas: str, T_K: float) -> float:
    """
    Get kij_NA for any supported gas.

    Args:
        gas: Gas name
        T_K: Temperature in Kelvin

    Returns:
        kij_NA value
    """
    if gas not in KIJ_NA:
        raise ValueError(f"Unknown gas: {gas}. Supported: {list(KIJ_NA.keys())}")
    val = KIJ_NA.get(gas)
    if val is None:
        raise ValueError(f"kij_NA not defined for {gas}")
    return val


# =============================================================================
# Sechenov Coefficient (S&W 1992 Equation 8)
# =============================================================================
def sw_equation_8_ks(T_C: float, Tb_K: float) -> float:
    """
    Soreide-Whitson (1992) Equation 8 - Sechenov coefficient correlation.

    ks = 0.13163 + 4.45e-4*Tb - 7.692e-4*T + 2.6614e-6*T^2 - 2.612e-9*T^3

    where T is in F and Tb is normal boiling point in K.

    NOTE: Returns ks on log10 basis (per S&W Eq. 2).

    Args:
        T_C: Temperature in Celsius
        Tb_K: Normal boiling point of gas in Kelvin

    Returns:
        Sechenov coefficient ks (kg/mol, log10 basis)

    Example:
        For H2: Tb = 20.3 K
        For CH4: Tb = 111.66 K
        For N2: Tb = 77.36 K
    """
    T_F = T_C * 9/5 + 32
    ks = (0.13163 + 4.45e-4 * Tb_K - 7.692e-4 * T_F
          + 2.6614e-6 * T_F**2 - 2.612e-9 * T_F**3)
    return ks


def get_sechenov_ks(gas: str, T_K: float, salinity_molal: float = 1.0,
                    P_bar: float = 100.0,
                    framework: str = 'default') -> float:
    """
    Get the recommended Sechenov coefficient ks for a given gas.

    In the 'default' framework, routes to best-available ks model per gas:
      - CO2: Dubessy et al. 2005 extended Sechenov + constant offset
      - H2S: Akinfiev et al. 2016 Pitzer model (salting_library)
      - All others (HCs, N2, H2): S&W Equation 8 (Tb-based)

    In 'sw_original' framework, all gases use S&W Equation 8.

    All return ks on log10 basis with molality scale.

    Args:
        gas: Gas name (e.g., 'H2', 'CO2', 'CH4')
        T_K: Temperature in Kelvin
        salinity_molal: NaCl molality (needed for Pitzer models). Default 1.0.
        P_bar: Pressure in bar. Default 100.
        framework: 'default' or 'sw_original' ('dropin' is a legacy alias)

    Returns:
        ks: Sechenov coefficient (log10 basis, kg/mol)
    """
    framework = normalise_framework(framework)
    if framework == 'default':
        if gas == 'CO2':
            from pyrestoolbox.brine._lib_salting_library import ks_dubessy_co2
            # Dubessy 2005 + MARE-optimal shift (-0.011)
            return float(ks_dubessy_co2(T_K, m_NaCl=salinity_molal)) - 0.011
        elif gas == 'H2S':
            from pyrestoolbox.brine._lib_salting_library import ks_akinfiev_h2s
            # Akinfiev 2016 + MARE-optimal shift (+0.019)
            return float(ks_akinfiev_h2s(T_K, m_NaCl=salinity_molal)) + 0.019

    # All others, or sw_original for all gases: S&W Equation 8 with Tb
    if gas not in COMPONENTS:
        raise ValueError(f"Unknown gas: {gas}")
    T_C = T_K - 273.15
    ks = sw_equation_8_ks(T_C, COMPONENTS[gas].Tb)
    # N2: +0.007 offset (V1.1, SW_Framework_Refresh brine_basis_refit; Burgoyne &
    # Nielsen 2026 gave +0.02 from brine data on a molecular mole-fraction basis)
    if gas == 'N2' and framework == 'default':
        ks += 0.007
    return ks


# =============================================================================
# EOS Core Functions
# =============================================================================
@dataclass
class CubicSolution:
    """Extended cubic EOS solution with Gibbs energy analysis."""
    roots: List[float]
    Z_liquid: float
    Z_vapor: float
    delta_G: Optional[float]  # G_vapor - G_liquid (dimensionless, if two roots)
    two_roots: bool
    preferred_phase: str      # 'liquid' or 'vapor' (min Gibbs energy)


def _halley_cubic(c2: float, c1: float, c0: float, B: float) -> List[float]:
    """
    Solve depressed cubic Z^3 + c2*Z^2 + c1*Z + c0 = 0 using Halley iteration.

    Michelsen-style: start from inflection point, find largest root via Halley,
    then synthetic division + quadratic for remaining roots.

    Returns sorted list of valid roots (Z > B).
    """
    MAX_ITER = 50
    TOL = 1e-10

    # Inflection point: F''=0 at Z_inf = -c2/3
    Z_inf = -c2 / 3.0

    # Evaluate F at inflection
    F_inf = Z_inf**3 + c2 * Z_inf**2 + c1 * Z_inf + c0

    # Choose starting point for largest root
    if F_inf > 0:
        # Function positive at inflection — largest root is above inflection
        # Start above inflection, try B+1 or further right
        Z = max(B + 1.0, Z_inf + 1.0)
    else:
        # F_inf <= 0: largest root might be near or above local max
        # Discriminant of F': 2*c2^2 - 6*c1 = 2*(c2^2 - 3*c1)
        disc_Fp = c2**2 - 3.0 * c1
        if disc_Fp > 0:
            # Local max at Z = (-c2 + sqrt(disc)) / 3
            Z_local_max = (-c2 + np.sqrt(disc_Fp)) / 3.0
            F_max = Z_local_max**3 + c2 * Z_local_max**2 + c1 * Z_local_max + c0
            if F_max > 0:
                # Three real roots — start above local max for largest
                Z = Z_local_max + 0.5
            else:
                # Only one real root — start from B+1
                Z = max(B + 1.0, Z_inf + 1.0)
        else:
            # Monotonic cubic — one real root, start right of inflection
            Z = max(B + 1.0, Z_inf + 1.0)

    # Halley iteration for largest root
    converged = False
    for _ in range(MAX_ITER):
        F = Z**3 + c2 * Z**2 + c1 * Z + c0
        Fp = 3.0 * Z**2 + 2.0 * c2 * Z + c1
        Fpp = 6.0 * Z + 2.0 * c2

        if abs(Fp) < 1e-30:
            break

        DZ = F / Fp
        # Halley correction
        denom = 1.0 - 0.5 * DZ * Fpp / Fp
        if abs(denom) > 1e-15:
            DZ = DZ / denom

        Z -= DZ

        if abs(DZ) < TOL:
            converged = True
            break

    if not converged:
        return []  # Signal fallback needed

    Z1 = Z

    # Synthetic division: Z^3 + c2*Z^2 + c1*Z + c0 = (Z - Z1)(Z^2 + q1*Z + q0)
    q1 = c2 + Z1
    q0 = c1 + Z1 * q1

    # Solve quadratic Z^2 + q1*Z + q0 = 0
    disc = q1**2 - 4.0 * q0
    roots = [Z1]

    if disc >= 0:
        sqrt_disc = np.sqrt(disc)
        Z2 = (-q1 - sqrt_disc) / 2.0
        Z3 = (-q1 + sqrt_disc) / 2.0

        # Refine each quadratic root with one Halley step
        for Zk in [Z2, Z3]:
            F = Zk**3 + c2 * Zk**2 + c1 * Zk + c0
            Fp = 3.0 * Zk**2 + 2.0 * c2 * Zk + c1
            Fpp = 6.0 * Zk + 2.0 * c2
            if abs(Fp) > 1e-30:
                DZ = F / Fp
                denom = 1.0 - 0.5 * DZ * Fpp / Fp
                if abs(denom) > 1e-15:
                    DZ = DZ / denom
                Zk -= DZ
            roots.append(Zk)

    # Filter valid roots: Z > B
    valid = [r for r in roots if r > B + 1e-10]
    return sorted(valid)


def _gibbs_delta(A: float, B: float, Zl: float, Zv: float) -> float:
    """
    Gibbs energy difference G_vapor - G_liquid (dimensionless) for PR EOS.

    Michelsen formula:
    ΔG = ln((Zv-B)/(Zl-B)) - A/(2√2·B)·ln((Zv+δ₂B)(Zl+δ₁B)/((Zv+δ₁B)(Zl+δ₂B))) - (Zv-Zl)
    where δ₁ = 1+√2, δ₂ = 1-√2.

    If ΔG < 0, vapor is preferred; if ΔG > 0, liquid is preferred.
    """
    SQRT2 = 1.4142135623730951
    d1 = 1.0 + SQRT2  # δ₁
    d2 = 1.0 - SQRT2  # δ₂

    if Zv - B <= 0 or Zl - B <= 0 or B < 1e-15:
        return 0.0

    term1 = np.log((Zv - B) / (Zl - B))

    num = (Zv + d2 * B) * (Zl + d1 * B)
    den = (Zv + d1 * B) * (Zl + d2 * B)
    if den <= 0 or num <= 0:
        return 0.0

    term2 = -(A / (2.0 * SQRT2 * B)) * np.log(num / den)
    term3 = -(Zv - Zl)

    return term1 + term2 + term3


def solve_cubic_eos(A: float, B: float, return_info: bool = False):
    """
    Solve PR cubic EOS for compressibility factor Z.

    Z^3 - (1-B)Z^2 + (A-3B^2-2B)Z - (AB-B^2-B^3) = 0

    Uses Halley-accelerated iteration (Michelsen-style) with np.roots fallback.

    Args:
        A: EOS parameter a*P/(R*T)^2
        B: EOS parameter b*P/(R*T)
        return_info: If True, return CubicSolution with Gibbs energy analysis

    Returns:
        List of valid Z roots (sorted ascending), or CubicSolution if return_info=True
    """
    c2 = -(1.0 - B)
    c1 = A - 3.0 * B**2 - 2.0 * B
    c0 = -(A * B - B**2 - B**3)

    # Try Halley solver first
    valid = _halley_cubic(c2, c1, c0, B)

    # Fallback to np.roots if Halley failed
    if not valid:
        roots = np.roots([1.0, c2, c1, c0])
        valid = [r.real for r in roots if abs(r.imag) < 1e-10 and r.real > B + 1e-10]
        # No physically valid root (all complex or <= B): return empty and let
        # callers propagate NaN. Fabricating a root here produced finite but
        # bogus fugacities that leaked into "converged" wrong answers.
        valid = sorted(valid)

    if not return_info:
        return valid

    if not valid:
        return CubicSolution(roots=[], Z_liquid=np.nan, Z_vapor=np.nan,
                             delta_G=None, two_roots=False, preferred_phase='none')

    # Build CubicSolution with Gibbs energy analysis
    Zl = valid[0]
    Zv = valid[-1]
    two_roots = len(valid) >= 2 and abs(Zv - Zl) > 1e-10

    if two_roots:
        dG = _gibbs_delta(A, B, Zl, Zv)
        preferred = 'vapor' if dG < 0 else 'liquid'
    else:
        dG = None
        # Single root — classify by proximity to B (liquid-like) vs 1 (vapor-like)
        preferred = 'liquid' if Zl < 0.5 else 'vapor'

    return CubicSolution(
        roots=valid,
        Z_liquid=Zl,
        Z_vapor=Zv,
        delta_G=dG,
        two_roots=two_roots,
        preferred_phase=preferred,
    )


def calc_fugacity_coeff(Z: float, A: float, B: float,
                        Bi_over_B: float, sum_xAij_over_A: float) -> float:
    """
    Calculate fugacity coefficient for component i in mixture.

    Args:
        Z: Compressibility factor
        A: Mixture A parameter
        B: Mixture B parameter
        Bi_over_B: Bi/B ratio for component i
        sum_xAij_over_A: (sum_j x_j * Aij) / A for component i

    Returns:
        Fugacity coefficient phi_i
    """
    sqrt2 = np.sqrt(2.0)

    if B < 1e-15 or A < 1e-15 or Z <= B:
        return 1.0

    term1 = Bi_over_B * (Z - 1.0)
    term2 = -np.log(max(Z - B, 1e-15))

    log_arg = (Z + (1.0 + sqrt2) * B) / (Z + (1.0 - sqrt2) * B)
    if log_arg > 0:
        term3 = (A / (2.0 * sqrt2 * B)) * (Bi_over_B - 2.0 * sum_xAij_over_A) * np.log(log_arg)
    else:
        term3 = 0.0

    ln_phi = term1 + term2 + term3
    return np.exp(min(ln_phi, 50))


# =============================================================================
# Rachford-Rice Solver — Nielsen & Lia (2022), Fluid Phase Equilibria
# =============================================================================
def rr_solver(
    zi: np.ndarray, ki: np.ndarray,
    tol: float = 1e-15, max_iter: int = 100
) -> Tuple[int, np.ndarray, np.ndarray, float, float]:
    """
    Solve the Rachford-Rice equation using the method of Nielsen & Lia (2022),
    which gracefully handles catastrophic numerical roundoff errors through
    a transformed variable approach.

    Reference:
        M. Nielsen & H. Lia, "Generalized Rachford-Rice Algorithm",
        Fluid Phase Equilibria (2022)

    Args:
        zi: Molar composition (will be normalized)
        ki: K-values for each component
        tol: Solution tolerance (default 1e-15)
        max_iter: Maximum iterations (default 100)

    Returns:
        N_it: Number of iterations required
        yi: Vapor mole fraction compositions
        xi: Liquid mole fraction compositions
        V: Vapor molar fraction
        L: Liquid molar fraction
    """
    zi = zi / np.sum(zi)  # Normalize feed compositions

    # Perturb K-values exactly equal to 1.0 to avoid singularity in ci = 1/(1-K)
    # Components with K=1 contribute nothing to RR equation; perturbation is safe
    ki = np.where(np.abs(ki - 1.0) < 1e-12, 1.0 + 1e-12, ki)

    def rr(V: float) -> float:
        return np.dot(zi, (ki - 1) / (1 + V * (ki - 1)))

    # Assess if solution is nearest vapor or liquid
    near_vapor = rr(0.5) > 0

    ki_hat = 1.0 / ki if near_vapor else ki.copy()
    ci = 1.0 / (1.0 - ki_hat)                       # Eq 10

    # Transformed variable bounds
    phi_max = min(1.0 / (1.0 - np.min(ki_hat)), 0.5)  # Eq 11a
    phi_min = 1.0 / (1.0 - np.max(ki_hat))             # Eq 11b
    b_min = 1.0 / (phi_max - phi_min)                   # Eq 15
    b_max = np.inf

    b = 1.0 / (0.25 - phi_min)

    def h(b: float) -> float:                          # Eq 12b
        return np.sum(zi * b / (1.0 + b * (phi_min - ci)))

    def dh(b: float) -> float:                         # Eq 16b
        return np.sum(zi / (1.0 + b * (phi_min - ci))**2)

    N_it = 0
    h_b = np.inf

    while abs(h_b) > tol:
        N_it += 1
        h_b = h(b)
        dh_b = dh(b)

        if h_b > 0:
            b_max = b
        else:
            b_min = b

        b = b - h_b / dh_b

        if b < b_min or b > b_max:
            b = (b_min + b_max) / 2.0

        if N_it > max_iter:
            warnings.warn(
                f"Rachford-Rice solver did not converge in {max_iter} iterations "
                f"(residual={abs(h_b):.2e}, tol={tol:.1e}). Results may be inaccurate.",
                RuntimeWarning, stacklevel=3
            )
            break

    # Recover compositions from transformed variables
    ui = -zi * ci * b / (1.0 + b * (phi_min - ci))    # Eq 27b
    phi = (1.0 + b * phi_min) / b                      # Rearranged Eq 14b

    if near_vapor:
        L = phi
        V = 1.0 - L
        yi = ui
        xi = ki_hat * ui                                # Eq 28
    else:
        V = phi
        L = 1.0 - V
        xi = ui
        yi = ki_hat * ui                                # Eq 28

    return N_it, yi, xi, V, L


def _is_trivial_k(K: np.ndarray) -> bool:
    """True when every K is within TRIVIAL_LNK_TOL of 1 in log terms."""
    return bool(np.max(np.abs(np.log(K))) < TRIVIAL_LNK_TOL)


def solve_rachford_rice(z: np.ndarray, K: np.ndarray) -> Tuple[float, np.ndarray, np.ndarray]:
    """
    Convenience wrapper around rr_solver for flash calculations.

    Handles single-phase detection before calling the robust solver.

    Args:
        z: Feed composition (will be normalized)
        K: K-values

    Returns:
        V: Vapor fraction
        x: Liquid mole fractions
        y: Vapor mole fractions
    """
    z = np.asarray(z, dtype=float)
    K = np.asarray(K, dtype=float)
    z = z / np.sum(z)

    Km1 = K - 1.0

    # Single-phase checks
    if np.sum(z * Km1) <= 0:
        # All liquid — V = 0
        return 0.0, z.copy(), (K * z) / np.sum(K * z)
    if np.sum(z * Km1 / K) >= 0:
        # All vapor — V = 1
        return 1.0, (z / K) / np.sum(z / K), z.copy()

    # Two-phase: use robust solver
    N_it, yi, xi, V, L = rr_solver(z, K)
    return V, xi, yi


# =============================================================================
# Unit Conversions
# =============================================================================
def fahrenheit_to_kelvin(T_F: float) -> float:
    """Convert Fahrenheit to Kelvin."""
    return (T_F - 32) * 5/9 + 273.15


def celsius_to_kelvin(T_C: float) -> float:
    """Convert Celsius to Kelvin."""
    return T_C + 273.15


def kelvin_to_celsius(T_K: float) -> float:
    """Convert Kelvin to Celsius."""
    return T_K - 273.15


def psia_to_pascal(P_psia: float) -> float:
    """Convert psia to Pascal."""
    return P_psia * 6894.757


def bar_to_pascal(P_bar: float) -> float:
    """Convert bar to Pascal."""
    return P_bar * 1e5


def pascal_to_bar(P_Pa: float) -> float:
    """Convert Pascal to bar."""
    return P_Pa / 1e5


def wt_pct_to_molality(wt_pct_NaCl: float) -> float:
    """
    Convert weight percent NaCl to molality.

    Args:
        wt_pct_NaCl: Salt concentration in weight percent

    Returns:
        Molality in mol NaCl / kg water
    """
    if wt_pct_NaCl <= 0:
        return 0.0
    if wt_pct_NaCl >= 100:
        raise ValueError("Salt concentration cannot be 100% or more")
    mass_salt = wt_pct_NaCl
    mass_water = 100 - wt_pct_NaCl
    moles_salt = mass_salt / MW_NACL
    kg_water = mass_water / 1000
    return moles_salt / kg_water


def molality_to_wt_pct(molality: float) -> float:
    """
    Convert molality to weight percent NaCl.

    Args:
        molality: mol NaCl / kg water

    Returns:
        Weight percent NaCl
    """
    if molality <= 0:
        return 0.0
    mass_salt = molality * MW_NACL  # grams per kg water
    mass_total = 1000 + mass_salt   # total grams
    return mass_salt / mass_total * 100


def y_h2o_to_stb_mmscf(y_H2O: float) -> float:
    """
    Convert water mole fraction in wet gas to stb/mmscf of dry gas.

    Derivation:
      - Standard conditions: 60F, 14.7 psia
      - Molar volume at SC: 379.38 scf/lbmol
      - Water MW: 18.015 lb/lbmol
      - Water density at 60F: 350.2 lb/bbl

      stb/mmscf = [y_H2O/(1-y_H2O)] x [1e6/379.38] x [18.015/350.2]
                = [y_H2O/(1-y_H2O)] x 135.61

    Args:
        y_H2O: Water mole fraction in wet gas (mol/mol)

    Returns:
        Water content in stb per mmscf of dry gas
    """
    if y_H2O <= 0:
        return 0.0
    if y_H2O >= 1:
        raise ValueError("y_H2O must be less than 1")

    CONV_FACTOR = 135.61
    return y_H2O / (1.0 - y_H2O) * CONV_FACTOR


def y_h2o_to_lb_mmscf(y_H2O: float) -> float:
    """
    Convert water mole fraction in wet gas to lb/mmscf of dry gas.

    Args:
        y_H2O: Water mole fraction in wet gas (mol/mol)

    Returns:
        Water content in lb per mmscf of dry gas
    """
    if y_H2O <= 0:
        return 0.0
    if y_H2O >= 1:
        raise ValueError("y_H2O must be less than 1")

    # At SC: 1 mmscf = 2635.88 lbmol, MW_water = 18.015
    CONV_FACTOR = 47476.0
    return y_H2O / (1.0 - y_H2O) * CONV_FACTOR


def ppm_to_molality(ppm_NaCl: float) -> float:
    """
    Convert ppm (mg/kg solution) NaCl to molality.

    Args:
        ppm_NaCl: Salt concentration in ppm (mg NaCl per kg solution)

    Returns:
        Molality in mol NaCl / kg water
    """
    if ppm_NaCl <= 0:
        return 0.0
    # ppm = mg/kg solution = g/1000kg solution
    # For dilute solutions: kg solution ≈ kg water
    # More precisely: wt% = ppm / 10000
    wt_pct = ppm_NaCl / 10000.0
    return wt_pct_to_molality(wt_pct)


def pascal_to_psia(P_Pa: float) -> float:
    """Convert Pascal to psia."""
    return P_Pa / 6894.757


# =============================================================================
# Flexible Unit Input Helpers
# =============================================================================


# =============================================================================
# Gas-Gas BIP Database (Literature Values)
# =============================================================================
# Sources: GPSA Engineering Data Book, Knapp et al., various EOS studies
# Convention: GAS_GAS_BIPS[(gas_a, gas_b)] = kij
# Unspecified pairs default to 0.0

GAS_GAS_BIPS = {
    ('CH4', 'CO2'): 0.12,      ('CO2', 'C2H6'): 0.13,
    ('CO2', 'C3H8'): 0.135,    ('CO2', 'N2'): -0.02,
    ('CO2', 'H2S'): 0.097,     ('CO2', 'H2'): 0.0,
    ('CO2', 'nC4H10'): 0.13,   ('CO2', 'iC4H10'): 0.13,
    ('CH4', 'C2H6'): 0.0026,   ('CH4', 'C3H8'): 0.014,
    ('CH4', 'N2'): 0.036,      ('CH4', 'H2S'): 0.08,
    ('CH4', 'H2'): 0.0,        ('CH4', 'nC4H10'): 0.02,
    ('CH4', 'iC4H10'): 0.02,   ('H2', 'N2'): 0.0,
    ('H2S', 'N2'): 0.17,       ('C2H6', 'N2'): 0.04,
    ('C3H8', 'N2'): 0.08,      ('H2', 'H2S'): 0.0,
    ('C2H6', 'H2S'): 0.085,    ('C3H8', 'H2S'): 0.08,
    ('C2H6', 'H2'): 0.0,       ('C3H8', 'H2'): 0.0,
    ('H2', 'nC4H10'): 0.0,     ('H2', 'iC4H10'): 0.0,
    ('C2H6', 'C3H8'): 0.001,   ('C2H6', 'nC4H10'): 0.01,
    ('C3H8', 'nC4H10'): 0.003,
}


def get_gas_gas_bip(gas_a: str, gas_b: str) -> float:
    """Get gas-gas BIP from database. Returns 0.0 for unknown pairs."""
    if gas_a == gas_b:
        return 0.0
    for key in [(gas_a, gas_b), (gas_b, gas_a)]:
        if key in GAS_GAS_BIPS:
            return GAS_GAS_BIPS[key]
    return 0.0


# =============================================================================
# Multi-Component Flash Calculator (Curtis Whitson scheme, Feb 2026)
# =============================================================================
# =============================================================================
# S&W-Specific K-Value Initialization
# =============================================================================
# Component-specific K-value parameters fitted to S&W binary VLE results.
# All light gases use the Cross form:
#   ln(K) = a + b(Tc/T) + c·ln(P/Pc) + d(Tc/T)² + e·ln(P/Pc)² + f(Tc/T)·ln(P/Pc)
# Heavy HCs (C5+) use LogLinear + floor(K=10):
#   ln(K) = a + b(Tc/T) + c·ln(P/Pc), K = max(K, 10)
# Water uses a universal 6-parameter T-P correlation.
#
# Fitted across: 14.7–15000 psia (1–1034 bar), 32–300°F (273–422 K)
# using 500 binary VLE evaluations per component (20 T × 25 P, log-spaced P).
# Fitting: robust Huber loss (f_scale=0.5) with 10 random restarts.

_SW_KVALUE_PARAMS = {
    # Light gases: Cross form [a, b, c, d, e, f]
    # Fitted using proposed Burgoyne & Nielsen 2026 freshwater kij_AQ forms (Feb 2026)
    'H2':     [6.4295, 25.5844, -0.5985, -50.0000, -0.0007, -3.2598],
    'He':     [9.7370, 50.0000, -1.0874, 50.0000, 0.0039, 10.0747],  # He extension 2026-10-02; b, d at bounds
    'CO2':    [-5.9974, 26.3804, -0.9380, -16.3941, 0.0607, 0.3688],
    'N2':     [1.4998, 36.4929, -0.6419, -50.0000, 0.0110, -0.6328],
    'H2S':    [-1.0549, 7.7334, -1.3646, -3.4035, 0.0850, 0.8651],
    'CH4':    [-2.7107, 36.5276, -0.7040, -33.2023, 0.0312, -0.1419],
    'C2H6':   [-9.8804, 40.0208, -0.9108, -22.8267, 0.0756, 0.4366],
    'C3H8':   [-9.8805, 33.3750, -1.0803, -15.1332, 0.0836, 0.6959],
    'iC4H10': [-8.8362, 29.1657, -1.0755, -11.0413, 0.0685, 0.7280],
    'nC4H10': [-8.4159, 27.0161, -1.0886, -10.2525, 0.0613, 0.7515],
}

_SW_KVALUE_HEAVY = {
    # Heavy HCs: LogLinear form [a, b, c] + floor=10
    'iC5H12':  [6.5325, 3.4733, -0.0386],
    'nC5H12':  [6.2726, 3.7905, -0.0083],
    'nC6H14':  [4.5498, 6.4018, 0.1051],
    'nC7H16':  [2.6475, 8.9734, 0.1954],
    'nC8H18':  [0.3846, 11.9724, 0.2711],
    'nC10H22': [3.8490, -1.1163, -0.0764],
}

# Water K-value: ln(K_H2O) = a + b/T + c·ln(P) + d/T² + e·ln(P)/T + f·ln(P)²
_SW_KVALUE_WATER = [34.3692, -1873.3949, -3.2671, -555202.1539, 42.1759, 0.0804]


def _sw_kvalue_init(names: list, Tc: np.ndarray, Pc: np.ndarray,
                    omega: np.ndarray, T_K: float, P_Pa: float) -> np.ndarray:
    """
    S&W-specific K-value initialization for gas-water flash.

    Returns array of K-values for all components, using correlations fitted
    to binary S&W VLE results. Eliminates the K < 1 violations that plague
    Wilson initialization for gas-water systems.

    Args:
        names: component name list (must include 'H2O')
        Tc, Pc, omega: arrays of critical properties
        T_K: temperature (K)
        P_Pa: pressure (Pa)

    Returns:
        K: array of K-values (one per component)
    """
    nc = len(names)
    K = np.ones(nc)
    T = T_K
    P = P_Pa

    for i, name in enumerate(names):
        if name == 'H2O':
            # Universal water K-value (6-param T-P fit)
            a, b, c, d, e, f = _SW_KVALUE_WATER
            K[i] = np.exp(a + b/T + c*np.log(P) + d/T**2
                          + e*np.log(P)/T + f*np.log(P)**2)

        elif name in _SW_KVALUE_PARAMS:
            # Light gas: Cross form
            p = _SW_KVALUE_PARAMS[name]
            Tr_inv = Tc[i] / T
            lnPr = np.log(P / Pc[i])
            K[i] = np.exp(p[0] + p[1]*Tr_inv + p[2]*lnPr
                          + p[3]*Tr_inv**2 + p[4]*lnPr**2
                          + p[5]*Tr_inv*lnPr)

        elif name in _SW_KVALUE_HEAVY:
            # Heavy HC: LogLinear + floor
            p = _SW_KVALUE_HEAVY[name]
            Tr_inv = Tc[i] / T
            lnPr = np.log(P / Pc[i])
            K[i] = max(np.exp(p[0] + p[1]*Tr_inv + p[2]*lnPr), 10.0)

        else:
            # Fallback: standard Wilson for unknown components
            K[i] = (Pc[i] / P) * np.exp(
                5.373 * (1.0 + omega[i]) * (1.0 - Tc[i] / T))

    return np.clip(K, 1e-10, 1e10)


class SWMultiComponentFlash:
    """
    N-component S&W gas-water flash on Soreide & Whitson's own procedure
    (S&W 1992 Eqs 10a/10b, "procedure 1"): ONE equilibrium in which the
    aqueous (liquid-root) phase uses kij_AQ for gas-water pairs and the
    non-aqueous (vapour-root) phase uses kij_NA, with the vapour carrying its
    equilibrium water. K_i = gamma_i * phi_i^L(x; kij_AQ) / phi_i^V(y; kij_NA).

    Since 3.10.0 this replaces the dual flash (kij_AQ in both phases for x,
    kij_NA in both for y). Gas-gas BIPs are the same in both phases.

    Usage:
        flash = SWMultiComponentFlash(['H2O', 'CH4', 'CO2', 'N2'])
        result = flash.calc_equilibrium(T_K, P_Pa, z)
    """

    def __init__(self, component_names: List[str], salinity_molal: float = 0.0,
                 framework: str = 'default', salinity_method: str = 'gamma_phi'):
        if 'H2O' not in component_names:
            raise ValueError("H2O must be in component list")
        framework = normalise_framework(framework)
        self.names = list(component_names)
        self.nc = len(self.names)
        self.salinity = salinity_molal
        self.framework = framework
        self.salinity_method = salinity_method
        self.iw = self.names.index('H2O')
        self.Tc = np.array([COMPONENTS[n].Tc for n in self.names])
        self.Pc = np.array([COMPONENTS[n].Pc for n in self.names])
        self.omega = np.array([COMPONENTS[n].omega for n in self.names])
        self.Tb = np.array([COMPONENTS[n].Tb for n in self.names])
        self._last_vlle_warning = False

    def _calc_alpha(self, T_K: float) -> np.ndarray:
        alpha = np.zeros(self.nc)
        for i in range(self.nc):
            if self.names[i] == 'H2O':
                Tr_w = T_K / self.Tc[i]
                alpha[i] = alpha_water_soreide(Tr_w, self.salinity)
            else:
                alpha[i] = alpha_standard_pr(T_K / self.Tc[i], self.omega[i])
        return alpha

    def _calc_ai_bi(self, T_K: float) -> Tuple[np.ndarray, np.ndarray]:
        alpha = self._calc_alpha(T_K)
        ai = OMEGA_A * (R_GAS * self.Tc)**2 * alpha / self.Pc
        bi = OMEGA_B * R_GAS * self.Tc / self.Pc
        return ai, bi

    def build_kij_matrix(self, T_K: float, mode: str = 'AQ') -> np.ndarray:
        """Build N×N kij matrix. mode='AQ' or 'NA' for gas-water pairs.

        Results are cached per (T_K, mode) since the matrix only depends on
        temperature, mode, and instance-level constants (salinity, framework,
        component list) that don't change between calls.
        """
        cache_key = (T_K, mode)
        if hasattr(self, '_kij_cache'):
            cached = self._kij_cache.get(cache_key)
            if cached is not None:
                return cached.copy()
        else:
            self._kij_cache = {}

        kij = np.zeros((self.nc, self.nc))
        for i in range(self.nc):
            for j in range(i + 1, self.nc):
                ni, nj = self.names[i], self.names[j]
                if ni == 'H2O' or nj == 'H2O':
                    gas = nj if ni == 'H2O' else ni
                    if mode == 'AQ':
                        val = get_kij_aq(gas, T_K, self.salinity,
                                         framework=self.framework)
                        # The default framework keeps kij_AQ freshwater-only;
                        # the 'embedded' salinity_method adds the fitted
                        # delta_kij here (sw_original already embeds salinity
                        # via get_kij_aq).
                        if (self.salinity_method == 'embedded'
                                and self.framework == 'default'
                                and self.salinity > 0
                                and gas in EMBEDDED_SALINITY_PARAMS_DEFAULT):
                            val += calc_embedded_delta_kij(
                                gas, T_K, self.salinity,
                                params=EMBEDDED_SALINITY_PARAMS_DEFAULT[gas])
                        # sw_original gases without an embedded csw term (H2S,
                        # H2, He) would otherwise get NO salting under
                        # 'embedded'; fall back to the default delta.
                        elif (self.salinity_method == 'embedded'
                                and self.framework == 'sw_original'
                                and self.salinity > 0
                                and gas not in _SW_GASES_WITH_EMBEDDED_SALINITY
                                and gas in EMBEDDED_SALINITY_PARAMS_DEFAULT):
                            val += calc_embedded_delta_kij(gas, T_K, self.salinity)
                    else:
                        val = get_kij_na(gas, T_K)
                else:
                    val = get_gas_gas_bip(ni, nj)
                kij[i, j] = val
                kij[j, i] = val

        self._kij_cache[cache_key] = kij.copy()
        return kij


    def _calc_fugacity_fast(self, comp: np.ndarray, Ai: np.ndarray, Bi: np.ndarray,
                            sqrt_Ai: np.ndarray, onemk: np.ndarray,
                            phase: str = 'liquid') -> np.ndarray:
        """
        Fast fugacity coefficient calculation with precomputed T/P-dependent quantities.

        Used by flash_tp and _calc_x_with_kij to avoid recomputing ai, bi, Ai, Bi
        on every iteration when only compositions change.
        """
        Aij = np.outer(sqrt_Ai, sqrt_Ai) * onemk

        A_mix = np.einsum('i,j,ij', comp, comp, Aij)
        B_mix = np.dot(comp, Bi)

        if B_mix < 1e-15 or A_mix < 1e-15:
            return np.ones(len(comp))

        roots = solve_cubic_eos(A_mix, B_mix)
        if not roots:
            return np.full(len(comp), np.nan)
        Z = roots[0] if phase == 'liquid' else roots[-1]

        sum_xA = Aij @ comp
        Bi_over_B = Bi / B_mix
        sum_xA_over_A = sum_xA / A_mix

        phi = np.zeros(len(comp))
        for i in range(len(comp)):
            phi[i] = calc_fugacity_coeff(Z, A_mix, B_mix, Bi_over_B[i], sum_xA_over_A[i])
        return phi

    def _wilson_k_values(self, T_K: float, P_Pa: float) -> np.ndarray:
        """
        S&W-specific K-value initialization for gas-water flash.

        Replaces the standard Wilson correlation with component-specific fits
        derived from binary S&W VLE results across 1–1034 bar, 273–422 K.

        The standard Wilson correlation K = (Pc/P)·exp(5.373(1+ω)(1-Tc/T))
        was developed for hydrocarbon mixtures and gives qualitatively wrong
        K-values (K < 1) for many gas-water systems at moderate conditions.
        For example, Wilson predicts K_H2S < 1 at 44% of tested conditions,
        even though H2S always prefers the vapor phase in gas-water equilibria.

        These replacement correlations ensure K_gas > 1 for all gas components
        at all conditions in the valid range, providing a reliable starting
        point for successive substitution convergence.

        Light gases (H2 through nC4H10) use the 'Cross' form:
          ln(K) = a + b(Tc/T) + c·ln(P/Pc) + d(Tc/T)² + e·ln(P/Pc)² + f(Tc/T)·ln(P/Pc)
        where the cross term f(Tc/T)·ln(P/Pc) captures the T-P interaction
        characteristic of gas-water equilibria.

        Heavy hydrocarbons (C5+) use a simpler LogLinear form with a floor:
          ln(K) = a + b(Tc/T) + c·ln(P/Pc),  K = max(K, 10)
        These always have K >> 1, so quantitative accuracy matters less.

        Water uses a universal 6-parameter fit in T and P.

        See: code/fit_flash_kvalues.py for the reproducible fitting procedure.
        See: data/flash_kvalue_init_method.md for methodology documentation.
        """
        return _sw_kvalue_init(self.names, self.Tc, self.Pc, self.omega,
                               T_K, P_Pa)

    def calc_gamma(self, T_K: float, P_bar: float = 100.0,
                   salinity_molal: Optional[float] = None,
                   ks_override: Optional[Dict[str, float]] = None) -> np.ndarray:
        """
        Calculate Sechenov activity coefficients for gamma-phi flash.

        γ_i = 10^(ks_i × m) for gases
        γ_H2O = 1.0

        Uses get_sechenov_ks() for gas-specific ks routing ('default' framework):
        - CO2: Dubessy et al. 2005 extended Sechenov (+ constant offset)
        - H2S: Akinfiev et al. 2016 Pitzer model (+ constant offset)
        - All others (HCs, N2, H2): S&W Equation 8 with Tb

        In 'sw_original', gases whose kij_AQ already embeds salinity
        (HC/CO2/N2) are skipped here to avoid double-counting salting-out.

        Args:
            T_K: Temperature in Kelvin
            P_bar: Pressure in bar (needed for Duan 2003 CO2). Default 100.
            salinity_molal: Override salinity (defaults to self.salinity)
            ks_override: Optional dict of {gas_name: ks_value} to override
                         the default routing for specific gases

        Returns:
            Array of activity coefficients (one per component)
        """
        m = salinity_molal if salinity_molal is not None else self.salinity
        gamma = np.ones(self.nc)

        if m <= 0:
            return gamma

        for i in range(self.nc):
            if self.names[i] != 'H2O':
                # sw_original embeds salinity directly in kij_AQ for these gases;
                # applying a Sechenov gamma as well would double-count salting-out.
                if (self.framework == 'sw_original'
                        and self.names[i] in _SW_GASES_WITH_EMBEDDED_SALINITY):
                    continue
                if ks_override and self.names[i] in ks_override:
                    ks = ks_override[self.names[i]]
                else:
                    ks = get_sechenov_ks(self.names[i], T_K, m, P_bar,
                                        framework=self.framework)
                gamma[i] = 10.0**(ks * m)

        return gamma

    def _rust_matches(self) -> bool:
        """True if the Rust flash kernel computes what the Python path would.

        Rust implements the 'default' framework with salinity in the water
        alpha and the embedded delta_kij in AQ BIPs (and unity gamma). Python
        adds the delta only for salinity_method='embedded', so any other
        pairing with salt present ('gamma_phi', 'explicit') takes the Python
        path. 'sw_original' has no Rust implementation.
        """
        if self.framework != 'default':
            return False
        return self.salinity_method == 'embedded' or self.salinity <= 0

    def flash_tp(self, T_K: float, P_Pa: float, z: np.ndarray,
                 gamma: Optional[np.ndarray] = None,
                 max_iter: int = 200,
                 tol: float = 1e-10) -> Tuple[float, np.ndarray, np.ndarray, bool]:
        """
        Procedure-1 TP flash: successive substitution with a robust RR solver,
        the liquid (aqueous) root evaluated with kij_AQ and the vapour
        (non-aqueous) root with kij_NA for gas-water pairs.

        Args:
            T_K: Temperature in Kelvin
            P_Pa: Pressure in Pascal
            z: Feed composition
            gamma: Optional activity coefficient array for gamma-phi salting
                   out, K_i = γ_i × φ_i^L / φ_i^V (salt does not enter the
                   vapour).
            max_iter: Maximum SS iterations
            tol: Convergence tolerance on K-values

        Returns: V (vapor fraction), x (liquid), y (vapor), converged (bool)

        When successive substitution collapses onto the trivial solution
        (all K -> 1; e.g. a feed so dilute in gas that the trial vapor stays
        water-dominated and both phases take the liquid root), a tangent-plane
        stability test decides. A stable feed returns single phase, converged:
        V = 0 when water is the majority component (x = z), else V = 1 (y = z).
        The other composition is the incipient-phase stationary point, or the
        feed itself when no such phase exists on the cubic. An unstable feed
        is re-flashed from K seeded by the stability test. converged is False
        only if the result is still trivial or the test is inconclusive.
        BIPs follow phase identity (see _phi): kij_AQ for a water-rich
        liquid-root phase, kij_NA for any other, in SS, the feed and every
        stability trial alike.
        """
        z = np.asarray(z, dtype=float)
        z = z / np.sum(z)

        # Rust implements the 'default' framework (S&W water alpha with NaCl
        # molality, procedure-1 kij_AQ + embedded delta_kij in the liquid,
        # kij_NA in the vapour); see _rust_matches for the qualifying pairings.
        # 'sw_original' takes the Python path.
        if _RUST_AVAILABLE and self._rust_matches():
            try:
                gamma_arr = np.asarray(gamma, dtype=float) if gamma is not None \
                    else np.ones(self.nc)
                V, x_r, y_r, conv_r = _rust.flash_tp_rust(
                    T_K, P_Pa, z.tolist(), list(self.names),
                    self.salinity, gamma_arr.tolist(),
                )
                return V, np.array(x_r), np.array(y_r), conv_r
            except (ImportError, AttributeError):
                pass

        # Precompute T/P-dependent quantities (constant across SS iterations)
        ai, bi = self._calc_ai_bi(T_K)
        RT = R_GAS * T_K
        Ai = ai * P_Pa / RT**2
        Bi = bi * P_Pa / RT
        sqrt_Ai = np.sqrt(Ai)
        onemk_L = 1.0 - self.build_kij_matrix(T_K, 'AQ')
        onemk_V = 1.0 - self.build_kij_matrix(T_K, 'NA')

        # Activity coefficients (default = 1 = no salinity effect)
        if gamma is None:
            gamma_eff = np.ones(self.nc)
        else:
            gamma_eff = np.asarray(gamma, dtype=float)

        # Initialize K-values (S&W K-value fits + gamma for initial estimate)
        K0 = self._wilson_k_values(T_K, P_Pa) * gamma_eff
        K0[self.iw] = min(K0[self.iw], 0.01)

        eos = (Ai, Bi, sqrt_Ai, {'liquid': onemk_L, 'vapor': onemk_V})
        K, converged = self._ss_iterate(z, K0, eos, gamma_eff, max_iter, tol)

        # SS collapsed onto K = 1: both labelled phases took one composition,
        # so V says nothing. Settle it with a stability test instead.
        if _is_trivial_k(K):
            verdict = self._resolve_trivial(z, K0, eos, gamma_eff, max_iter, tol)
            if verdict is not None and verdict[0] == 'stable':
                _, feed_liquid, incipient = verdict
                if feed_liquid:
                    return 0.0, z.copy(), incipient, True
                return 1.0, incipient, z.copy(), True
            if verdict is not None:
                K, converged = self._ss_iterate(z, verdict[1], eos, gamma_eff,
                                                max_iter, tol)

        # Final compositions with converged K
        V, x, y = solve_rachford_rice(z, K)
        x = np.clip(x, 1e-15, None)
        y = np.clip(y, 1e-15, None)
        x = x / np.sum(x)
        y = y / np.sum(y)
        if _is_trivial_k(K):
            converged = False
        return V, x, y, converged

    def _phi(self, comp: np.ndarray, eos: tuple, phase: str) -> np.ndarray:
        """Fugacity coefficients of comp on the given root with its phase's BIPs.

        Procedure 1 gives the AQUEOUS phase kij_AQ and every other phase
        kij_NA. A phase is aqueous when it is on the liquid root AND water is
        its majority component; a vapour, or a gas-rich liquid (e.g. liquid
        CO2 or H2S), takes kij_NA. Choosing by root label alone would evaluate
        one gas-rich phase with both sets and manufacture a split where there
        is one phase (1 ppm water in CH4 at 280 K, 1 bar: K_w = 0.986, V = 0).
        """
        Ai, Bi, sqrt_Ai, onemk = eos
        aqueous = phase == 'liquid' and comp[self.iw] > 0.5
        return self._calc_fugacity_fast(comp, Ai, Bi, sqrt_Ai,
                                        onemk['liquid' if aqueous else 'vapor'], phase)

    def _ss_iterate(self, z: np.ndarray, K: np.ndarray, eos: tuple,
                    gamma_eff: np.ndarray, max_iter: int,
                    tol: float) -> Tuple[np.ndarray, bool]:
        """Damped successive substitution from K. Returns (K, converged)."""
        K = K.copy()
        converged = False
        damp = 0.5
        prev_err = np.inf
        for it in range(max_iter):
            # Robust RR solver (Nielsen & Lia 2022)
            V, x, y = solve_rachford_rice(z, K)
            x = np.clip(x, 1e-15, None)
            y = np.clip(y, 1e-15, None)
            x = x / np.sum(x)
            y = y / np.sum(y)

            phi_L = self._phi(x, eos, 'liquid')
            phi_V = self._phi(y, eos, 'vapor')

            # Cubic solve failed (no valid Z root): stop rather than iterate on NaN
            if not (np.all(np.isfinite(phi_L)) and np.all(np.isfinite(phi_V))):
                break

            # Gamma-phi K-value: K_i = γ_i × φ_i^L / φ_i^V
            K_new = np.clip(gamma_eff * phi_L / (phi_V + 1e-30), 1e-10, 1e10)

            err = np.max(np.abs(K_new / K - 1.0))
            if err < tol:
                converged = True
                K = K_new
                break

            # Adaptive damping: accelerate when converging, brake when stalling
            if err < prev_err:
                damp = min(damp * 1.1, 0.95)
            else:
                damp = max(damp * 0.5, 0.1)
            prev_err = err

            K = K * (K_new / K)**damp
        return K, converged

    def _stability_trial(self, lnf_feed: np.ndarray, seed: np.ndarray,
                         trial_phase: str, eos: tuple, ln_gamma: np.ndarray,
                         max_iter: int, tol: float) -> Optional[Tuple[float, np.ndarray]]:
        """
        Tangent-plane stationary point by direct substitution (Michelsen 1982):
        ln Y_i = ln f_i(z) - ln phi_i(y), less ln gamma_i for a liquid trial.

        Returns (sum Y, normalised y), or None when the cubic fails or the
        search does not settle (inconclusive).
        """
        lnY = np.log(np.clip(seed / np.sum(seed), 1e-300, None))
        for _ in range(max_iter):
            Y = np.exp(lnY)
            phi = self._phi(Y / np.sum(Y), eos, trial_phase)
            if not np.all(np.isfinite(phi)):
                return None
            lnY_new = lnf_feed - np.log(phi)
            if trial_phase == 'liquid':
                lnY_new = lnY_new - ln_gamma
            step = np.max(np.abs(lnY_new - lnY))
            lnY = lnY_new
            if step < tol:
                Y = np.exp(lnY)
                return float(np.sum(Y)), Y / np.sum(Y)
        return None

    def _resolve_trivial(self, z: np.ndarray, K0: np.ndarray, eos: tuple,
                         gamma_eff: np.ndarray, max_iter: int, tol: float):
        """
        Stability test on the feed after SS collapsed onto K = 1.

        The feed is taken as aqueous (liquid root, with gamma) when water is
        the majority component, else as the non-aqueous phase (vapor root).
        Vapor-like trials seeded from K0*z and from the gas components, and
        liquid-like trials seeded from z/K0 and from pure water, search for a
        second phase; any unstable trial wins.

        Returns ('stable', feed_liquid, incipient) where incipient is the
        opposite-phase stationary point (the feed itself when that trial
        collapsed, i.e. no such phase exists on the cubic), ('split', K) with
        K seeded from an unstable trial, or None when inconclusive.
        """
        feed_liquid = bool(z[self.iw] > 0.5)
        ln_gamma = np.log(gamma_eff)
        zc = np.clip(z, 1e-300, None)
        phi_z = self._phi(zc, eos, 'liquid' if feed_liquid else 'vapor')
        if not np.all(np.isfinite(phi_z)):
            return None
        lnf = np.log(zc) + np.log(phi_z) + (ln_gamma if feed_liquid else 0.0)

        # Wilson-type seeds alone can start water-dominated and collapse onto
        # the feed even when a split exists, so each trial phase also gets a
        # near-pure seed: gas-only for the vapor, water-only for the liquid.
        not_w = np.arange(len(z)) != self.iw
        gas_seed = np.where(not_w, zc, 0.0) + 1e-10
        water_seed = np.where(not_w, 1e-10, 1.0)
        incipient = z.copy()
        seeds = (('vapor', K0 * zc), ('vapor', gas_seed),
                 ('liquid', zc / K0), ('liquid', water_seed))
        for phase, seed in seeds:
            res = self._stability_trial(lnf, seed, phase, eos, ln_gamma,
                                        max_iter, tol)
            if res is None:
                return None
            sum_Y, y = res
            if _is_trivial_k(y / zc):
                continue
            if sum_Y > 1.0 + STABILITY_TM_TOL:
                return 'split', (y / zc if phase == 'vapor' else zc / y)
            if (phase == 'vapor') == feed_liquid:
                incipient = y
        return 'stable', feed_liquid, incipient

    def calc_equilibrium(self, T_K: float, P_Pa: float, z: np.ndarray,
                         salinity_method: str = 'gamma_phi',
                         ks_override: Optional[Dict[str, float]] = None,
                         salinity_for_sechenov: float = 0.0) -> Dict:
        """
        S&W equilibrium on procedure 1 (S&W 1992 Eqs 10a/10b): one flash with
        kij_AQ in the aqueous phase and kij_NA in the non-aqueous phase.

        Salinity methods:
        - 'gamma_phi': Activity coefficient γ_i = 10^(ks×m) in the aqueous
          K-value update (freshwater kij_AQ). Exact mass balance.
        - 'explicit': Freshwater flash first, then post-solve Sechenov
          correction (S&W Eq 8). Slight mass balance error for concentrated
          systems.
        - 'embedded': Salinity in kij_AQ: the fitted delta_kij for 'default';
          S&W's own csw terms for 'sw_original' (H2S, H2 and He fall back to
          the default delta_kij).

        Args:
            T_K: Temperature in Kelvin
            P_Pa: Pressure in Pascal
            z: Feed composition
            salinity_method: 'gamma_phi', 'explicit', or 'embedded'
            ks_override: Optional dict {gas_name: ks_value} for gases
                         where Eq 8 may not apply
            salinity_for_sechenov: (Deprecated) if > 0 with 'gamma_phi',
                         uses explicit Sechenov at this molality.

        Returns dict with:
            'x_aq': Aqueous phase mole fractions
            'y_na': Non-aqueous phase mole fractions
            'K_true': K-values y_na/x_aq
            'V_aq', 'V_na': Vapour fraction of the single flash (equal; both
                            keys kept for callers that read either)
            'converged_aq', 'converged_na': Convergence flag (equal)
            'gamma': Activity coefficients used (if gamma_phi)
            'component_names': Component name list
        """
        z = np.asarray(z, dtype=float) / np.sum(z)

        if salinity_method not in ('gamma_phi', 'explicit', 'embedded'):
            raise ValueError(
                f"Unsupported salinity_method: {salinity_method!r}. "
                "calc_equilibrium implements 'gamma_phi', 'explicit', or "
                "'embedded'. Aliases ('sechenov', 'auto') are normalised to "
                "'gamma_phi' by SoreideWhitson before reaching this engine.")

        if salinity_for_sechenov > 0 and salinity_method == 'gamma_phi':
            salinity_method = 'explicit'

        gamma_aq = None
        if salinity_method == 'gamma_phi' and self.salinity > 0:
            P_bar = P_Pa / 1e5
            gamma_aq = self.calc_gamma(T_K, P_bar=P_bar, ks_override=ks_override)

        V, x_aq, y_na, converged = self.flash_tp(T_K, P_Pa, z, gamma=gamma_aq)
        K_true = np.where(x_aq > 1e-15, y_na / x_aq, 1e10)

        result = {
            'x_aq': x_aq, 'y_na': y_na, 'K_true': K_true,
            'V_aq': V, 'V_na': V,
            'converged_aq': converged, 'converged_na': converged,
            'component_names': self.names,
            'salinity_method': salinity_method,
            'vlle_warning': self._last_vlle_warning,
        }
        if gamma_aq is not None:
            result['gamma'] = gamma_aq

        # Explicit Sechenov post-correction (backward compat or explicit request)
        if salinity_method == 'explicit':
            m = salinity_for_sechenov if salinity_for_sechenov > 0 else self.salinity
            if m > 0:
                T_C = T_K - 273.15
                x_brine = x_aq.copy()
                for i in range(self.nc):
                    if self.names[i] != 'H2O':
                        if ks_override and self.names[i] in ks_override:
                            ks = ks_override[self.names[i]]
                        else:
                            ks = sw_equation_8_ks(T_C, self.Tb[i])
                        x_brine[i] = x_aq[i] * 10**(-ks * m)
                x_brine[self.iw] = 1.0 - np.sum(x_brine) + x_brine[self.iw]
                result['x_aq_brine'] = x_brine

        return result


# =============================================================================
# Main Multi-Component API
# =============================================================================
def _flash_with_feed_retries(flash, T_K, P_Pa, gas_vec, salinity_method):
    """Two-phase gas-brine flash, retrying with increasing water in the feed.

    Returns the first result that is two-phase and converged on both sides;
    if none is, returns the last one with two_phase=False and a warning.
    """
    # The y_* inputs are the dry EQUILIBRIUM VAPOR composition. A
    # water-dominated feed strips the more-soluble gases into the liquid,
    # so the equilibrium vapor drifts off the requested composition (a
    # 95/5 water/gas feed depletes dry-basis CO2 from 0.73 to ~0.65 for
    # CH4+CO2 at 50 MPa, biasing x_CO2 ~10% low). A gas-excess feed pins
    # the vapor at the requested composition; single-gas results are
    # feed-independent (unique tie-line). Near the water boiling curve a
    # two-phase solution only exists for water-rich feeds (feed water must
    # lie between the liquid and vapor water mole fractions), so retry
    # with increasing water fraction until both flashes are two-phase.
    result = None
    for w_frac in (0.5, 0.9, 0.95, 0.98):
        z = np.concatenate(([w_frac], (1.0 - w_frac) * gas_vec))
        result = flash.calc_equilibrium(T_K, P_Pa, z,
                                        salinity_method=salinity_method)
        V_aq = result.get('V_aq', np.nan)
        V_na = result.get('V_na', np.nan)
        if (result.get('converged_aq', False)
                and result.get('converged_na', False)
                and 1e-6 < V_aq < 1 - 1e-6
                and 1e-6 < V_na < 1 - 1e-6
                and result['x_aq'][0] > 0.5):
            break
    else:
        # Every feed came back single-phase or unconverged, so x_aq/y_na are
        # the flash feed itself, not an equilibrium. Say so.
        warnings.warn(
            f"SoreideWhitson: no two-phase gas-brine split found at {P_Pa / 1e5:.1f} bar, "
            f"{T_K - 273.15:.1f} degC; the returned compositions are the flash feed, "
            f"not an equilibrium (outside the model's two-phase region).",
            RuntimeWarning, stacklevel=3)
        result['two_phase'] = False
    return result


def calc_gas_brine_equilibrium(
    salinity_wt_pct: float,
    temperature_F: float,
    pressure_psia: float,
    y_CH4: float = 0.0,
    y_C2H6: float = 0.0,
    y_C3H8: float = 0.0,
    y_nC4H10: float = 0.0,
    y_iC4H10: float = 0.0,
    y_CO2: float = 0.0,
    y_N2: float = 0.0,
    y_H2S: float = 0.0,
    y_H2: float = 0.0,
    method: str = 'flash',
    salinity_method: str = 'gamma_phi',
    framework: str = 'default',
    y_He: float = 0.0,
) -> Tuple[Dict[str, float], Dict[str, float]]:
    """
    Calculate gas-brine equilibrium using Soreide-Whitson framework.

    The y_* inputs are the dry-basis EQUILIBRIUM VAPOR composition: the feed
    is gas-excess (with water-rich retries near the boiling curve) so the
    equilibrium vapor matches the requested y_*. One procedure-1 flash (S&W
    1992 Eqs 10a/10b) gives both the dissolved gas and the water content.
    method='flash' is the only method; the binary dry-vapour 'henry' route was
    removed in 3.10.0.

    SALINITY_METHOD (salting-out approach):
    - 'gamma_phi' (default, RECOMMENDED): Freshwater EOS + Sechenov activity
      coefficient γ_i = 10^(ks_i × m) inside K-value update. Standard
      electrolyte thermodynamics. Exact mass balance. Trivial addition to
      the already customised S&W flash.

    - 'explicit': Freshwater flash + post-solve Sechenov correction (Eq 8).
      Algebraically equivalent to gamma_phi for dilute systems.

    - 'embedded': Salinity in kij_AQ: fitted delta_kij ('default'), or S&W
      Eqs 12-15 ('sw_original'; H2S, H2 and He use the default delta_kij).

    Args:
        salinity_wt_pct: Brine salinity in weight percent NaCl
        temperature_F: Temperature in degrees Fahrenheit
        pressure_psia: Pressure in psia
        y_*: Mole fractions of each gas in dry gas (will be normalized).
             y_He is last in the signature so positional calls are unaffected.
        method: 'flash' (the only method)
        salinity_method: 'gamma_phi', 'explicit', or 'embedded'
        framework: 'default' or 'sw_original' ('dropin' is a legacy alias)

    Returns:
        Tuple of:
        - x_gas: Dict of dissolved gas mole fractions in brine
        - water_content: Dict with 'y_H2O', 'stb_mmscf', 'lb_mmscf'
    """
    # Input validation
    if salinity_wt_pct < 0 or salinity_wt_pct >= 100:
        raise ValueError("Salinity must be between 0 and 100 wt%")
    if pressure_psia <= 0:
        raise ValueError("Pressure must be positive")
    if method != 'flash':
        raise ValueError(f"method={method!r} is not supported; the binary dry-vapour "
                         "'henry' route was removed in 3.10.0. Use method='flash'.")

    # Convert units
    T_K = fahrenheit_to_kelvin(temperature_F)
    P_Pa = psia_to_pascal(pressure_psia)
    salinity_molal = wt_pct_to_molality(salinity_wt_pct)

    # Build gas composition dict
    gas_comp = {name: y for name, y in (
        ('CH4', y_CH4), ('C2H6', y_C2H6), ('C3H8', y_C3H8), ('nC4H10', y_nC4H10),
        ('iC4H10', y_iC4H10), ('CO2', y_CO2), ('N2', y_N2), ('H2S', y_H2S),
        ('H2', y_H2), ('He', y_He)) if y > 0}

    if not gas_comp:
        raise ValueError("At least one gas component must have non-zero mole fraction")

    # Normalize
    total = sum(gas_comp.values())
    gas_comp = {k: v/total for k, v in gas_comp.items()}

    # Procedure-1 multi-component flash
    comp_names = ['H2O'] + list(gas_comp.keys())
    gas_vec = np.array([gas_comp[g] for g in comp_names[1:]])

    flash = SWMultiComponentFlash(comp_names,
                                  salinity_molal=salinity_molal,
                                  framework=framework,
                                  salinity_method=salinity_method)

    result = _flash_with_feed_retries(flash, T_K, P_Pa, gas_vec, salinity_method)

    x_gas = {}
    for i, name in enumerate(comp_names):
        if name != 'H2O':
            if salinity_method == 'explicit' and 'x_aq_brine' in result:
                x_gas[name] = result['x_aq_brine'][i]
            else:
                # gamma_phi: x_aq already includes salinity effect
                # embedded: x_aq already includes salinity effect
                x_gas[name] = result['x_aq'][i]

    # Water content: the non-aqueous phase of the same equilibrium
    y_H2O = result['y_na'][0]

    # Build water content result dict with multiple units
    water_content = {
        'y_H2O': y_H2O,
        'stb_mmscf': y_h2o_to_stb_mmscf(y_H2O),
        'lb_mmscf': y_h2o_to_lb_mmscf(y_H2O),
    }

    return x_gas, water_content


# =============================================================================
# Backward-Compatible Aliases
# =============================================================================

# Convenience factory for H2-water VLE (matches existing generate_figures.py usage)


# Correlation aliases for backward compatibility


