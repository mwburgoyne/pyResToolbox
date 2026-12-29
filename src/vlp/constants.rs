//! Named constants for the VLP module, mirroring the constants block at the
//! top of pyrestoolbox/nodal/nodal.py. Keep the two files in sync - the
//! Python module is the authoritative reference.

// ============================================================================
//  Physical constants
// ============================================================================
pub const MW_AIR: f64 = 28.97; // Molecular weight of air (lb/lb-mol)
pub const G_FT: f64 = 32.174; // Gravitational acceleration (ft/s^2)
pub const GC: f64 = 32.174; // Force conversion constant (lbm*ft/(lbf*s^2))
pub const G_SI: f64 = 9.80665; // Gravitational acceleration (m/s^2)
pub const R_GAS: f64 = 10.732; // Gas constant (psia*ft^3/(lb-mol*degR))
pub const P_ATM_PA: f64 = 101325.0; // Atmospheric pressure (Pa)

// ============================================================================
//  Unit conversions
// ============================================================================
pub const PSI_TO_PA: f64 = 6894.757; // psi -> Pa
pub const FT_TO_M: f64 = 0.3048; // ft -> m
pub const IN_TO_M: f64 = 0.0254; // inch -> m
pub const LBFT3_TO_KGM3: f64 = 16.01846; // lb/ft^3 -> kg/m^3
pub const CP_TO_PAS: f64 = 0.001; // cP -> Pa*s
pub const DYNECM_TO_NM: f64 = 0.001; // dyne/cm -> N/m
pub const CP_TO_LBFTS: f64 = 6.7197e-4; // cP -> lb/(ft*s)
pub const LB_TO_KG: f64 = 0.453592; // lb -> kg
pub const DYNCM_PER_LBM_S2: f64 = 453.592; // dyne/cm per lbm/s^2

// ============================================================================
//  Standard fluid and unit constants
// ============================================================================
pub const RHO_AIR_STC: f64 = 0.0765; // Air density at standard conditions (lb/scf)
pub const RHO_FW: f64 = 62.4; // Freshwater density (lb/ft^3)
pub const FT3_PER_BBL: f64 = 5.615; // ft^3 per barrel
pub const SEC_PER_DAY: f64 = 86400.0; // Seconds per day
pub const IN2_PER_FT2: f64 = 144.0; // in^2 per ft^2
pub const FW_GRAD: f64 = 0.433; // Freshwater pressure gradient (psi/ft)

// ============================================================================
//  HB (Hagedorn and Brown 1965) holdup constants
//  Hagedorn, A.R. and Brown, K.E. (1965), JPT 17(4)
// ============================================================================

// Dimensionless group coefficients (also used in BB liquid velocity number)
pub const DG_VEL: f64 = 1.938; // Velocity number coefficient
pub const DG_DIAM: f64 = 120.872; // Pipe diameter number coefficient
pub const DG_VISC: f64 = 0.15726; // Viscosity number coefficient

// Hagedorn and Brown (1965) holdup charts: custom fits by the author (M. Burgoyne,
// December 2026), not taken from any published fit, to a digitisation of the paper's
// Figs 12, 13 and 9; sums of sigmoids that level off past the chart ends. Mirrors nodal.py (see the
// comments there for ranges, errors and end handling).
pub const CNL_A0: f64 = -2.7639;
pub const CNL_A1: f64 = 0.2076;
pub const CNL_K1: f64 = 3.8502;
pub const CNL_M1: f64 = 1.8498;
pub const CNL_A2: f64 = 0.6367;
pub const CNL_K2: f64 = 1.5645;
pub const CNL_M2: f64 = 1.8471;
pub const YL_W1: f64 = 0.2139;
pub const YL_K1: f64 = 3.0118;
pub const YL_M1: f64 = 0.7522;
pub const YL_W2: f64 = 0.6696;
pub const YL_K2: f64 = 3.4328;
pub const YL_M2: f64 = 2.6813;
pub const YL_W3: f64 = 1.0 - YL_W1 - YL_W2;
pub const YL_K3: f64 = 5.4169;
pub const YL_M3: f64 = 1.9159;
pub const PSI_A1: f64 = 0.4547;
pub const PSI_B1: f64 = 17.857;
pub const PSI_C1: f64 = 119.53;
pub const PSI_A2: f64 = 0.1316;
pub const PSI_B2: f64 = 5952.756;
pub const PSI_C2: f64 = 321.72;
pub const PSI_A3: f64 = 0.2793;
pub const PSI_B3: f64 = 7.51;
pub const PSI_C3: f64 = 43.55;
// hbcharts='POLY': quartic fits of 3.10.3 and earlier, held at their chart limits
pub const HBP_CNL: [f64; 5] = [-2.69851, 0.1584095, -0.5509976, 0.5478492, -0.1219458];
pub const HBP_YL: [f64; 5] = [-0.10306578, 0.617774, -0.632946, 0.29598, -0.0401];
pub const HBP_PSI: [f64; 5] = [0.9116257, -4.821756, 1232.25, -22253.58, 116174.3];
pub const HBP_NL: (f64, f64) = (0.002, 0.4);
pub const HBP_LF1_MAX: f64 = 3.6722855;
pub const HBP_F2: (f64, f64) = (0.012, 0.09);

// Options of the marches, one bit each; 0 is every default (nodal.py _method_bits)
pub const OPT_HB_POLY: u8 = 1;
pub const OPT_IFT_AM: u8 = 2;
pub const OPT_UUS_PF: u8 = 4;

// f1 exponents
pub const F1_VG_EXP: f64 = 0.575; // Gas velocity number exponent
pub const F1_P_ATM: f64 = 14.7; // Atmospheric pressure reference (psia)

// f2 exponents
pub const F2_VISC_EXP: f64 = 0.38; // Viscosity number exponent
pub const F2_DIAM_EXP: f64 = 2.14; // Diameter number exponent

// Orkiszewski (1967), JPT 19(6) bubble flow
pub const ORK_VS: f64 = 0.8; // Bubble slip velocity (ft/s)
pub const ORK_LB_A: f64 = 1.071; // Bubble flow boundary coefficient
pub const ORK_LB_B: f64 = -0.2218; // Bubble flow boundary velocity coefficient
pub const ORK_LB_MIN: f64 = 0.13; // Minimum bubble flow boundary
// Bubble/HB smoothstep band about L_B (numerical choice; nodal.py _HB_BUBBLE_BAND)
pub const HB_BUBBLE_BAND: f64 = 0.1;

// HB Reynolds/friction dimensional constants
// Hagedorn and Brown (1965), JPT 17(4): two-phase Reynolds number
// NRe = 2.2e-2 * w / (D * muL^HL * muG^(1-HL)) with w in lbm/day.
// Mass flow here is in lbm/s, so the constant is 2.2e-2 * 86400 = 1900.8
pub const HB_RE_K: f64 = 1900.8; // Reynolds number dimensional constant (lbm/s basis)
pub const HB_FRIC_K: f64 = 7.413e10; // Friction gradient dimensional constant

// ============================================================================
//  BB (Beggs and Brill 1973) constants
//  Beggs, H.D. and Brill, J.P. (1973), JPT 25(5)
// ============================================================================

// Flow pattern boundaries (L1-L4): coefficient, exponent
pub const BB_L1_A: f64 = 316.0;
pub const BB_L1_B: f64 = 0.302;
pub const BB_L2_A: f64 = 0.0009252;
pub const BB_L2_B: f64 = -2.4684;
pub const BB_L3_A: f64 = 0.10;
pub const BB_L3_B: f64 = -1.4516;
pub const BB_L4_A: f64 = 0.5;
pub const BB_L4_B: f64 = -6.738;

// Horizontal holdup (a, b, c per regime)
pub const BB_HL_SEG: (f64, f64, f64) = (0.98, 0.4846, 0.0868);
pub const BB_HL_INT: (f64, f64, f64) = (0.845, 0.5351, 0.0173);
pub const BB_HL_DIS: (f64, f64, f64) = (1.065, 0.5824, 0.0609);

// Inclination correction (e, f, g, h per regime)
pub const BB_IC_SEG: (f64, f64, f64, f64) = (0.011, -3.7680, 3.5390, -1.6140);
pub const BB_IC_INT: (f64, f64, f64, f64) = (2.960, 0.3050, -0.4473, 0.0978);
/// Downhill, all patterns (Beggs & Brill 1973 Table 1, Eq. 25); used for injection
pub const BB_IC_DOWN: (f64, f64, f64, f64) = (4.70, -0.3692, 0.1244, -0.5056);

// Uphill holdup factor credited to Payne et al. (1979) by secondary sources (e.g.
// Brill & Mukherjee 1999); not in the 1979 paper itself. Not applied downhill.
pub const BB_PAYNE: f64 = 0.924;

// Friction ratio S-factor polynomial
pub const BB_SF_C0: f64 = -0.0523;
pub const BB_SF_C1: f64 = 3.182;
pub const BB_SF_C2: f64 = -0.8725;
pub const BB_SF_C3: f64 = 0.01853;

// Friction S-factor clamp bounds
pub const BB_SF_LO: f64 = -5.0;
pub const BB_SF_HI: f64 = 5.0;

// ============================================================================
//  Gray (1974) holdup and roughness constants
//  Gray, H.E. (1974), "Vertical Flow Correlation in Gas Wells", User's Manual
//  for API 14B Subsurface Controlled Safety Valve Sizing Computer Program.
//  Gas void fraction: fg = (1 - exp(A)) / (R + 1) with R = vsl/vsg,
//  A = -2.314 * (NV * (1 + 205/ND))^B,
//  B = 0.0814 * (1 - 0.0554 * ln(1 + 730*R/(R+1)))
// ============================================================================

pub const GRAY_A_COEF: f64 = 2.314; // Holdup exponent leading coefficient
pub const GRAY_B1: f64 = 0.0814; // Exponent B coefficient
pub const GRAY_B2: f64 = 0.0554; // Exponent B log coefficient
pub const GRAY_B3: f64 = 730.0; // Exponent B log argument coefficient
pub const GRAY_ND_COEF: f64 = 205.0; // Diameter number coefficient in A

pub const GRAY_ROUGH_K: f64 = 28.5; // Effective roughness coefficient
pub const GRAY_R_THRESH: f64 = 0.007; // R threshold for roughness interpolation
pub const GRAY_SP_LIQ_FRAC: f64 = 1e-6; // v_sg/v_m below this is single-phase liquid (dry roughness)
/// Below this no-slip liquid fraction the gas march blends each segment's
/// gradient linearly toward the method's own zero-liquid gradient (weight
/// lambda / LOW_LIQ_LAMBDA): WG and Gray holdup tend to finite values as liquid
/// vanishes and Beggs-Brill y = lambda/HL^2 grows without bound (Python
/// _LOW_LIQ_LAMBDA, nodal.py).
pub const LOW_LIQ_LAMBDA: f64 = 1e-3;
pub const GRAY_ROUGH_FLOOR: f64 = 2.77e-5; // Minimum effective roughness (ft)
/// Upper bound on wet-film relative roughness ke/d (Duns and Ros 1963 bound the
/// film roughness ratio at 0.5); keeps Serghides away from its singularity at
/// eps/d = 3.7 (Python _GRAY_EPS_D_MAX, nodal.py).
pub const GRAY_EPS_D_MAX: f64 = 0.5;
/// Duns and Ros (1963) large-roughness friction, Moody f = 4 [1/(4 log10(0.27
/// eps/d))^2 + 0.067 (eps/d)^1.73], used above eps/d 0.05 (Python _DR_*).
pub const DR_EPS_D_MIN: f64 = 0.05;
/// Churchill (1977) friction below this Re (continuous through transition);
/// Serghides above it (Python _CHURCHILL_RE_MAX, _CH_*).
pub const CHURCHILL_RE_MAX: f64 = 4000.0;
pub const CH_LAM: f64 = 8.0;
pub const CH_A_K: f64 = 2.457;
pub const CH_A_RE: f64 = 7.0;
pub const CH_A_ROUGH: f64 = 0.27;
pub const CH_B_RE: f64 = 37530.0;
pub const DR_LOG_K: f64 = 0.27;
pub const DR_ROUGH_K: f64 = 0.067;
pub const DR_ROUGH_EXP: f64 = 1.73;

// ============================================================================
//  WG (Woldesemayat and Ghajar 2007) drift-flux constants
//  Woldesemayat, M.A. and Ghajar, A.J. (2007), Int. J. Multiphase Flow 33(4)
// ============================================================================

pub const WG_DRIFT_K: f64 = 2.9; // Zuber-Findlay drift velocity coefficient
pub const WG_INCL_K: f64 = 1.22; // Inclination correction coefficient

// WG Chisholm (1967) C values (Lockhart-Martinelli)
pub const WG_CHIS_TT: f64 = 20.0; // Turbulent-turbulent
pub const WG_CHIS_LT: f64 = 12.0; // Laminar-turbulent
pub const WG_CHIS_TL: f64 = 10.0; // Turbulent-laminar
pub const WG_CHIS_LL: f64 = 5.0; // Laminar-laminar

/// Floor on the kinetic-energy denominator 1 - Ek (Python _EK_DENOM_MIN).
pub const EK_DENOM_MIN: f64 = 0.1;
/// Critical (sonic) flow threshold on Ek (Python _EK_CRITICAL): an accepted march
/// step starting or ending at Ek >= this raises for injection and flags a producer.
pub const EK_CRITICAL: f64 = 1.0;
/// Adaptive march (march_section, Bogacki-Shampine 3(2)); mirrors Python _STEP_* / _BS_*.
pub const STEP_RTOL: f64 = 1e-5;
pub const STEP_ATOL: f64 = 1e-3;
pub const STEP_MAX_FT: f64 = 500.0;
pub const STEP_MIN_FT: f64 = 0.1;
pub const STEP_SAFETY: f64 = 0.9;
pub const STEP_FAC_MIN: f64 = 0.2;
pub const STEP_FAC_MAX: f64 = 10.0;
/// Bogacki & Shampine (1989) stage nodes, third-order weights, error weights.
pub const BS_C: [f64; 2] = [0.5, 0.75];
pub const BS_B: [f64; 3] = [2.0 / 9.0, 1.0 / 3.0, 4.0 / 9.0];
pub const BS_E: [f64; 4] = [-5.0 / 72.0, 1.0 / 12.0, 1.0 / 9.0, -1.0 / 8.0];
/// Weight of the second error estimate, h |k1 - 2 k2 + k4| / 12 (Python _STEP_E2).
pub const STEP_E2: f64 = 1.0 / 12.0;
/// Per-step regime codes (Python _REGIME_*): Beggs-Brill patterns 0-3,
/// Hagedorn-Brown 4 (Orkiszewski bubble flow) or 5, -1 for no regime map.
pub const REGIME_NONE: i32 = -1;
pub const REGIME_HB_BUBBLE: i32 = 4;
pub const REGIME_HB: i32 = 5;
