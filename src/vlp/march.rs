//! Shared VLP segment march for all 4 methods (HB, WG, GRAY, BB) and both
//! fluid types. Direct port of nodal.py _segment_march_gas and
//! _segment_march_oil with per-method gradient callbacks, mirroring the
//! Python scaffold design. nodal.py is the authoritative reference.

use super::constants::*;
use crate::pseudopressure::GasState;
use super::friction::{duns_ros_rough_fanning, rough_fanning, serghides_fanning};
use super::holdup_bb::*;
use super::holdup_gray::{gray_effective_roughness, gray_liquid_holdup};
use super::holdup_wg::{wg_friction_gradient_lm, wg_void_fraction};
use super::ift::interfacial_tension;
use super::pvt_helpers::*;
use super::static_column::{gas_state, static_gas_column_pressure, static_oil_column_pressure, GasSpec};

/// Divergence guard message - must match the Python RuntimeError text in
/// nodal.py exactly.
pub const DIVERGED_MSG: &str = "VLP march diverged: pressure fell below atmospheric - the \
specified rates are not physically sustainable for this geometry";

/// Critical-flow injection message - must match Python _CRITICAL_INJ_MSG exactly.
pub const CRITICAL_INJ_MSG: &str = "VLP march reached critical (sonic) flow, Ek >= 1: the \
injection rate exceeds what the tubing can pass at this THP; raise THP or reduce the rate";

/// March result: outlet pressure (psia) and whether a producer march reached
/// critical flow (Python returns the same pair).
pub type MarchOut = (f64, bool);

/// Per-step PVT and flow state passed to the gradient callbacks.
/// Mirrors the state dict built by the Python segment marches; only the
/// fields consumed by the four gradient functions are carried.
#[derive(Clone, Copy)]
pub struct SegmentState {
    pub p_avg: f64,    // Average segment pressure (psia)
    pub mu_g: f64,     // Gas viscosity (cP)
    pub rho_g: f64,    // Gas density (lb/ft^3)
    pub rho_l: f64,    // Liquid density (lb/ft^3)
    pub rho_ns: f64,   // No-slip mixture density (lb/ft^3)
    pub v_sg: f64,     // Superficial gas velocity (ft/s)
    pub v_sl: f64,     // Superficial liquid velocity (ft/s)
    pub v_m: f64,      // Mixture velocity (ft/s)
    pub lambda_l: f64, // No-slip liquid holdup
    pub sigma: f64,    // Interfacial tension (dyne/cm)
    pub mu_l: f64,     // Liquid viscosity (cP)
    pub diam_ft: f64,  // Pipe internal diameter (ft)
    pub rough_ft: f64, // Pipe roughness (ft)
    pub area: f64,     // Pipe cross-sectional area (ft^2)
    pub injection: bool,
    pub theta: f64, // Angle from horizontal (radians)
    pub mflow_g: f64, // Gas mass flow (lbm/s)
    pub mflow_l: f64, // Liquid mass flow (lbm/s)
    pub mflow_total: f64, // Total mass flow (lbm/s)
    pub ql_loc: f64,  // Local liquid rate (STB/d)
    pub tid: f64,     // Pipe internal diameter (inches)
    pub rough: f64,   // Pipe roughness (inches)
    pub grav_mult: f64, // Elevation-gradient multiplier
    pub fric_mult: f64, // Friction-gradient multiplier
}

/// One gradient evaluation (Python gradient callbacks' tuple): elevation and
/// friction gradients in psi/ft (friction signed, negative for injection),
/// the kinetic-energy group Ek (0 without an acceleration term), the liquid
/// holdup and a regime code (REGIME_* / BB_* constants).
#[derive(Clone, Copy)]
pub struct GradParts {
    pub grav: f64,
    pub fric: f64,
    pub ek: f64,
    pub holdup: f64,
    pub regime: i32,
}

/// Composed step gradient (Python _gradient_parts): total, gravity, friction
/// and acceleration in psi/ft, plus holdup, regime and the Ek used.
#[derive(Clone, Copy)]
struct Composed {
    total: f64,
    grav: f64,
    fric: f64,
    accel: f64,
    holdup: f64,
    regime: i32,
    ek: f64,
}

/// Per-step record (Python _record_step): md from the section top (ft),
/// pressure at the step bottom (psia), holdup, regime, and the gravity,
/// friction and acceleration pressure changes over the step (psi).
pub type StepRec = (f64, f64, f64, i32, f64, f64, f64);

pub type GradientFn = fn(&SegmentState) -> GradParts;

fn gradient_parts(gradient: GradientFn, s: &SegmentState) -> Composed {
    let gp = gradient(s);
    let grav = gp.grav * s.grav_mult;
    let fric = gp.fric * s.fric_mult;
    let total = (grav + fric) / (1.0 - gp.ek).max(EK_DENOM_MIN);
    let accel = if gp.ek != 0.0 { total - grav - fric } else { 0.0 };
    Composed { total, grav, fric, accel, holdup: gp.holdup, regime: gp.regime, ek: gp.ek }
}

fn record_step(recorder: &mut Option<&mut Vec<StepRec>>, md: f64, p: f64, c: &Composed, seg_len: f64) {
    if let Some(r) = recorder.as_deref_mut() {
        r.push((md, p, c.holdup, c.regime, c.grav * seg_len, c.fric * seg_len, c.accel * seg_len));
    }
}

fn record_static(recorder: &mut Option<&mut Vec<StepRec>>, length: f64, thp: f64, p_static: f64) {
    if let Some(r) = recorder.as_deref_mut() {
        r.push((length, p_static, f64::NAN, REGIME_NONE, p_static - thp, 0.0, 0.0));
    }
}

/// Gradient with a continuous approach to the dry-gas limit (Python
/// _low_liquid_gradient): for 0 < lambda_l < LOW_LIQ_LAMBDA returns
/// g0 + (lambda_l / LOW_LIQ_LAMBDA)(g - g0), g0 being the same method with the
/// liquid removed; otherwise exactly gradient(s).
fn low_liquid_gradient(gradient: GradientFn, s: &SegmentState) -> Composed {
    let g = gradient_parts(gradient, s);
    let lam = s.lambda_l;
    if !(lam > 0.0 && lam < LOW_LIQ_LAMBDA) {
        return g;
    }
    let s0 = SegmentState {
        mflow_l: 0.0,
        v_sl: 0.0,
        v_m: s.v_sg,
        lambda_l: 0.0,
        rho_ns: s.rho_g,
        mflow_total: s.mflow_g,
        ql_loc: 0.0,
        ..*s
    };
    let g0 = gradient_parts(gradient, &s0);
    let w = lam / LOW_LIQ_LAMBDA;
    Composed {
        total: g0.total + w * (g.total - g0.total),
        grav: g0.grav + w * (g.grav - g0.grav),
        fric: g0.fric + w * (g.fric - g0.fric),
        accel: g0.accel + w * (g.accel - g0.accel),
        holdup: g0.holdup + w * (g.holdup - g0.holdup),
        regime: g.regime,
        ek: g0.ek.max(g.ek),
    }
}


/// Linear CGR interpolation for condensate dropout (Python _condensate_dropout).
fn condensate_dropout(
    cgr: f64, qg_mmscfd: f64, p_avg: f64, pr: f64,
    osg: f64, qw_bwpd: f64, wsg: f64,
) -> (f64, f64, f64, f64) {
    let cgr_local = if pr > 14.7 {
        cgr * (pr - p_avg).max(0.0) / (pr - 14.7)
    } else {
        cgr
    };
    let qo_local = cgr_local * qg_mmscfd;
    let ql_local = qo_local + qw_bwpd;
    let lsg_local = if ql_local > 0.0 {
        (qo_local * osg + qw_bwpd * wsg) / ql_local
    } else {
        osg // No liquid; value won't be used meaningfully
    };
    (cgr_local, qo_local, ql_local, lsg_local)
}

/// Condensate viscosity (Python _condensate_vis).
fn condensate_vis(
    pr: f64, cgr_local: f64, gsg: f64, api: f64, temp_f: f64,
    p_avg: f64, oil_vis: f64,
) -> f64 {
    // Dropped condensate is a saturated live liquid: Beggs-Robinson at the
    // Standing solution GOR at local p, T with Pb = p (mirrors Python _condensate_vis)
    if pr > 14.7 && cgr_local > 0.01 {
        let rs_sat = standing_rs(gsg, p_avg, temp_f, api);
        oil_viscosity_full(gsg, api, temp_f, rs_sat, p_avg, p_avg, 1.0, 1.0)
    } else {
        oil_vis
    }
}

// ============================================================================
//  Gradient callbacks (psi/ft), one per VLP method
// ============================================================================

/// Hagedorn-Brown gradient: polynomial holdup, Orkiszewski bubble flow,
/// Serghides friction. Port of nodal.py _hb_gradient_gas.
fn hb_poly(c: &[f64], x: f64) -> f64 {
    c.iter().rev().fold(0.0, |acc, &k| acc * x + k)
}

/// C1 continuation past a chart end at signed outward distance dx. Port of nodal.py
/// _hb_saturate.
fn hb_saturate(y_e: f64, s_e: f64, dx: f64, span: f64) -> f64 {
    let t = span / s_e.abs();
    y_e + span.copysign(s_e * dx) * (1.0 - (-dx.abs() / t).exp())
}

fn hb_cnl_log(x1: f64) -> f64 {
    if x1 < CNL_X_LO {
        hb_saturate(CNL_Y_LO, CNL_S_LO, x1 - CNL_X_LO, CNL_END_DLOG)
    } else if x1 > CNL_X_HI {
        hb_saturate(CNL_Y_HI, CNL_S_HI, x1 - CNL_X_HI, CNL_END_DLOG)
    } else {
        hb_poly(&CNL_C, x1)
    }
}

fn hb_yl_psi(lf1: f64) -> f64 {
    if lf1 < HB_LF1_MIN {
        YL_Y_LO * (YL_S_LO * (lf1 - HB_LF1_MIN) / YL_Y_LO).exp()
    } else if lf1 > HB_LF1_MAX {
        hb_saturate(YL_Y_HI, YL_S_HI, lf1 - HB_LF1_MAX, 1.0 - YL_Y_HI)
    } else {
        hb_poly(&YL_C, lf1)
    }
}

fn hb_psi(x2: f64) -> f64 {
    1.0 + PSI_A1 * ((-PSI_B1 * (-PSI_C1 * x2).exp()).exp() - (-PSI_B1).exp())
        + PSI_A2 * ((-PSI_B2 * (-PSI_C2 * x2).exp()).exp() - (-PSI_B2).exp())
}

/// Hagedorn and Brown (1965) holdup from Figs 12, 13 and 9. Port of nodal.py
/// _hb_chart_holdup.
fn hb_chart_holdup(nvl: f64, nvg: f64, nd: f64, nl: f64, p_avg: f64) -> f64 {
    let cnl = 10.0_f64.powf(hb_cnl_log(log10_safe(nl) + 3.0));
    let nvg_safe = nvg.max(1e-10);
    let f1 = nvl * p_avg.powf(0.1) * cnl / (nvg_safe.powf(F1_VG_EXP) * F1_P_ATM.powf(0.1) * nd);
    let f2 = nvg * nl.powf(F2_VISC_EXP) / nd.powf(F2_DIAM_EXP);
    clamp(hb_psi(f2) * hb_yl_psi(log10_safe(f1) + 6.0), 0.0, 1.0)
}

/// Weight of the Griffith bubble gradient: smoothstep across L_B (1 -/+ band). Port of
/// nodal.py _hb_bubble_weight.
fn hb_bubble_weight(v_sg: f64, v_m: f64, diam_ft: f64) -> f64 {
    if v_m <= 0.0 {
        return 0.0;
    }
    let lb = (ORK_LB_A + ORK_LB_B * v_m * v_m / diam_ft).max(ORK_LB_MIN);
    let (lo, hi) = (lb * (1.0 - HB_BUBBLE_BAND), lb * (1.0 + HB_BUBBLE_BAND));
    let w = clamp((hi - v_sg / v_m) / (hi - lo), 0.0, 1.0);
    w * w * (3.0 - 2.0 * w)
}

/// Modified Hagedorn-Brown gradient with Orkiszewski (1967) Griffith bubble flow
/// (liquid-only friction, no kinetic term), blended across the bubble boundary. Port of
/// nodal.py _hb_gradient_gas.
fn hb_gradient(s: &SegmentState) -> GradParts {
    let ul = s.v_sl;
    let ugas = s.v_sg;
    let ift = s.sigma;
    let rho_l = s.rho_l;
    let sign = if s.injection { -1.0 } else { 1.0 };
    let sin_t = s.theta.sin();

    let nvl = DG_VEL * ul * (rho_l / ift).powf(0.25);
    let nvg = DG_VEL * ugas * (rho_l / ift).powf(0.25);
    let nd = DG_DIAM * s.diam_ft * (rho_l / ift).powf(0.5);

    let mul = if s.ql_loc > 0.0 { s.mu_l } else { 1.0 };

    let mut nl = DG_VISC * mul * (1.0 / (rho_l * ift.powi(3))).powf(0.25);
    if nl <= 0.0 {
        nl = 1e-8;
    }

    // Modified HB (Brill & Mukherjee 1999, s4.2.1): holdup never below the no-slip holdup
    let yl = hb_chart_holdup(nvl, nvg, nd, nl, s.p_avg).max(s.lambda_l);

    // Reynolds and friction (mass-flow basis)
    let mflow_pd = (s.mflow_l + s.mflow_g) * SEC_PER_DAY;
    let mut nre =
        HB_RE_K * (mflow_pd / SEC_PER_DAY) / (s.diam_ft * mul.powf(yl) * s.mu_g.powf(1.0 - yl));
    if nre < 2100.0 {
        nre = 2100.0;
    }

    let eond = s.rough / s.tid;
    let f = serghides_fanning(nre, eond);

    let rho_avg = yl * rho_l + (1.0 - yl) * s.rho_g;

    let fric_term = f * mflow_pd.powi(2) / HB_FRIC_K / s.diam_ft.powi(5) / rho_avg;
    let vm = ugas + ul;
    // Hagedorn & Brown (1965) Eq. 1 kinetic term in differential form (see
    // nodal.py _hb_gradient_gas).
    let ek = rho_avg * vm * ugas / (GC * s.p_avg * IN2_PER_FT2);
    let grav = rho_avg * sin_t / IN2_PER_FT2;
    let fric = sign * fric_term / IN2_PER_FT2;

    let w = hb_bubble_weight(ugas, vm, s.diam_ft);
    let disc = (1.0 + vm / ORK_VS).powi(2) - 4.0 * ugas / ORK_VS;
    if w <= 0.0 || disc < 0.0 || ul <= 0.0 {
        return GradParts { grav, fric, ek, holdup: yl, regime: REGIME_HB };
    }

    // Griffith bubble flow, Orkiszewski (1967) Eqs C-1 to C-3
    let yl_b = clamp(1.0 - 0.5 * (1.0 + vm / ORK_VS - disc.sqrt()), 1e-12, 1.0);
    let rho_b = yl_b * rho_l + (1.0 - yl_b) * s.rho_g;
    let v_l = ul / yl_b;
    let n_re_l = rho_l * v_l * s.diam_ft / (s.mu_l * CP_TO_LBFTS);
    let f_b = serghides_fanning(n_re_l, eond);
    let fric_b = sign * 2.0 * f_b * rho_l * v_l * v_l / (GC * s.diam_ft) / IN2_PER_FT2;

    GradParts {
        grav: w * rho_b * sin_t / IN2_PER_FT2 + (1.0 - w) * grav,
        fric: w * fric_b + (1.0 - w) * fric,
        ek: (1.0 - w) * ek,
        holdup: w * yl_b + (1.0 - w) * yl,
        regime: if w >= 0.5 { REGIME_HB_BUBBLE } else { REGIME_HB },
    }
}

/// Woldesemayat-Ghajar gradient: drift-flux void fraction, Chisholm friction
/// (SI). Port of nodal.py _wg_gradient_gas.
fn wg_gradient(s: &SegmentState) -> GradParts {
    // Convert oilfield state to SI
    let diam_m = s.tid * IN_TO_M;
    let rough_m = s.rough * IN_TO_M;
    let area_m2 = std::f64::consts::PI * diam_m.powi(2) / 4.0;
    let rho_g_kgm3 = s.rho_g * LBFT3_TO_KGM3;
    let rho_l_kgm3 = s.rho_l * LBFT3_TO_KGM3;
    let mflow_g_kgs = s.mflow_g * LB_TO_KG;
    let mflow_l_kgs = s.mflow_l * LB_TO_KG;
    let u_sg = mflow_g_kgs / (rho_g_kgm3 * area_m2);
    let u_sl = mflow_l_kgs / (rho_l_kgm3 * area_m2);
    let sigma_nm = s.sigma * DYNECM_TO_NM;
    let p_sys_pa = s.p_avg * PSI_TO_PA;

    let alpha_g = wg_void_fraction(
        u_sg, u_sl, rho_g_kgm3, rho_l_kgm3, sigma_nm, diam_m, s.theta, p_sys_pa,
    );
    let rho_mix = alpha_g * rho_g_kgm3 + (1.0 - alpha_g) * rho_l_kgm3;
    let dpdz_hydro = rho_mix * G_SI * s.theta.sin();

    let mu_g_pas = s.mu_g * CP_TO_PAS;
    let mu_l_pas = s.mu_l * CP_TO_PAS;
    let dpdz_fric = wg_friction_gradient_lm(
        mflow_g_kgs, mflow_l_kgs, rho_g_kgm3, rho_l_kgm3, mu_g_pas, mu_l_pas, diam_m, rough_m,
    );

    // Same differential kinetic term as HB and BB, on the drift-flux mixture density.
    let ek = rho_mix / LBFT3_TO_KGM3 * s.v_m * s.v_sg / (GC * s.p_avg * IN2_PER_FT2);
    let sign = if s.injection { -1.0 } else { 1.0 };
    let pam_per_psift = PSI_TO_PA / FT_TO_M;
    GradParts {
        grav: dpdz_hydro / pam_per_psift,
        fric: sign * dpdz_fric / pam_per_psift,
        ek,
        holdup: 1.0 - alpha_g,
        regime: REGIME_NONE,
    }
}

/// Gray method gradient: holdup via effective roughness, acceleration term.
/// Port of nodal.py _gray_gradient_gas.
fn gray_gradient(s: &SegmentState) -> GradParts {
    let hl = gray_liquid_holdup(s.v_sl, s.v_sg, s.rho_l, s.rho_g, s.sigma, s.diam_ft, s.lambda_l);
    let rho_s = s.rho_l * hl + s.rho_g * (1.0 - hl);

    let eps_eff = gray_effective_roughness(s.rough_ft, s.sigma, s.rho_ns, s.v_sl, s.v_sg);
    let eps_d = (eps_eff / s.diam_ft).min(GRAY_EPS_D_MAX);

    // Gray (1974, API RP 14B): fully rough friction on the effective roughness,
    // independent of Reynolds number; gas-free liquid uses Serghides at the actual
    // Re (Python _gray_gradient_gas).
    let f_moody = if eps_d > DR_EPS_D_MIN {
        4.0 * duns_ros_rough_fanning(eps_d)
    } else if s.v_sg >= GRAY_SP_LIQ_FRAC * s.v_m {
        // same liquid-only test as gray_effective_roughness
        4.0 * rough_fanning(eps_d)
    } else {
        let mu_l_lbfts = s.mu_l * CP_TO_LBFTS;
        let n_re = if mu_l_lbfts > 0.0 {
            s.rho_ns * s.v_m * s.diam_ft / mu_l_lbfts
        } else {
            0.0
        };
        4.0 * serghides_fanning(n_re, eps_d)
    };

    let gm = s.mflow_total / s.area;
    let dpdz_hydro = rho_s * s.theta.sin() / IN2_PER_FT2;
    let dpdz_fric = if s.rho_ns > 0.0 {
        f_moody * gm.powi(2) / (2.0 * GC * s.diam_ft * s.rho_ns * IN2_PER_FT2)
    } else {
        0.0
    };
    let ek = gm * s.v_sg / (GC * s.p_avg * IN2_PER_FT2);

    let sign = if s.injection { -1.0 } else { 1.0 };
    GradParts { grav: dpdz_hydro, fric: sign * dpdz_fric, ek, holdup: hl, regime: REGIME_NONE }
}

/// Beggs and Brill gradient: flow pattern map, Payne correction, two-phase
/// friction. Port of nodal.py _bb_gradient_gas.
fn bb_gradient(s: &SegmentState) -> GradParts {
    let froude = s.v_m.powi(2) / (G_FT * s.diam_ft);
    let (pattern, trans_a) = bb_flow_pattern(froude, s.lambda_l);

    let mut hl0 = if pattern == BB_TRANSITION {
        let hl0_seg = bb_horizontal_holdup(s.lambda_l, froude, BB_SEGREGATED);
        let hl0_int = bb_horizontal_holdup(s.lambda_l, froude, BB_INTERMITTENT);
        trans_a * hl0_seg + (1.0 - trans_a) * hl0_int
    } else {
        bb_horizontal_holdup(s.lambda_l, froude, pattern)
    };

    // Injection flows down the tubing: Beggs-Brill's downhill set, no Payne
    // factor (mirrors Python _bb_gradient_gas)
    let down = s.injection;
    let payne = if down { 1.0 } else { BB_PAYNE };
    hl0 = (hl0 * payne).max(s.lambda_l);

    // Liquid velocity number NLV = 1.938 * vsl * (rho_l/sigma)^0.25 with sigma
    // in dyne/cm (Beggs and Brill 1973; same form and units as Hagedorn-Brown)
    let n_lv = if s.sigma > 0.0 {
        DG_VEL * s.v_sl * (s.rho_l / s.sigma).powf(0.25)
    } else {
        0.0
    };

    let hl_theta = if pattern == BB_TRANSITION {
        let hl_seg = bb_inclination_correction(
            bb_horizontal_holdup(s.lambda_l, froude, BB_SEGREGATED) * payne,
            s.lambda_l, n_lv, froude, BB_SEGREGATED, s.theta, down,
        );
        let hl_int = bb_inclination_correction(
            bb_horizontal_holdup(s.lambda_l, froude, BB_INTERMITTENT) * payne,
            s.lambda_l, n_lv, froude, BB_INTERMITTENT, s.theta, down,
        );
        trans_a * hl_seg + (1.0 - trans_a) * hl_int
    } else {
        bb_inclination_correction(hl0, s.lambda_l, n_lv, froude, pattern, s.theta, down)
    };

    let hl_theta = clamp(hl_theta, if down { 0.0 } else { s.lambda_l }, 1.0);
    let rho_s = s.rho_l * hl_theta + s.rho_g * (1.0 - hl_theta);

    let mu_ns = s.mu_l * s.lambda_l + s.mu_g * (1.0 - s.lambda_l);
    let mu_ns_lbfts = mu_ns * CP_TO_LBFTS;
    let n_re = if mu_ns_lbfts > 0.0 {
        s.rho_ns * s.v_m * s.diam_ft / mu_ns_lbfts
    } else {
        0.0
    };

    let eps_d = s.rough_ft / s.diam_ft;
    let f_ns = serghides_fanning(n_re, eps_d);
    let f_tp = bb_two_phase_friction(f_ns, s.lambda_l, hl_theta);

    let dpdz_hydro = rho_s * s.theta.sin() / IN2_PER_FT2;
    let dpdz_fric = if s.rho_ns > 0.0 {
        4.0 * f_tp * s.rho_ns * s.v_m.powi(2) / (2.0 * GC * s.diam_ft * IN2_PER_FT2)
    } else {
        0.0
    };
    let ek = rho_s * s.v_m * s.v_sg / (GC * s.p_avg * IN2_PER_FT2);

    let sign = if s.injection { -1.0 } else { 1.0 };
    GradParts { grav: dpdz_hydro, fric: sign * dpdz_fric, ek, holdup: hl_theta, regime: pattern }
}

type GradAt<'a> = dyn FnMut(f64, f64) -> Result<Composed, String> + 'a;

/// Integrate dp/dz from the section top over `length` ft with the Bogacki-Shampine
/// 3(2) pair and error-controlled steps (Python _march_section, same constants).
/// Recorded parts use the stage weights, so they sum to each step's pressure change.
/// Returns (p_end, critical) as Python; critical flow on an injector is an Err.
fn march_section(
    thp: f64, length: f64, tht: f64, bht: f64, grad: &mut GradAt,
    recorder: &mut Option<&mut Vec<StepRec>>, injection: bool,
) -> Result<MarchOut, String> {
    let mut g = |z: f64, p: f64| grad(p.max(14.7), tht + (bht - tht) * z / length);
    let tol = |p0: f64, p1: f64| STEP_ATOL + STEP_RTOL * p0.abs().max(p1.abs());

    let (mut z, mut p) = (0.0, thp);
    let mut k1 = g(z, p)?;
    // Initial step: predicted local error 1% of tolerance (Python _march_section)
    let sc = tol(p, p);
    let (d0, d1) = (p.abs() / sc, k1.total.abs() / sc);
    let h0 = if d0.min(d1) > 1e-5 { 0.01 * d0 / d1 } else { 1e-6 * length };
    let h0 = h0.clamp(STEP_MIN_FT, STEP_MAX_FT).min(length);
    let d2 = (g(z + h0, p + h0 * k1.total)?.total - k1.total).abs() / sc / h0;
    let dm = d1.max(d2);
    let h_est = if dm > 1e-15 { (0.01 / dm).powf(1.0 / 3.0) } else { 100.0 * h0 };
    let mut h = (100.0 * h0).min(h_est).clamp(STEP_MIN_FT, STEP_MAX_FT);
    let mut rejected = false;
    let mut critical = false;
    while z < length {
        h = h.min(length - z);
        let k2 = g(z + BS_C[0] * h, p + BS_C[0] * h * k1.total)?;
        let k3 = g(z + BS_C[1] * h, p + BS_C[1] * h * k2.total)?;
        let ks = [&k1, &k2, &k3];
        let w = |f: fn(&Composed) -> f64| -> f64 {
            BS_B.iter().zip(ks.iter()).map(|(b, k)| b * f(k)).sum()
        };
        let step = Composed {
            total: w(|k| k.total), grav: w(|k| k.grav), fric: w(|k| k.fric),
            accel: w(|k| k.accel), holdup: w(|k| k.holdup), regime: k2.regime, ek: k2.ek,
        };
        let p_new = p + h * step.total;
        let k4 = g(z + h, p_new)?;
        let err = (h * (BS_E[0] * k1.total + BS_E[1] * k2.total + BS_E[2] * k3.total
            + BS_E[3] * k4.total)).abs();
        let ratio = err / tol(p, p_new);
        let floor = h <= STEP_MIN_FT * (1.0 + 1e-12) || (z + h >= length && h < STEP_MIN_FT);
        if (ratio.is_nan() || ratio > 1.0) && !floor {
            let fac = if ratio.is_finite() {
                (STEP_SAFETY * ratio.powf(-1.0 / 3.0)).max(STEP_FAC_MIN)
            } else {
                STEP_FAC_MIN
            };
            h = (h * fac.min(1.0)).max(STEP_MIN_FT);
            rejected = true;
            continue;
        }
        z = if z + h >= length * (1.0 - 1e-12) { length } else { z + h };
        record_step(recorder, z, p_new, &step, h);
        if k1.ek.max(k4.ek) >= EK_CRITICAL {
            if injection {
                return Err(CRITICAL_INJ_MSG.to_string());
            }
            critical = true;
        }
        if p_new.is_nan() || p_new < 1.0 {
            return Err(DIVERGED_MSG.to_string());
        }
        p = p_new;
        k1 = k4;
        let fac = if ratio == 0.0 {
            STEP_FAC_MAX
        } else if !ratio.is_finite() {
            1.0
        } else {
            (STEP_SAFETY * ratio.powf(-1.0 / 3.0)).min(STEP_FAC_MAX)
        };
        let fac = if rejected { fac.min(1.0) } else { fac };
        h = (h * fac).clamp(STEP_MIN_FT, STEP_MAX_FT);
        rejected = false;
    }
    Ok((p, critical))
}

// ============================================================================
//  Shared gas segment march (Python _segment_march_gas)
// ============================================================================

#[allow(clippy::too_many_arguments)]
fn segment_march_gas(
    thp: f64, api: f64, gsg: f64, tid: f64, rough: f64,
    length: f64, tht: f64, bht: f64, wsg: f64,
    qg_mmscfd: f64, cgr: f64, qw_bwpd: f64, oil_vis: f64,
    injection: bool, pr: f64, theta: f64, gradient: GradientFn,
    zspec: Option<&GasSpec>, grav_mult: f64, fric_mult: f64,
    mut recorder: Option<&mut Vec<StepRec>>,
) -> Result<MarchOut, String> {
    // Z and viscosity: GasPVT methods when zspec is given, else Hall-Yarborough
    // on Sutton pseudo-criticals of gsg with LGE (Python _march_gas_z_mu)
    let (tc, pc) = sutton_tc_pc(gsg);
    let osg = 141.5 / (api + 131.5);
    let total_mass = RHO_AIR_STC * gsg * qg_mmscfd * 1e6
        + osg * RHO_FW * cgr * qg_mmscfd * FT3_PER_BBL
        + wsg * RHO_FW * qw_bwpd * FT3_PER_BBL;
    if total_mass < 1e-6 || qg_mmscfd < 0.001 {
        let p_static = static_gas_column_pressure(thp, length, tht, bht, gsg, theta, zspec)?;
        record_static(&mut recorder, length, thp, p_static);
        return Ok((p_static, false));
    }

    let diam_ft = tid / 12.0;
    let rough_ft = rough / 12.0;
    let area = std::f64::consts::PI * diam_ft.powi(2) / 4.0;

    let mflow_g = RHO_AIR_STC * gsg * qg_mmscfd * 1e6 / SEC_PER_DAY;
    let mflow_w = wsg * RHO_FW * qw_bwpd * FT3_PER_BBL / SEC_PER_DAY;
    let m_nacl = nacl_molality_from_wsg(wsg);

    // GasPVT Z/viscosity evaluator, rebuilt only when the step temperature changes
    let mut seg_gas: (f64, Option<GasState>) = (f64::NAN, None);
    let mut grad = |p_avg: f64, temp_f: f64| -> Result<Composed, String> {
        if temp_f != seg_gas.0 {
            seg_gas = (temp_f, zspec.map(|g| gas_state(g, temp_f, true)).transpose()?);
        }
        let temp_r = temp_f + 459.67;
        let (cgr_loc, qo_loc, ql_loc, lsg_loc) =
            condensate_dropout(cgr, qg_mmscfd, p_avg, pr, osg, qw_bwpd, wsg);

        let mflow_o = osg * RHO_FW * qo_loc * FT3_PER_BBL / SEC_PER_DAY;
        let mflow_l = mflow_o + mflow_w;
        let mflow_total = mflow_g + mflow_l;

        let oil_vis_loc = condensate_vis(pr, cgr_loc, gsg, api, temp_f, p_avg, oil_vis);

        let (zee, mu_g) = match &seg_gas.1 {
            Some(g) => {
                let z = g.eval_z(p_avg);
                (z, g.eval_ug(p_avg, z))
            }
            None => {
                let z = z_factor(gsg, temp_f, p_avg, tc, pc);
                (z, gas_viscosity(gsg, temp_f, p_avg, z, tc, pc))
            }
        };

        let rho_g = MW_AIR * gsg * p_avg / (zee * R_GAS * temp_r);
        let rho_l = lsg_loc * RHO_FW;

        let v_sg = (mflow_g / rho_g.max(1e-10)) / area;
        let v_sl = (mflow_l / rho_l.max(1e-10)) / area;
        let v_m = v_sg + v_sl;
        let lambda_l = if v_m > 1e-10 { v_sl / v_m } else { 0.0 };
        let rho_ns = rho_l * lambda_l + rho_g * (1.0 - lambda_l);

        let water_visc = if qw_bwpd > 0.0 {
            water_viscosity(p_avg, temp_f, m_nacl)
        } else {
            0.0
        };
        let mu_l = if ql_loc > 0.0 {
            (qo_loc * oil_vis_loc + qw_bwpd * water_visc) / ql_loc
        } else {
            oil_vis_loc
        };

        let rs_est = standing_rs(gsg, p_avg, temp_f, api);
        let sigma = interfacial_tension(
            p_avg, temp_f, api, rs_est,
            mflow_o * LB_TO_KG, mflow_w * LB_TO_KG, mflow_g * LB_TO_KG,
        );

        let s = SegmentState {
            p_avg, mu_g, rho_g, rho_l, rho_ns, v_sg, v_sl, v_m, lambda_l,
            sigma, mu_l, diam_ft, rough_ft, area, injection, theta,
            mflow_g, mflow_l, mflow_total, ql_loc, tid, rough, grav_mult, fric_mult,
        };

        Ok(low_liquid_gradient(gradient, &s))
    };

    march_section(thp, length, tht, bht, &mut grad, &mut recorder, injection)
}

// ============================================================================
//  Shared oil segment march (Python _segment_march_oil)
// ============================================================================

#[allow(clippy::too_many_arguments)]
fn segment_march_oil(
    thp: f64, api: f64, gsg: f64, tid: f64, rough: f64,
    length: f64, tht: f64, bht: f64, wsg: f64,
    qt_stbpd: f64, gor: f64, wc: f64, pb: f64, rsb: f64, sgsp: f64,
    rsb_scale: f64, injection: bool, theta: f64, gradient: GradientFn,
    vis_frac: f64, rsb_frac: f64, grav_mult: f64, fric_mult: f64,
    mut recorder: Option<&mut Vec<StepRec>>,
) -> Result<MarchOut, String> {
    let (tc, pc) = sutton_tc_pc(gsg);
    let wc_adj = wc.max(1e-9);
    if qt_stbpd < 1e-7 {
        let p_static = static_oil_column_pressure(
            thp, length, tht, bht, wc_adj, wsg, api, sgsp, pb, rsb, rsb_scale, theta,
        );
        record_static(&mut recorder, length, thp, p_static);
        return Ok((p_static, false));
    }

    let qo = qt_stbpd * (1.0 - wc);
    let qw = qt_stbpd * wc;
    let osg = 141.5 / (api + 131.5);
    let rsb_for_calc = rsb / rsb_scale;
    let m_nacl = nacl_molality_from_wsg(wsg);

    let diam_ft = tid / 12.0;
    let rough_ft = rough / 12.0;
    let area = std::f64::consts::PI * diam_ft.powi(2) / 4.0;

    let mut grad = |p_avg: f64, temp_f: f64| -> Result<Composed, String> {
        let temp_r = temp_f + 459.67;
        let rs_local = velarde_rs(sgsp, api, temp_f, pb, rsb_for_calc, p_avg) * rsb_scale;
        let free_gas = (gor - rs_local).max(0.0);
        let qg_mmscfd = (free_gas * qo / 1e6).max(1e-9);

        let oil_vis_seg =
            oil_viscosity_full(sgsp, api, temp_f, rsb, pb, p_avg, vis_frac, rsb_frac);
        let rho_oil = oil_density_mccain(rs_local, sgsp, osg, p_avg.min(pb), temp_f)
            * undersaturated_compression(api, sgsp, pb, p_avg, rsb, temp_f);

        let zee = z_factor(gsg, temp_f, p_avg, tc, pc);
        let mu_g = gas_viscosity(gsg, temp_f, p_avg, zee, tc, pc);

        let rho_g = MW_AIR * gsg * p_avg / (zee * R_GAS * temp_r);

        // Live oil carries its dissolved gas (mirrors Python _segment_march_oil)
        let mflow_o = (osg * RHO_FW * qo * FT3_PER_BBL + RHO_AIR_STC * sgsp * rs_local * qo)
            / SEC_PER_DAY;
        let mflow_w = wsg * RHO_FW * qw * FT3_PER_BBL / SEC_PER_DAY;
        let mflow_g = RHO_AIR_STC * gsg * qg_mmscfd * 1e6 / SEC_PER_DAY;
        let mflow_l = mflow_o + mflow_w;
        let mflow_total = mflow_g + mflow_l;

        let ql = qo + qw;
        let rho_w = wsg * RHO_FW;
        // Liquid mixture density uses the live-oil (McCain) density for the
        // oil fraction - matches Python _segment_march_oil
        let rho_l = if ql > 0.0 {
            (qo * rho_oil + qw * rho_w) / ql
        } else {
            rho_oil
        };

        let v_sg = (mflow_g / rho_g.max(1e-10)) / area;
        let v_sl = (mflow_l / rho_l.max(1e-10)) / area;
        let v_m = v_sg + v_sl;
        let lambda_l = if v_m > 1e-10 { v_sl / v_m } else { 0.0 };
        let rho_ns = rho_l * lambda_l + rho_g * (1.0 - lambda_l);

        let water_visc = if qw > 0.0 {
            water_viscosity(p_avg, temp_f, m_nacl)
        } else {
            0.0
        };
        let mu_l = if ql > 0.0 {
            (qo * oil_vis_seg + qw * water_visc) / ql
        } else {
            oil_vis_seg
        };

        let sigma = interfacial_tension(
            p_avg, temp_f, api, rs_local,
            mflow_o * LB_TO_KG, mflow_w * LB_TO_KG, mflow_g * LB_TO_KG,
        );

        let s = SegmentState {
            p_avg, mu_g, rho_g, rho_l, rho_ns, v_sg, v_sl, v_m, lambda_l,
            sigma, mu_l, diam_ft, rough_ft, area, injection, theta,
            mflow_g, mflow_l, mflow_total,
            ql_loc: ql, tid, rough, grav_mult, fric_mult,
        };

        Ok(gradient_parts(gradient, &s))
    };

    march_section(thp, length, tht, bht, &mut grad, &mut recorder, injection)
}

// ============================================================================
//  Public entry points (4 methods x 2 fluid types)
// ============================================================================

macro_rules! gas_entry {
    ($name:ident, $gradient:expr) => {
        #[allow(clippy::too_many_arguments)]
        pub fn $name(
            thp: f64, api: f64, gsg: f64, tid: f64, rough: f64,
            length: f64, tht: f64, bht: f64, wsg: f64,
            qg_mmscfd: f64, cgr: f64, qw_bwpd: f64, oil_vis: f64,
            injection: bool, pr: f64, theta: f64,
            zspec: Option<GasSpec>, grav_mult: f64, fric_mult: f64,
        ) -> Result<MarchOut, String> {
            segment_march_gas(
                thp, api, gsg, tid, rough, length, tht, bht, wsg,
                qg_mmscfd, cgr, qw_bwpd, oil_vis, injection, pr, theta, $gradient,
                zspec.as_ref(), grav_mult, fric_mult, None,
            )
        }
    };
}

macro_rules! oil_entry {
    ($name:ident, $gradient:expr) => {
        #[allow(clippy::too_many_arguments)]
        pub fn $name(
            thp: f64, api: f64, gsg: f64, tid: f64, rough: f64,
            length: f64, tht: f64, bht: f64, wsg: f64,
            qt_stbpd: f64, gor: f64, wc: f64, pb: f64, rsb: f64, sgsp: f64,
            rsb_scale: f64, injection: bool, theta: f64,
            vis_frac: f64, rsb_frac: f64, grav_mult: f64, fric_mult: f64,
        ) -> Result<MarchOut, String> {
            segment_march_oil(
                thp, api, gsg, tid, rough, length, tht, bht, wsg,
                qt_stbpd, gor, wc, pb, rsb, sgsp, rsb_scale, injection, theta,
                $gradient, vis_frac, rsb_frac, grav_mult, fric_mult, None,
            )
        }
    };
}

gas_entry!(hb_fbhp_gas, hb_gradient);
gas_entry!(wg_fbhp_gas, wg_gradient);
gas_entry!(gray_fbhp_gas, gray_gradient);
gas_entry!(bb_fbhp_gas, bb_gradient);

oil_entry!(hb_fbhp_oil, hb_gradient);
oil_entry!(wg_fbhp_oil, wg_gradient);
oil_entry!(gray_fbhp_oil, gray_gradient);
oil_entry!(bb_fbhp_oil, bb_gradient);

fn gradient_for(method: &str) -> Result<GradientFn, String> {
    match method {
        "HB" => Ok(hb_gradient),
        "WG" => Ok(wg_gradient),
        "GRAY" => Ok(gray_gradient),
        "BB" => Ok(bb_gradient),
        _ => Err(format!("unknown VLP method {method}")),
    }
}

/// Gas march returning per-step records (Python _vlp_profile_gas).
#[allow(clippy::too_many_arguments)]
pub fn vlp_profile_gas(
    method: &str, thp: f64, api: f64, gsg: f64, tid: f64, rough: f64,
    length: f64, tht: f64, bht: f64, wsg: f64,
    qg_mmscfd: f64, cgr: f64, qw_bwpd: f64, oil_vis: f64,
    injection: bool, pr: f64, theta: f64,
    zspec: Option<GasSpec>, grav_mult: f64, fric_mult: f64,
) -> Result<(f64, Vec<StepRec>, bool), String> {
    let mut rec = Vec::new();
    let (p, critical) = segment_march_gas(
        thp, api, gsg, tid, rough, length, tht, bht, wsg,
        qg_mmscfd, cgr, qw_bwpd, oil_vis, injection, pr, theta, gradient_for(method)?,
        zspec.as_ref(), grav_mult, fric_mult, Some(&mut rec),
    )?;
    Ok((p, rec, critical))
}

/// Oil march returning per-step records (Python _vlp_profile_oil).
#[allow(clippy::too_many_arguments)]
pub fn vlp_profile_oil(
    method: &str, thp: f64, api: f64, gsg: f64, tid: f64, rough: f64,
    length: f64, tht: f64, bht: f64, wsg: f64,
    qt_stbpd: f64, gor: f64, wc: f64, pb: f64, rsb: f64, sgsp: f64,
    rsb_scale: f64, injection: bool, theta: f64,
    vis_frac: f64, rsb_frac: f64, grav_mult: f64, fric_mult: f64,
) -> Result<(f64, Vec<StepRec>, bool), String> {
    let mut rec = Vec::new();
    let (p, critical) = segment_march_oil(
        thp, api, gsg, tid, rough, length, tht, bht, wsg,
        qt_stbpd, gor, wc, pb, rsb, sgsp, rsb_scale, injection, theta,
        gradient_for(method)?, vis_frac, rsb_frac, grav_mult, fric_mult, Some(&mut rec),
    )?;
    Ok((p, rec, critical))
}
