use pyo3::prelude::*;
use pyo3::exceptions::PyValueError;
use crate::critical_properties;

const DEGF2R: f64 = 459.67;
#[allow(dead_code)] const R_GAS: f64 = 10.7316;
#[allow(dead_code)] const MW_AIR: f64 = 28.967;
#[allow(dead_code)] const MW_CO2: f64 = 44.01;
#[allow(dead_code)] const MW_H2S: f64 = 34.082;
#[allow(dead_code)] const MW_N2: f64 = 28.014;
#[allow(dead_code)] const MW_H2: f64 = 2.016;

// =========================================================================
// DAK Z-factor (Dranchuk & Abou-Kassem 1975)
// =========================================================================

/// DAK Z-factor from reduced pressure and temperature.
#[pyfunction]
pub fn dak_zfactor(pr: f64, tr: f64) -> PyResult<f64> {
    if !pr.is_finite() || !tr.is_finite() || tr == 0.0 {
        return Ok(f64::NAN);
    }
    Ok(dak_core(pr, tr))
}

fn dak_core(pr: f64, tr: f64) -> f64 {
    let a1: f64 = 0.3265;
    let a2: f64 = -1.0700;
    let a3: f64 = -0.5339;
    let a4: f64 = 0.01569;
    let a5: f64 = -0.05165;
    let a6: f64 = 0.5475;
    let a7: f64 = -0.7361;
    let a8: f64 = 0.1844;
    let a9: f64 = 0.1056;
    let a10: f64 = 0.6134;
    let a11: f64 = 0.7210;

    let tr2 = tr * tr;
    let tr3 = tr2 * tr;
    let tr4 = tr3 * tr;
    let tr5 = tr4 * tr;

    let r1 = a1 + a2 / tr + a3 / tr3 + a4 / tr4 + a5 / tr5;
    let r2 = 0.27 * pr / tr;
    let r3 = a6 + a7 / tr + a8 / tr2;
    let r4 = a9 * (a7 / tr + a8 / tr2);
    let r5 = a10 / tr3;

    let mut rhor = (0.27 * pr / tr).max(1e-10);
    let tolerance = 1e-6;

    for _ in 0..100 {
        let r2_val = rhor * rhor;
        let r5_val = rhor * rhor * rhor * rhor * rhor;
        let exp_term = (-a11 * r2_val).exp();

        let f_val = r1 * rhor - r2 / rhor + r3 * r2_val - r4 * r5_val
            + r5 * r2_val * (1.0 + a11 * r2_val) * exp_term + 1.0;

        if f_val.abs() < tolerance {
            break;
        }

        // d/drhor of r5*rhor^2*(1+a11*rhor^2)*exp(-a11*rhor^2)
        // = 2*r5*rhor*exp(-a11*rhor^2) * (1 + a11*rhor^2 - (a11*rhor^2)^2)
        let fp_val = r1 + r2 / (rhor * rhor)
            + 2.0 * r3 * rhor
            - 5.0 * r4 * rhor * rhor * rhor * rhor
            + 2.0 * r5 * rhor * exp_term
                * (1.0 + a11 * r2_val - (a11 * r2_val) * (a11 * r2_val));

        let fp_safe = if fp_val.abs() < 1e-30 { 1e-30 } else { fp_val };
        let step = f_val / fp_safe;
        let rhor_new = (rhor - step).max(1e-10);

        if (rhor - rhor_new).abs() < tolerance {
            rhor = rhor_new;
            break;
        }
        rhor = rhor_new;
    }

    // Below Tr ~1.0 in the two-phase region there is no single-phase gas root:
    // Newton collapses rhor towards its floor and the step test reports
    // convergence on a Z of order 1e8. Re-check the residual (mirrors Python).
    let r2_val = rhor * rhor;
    let f_exit = r1 * rhor - r2 / rhor + r3 * r2_val - r4 * r2_val * r2_val * rhor
        + r5 * r2_val * (1.0 + a11 * r2_val) * (-a11 * r2_val).exp() + 1.0;
    if f_exit.abs() > 1e-4 {
        return f64::NAN;
    }
    0.27 * pr / (rhor * tr)
}

// =========================================================================
// Hall-Yarborough Z-factor (1973)
// =========================================================================

/// Hall-Yarborough Z-factor from reduced pressure and temperature.
#[pyfunction]
pub fn hall_yarborough_zfactor(pr: f64, tr: f64) -> PyResult<f64> {
    if !pr.is_finite() || !tr.is_finite() || tr == 0.0 {
        return Ok(f64::NAN);
    }
    Ok(hy_core(pr, tr))
}

fn hy_core(pr: f64, tr: f64) -> f64 {
    let tpr_inv = 1.0 / tr;
    let t2 = tpr_inv * tpr_inv;
    let a = 0.06125 * tpr_inv * (-1.2 * (1.0 - tpr_inv).powi(2)).exp();
    let b = tpr_inv * (14.76 - 9.76 * tpr_inv + 4.58 * t2);
    let c = tpr_inv * (90.7 - 242.2 * tpr_inv + 42.4 * t2);
    let d_exp = 2.18 + 2.82 * tpr_inv;

    // Initial guess for reduced density y from Z = 1 (classic HY starting point)
    let mut y = (a * pr).max(1e-10);
    let mut converged = false;

    for _ in 0..100 {
        // Newton-Raphson step on y, then compare successive iterates
        let y_safe = y.clamp(1e-10, 0.99);
        let omy = 1.0 - y_safe;
        let omy3 = omy * omy * omy;
        let omy4 = omy3 * omy;
        let y2 = y_safe * y_safe;
        let y3 = y2 * y_safe;
        let y4 = y3 * y_safe;

        let f_val = (y_safe + y2 + y3 - y4) / omy3
            - a * pr - b * y2 + c * y_safe.powf(d_exp);
        let df_val = (1.0 + 4.0 * y_safe + 4.0 * y2 - 4.0 * y3 + y4) / omy4
            - 2.0 * b * y_safe + c * d_exp * y_safe.powf(d_exp - 1.0);

        let df_safe = if df_val.abs() < 1e-30 { 1e-30 } else { df_val };
        let y_new = (y_safe - f_val / df_safe).max(1e-10);
        let rel_err = (y_new - y).abs() / y_new.abs().max(1e-10);
        y = y_new;
        if rel_err <= 0.0005 {
            converged = true;
            break;
        }
    }

    // Still cycling after 100 passes: no single-phase root (Tr below ~1.0);
    // the last iterate would be exactly Z = 1.0 (mirrors Python).
    if !converged {
        return f64::NAN;
    }
    y = y.max(1e-30);
    a * pr / y
}

// =========================================================================
// Full pipeline functions
// =========================================================================

/// DAK full pipeline: Sutton -> Wichert-Aziz -> DAK
#[pyfunction]
pub fn dak_zfactor_full(
    p_psia: f64,
    t_degf: f64,
    sg: f64,
    co2_frac: f64,
    h2s_frac: f64,
    n2_frac: f64,
) -> PyResult<f64> {
    let (tpc, ppc) = critical_properties::sutton_wa_internal(sg, co2_frac, h2s_frac, n2_frac)
        .map_err(PyValueError::new_err)?;

    let t_rankine = t_degf + DEGF2R;
    let pr = p_psia / ppc;
    let tr = t_rankine / tpc;
    Ok(dak_core(pr, tr))
}

/// Hall-Yarborough full pipeline: Sutton -> Wichert-Aziz -> HY
#[pyfunction]
pub fn hall_yarborough_zfactor_full(
    p_psia: f64,
    t_degf: f64,
    sg: f64,
    co2_frac: f64,
    h2s_frac: f64,
    n2_frac: f64,
) -> PyResult<f64> {
    let (tpc, ppc) = critical_properties::sutton_wa_internal(sg, co2_frac, h2s_frac, n2_frac)
        .map_err(PyValueError::new_err)?;

    let t_rankine = t_degf + DEGF2R;
    let pr = p_psia / ppc;
    let tr = t_rankine / tpc;
    Ok(hy_core(pr, tr))
}

// =========================================================================
// BNS Z-factor (Peng-Robinson EOS, 6-component: CO2, H2S, N2, H2, He, Gas)
// =========================================================================

// EOS parameters: [CO2=0, H2S=1, N2=2, H2=3, He=4, Gas=5]
//
// !!! He Tc = 6.35 degR is DELIBERATELY NON-STANDARD (NIST 9.35 degR). Not a typo: it
// sets the Stiel-Thodos dilute viscosity in LBC, ~25% low for He at the true Tc and not
// repairable through VcVis; the density fit is insensitive to it. He Tc, ACF, VSHIFT
// and VCVIS are one regressed set (Burgoyne, 2026). All He BIPs are zero.
pub const NC: usize = 6;
pub const IGAS: usize = 5;
#[allow(dead_code)]
const BNS_MWS: [f64; NC] = [44.01, 34.082, 28.014, 2.016, 4.003, 0.0]; // Gas MW set at runtime
const BNS_TCS: [f64; NC] = [547.416, 672.120, 227.160, 47.430, 6.350, 1.0]; // Gas Tc set at runtime
const BNS_PCS: [f64; NC] = [1069.51, 1299.97, 492.84, 187.5300, 32.9236, 1.0]; // Gas Pc set at runtime
const BNS_ACF: [f64; NC] = [0.12253, 0.04909, 0.037, -0.21700, -0.17984, -0.03899];
const BNS_VSHIFT: [f64; NC] = [-0.27607, -0.22901, -0.21066, -0.36270, -0.078082, -0.19076];
const BNS_OMEGAA: [f64; NC] = [0.427671, 0.436725, 0.457236, 0.457236, 0.457236, 0.457236];
const BNS_OMEGAB: [f64; NC] = [0.0696397, 0.0724345, 0.0777961, 0.0777961, 0.0777961, 0.0777961];

// BIP constant matrix (6x6, row-major); He row/column all zero
const BIP_CONST: [[f64; NC]; NC] = [
    [ 0.0,       0.248638, -0.25,     -0.247153, 0.0, -0.145561],
    [ 0.248638,  0.0,      -0.204414,  0.0,      0.0,  0.16852],
    [-0.25,     -0.204414,  0.0,      -0.166253, 0.0, -0.108],
    [-0.247153,  0.0,      -0.166253,  0.0,      0.0, -0.0620119],
    [ 0.0,       0.0,       0.0,       0.0,      0.0,  0.0],
    [-0.145561,  0.16852,  -0.108,    -0.0620119, 0.0, 0.0],
];

// BIP slope/Tc matrix (6x6); He row/column all zero
const BIP_SLOPE_TC: [[f64; NC]; NC] = [
    [  0.0,          -75.64467996,  63.51120432, 89.65031832, 0.0, 0.0],
    [-75.64467996,    0.0,         157.55635404,  0.0,        0.0, 0.0],
    [ 63.51120432,  157.55635404,   0.0,         17.90313836, 0.0, 0.0],
    [ 89.65031832,    0.0,          17.90313836,  0.0,        0.0, 0.0],
    [  0.0,            0.0,          0.0,          0.0,        0.0, 0.0],
    [  0.0,            0.0,          0.0,          0.0,        0.0, 0.0],
];

// Gas column BIP slopes (He-Gas slope zero)
const BIP_GAS_SLOPES: [f64; IGAS] = [0.276572, -0.122378, 0.0605506, 0.0427873, 0.0];

fn calc_bips(deg_r: f64, tpc_hc: f64) -> [[f64; NC]; NC] {
    let mut kij = [[0.0_f64; NC]; NC];
    for i in 0..NC {
        for j in 0..NC {
            let mut slope = BIP_SLOPE_TC[i][j];
            // Gas column/row adjustments
            if i == IGAS && j < IGAS {
                slope = BIP_GAS_SLOPES[j] * tpc_hc;
            } else if j == IGAS && i < IGAS {
                slope = BIP_GAS_SLOPES[i] * tpc_hc;
            }
            kij[i][j] = BIP_CONST[i][j] + slope / deg_r;
        }
    }
    kij
}

/// Cardano cubic solver for monic cubic z^3 + c2*z^2 + c1*z + c0 = 0
/// flag: 1=max root, -1=min root
fn cardano_cubic(c2: f64, c1: f64, c0: f64, flag: i32) -> f64 {
    let p = (3.0 * c1 - c2 * c2) / 3.0;
    let q = (2.0 * c2 * c2 * c2 - 9.0 * c2 * c1 + 27.0 * c0) / 27.0;
    let disc = q * q / 4.0 + p * p * p / 27.0;

    if disc < 0.0 {
        let m = 2.0 * (-p / 3.0).sqrt();
        let qpm = (3.0 * q / (p * m)).clamp(-1.0, 1.0);
        let theta1 = qpm.acos() / 3.0;
        let r0 = m * theta1.cos() - c2 / 3.0;
        let r1 = m * (theta1 + 4.0 * std::f64::consts::PI / 3.0).cos() - c2 / 3.0;
        let r2 = m * (theta1 + 2.0 * std::f64::consts::PI / 3.0).cos() - c2 / 3.0;
        if flag == 1 {
            r0.max(r1).max(r2)
        } else {
            r0.min(r1).min(r2)
        }
    } else {
        let sqrt_disc = disc.sqrt();
        let pp = -q / 2.0 + sqrt_disc;
        let qq = -q / 2.0 - sqrt_disc;
        let pp_cr = if pp >= 0.0 { pp.cbrt() } else { -(-pp).cbrt() };
        let qq_cr = if qq >= 0.0 { qq.cbrt() } else { -(-qq).cbrt() };
        pp_cr + qq_cr - c2 / 3.0
    }
}

/// Halley's method for finding max root of cubic z^3 + c2*z^2 + c1*z + c0 = 0,
/// using Z* = Z - B transformation (per Aaron Zick's reformulation).
/// For any standard cubic EOS with non-negative A, all physical Z* roots
/// lie in (0, 1], eliminating negative/huge roots and guaranteeing convergence.
/// Returns Z (not Z*), i.e. the B offset is added back before returning.
fn halley_cubic_zstar(a_mix: f64, b_mix: f64) -> f64 {
    // Z* cubic: Z*³ + d2·Z*² + d1·Z* + d0 = 0
    // where f*(0) = d0 = -2B² < 0 and f*(1) = A >= 0
    let d2 = 4.0 * b_mix - 1.0;
    let d1 = a_mix + 2.0 * b_mix * (b_mix - 2.0);
    let d0 = -2.0 * b_mix * b_mix;

    // Start at Z* = 1 where f* = A >= 0 (above largest root).
    let mut zs = 1.0_f64;

    for _ in 0..50 {
        let f = zs * zs * zs + d2 * zs * zs + d1 * zs + d0;
        let fp = 3.0 * zs * zs + 2.0 * d2 * zs + d1;
        let fpp = 6.0 * zs + 2.0 * d2;

        let fp_safe = if fp.abs() < 1e-30 { 1e-30 } else { fp };
        let dz = f / fp_safe;
        let denom = fp_safe - 0.5 * dz * fpp;
        let denom_safe = if denom.abs() < 1e-30 { 1e-30 } else { denom };
        let dz_final = f / denom_safe;
        zs -= dz_final;
        if dz_final.abs() < 1e-12 {
            break;
        }
    }

    // Succeeded where Z* ended inside the physical range and the cubic closes there
    let closure = ((zs + d2) * zs + d1) * zs + d0;
    if zs > 0.0 && closure.abs() <= 1e-6 {
        return zs + b_mix;
    }

    // Otherwise solve the cubic in Z in closed form
    let c2 = -(1.0 - b_mix);
    let c1 = a_mix - 3.0 * b_mix * b_mix - 2.0 * b_mix;
    let c0 = -(a_mix * b_mix - b_mix * b_mix - b_mix * b_mix * b_mix);
    cardano_cubic(c2, c1, c0, 1)
}

fn bns_zfactor_core(
    p_psia: f64,
    deg_r: f64,
    co2: f64,
    h2s: f64,
    n2: f64,
    h2: f64,
    he: f64,
    tpc_hc: f64,
    ppc_hc: f64,
) -> f64 {
    let zi = [co2, h2s, n2, h2, he, 1.0 - co2 - h2s - n2 - h2 - he];

    // Set up component properties
    let mut tcs = BNS_TCS;
    let mut pcs = BNS_PCS;
    tcs[IGAS] = tpc_hc;
    pcs[IGAS] = ppc_hc;

    // Reduced temperatures, alpha function, m parameter
    let mut trs = [0.0; NC];
    let mut alpha = [0.0; NC];
    for i in 0..NC {
        trs[i] = deg_r / tcs[i];
        let m = 0.37464 + 1.54226 * BNS_ACF[i] - 0.26992 * BNS_ACF[i] * BNS_ACF[i];
        let sqrt_tr = trs[i].sqrt();
        alpha[i] = (1.0 + m * (1.0 - sqrt_tr)).powi(2);
    }

    // BIP matrix
    let kij = calc_bips(deg_r, tpc_hc);

    // EOS parameters for this pressure
    let mut ai = [0.0; NC];
    let mut bi = [0.0; NC];
    for i in 0..NC {
        let pr_i = p_psia / pcs[i];
        ai[i] = BNS_OMEGAA[i] * alpha[i] * pr_i / (trs[i] * trs[i]);
        bi[i] = BNS_OMEGAB[i] * pr_i / trs[i];
    }

    // Mixing rules
    let mut sqrt_ai = [0.0; NC];
    for i in 0..NC {
        sqrt_ai[i] = ai[i].sqrt();
    }

    // A = sum_i sum_j zi*zj*sqrt(ai*aj)*(1-kij)
    let mut a_mix = 0.0;
    for i in 0..NC {
        for j in 0..NC {
            a_mix += zi[i] * zi[j] * sqrt_ai[i] * sqrt_ai[j] * (1.0 - kij[i][j]);
        }
    }

    // B = sum_i zi*bi
    let mut b_mix = 0.0;
    for i in 0..NC {
        b_mix += zi[i] * bi[i];
    }

    // Solve cubic in Z* = Z - B space (Aaron Zick reformulation)
    let z_max = halley_cubic_zstar(a_mix, b_mix);

    // Fugacity-based root selection for sub-critical conditions.
    // Use Z* cubic discriminant to check for 3-root case.
    let d2 = 4.0 * b_mix - 1.0;
    let d1 = a_mix + 2.0 * b_mix * (b_mix - 2.0);
    let d0 = -2.0 * b_mix * b_mix;
    let p_d = (3.0 * d1 - d2 * d2) / 3.0;
    let q_d = (2.0 * d2 * d2 * d2 - 9.0 * d2 * d1 + 27.0 * d0) / 27.0;
    let disc = q_d * q_d / 4.0 + p_d * p_d * p_d / 27.0;

    let z_selected = if disc < -1e-15 {
        // 3 real roots — find min root via deflation in Z* space
        let zs_max = z_max - b_mix; // convert back to Z*
        let b_q = d2 + zs_max;
        let c_q = d1 + zs_max * b_q;
        let det = (b_q * b_q - 4.0 * c_q).max(0.0);
        let zs_min = (-b_q - det.sqrt()) / 2.0;
        let z_min = zs_min + b_mix; // convert to Z

        // Fugacity comparison (Gibbs criterion); Z > B ↔ Z* > 0
        if zs_min > 0.0 {
            let sqrt2: f64 = std::f64::consts::SQRT_2;
            let s2p1 = 1.0 + sqrt2;
            let s2m1 = sqrt2 - 1.0;

            let ln_phi = |zv: f64| -> f64 {
                (zv - 1.0) - (zv - b_mix).ln()
                    - a_mix / (2.0 * sqrt2 * b_mix)
                        * ((zv + s2p1 * b_mix) / (zv - s2m1 * b_mix)).ln()
            };

            if ln_phi(z_min) < ln_phi(z_max) {
                z_min
            } else {
                z_max
            }
        } else {
            z_max
        }
    } else {
        z_max
    };

    // Volume translation
    let mut vshift = 0.0;
    for i in 0..NC {
        vshift += zi[i] * BNS_VSHIFT[i] * bi[i];
    }

    z_selected - vshift
}

/// BNS full pipeline: BNS pseudocritical -> BNS PR-EOS Z-factor
#[pyfunction]
#[pyo3(signature = (p_psia, t_degf, sg, co2_frac, h2s_frac, n2_frac, h2_frac, he_frac=0.0))]
pub fn bns_zfactor_full(
    p_psia: f64,
    t_degf: f64,
    sg: f64,
    co2_frac: f64,
    h2s_frac: f64,
    n2_frac: f64,
    h2_frac: f64,
    he_frac: f64,
) -> PyResult<f64> {
    let deg_r = t_degf + DEGF2R;
    let (tpc, ppc, _sg_hc) = critical_properties::bns_pseudocritical_internal(
        sg, co2_frac, h2s_frac, n2_frac, h2_frac, he_frac
    );

    Ok(bns_zfactor_core(p_psia, deg_r, co2_frac, h2s_frac, n2_frac, h2_frac, he_frac, tpc, ppc))
}

// =========================================================================
// Batch (vectorized) pipeline functions — precompute once, loop pressures
// =========================================================================

/// DAK Z-factor for a batch of pressures. Precomputes Sutton+WA critical properties once.
/// If tc_user > 0 and pc_user > 0, those replace the SUT mixture Tc/Pc.
#[pyfunction]
#[pyo3(signature = (pressures, t_degf, sg, co2_frac, h2s_frac, n2_frac, tc_user=0.0, pc_user=0.0))]
pub fn dak_zfactor_batch(
    pressures: Vec<f64>,
    t_degf: f64,
    sg: f64,
    co2_frac: f64,
    h2s_frac: f64,
    n2_frac: f64,
    tc_user: f64,
    pc_user: f64,
) -> PyResult<Vec<f64>> {
    let (tpc, ppc) = if tc_user > 0.0 && pc_user > 0.0 {
        (tc_user, pc_user)
    } else {
        critical_properties::sutton_wa_internal(sg, co2_frac, h2s_frac, n2_frac)
            .map_err(PyValueError::new_err)?
    };
    let t_rankine = t_degf + DEGF2R;
    let tr = t_rankine / tpc;

    let result: Vec<f64> = pressures.iter().map(|&p| {
        let pr = p / ppc;
        dak_core(pr, tr)
    }).collect();

    Ok(result)
}

/// Hall-Yarborough Z-factor for a batch of pressures. Precomputes Sutton+WA critical properties once.
/// If tc_user > 0 and pc_user > 0, those replace the SUT mixture Tc/Pc.
#[pyfunction]
#[pyo3(signature = (pressures, t_degf, sg, co2_frac, h2s_frac, n2_frac, tc_user=0.0, pc_user=0.0))]
pub fn hy_zfactor_batch(
    pressures: Vec<f64>,
    t_degf: f64,
    sg: f64,
    co2_frac: f64,
    h2s_frac: f64,
    n2_frac: f64,
    tc_user: f64,
    pc_user: f64,
) -> PyResult<Vec<f64>> {
    let (tpc, ppc) = if tc_user > 0.0 && pc_user > 0.0 {
        (tc_user, pc_user)
    } else {
        critical_properties::sutton_wa_internal(sg, co2_frac, h2s_frac, n2_frac)
            .map_err(PyValueError::new_err)?
    };
    let t_rankine = t_degf + DEGF2R;
    let tr = t_rankine / tpc;

    let result: Vec<f64> = pressures.iter().map(|&p| {
        let pr = p / ppc;
        hy_core(pr, tr)
    }).collect();

    Ok(result)
}

/// BNS Z-factor for a batch of pressures. Precomputes critical properties, BIPs,
/// alpha, and m once — loops only mixing rules, cubic solve, and fugacity selection.
/// If tc_user > 0 and pc_user > 0, those replace only the hydrocarbon pseudo-component
/// Tc/Pc (inert component Tc/Pc remain at BNS internal constants).
#[pyfunction]
#[pyo3(signature = (pressures, t_degf, sg, co2_frac, h2s_frac, n2_frac, h2_frac, tc_user=0.0, pc_user=0.0, he_frac=0.0))]
pub fn bns_zfactor_batch(
    pressures: Vec<f64>,
    t_degf: f64,
    sg: f64,
    co2_frac: f64,
    h2s_frac: f64,
    n2_frac: f64,
    h2_frac: f64,
    tc_user: f64,
    pc_user: f64,
    he_frac: f64,
) -> PyResult<Vec<f64>> {
    let deg_r = t_degf + DEGF2R;
    let (tpc_hc, ppc_hc) = if tc_user > 0.0 && pc_user > 0.0 {
        (tc_user, pc_user)
    } else {
        let (t, p, _) = critical_properties::bns_pseudocritical_internal(
            sg, co2_frac, h2s_frac, n2_frac, h2_frac, he_frac
        );
        (t, p)
    };

    let result: Vec<f64> = pressures.iter().map(|&p| {
        bns_zfactor_core(p, deg_r, co2_frac, h2s_frac, n2_frac, h2_frac, he_frac, tpc_hc, ppc_hc)
    }).collect();

    Ok(result)
}

// =========================================================================
// Public wrappers for cross-module access (used by pseudopressure)
// =========================================================================

pub fn dak_core_pub(pr: f64, tr: f64) -> f64 {
    dak_core(pr, tr)
}

pub fn hy_core_pub(pr: f64, tr: f64) -> f64 {
    hy_core(pr, tr)
}

pub fn bns_zfactor_core_pub(
    p_psia: f64,
    deg_r: f64,
    co2: f64,
    h2s: f64,
    n2: f64,
    h2: f64,
    he: f64,
    tpc_hc: f64,
    ppc_hc: f64,
) -> f64 {
    bns_zfactor_core(p_psia, deg_r, co2, h2s, n2, h2, he, tpc_hc, ppc_hc)
}
