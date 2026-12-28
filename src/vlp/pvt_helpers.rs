//! Simplified PVT helpers for VLP segment loops.
//! Direct port of the nodal.py simplified PVT helpers (_sutton_tc_pc,
//! _z_factor, _gas_viscosity and friends).

use super::constants::{MW_AIR, R_GAS};

/// Petrosky & Farshad (1995) undersaturated viscosity data limit, uob (cP);
/// Standing (1981) above it. Mirrors Python oil._constants._PF_UOB_MAX.
const PF_UOB_MAX: f64 = 3.546;

/// rho(p)/rho(pb) = exp(cofb (p - pb)) above Pb, else 1 (McCain Eq 3.20),
/// matching oil_deno above Pb. pb or rsb of zero carry no bubble point.
/// Mirrors Python nodal._undersaturated_compression.
pub fn undersaturated_compression(api: f64, sgsp: f64, pb: f64, p: f64, rsb: f64, degf: f64) -> f64 {
    if p <= pb || pb <= 0.0 || rsb <= 0.0 {
        return 1.0;
    }
    (crate::oil::density::cofb_mccain(api, sgsp, 0.0, pb, p, rsb, degf) * (p - pb)).exp()
}

const LN10: f64 = std::f64::consts::LN_10;

#[inline]
pub fn log10_safe(x: f64) -> f64 {
    if x <= 0.0 { -30.0 } else { x.ln() / LN10 }
}

#[inline]
pub fn clamp(val: f64, lo: f64, hi: f64) -> f64 {
    if val < lo { lo } else if val > hi { hi } else { val }
}

/// Sutton critical properties from gas SG.
#[inline]
pub fn sutton_tc_pc(sg: f64) -> (f64, f64) {
    let tpc = 169.2 + 349.5 * sg - 74.0 * sg * sg;
    let ppc = 756.8 - 131.0 * sg - 3.6 * sg * sg;
    (tpc, ppc)
}

/// Z-factor via Hall-Yarborough (1973).
pub fn z_factor(_sg: f64, temp_f: f64, press_psia: f64, tc: f64, pc: f64) -> f64 {
    if press_psia < 1.0 {
        return 1.0;
    }
    let tr = (temp_f + 459.67) / tc;
    let pr = press_psia / pc;

    let t_inv = 1.0 / tr;
    let a = -0.06125 * t_inv * (-1.2 * (1.0 - t_inv).powi(2)).exp();
    let b = 14.76 * t_inv - 9.76 * t_inv.powi(2) + 4.58 * t_inv.powi(3);
    let c = 90.7 * t_inv - 242.2 * t_inv.powi(2) + 42.4 * t_inv.powi(3);
    let d = 2.18 + 2.82 * t_inv;

    let mut y = clamp(0.0125 * pr * t_inv, 1e-10, 0.9);

    for _ in 0..50 {
        let y2 = y * y;
        let y3 = y2 * y;
        let y4 = y2 * y2;
        let one_m_y = 1.0 - y;
        if one_m_y.abs() < 1e-15 {
            break;
        }
        let fy = (y + y2 + y3 - y4) / one_m_y.powi(3)
            + a * pr - b * y2 + c * y.powf(d);
        let dfy = (1.0 + 4.0 * y + 4.0 * y2 - 4.0 * y3 + y4) / one_m_y.powi(4)
            - 2.0 * b * y + c * d * y.powf(d - 1.0);
        if dfy.abs() < 1e-30 {
            break;
        }
        let dy = fy / dfy;
        y -= dy;
        y = clamp(y, 1e-10, 0.99);
        if dy.abs() < 1e-12 {
            break;
        }
    }

    if y.abs() < 1e-30 {
        return 1.0;
    }
    let z = -a * pr / y;
    clamp(z, 0.1, 5.0)
}

/// Gas viscosity via Lee-Gonzalez-Eakin (1966) (cP).
pub fn gas_viscosity(sg: f64, temp_f: f64, press_psia: f64, z: f64, _tc: f64, _pc: f64) -> f64 {
    let temp_r = temp_f + 459.67;
    let mw = MW_AIR * sg;
    let rho_gcc = (MW_AIR * sg * press_psia / (z * R_GAS * temp_r)) / 62.428;

    let k_val = (9.4 + 0.02 * mw) * temp_r.powf(1.5) / (209.0 + 19.0 * mw + temp_r);
    let x_val = 3.5 + 986.0 / temp_r + 0.01 * mw;
    let y_val = 2.4 - 0.2 * x_val;
    let mut exp_arg = x_val * rho_gcc.powf(y_val);
    if exp_arg > 500.0 {
        exp_arg = 500.0;
    }
    (1e-4 * k_val * exp_arg.exp()).max(1e-6)
}

/// McCain (1990) water-gravity slope: gamma_w = 1 + 0.695e-6 * Cs, Cs NaCl ppm
/// (Properties of Petroleum Fluids, 2nd ed.; also Whitson & Brule, SPE
/// Monograph 20).
const MCCAIN_SG_PER_PPM: f64 = 0.695e-6;
/// Upper clamp on the inferred NaCl concentration, ppm (near halite saturation).
const NACL_PPM_MAX: f64 = 260_000.0;
/// NaCl molar mass, g/mol (as brine_props).
const MW_NACL: f64 = 58.4428;
/// psia -> MPa, the factor brine_props uses.
const PSI_TO_MPA: f64 = 0.00689476;
/// IF97 Region 1 bounds the brine viscosity chain is evaluated within.
const IF97_T_MIN_K: f64 = 273.15;
const IF97_T_MAX_K: f64 = 623.15;
const IF97_P_MAX_MPA: f64 = 100.0;

/// NaCl molality (mol/kg water) implied by a water specific gravity, from
/// McCain's gamma_w = 1 + 0.695e-6 * ppm, ppm clamped to [0, 260000].
/// wsg <= 1 is fresh water. Port of nodal.py _nacl_molality_from_wsg.
pub fn nacl_molality_from_wsg(wsg: f64) -> f64 {
    let ppm = ((wsg - 1.0) / MCCAIN_SG_PER_PPM).clamp(0.0, NACL_PPM_MAX);
    let wt = ppm / 1e4;
    1000.0 * (wt / 100.0) / (MW_NACL * (1.0 - wt / 100.0))
}

/// Gas-free NaCl brine viscosity (cP) at segment conditions: the library's
/// brine chain (IAPWS-2008 x Jones-Dole x Kestin pressure factor), with T held
/// in 273.15-623.15 K and P capped at 100 MPa (IF97 Region 1).
/// Port of nodal.py _water_viscosity.
pub fn water_viscosity(press_psia: f64, temp_f: f64, molality: f64) -> f64 {
    let t_k = ((temp_f - 32.0) / 1.8 + 273.15).clamp(IF97_T_MIN_K, IF97_T_MAX_K);
    let p_mpa = (press_psia * PSI_TO_MPA).min(IF97_P_MAX_MPA);
    crate::brine_visc::brine_viscosity_nacl(t_k, p_mpa, molality)
}

/// Standing (1947) solution GOR estimate (scf/STB).
pub fn standing_rs(gsg: f64, press_psia: f64, temp_f: f64, api: f64) -> f64 {
    let exponent = 0.00091 * temp_f - 0.0125 * api;
    let denom = 18.2 * 10.0_f64.powf(exponent);
    if denom <= 0.0 {
        return 0.0;
    }
    gsg * (press_psia / denom).max(0.0).powf(1.2048)
}

/// Velarde (1997) solution GOR vs pressure (scf/STB).
///
/// No range check here: `a1 > 1` makes this return negative Rs below Pb (rich
/// separator gas with light oil at high Pb). The march cannot raise from inside
/// the loop, so `check_velarde_range` gates it once in `_prepare_flow_inputs`
/// before any fbhp call reaches this crate. Keep that guard if a new entry point
/// is added.
pub fn velarde_rs(sgsp: f64, api: f64, temp_f: f64, pb: f64, rsb: f64, press_psia: f64) -> f64 {
    if press_psia >= pb {
        return rsb;
    }
    let (a1, a2, a3) = velarde_coefs(sgsp, api, temp_f, pb);
    let prr = ((press_psia - 14.7) / (pb - 14.7_f64).max(0.1)).max(0.0);
    (a1 * prr.powf(a2) + (1.0 - a1) * prr.powf(a3)) * rsb
}

fn velarde_coefs(sgsp: f64, api: f64, temp_f: f64, pb: f64) -> (f64, f64, f64) {
    let pb_diff = (pb - 14.7_f64).max(0.1);
    let a1 = 0.000000973 * sgsp.powf(1.672608) * api.powf(0.92987)
        * temp_f.powf(0.247235) * pb_diff.powf(1.056052);
    let a2 = 0.022339 * sgsp.powf(-1.004750) * api.powf(0.337711)
        * temp_f.powf(0.132795) * pb_diff.powf(0.302065);
    let a3 = 0.725167 * sgsp.powf(-1.485480) * api.powf(-0.164741)
        * temp_f.powf(-0.09133) * pb_diff.powf(0.047094);
    (a1, a2, a3)
}

/// Pressure (psia) at which Velarde's solution GOR is rs, for 0 < rs < rsb.
/// Mirrors Python _velarde_saturation_pressure.
fn velarde_saturation_pressure(sgsp: f64, api: f64, temp_f: f64, pb: f64, rsb: f64, rs: f64) -> f64 {
    let (a1, a2, a3) = velarde_coefs(sgsp, api, temp_f, pb);
    let target = (rs / rsb).ln();
    let mut x = target / a3;
    for _ in 0..50 {
        let t2 = a1 * (a2 * x).exp();
        let t3 = (1.0 - a1) * (a3 * x).exp();
        let dx = ((t2 + t3).ln() - target) * (t2 + t3) / (a2 * t2 + a3 * t3);
        x -= dx;
        if dx.abs() < 1e-13 {
            break;
        }
    }
    14.7 + (pb - 14.7).max(0.1) * x.exp()
}

/// Solution GOR, density (lb/ft3) and viscosity (cP) of the oil in a stream of
/// given GOR: Rs is at most the GOR, and the oil is undersaturated above the
/// pressure at which they are equal. Mirrors Python _oil_in_stream.
#[allow(clippy::too_many_arguments)]
pub fn oil_in_stream(
    p: f64, temp_f: f64, gor: f64, api: f64, sgsp: f64, pb: f64, rsb: f64,
    rsb_scale: f64, vis_frac: f64, rsb_frac: f64,
) -> (f64, f64, f64) {
    let (mut pb, mut rsb) = (pb, rsb);
    let mut rs = velarde_rs(sgsp, api, temp_f, pb, rsb / rsb_scale, p) * rsb_scale;
    if rs > gor {
        rs = gor.max(1e-6); // gas-free oil keeps the compressibility of its limit
        pb = velarde_saturation_pressure(sgsp, api, temp_f, pb, rsb, rs);
        rsb = rs;
    }
    let osg = 141.5 / (api + 131.5);
    let rho = oil_density_mccain(rs, sgsp, osg, p.min(pb), temp_f)
        * undersaturated_compression(api, sgsp, pb, p, rsb, temp_f);
    let vis = oil_viscosity_full(sgsp, api, temp_f, rsb, pb, p, vis_frac, rsb_frac);
    (rs, rho, vis)
}

/// Reservoir oil density via McCain iterative method (lb/ft^3).
pub fn oil_density_mccain(rs: f64, sgsp: f64, sgsto: f64, press_psia: f64, temp_f: f64) -> f64 {
    let mut rhopo1 = 52.8 - 0.01 * rs;
    let mut rhopo2 = rhopo1;
    for _ in 0..100 {
        let rhoa2 = -49.893 + 85.0149 * sgsp - 3.70373 * sgsp * rhopo1
            + 0.0479818 * sgsp * rhopo1 * rhopo1 + 2.98914 * rhopo1
            - 0.035688 * rhopo1 * rhopo1;
        let denom = if rhoa2.abs() > 1e-30 {
            73.71 + rs * sgsp / rhoa2
        } else {
            73.71
        };
        rhopo2 = (rs * sgsp + 4600.0 * sgsto) / denom;
        if (rhopo1 - rhopo2).abs() < 0.0003 {
            break;
        }
        rhopo1 = rhopo2;
    }

    let rhopo = rhopo2;
    let drhop = (0.167 + 16.181 * 10.0_f64.powf(-0.0425 * rhopo))
        * (press_psia / 1000.0)
        - 0.01 * (0.299 + 263.0 * 10.0_f64.powf(-0.0603 * rhopo))
            * (press_psia / 1000.0).powi(2);
    let rhobs = rhopo + drhop;
    let dt = (temp_f - 60.0).max(0.001);
    let drhot = (0.00302 + 1.505 * rhobs.powf(-0.951)) * dt.powf(0.938)
        - (0.0216 - 0.0233 * 10.0_f64.powf(-0.0161 * rhobs)) * dt.powf(0.475);
    rhobs - drhot
}

/// Oil viscosity (Beggs-Robinson + undersaturated correction) (cP).
pub fn oil_viscosity_full(
    sgsp: f64, api: f64, temp_f: f64, rsb: f64, pb: f64,
    press_psia: f64, vis_frac: f64, rsb_frac: f64,
) -> f64 {
    let rs = velarde_rs(sgsp, api, temp_f, pb, rsb / rsb_frac, press_psia) * rsb_frac;
    let c = 10.0_f64.powf(3.0324 - 0.02023 * api) * temp_f.powf(-1.163);
    let mu_od = 10.0_f64.powf(c) - 1.0;
    let a = 10.715 * (rs + 100.0).powf(-0.515);
    let b = 5.44 * (rs + 150.0).powf(-0.338);
    let mut mu_or = a * mu_od.powf(b);

    if press_psia > pb {
        let ab = 10.715 * (rsb + 100.0).powf(-0.515);
        let bb = 5.44 * (rsb + 150.0).powf(-0.338);
        let mu_orb = ab * mu_od.powf(bb);
        mu_or = if mu_orb > PF_UOB_MAX {
            // Standing (1981) beyond Petrosky-Farshad's data (mirrors Python)
            mu_orb + 0.001 * (press_psia - pb)
                * (0.024 * mu_orb.powf(1.6) + 0.038 * mu_orb.powf(0.56))
        } else {
            let log_mu = log10_safe(mu_orb);
            let aa = -1.0146 + 1.3322 * log_mu - 0.4876 * log_mu.powi(2)
                - 1.15036 * log_mu.powi(3);
            mu_orb + 0.0013449 * (press_psia - pb) * 10.0_f64.powf(aa)
        };
    }

    mu_or.max(0.001) * vis_frac
}
