//! Interfacial tension correlations for VLP.
//! Direct port of nodal.py _dead_oil_ift / _gas_oil_ift / _gas_water_ift.

use super::constants::OPT_IFT_AM;
use super::pvt_helpers::{clamp, oil_density_mccain};

const SCF_STB_TO_M3M3: f64 = 0.178108;

/// Baker & Swerdloff dead oil IFT (dyne/cm).
fn dead_oil_ift(api: f64, temp_f: f64) -> f64 {
    let temp_c = (temp_f - 32.0) / 1.8;
    let a = 1.11591 - 0.00305 * temp_c;
    (a * (38.085 - 0.259 * api)).max(1.0)
}

/// Exponent of the density-difference law, fitted to measured tensions (nodal.py _IFT_DENS_EXP).
const IFT_DENS_EXP: f64 = 3.85;
/// Solution GOR limit for the condensate density (nodal.py _IFT_RS_MAX).
const IFT_RS_MAX: f64 = 3000.0;

/// Gas-oil IFT (dyne/cm) from the in-situ phase densities (lb/ft3). Port of nodal.py _gas_oil_ift.
pub fn gas_oil_ift(api: f64, temp_f: f64, rho_o: f64, rho_g: f64) -> f64 {
    let rho_dead = oil_density_mccain(0.0, 0.65, 141.5 / (api + 131.5), 14.7, temp_f);
    let ratio = ((rho_o - rho_g) / rho_dead).max(0.0).powf(IFT_DENS_EXP);
    (dead_oil_ift(api, temp_f) * ratio).max(1.0)
}

/// Gas-oil IFT (dyne/cm) of Abdul-Majeed & Abu Al-Soof (2000).
pub fn gas_oil_ift_am(api: f64, temp_f: f64, rs_scf_stb: f64) -> f64 {
    let sigma_od = dead_oil_ift(api, temp_f);
    if rs_scf_stb <= 0.0 {
        return sigma_od;
    }
    let rs_m3m3 = rs_scf_stb * SCF_STB_TO_M3M3;
    let ratio = if rs_m3m3 < 50.0 {
        1.0 / (1.0 + 0.02549 * rs_m3m3.powf(1.0157))
    } else {
        32.0436 * rs_m3m3.powf(-1.1367)
    };
    (sigma_od * clamp(ratio, 0.0, 1.0)).max(1.0)
}

/// Gas-condensate IFT (dyne/cm), the condensate saturated at rs. Port of nodal.py _condensate_ift.
#[allow(clippy::too_many_arguments)]
pub fn condensate_ift(
    api: f64, osg: f64, gsg: f64, temp_f: f64, p: f64, rs: f64, rho_g: f64, options: u8,
) -> f64 {
    if options & OPT_IFT_AM != 0 {
        return gas_oil_ift_am(api, temp_f, rs);
    }
    let rho_o = oil_density_mccain(rs.min(IFT_RS_MAX), gsg, osg, p, temp_f);
    gas_oil_ift(api, temp_f, rho_o, rho_g)
}

/// Jennings & Newman gas-water IFT (dyne/cm).
pub fn gas_water_ift(press_psia: f64, temp_f: f64) -> f64 {
    let p = press_psia.max(14.7);
    let sw74 = 75.0 - 1.108 * p.powf(0.349);
    let sw280 = 53.0 - 0.1048 * p.powf(0.637);
    if temp_f <= 74.0 {
        return sw74.max(1.0);
    } else if temp_f >= 280.0 {
        return sw280.max(1.0);
    }
    (sw74 + (sw280 - sw74) * (temp_f - 74.0) / (280.0 - 74.0)).max(1.0)
}

/// Blended IFT based on mass flow fractions.
pub fn interfacial_tension(
    p_avg: f64, temp_f: f64, sigma_og: f64,
    m_flow_o: f64, m_flow_w: f64, m_flow_g: f64,
) -> f64 {
    let sigma_wg = gas_water_ift(p_avg, temp_f);
    let sigma_ow = 26.0;
    let denom = m_flow_o * m_flow_w + m_flow_o * m_flow_g + m_flow_g * m_flow_w;
    if denom <= 0.0 {
        return 20.0;
    }
    (((m_flow_o * m_flow_w) * sigma_ow
        + (m_flow_o * m_flow_g) * sigma_og
        + (m_flow_g * m_flow_w) * sigma_wg) / denom)
    .max(1.0)
}
