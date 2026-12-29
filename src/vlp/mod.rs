// The eight #[pyfunction] wrappers below take 16-20 arguments each because
// that IS the Python signature: nodal.fbhp passes every flow and geometry
// parameter positionally across the PyO3 boundary, which cannot take a Rust
// struct. The forwarding bodies hold no logic, so there is nothing to diverge.
#![allow(clippy::too_many_arguments)]

//! VLP segment loop acceleration module.
//! Exposes 8 pyfunction exports for the 4 VLP methods x 2 fluid types, plus
//! two per-step profile marches (gas, oil).
//! All entry points route through the shared segment march in march.rs.
//! A diverged march (pressure below 1 psia) or an injector reaching critical
//! flow maps to a Python RuntimeError with the same message as nodal.py. Each
//! export returns (bhp, critical) - (bhp, records, critical) for the profiles -
//! where critical flags a producer march that reached Ek >= 1 (fbhp warns).

use pyo3::exceptions::PyRuntimeError;
use pyo3::prelude::*;

pub mod constants;
pub mod pvt_helpers;
pub mod ift;
pub mod friction;
pub mod holdup_wg;
pub mod holdup_gray;
pub mod holdup_bb;
pub mod march;
pub mod static_column;

/// Water-phase viscosity used by the marches (cP), for parity testing
/// against nodal.py _water_viscosity(p, T, _nacl_molality_from_wsg(wsg)).
#[pyfunction]
pub fn vlp_water_viscosity_rust(press_psia: f64, temp_f: f64, wsg: f64) -> f64 {
    pvt_helpers::water_viscosity(press_psia, temp_f, pvt_helpers::nacl_molality_from_wsg(wsg))
}

/// HB gas VLP segment loop.
#[pyfunction]
#[pyo3(signature = (thp, api, gsg, tid, rough, length, tht, bht, wsg, qg_mmscfd, cgr, qw_bwpd, oil_vis, injection, pr, theta, zspec=None, grav_mult=1.0, fric_mult=1.0, options=0))]
pub fn hb_fbhp_gas_rust(
    thp: f64, api: f64, gsg: f64, tid: f64, rough: f64,
    length: f64, tht: f64, bht: f64, wsg: f64,
    qg_mmscfd: f64, cgr: f64, qw_bwpd: f64, oil_vis: f64,
    injection: bool, pr: f64, theta: f64,
    zspec: Option<static_column::GasSpec>, grav_mult: f64, fric_mult: f64, options: u8,
) -> PyResult<(f64, bool)> {
    march::hb_fbhp_gas(
        thp, api, gsg, tid, rough, length, tht, bht, wsg,
        qg_mmscfd, cgr, qw_bwpd, oil_vis, injection, pr, theta, zspec, grav_mult, fric_mult, options,
    )
    .map_err(PyRuntimeError::new_err)
}

/// HB oil VLP segment loop.
#[pyfunction]
#[pyo3(signature = (thp, api, gsg, tid, rough, length, tht, bht, wsg, qt_stbpd, gor, wc, pb, rsb, sgsp, rsb_scale, injection, theta, vis_frac, rsb_frac, grav_mult=1.0, fric_mult=1.0, options=0))]
pub fn hb_fbhp_oil_rust(
    thp: f64, api: f64, gsg: f64, tid: f64, rough: f64,
    length: f64, tht: f64, bht: f64, wsg: f64,
    qt_stbpd: f64, gor: f64, wc: f64, pb: f64, rsb: f64, sgsp: f64,
    rsb_scale: f64, injection: bool, theta: f64,
    vis_frac: f64, rsb_frac: f64, grav_mult: f64, fric_mult: f64, options: u8,
) -> PyResult<(f64, bool)> {
    march::hb_fbhp_oil(
        thp, api, gsg, tid, rough, length, tht, bht, wsg,
        qt_stbpd, gor, wc, pb, rsb, sgsp, rsb_scale, injection, theta,
        vis_frac, rsb_frac, grav_mult, fric_mult, options,
    )
    .map_err(PyRuntimeError::new_err)
}

/// WG gas VLP segment loop.
#[pyfunction]
#[pyo3(signature = (thp, api, gsg, tid, rough, length, tht, bht, wsg, qg_mmscfd, cgr, qw_bwpd, oil_vis, injection, pr, theta, zspec=None, grav_mult=1.0, fric_mult=1.0, options=0))]
pub fn wg_fbhp_gas_rust(
    thp: f64, api: f64, gsg: f64, tid: f64, rough: f64,
    length: f64, tht: f64, bht: f64, wsg: f64,
    qg_mmscfd: f64, cgr: f64, qw_bwpd: f64, oil_vis: f64,
    injection: bool, pr: f64, theta: f64,
    zspec: Option<static_column::GasSpec>, grav_mult: f64, fric_mult: f64, options: u8,
) -> PyResult<(f64, bool)> {
    march::wg_fbhp_gas(
        thp, api, gsg, tid, rough, length, tht, bht, wsg,
        qg_mmscfd, cgr, qw_bwpd, oil_vis, injection, pr, theta, zspec, grav_mult, fric_mult, options,
    )
    .map_err(PyRuntimeError::new_err)
}

/// WG oil VLP segment loop.
#[pyfunction]
#[pyo3(signature = (thp, api, gsg, tid, rough, length, tht, bht, wsg, qt_stbpd, gor, wc, pb, rsb, sgsp, rsb_scale, injection, theta, vis_frac, rsb_frac, grav_mult=1.0, fric_mult=1.0, options=0))]
pub fn wg_fbhp_oil_rust(
    thp: f64, api: f64, gsg: f64, tid: f64, rough: f64,
    length: f64, tht: f64, bht: f64, wsg: f64,
    qt_stbpd: f64, gor: f64, wc: f64, pb: f64, rsb: f64, sgsp: f64,
    rsb_scale: f64, injection: bool, theta: f64,
    vis_frac: f64, rsb_frac: f64, grav_mult: f64, fric_mult: f64, options: u8,
) -> PyResult<(f64, bool)> {
    march::wg_fbhp_oil(
        thp, api, gsg, tid, rough, length, tht, bht, wsg,
        qt_stbpd, gor, wc, pb, rsb, sgsp, rsb_scale, injection, theta,
        vis_frac, rsb_frac, grav_mult, fric_mult, options,
    )
    .map_err(PyRuntimeError::new_err)
}

/// Gray gas VLP segment loop.
#[pyfunction]
#[pyo3(signature = (thp, api, gsg, tid, rough, length, tht, bht, wsg, qg_mmscfd, cgr, qw_bwpd, oil_vis, injection, pr, theta, zspec=None, grav_mult=1.0, fric_mult=1.0, options=0))]
pub fn gray_fbhp_gas_rust(
    thp: f64, api: f64, gsg: f64, tid: f64, rough: f64,
    length: f64, tht: f64, bht: f64, wsg: f64,
    qg_mmscfd: f64, cgr: f64, qw_bwpd: f64, oil_vis: f64,
    injection: bool, pr: f64, theta: f64,
    zspec: Option<static_column::GasSpec>, grav_mult: f64, fric_mult: f64, options: u8,
) -> PyResult<(f64, bool)> {
    march::gray_fbhp_gas(
        thp, api, gsg, tid, rough, length, tht, bht, wsg,
        qg_mmscfd, cgr, qw_bwpd, oil_vis, injection, pr, theta, zspec, grav_mult, fric_mult, options,
    )
    .map_err(PyRuntimeError::new_err)
}

/// Gray oil VLP segment loop.
#[pyfunction]
#[pyo3(signature = (thp, api, gsg, tid, rough, length, tht, bht, wsg, qt_stbpd, gor, wc, pb, rsb, sgsp, rsb_scale, injection, theta, vis_frac, rsb_frac, grav_mult=1.0, fric_mult=1.0, options=0))]
pub fn gray_fbhp_oil_rust(
    thp: f64, api: f64, gsg: f64, tid: f64, rough: f64,
    length: f64, tht: f64, bht: f64, wsg: f64,
    qt_stbpd: f64, gor: f64, wc: f64, pb: f64, rsb: f64, sgsp: f64,
    rsb_scale: f64, injection: bool, theta: f64,
    vis_frac: f64, rsb_frac: f64, grav_mult: f64, fric_mult: f64, options: u8,
) -> PyResult<(f64, bool)> {
    march::gray_fbhp_oil(
        thp, api, gsg, tid, rough, length, tht, bht, wsg,
        qt_stbpd, gor, wc, pb, rsb, sgsp, rsb_scale, injection, theta,
        vis_frac, rsb_frac, grav_mult, fric_mult, options,
    )
    .map_err(PyRuntimeError::new_err)
}

/// BB gas VLP segment loop.
#[pyfunction]
#[pyo3(signature = (thp, api, gsg, tid, rough, length, tht, bht, wsg, qg_mmscfd, cgr, qw_bwpd, oil_vis, injection, pr, theta, zspec=None, grav_mult=1.0, fric_mult=1.0, options=0))]
pub fn bb_fbhp_gas_rust(
    thp: f64, api: f64, gsg: f64, tid: f64, rough: f64,
    length: f64, tht: f64, bht: f64, wsg: f64,
    qg_mmscfd: f64, cgr: f64, qw_bwpd: f64, oil_vis: f64,
    injection: bool, pr: f64, theta: f64,
    zspec: Option<static_column::GasSpec>, grav_mult: f64, fric_mult: f64, options: u8,
) -> PyResult<(f64, bool)> {
    march::bb_fbhp_gas(
        thp, api, gsg, tid, rough, length, tht, bht, wsg,
        qg_mmscfd, cgr, qw_bwpd, oil_vis, injection, pr, theta, zspec, grav_mult, fric_mult, options,
    )
    .map_err(PyRuntimeError::new_err)
}

/// BB oil VLP segment loop.
#[pyfunction]
#[pyo3(signature = (thp, api, gsg, tid, rough, length, tht, bht, wsg, qt_stbpd, gor, wc, pb, rsb, sgsp, rsb_scale, injection, theta, vis_frac, rsb_frac, grav_mult=1.0, fric_mult=1.0, options=0))]
pub fn bb_fbhp_oil_rust(
    thp: f64, api: f64, gsg: f64, tid: f64, rough: f64,
    length: f64, tht: f64, bht: f64, wsg: f64,
    qt_stbpd: f64, gor: f64, wc: f64, pb: f64, rsb: f64, sgsp: f64,
    rsb_scale: f64, injection: bool, theta: f64,
    vis_frac: f64, rsb_frac: f64, grav_mult: f64, fric_mult: f64, options: u8,
) -> PyResult<(f64, bool)> {
    march::bb_fbhp_oil(
        thp, api, gsg, tid, rough, length, tht, bht, wsg,
        qt_stbpd, gor, wc, pb, rsb, sgsp, rsb_scale, injection, theta,
        vis_frac, rsb_frac, grav_mult, fric_mult, options,
    )
    .map_err(PyRuntimeError::new_err)
}

/// Gas VLP march with per-step records: (bhp, [(md, p, holdup, regime,
/// dp_gravity, dp_friction, dp_acceleration), ...]).
#[pyfunction]
#[pyo3(signature = (method, thp, api, gsg, tid, rough, length, tht, bht, wsg, qg_mmscfd, cgr, qw_bwpd, oil_vis, injection, pr, theta, zspec=None, grav_mult=1.0, fric_mult=1.0, options=0))]
pub fn vlp_profile_gas_rust(
    method: &str, thp: f64, api: f64, gsg: f64, tid: f64, rough: f64,
    length: f64, tht: f64, bht: f64, wsg: f64,
    qg_mmscfd: f64, cgr: f64, qw_bwpd: f64, oil_vis: f64,
    injection: bool, pr: f64, theta: f64,
    zspec: Option<static_column::GasSpec>, grav_mult: f64, fric_mult: f64, options: u8,
) -> PyResult<(f64, Vec<march::StepRec>, bool)> {
    march::vlp_profile_gas(
        method, thp, api, gsg, tid, rough, length, tht, bht, wsg,
        qg_mmscfd, cgr, qw_bwpd, oil_vis, injection, pr, theta, zspec, grav_mult, fric_mult, options,
    )
    .map_err(PyRuntimeError::new_err)
}

/// Oil VLP march with per-step records (as vlp_profile_gas_rust).
#[pyfunction]
#[pyo3(signature = (method, thp, api, gsg, tid, rough, length, tht, bht, wsg, qt_stbpd, gor, wc, pb, rsb, sgsp, rsb_scale, injection, theta, vis_frac, rsb_frac, grav_mult=1.0, fric_mult=1.0, options=0))]
pub fn vlp_profile_oil_rust(
    method: &str, thp: f64, api: f64, gsg: f64, tid: f64, rough: f64,
    length: f64, tht: f64, bht: f64, wsg: f64,
    qt_stbpd: f64, gor: f64, wc: f64, pb: f64, rsb: f64, sgsp: f64,
    rsb_scale: f64, injection: bool, theta: f64,
    vis_frac: f64, rsb_frac: f64, grav_mult: f64, fric_mult: f64, options: u8,
) -> PyResult<(f64, Vec<march::StepRec>, bool)> {
    march::vlp_profile_oil(
        method, thp, api, gsg, tid, rough, length, tht, bht, wsg,
        qt_stbpd, gor, wc, pb, rsb, sgsp, rsb_scale, injection, theta,
        vis_frac, rsb_frac, grav_mult, fric_mult, options,
    )
    .map_err(PyRuntimeError::new_err)
}
