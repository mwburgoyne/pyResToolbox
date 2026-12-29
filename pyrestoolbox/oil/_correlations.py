"""Core oil PVT correlations: Pb, Rs, Bo, viscosity."""

import warnings
import numpy as np

from pyrestoolbox.constants import (
    psc, BAR_TO_PSI, PSI_TO_BAR, degc_to_degf,
    SM3_PER_SM3_TO_SCF_PER_STB, SCF_PER_STB_TO_SM3_PER_SM3,
)
from pyrestoolbox.classes import pb_method, rs_method, bo_method, deno_method
from pyrestoolbox.validate import validate_methods
from pyrestoolbox.shared_fns import validate_pe_inputs

from ._constants import (
    _STAN_T_COEFF, _STAN_API_COEFF, _STAN_DENOM, _STAN_SG_EXP, _STAN_OFFSET,
    _VEL_X_C0, _VEL_X_T_EXP, _VEL_X_API_C, _VEL_X_API_EXP,
    _VEL_PB_MULT, _VEL_RS_EXP, _VEL_SG_EXP, _VEL_PB_OFFSET, _VEL_PB_POW,
    _VEL_RS_A, _VEL_RS_B, _VEL_RS_C,
    _VALMC_C, _VALMC_LNPB_A0, _VALMC_LNPB_A1, _VALMC_LNPB_A2,
    _BR_Z0, _BR_Z_API, _BR_T_EXP, _BR_A_MULT, _BR_A_EXP, _BR_A_OFFSET,
    _BR_B_MULT, _BR_B_EXP, _BR_B_OFFSET,
    _PF_POLY, _PF_P_COEFF, _PF_UOB_MAX,
    _STAN_UO_K, _STAN_UO_A, _STAN_UO_AEXP, _STAN_UO_B, _STAN_UO_BEXP,
    _BO_STAN_A, _BO_STAN_B, _BO_STAN_C, _BO_STAN_EXP,
    _BO_MC_WDEN, _BO_MC_RS_COEFF,
)
from ._utils import check_sgs, check_sg_o, get_real_part, oil_api
from ._density import oil_deno, _cofb_mccain


def velarde_a_coeffs(api, degf, sg_sp, pb):
    """Velarde, Blasingame & McCain (1997) Eq 3 coefficients a0, a1, a2.

    Isolated because a0 also serves as the correlation's range test - see
    check_velarde_range.
    """
    return [
        x[0] * sg_sp ** x[1] * api ** x[2] * degf ** x[3] * (pb - psc) ** x[4]
        for x in (_VEL_RS_A, _VEL_RS_B, _VEL_RS_C)
    ]


def check_velarde_range(api, degf, sg_sp, pb, context="oil_rs"):
    """Raise if the Velarde Rs correlation cannot represent this fluid.

    Rsr = a0*pr**a1 + (1-a0)*pr**a2 is a weighted pair of power laws that is
    only a blend while 0 <= a0 <= 1. a0 grows with Pb, separator gas gravity
    and API (exponents 1.056, 1.673 and 0.930), and once it passes 1 the second
    term turns negative and, being the lower power, dominates as pr falls - so
    Rs goes negative over the lower part of the pressure range and only recovers
    near Pb, where Rsr is pinned to 1 by construction. A 72,900-case sweep over
    sg_sp 0.55-1.10, API 10-58, 70-330 degF and Pb 100-8000 psia found the
    condition exact: every a0 > 1 case is non-physical and no a0 <= 1 case is.

    There is no valid continuation to return - clamping Rsr at zero fabricates a
    dead oil over most of the range - so this raises, matching oil_rs_bub's
    treatment of a Pb beyond the Valko-McCain inversion.
    """
    a0 = velarde_a_coeffs(api, degf, sg_sp, pb)[0]
    if a0 > 1:
        raise ValueError(
            f"{context}: the Velarde, Blasingame & McCain Rs correlation is out of "
            f"range for api={api:.1f}, degf={degf:.1f}, sg_sp={sg_sp:.3f}, "
            f"pb={pb:.1f} psia (leading coefficient a0={a0:.3f} exceeds 1), and "
            "would return negative Rs below Pb. This corner is rich separator gas "
            "with light oil at high Pb. Use rsmethod='STAN' instead - Valko-McCain "
            "has its own Pb ceiling that covers most of the same corner."
        )


def oil_pbub(
    api: float,
    degf: float,
    rsb: float,
    sg_g: float = 0,
    sg_sp: float = 0,
    pbmethod: pb_method = pb_method.VALMC,
    metric: bool = False,
) -> float:
    """ Returns bubble point pressure (psia | barsa) calculated with different correlations

        api: Stock tank oil density (deg API)
        degf: Reservoir Temperature (deg F | deg C)
        rsb: Oil solution gas volume at Pbub (scf/stb | sm3/sm3)
        sg_sp: Separator Gas specific Gravity (relative to air) <-- Required for Valko McCain & Velarde
        sg_g: Weighted average specific gravity of surface gas (relative to air). <-- Required for Standing
        pbmethod: A string or pb_method Enum class that specifies one of following calculation choices;
                   STAN: Standing Correlation (1947)
                   VALMC: Valko-McCain Correlation (2003) - https://www.sciencedirect.com/science/article/abs/pii/S0920410502003194
                   VELAR: Velarde, Blasingame & McCain (1997)
        metric: If True, input/output in Eclipse METRIC units (barsa, degC, sm3/sm3). Defaults to False (FIELD)
    """
    if metric:
        degf = degc_to_degf(degf)
        rsb = rsb * SM3_PER_SM3_TO_SCF_PER_STB

    validate_pe_inputs(degf=degf)

    sg_g, sg_sp = check_sgs(sg_g=sg_g, sg_sp=sg_sp)

    pbmethod = validate_methods(["pbmethod"], [pbmethod])

    if pbmethod.name == "STAN":
        if rsb * api * sg_g * degf == 0:
            raise ValueError(
                "Need valid values for rs, api, sg_g and degf for Standing Pb calculation"
            )
    else:
        if rsb * api * sg_sp * degf == 0:
            raise ValueError(
                "Need valid values for rsb, api, sg_sp and degf for Velarde or Valko McCain Pb calculation"
            )

    # Correlation validity range warnings (non-blocking)
    if pbmethod.name == "STAN":
        if api < 16.5 or api > 63.8:
            warnings.warn(f"Standing Pb: API={api:.1f} outside calibration range [16.5, 63.8]", stacklevel=2)
        if degf < 100 or degf > 258:
            warnings.warn(f"Standing Pb: T={degf:.1f}\u00b0F outside calibration range [100, 258]", stacklevel=2)
    elif pbmethod.name == "VALMC":
        if api < 6 or api > 56.8:
            warnings.warn(f"Valko-McCain Pb: API={api:.1f} outside calibration range [6, 56.8]", stacklevel=2)
        if degf < 78 or degf > 330:
            warnings.warn(f"Valko-McCain Pb: T={degf:.1f}\u00b0F outside calibration range [78, 330]", stacklevel=2)

    def pbub_standing(
        api, degf, sg_g, rsb, sg_sp
    ) -> float:  # 1.63 in 'Oil & Gas Properties & Correlations' - http://dx.doi.org/10.1016/B978-0-12-803437-8.00001-4
        a = _STAN_T_COEFF * degf - _STAN_API_COEFF * api
        # Standing (1947) gives Pb in psia (Whitson & Brule Eq 3.78; Ahmed Eq 1.63).
        # Before 3.8.0 psc was added on the suspicion of psig. The -1.4 offset
        # makes the form negative for tiny Rsb; a dead oil's Pb is atmospheric.
        return max(
            _STAN_DENOM * ((rsb / sg_g) ** _STAN_SG_EXP * 10 ** a - _STAN_OFFSET), psc
        )

    def pbub_valko_mccain(api, degf, sg_g, rsb, sg_sp) -> float:
        extrap = False
        rsb2 = rsb
        if rsb <= 1: # Extrapolate to 14.696 psia at zero GOR
            extrap = True
            rsb = 1
        var = [np.log(rsb), api, sg_sp, degf]
        Zn = [sum([_VALMC_C[i][n] * var[n] ** i for i in range(4)]) for n in range(4)] # Eq 2-1
        Z = sum(Zn)
        lnpb = _VALMC_LNPB_A0 + _VALMC_LNPB_A1 * Z + _VALMC_LNPB_A2 * Z ** 2
        pb = np.exp(lnpb)

        if extrap:
            slope = (pb - 14.696)/(1 - 0)
            intercept = pb - 1*slope
            pb = slope * rsb2 + intercept

        return pb

    def pbub_velarde(api, degf, sg_g, rsb, sg_sp) -> float:
        x = _VEL_X_C0 * degf ** _VEL_X_T_EXP - _VEL_X_API_C * api ** _VEL_X_API_EXP

        rsb_lim = (_VEL_PB_OFFSET / (sg_sp ** _VEL_SG_EXP * 10 ** x))**(1/_VEL_RS_EXP) # If Rsb < than this value, then the term inside the pbp brackets of pbp goes negative and causes imaginary numbers when raised to a power
        if rsb < rsb_lim+1e-6:
            rsb = rsb_lim+1e-6

        pbp = (
            _VEL_PB_MULT
            * (rsb ** _VEL_RS_EXP * sg_sp ** _VEL_SG_EXP * 10 ** x - _VEL_PB_OFFSET)
            ** _VEL_PB_POW # psig
        )
        return pbp+psc # psia

    fn_dic = {
        "STAN": pbub_standing,
        "VALMC": pbub_valko_mccain,
        "VELAR": pbub_velarde,
    }

    result = fn_dic[pbmethod.name](
        api=api, degf=degf, sg_g=sg_g, rsb=rsb, sg_sp=sg_sp
    )
    if metric:
        return result * PSI_TO_BAR  # psia -> barsa
    return result

def oil_rs_bub(
    api: float,
    degf: float,
    pb: float,
    sg_g: float = 0,
    sg_sp: float = 0,
    rsmethod: rs_method = rs_method.VELAR,
    metric: bool = False,
) -> float:
    """ Returns Solution GOR (scf/stb | sm3/sm3) at bubble point pressure.
        Uses the inverse of the Bubble point pressure correlations, with the same method families
        Note: The VALMC Pb correlation has a representable maximum Pb for any given fluid
              properties. Requesting a pb above that maximum raises a ValueError.

        api: Stock tank oil density (deg API)
        degf: Reservoir Temperature (deg F | deg C)
        pb: Bubble point Pressure (psia | barsa)
        sg_sp: Separator Gas specific Gravity (relative to air) <-- Required for Valko McCain & Velarde
        sg_g: Weighted average specific gravity of surface gas (relative to air). <-- Required for Standing
        rsmethod: A string or pb_method Enum class that specifies one of following calculation choices. Note that VASBG is not available as it requires Pb as an input;
                   VELAR: Velarde, Blasingame & McCain (1997) - Default
                   STAN: Standing Correlation (1947), using form from https://www.sciencedirect.com/science/article/pii/B9780128034378000014
                   VALMC: Valko-McCain Correlation (2003) - https://www.sciencedirect.com/science/article/abs/pii/S0920410502003194
        metric: If True, input/output in Eclipse METRIC units (barsa, degC, sm3/sm3). Defaults to False (FIELD)
    """
    if metric:
        degf = degc_to_degf(degf)
        pb = pb * BAR_TO_PSI

    validate_pe_inputs(degf=degf, p=pb)

    sg_g, sg_sp = check_sgs(sg_g=sg_g, sg_sp=sg_sp)

    pbmethod = 'VALMC' # Pbub calculations only needed with 'VALMC' rsmethod
    pbmethod, rsmethod = validate_methods(
        ["pbmethod", "rsmethod"], [pbmethod, rsmethod]
    )


    def rsbub_standing(api, degf, pb, sg_g, sg_sp) -> float:
        a = _STAN_T_COEFF * degf - _STAN_API_COEFF * api  # Eq 1.64
        return sg_g * ((pb / _STAN_DENOM + _STAN_OFFSET) / 10 ** a) ** (
            1 / _STAN_SG_EXP
        )  # Eq 1.72, pb in psia

    def rsbub_valko_mccain(api, degf, pb, sg_g, sg_sp) -> float:
        # Analytic inversion of the Valko-McCain (2003) Pb correlation.
        # Step 1: solve the quadratic ln(pb) = A0 + A1*Z + A2*Z^2 for Z, taking
        # the '+' root since ln(Pb) increases monotonically with Z over the
        # physical range. Step 2: subtract the api, sg_sp and degf contributions
        # to leave a target for the z1(ln(rsb)) cubic. Step 3: solve that cubic
        # in closed form and select the real root on the physical ascending branch.
        c_rs = [_VALMC_C[i][0] for i in range(4)]  # z1 cubic coefficients, ascending powers
        other_vars = [api, sg_sp, degf]
        z_other = sum(
            _VALMC_C[i][n + 1] * other_vars[n] ** i
            for n in range(3) for i in range(4)
        )

        # Mirror the low-Rs linear extrapolation in pbub_valko_mccain (rsb <= 1)
        # Both gravities, or oil_pbub would infer sg_g and lower sg_sp to it a second time
        pb_at_rsb1 = oil_pbub(degf=degf, api=api, sg_g=sg_g, sg_sp=sg_sp, rsb=1, pbmethod=pbmethod)
        if pb <= pb_at_rsb1:
            return (pb - psc) / (pb_at_rsb1 - psc)

        disc = _VALMC_LNPB_A1 ** 2 - 4 * _VALMC_LNPB_A2 * (_VALMC_LNPB_A0 - np.log(pb))
        Z = (-_VALMC_LNPB_A1 + np.sqrt(disc)) / (2 * _VALMC_LNPB_A2)
        z1_target = Z - z_other

        # Upper stationary point of the z1 cubic: top of the physical ascending
        # branch (~ln(rsb) = 9.03, i.e. rsb ~8300 scf/stb). z1 decreases beyond it,
        # so larger Pb targets are not representable by the correlation.
        stat_disc = (2 * c_rs[2]) ** 2 - 4 * (3 * c_rs[3]) * c_rs[1]
        x_peak = (-2 * c_rs[2] - np.sqrt(stat_disc)) / (6 * c_rs[3])

        roots = np.roots([c_rs[3], c_rs[2], c_rs[1], c_rs[0] - z1_target])
        branch = [
            r.real for r in roots
            if abs(r.imag) < 1e-9 and -1e-9 <= r.real <= x_peak + 1e-9
        ]
        if not branch:
            z_max = sum(c * x_peak ** i for i, c in enumerate(c_rs)) + z_other
            pb_max = np.exp(
                _VALMC_LNPB_A0 + _VALMC_LNPB_A1 * z_max + _VALMC_LNPB_A2 * z_max ** 2
            )
            raise ValueError(
                f"oil_rs_bub: requested pb={pb:.1f} psia exceeds the maximum Pb "
                f"(~{pb_max:.0f} psia) representable by the Valko-McCain correlation "
                f"for api={api}, sg_sp={sg_sp}, degf={degf}. "
                "Use rsmethod='STAN' or revise the fluid properties. Velarde is "
                "usually no help here - it goes out of range over much of the same "
                "high-Pb, rich-separator-gas corner."
            )
        rsb = float(np.exp(min(branch)))

        # Round-trip sanity check against the forward correlation
        pb_check = oil_pbub(degf=degf, api=api, sg_g=sg_g, sg_sp=sg_sp, rsb=rsb, pbmethod=pbmethod)
        if abs(pb_check - pb) > 1e-6 * pb:
            raise ValueError(
                f"oil_rs_bub: Valko-McCain inversion failed round-trip check for "
                f"pb={pb:.1f} psia (recovered {pb_check:.1f} psia)"
            )
        return rsb

    def rsbub_velarde(api, degf, pb, sg_g, sg_sp) -> float:
        x = _VEL_X_C0 * degf ** _VEL_X_T_EXP - (_VEL_X_API_C * api ** _VEL_X_API_EXP) # Eq 14

        # Note that the Velarde approach predicts increasing Pbub with rs falling below 1 scf/stb, so below this we will linearly extrapolate to zero instead
        p_1scfstb = _VEL_PB_MULT*(sg_sp**_VEL_SG_EXP * 10**x - _VEL_PB_OFFSET)**_VEL_PB_POW # Eq 13
        psig = pb - psc

        if psig >= p_1scfstb:
            rsb = (-10**(-x)* sg_sp**(-_VEL_SG_EXP) *(-(psig/_VEL_PB_MULT)**(1/_VEL_PB_POW) - _VEL_PB_OFFSET))**(1/_VEL_RS_EXP) # Rearranged Eq 13
        else:
            slope = (1-0)/(p_1scfstb - 0)
            intercept = 1 - slope * p_1scfstb
            rsb = slope * psig + intercept
        return rsb

    fn_dic = {
        "STAN": rsbub_standing,
        "VALMC": rsbub_valko_mccain,
        "VELAR": rsbub_velarde,
    }

    rsbub = fn_dic[rsmethod.name](
        api=api, degf=degf, pb=pb, sg_g=sg_g, sg_sp=sg_sp
    )
    if np.isnan(rsbub):
        warnings.warn("oil_rs_bub: correlation returned NaN, returning 0", RuntimeWarning)
        return 0
    if metric:
        return rsbub * SCF_PER_STB_TO_SM3_PER_SM3  # scf/stb -> sm3/sm3
    return rsbub

def _rsb_at_pb(api, degf, pb, sg_sp, sg_g, pbmethod):
    """Rsb of the fluid whose bubble point is pb, under pbmethod.

    A fluid has one Pb-Rsb relation, owned by pbmethod in both directions:
    oil_pbub maps Rsb to Pb with it, and this is its inverse. rsmethod only
    shapes Rs(p) below Pb. Before 3.8.0 the pb-only paths inverted with
    rsmethod (Velarde by default) while Rsb-only paths used pbmethod (VALMC),
    so Pb -> Rsb -> Pb did not round-trip (-4.7% at 35 API, 200 degF).
    Pass pbmethod='VELAR' for the former pb-only behaviour.
    """
    return get_real_part(oil_rs_bub(
        api=api, degf=degf, pb=pb, sg_sp=sg_sp, sg_g=sg_g,
        rsmethod=getattr(pbmethod, 'name', pbmethod),
    ))


def oil_rs(
    api: float,
    degf: float,
    sg_sp: float,
    p: float,
    pb: float = 0,
    rsb: float = 0,
    rsmethod: rs_method = rs_method.VELAR,
    pbmethod: pb_method = pb_method.VALMC,
    metric: bool = False,
) -> float:
    """ Returns solution gas oil ratio (scf/stb | sm3/sm3) calculated from different correlations. Either pb, rsb or both need to be specified.
        If one is missing, the other will be calculated from correlation.

        api: Stock tank oil density (deg API)
        degf: Reservoir Temperature (deg F | deg C)
        sg_sp: SG of separator gas
        p: Pressure of oil (psia | barsa)
        pb: Original bubble point pressure of oil (psia | barsa)
        rsb: Oil solution gas volume at bubblepoint pressure (scf/stb | sm3/sm3) <-- Required for Velarde, Blasingame & McCain
        rsmethod: A string or pb_method Enum class that specifies one of following calculation choices;
                   VELAR: Velarde, Blasingame & McCain (1997) - Default
                   STAN: Standing Correlation (1947), using form from https://www.sciencedirect.com/science/article/pii/B9780128034378000014
                   VALMC: Valko-McCain Correlation (2003)
        pbmethod: A string or pb_method Enum class that specifies one of following calculation choices;
                   STAN: Standing Correlation (1947)
                   VALMC: Valko-McCain Correlation (2003) - https://www.sciencedirect.com/science/article/abs/pii/S0920410502003194
                   VELAR: Velarde, Blasingame & McCain (1997) - Default
        metric: If True, input/output in Eclipse METRIC units (barsa, degC, sm3/sm3). Defaults to False (FIELD)

        Raises ValueError with rsmethod='VELAR' when the fluid is outside the
        Velarde range (rich separator gas with light oil at high Pb), where the
        correlation returns negative Rs below Pb. See check_velarde_range.
    """
    if metric:
        degf = degc_to_degf(degf)
        p = p * BAR_TO_PSI
        if pb > 0:
            pb = pb * BAR_TO_PSI
        if rsb > 0:
            rsb = rsb * SM3_PER_SM3_TO_SCF_PER_STB

    validate_pe_inputs(p=p, degf=degf)
    if pb > 0:
        validate_pe_inputs(p=pb)

    pbmethod, rsmethod = validate_methods(
        ["pbmethod", "rsmethod"], [pbmethod, rsmethod]
    )

    sg_g, sg_sp = check_sgs(sg_g=0, sg_sp=sg_sp)

    if pb <= 0:  # Calculate Pb
        pb = oil_pbub(
            api=api, degf=degf, rsb=rsb, sg_sp=sg_sp, pbmethod=pbmethod
        )
    if rsb <= 0:  # Calculate rsb
        rsb = _rsb_at_pb(api, degf, pb, sg_sp, 0, pbmethod)

    if p >= pb:
        if metric:
            return rsb * SCF_PER_STB_TO_SM3_PER_SM3
        return rsb

    def Rs_velarde(
        api, degf, sg_g, sg_sp, p, pb, rsb
    ):  # Velarde, Blasingame & McCain (1997)
        # Equations 3.8a - 3.8f
        # Estimates Rs of depleting oil from separator oil observations
        pb = max(psc, pb)
        p = max(psc, p)

        if sg_sp * api * rsb == 0:
            raise ValueError(
                "Missing one of the required inputs: sg_sp, api, rsb, for the Velarde, Blasingame & McCain Rs calculation"
            )
        # Degenerate: pb at (or below) atmospheric means no dissolved gas can evolve.
        # Skip the correlation; the 0/0 in pr would otherwise return NaN silently.
        if pb - psc <= 0:
            return 0.0
        check_velarde_range(api, degf, sg_sp, pb)
        a = velarde_a_coeffs(api, degf, sg_sp, pb)
        pr = (p - psc) / (pb - psc)
        rsr = a[0] * pr ** a[1] + (1 - a[0]) * pr ** a[2] # Eq 3 from Velarde & Blasingame
        rs = rsb * rsr
        return get_real_part(rs)

    def rs_standing(api, degf, sg_g, sg_sp, p, pb, rsb):
        a = _STAN_T_COEFF * degf - _STAN_API_COEFF * api  # Eq 1.64

        def rs_stan_raw(press):
            return sg_g * ((press / _STAN_DENOM + _STAN_OFFSET) / 10 ** a) ** (
                1 / _STAN_SG_EXP
            )  # Eq 1.72, press in psia

        # Scale so that Rs(pb) == rsb, mirroring the VALMC rs_scaler approach.
        # Without this, user-supplied rsb/pb pairs produce an Rs discontinuity at Pb.
        rs_scaler = rsb / rs_stan_raw(pb)
        return rs_scaler * rs_stan_raw(p)

    def rs_valko_mccain(api, degf, sg_g, sg_sp, p, pb, rsb):
        rsb_valko = oil_rs_bub(api, degf, pb, sg_g, sg_sp, rsmethod = 'VALMC') # Rsb from Valko-McCain approach
        rs_scaler = rsb / rsb_valko # Scalar to adjust calculated Valko McCain Rs back to be in line with the supplied Rsb
        return rs_scaler * oil_rs_bub(api, degf, p, sg_g, sg_sp, rsmethod = 'VALMC')


    fn_dic = {
        "VELAR": Rs_velarde,
        "STAN": rs_standing,
        "VALMC": rs_valko_mccain,
    }

    result = fn_dic[rsmethod.name](
        api=api, degf=degf, sg_g=sg_g, sg_sp=sg_sp, p=p, pb=pb, rsb=rsb
    )
    if metric:
        return result * SCF_PER_STB_TO_SM3_PER_SM3  # scf/stb -> sm3/sm3
    return result


def oil_bo(
    p: float,
    pb: float,
    degf: float,
    rs: float,
    rsb: float,
    sg_o: float,
    sg_g: float = 0,
    sg_sp: float = 0,
    bomethod: bo_method = bo_method.MCAIN,
    denomethod: deno_method = deno_method.SWMH,
    metric: bool = False,
) -> float:
    """ Returns oil formation volume factor (rb/stb | rm3/sm3) calculated with different correlations

        p: Pressure (psia | barsa)
        pb: Bubble point pressure (psia | barsa). Required; above Pb, Bo follows the undersaturated compressibility
        degf: Reservoir Temperature (deg F | deg C)
        rs: Oil solution gas volume (scf/stb | sm3/sm3)
        rsb: Oil solution gas volume (scf/stb | sm3/sm3) at Pb
        sg_g: Weighted average specific gravity of surface gas (relative to air). If not known, it will be estimated from sg_sp
        sg_sp: Separator gas specific gravity (relative to air).
        sg_o: Stock tank oil specific gravity (SG relative to water).
        bomethod: A string or deno_method Enum class that specifies one of following calculation choices;
                   STAN: Standing Correlation for saturated Bo, with McCain cofb undersaturated correction above Pb
                   MCAIN: McCain approach, calculating from densities
        denomethod: A string or deno_method Enum class that specifies one of following calculation choices;
                   SWMH: Standing, Witte, McCain-Hill (1995) - Default
        metric: If True, input/output in Eclipse METRIC units (barsa, degC, sm3/sm3). Defaults to False (FIELD)
    """
    if metric:
        p = p * BAR_TO_PSI
        pb = pb * BAR_TO_PSI
        degf = degc_to_degf(degf)
        rs = rs * SM3_PER_SM3_TO_SCF_PER_STB
        rsb = rsb * SM3_PER_SM3_TO_SCF_PER_STB

    validate_pe_inputs(p=p, degf=degf)
    check_sg_o(sg_o)

    sg_g, sg_sp = check_sgs(sg_g=sg_g, sg_sp=sg_sp)
    denomethod, bomethod = validate_methods(
        ["denomethod", "bomethod"], [denomethod, bomethod]
    )

    def Bo_standing(p, pb, degf, rs, rsb, sg_sp, sg_g, sg_o):
        if p > pb:
            # Saturated Bo at Pb (Rs = rsb), then McCain Eq 3.20 undersaturated
            # correction using the cofb compressibility evaluated at p
            Bob = (
                _BO_STAN_A
                + _BO_STAN_B * (rsb * (sg_g / sg_o) ** 0.5 + _BO_STAN_C * degf) ** _BO_STAN_EXP
            )
            cofb_p = _cofb_mccain(oil_api(sg_o), sg_sp, pb, p, rsb, degf)
            return Bob * np.exp(-cofb_p * (p - pb))
        Bob = (
            _BO_STAN_A
            + _BO_STAN_B * (rs * (sg_g / sg_o) ** 0.5 + _BO_STAN_C * degf) ** _BO_STAN_EXP
        )
        return Bob

    def Bo_mccain(p, pb, degf, rs, rsb, sg_sp, sg_g, sg_o):
        rhor = oil_deno(
            p=p,
            degf=degf,
            rs=rs,
            rsb=rsb,
            sg_g=sg_g,
            sg_sp=sg_sp,
            pb=pb,
            sg_o=sg_o,
            denomethod=denomethod,
        )
        return (sg_o * _BO_MC_WDEN + _BO_MC_RS_COEFF * rs * sg_g) / rhor  # Eq 3.21

    fn_dic = {"STAN": Bo_standing, "MCAIN": Bo_mccain}

    return fn_dic[bomethod.name](p, pb, degf, rs, rsb, sg_sp, sg_g, sg_o)


def undersat_visc_slope(uob, pf=False):
    """Rise of oil viscosity with pressure above Pb (cP/psi) at bubble-point viscosity uob (cP).

    Standing (1981), or with pf Petrosky-Farshad (1995) up to the 3.546 cP limit of its data
    and Standing above it.
    """
    if pf and uob <= _PF_UOB_MAX:
        x = np.log10(uob)
        return _PF_P_COEFF * 10 ** (_PF_POLY[0] + _PF_POLY[1] * x + _PF_POLY[2] * x ** 2
                                    + _PF_POLY[3] * x ** 3)
    return _STAN_UO_K * (_STAN_UO_A * uob ** _STAN_UO_AEXP + _STAN_UO_B * uob ** _STAN_UO_BEXP)


def oil_viso(p: float, api: float, degf: float, pb: float, rs: float, metric: bool = False,
             uusmethod: str = 'STAN') -> float:
    """ Returns Oil Viscosity (cP) with Beggs-Robinson (1975) correlation at saturated pressures
        and Standing (1981) at undersaturated pressures, or Petrosky-Farshad (1995) with uusmethod='PF'

        p: Pressure (psia | barsa)
        api: Stock tank oil density (deg API)
        degf: Reservoir Temperature (deg F | deg C)
        pb: Bubble point Pressure (psia | barsa)
        rs: Solution GOR (scf/stb | sm3/sm3)
        metric: If True, input in Eclipse METRIC units (barsa, degC, sm3/sm3). Defaults to False (FIELD)
        uusmethod: Viscosity above Pb. 'STAN': Standing (1981), default. 'PF': Petrosky & Farshad (1995)
            to a bubble-point viscosity of 3.546 cP and Standing above it, the default before 3.10.5
    """
    uusmethod = validate_methods(["uusmethod"], [uusmethod])
    if metric:
        p = p * BAR_TO_PSI
        degf = degc_to_degf(degf)
        pb = pb * BAR_TO_PSI
        rs = rs * SM3_PER_SM3_TO_SCF_PER_STB

    validate_pe_inputs(p=p, degf=degf)

    # Correlation validity range warnings (non-blocking)
    if api < 16 or api > 58:
        warnings.warn(f"Beggs-Robinson viscosity: API={api:.1f} outside calibration range [16, 58]", stacklevel=2)
    if degf < 70 or degf > 295:
        warnings.warn(f"Beggs-Robinson viscosity: T={degf:.1f}\u00b0F outside calibration range [70, 295]", stacklevel=2)

    def uo_br(p, api, degf, pb, rs):
        Z = _BR_Z0 + _BR_Z_API * api
        y = 10 ** Z
        X = y * degf ** _BR_T_EXP
        A = _BR_A_MULT * (rs + _BR_A_OFFSET) ** _BR_A_EXP
        B = _BR_B_MULT * (rs + _BR_B_OFFSET) ** _BR_B_EXP

        uod = max(10 ** X - 1, 1e-6)  # Guard against negative/zero dead-oil viscosity
        uor = A * uod ** B  # Eq 3.23c
        return max(uor, 0.01)  # Floor at 0.01 cP

    def uo_undersat(p, api, degf, pb, rs):
        uob = uo_br(pb, api, degf, pb, rs)
        if uob <= 0:
            uob = 0.01  # Safety floor
        uor = uob + (p - pb) * undersat_visc_slope(uob, uusmethod.name == 'PF')
        return max(uor, 0.01)  # Floor at 0.01 cP

    if p <= pb:
        return uo_br(p, api, degf, pb, rs)
    else:
        return uo_undersat(p, api, degf, pb, rs)
