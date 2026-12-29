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

Enum classes for method selection and class_dic registry.

Enums
-----
z_method      Z-factor calculation method (DAK, HY, BNS)
c_method      Critical property method (PMC, SUT, BNS)
pb_method     Bubble point method (STAN, VALMC, VELAR)
rs_method     Solution GOR method (VELAR, STAN, VALMC)
bo_method     Oil FVF method (MCAIN, STAN)
uo_method     Oil viscosity method (BR)
uus_method    Undersaturated oil viscosity method (STAN, PF)
deno_method   Oil density method (SWMH)
co_method     Oil compressibility method (EXPLT)
kr_family     Relative permeability model family (COR, LET, JER)
kr_table      Relative permeability table type (SWOF, SGOF, SGWFN)
vlp_method    VLP multiphase flow correlation (HB, WG, GRAY, BB)
ift_method    Gas-oil interfacial tension method (DENS, AM)
hb_charts     Hagedorn-Brown holdup chart fits (CURVES, POLY)
ch4_method    Methane solubility in brine_props (SW, DUAN)
hyd_method    Hydrate formation correlation (MOTIEE, TOWLER)
inhibitor     Thermodynamic hydrate inhibitor (MEOH, MEG, DEG, TEG, ETOH)

Variables
---------
class_dic     Dict mapping method parameter names to their Enum classes
"""

__all__ = [
    'z_method', 'c_method', 'pb_method', 'rs_method', 'bo_method',
    'uo_method', 'deno_method', 'co_method', 'kr_family', 'kr_table',
    'vlp_method', 'hyd_method', 'inhibitor', 'class_dic',
    'uus_method', 'ift_method', 'hb_charts', 'ch4_method',
]

from enum import Enum

class z_method(Enum):  # Gas Z-Factor calculation model
    DAK = 0
    HY = 1
    BNS = 3
    BUR = 3  # Legacy alias for BNS

class c_method(Enum):  # Gas critical properties calculation method
    PMC = 0
    SUT = 1
    BNS = 3
    BUR = 3  # Legacy alias for BNS

class pb_method(Enum):  # Bubble point calculation method
    STAN = 0
    VALMC = 1
    VELAR = 2

class rs_method(Enum):  # Oil solution gas calculation method
    VELAR = 0
    STAN = 1
    VALMC = 2

class bo_method(Enum):  # Oil FVF calculation method
    MCAIN = 0
    STAN = 1

class uo_method(Enum):  # Oil viscosity calculation method
    BR = 0

class uus_method(Enum):  # Oil viscosity above the bubble point
    STAN = 0    # Standing (1981)
    PF = 1      # Petrosky & Farshad (1995), Standing above 3.546 cP; default before 3.10.5

class deno_method(Enum):  # Oil Density calculation method
    SWMH = 0

class co_method(Enum):  # Oil compressibility calculation method
    EXPLT = 0

class kr_family(Enum):  # Relative permeability family type
    COR = 0
    LET = 1
    JER = 2

class kr_table(Enum):  # Relative permeability table type
    SWOF = 0
    SGOF = 1
    SGWFN = 2

class vlp_method(Enum):  # VLP multiphase flow correlation
    HB = 0      # Hagedorn-Brown
    WG = 1      # Woldesemayat-Ghajar
    GRAY = 2    # Gray
    BB = 3      # Beggs & Brill

class ift_method(Enum):  # Gas-oil interfacial tension
    DENS = 0    # Dead-oil tension scaled by the phase density difference
    AM = 1      # Abdul-Majeed & Abu Al-Soof (2000), function of Rs; default before 3.10.5

class hb_charts(Enum):  # Fits to the Hagedorn-Brown (1965) holdup charts
    CURVES = 0  # Sums of sigmoids fitted to the 1965 charts
    POLY = 1    # Quartic polynomials of 3.10.3 and earlier

class ch4_method(Enum):  # Methane solubility in brine_props
    SW = 0      # Soreide-Whitson flash, as the SoreideWhitson default
    DUAN = 1    # Duan & Mao form in McCain, Spivey & Lenn (Eqs 4.15-4.18); default before

class hyd_method(Enum):  # Hydrate formation correlation
    MOTIEE = 0  # Motiee (1991)
    TOWLER = 1  # Towler & Mokhatab (2005)

class inhibitor(Enum):  # Thermodynamic hydrate inhibitor
    MEOH = 0    # Methanol
    MEG = 1     # Monoethylene Glycol
    DEG = 2     # Diethylene Glycol
    TEG = 3     # Triethylene Glycol
    ETOH = 4    # Ethanol

class_dic = {
    "zmethod": z_method,
    "cmethod": c_method,
    "pbmethod": pb_method,
    "rsmethod": rs_method,
    "bomethod": bo_method,
    "uomethod": uo_method,
    "denomethod": deno_method,
    "comethod": co_method,
    "krfamily": kr_family,
    "krtable": kr_table,
    "vlpmethod": vlp_method,
    "hydmethod": hyd_method,
    "uusmethod": uus_method,
    "iftmethod": ift_method,
    "hbcharts": hb_charts,
    "ch4method": ch4_method,
    "inhibitor": inhibitor,
}

