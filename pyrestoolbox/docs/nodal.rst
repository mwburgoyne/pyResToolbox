====================
Nodal Analysis & VLP
====================

Vertical Lift Performance (VLP) calculations, Inflow Performance Relationships (IPR), and nodal operating point analysis for gas and oil wells. The typical workflow is: define a wellbore geometry using ``Completion`` (with optional ``WellSegment`` objects for deviated wells), define reservoir properties using ``Reservoir``, then find the operating point where VLP and IPR curves intersect using ``operating_point()``. Individual VLP and IPR curves can also be generated independently.


Getting Started
===============

A minimal example finding the operating point for a gas well:

.. code-block:: python

    >>> from pyrestoolbox import nodal
    >>> c = nodal.Completion(tid=2.441, length=10000, tht=100, bht=200)
    >>> r = nodal.Reservoir(pr=3000, degf=200, k=10, h=50, re=1500, rw=0.35, S=2, D=0.001)
    >>> result = nodal.operating_point(thp=500, completion=c, reservoir=r, vlpmethod='HB', well_type='gas', gsg=0.65)
    >>> round(result['rate'], 1)
    10575.8
    >>> round(result['bhp'], 1)
    1585.4


Function List
=============

.. list-table:: Nodal Functions
   :widths: 15 40
   :header-rows: 1

   * - Task
     - Function
   * - Wellbore Segment
     - `pyrestoolbox.nodal.WellSegment`_
   * - Wellbore Completion
     - `pyrestoolbox.nodal.Completion`_
   * - Reservoir Description
     - `pyrestoolbox.nodal.Reservoir`_
   * - Flowing BHP
     - `pyrestoolbox.nodal.fbhp`_
   * - Tubing Head Pressure (inverse)
     - `pyrestoolbox.nodal.fthp`_
   * - VLP Outflow Curve
     - `pyrestoolbox.nodal.outflow_curve`_
   * - IPR Inflow Curve
     - `pyrestoolbox.nodal.ipr_curve`_
   * - Nodal Operating Point
     - `pyrestoolbox.nodal.operating_point`_
   * - Calibrate VLP to Well Tests
     - `pyrestoolbox.nodal.vlp_calibrate`_
   * - Liquid-Loading Critical Gas Rate
     - `pyrestoolbox.nodal.critical_gas_rate`_
   * - Erosional Velocity (API RP 14E)
     - `pyrestoolbox.nodal.erosional_velocity`_
   * - Wellhead Choke (Gilbert family)
     - `pyrestoolbox.nodal.choke_flow`_
   * - Wellhead Choke (Sachdeva, critical and subcritical)
     - `pyrestoolbox.nodal.choke_flow_sachdeva`_
   * - Wellhead Choke (Perkins, oil, water and gas, critical and subcritical)
     - `pyrestoolbox.nodal.choke_flow_perkins`_


pyrestoolbox.nodal.WellSegment
==============================

.. code-block:: python

    WellSegment(md, id, deviation=0, roughness=None, metric=False)

Single wellbore segment with uniform geometry and deviation. Used to build multi-segment completions for deviated and horizontal wells.

.. list-table:: Inputs
   :widths: 10 15 40
   :header-rows: 1

   * - Parameter
     - Type
     - Description
   * - md
     - float
     - Measured depth of this segment (ft, or m if metric=True)
   * - id
     - float
     - Internal diameter (inches, or mm if metric=True)
   * - deviation
     - float
     - Deviation from vertical (degrees). 0 = vertical, 90 = horizontal. Defaults to 0
   * - roughness
     - float
     - Pipe roughness (inches, or mm if metric=True). Defaults to 0.0006 in / 0.01524 mm
   * - metric
     - bool
     - If True, interpret inputs in Eclipse METRIC units. Defaults to False

.. list-table:: Properties
   :widths: 15 40
   :header-rows: 1

   * - Property
     - Description
   * - ``tvd``
     - True vertical depth contribution of this segment (ft). Equals ``md * cos(deviation)``
   * - ``theta``
     - Angle from horizontal (radians) for multiphase correlations. Equals ``pi/2 - radians(deviation)``

Examples:

.. code-block:: python

    >>> from pyrestoolbox import nodal
    >>> seg = nodal.WellSegment(md=10000, id=2.441, deviation=0)
    >>> round(seg.tvd, 1)
    10000.0
    >>> seg = nodal.WellSegment(md=10000, id=2.441, deviation=45)
    >>> round(seg.tvd, 1)
    7071.1


pyrestoolbox.nodal.Completion
=============================

.. code-block:: python

    Completion(tid, length, tht, bht, rough=None, cid=0, crough=None, mpd=0, metric=False)
    Completion(segments=[...], tht=..., bht=..., metric=False)

Wellbore completion description for VLP calculations. Can be constructed in two ways:

**Legacy mode** (positional arguments): Defines a simple vertical wellbore with optional casing section below the tubing shoe (when ``mpd > length`` and ``cid > 0``).

**Segment mode** (``segments`` keyword): Accepts a list of ``WellSegment`` objects for arbitrary multi-segment wellbore definitions with deviation support. Temperature is interpolated linearly over true vertical depth (the geothermal gradient acts on TVD, so a deviated segment spans a smaller temperature interval than a vertical one of the same MD). In segment mode, ``metric`` only converts ``tht`` and ``bht``; segment dimensions are handled by each ``WellSegment``'s own ``metric`` flag.

.. list-table:: Legacy Mode Inputs
   :widths: 10 15 40
   :header-rows: 1

   * - Parameter
     - Type
     - Description
   * - tid
     - float
     - Tubing ID (inches, or mm if metric=True)
   * - length
     - float
     - Tubing length from wellhead to tubing shoe (ft, or m if metric=True)
   * - tht
     - float
     - Tubing head (wellhead) temperature (deg F, or deg C if metric=True)
   * - bht
     - float
     - Bottom hole temperature (deg F, or deg C if metric=True)
   * - rough
     - float
     - Tubing roughness (inches, or mm if metric=True). Defaults to 0.0006 in / 0.01524 mm
   * - cid
     - float
     - Casing ID below tubing shoe (inches, or mm if metric=True). Defaults to 0 (no casing section)
   * - crough
     - float
     - Casing roughness (inches, or mm if metric=True). Defaults to 0.0006 in / 0.01524 mm
   * - mpd
     - float
     - Mid-perforation depth (ft, or m if metric=True). Defaults to length (no casing section)
   * - metric
     - bool
     - If True, interpret inputs in Eclipse METRIC units. Defaults to False

.. list-table:: Segment Mode Inputs
   :widths: 10 15 40
   :header-rows: 1

   * - Parameter
     - Type
     - Description
   * - segments
     - list
     - List of WellSegment objects defining the wellbore from surface to bottom
   * - tht
     - float
     - Tubing head (wellhead) temperature (deg F, or deg C if metric=True)
   * - bht
     - float
     - Bottom hole temperature (deg F, or deg C if metric=True)
   * - metric
     - bool
     - If True, convert tht/bht from deg C. Defaults to False

.. list-table:: Properties
   :widths: 15 40
   :header-rows: 1

   * - Property
     - Description
   * - ``segments``
     - List of WellSegment objects defining the wellbore
   * - ``total_md``
     - Total measured depth across all segments (ft)
   * - ``total_tvd``
     - Total true vertical depth across all segments (ft)
   * - ``has_casing_section``
     - True if cid > 0 and mpd > length (legacy mode)
   * - ``casing_length``
     - Length of casing section (ft). Returns 0 if no casing section
   * - ``tubing_end_temperature``
     - Temperature at tubing shoe (deg F). Interpolated linearly between tht and bht

Examples:

.. code-block:: python

    >>> from pyrestoolbox import nodal
    >>> c = nodal.Completion(tid=2.441, length=10000, tht=100, bht=200)
    >>> c.has_casing_section
    False

Two-section completion with casing below tubing shoe:

.. code-block:: python

    >>> c2 = nodal.Completion(tid=2.441, length=9000, tht=100, bht=200, cid=6.184, mpd=10000)
    >>> c2.has_casing_section
    True
    >>> c2.casing_length
    1000

Multi-segment deviated well using WellSegment:

.. code-block:: python

    >>> segs = [nodal.WellSegment(md=5000, id=2.441, deviation=0), nodal.WellSegment(md=3000, id=2.441, deviation=45), nodal.WellSegment(md=2000, id=2.441, deviation=60)]
    >>> c3 = nodal.Completion(segments=segs, tht=100, bht=250)
    >>> c3.total_md
    10000
    >>> round(c3.total_tvd, 1)
    8121.3


Completion.geometry_at_md
-------------------------

.. code-block:: python

    completion.geometry_at_md(md)

Returns wellbore geometry at a given measured depth as a dictionary with keys ``'md'``, ``'tvd'``, ``'id'``, ``'deviation'``, and ``'roughness'``. All values are returned in the same unit system used to construct the Completion (oilfield or metric). Raises ``ValueError`` if ``md`` is outside the range ``[0, total_md]``.

.. list-table:: Inputs
   :widths: 10 15 40
   :header-rows: 1

   * - Parameter
     - Type
     - Description
   * - md
     - float
     - Measured depth from surface (ft, or m if metric=True)

.. list-table:: Returns (dict)
   :widths: 10 40
   :header-rows: 1

   * - Key
     - Description
   * - ``md``
     - Queried measured depth (ft | m)
   * - ``tvd``
     - True vertical depth at this MD (ft | m)
   * - ``id``
     - Internal diameter at this MD (inches | mm)
   * - ``deviation``
     - Deviation from vertical at this MD (degrees)
   * - ``roughness``
     - Pipe roughness at this MD (inches | mm)

Examples:

Query geometry within a multi-segment deviated well:

.. code-block:: python

    >>> segs = [nodal.WellSegment(md=5000, id=2.441, deviation=0), nodal.WellSegment(md=3000, id=2.441, deviation=45), nodal.WellSegment(md=2000, id=4.0, deviation=60)]
    >>> c = nodal.Completion(segments=segs, tht=100, bht=250)
    >>> g = c.geometry_at_md(6500)
    >>> round(g['tvd'], 1)
    6060.7
    >>> g['id']
    2.441
    >>> g['deviation']
    45

Query geometry in a legacy completion with casing section:

.. code-block:: python

    >>> c2 = nodal.Completion(tid=2.441, length=9000, tht=100, bht=200, cid=6.184, mpd=10000)
    >>> g2 = c2.geometry_at_md(9500)
    >>> g2['id']
    6.184
    >>> g2['tvd']
    9500.0


Completion.profile
------------------

.. code-block:: python

    completion.profile()

Returns a pandas DataFrame showing the wellbore profile at all segment boundaries. Crossover points (where ID or deviation changes) appear as two rows at the same MD/TVD with different properties, showing the transition from one segment to the next. Units match the Completion construction unit system.

.. list-table:: Output Columns
   :widths: 10 40
   :header-rows: 1

   * - Column
     - Description
   * - ``MD``
     - Measured depth (ft | m)
   * - ``TVD``
     - True vertical depth (ft | m)
   * - ``Deviation``
     - Deviation from vertical (degrees)
   * - ``ID``
     - Internal diameter (inches | mm)
   * - ``Roughness``
     - Pipe roughness (inches | mm)

Examples:

Profile of a multi-segment deviated well:

.. code-block:: python

    >>> segs = [nodal.WellSegment(md=5000, id=2.441, deviation=0), nodal.WellSegment(md=3000, id=2.441, deviation=45), nodal.WellSegment(md=2000, id=4.0, deviation=60)]
    >>> c = nodal.Completion(segments=segs, tht=100, bht=250)
    >>> df = c.profile()
    >>> len(df)
    6
    >>> list(df.columns)
    ['MD', 'TVD', 'Deviation', 'ID', 'Roughness']

Profile of a legacy completion with casing section:

.. code-block:: python

    >>> c2 = nodal.Completion(tid=2.441, length=9000, tht=100, bht=200, cid=6.184, mpd=10000)
    >>> df2 = c2.profile()
    >>> len(df2)
    4
    >>> df2['ID'].iloc[1]
    2.441
    >>> df2['ID'].iloc[2]
    6.184


pyrestoolbox.nodal.Reservoir
============================

.. code-block:: python

    Reservoir(pr, degf, k, h, re, rw, S=0, D=0, metric=False)

Reservoir description for IPR calculations.

.. list-table:: Inputs
   :widths: 10 15 40
   :header-rows: 1

   * - Parameter
     - Type
     - Description
   * - pr
     - float
     - Reservoir pressure (psia, or barsa if metric=True)
   * - degf
     - float
     - Reservoir temperature (deg F, or deg C if metric=True)
   * - k
     - float
     - Permeability (mD)
   * - h
     - float
     - Net pay thickness (ft, or m if metric=True)
   * - re
     - float
     - Drainage radius (ft, or m if metric=True)
   * - rw
     - float
     - Wellbore radius (ft, or m if metric=True)
   * - S
     - float
     - Skin factor. Defaults to 0
   * - D
     - float
     - Non-Darcy coefficient (day/mscf for gas, or day/sm3 if metric=True). Defaults to 0
   * - metric
     - bool
     - If True, interpret inputs in Eclipse METRIC units. Defaults to False

Examples:

.. code-block:: python

    >>> r = nodal.Reservoir(pr=3000, degf=200, k=10, h=50, re=1500, rw=0.35, S=2, D=0.001)
    >>> r.pr
    3000


pyrestoolbox.nodal.fbhp
=======================

.. code-block:: python

    fbhp(thp, completion, vlpmethod='WG', well_type='gas', gas_pvt=None, oil_pvt=None, qg_mmscfd=None, cgr=0, qw_bwpd=0, oil_vis=1.0, api=45, pr=0, qt_stbpd=0, gor=0, wc=0, wsg=1.07, injection=False, gsg=0.65, pb=0, rsb=0, sgsp=0.65, metric=False, return_profile=False, qg_mscfd=0, gravity_mult=1.0, friction_mult=1.0, iftmethod='DENS', hbcharts='CURVES', uusmethod=None) -> float | dict

Returns flowing bottom hole pressure (psia, or barsa if metric=True) using the specified VLP correlation. Supports both gas and oil wells. The Completion object can define vertical wells (legacy mode) or multi-segment deviated wells using WellSegment objects. The ``sin(theta)`` multiplier on hydrostatic gradient enables proper deviated and horizontal well support.

.. list-table:: Inputs
   :widths: 10 15 40
   :header-rows: 1

   * - Parameter
     - Type
     - Description
   * - thp
     - float
     - Tubing head pressure (psia, or barsa if metric=True)
   * - completion
     - Completion
     - Completion object describing the wellbore
   * - vlpmethod
     - string or vlp_method
     - VLP method. `Calculation Methods and Class Objects`_
   * - well_type
     - string
     - 'gas' or 'oil'
   * - gas_pvt
     - GasPVT
     - Gas PVT object. If provided, the gas-well VLP march evaluates Z and gas viscosity with its methods and composition (as ``gas_pvt.z()`` and ``gas_pvt.viscosity()``: DAK with PMC by default, or HY or BNS as configured, impurities and H2/He included), and IPR calculations use the same. Without it the march uses Hall-Yarborough Z on Sutton pseudo-criticals of ``gsg`` with Lee-Gonzalez-Eakin viscosity
   * - oil_pvt
     - OilPVT
     - Oil PVT object. If provided for oil wells, extracts api, sgsp, pb, rsb
   * - qg_mscfd
     - float
     - Gas rate (Mscf/d, or sm3/d if metric=True). Gas wells only. Gas rates are Mscf/d throughout the library from 3.8.0
   * - qg_mmscfd
     - float
     - Deprecated alias for the gas rate in MMscf/d (sm3/d if metric=True); converted to ``qg_mscfd`` with a ``DeprecationWarning``. Do not pass both
   * - cgr
     - float
     - Condensate-gas ratio (STB/MMscf, or sm3/sm3 if metric=True). Gas wells only
   * - qw_bwpd
     - float
     - Water rate (STB/d, or sm3/d if metric=True). Gas wells only
   * - oil_vis
     - float
     - Oil/condensate viscosity (cP). Defaults to 1.0. Gas wells only
   * - api
     - float
     - Condensate or oil API gravity. Defaults to 45
   * - pr
     - float
     - Reservoir pressure for condensate dropout model (psia, or barsa if metric=True). 0 disables. Gas wells only
   * - qt_stbpd
     - float
     - Total liquid rate (STB/d, or sm3/d if metric=True). Oil wells only
   * - gor
     - float
     - Producing gas-oil ratio, all gas of the stream (scf/STB, or sm3/sm3 if metric=True). Below rsb the oil holds only this much. Oil wells only
   * - wc
     - float
     - Water cut (fraction 0-1). Oil wells only
   * - wsg
     - float
     - Water specific gravity. Defaults to 1.07. Also sets the water-phase viscosity: converted to NaCl salinity with McCain's gamma_w = 1 + 0.695e-6 x ppm (clamped to 0-260,000 ppm; wsg <= 1 is fresh water), then the gas-free brine viscosity ``brine_props`` reports (IAPWS-2008 water, Jones-Dole salt ratio, Kestin pressure factor) at each segment's pressure and temperature
   * - injection
     - bool
     - True for injection wells. Defaults to False
   * - gsg
     - float
     - Gas specific gravity relative to air. Defaults to 0.65
   * - pb
     - float
     - Bubble point pressure (psia, or barsa if metric=True). Required for oil wells
   * - rsb
     - float
     - Solution GOR at Pb (scf/STB, or sm3/sm3 if metric=True). Required for oil wells
   * - sgsp
     - float
     - Separator gas specific gravity. Defaults to 0.65
   * - metric
     - bool
     - If True, interpret inputs and return output in Eclipse METRIC units. Defaults to False
   * - return_profile
     - bool
     - If True, return a dict with the pressure traverse and its decomposition instead of the scalar BHP (see `Pressure traverse output`_). Defaults to False
   * - gravity_mult
     - float
     - Multiplier on the elevation gradient of every march step, applied before the acceleration factor. Defaults to 1.0. For matching measured pressures; the zero-rate static column is not scaled
   * - friction_mult
     - float
     - Multiplier on the friction gradient of every march step, applied before the acceleration factor. Defaults to 1.0
   * - iftmethod
     - string or ift_method
     - Gas-oil interfacial tension: 'DENS' (default), from the density difference of the phases, or 'AM', Abdul-Majeed and Abu Al-Soof (2000), the default before 3.10.5. See `correlation_fits.rst <https://github.com/mwburgoyne/pyResToolbox/blob/main/pyrestoolbox/docs/correlation_fits.rst>`_
   * - hbcharts
     - string or hb_charts
     - Fits to the Hagedorn-Brown holdup charts, used by 'HB' only: 'CURVES' (default) or 'POLY', the polynomials of 3.10.3 and earlier. Same reference
   * - uusmethod
     - string or uus_method
     - Oil viscosity above the bubble point: 'STAN', Standing (1981), or 'PF', Petrosky and Farshad (1995), the default before 3.10.5. Same reference. Default None: that of ``oil_pvt`` when given, else 'STAN'

.. list-table:: Returns
   :widths: 10 15 40
   :header-rows: 1

   * - Name
     - Type
     - Description
   * -
     - float
     - Flowing bottom hole pressure (psia, or barsa if metric=True). A dict when ``return_profile=True``

Examples:

Gas well:

.. code-block:: python

    >>> from pyrestoolbox import nodal
    >>> c = nodal.Completion(tid=2.441, length=10000, tht=100, bht=200)
    >>> nodal.fbhp(thp=500, completion=c, vlpmethod='HB', well_type='gas', qg_mscfd=5000, gsg=0.65, cgr=10, qw_bwpd=10, api=45, oil_vis=1.0)
    965.3414462159694

Oil well:

.. code-block:: python

    >>> c = nodal.Completion(tid=2.441, length=8000, tht=100, bht=180)
    >>> nodal.fbhp(thp=200, completion=c, vlpmethod='HB', well_type='oil', qt_stbpd=2000, gor=800, wc=0.3, gsg=0.65, pb=2500, rsb=500, sgsp=0.65, api=35)
    1971.2200036957206

Oil well using OilPVT object:

.. code-block:: python

    >>> from pyrestoolbox import oil
    >>> opvt = oil.OilPVT(api=35, sg_sp=0.65, pb=2500, rsb=500)
    >>> nodal.fbhp(thp=200, completion=c, vlpmethod='HB', well_type='oil', oil_pvt=opvt, qt_stbpd=2000, gor=800, wc=0.3, gsg=0.65)
    1972.2422954725614

Deviated well using WellSegment:

.. code-block:: python

    >>> segs = [nodal.WellSegment(md=5000, id=2.441, deviation=0), nodal.WellSegment(md=5000, id=2.441, deviation=45)]
    >>> c_dev = nodal.Completion(segments=segs, tht=100, bht=200)
    >>> nodal.fbhp(thp=500, completion=c_dev, vlpmethod='HB', well_type='gas', qg_mscfd=5000, gsg=0.65, cgr=10, qw_bwpd=10, api=45, oil_vis=1.0)
    916.1351290364438

.. note::

   Not all VLP methods are equally suitable for deviated wells. For wells with deviation > 30 degrees, prefer **BB** or **WG** which have explicit inclination modelling. See `VLP Method Suitability for Deviated and Horizontal Wells`_ for detailed guidance.

Pressure traverse output
------------------------

Pass ``return_profile=True`` to ``fbhp`` to get the wellbore pressure profile at each segment boundary (in addition to the bottom-hole pressure):

.. code-block:: python

    >>> segs = [nodal.WellSegment(md=5000, id=2.441, deviation=0),
    ...         nodal.WellSegment(md=5000, id=2.441, deviation=45)]
    >>> c = nodal.Completion(segments=segs, tht=100, bht=200)
    >>> profile = nodal.fbhp(thp=500, completion=c, vlpmethod='HB', well_type='gas',
    ...                      qg_mscfd=5000, gsg=0.65, cgr=10, qw_bwpd=10, api=45,
    ...                      oil_vis=1.0, return_profile=True)
    >>> profile['md']         # cumulative MD at each segment boundary
    array([    0.,  5000., 10000.])
    >>> profile['tvd']        # cumulative TVD (respects deviation)
    array([   0.        , 5000.        , 8535.53390593])
    >>> profile['p']          # pressure at each boundary (psia; barsa if metric)
    # array([500., ..., bhp_final])
    >>> profile['bhp']        # scalar BHP, same as return_profile=False

The profile also carries one entry per march step. Steps are error-controlled (Bogacki-Shampine 3(2), relative tolerance 1e-5 on pressure, the larger of two error estimates, 0.1 to 500 ft), so they are short where the gradient changes fast, such as just below a low wellhead pressure, and long elsewhere: ``step_md``, ``step_tvd`` and ``step_p`` at the bottom of the step, ``holdup`` (the liquid holdup the method used), ``regime`` (Beggs-Brill flow pattern, or ``'bubble'`` / ``'hagedorn-brown'`` for HB; empty for WG and Gray), and the step's pressure change split into ``dp_gravity``, ``dp_friction`` and ``dp_acceleration`` (psi, or bar if metric=True). The three parts sum to the step's change, so their totals give the elevation, friction and acceleration shares of BHP - THP. Every method applies acceleration as 1/(1 - Ek), with Ek = rho v_m v_sg / (g_c p): rho is the holdup (slip) density for HB, BB and WG, and the no-slip density for Gray. For HB this is the differential form of the kinetic term in Hagedorn and Brown (1965) Eq. 1; WG has no published acceleration term and uses the same form. Ek >= 1 is critical (sonic) flow: an injector raises ``RuntimeError`` (the rate exceeds what the tubing passes at that THP), and a producer warns that THP is below the critical exit pressure and returns an approximate BHP, because 1 - Ek is floored at 0.1 where the flow is near or past sonic. ``fthp``, ``outflow_curve`` and ``operating_point`` report it once for their answer, not for trial points. Friction is negative for injection. A zero-rate static column is reported as a single elevation step.

.. code-block:: python

    >>> c = nodal.Completion(tid=2.441, length=8000, tht=100, bht=180)
    >>> p = nodal.fbhp(thp=200, completion=c, vlpmethod='BB', well_type='oil', qt_stbpd=2000,
    ...                gor=800, wc=0.3, pb=2500, rsb=500, api=35, return_profile=True)
    >>> round(p['bhp'], 1)
    2174.6
    >>> round(p['dp_gravity'].sum(), 1), round(p['dp_friction'].sum(), 1), round(p['dp_acceleration'].sum(), 2)
    (1666.1, 306.7, 1.77)
    >>> sorted(set(p['regime']))
    ['distributed', 'intermittent']
    >>> round(nodal.fbhp(thp=200, completion=c, vlpmethod='BB', well_type='oil', qt_stbpd=2000,
    ...                  gor=800, wc=0.3, pb=2500, rsb=500, api=35, friction_mult=1.2), 1)
    2259.9

``gravity_mult`` and ``friction_mult`` scale the elevation and friction gradients of every step; they are the handles for matching a VLP to measured pressures. They are also accepted by ``fthp``, ``outflow_curve`` and ``operating_point``.


pyrestoolbox.nodal.fthp
=======================

.. code-block:: python

    fthp(bhp, completion, vlpmethod='WG', well_type='gas', ..., thp_min=None, thp_max=None, tol=1e-3, gravity_mult=1.0, friction_mult=1.0, iftmethod='DENS', hbcharts='CURVES', uusmethod=None) -> float

Inverse of ``fbhp``. Solves for the tubing head pressure that produces the target flowing bottom-hole pressure, for the given flow parameters and VLP correlation. Internally wraps ``bisect_solve`` around ``fbhp`` between ``thp_min`` and ``thp_max``. ``thp_min=None`` resolves to 14.7 psia (1.01325 barsa if metric=True); ``thp_max=None`` resolves to 20,000 psia (1378.95 barsa if metric=True). ``tol`` is the absolute THP tolerance in psia (barsa if metric=True).

All flow / well / unit kwargs accepted by ``fbhp`` (``qg_mscfd``, ``qt_stbpd``, ``gor``, ``wc``, ``api``, ``pb``, ``rsb``, ``metric`` ...) are accepted here identically. ``metric=True`` switches every pressure, rate and ratio input and the return to Eclipse METRIC units, exactly as in ``fbhp``.

.. code-block:: python

    >>> c = nodal.Completion(tid=2.441, length=8000, tht=100, bht=180)
    >>> thp_target = 800.0
    >>> bhp = nodal.fbhp(thp=thp_target, completion=c, vlpmethod='HB', well_type='gas',
    ...                  qg_mscfd=3000, gsg=0.65, cgr=0, qw_bwpd=0, api=45, oil_vis=1.0)
    >>> thp_recovered = nodal.fthp(bhp=bhp, completion=c, vlpmethod='HB', well_type='gas',
    ...                             qg_mscfd=3000, gsg=0.65, cgr=0, qw_bwpd=0, api=45, oil_vis=1.0)
    >>> abs(thp_recovered - thp_target) < 1.0
    True

Useful for: wellhead choke sizing (target BHP above the reservoir is known, need surface pressure), back-calculating THP from downhole gauge data, or matching shut-in surface pressures against a downhole model.


pyrestoolbox.nodal.outflow_curve
================================

.. code-block:: python

    outflow_curve(thp, completion, vlpmethod='WG', well_type='gas', gas_pvt=None, oil_pvt=None, rates=None, n_points=20, max_rate=None, cgr=0, qw_bwpd=0, oil_vis=1.0, api=45, pr=0, gor=0, wc=0, wsg=1.07, injection=False, gsg=0.65, pb=0, rsb=0, sgsp=0.65, metric=False, n_rates=None, gravity_mult=1.0, friction_mult=1.0, iftmethod='DENS', hbcharts='CURVES', uusmethod=None) -> dict

Returns VLP outflow curve as a dictionary with keys ``'rate'`` (also aliased as ``'rates'``) and ``'bhp'``. ``n_rates`` is a deprecated alias for ``n_points`` (takes precedence if both are given). Evaluates ``fbhp()`` at each rate point, at the one water cut ``wc`` you give (outflow only; ``ipr_curve``'s ``water_ipr`` does not enter). Rates are Mscf/d for gas wells (sm3/d if metric=True), STB/d for oil wells (sm3/d if metric=True). BHP is in psia (barsa if metric=True).

.. list-table:: Inputs
   :widths: 10 15 40
   :header-rows: 1

   * - Parameter
     - Type
     - Description
   * - thp
     - float
     - Tubing head pressure (psia, or barsa if metric=True)
   * - completion
     - Completion
     - Completion object
   * - vlpmethod
     - string or vlp_method
     - VLP method. `Calculation Methods and Class Objects`_
   * - well_type
     - string
     - 'gas' or 'oil'
   * - rates
     - list
     - Explicit list of rates to evaluate (same units as output rates). If None, auto-generated
   * - n_points
     - int
     - Number of rate points if rates is None. Defaults to 20. ``n_rates`` is kept as a deprecated alias for backward compatibility.
   * - max_rate
     - float
     - Maximum rate for auto-generation. Defaults to 50,000 Mscf/d (gas) or 10,000 STB/d (oil)
   * - metric
     - bool
     - If True, interpret inputs and return output in Eclipse METRIC units. Defaults to False
   * - (other)
     -
     - Same parameters as ``fbhp()``
   * - iftmethod
     - string or ift_method
     - Gas-oil interfacial tension: 'DENS' (default), from the density difference of the phases, or 'AM', Abdul-Majeed and Abu Al-Soof (2000), the default before 3.10.5. See `correlation_fits.rst <https://github.com/mwburgoyne/pyResToolbox/blob/main/pyrestoolbox/docs/correlation_fits.rst>`_
   * - hbcharts
     - string or hb_charts
     - Fits to the Hagedorn-Brown holdup charts, used by 'HB' only: 'CURVES' (default) or 'POLY', the polynomials of 3.10.3 and earlier. Same reference
   * - uusmethod
     - string or uus_method
     - Oil viscosity above the bubble point: 'STAN', Standing (1981), or 'PF', Petrosky and Farshad (1995), the default before 3.10.5. Same reference. Default None: that of ``oil_pvt`` when given, else 'STAN'

.. list-table:: Returns (dict)
   :widths: 10 15 40
   :header-rows: 1

   * - Key
     - Type
     - Description
   * - 'rate' (alias 'rates')
     - list
     - Rate values (Mscf/d for gas, STB/d for oil; sm3/d if metric). Gas was MMscf/d before 3.8.0
   * - 'bhp'
     - list
     - Flowing BHP at each rate (psia, or barsa if metric=True)

Examples:

.. code-block:: python

    >>> c = nodal.Completion(tid=2.441, length=10000, tht=100, bht=200)
    >>> result = nodal.outflow_curve(thp=500, completion=c, vlpmethod='HB', well_type='gas', rates=[2000, 5000, 10000, 15000, 20000], gsg=0.65)
    >>> result['rates']
    [2000, 5000, 10000, 15000, 20000]
    >>> [round(b, 1) for b in result['bhp']]
    [681.7, 935.6, 1514.3, 2142.2, 2784.1]


pyrestoolbox.nodal.ipr_curve
============================

.. code-block:: python

    ipr_curve(reservoir, well_type='gas', gas_pvt=None, oil_pvt=None, n_points=20, min_pwf=None, wc=0, wsg=1.07, bo=1.2, uo=1.0, gsg=0.65, metric=False, water_ipr='wiggins') -> dict

Returns IPR (Inflow Performance Relationship) curve as a dictionary with keys ``'pwf'`` and ``'rate'``. Pressures are in psia (barsa if metric=True), rates in Mscf/d for gas (sm3/d if metric=True) or STB/d for oil (sm3/d if metric=True).

For gas wells, uses pseudopressure deliverability via ``gas.gas_rate_radial()``. Returns rates in Mscf/d.

For oil wells with OilPVT: oil uses Darcy above Pb and Vogel (1968) below Pb. Without OilPVT: simple Darcy. Returns total liquid rates in STB/d, the quantity ``fbhp`` takes as ``qt_stbpd``, with the water cut at each point in ``'wc'``.

Water inflow: its productivity is ``wc/(1 - wc)`` times the oil's, so ``wc`` is the water cut at small drawdown. Above Pb water is linear and the water cut stays at ``wc``. Below Pb the default ``water_ipr='wiggins'`` gives water the Wiggins (1994) three-phase water IPR, q_w/q_w,max = 1 - 0.72 (pwf/Pb) - 0.28 (pwf/Pb)^2 (SPE Res Eng 9(3), 181-182, doi:10.2118/25458-PA), joined to the linear part with continuous slope (q_w,max = J_w Pb/1.28, as Vogel's 1.8 for oil). Free gas below Pb cuts oil mobility more than water's, so the water cut rises with drawdown. Wiggins' curves are regressions on simulated boundary-dominated, three-phase radial flow (average absolute error 6.2% for water); they do not describe coning or water drive. ``water_ipr='fixed'`` holds the water cut at ``wc`` at every pwf, which was the only behaviour before 3.10.5.

.. note::

   Gas rates are Mscf/d everywhere from 3.8.0: ``ipr_curve()``, ``outflow_curve()``, ``operating_point()`` (its ``rate``, ``vlp`` and ``ipr``) and ``fbhp``/``fthp`` (``qg_mscfd``) share one unit, so IPR and VLP curves plot on the same axis directly. Before 3.8.0 the VLP side used MMscf/d; ``qg_mmscfd`` remains as a deprecated alias.

.. list-table:: Inputs
   :widths: 10 15 40
   :header-rows: 1

   * - Parameter
     - Type
     - Description
   * - reservoir
     - Reservoir
     - Reservoir object
   * - well_type
     - string
     - 'gas', 'oil', or 'water'
   * - gas_pvt
     - GasPVT
     - Gas PVT object. Used for gas well composition (sg, co2, h2s, n2, h2, he)
   * - oil_pvt
     - OilPVT
     - Oil PVT object. Used for oil well Pb, Rs, Bo, viscosity
   * - n_points
     - int
     - Number of pressure points. Defaults to 20
   * - min_pwf
     - float
     - Minimum flowing BHP (psia, or barsa if metric=True). Defaults to 14.7 psia / 1.01325 barsa
   * - wc
     - float
     - Water cut (fraction 0-1) at small drawdown. For oil wells
   * - wsg
     - float
     - Water specific gravity. Defaults to 1.07
   * - bo
     - float
     - Oil FVF (rb/STB). Used if oil_pvt not provided. Defaults to 1.2
   * - uo
     - float
     - Oil viscosity (cP). Used if oil_pvt not provided. Defaults to 1.0
   * - gsg
     - float
     - Gas specific gravity. Used if gas_pvt not provided. Defaults to 0.65
   * - metric
     - bool
     - If True, interpret inputs and return output in Eclipse METRIC units. Defaults to False
   * - water_ipr
     - string
     - Oil wells with OilPVT: water inflow below Pb. 'wiggins' (default, water cut rises with drawdown) or 'fixed' (water cut ``wc`` at every pwf). Same above Pb and without OilPVT

.. list-table:: Returns (dict)
   :widths: 10 15 40
   :header-rows: 1

   * - Key
     - Type
     - Description
   * - 'pwf'
     - list
     - Flowing BHP values (psia, or barsa if metric=True)
   * - 'rate'
     - list
     - Rate values (Mscf/d for gas, STB/d total liquid for oil; sm3/d if metric)
   * - 'wc'
     - list
     - Oil wells only: the water cut at each pwf

Examples:

.. code-block:: python

    >>> r = nodal.Reservoir(pr=3000, degf=200, k=10, h=50, re=1500, rw=0.35, S=2, D=0.001)
    >>> ipr = nodal.ipr_curve(r, well_type='gas', gsg=0.65, n_points=5)
    >>> [round(p, 1) for p in ipr['pwf']]
    [14.7, 761.0, 1507.4, 2253.7, 3000.0]
    >>> [round(q, 1) for q in ipr['rate']]
    [13458.9, 12814.7, 10863.4, 7292.7, 0.0]


pyrestoolbox.nodal.operating_point
==================================

.. code-block:: python

    operating_point(thp, completion, reservoir, vlpmethod='WG', well_type='gas', gas_pvt=None, oil_pvt=None, cgr=0, qw_bwpd=0, oil_vis=1.0, api=45, gor=0, wc=0, wsg=1.07, injection=False, gsg=0.65, pb=0, rsb=0, sgsp=0.65, bo=1.2, uo=1.0, n_points=25, metric=False, gravity_mult=1.0, friction_mult=1.0, water_ipr='wiggins', iftmethod='DENS', hbcharts='CURVES', uusmethod=None) -> dict

Finds the operating point where VLP outflow curve intersects the IPR inflow curve via bisection.

.. list-table:: Inputs
   :widths: 10 15 40
   :header-rows: 1

   * - Parameter
     - Type
     - Description
   * - thp
     - float
     - Tubing head pressure (psia, or barsa if metric=True)
   * - completion
     - Completion
     - Completion object
   * - reservoir
     - Reservoir
     - Reservoir object
   * - vlpmethod
     - string or vlp_method
     - VLP method. `Calculation Methods and Class Objects`_
   * - well_type
     - string
     - 'gas' or 'oil'
   * - injection
     - bool
     - True for an injector: the flow is reversed in the reservoir as well as in the tubing, see `Injectors`_ below. Defaults to False
   * - n_points
     - int
     - Number of points for VLP and IPR curves. Defaults to 25
   * - metric
     - bool
     - If True, all inputs and outputs use Eclipse METRIC units. Defaults to False
   * - water_ipr
     - string
     - Oil wells: water inflow model, as ``ipr_curve()``. With 'wiggins' (default) the VLP at each trial point uses the inflow's water cut there, so the operating point is self-consistent and the returned 'vlp' curve follows the inflow's water cut rate by rate. Use 'fixed' for the classic overlay of fixed-water-cut VLP and IPR curves, as in a water-cut sensitivity
   * - (other)
     -
     - Same parameters as ``fbhp()`` and ``ipr_curve()``
   * - iftmethod
     - string or ift_method
     - Gas-oil interfacial tension: 'DENS' (default), from the density difference of the phases, or 'AM', Abdul-Majeed and Abu Al-Soof (2000), the default before 3.10.5. See `correlation_fits.rst <https://github.com/mwburgoyne/pyResToolbox/blob/main/pyrestoolbox/docs/correlation_fits.rst>`_
   * - hbcharts
     - string or hb_charts
     - Fits to the Hagedorn-Brown holdup charts, used by 'HB' only: 'CURVES' (default) or 'POLY', the polynomials of 3.10.3 and earlier. Same reference
   * - uusmethod
     - string or uus_method
     - Oil viscosity above the bubble point: 'STAN', Standing (1981), or 'PF', Petrosky and Farshad (1995), the default before 3.10.5. Same reference. Default None: that of ``oil_pvt`` when given, else 'STAN'

.. list-table:: Returns (dict)
   :widths: 10 15 40
   :header-rows: 1

   * - Key
     - Type
     - Description
   * - 'rate'
     - float
     - Operating rate (Mscf/d for gas, STB/d for oil; sm3/d if metric). Gas was MMscf/d before 3.8.0
   * - 'bhp'
     - float
     - Operating flowing BHP (psia, or barsa if metric=True)
   * - 'vlp'
     - dict
     - VLP curve: {'rates': [...], 'bhp': [...]}. For oil wells each point is at the inflow's water cut at that rate
   * - 'ipr'
     - dict
     - IPR curve: {'pwf': [...], 'rate': [...]}
   * - 'converged'
     - bool
     - True if the VLP and IPR intersect. If not, the rate is 0, the bhp the reservoir pressure, and a ``RuntimeWarning`` says that the well does not flow (or takes no injection) at this wellhead pressure
   * - 'stable'
     - bool or None
     - True if the operating point is a stable natural-flow point (VLP rising faster with rate than the IPR, d(VLP - IPR)/dq > 0). None when no point was found, and always None for an injector, where natural flow does not apply
   * - 'crossings'
     - list
     - Every VLP/IPR intersection, highest rate first, as dicts with 'rate', 'bhp' and 'stable'. A second, lower-rate crossing is the unstable point below which the well loads up and stops flowing (Economides et al. 2013, Petroleum Production Systems, 2nd ed.; Brown 1984, The Technology of Artificial Lift Methods, Vol. 4)
   * - 'wc'
     - float
     - Oil wells only: the water cut at the operating point (the ``wc`` given, for an injector)

The intersections of a producer are found on pwf, where the inflow rate is known directly: a scan of ``n_points`` pressures (at least 25) and four more towards the pressure at which the rate is 1 STB/d (100 Mscf/d), closer and closer to shut-in. Between two points where the slope of the scan leaves room for the curves to cross and cross back (Piyavskii, USSR Comp. Math. Math. Phys. 12(4), 1972; Shubert, SIAM J. Numer. Anal. 9(3), 1972), more points are taken, and where the scan comes close to zero the least distance is searched. Both the least distance and the intersections use Brent's methods (Algorithms for Minimization without Derivatives, Prentice-Hall, 1973). Two intersections a few psi apart can still be missed; a larger ``n_points`` narrows the gap.

Injectors
---------

With ``injection=True`` the well takes fluid at a pwf above reservoir pressure, and 'rate' and the rates of 'ipr' and 'vlp' are positive.

- Gas: the producer's relation with the flow reversed, k h (m(pwf) - m(pr)) = 1422 T q (ln(re/rw) - 0.75 + S + D q), with q in Mscf/d, T in deg R and m the pseudopressure of the injected gas (``gas_pvt`` or ``gsg``) at reservoir temperature.
- Liquid (``well_type='oil'``): q = 0.00708 k h (pwf - pr) / (uo bo (ln(re/rw) - 0.75 + S)), one phase at every pressure. Vogel and Wiggins describe gas coming out of solution as pwf falls below the bubble point, so they do not apply above reservoir pressure and ``water_ipr`` is not used. ``uo`` and ``bo`` are those of the injected liquid, or come from ``oil_pvt`` at reservoir pressure. For a water injector give ``wc=1`` and the water's ``uo`` and ``bo``, without ``oil_pvt``. ``wc`` and ``gor`` describe the stream in the tubing and do not change the inflow.

The mobility is that of the injected fluid alone: the fluid it displaces is not in the inflow. The search runs from the pwf at which the well takes 1 Mscf/d (1 STB/d) to a little above the BHP the tubing has at that rate, and further where the BHP rises with rate. 'ipr' covers reservoir pressure to the end of that range. If the BHP stays below reservoir pressure, or the tubing reaches critical flow at a lower rate than the reservoir would take, the rate is 0, the bhp the reservoir pressure and 'converged' False, with a ``RuntimeWarning`` that says which.

Examples:

Gas well operating point:

.. code-block:: python

    >>> c = nodal.Completion(tid=2.441, length=10000, tht=100, bht=200)
    >>> r = nodal.Reservoir(pr=3000, degf=200, k=10, h=50, re=1500, rw=0.35, S=2, D=0.001)
    >>> result = nodal.operating_point(thp=500, completion=c, reservoir=r, vlpmethod='HB', well_type='gas', gsg=0.65)
    >>> round(result['rate'], 1)
    10575.8
    >>> round(result['bhp'], 1)
    1585.4

Oil well operating point:

.. code-block:: python

    >>> from pyrestoolbox import oil
    >>> c = nodal.Completion(tid=2.441, length=8000, tht=100, bht=180)
    >>> r = nodal.Reservoir(pr=3000, degf=180, k=50, h=30, re=1000, rw=0.35)
    >>> opvt = oil.OilPVT(api=35, sg_sp=0.65, pb=2500, rsb=500)
    >>> result = nodal.operating_point(thp=200, completion=c, reservoir=r, vlpmethod='HB', well_type='oil', oil_pvt=opvt, gor=800, wc=0.3, gsg=0.65)
    >>> round(result['rate'], 1)   # total liquid, STB/d (oil 1577.2 at 30.4% water cut)
    2294.6
    >>> round(result['bhp'], 1)
    2068.8

Gas injector and water injector operating points:

.. code-block:: python

    >>> c = nodal.Completion(tid=2.992, length=8000, tht=90, bht=200)
    >>> r = nodal.Reservoir(pr=4000, degf=200, k=0.5, h=50, re=1500, rw=0.35)
    >>> result = nodal.operating_point(thp=5000, completion=c, reservoir=r, vlpmethod='BB', well_type='gas', injection=True)
    >>> round(result['rate'], 1)
    2456.5
    >>> round(result['bhp'], 1)
    5861.7
    >>> r = nodal.Reservoir(pr=4000, degf=200, k=30, h=50, re=1500, rw=0.35)
    >>> result = nodal.operating_point(thp=1000, completion=c, reservoir=r, vlpmethod='BB', well_type='oil', wc=1, wsg=1.03, uo=0.4, bo=1.02, injection=True)
    >>> round(result['rate'], 1)
    1864.2
    >>> round(result['bhp'], 1)
    4545.2


pyrestoolbox.nodal.vlp_calibrate
================================

.. code-block:: python

    vlp_calibrate(tests, completion, vlpmethod='WG', well_type='gas', fit='friction', bounds=(0.5, 2.0), common=None, reservoir=None, ipr_kwargs=None, loo=True, metric=False) -> dict

Fits ``gravity_mult`` and/or ``friction_mult`` (see `Pressure traverse output`_) so that ``fbhp`` matches measured flowing BHPs, by least squares on BHP. Each test is a dict holding the measured ``'bhp'`` and the ``fbhp`` inputs for that test (``'thp'``, the rate, and anything else that varies between tests); inputs shared by all tests go in ``common``. The completion should end at the gauge depth.

The search starts on a log-spaced grid over ``bounds`` and refines locally (bounded Brent for one multiplier, bounded Nelder-Mead for two). The objective has small steps where a method's flow regime switches (up to a few psi), which a derivative-based search can stall on.

The result says how far the tests constrain the multipliers. A multiplier that ends on a bound is listed in ``'at_bound'``. With ``fit='both'``, ``'correlation'`` is the correlation of the two estimates from a finite-difference Jacobian (5% step); near +/-1 the tests fix only a combination of the two, typically because they span too narrow a rate range (elevation dominates at low rate, friction at high). ``'std_err'`` needs more tests than multipliers. These cases raise a ``UserWarning`` and set ``'identifiable'`` to False. With ``loo=True`` and at least two more tests than multipliers, each test is predicted from a fit to the others (``'loo_residual'``, ``'loo_rms'``): a leave-one-out RMS well above the fit RMS means the multipliers are absorbing scatter rather than a systematic bias.

If ``reservoir`` is given, a PI scale is also returned: the least-squares multiplier on the ``ipr_curve`` rate at each measured BHP against the measured rate (``ipr_kwargs`` passes ``gas_pvt``, ``oil_pvt``, ``wc``, ``bo``, ``uo``, ``gsg`` to ``ipr_curve``). It is exact for inflow proportional to the productivity index (Darcy, Vogel, gas without non-Darcy flow).

.. list-table:: Returns (dict)
   :widths: 15 40
   :header-rows: 1

   * - Key
     - Description
   * - 'gravity_mult', 'friction_mult'
     - Fitted multipliers (1.0 for the one not fitted)
   * - 'bhp_meas', 'bhp_calc', 'residual'
     - Measured and calibrated BHP and their difference (calc - meas), per test (psia, or barsa if metric=True)
   * - 'rms'
     - RMS of the residuals
   * - 'std_err', 'correlation', 'at_bound', 'identifiable'
     - Identifiability report (see above)
   * - 'loo_residual', 'loo_rms'
     - Leave-one-out prediction errors, or None when not run
   * - 'pi_scale', 'ipr_rate_residual'
     - PI multiplier and rate residuals (scaled IPR - measured), or None without ``reservoir``
   * - 'n_tests'
     - Number of tests

Four tests on an oil well with gauge BHPs, Beggs-Brill. Uncalibrated, the method reads 56-93 psi high. Fitting both multipliers matches to 0.15 psi RMS, and leave-one-out stays close (0.31 psi). Fitting friction alone leaves 54 psi RMS, because these tests also carry an elevation error that friction cannot absorb over this rate range:

.. code-block:: python

    >>> c = nodal.Completion(tid=2.992, length=8500, tht=110, bht=205)
    >>> tests = [dict(thp=250, qt_stbpd=800, bhp=2731), dict(thp=250, qt_stbpd=1600, bhp=2751),
    ...          dict(thp=300, qt_stbpd=2400, bhp=2916), dict(thp=300, qt_stbpd=3200, bhp=3005)]
    >>> common = dict(gor=450, wc=0.4, pb=2600, rsb=450, api=34)
    >>> r = nodal.vlp_calibrate(tests, c, vlpmethod='BB', well_type='oil', fit='both', common=common)
    >>> round(r['gravity_mult'], 3), round(r['friction_mult'], 3)
    (0.97, 1.183)
    >>> round(r['rms'], 2), round(r['loo_rms'], 2), round(r['correlation'], 2), r['identifiable']
    (0.15, 0.31, -0.83, True)
    >>> r1 = nodal.vlp_calibrate(tests, c, vlpmethod='BB', well_type='oil', fit='friction', common=common)
    >>> round(r1['friction_mult'], 3), round(r1['rms'], 1), round(r1['loo_rms'], 1)
    (0.566, 53.8, 57.8)


pyrestoolbox.nodal.critical_gas_rate
====================================

.. code-block:: python

    critical_gas_rate(p, degf, sg, tid, method='TURNER', liquid='water', rho_liq=None, ift=None, co2=0, h2s=0, n2=0, h2=0, zmethod='DAK', cmethod='PMC', metric=False) -> dict

Minimum gas rate to lift liquid droplets out of the tubing (onset of liquid loading), from the droplet model v = K [ift (rho_liq - rho_g)]^0.25 / rho_g^0.5 (ft/s, dyne/cm, lbm/ft3). ``'TURNER'`` uses K = 1.912, Turner, Hubbard & Dukler (1969) with their 20% uplift; ``'COLEMAN'`` uses the unadjusted K = 1.593, Coleman et al. (1991), who found the uplift unnecessary at wellhead pressures below about 500 psia. The liquid presets are Turner's: water 67 lbm/ft3 and 60 dyne/cm, condensate 45 lbm/ft3 and 20 dyne/cm. Evaluate at the wellhead and at the bottom of the tubing; the larger rate controls. ``p`` may be a scalar or array; outputs follow it.

.. list-table:: Inputs
   :widths: 10 15 40
   :header-rows: 1

   * - Parameter
     - Type
     - Description
   * - p
     - float, list or array
     - Flowing pressure (psia | barsa)
   * - degf
     - float
     - Flowing temperature (deg F | deg C)
   * - sg
     - float
     - Gas SG relative to air
   * - tid
     - float
     - Tubing inside diameter (in | mm)
   * - method
     - string
     - 'TURNER' (default) or 'COLEMAN'
   * - liquid
     - string
     - 'water' (default) or 'condensate'; sets the default liquid density and interfacial tension
   * - rho_liq
     - float
     - Liquid density, overrides the preset (lbm/ft3 | kg/m3)
   * - ift
     - float
     - Gas-liquid interfacial tension, overrides the preset (dyne/cm | mN/m)
   * - co2, h2s, n2, h2
     - float
     - Mole fractions in the gas. Default 0
   * - zmethod, cmethod
     - string
     - Z-factor and critical-property methods, as for ``gas.gas_z``. Defaults 'DAK', 'PMC'
   * - metric
     - bool
     - If True, inputs and outputs in Eclipse METRIC units. Defaults to False

.. list-table:: Returns (dict)
   :widths: 10 15 40
   :header-rows: 1

   * - Key
     - Type
     - Description
   * - 'v_crit'
     - float or array
     - Critical velocity (ft/s | m/s)
   * - 'q_crit'
     - float or array
     - Critical gas rate (Mscf/d | sm3/d)
   * - 'z'
     - float or array
     - Gas Z-factor
   * - 'rho_gas'
     - float or array
     - Gas density (lbm/ft3 | kg/m3)

Examples:

.. code-block:: python

    >>> from pyrestoolbox import nodal
    >>> r = nodal.critical_gas_rate([150, 1200], degf=120, sg=0.65, tid=2.441)
    >>> [round(q, 1) for q in r['q_crit']]
    [584.4, 1722.4]
    >>> round(nodal.critical_gas_rate(150, 120, 0.65, 2.441, method='COLEMAN', liquid='condensate')['q_crit'], 1)
    334.7


pyrestoolbox.nodal.erosional_velocity
=====================================

.. code-block:: python

    erosional_velocity(p, degf, sg, glr=None, sg_liq=1.0, c=100.0, tid=None, co2=0, h2s=0, n2=0, h2=0, zmethod='DAK', cmethod='PMC', metric=False) -> dict

API RP 14E erosional velocity, Ve = C / sqrt(rho_m). With ``glr`` given, rho_m is the RP 14E no-slip mixture density, (12409 S_l P + 2.7 R S_g P) / (198.7 P + R T Z); with ``glr=None`` (dry gas) it is the gas density. ``c`` is always in field units, (lbm/ft s^2)^0.5: RP 14E gives 100 for continuous and 125 for intermittent service, and 150-200 is used for solids-free, non-corrosive service. It is a screening limit, not an erosion-rate prediction. When ``tid`` is given the maximum rate at Ve is also returned: liquid rate from the RP 14E minimum-area relation, A = (9.35 + Z R T / (21.25 P)) / Ve in2 per 1000 bbl/d, or gas rate for dry gas.

.. list-table:: Inputs
   :widths: 10 15 40
   :header-rows: 1

   * - Parameter
     - Type
     - Description
   * - p
     - float, list or array
     - Flowing pressure (psia | barsa)
   * - degf
     - float
     - Flowing temperature (deg F | deg C)
   * - sg
     - float
     - Gas SG relative to air
   * - glr
     - float
     - Gas-liquid ratio at standard conditions (scf/STB | sm3/sm3). None (default) for dry gas
   * - sg_liq
     - float
     - Liquid SG relative to water. Defaults to 1.0
   * - c
     - float
     - RP 14E C-factor (field units in both unit systems). Defaults to 100
   * - tid
     - float
     - Optional pipe inside diameter (in | mm)
   * - co2, h2s, n2, h2
     - float
     - Mole fractions in the gas. Default 0
   * - zmethod, cmethod
     - string
     - Z-factor and critical-property methods, as for ``gas.gas_z``
   * - metric
     - bool
     - If True, inputs and outputs in Eclipse METRIC units. Defaults to False

.. list-table:: Returns (dict)
   :widths: 10 15 40
   :header-rows: 1

   * - Key
     - Type
     - Description
   * - 've'
     - float or array
     - Erosional velocity (ft/s | m/s)
   * - 'rho_mix'
     - float or array
     - Mixture (or gas) density (lbm/ft3 | kg/m3)
   * - 'z'
     - float or array
     - Gas Z-factor
   * - 'q_liq_max'
     - float or array
     - Liquid rate at Ve (STB/d | sm3/d); only when tid and glr are given
   * - 'q_gas_max'
     - float or array
     - Gas rate at Ve (Mscf/d | sm3/d); only when tid is given and glr is None

Examples:

.. code-block:: python

    >>> r = nodal.erosional_velocity(1000, degf=140, sg=0.7, glr=1500, tid=2.441)
    >>> round(r['ve'], 2), round(r['q_liq_max'], 1)
    (25.64, 2544.8)
    >>> round(nodal.erosional_velocity(3000, degf=180, sg=0.7, tid=3.958)['q_gas_max'], 1)
    43830.4


pyrestoolbox.nodal.choke_flow
=============================

.. code-block:: python

    choke_flow(glr, p_up=None, q_liq=None, size=None, method='GILBERT', p_down=None, metric=False) -> dict

Gilbert-family critical-flow choke correlations, p_up = A q GLR^B / S^C with p_up in psig, q gross liquid in STB/d, GLR in scf/STB and S the bean size in 64ths of an inch. Give exactly two of ``p_up``, ``q_liq`` and ``size``; the third is solved. These are empirical fits to critical (choked) flow of oil wells and take no account of downstream pressure. When ``p_down`` is given and p_down / p_up exceeds 1/1.7 (Gilbert's criterion, absolute pressures), the flow is subcritical, a warning is issued and ``'critical'`` is False.

.. list-table:: Coefficients (GLR in scf/STB)
   :widths: 15 10 10 10
   :header-rows: 1

   * - Method
     - A
     - B
     - C
   * - 'GILBERT' (1954)
     - 10.00
     - 0.546
     - 1.89
   * - 'ROS' (1960)
     - 17.40
     - 0.500
     - 2.00
   * - 'BAXENDELL' (1958)
     - 9.56
     - 0.546
     - 1.93
   * - 'ACHONG' (1961)
     - 3.82
     - 0.650
     - 1.88

.. list-table:: Inputs
   :widths: 10 15 40
   :header-rows: 1

   * - Parameter
     - Type
     - Description
   * - glr
     - float
     - Gross gas-liquid ratio (scf/STB | sm3/sm3)
   * - p_up
     - float
     - Upstream (wellhead) pressure (psia | barsa)
   * - q_liq
     - float
     - Gross liquid rate (STB/d | sm3/d)
   * - size
     - float
     - Bean size in 64ths of an inch (both unit systems)
   * - method
     - string
     - 'GILBERT' (default), 'ROS', 'BAXENDELL' or 'ACHONG'
   * - p_down
     - float
     - Optional downstream pressure for the critical-flow check (psia | barsa)
   * - metric
     - bool
     - If True, inputs and outputs in Eclipse METRIC units. Defaults to False

.. list-table:: Returns (dict)
   :widths: 10 15 40
   :header-rows: 1

   * - Key
     - Type
     - Description
   * - 'p_up'
     - float
     - Upstream pressure (psia | barsa)
   * - 'q_liq'
     - float
     - Gross liquid rate (STB/d | sm3/d)
   * - 'size'
     - float
     - Bean size (64ths of an inch)
   * - 'critical'
     - bool or None
     - Critical-flow check result; None when p_down is not given

Examples:

.. code-block:: python

    >>> round(nodal.choke_flow(glr=1200, q_liq=800, size=24)['p_up'], 1)
    960.3
    >>> round(nodal.choke_flow(glr=1200, p_up=450, q_liq=800, method='ACHONG')['size'], 2)
    32.72


pyrestoolbox.nodal.choke_flow_sachdeva
======================================

.. code-block:: python

    choke_flow_sachdeva(p_down, degf, glr, p_up=None, q_liq=None, size=None, sg=0.65,
                        sg_liq=1.0, cd=0.75, k=1.3, cl=None, co2=0, h2s=0, n2=0, h2=0,
                        zmethod='DAK', cmethod='PMC', metric=False) -> dict

Mechanistic two-phase choke model of Sachdeva, Schmidt, Brill & Blais (1986), Two-Phase Flow Through Chokes, SPE-15657-MS (doi 10.2118/15657-MS), valid in both critical and subcritical flow. Give exactly two of ``p_up``, ``q_liq`` and ``size``; the third is solved. Unlike the Gilbert family it sees the downstream pressure and the fluid properties.

The critical pressure ratio y_c solves the paper's Eq. 2 (iterated, since the throat gas volume depends on y), with the polytropic exponent n = 1 + x (Cp - Cv) / (x Cv + (1 - x) CL). When p_down / p_up <= y_c the flow is critical and the throat ratio is y_c; otherwise it is subcritical at the actual ratio. The mass flux is

.. code-block:: text

    G2 = CD {2 gc 144 P1 rho_m2^2 [(1 - x)(1 - y) VL + x k / (k - 1) (VG1 - y VG2)]}^0.5
    VG2 = VG1 y^(-1/k),   1 / rho_m2 = x VG2 + (1 - x) VL

with x the free-gas mass quality, V specific volumes (ft3/lbm) and P1 in psia. As in the paper, only free gas is considered (``glr`` is the free-gas ratio and ``q_liq`` the liquid rate at upstream conditions), and the gas expands adiabatically with an ideal-gas exponent ``k``. The y_c(x) curves of the paper's Fig. 5 are reproduced to within 0.025 (the reading resolution) across its five cases; in the pure-gas limit y_c is (2 / (k + 1))^(k / (k - 1)). Note that y_c from Eq. 2 is not exactly the ratio that maximises the Eq. 4 flux (the boundary uses the polytropic n, the flux the adiabatic k); the model is implemented as published.

.. list-table:: Inputs
   :widths: 10 15 40
   :header-rows: 1

   * - Parameter
     - Type
     - Description
   * - p_down
     - float
     - Downstream pressure (psia | barsa)
   * - degf
     - float
     - Upstream temperature (deg F | deg C)
   * - glr
     - float
     - Free gas-liquid ratio (scf/STB | sm3/sm3), > 0
   * - p_up, q_liq, size
     - float
     - Upstream pressure (psia | barsa), liquid rate (STB/d | sm3/d), choke diameter in 64ths of an inch (both unit systems). Give two
   * - sg, sg_liq
     - float
     - Gas SG (air = 1) and liquid SG (water = 1). Defaults 0.65 and 1.0
   * - cd
     - float
     - Discharge coefficient: 0.75 (default) for a choke in a housing with an upstream elbow, 0.85 for undisturbed upstream flow
   * - k
     - float
     - Gas heat-capacity ratio Cp/Cv. Default 1.3
   * - cl
     - float
     - Liquid specific heat (Btu/(lbm degF) | kJ/(kg K)). Default 0.8 Btu/(lbm degF), the paper's base case; water about 1.0, crude about 0.5
   * - co2, h2s, n2, h2
     - float
     - Mole fractions in the gas
   * - zmethod, cmethod
     - str
     - Z-factor and critical-property methods, as for ``gas.gas_z``
   * - metric
     - bool
     - If True, inputs and outputs in Eclipse METRIC units

.. list-table:: Returns (dict)
   :widths: 10 40
   :header-rows: 1

   * - Key
     - Description
   * - 'p_up', 'q_liq', 'size'
     - Upstream pressure (psia | barsa), liquid rate (STB/d | sm3/d) and choke size (64ths)
   * - 'q_gas'
     - Free-gas rate (Mscf/d | sm3/d)
   * - 'critical'
     - True when p_down / p_up <= y_c
   * - 'y_crit', 'y'
     - Critical and actual downstream/upstream pressure ratios
   * - 'x'
     - Free-gas mass quality

Examples:

.. code-block:: python

    >>> r = nodal.choke_flow_sachdeva(p_down=100, degf=120, glr=800, p_up=400, size=32, sg=0.7, sg_liq=0.85)
    >>> round(r['q_liq'], 1), r['critical'], round(r['y_crit'], 4)
    (742.4, True, 0.5929)
    >>> round(nodal.choke_flow_sachdeva(p_down=350, degf=120, glr=800, p_up=400, size=32, sg=0.7, sg_liq=0.85)['q_liq'], 1)
    503.6
    >>> round(nodal.choke_flow_sachdeva(p_down=100, degf=120, glr=800, q_liq=1000, size=32, sg=0.7, sg_liq=0.85)['p_up'], 2)
    540.78


pyrestoolbox.nodal.choke_flow_perkins
=====================================

.. code-block:: python

    choke_flow_perkins(p_down, degf, glr, p_up=None, q_liq=None, size=None, wc=0.0,
                       api=45.0, sg=0.65, d_up=None, d_down=None, cd=0.826,
                       co2=0, h2s=0, n2=0, h2=0, metric=False) -> dict

Mechanistic multiphase choke model of Perkins (1993), Critical and Subcritical Flow of Multiphase Mixtures Through Chokes, SPE Drilling & Completion 8(4), 271-276 (doi 10.2118/20633-PA): isentropic flow of a gas, oil and water mixture from the general energy equation, valid in critical and subcritical flow. Give exactly two of ``p_up``, ``q_liq`` and ``size``; the third is solved. Compared with ``choke_flow_sachdeva`` it carries oil and water as separate phases, each with its own heat capacity, takes gas into solution, and can include the upstream approach velocity and the downstream pressure recovery.

With f the mass fractions of free gas, oil and water per lbm of mixture (frozen through the choke), the polytropic exponent is n = (f_g F Cvg + f_o Cvo + f_w Cvw) / (f_g Cvg + f_o Cvo + f_w Cvw) (Eq. A-19), with F = Cp/Cv of the gas and Cvg = z R / [M (F - 1)] (Eq. A-17). The isentropic throat velocity and mass flow are Eqs. A-26 and A-28:

.. code-block:: text

    w_i = A2 V2 / (f_g v1 pr^(-1/n) + vL)
    V2^2 = 2 gc {(144 p1 f_g v1 + (sum f Cv) T1)(1 - pr^((n-1)/n)) + 144 p1 vL (1 - pr)}
           / {1 - (A2/A1)^2 [(f_g v1 + vL) / (f_g v1 pr^(-1/n) + vL)]^2}

with pr the throat/upstream pressure ratio, v1 the upstream gas specific volume, vL = f_o/rho_o + f_w/rho_w (ft3/lbm), p1 in psia and T1 in deg R (the paper's lambda and alpha_1 terms rearranged so the gas-free limit stays finite). The critical ratio is the pr that maximises w_i (Eq. A-29), with n evaluated at the mean upstream-throat pressure and temperature (T2 from Eq. C-1) and iterated, as the paper's Appendix C does. The throat pressure in subcritical flow comes from the recovered downstream pressure by Eq. 7, p3 = p1 - (p1 - p4) / [1 - (dc/dd)^1.85], when ``d_down`` is given (otherwise p3 = ``p_down``). Flow is critical when p3 is at or below the critical throat pressure; the rate is continuous, with continuous slope, through the switch. The actual rate is ``cd`` times the isentropic rate (Eq. 8); the default 0.826 is the paper's best value over 1,432 critical and subcritical data sets (air/water, air/kerosene, natural gas/oil, natural gas/water and water), with a 15.4% standard deviation; per-set best values ranged 0.777-0.899.

Fluid properties: gas dissolved in oil (Eq. 2), oil FVF (Eq. 3), gas dissolved in water (Eq. 4) and water FVF (Eqs. 5-6) are the paper's; ``glr`` is the total producing ratio and the dissolved gas is subtracted from it at upstream conditions, so a low ``glr`` can leave no free gas (then n = 1 and the flow is the incompressible orifice equation, never critical). Water Cv is 1 Btu/(lbm degF) as in the paper. Oil Cv is Cragoe's (1929) (0.388 + 0.00045 T) / sqrt(gamma_o) Btu/(lbm degF): the paper's Eq. 1 is a linearisation of it in API whose printed temperature coefficient is about ten times too large (0.97 against 0.47 Btu/(lbm degF) for a 35 API oil at 100 degF). Gas Z and Cp/Cv come from the BNS EOS (``gas.gas_z``, ``gas.gas_thermal``) in place of the paper's methane-only Vennix-Kobayashi equation and Johnson's methane tables. In the paper's Eq. A-30 the factor (A2/A1) on the right-hand side should be squared; the implementation maximises the flux directly and is unaffected.

.. list-table:: Inputs
   :widths: 10 15 40
   :header-rows: 1

   * - Parameter
     - Type
     - Description
   * - p_down
     - float
     - Recovered downstream pressure (psia | barsa)
   * - degf
     - float
     - Upstream temperature (deg F | deg C)
   * - glr
     - float
     - Total producing gas-liquid ratio, free plus dissolved (scf/STB | sm3/sm3), >= 0
   * - p_up, q_liq, size
     - float
     - Upstream pressure (psia | barsa), total liquid rate at stock-tank conditions (STB/d | sm3/d), choke diameter in 64ths of an inch (both unit systems). Give two
   * - wc
     - float
     - Water cut, fraction of ``q_liq``. Default 0
   * - api, sg
     - float
     - Stock-tank oil gravity (deg API) and gas SG (air = 1). Defaults 45 and 0.65
   * - d_up
     - float
     - Upstream pipe ID (in | mm). None (default) neglects the approach velocity (A2/A1 = 0)
   * - d_down
     - float
     - Downstream pipe ID (in | mm). None (default) takes the throat-exit pressure as ``p_down`` (no recovery, Eq. 7 not applied)
   * - cd
     - float
     - Discharge coefficient. Default 0.826
   * - co2, h2s, n2, h2
     - float
     - Mole fractions in the gas
   * - metric
     - bool
     - If True, inputs and outputs in Eclipse METRIC units

.. list-table:: Returns (dict)
   :widths: 10 40
   :header-rows: 1

   * - Key
     - Description
   * - 'p_up', 'q_liq', 'size'
     - Upstream pressure (psia | barsa), total liquid rate (STB/d | sm3/d) and choke size (64ths)
   * - 'q_oil', 'q_water', 'q_gas'
     - Oil and water rates (STB/d | sm3/d) and total gas rate, free plus dissolved (Mscf/d | sm3/d)
   * - 'critical'
     - True when the throat-exit pressure is at or below the critical throat pressure
   * - 'y_crit', 'y'
     - Critical throat/upstream pressure ratio, and the ratio used (y_crit when critical)
   * - 'p_throat'
     - Throat pressure (psia | barsa)
   * - 'n'
     - Polytropic exponent
   * - 'x'
     - Free-gas mass fraction at upstream conditions
   * - 'mass_rate'
     - Mass rate through the choke (lbm/s | kg/s)

Examples:

.. code-block:: python

    >>> r = nodal.choke_flow_perkins(p_down=100, degf=120, glr=800, p_up=400, size=32, api=35, sg=0.7, wc=0.2)
    >>> round(r['q_liq'], 1), r['critical'], round(r['y_crit'], 4)
    (783.0, True, 0.5774)
    >>> round(nodal.choke_flow_perkins(p_down=330, degf=120, glr=800, p_up=400, size=32, api=35, sg=0.7, wc=0.2)['q_liq'], 1)
    637.9
    >>> round(nodal.choke_flow_perkins(p_down=330, degf=120, glr=800, p_up=400, size=32, api=35, sg=0.7, wc=0.2, d_down=1.0)['q_liq'], 1)
    710.5
    >>> round(nodal.choke_flow_perkins(p_down=100, degf=120, glr=800, q_liq=1000, size=32, api=35, sg=0.7, wc=0.2)['p_up'], 2)
    505.64

With a 1 in downstream line, Eq. 7 puts the throat pressure below the 330 psia recovered pressure, so the same pressures pass more liquid.


Calculation Methods and Class Objects
=====================================
pyResToolBox uses class objects to track calculation options through the functions. Class objects can be set via strings or explicitly via object options

.. list-table:: Method Variables & Class Objects
   :widths: 10 15 40
   :header-rows: 1

   * - Class Variable
     - Class Object
     - Class Description & Options
   * - vlpmethod
     - vlp_method
     - Multiphase flow correlation for VLP calculations. Defaults to 'WG'.
       Options are:

       + 'HB': Hagedorn-Brown (1965), holdup charts from this library's fits to the paper's figures (``hbcharts``), with Griffith bubble flow and liquid-only bubble friction per Orkiszewski (1967)
       + 'WG': Woldesemayat-Ghajar (2007) drift-flux model
       + 'GRAY': Gray (1978) effective roughness
       + 'BB': Beggs & Brill (1973), with the 0.924 uphill holdup factor usually credited to Payne et al. (1979); injection uses Beggs & Brill's downhill inclination correction

       All four include the kinetic-energy (acceleration) term, applied as 1/(1 - Ek). Hagedorn-Brown carries it as in their 1965 Eq. 1; Woldesemayat-Ghajar uses the same form on its drift-flux mixture density.

Users can specify which calculation method to use either by passing an option string, or a class object to any given function.

Examples:

.. code-block:: python

    >>> from pyrestoolbox import nodal
    >>> c = nodal.Completion(tid=2.441, length=10000, tht=100, bht=200)
    >>> nodal.fbhp(thp=500, completion=c, vlpmethod='HB', well_type='gas', qg_mscfd=5000, gsg=0.65, cgr=10, qw_bwpd=10, api=45, oil_vis=1.0)
    965.3414462159694

Comparing all four VLP methods for the same gas well:

.. code-block:: python

    >>> nodal.fbhp(thp=500, completion=c, vlpmethod='HB', well_type='gas', qg_mscfd=5000, gsg=0.65, cgr=10, qw_bwpd=10, api=45, oil_vis=1.0)
    965.3414462159694
    >>> nodal.fbhp(thp=500, completion=c, vlpmethod='WG', well_type='gas', qg_mscfd=5000, gsg=0.65, cgr=10, qw_bwpd=10, api=45, oil_vis=1.0)
    1120.5652575284198
    >>> nodal.fbhp(thp=500, completion=c, vlpmethod='GRAY', well_type='gas', qg_mscfd=5000, gsg=0.65, cgr=10, qw_bwpd=10, api=45, oil_vis=1.0)
    1075.776466424163
    >>> nodal.fbhp(thp=500, completion=c, vlpmethod='BB', well_type='gas', qg_mscfd=5000, gsg=0.65, cgr=10, qw_bwpd=10, api=45, oil_vis=1.0)
    1224.752495937629


VLP Method Suitability for Deviated and Horizontal Wells
========================================================

.. warning::

   The four VLP correlations implemented here were originally developed and validated against vertical or near-vertical well data. When applied to high-angle or horizontal wellbores, their accuracy varies significantly. Users should understand these limitations before relying on results for deviated completions.

The deviation support in pyResToolbox applies a ``sin(theta)`` correction to the hydrostatic gradient term in each correlation and, where applicable, passes the inclination angle through to holdup and flow-pattern sub-models. This is the standard first-order treatment for inclined pipe, but it does not address all the physics that change at high angles.

.. list-table:: Method Suitability by Inclination
   :widths: 12 12 40
   :header-rows: 1

   * - Method
     - Deviation Range
     - Notes
   * - **BB** (Beggs & Brill)
     - 0 -- 90 deg
     - The only correlation in this set originally developed for all inclinations. The inclination correction (Beggs and Brill 1973) was fitted to data from -90 to +90 degrees, with one coefficient set per flow pattern uphill and a single set for all downhill flow; injection wells (fluid flowing down the tubing) use the downhill set. Preferred first choice for deviated and horizontal wells.
   * - **WG** (Woldesemayat-Ghajar)
     - 0 -- 90 deg
     - Drift-flux formulation with an inclination-dependent drift velocity term. The void-fraction model explicitly includes ``sin(theta)`` and ``cos(theta)`` terms derived from a broad multi-angle dataset. Suitable across the full inclination range.
   * - **HB** (Hagedorn-Brown)
     - 0 -- ~30 deg
     - Developed from vertical well data only. The holdup correlation charts were fitted to vertical upflow experiments. At moderate deviations the ``sin(theta)`` hydrostatic correction provides a reasonable approximation, but the holdup model itself has no inclination dependence. Use with caution beyond ~30 degrees from vertical; results become increasingly unreliable at high angles.
   * - **GRAY** (Gray)
     - 0 -- ~30 deg
     - Developed for vertical gas-condensate wells. The effective roughness and liquid holdup models assume vertical counter-current film flow. Like HB, only the hydrostatic term is corrected for inclination. Not recommended for wells with significant deviation.

**Recommendations for high-angle wells:**

- For wells with deviation > 30 degrees, prefer **BB** or **WG**. Both have explicit inclination modelling in their holdup / void-fraction formulations.
- For near-horizontal wells (deviation > 70 degrees), **BB** is the most widely validated choice. Flow-pattern transitions change fundamentally in horizontal pipe (stratified flow becomes dominant), and the Beggs & Brill flow-pattern map was designed to capture this.
- For vertical and near-vertical gas and gas-condensate wells (deviation < 30 degrees), all four methods are appropriate. HB and Gray were specifically developed for this regime and may give more accurate results than BB. Gray (API 14B) is a gas-well method: it is accepted for ``well_type='oil'`` for completeness but has no basis for oil or water-dominated flow, so prefer HB, BB or WG for oil wells.
- When in doubt, run multiple methods and compare. Large disagreement between BB/WG and HB/Gray at high angles is expected and indicates that the inclination-insensitive correlations are outside their validation envelope.
- These correlations should not be used as a substitute for a calibrated mechanistic multiphase model when accurate pressure predictions are required for field development decisions in deviated or horizontal wells.


Unit System Support
===================

All nodal classes and functions accept a ``metric=False`` parameter. When set to ``True``, inputs and outputs use Eclipse METRIC units:

.. list-table:: Unit Convention
   :widths: 15 20 20
   :header-rows: 1

   * - Quantity
     - Field (metric=False)
     - Metric (metric=True)
   * - Pressure
     - psia
     - barsa
   * - Temperature
     - deg F
     - deg C
   * - Length / Depth
     - ft
     - m
   * - Pipe diameter
     - inches
     - mm
   * - Pipe roughness
     - inches
     - mm
   * - Gas rate
     - Mscf/d
     - sm3/d
   * - Liquid rate
     - STB/d
     - sm3/d
   * - CGR
     - STB/MMscf
     - sm3/sm3
   * - GOR
     - scf/STB
     - sm3/sm3
   * - Non-Darcy D
     - day/mscf
     - day/sm3

The data classes (``WellSegment``, ``Completion``, ``Reservoir``) convert metric inputs to oilfield units internally, so all calculation engines operate in field units regardless of the user-facing unit system. Standard conditions in metric mode are 1.01325 barsa and 15.0 deg C.


PVT Wrapper Objects
===================

``GasPVT`` and ``OilPVT`` are convenience classes defined in the ``gas`` and ``oil`` modules respectively. See the `gas module documentation <gas.rst>`_ and `oil module documentation <oil.rst>`_ for full constructor signatures, parameter tables, and examples.

They can be passed directly to ``fbhp()``, ``outflow_curve()``, ``ipr_curve()``, and ``operating_point()`` for property evaluation. They can also be passed to ``gas_rate_radial()``, ``gas_rate_linear()``, ``oil_rate_radial()``, and ``oil_rate_linear()`` for IPR rate calculations.
