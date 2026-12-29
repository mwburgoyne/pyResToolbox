===================================
Correlation Fits and Their Sources
===================================

Three relationships used by the oil and nodal modules are this library's own fits, or a choice between published ones that disagree. This page gives the data behind each, the errors against that data, what was tried, and the option that brings back the earlier method.

.. list-table:: Methods and options
   :widths: 24 12 34 34
   :header-rows: 1

   * - Relationship
     - Argument
     - Default
     - Option (the method of 3.10.3 and earlier)
   * - Hagedorn-Brown holdup charts
     - ``hbcharts``
     - 'CURVES': sums of sigmoids fitted to the 1965 charts
     - 'POLY': quartic polynomials
   * - Gas-oil interfacial tension
     - ``iftmethod``
     - 'DENS': dead-oil tension scaled by the phase density difference
     - 'AM': Abdul-Majeed and Abu Al-Soof (2000), a function of Rs
   * - Oil viscosity above the bubble point
     - ``uusmethod``
     - 'STAN': Standing (1981)
     - 'PF': Petrosky and Farshad (1995), Standing above 3.546 cP

``nodal.fbhp``, ``fthp``, ``outflow_curve`` and ``operating_point``, and ``simtools.make_vfpprod`` and ``make_vfpinj``, take all three. ``oil.oil_viso``, ``oil.oil_harmonize``, ``oil.OilPVT`` and ``simtools.make_bot_og`` take ``uusmethod``. A nodal call given an ``OilPVT`` uses that object's ``uusmethod`` unless it is given its own. The arguments of ``nodal.vlp_calibrate`` go in ``common``.

.. code-block:: python

    >>> from pyrestoolbox import nodal
    >>> c = nodal.Completion(tid=2.441, length=10000, tht=100, bht=200)
    >>> well = dict(thp=200, completion=c, vlpmethod='HB', well_type='oil', qt_stbpd=2000, gor=800, wc=0.3, gsg=0.65, pb=2500, rsb=500, sgsp=0.65, api=35)
    >>> round(nodal.fbhp(**well), 1)
    2576.8
    >>> round(nodal.fbhp(**well, hbcharts='POLY', iftmethod='AM', uusmethod='PF'), 1)
    2494.7

The options replace these three relationships only. Other corrections since 3.10.3 (see the changelist) stay in force, so a pressure from 3.10.3 is not reproduced exactly.

Where a curve can be asked for values past its data, this library prefers forms that level off by themselves. A polynomial has to be clamped at the ends of its data, and turns between the points.


Hagedorn-Brown holdup charts
============================

Hagedorn and Brown (1965) give liquid holdup through three charts and no equations: CNL against the liquid viscosity number N_L (Fig. 12), H_L/psi against the group X1 (Fig. 13) and the secondary correction psi against X2 (Fig. 9). The charts were digitised from a scan of the paper; the reading uncertainty is about 0.007 in log10 CNL, 0.01 in H_L/psi and 0.005 in psi.

.. image:: https://raw.githubusercontent.com/mwburgoyne/pyResToolbox/main/pyrestoolbox/docs/img/fit_hb_charts.png
    :alt: The three Hagedorn-Brown charts with both fits, and the error of each fit

With L(z) = 1/(1 + exp(-z)):

.. code-block:: text

    x = log10(N_L) + 3
    log10 CNL = -2.7639 + 0.2076 exp(-exp(-3.8502 (x - 1.8498)))
                        + 0.6367 [1 - exp(-exp(1.5645 (x - 1.8471)))]

    x = log10(X1) + 6
    H_L/psi   = 0.2139 L(3.0118 (x - 0.7522))
              + 0.6696 L(3.4328 (x - 2.6813))
              + 0.1165 L(5.4169 (x - 1.9159))

    T(a, b, c) = a [exp(-b exp(-c X2)) - exp(-b)]
    psi       = 1 + T(0.4547, 17.857, 119.53)
                  + T(0.1316, 5952.756, 321.72)
                  + T(0.2793, 7.51, 43.55)

.. list-table:: Error against the digitised charts
   :widths: 26 18 18 18 18
   :header-rows: 1

   * - Chart
     - 'CURVES' max
     - 'CURVES' mean
     - 'POLY' max
     - 'POLY' mean
   * - log10 CNL
     - 0.006
     - 0.001
     - 0.051
     - 0.029
   * - H_L/psi
     - 0.005
     - 0.001
     - 0.042
     - 0.016
   * - psi
     - 0.006 (0.020)
     - 0.001
     - 0.055
     - 0.024

Trace columns that fall on the plotted data points instead of the curve are left out of the CNL and psi errors. For psi they were identified with the help of the new fit, which flatters its maximum; on a trace cleaned without it the maximum is 0.020, on the steep section, where a reading error of 0.001 in X2 is worth 0.03 in psi.

- **Past the charts** the fits level off: CNL at 0.0017 and 0.0120, H_L/psi at 0 and 1, psi at 1 (X2 = 0) and 1.865. These limits are extrapolations. The paper gives nothing beyond the chart ends.
- **'POLY'** is held at N_L 0.002-0.4, at the maximum of its H_L/psi curve, and at X2 0.012-0.09. The source of its coefficients is not known.
- **Also tried**: seventh-degree polynomials fitted to the same charts. They match about as well inside the charts and diverge outside them.
- **Effect**: over 200 oil and 100 gas wells with ``vlpmethod='HB'``, BHP differs from 'POLY' by 27 and 34 psi on average, and by up to 145 psi. The other lift methods do not use the charts.


Gas-oil interfacial tension
===========================

.. code-block:: text

    sigma = sigma_dead(API, T) [(rho_o - rho_g) / rho_dead(API, T)]^3.85,  not below 1 mN/m

Macleod (1923) found that the surface tension of a liquid varies with the fourth power of the density difference between liquid and vapour, and Sugden (1924) made the constant (the parachor) a property of the compound. Here the constant cancels against the dead oil at the same temperature: ``sigma_dead`` is the dead-oil tension of Abdul-Majeed and Abu Al-Soof (2000) and ``rho_dead`` the density of the gas-free oil at 14.7 psia. The tension falls to zero as the two phases become alike, which a function of Rs cannot do.

The exponent was fitted to measured tensions of three gas-liquid systems. The two methane systems each give 3.85 by themselves, CO2-decane gives 4.31, and all three together 3.85.

.. image:: https://raw.githubusercontent.com/mwburgoyne/pyResToolbox/main/pyrestoolbox/docs/img/fit_gas_oil_ift.png
    :alt: Calculated against measured tension for three gas-liquid systems

.. list-table:: Mean and maximum absolute error, mN/m
   :widths: 36 10 16 18 18
   :header-rows: 1

   * - System
     - Points
     - Measured range
     - 'DENS' mean (max)
     - 'AM' mean (max)
   * - Methane-pentane (Satherley et al. 2017)
     - 7
     - 0.76-12.0
     - 0.12 (0.44)
     - 1.13 (2.03)
   * - Methane-decane (Stegemeier et al. 1962)
     - 36
     - 0.02-9.9
     - 0.14 (0.74)
     - 1.27 (4.17)
   * - CO2-decane (Nagarajan and Robinson 1986)
     - 41
     - 0.01-7.8
     - 0.24 (1.22)
     - 0.91 (5.06)

These errors are of the scaling alone: the tension and density of the gas-free liquid are the measured ones, and the 1 mN/m floor is not applied. Phase densities are measured, except for methane-decane, where they come from the Peng-Robinson equation with volume shift.

- **Limits of the evidence**: these are pure-component and binary systems. No measured gas-crude tensions were available for the fit or for a test. The exponent was fitted to the systems it is compared with here. In use, errors of the dead-oil tension and of the density correlations add to those in the table.
- **'AM'** multiplies the dead-oil tension by 1/(1 + 0.02549 Rs^1.0157) below 50 m3/m3 and by 32.0436 Rs^-1.1367 above. The two branches do not meet: the tension drops by 12% at 50 m3/m3 (281 scf/STB).
- **Also tried**: one smooth curve through both branches (mean errors 1.17, 1.24 and 0.89 mN/m, so the discontinuity is not the main error) and a parachor sum over the oil and gas components in mass fractions (0.31, 0.58 and 0.13), which needs a gas-phase oil content that a black-oil description often lacks.
- **Gas wells** use the same formula for the condensate, taken as saturated at Standing's Rs for the local pressure and temperature. That Rs is limited to 3,000 scf/STB, past which the density correlation is out of its range; the tension there is already below the 1 mN/m floor.
- **Effect**: over 1,200 wells BHP differs from 'AM' by 3 to 7 psi on average for oil wells and 4 to 10 psi for gas wells with condensate, depending on the lift method, and by up to 81 psi (oil) and 133 psi (4.4%, gas).

Gas-water tension is a separate correlation and does not change with ``iftmethod``.


Oil viscosity above the bubble point
====================================

.. code-block:: text

    mu = mu_b + 0.001 (p - pb) (0.024 mu_b^1.6 + 0.038 mu_b^0.56)

with viscosities in cP and pressures in psia. This is Standing's (1981) equation for Beal's (1946) chart. 'PF' is the equation of Petrosky and Farshad (1995), a cubic in log10 mu_b inside an exponent, fitted to 404 measurements on Gulf of Mexico oils with mu_b of 0.211-3.546 cP.

.. image:: https://raw.githubusercontent.com/mwburgoyne/pyResToolbox/main/pyrestoolbox/docs/img/fit_undersat_visc.png
    :alt: Rise of oil viscosity with pressure for both methods, and an example oil

.. list-table:: Mean absolute error on Petrosky and Farshad's own 404 points (their Table 6)
   :widths: 40 20 20
   :header-rows: 1

   * - Correlation
     - Mean, %
     - Standard deviation, %
   * - Vazquez-Beggs
     - 2.72
     - 3.39
   * - Petrosky-Farshad
     - 2.91
     - 3.05
   * - Beal
     - 3.13
     - 4.10

- **Why Standing**: on the data that the cubic was fitted to, it gains 0.2% on average over Beal's relationship, which Standing's equation represents. Outside those data it misbehaves. Below 0.2 cP it turns upward, so a thinner oil thickens faster with pressure, and above 5 cP it collapses. An oil of 55 deg API with 4,000 scf/STB at 280 deg F (0.10 cP at a bubble point of 3,500 psia) reaches 0.28 cP at 10,000 psia with 'PF' and 0.17 cP with 'STAN'.
- **Why not Vazquez-Beggs**: the difference of 0.4% is small against the scatter, and the equation takes a power of p/pb whose exponent itself varies with pressure.
- **Effect**: 3,000 psi above the bubble point, 'STAN' is lower than 'PF' by 4%, 14% and 16% for oils of 0.3, 0.9 and 2 cP; 770 psi above it, by 1%, 4% and 5%. An oil with a measured viscosity should be matched with ``uo_target`` whichever is chosen.
- **Also tried**: a blend that follows Petrosky-Farshad inside its data and Standing outside. It adds three constants for the 0.2%.


References
==========

- Abdul-Majeed, G.H. and Abu Al-Soof, N.B. (2000), Estimation of gas-oil surface tension, J. Petroleum Science and Engineering, 27, 197-200.
- Beal, C. (1946), The viscosity of air, water, natural gas, crude oil and its associated gases at oil field temperatures and pressures, Trans. AIME, 165, 94-115.
- Hagedorn, A.R. and Brown, K.E. (1965), Experimental study of pressure gradients occurring during continuous two-phase flow in small-diameter vertical conduits, J. Petroleum Technology, 17(4), 475-484.
- Macleod, D.B. (1923), On a relation between surface tension and density, Trans. Faraday Society, 19, 38-41.
- Nagarajan, N. and Robinson, R.L. (1986), J. Chemical and Engineering Data, 31(2), 168-171, doi:10.1021/je00044a012.
- Petrosky, G.E. and Farshad, F.F. (1995), Viscosity correlations for Gulf of Mexico crude oils, SPE 29468.
- Satherley, J., Cooper, D.L. and Schiffrin, D.J. (2017), Fluid Phase Equilibria, doi:10.1016/j.fluid.2017.10.023.
- Standing, M.B. (1981), Volumetric and Phase Behavior of Oil Field Hydrocarbon Systems, 9th printing, SPE.
- Stegemeier, G.L., Pennington, B.F., Brauer, E.B. and Hough, E.W. (1962), SPE Journal, 2(3), 257-260, doi:10.2118/327-PA.
- Sugden, S. (1924), The variation of surface tension with temperature and some related functions, J. Chemical Society, 125, 32-41.
