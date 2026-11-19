#!/usr/bin/env python3
"""
Tests for Rust acceleration layer.

Verifies:
1. Accelerator module loads and reports status correctly
2. Rust vs Python numerical equivalence for all accelerated functions
3. Graceful fallback behavior

Run with: PYTHONPATH=/home/mark/projects python3 -m pytest tests/test_rust_acceleration.py -v
"""

import os
import sys
import contextlib
import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..'))

from pyrestoolbox._accelerator import get_status, RUST_AVAILABLE

rust_required = pytest.mark.skipif(
    not RUST_AVAILABLE,
    reason="Rust extension not available"
)

RTOL_TIGHT = 1e-6
RTOL_MEDIUM = 1e-4
RTOL_LOOSE = 1e-3


@contextlib.contextmanager
def force_python():
    """Context manager that disables Rust in all modules, then restores.

    Iterates the central registry in _accelerator so new module-level
    Rust-flag snapshots are picked up automatically.
    """
    import importlib
    from pyrestoolbox._accelerator import RUST_FLAG_REGISTRY

    modules = []
    for module_path, attr in RUST_FLAG_REGISTRY:
        try:
            mod = importlib.import_module(module_path)
        except ImportError:
            continue
        modules.append((mod, attr))

    saved = [(mod, attr, getattr(mod, attr)) for mod, attr in modules]

    for mod, attr, _ in saved:
        setattr(mod, attr, False)
    try:
        yield
    finally:
        for mod, attr, orig_val in saved:
            setattr(mod, attr, orig_val)


# =============================================================================
# Accelerator module tests
# =============================================================================

class TestAcceleratorStatus:
    def test_get_status_returns_dict(self):
        status = get_status()
        assert isinstance(status, dict)
        for key in ('rust_available', 'failure_reason', 'forced_python'):
            assert key in status

    def test_status_rust_available_is_bool(self):
        assert isinstance(get_status()['rust_available'], bool)

    def test_forced_python_reflects_env(self):
        env_val = os.environ.get("PYRESTOOLBOX_NO_RUST", "").strip()
        expected = env_val in ("1", "true", "yes")
        assert get_status()['forced_python'] == expected


# =============================================================================
# rust_accelerated decorator behaviour (pure Python, no Rust needed)
# =============================================================================

class _CountingFakeNative:
    """Fake _native module whose attribute misses are counted."""

    def __init__(self):
        object.__setattr__(self, 'lookup_count', 0)

    def __getattr__(self, name):
        self.lookup_count += 1  # lookup_count is in __dict__, no recursion
        raise AttributeError(name)


@contextlib.contextmanager
def _fake_rust(fake_module):
    """Temporarily install a fake Rust module into the accelerator."""
    import pyrestoolbox._accelerator as acc
    saved_avail, saved_mod = acc.RUST_AVAILABLE, acc._rust_module
    acc.RUST_AVAILABLE = True
    acc._rust_module = fake_module
    try:
        yield acc
    finally:
        acc.RUST_AVAILABLE = saved_avail
        acc._rust_module = saved_mod


class TestRustAcceleratedDecorator:

    def test_missing_rust_fn_falls_back_and_caches(self):
        """Nonexistent Rust fn: Python fallback works, lookup happens once."""
        fake = _CountingFakeNative()
        with _fake_rust(fake) as acc:
            @acc.rust_accelerated('does_not_exist_rust')
            def doubler(x):
                return x * 2

            assert doubler(3) == 6
            assert doubler(4) == 8
            assert fake.lookup_count == 1, "missing fn lookup not cached"

    def test_exception_inside_rust_fn_propagates(self):
        """Errors raised during Rust execution must not be masked by fallback."""
        class FakeNative:
            @staticmethod
            def boom_rust(x):
                raise RuntimeError("rust blew up")

        with _fake_rust(FakeNative()) as acc:
            @acc.rust_accelerated('boom_rust')
            def quiet(x):
                return x

            with pytest.raises(RuntimeError, match="rust blew up"):
                quiet(1)

    def test_attributeerror_inside_rust_fn_propagates(self):
        """Regression: AttributeError raised inside the Rust call used to be
        swallowed and silently rerouted to the Python fallback."""
        class FakeNative:
            @staticmethod
            def attr_err_rust(x):
                raise AttributeError("inner attribute failure")

        with _fake_rust(FakeNative()) as acc:
            @acc.rust_accelerated('attr_err_rust')
            def quiet(x):
                return x

            with pytest.raises(AttributeError, match="inner attribute failure"):
                quiet(1)

    def test_existing_rust_fn_is_used(self):
        class FakeNative:
            @staticmethod
            def triple_rust(x):
                return x * 3

        with _fake_rust(FakeNative()) as acc:
            @acc.rust_accelerated('triple_rust')
            def triple(x):
                return -1  # Python fallback should not run

            assert triple(2) == 6


# =============================================================================
# Rust-flag registry completeness
# =============================================================================

class TestRustFlagRegistry:

    def test_registry_covers_all_module_snapshots(self):
        """Every module-level RUST_AVAILABLE/_RUST_AVAILABLE snapshot in the
        package source must appear in RUST_FLAG_REGISTRY."""
        import re
        from pathlib import Path
        import pyrestoolbox
        from pyrestoolbox._accelerator import RUST_FLAG_REGISTRY

        registered = set(RUST_FLAG_REGISTRY)
        pkg_root = Path(pyrestoolbox.__file__).parent

        found = set()
        import_re = re.compile(
            r'^from pyrestoolbox\._accelerator import (.+)$', re.M)
        define_re = re.compile(r'^(_?RUST_AVAILABLE)\s*[:=]', re.M)

        for py in pkg_root.rglob('*.py'):
            rel = py.relative_to(pkg_root)
            if rel.parts[0] == 'tests':
                continue
            module_path = 'pyrestoolbox.' + '.'.join(rel.with_suffix('').parts)
            text = py.read_text(encoding='utf-8', errors='replace')
            for match in import_re.finditer(text):
                for item in match.group(1).split(','):
                    item = item.strip()
                    if not item.startswith('RUST_AVAILABLE'):
                        continue
                    parts = item.split(' as ')
                    bound = parts[1].strip() if len(parts) == 2 else parts[0].strip()
                    found.add((module_path, bound))
            for match in define_re.finditer(text):
                found.add((module_path, match.group(1)))

        missing = found - registered
        assert not missing, (
            f"Rust-flag snapshots missing from RUST_FLAG_REGISTRY: {sorted(missing)}"
        )

    def test_registry_entries_resolve(self):
        """Each registry entry must import and expose the named attribute."""
        import importlib
        from pyrestoolbox._accelerator import RUST_FLAG_REGISTRY
        for module_path, attr in RUST_FLAG_REGISTRY:
            mod = importlib.import_module(module_path)
            assert isinstance(getattr(mod, attr), bool), (
                f"{module_path}.{attr} is not a bool flag"
            )


# =============================================================================
# Version metadata
# =============================================================================

class TestVersionMetadata:

    def test_package_version_resolves(self):
        import re
        import pyrestoolbox
        v = pyrestoolbox.__version__
        assert isinstance(v, str)
        assert re.match(r'\d+\.\d+', v), f"unexpected version string: {v!r}"

    def test_unknown_attribute_raises(self):
        import pyrestoolbox
        with pytest.raises(AttributeError):
            pyrestoolbox.no_such_attribute_xyz

    @rust_required
    def test_rust_version_reported(self):
        status = get_status()
        assert 'rust_version' in status


# =============================================================================
# Gas module: Z-factor equivalence
# =============================================================================

@rust_required
class TestGasZFactorEquivalence:

    def _compare_z(self, **kwargs):
        import pyrestoolbox.gas as gas
        z_rust = gas.gas_z(**kwargs)
        with force_python():
            z_python = gas.gas_z(**kwargs)
        np.testing.assert_allclose(
            np.atleast_1d(z_rust), np.atleast_1d(z_python),
            rtol=RTOL_MEDIUM, atol=1e-6,
            err_msg=f"Z-factor mismatch for {kwargs}"
        )

    def test_dak_single(self):
        self._compare_z(p=2000, sg=0.75, degf=200, zmethod='DAK', cmethod='SUT')

    def test_dak_array(self):
        self._compare_z(p=[1000, 2000, 4000, 8000], sg=0.75, degf=200,
                         zmethod='DAK', cmethod='SUT')

    def test_hy_single(self):
        self._compare_z(p=3000, sg=0.65, degf=180, zmethod='HY', cmethod='SUT')

    def test_bns_single(self):
        self._compare_z(p=2000, sg=0.75, degf=200, zmethod='BNS', cmethod='BNS')

    def test_bns_with_inerts(self):
        self._compare_z(p=3000, sg=0.75, degf=200, zmethod='BNS', cmethod='BNS',
                         co2=0.05, h2s=0.02, n2=0.03)

    def test_bns_array(self):
        self._compare_z(p=[500, 1000, 3000, 6000, 10000], sg=0.7, degf=250,
                         zmethod='BNS', cmethod='BNS')

    def test_bns_user_tc_pc_hc_only(self):
        # WS-8.5: Rust BNS path honors user HC Tc/Pc override (not mixture)
        self._compare_z(p=[1000, 3000, 6000], sg=0.75, degf=200,
                         zmethod='BNS', cmethod='BNS',
                         co2=0.1, h2s=0.05, tc=343.0, pc=667.8)

    def test_dak_user_tc_pc(self):
        # WS-8.5: Rust DAK+SUT batch path honors user mixture Tc/Pc
        self._compare_z(p=[1000, 3000, 6000], sg=0.75, degf=200,
                         zmethod='DAK', cmethod='SUT', tc=380.0, pc=670.0)


# =============================================================================
# Gas module: Viscosity equivalence
# =============================================================================

@rust_required
class TestGasViscosityEquivalence:

    def _compare_ug(self, **kwargs):
        import pyrestoolbox.gas as gas
        ug_rust = gas.gas_ug(**kwargs)
        with force_python():
            ug_python = gas.gas_ug(**kwargs)
        np.testing.assert_allclose(
            np.atleast_1d(ug_rust), np.atleast_1d(ug_python),
            rtol=RTOL_MEDIUM, atol=1e-6,
            err_msg=f"Viscosity mismatch for {kwargs}"
        )

    def test_lge_viscosity(self):
        self._compare_ug(p=2000, sg=0.75, degf=200)

    def test_lbc_viscosity_bns(self):
        self._compare_ug(p=2000, sg=0.75, degf=200, zmethod='BNS', cmethod='BNS')

    def test_lbc_viscosity_bns_user_tc_pc(self):
        # WS-8.5: Rust LBC path honors user HC Tc/Pc override
        self._compare_ug(p=[1000, 3000, 6000], sg=0.75, degf=200,
                          zmethod='BNS', cmethod='BNS',
                          co2=0.1, h2s=0.05, tc=343.0, pc=667.8)

    def test_viscosity_array(self):
        self._compare_ug(p=[1000, 3000, 5000], sg=0.7, degf=250)


# =============================================================================
# Gas module: Pseudopressure equivalence
# =============================================================================

@rust_required
class TestPseudopressureEquivalence:

    def _compare_dmp(self, **kwargs):
        import pyrestoolbox.gas as gas
        dmp_rust = gas.gas_dmp(**kwargs)
        with force_python():
            dmp_python = gas.gas_dmp(**kwargs)
        np.testing.assert_allclose(
            np.atleast_1d(dmp_rust), np.atleast_1d(dmp_python),
            rtol=RTOL_LOOSE, atol=10.0,
            err_msg=f"Pseudopressure mismatch for {kwargs}"
        )

    def test_dmp_single(self):
        self._compare_dmp(p1=14.7, p2=2000, sg=0.75, degf=200)

    def test_dmp_high_pressure(self):
        self._compare_dmp(p1=14.7, p2=5000, sg=0.7, degf=250)

    def _compare_ponz2p(self, **kwargs):
        import pyrestoolbox.gas as gas
        p_rust = gas.gas_ponz2p(**kwargs)
        with force_python():
            p_python = gas.gas_ponz2p(**kwargs)
        np.testing.assert_allclose(
            np.atleast_1d(p_rust), np.atleast_1d(p_python),
            rtol=RTOL_MEDIUM, atol=1.0,
            err_msg=f"gas_ponz2p mismatch for {kwargs}"
        )

    def test_ponz2p_single(self):
        self._compare_ponz2p(poverz=3000, sg=0.75, degf=200)

    def test_ponz2p_array(self):
        self._compare_ponz2p(poverz=[1000, 3000, 5000], sg=0.7, degf=180)

    def test_ponz2p_with_inerts(self):
        self._compare_ponz2p(poverz=3500, sg=0.8, degf=220, co2=0.1, n2=0.05)


@rust_required
class TestInfluenceTableEquivalence:
    """Van Everdingen-Hurst influence tables: Rust ≈ Python."""

    # ReD 1.5 at tD 0.01 puts the Bessel arguments where a fixed series/asymptotic
    # switch lost precision (Rust was 1.6e-4 off at M=12 before 3.8.6, 91x at M=32).
    # Measured agreement after the fix: 6e-9 at M=7, 2e-11 at M=12.
    @pytest.mark.parametrize("M, rtol", [(7, 1e-7), (12, 1e-9)])
    def test_influence_tables(self, M, rtol):
        pytest.importorskip("ilt")
        import pyrestoolbox.simtools as simtools
        # Small grid keeps the (slow) Python ilt path fast.
        kwargs = dict(ReDs=[1.5, 20.0], min_td=0.01, max_td=50, n_incr=5, M=M)
        tD_r, pDs_r = simtools.influence_tables(**kwargs)
        with force_python():
            tD_p, pDs_p = simtools.influence_tables(**kwargs)
        np.testing.assert_allclose(np.asarray(tD_r), np.asarray(tD_p),
                                   rtol=1e-10, err_msg="influence_tables tD drift")
        np.testing.assert_allclose(np.asarray(pDs_r), np.asarray(pDs_p),
                                   rtol=rtol, atol=0,
                                   err_msg="influence_tables pD drift Rust vs Python")


class TestInfluenceTableOptionalDeps:
    """ilt-inversion/mpmath/gmpy2 are the optional 'aquifer' extra."""

    def test_simtools_import_does_not_load_ilt(self):
        import subprocess
        code = ("import sys, pyrestoolbox.simtools; "
                "sys.exit(int('ilt' in sys.modules or 'mpmath' in sys.modules))")
        root = os.path.join(os.path.dirname(__file__), '..', '..')
        assert subprocess.run([sys.executable, '-c', code], cwd=root).returncode == 0

    def test_python_path_without_ilt_names_the_extra(self, monkeypatch):
        import pyrestoolbox.simtools as simtools
        monkeypatch.setitem(sys.modules, 'ilt', None)
        with force_python():
            with pytest.raises(ImportError, match=r"pyrestoolbox\[aquifer\]"):
                simtools.influence_tables(ReDs=[2.0], n_incr=2)


# =============================================================================
# Oil module: Density equivalence
# =============================================================================

@rust_required
class TestOilEquivalence:

    def test_oil_density_below_pb(self):
        import pyrestoolbox.oil as oil
        kwargs = dict(p=2000, degf=200, rs=500, rsb=600, api=35,
                      sg_sp=0.8, sg_g=0.75, pb=2500, denomethod='SWMH')
        den_rust = oil.oil_deno(**kwargs)
        with force_python():
            den_python = oil.oil_deno(**kwargs)
        np.testing.assert_allclose(den_rust, den_python, rtol=RTOL_MEDIUM,
                                   err_msg="Oil density mismatch below Pb")

    def test_oil_density_low_rsb(self):
        """Both paths must agree at low Rsb, where the cofb polynomial diverges."""
        import pyrestoolbox.oil as oil
        for rsb in [0.0, 1e-3, 0.5, 1.0, 5.0]:
            kwargs = dict(p=525, degf=177.8, rs=rsb, rsb=rsb, api=35,
                          sg_sp=0.75, sg_g=0.75, pb=145, denomethod='SWMH')
            den_rust = oil.oil_deno(**kwargs)
            with force_python():
                den_python = oil.oil_deno(**kwargs)
            assert np.isfinite(den_rust), f"Rust density not finite at rsb={rsb}"
            np.testing.assert_allclose(
                den_rust, den_python, rtol=RTOL_MEDIUM,
                err_msg=f"Oil density mismatch at rsb={rsb}")

    def test_oil_density_above_pb(self):
        import pyrestoolbox.oil as oil
        kwargs = dict(p=4000, degf=200, rs=500, rsb=500, api=35,
                      sg_sp=0.8, sg_g=0.75, pb=2500, denomethod='SWMH')
        den_rust = oil.oil_deno(**kwargs)
        with force_python():
            den_python = oil.oil_deno(**kwargs)
        np.testing.assert_allclose(den_rust, den_python, rtol=RTOL_MEDIUM,
                                   err_msg="Oil density mismatch above Pb")


# =============================================================================
# Nodal module: VLP segment loop equivalence
# =============================================================================

@rust_required
class TestNodalVLPEquivalence:

    def _gas_completion(self):
        from pyrestoolbox.nodal import nodal
        from pyrestoolbox.gas.gas import GasPVT
        comp = nodal.Completion(tid=2.441, length=10000, tht=100, bht=200)
        pvt = GasPVT(sg=0.75, co2=0, h2s=0, n2=0)
        return pvt, comp

    def _oil_completion(self):
        from pyrestoolbox.nodal import nodal
        from pyrestoolbox.oil import OilPVT
        comp = nodal.Completion(tid=2.441, length=10000, tht=100, bht=200)
        pvt = OilPVT(api=35, sg_sp=0.65, pb=2500, rsb=500)
        return pvt, comp

    def _compare_fbhp_gas(self, vlpmethod, rtol=RTOL_MEDIUM):
        from pyrestoolbox.nodal import nodal
        pvt, comp = self._gas_completion()
        kwargs = dict(thp=500, gas_pvt=pvt, completion=comp,
                      vlpmethod=vlpmethod, qg_mscfd=5000)
        result_rust = nodal.fbhp(**kwargs)
        with force_python():
            result_python = nodal.fbhp(**kwargs)
        np.testing.assert_allclose(
            result_rust, result_python,
            rtol=rtol, atol=1.0,
            err_msg=f"VLP {vlpmethod} gas mismatch"
        )

    def _compare_fbhp_oil(self, vlpmethod, rtol=RTOL_MEDIUM):
        from pyrestoolbox.nodal import nodal
        pvt, comp = self._oil_completion()
        kwargs = dict(thp=200, oil_pvt=pvt, completion=comp,
                      vlpmethod=vlpmethod, qt_stbpd=1000, gor=500, wc=0.1)
        result_rust = nodal.fbhp(**kwargs)
        with force_python():
            result_python = nodal.fbhp(**kwargs)
        np.testing.assert_allclose(
            result_rust, result_python,
            rtol=rtol, atol=1.0,
            err_msg=f"VLP {vlpmethod} oil mismatch"
        )

    def test_hb_gas(self):
        self._compare_fbhp_gas('HB')

    def test_adaptive_step_split_case(self):
        """Steps halved near a low wellhead pressure split identically in both paths."""
        from pyrestoolbox.nodal import nodal
        comp = nodal.Completion(tid=1.995, length=10000, tht=100, bht=200)
        kw = dict(thp=50, completion=comp, well_type='gas', qg_mscfd=25000,
                  qw_bwpd=20, cgr=10, return_profile=True)
        for m in ('HB', 'WG', 'GRAY', 'BB'):
            r_rust = nodal.fbhp(vlpmethod=m, **kw)
            with force_python():
                r_py = nodal.fbhp(vlpmethod=m, **kw)
            assert len(r_rust['step_md']) == len(r_py['step_md']), m
            np.testing.assert_allclose(r_rust['bhp'], r_py['bhp'], rtol=1e-9, err_msg=m)

    def test_hb_oil(self):
        self._compare_fbhp_oil('HB')

    def test_wg_gas(self):
        self._compare_fbhp_gas('WG')

    def test_wg_oil(self):
        self._compare_fbhp_oil('WG')

    def test_gray_gas(self):
        self._compare_fbhp_gas('GRAY')

    def test_gray_oil(self):
        self._compare_fbhp_oil('GRAY')

    def test_bb_gas(self):
        self._compare_fbhp_gas('BB')

    def test_bb_oil(self):
        self._compare_fbhp_oil('BB')

    def test_critical_flow_parity(self):
        """Ek >= 1 on an accepted step: an injector raises the same error on both
        paths, a producer returns the same BHP and both warn."""
        from pyrestoolbox.nodal import nodal
        seg = nodal.WellSegment(md=6000, id=4.892, deviation=85, roughness=0.0006)
        comp = nodal.Completion(segments=[seg], tht=100, bht=150)
        kw = dict(vlpmethod='BB', well_type='oil', qt_stbpd=6048.5, gor=2000, wc=0.1,
                  api=38, gsg=0.74, sgsp=0.72, pb=2800, rsb=900, injection=True)
        with pytest.raises(RuntimeError, match='critical') as e_rust:
            nodal.fbhp(450, comp, **kw)
        with force_python(), pytest.raises(RuntimeError, match='critical') as e_py:
            nodal.fbhp(450, comp, **kw)
        assert str(e_rust.value) == str(e_py.value)
        gcomp = nodal.Completion(tid=1.995, length=10000, tht=100, bht=250)
        gkw = dict(vlpmethod='HB', well_type='gas', qg_mscfd=10000, cgr=10, qw_bwpd=10)
        with pytest.warns(RuntimeWarning, match='critical'):
            b_rust = nodal.fbhp(50, gcomp, **gkw)
        with force_python(), pytest.warns(RuntimeWarning, match='critical'):
            b_py = nodal.fbhp(50, gcomp, **gkw)
        np.testing.assert_allclose(b_rust, b_py, rtol=1e-9)

    @pytest.mark.parametrize('vlpmethod', ['HB', 'WG', 'GRAY', 'BB'])
    def test_profile_and_multipliers_match(self, vlpmethod):
        """Per-step profile parts and the gravity/friction multipliers agree."""
        from pyrestoolbox.nodal import nodal
        comp = nodal.Completion(segments=[nodal.WellSegment(md=3000, id=2.441),
                                          nodal.WellSegment(md=6000, id=2.441, deviation=25)],
                                tht=90, bht=220)
        cases = [dict(well_type='gas', qg_mscfd=3000, qw_bwpd=5, cgr=20, pr=4000),
                 dict(well_type='oil', qt_stbpd=800, gor=600, wc=0.4, pb=3000, rsb=600, api=32)]
        keys = ('step_md', 'step_tvd', 'step_p', 'holdup',
                'dp_gravity', 'dp_friction', 'dp_acceleration')
        for kw in cases:
            kw = dict(kw, thp=300, completion=comp, vlpmethod=vlpmethod, return_profile=True,
                      gravity_mult=0.9, friction_mult=1.3)
            r_rust = nodal.fbhp(**kw)
            with force_python():
                r_py = nodal.fbhp(**kw)
            for k in keys:
                np.testing.assert_allclose(r_rust[k], r_py[k], rtol=1e-9, atol=1e-9,
                                           err_msg=f"{vlpmethod} {kw['well_type']} {k}")
            assert list(r_rust['regime']) == list(r_py['regime'])

    def test_gas_pvt_z_methods_match(self):
        """The GasPVT Z/viscosity spec gives the same march in Rust and Python."""
        from pyrestoolbox.nodal import nodal
        from pyrestoolbox.gas import GasPVT
        comp = nodal.Completion(tid=2.441, length=5000, tht=80, bht=200)
        pvts = [GasPVT(sg=0.65, zmethod='BNS', cmethod='BNS'),
                GasPVT(sg=0.75, co2=0.1, h2s=0.05, n2=0.02, h2=0.05),
                GasPVT(sg=0.75, co2=0.1, h2s=0.05, n2=0.02),
                GasPVT(sg=0.65, zmethod='HY', cmethod='SUT')]
        for pvt in pvts:
            for method in ('HB', 'WG', 'GRAY', 'BB'):
                for qw, inj in ((0, False), (100, False), (100, True)):
                    kwargs = dict(thp=1000, gas_pvt=pvt, completion=comp, vlpmethod=method,
                                  qg_mscfd=5000, qw_bwpd=qw, wsg=1.0, injection=inj)
                    result_rust = nodal.fbhp(**kwargs)
                    with force_python():
                        result_python = nodal.fbhp(**kwargs)
                    np.testing.assert_allclose(result_rust, result_python, rtol=1e-9,
                                               err_msg=f"{method} {pvt.zmethod} qw={qw} inj={inj}")


# =============================================================================
# Parity harness: broader nodal grid (VLP × THP × rate × geometry)
# =============================================================================
# Prophylactic — catches future one-sided edits between Python and Rust VLP
# implementations. Tolerance is tight; any drift above 1e-4 relative is a
# genuine divergence, not numerical noise. Grid spans representative gas/oil
# operating conditions including both vertical and deviated wellbores.


def _nodal_parity_check_gas(vlpmethod, thp, qg, completion, rtol):
    """Run both Rust and Python fbhp paths and assert agreement."""
    from pyrestoolbox.nodal import nodal
    kwargs = dict(
        thp=thp, completion=completion, vlpmethod=vlpmethod,
        well_type='gas', qg_mscfd=qg * 1000.0, gsg=0.75, cgr=0, qw_bwpd=0,
        api=45, oil_vis=1.0,
    )
    result_rust = nodal.fbhp(**kwargs)
    with force_python():
        result_python = nodal.fbhp(**kwargs)
    np.testing.assert_allclose(
        result_rust, result_python,
        rtol=rtol, atol=1.0,
        err_msg=f"Nodal {vlpmethod} gas parity drift at thp={thp}, qg={qg}",
    )


def _nodal_parity_check_oil(vlpmethod, thp, qt, completion, rtol):
    from pyrestoolbox.nodal import nodal
    from pyrestoolbox.oil import OilPVT
    opvt = OilPVT(api=35, sg_sp=0.65, pb=2500, rsb=500)
    kwargs = dict(
        thp=thp, completion=completion, vlpmethod=vlpmethod,
        well_type='oil', qt_stbpd=qt, oil_pvt=opvt,
        gor=500, wc=0.2, gsg=0.65,
    )
    result_rust = nodal.fbhp(**kwargs)
    with force_python():
        result_python = nodal.fbhp(**kwargs)
    np.testing.assert_allclose(
        result_rust, result_python,
        rtol=rtol, atol=1.0,
        err_msg=f"Nodal {vlpmethod} oil parity drift at thp={thp}, qt={qt}",
    )


def _build_vertical_completion():
    from pyrestoolbox.nodal import nodal
    return nodal.Completion(tid=2.441, length=8000, tht=100, bht=200)


def _build_deviated_completion():
    from pyrestoolbox.nodal import nodal
    segs = [
        nodal.WellSegment(md=4000, id=2.441, deviation=0),
        nodal.WellSegment(md=4000, id=2.441, deviation=45),
    ]
    return nodal.Completion(segments=segs, tht=100, bht=200)


@rust_required
@pytest.mark.parametrize('vlpmethod', ['HB', 'WG', 'GRAY', 'BB'])
@pytest.mark.parametrize('thp,qg', [
    (300, 1.0), (300, 5.0),
    (800, 1.0), (800, 5.0), (800, 15.0),
    (1500, 10.0),
])
def test_nodal_gas_parity_vertical(vlpmethod, thp, qg):
    """Gas-well VLP: Rust ≈ Python across methods × (THP, rate) grid, vertical."""
    comp = _build_vertical_completion()
    _nodal_parity_check_gas(vlpmethod, thp, qg, comp, rtol=RTOL_MEDIUM)


@rust_required
@pytest.mark.parametrize('vlpmethod', ['WG', 'BB'])  # HB and GRAY are vertical-only
@pytest.mark.parametrize('thp,qg', [(500, 3.0), (1200, 8.0)])
def test_nodal_gas_parity_deviated(vlpmethod, thp, qg):
    """Gas-well VLP: Rust ≈ Python on deviated wells (WG/BB only — HB/GRAY are vertical)."""
    comp = _build_deviated_completion()
    _nodal_parity_check_gas(vlpmethod, thp, qg, comp, rtol=RTOL_MEDIUM)


@rust_required
@pytest.mark.parametrize('vlpmethod', ['HB', 'WG', 'GRAY', 'BB'])
@pytest.mark.parametrize('thp,qt', [
    (100, 500), (100, 2000),
    (300, 500), (300, 2000), (300, 5000),
])
def test_nodal_oil_parity_vertical(vlpmethod, thp, qt):
    """Oil-well VLP: Rust ≈ Python across methods × (THP, rate) grid, vertical."""
    comp = _build_vertical_completion()
    _nodal_parity_check_oil(vlpmethod, thp, qt, comp, rtol=RTOL_MEDIUM)


@rust_required
@pytest.mark.parametrize('vlpmethod', ['WG', 'BB'])
@pytest.mark.parametrize('thp,qt', [(200, 1000), (500, 3000)])
def test_nodal_oil_parity_deviated(vlpmethod, thp, qt):
    """Oil-well VLP: Rust ≈ Python on deviated wells (WG/BB only)."""
    comp = _build_deviated_completion()
    _nodal_parity_check_oil(vlpmethod, thp, qt, comp, rtol=RTOL_MEDIUM)


# =============================================================================
# Water phase of the VLP marches: gas-free NaCl brine viscosity chain
# =============================================================================
# The Rust port of brine.viscosity_route.brine_viscosity (IAPWS-2008 x
# Jones-Dole x Kestin pressure factor, NaCl) and the nodal wrapper that feeds
# it from wsg must match Python to 1e-9 relative; the marches that use it must
# too, since nothing else in them differs between the two paths.

RTOL_PARITY = 1e-9


@rust_required
def test_brine_viscosity_nacl_parity_grid():
    from pyrestoolbox import _native
    from pyrestoolbox.brine.viscosity_route import brine_viscosity
    worst = 0.0
    for degf in np.linspace(32.0, 400.0, 12):
        t_k = (degf - 32.0) / 1.8 + 273.15
        for psia in np.linspace(14.7, 14500.0, 12):
            p_mpa = psia * 0.00689476
            for wt in (0.0, 1e-7, 1.0, 5.0, 10.0, 17.5, 25.0):
                m = 1000 * (wt / 100) / (58.4428 * (1 - wt / 100))
                py = brine_viscosity(t_k, p_mpa, m=m)
                rs = _native.brine_viscosity_nacl_rust(t_k, p_mpa, m)
                worst = max(worst, abs(rs / py - 1.0))
    assert worst < RTOL_PARITY, f"brine viscosity parity {worst:.3e}"


@rust_required
def test_vlp_water_viscosity_parity_grid():
    """Nodal wrapper incl. wsg -> molality and the IF97 clamps (P > 100 MPa)."""
    from pyrestoolbox import _native
    from pyrestoolbox.nodal import nodal
    worst = 0.0
    for degf in np.linspace(20.0, 700.0, 12):
        for psia in np.linspace(14.7, 16000.0, 12):
            for wsg in (0.95, 1.0, 1.03, 1.07, 1.12, 1.2, 1.25):
                m = nodal._nacl_molality_from_wsg(wsg)
                py = nodal._water_viscosity(psia, degf, m)
                rs = _native.vlp_water_viscosity_rust(psia, degf, wsg)
                worst = max(worst, abs(rs / py - 1.0))
    assert worst < RTOL_PARITY, f"VLP water viscosity parity {worst:.3e}"


@rust_required
@pytest.mark.parametrize('vlpmethod', ['HB', 'WG', 'GRAY', 'BB'])
@pytest.mark.parametrize('wsg', [1.0, 1.07, 1.2])
def test_nodal_water_phase_parity(vlpmethod, wsg):
    """Gas and oil marches carrying water: Rust == Python to 1e-9."""
    from pyrestoolbox.nodal import nodal
    comp = nodal.Completion(tid=2.441, length=10000, tht=100, bht=300)
    cases = [
        dict(well_type='gas', thp=500, qg_mmscfd=5.0, gsg=0.65, cgr=10,
             qw_bwpd=300, api=45, oil_vis=1.0),
        dict(well_type='oil', thp=200, qt_stbpd=2000, gor=800, wc=0.6,
             gsg=0.65, pb=2500, rsb=500, sgsp=0.65, api=35),
    ]
    for kw in cases:
        kw = dict(kw, completion=comp, vlpmethod=vlpmethod, wsg=wsg)
        result_rust = nodal.fbhp(**kw)
        with force_python():
            result_python = nodal.fbhp(**kw)
        np.testing.assert_allclose(
            result_rust, result_python, rtol=RTOL_PARITY,
            err_msg=f"{vlpmethod} {kw['well_type']} wsg={wsg} parity drift")


# =============================================================================
# Parity harness: broader brine SoreideWhitson grid
# =============================================================================


def _sw_parity_check(pres, temp, ppm, y_CO2, y_H2S, y_N2, sg, rtol):
    """Compare SoreideWhitson Python and Rust paths on a given (P,T,comp) point."""
    from pyrestoolbox.brine import brine
    kwargs = dict(pres=pres, temp=temp, ppm=ppm, y_CO2=y_CO2, y_H2S=y_H2S,
                  y_N2=y_N2, sg=sg, metric=False)
    mix_rust = brine.SoreideWhitson(**kwargs)
    with force_python():
        mix_python = brine.SoreideWhitson(**kwargs)
    # Compare dissolved-gas mole fractions (primary flash output)
    for comp in mix_rust.x:
        np.testing.assert_allclose(
            mix_rust.x[comp], mix_python.x[comp], rtol=rtol, atol=1e-10,
            err_msg=f"SW x[{comp}] drift at P={pres}, T={temp}, ppm={ppm}",
        )
    # Compare water content and total Rs
    np.testing.assert_allclose(
        mix_rust.y_H2O, mix_python.y_H2O, rtol=rtol, atol=1e-10,
        err_msg=f"SW y_H2O drift at P={pres}, T={temp}",
    )
    np.testing.assert_allclose(
        mix_rust.Rs_total, mix_python.Rs_total, rtol=rtol, atol=1e-6,
        err_msg=f"SW Rs_total drift at P={pres}, T={temp}",
    )


@rust_required
@pytest.mark.parametrize('pres,temp', [
    (1000, 150),
    (3000, 200),
    (5000, 275),
    (8000, 300),
])
@pytest.mark.parametrize('ppm', [0, 30000, 100000])
def test_sw_parity_pure_co2(pres, temp, ppm):
    """Pure-CO2 brine flash: Rust ≈ Python across P/T/salinity grid."""
    _sw_parity_check(pres, temp, ppm, y_CO2=1.0, y_H2S=0, y_N2=0, sg=0.65,
                     rtol=RTOL_MEDIUM)


@rust_required
@pytest.mark.parametrize('pres,temp', [(2500, 200), (5000, 250)])
def test_sw_parity_sour_gas(pres, temp):
    """CO2+H2S+N2 mix in brine: Rust ≈ Python across the representative sour-gas case."""
    _sw_parity_check(pres, temp, ppm=50000, y_CO2=0.15, y_H2S=0.05, y_N2=0.03,
                     sg=0.75, rtol=RTOL_MEDIUM)


@rust_required
@pytest.mark.parametrize('pres,temp', [(1500, 180), (4000, 250)])
def test_sw_parity_natural_gas_only(pres, temp):
    """Pure natural gas in brine (HC-only): Rust ≈ Python."""
    _sw_parity_check(pres, temp, ppm=20000, y_CO2=0, y_H2S=0, y_N2=0,
                     sg=0.65, rtol=RTOL_MEDIUM)


@rust_required
@pytest.mark.parametrize('framework', ['default', 'sw_original'])
def test_sw_framework_not_downgraded(framework):
    """Each framework must deliver its own answer whether or not Rust is in play.

    Rust implements 'default' (S&W water alpha, procedure-1 kij_AQ + embedded
    delta_kij in the aqueous phase, kij_NA in the vapour). 'sw_original' has no
    Rust implementation and takes the Python path. Either way, with Rust
    available a framework must (a) match its own forced-Python result, which is
    a parity check where Rust implements it and a no-downgrade check where it
    does not, and (b) differ from the other framework on a saline point where
    the framework choice matters.
    """
    from pyrestoolbox.brine import brine
    kwargs = dict(pres=3000, temp=200, ppm=50000, y_CO2=1.0, y_H2S=0, y_N2=0,
                  sg=0.65, metric=False)
    mix_rust = brine.SoreideWhitson(framework=framework, **kwargs)
    with force_python():
        mix_python = brine.SoreideWhitson(framework=framework, **kwargs)
    # (a) Rust-available path must not downgrade: equals forced-Python path.
    np.testing.assert_allclose(
        mix_rust.Rs_total, mix_python.Rs_total, rtol=RTOL_MEDIUM, atol=1e-6,
        err_msg=f"framework={framework} silently downgraded on Rust path",
    )
    # (b) The framework choice must actually change the answer.
    other = 'sw_original' if framework == 'default' else 'default'
    mix_other = brine.SoreideWhitson(framework=other, **kwargs)
    assert abs(mix_rust.Rs_total - mix_other.Rs_total) > 1e-4, (
        f"framework={framework} produced the {other!r} result, gate ineffective"
    )


# =============================================================================
# DCA module: Hyperbolic fitting equivalence
# =============================================================================

@rust_required
class TestDCAEquivalence:

    def test_fit_decline(self):
        import pyrestoolbox.dca as dca
        t = np.arange(1, 37, dtype=float)
        q = 1000 * (1 + 0.8 * 0.05 * t) ** (-1 / 0.8) + np.random.RandomState(42).normal(0, 10, len(t))
        result_rust = dca.fit_decline(t, q, method='hyperbolic')
        with force_python():
            result_python = dca.fit_decline(t, q, method='hyperbolic')
        np.testing.assert_allclose(result_rust.qi, result_python.qi, rtol=RTOL_LOOSE,
                                   err_msg="DCA qi mismatch")
        np.testing.assert_allclose(result_rust.di, result_python.di, rtol=RTOL_LOOSE,
                                   err_msg="DCA di mismatch")
        np.testing.assert_allclose(result_rust.b, result_python.b, atol=0.05,
                                   err_msg="DCA b mismatch")


# =============================================================================
# Brine module: CO2 solubility equivalence
# =============================================================================

@rust_required
class TestBrineCO2Equivalence:

    def test_co2_solubility(self):
        from pyrestoolbox.brine import brine

        # Rust-accelerated construction
        mix_rust = brine.CO2_Brine_Mixture(pres=5000, temp=275, ppm=30000, metric=False)

        with force_python():
            mix_python = brine.CO2_Brine_Mixture(pres=5000, temp=275, ppm=30000, metric=False)

        # Compare xCO2 and Rs
        np.testing.assert_allclose(mix_rust.x[0], mix_python.x[0], rtol=RTOL_TIGHT,
                                   err_msg="CO2 xCO2 mismatch")
        np.testing.assert_allclose(mix_rust.Rs, mix_python.Rs, rtol=RTOL_TIGHT,
                                   err_msg="CO2 Rs mismatch")


    def test_co2_liquid_root_region(self):
        """Both paths must agree where the CO2-rich phase settles on liquid CO2."""
        from pyrestoolbox.brine import brine

        for pres, temp in [(50, 12), (60, 20), (72.2, 32.35)]:
            mix_rust = brine.CO2_Brine_Mixture(pres=pres, temp=temp, ppm=0, metric=True)
            with force_python():
                mix_python = brine.CO2_Brine_Mixture(pres=pres, temp=temp, ppm=0, metric=True)
            assert mix_rust.CO2_sat == mix_python.CO2_sat, \
                f"Root class differs at {pres} bar / {temp} degC"
            np.testing.assert_allclose(
                mix_rust.y[1], mix_python.y[1], rtol=RTOL_TIGHT,
                err_msg=f"Gas water content mismatch at {pres} bar / {temp} degC")
            np.testing.assert_allclose(
                mix_rust.MolarVol, mix_python.MolarVol, rtol=RTOL_TIGHT,
                err_msg=f"Molar volume mismatch at {pres} bar / {temp} degC")


# =============================================================================

if __name__ == '__main__':
    pytest.main([__file__, '-v'])
