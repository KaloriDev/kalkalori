# SPDX-License-Identifier: GPL-3.0-only
"""Wet hydraulic refreshes must retain the caller's policy; synthetic inputs."""
from dataclasses import replace

import pytest

from core import BulkMeanAnalogyWetCoilProvider, WetCoilSolverOptions
from core.heat_transfer import OutsideProviderPolicy
from core.models.bare_tube import BareTubeHeatExchanger
from core.tests.wet_coil_public_test import context as wet_context, specs
from core.phase_change import wet_coil_integration as native
from core.phase_change import legacy_wet_coil_integration as legacy


OPTIONS = WetCoilSolverOptions(timeout_s=None)


def context(*, authorized=True, strict=False, W=0.004):
    base, inside, outside = wet_context(finned=True, W=W)
    core = replace(base.bundle.tube.core_tube, length_total=0.3, length_effective=0.3)
    bundle = replace(base.bundle, tube=replace(
        base.bundle.tube, core_tube=core, fin_thickness_tip=0.00025))
    hx = BareTubeHeatExchanger(
        bundle,
        outside_provider_policy=OutsideProviderPolicy(allow_engineering_estimates=authorized),
        strict_source_domain=strict,
    )
    return hx, inside, outside


@pytest.mark.parametrize("provider", [None, BulkMeanAnalogyWetCoilProvider()], ids=["native", "legacy"])
def test_authorized_tapered_hydraulics_survive_auto_dry_simulation(provider):
    hx, inside, outside = context()
    result = hx.simulate(inside, outside, surface_margin=0.1,
        wet_coil_provider=provider, wet_solver_options=OPTIONS)
    assert not result.outside_phase_change.active
    assert result.surface_margin == 0.1
    assert result.outside_tube_bank_hydraulic.metadata.method == "genic2006_staggered_tapered"
    assert any(w.code == "genic2006_linear_taper_geometry_extension" for w in result.warnings)
    assert hx.outside_provider_policy.allow_engineering_estimates
    assert not hx.outside_provider_policy.allow_unresolved_pressure_scope


@pytest.mark.parametrize("provider,module", [
    (None, native), (BulkMeanAnalogyWetCoilProvider(), legacy),
], ids=["native", "legacy"])
@pytest.mark.parametrize("authorized", [False, True])
def test_condensing_refresh_preserves_the_exact_caller_policy(provider, module, authorized, monkeypatch):
    hx, inside, outside = context(W=0.016, authorized=authorized)
    calls = []
    original = module.evaluate_outside_hydraulics
    def capture(**kwargs):
        calls.append(kwargs.get("outside_provider_policy"))
        return original(**kwargs)
    monkeypatch.setattr(module, "evaluate_outside_hydraulics", capture)
    result = hx.simulate(inside, outside, wet_coil_provider=provider,
        finned_pressure_drop_provider="robinson_briggs_1966", wet_solver_options=OPTIONS)
    assert result.outside_phase_change.active
    assert result.outside_condensate_mass_flow > 0
    assert calls and all(policy is hx.outside_provider_policy for policy in calls)


@pytest.mark.parametrize("W,selector", [
    (0.004, "auto"), (0.016, "robinson_briggs_1966"),
], ids=["auto_dry", "condensing"])
def test_rating_and_nested_installed_simulation_keep_authorization(W, selector, monkeypatch):
    hx, inside, outside = context(W=W)
    forward = hx.simulate(inside, outside, surface_margin=0.1,
        finned_pressure_drop_provider=selector, wet_solver_options=OPTIONS)
    calls = []
    original = native.evaluate_outside_hydraulics
    def capture(**kwargs):
        calls.append(kwargs.get("outside_provider_policy"))
        return original(**kwargs)
    monkeypatch.setattr(native, "evaluate_outside_hydraulics", capture)
    result = hx.rate(*specs(inside, outside, forward.T_out_outside), include_simulation=True,
        finned_pressure_drop_provider=selector, wet_solver_options=OPTIONS)
    assert result.simulation is not None
    assert len(calls) >= 2 and all(policy is hx.outside_provider_policy for policy in calls)
    assert result.outside_tube_bank_hydraulic.metadata.method == forward.outside_tube_bank_hydraulic.metadata.method
    assert result.simulation.outside_tube_bank_hydraulic.metadata.method == forward.outside_tube_bank_hydraulic.metadata.method


@pytest.mark.parametrize("provider", [None, BulkMeanAnalogyWetCoilProvider()], ids=["native", "legacy"])
@pytest.mark.parametrize("strict", [False, True])
def test_authorization_and_strict_source_vetoes_remain_effective(provider, strict):
    hx, inside, outside = context(authorized=strict, strict=strict)
    with pytest.raises(ValueError, match="not source-validated" if strict else "allow_engineering_estimates=True"):
        hx.simulate(inside, outside, wet_coil_provider=provider, wet_solver_options=OPTIONS)


@pytest.mark.parametrize("provider", [None, BulkMeanAnalogyWetCoilProvider()], ids=["native", "legacy"])
def test_auto_still_rejects_variable_mass_hydraulic_scope(provider):
    hx, inside, outside = context(W=0.016)
    with pytest.raises(ValueError, match="variable-mass hydraulic scope is not source-closed"):
        hx.simulate(inside, outside, wet_coil_provider=provider, wet_solver_options=OPTIONS)


def test_public_default_policy_remains_restrictive():
    hx, _, _ = context()
    default = BareTubeHeatExchanger(hx.bundle)
    assert not default.outside_provider_policy.allow_engineering_estimates
    assert not default.outside_provider_policy.allow_unresolved_pressure_scope
