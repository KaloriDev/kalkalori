# SPDX-License-Identifier: GPL-3.0-only
"""Synthetic short-bank qualification, normalization and preserved boundaries."""
from dataclasses import replace
from math import hypot, pi
import pytest
from core.geometry import BareTube, CircularFinnedTube, TubeBundle
from core.pressure_drop import (FinnedTubePressureDropRequest,
    evaluate_finned_tube_pressure_drop, calculate_finned_tube_bank_hydraulics,
    calculate_finned_tube_pressure_drop)
from core.properties.common import FluidTransportProperties

GAS = FluidTransportProperties(rho=1.12, mu=1.91e-5, k=.028, cp=1020.)


def bank(rows=4, taper=False, layout='staggered'):
    tube = BareTube(.020, .025, 1.7, 1.6, 42.)
    fin = CircularFinnedTube(core_tube=tube, fin_k=160., D_root=.025, D_fin=.051,
        fin_pitch=.004, fin_thickness_root=.0007, fin_thickness_tip=.0003 if taper else .0007)
    return TubeBundle(fin, rows, 8, .063, .056, layout, 1)


def independent_reference(b, mass=4.):
    t=b.tube; d,D,s,tr,tt=t.D_root,t.D_fin,t.fin_pitch,t.fin_thickness_root,t.fin_thickness_tip_effective
    h=(D-d)/2
    # Integrals of r*t(r), inclined annular faces and periodic projected metal.
    metal=pi*d*d*s/4+2*pi*((d/2)*h*(tr+tt)/2+h*h*(tr+2*tt)/6)
    surface=pi*d*(s-tr)+pi/2*(D*D-d*d)*hypot(1.,(tr-tt)/(D-d))+pi*D*tt
    cell=b.pitch_transverse*b.pitch_longitudinal*s
    de=4*(cell-metal)/surface
    af=(b.pitch_transverse-d)*s-(D-d)*(tr+tt)/2
    ad=2*((hypot(b.pitch_longitudinal,b.pitch_transverse/2)-d)*s-(D-d)*(tr+tt)/2)
    area=b.n_tubes_per_row*t.length_effective*af/s
    velocity=mass/(GAS.rho*area);Re=mass/area*de/GAS.mu
    xi=(.43+17.7/Re**.3)*(surface/af)**(-.8)*(ad/af)**.3
    per_row=xi*b.pitch_longitudinal/de*GAS.rho*velocity**2/2
    return dict(dp=b.n_rows*per_row,per_row=per_row,xi=xi,de=de,Re=Re)


@pytest.mark.parametrize('rows',[2,3,4,5,7,11])
@pytest.mark.parametrize('taper',[False,True])
def test_short_row_normalization_once_and_unchanged_large_bank_arithmetic(rows,taper):
    b=bank(rows,taper);expected=independent_reference(b)
    result=calculate_finned_tube_pressure_drop(4.,b,GAS,provider='auto',allow_engineering_estimates=True)
    assert result.dp_drag == pytest.approx(expected['dp'],rel=3e-14)
    assert result.dp_row == pytest.approx(expected['per_row'],rel=3e-14)
    assert result.coefficient == pytest.approx(expected['xi'],rel=3e-14)
    assert 2*result.dp_drag*expected['de']/(rows*b.pitch_longitudinal*GAS.rho*result.reference_velocity**2) == pytest.approx(result.coefficient,rel=3e-14)
    assert result.diagnostics['row_correction'] == 1.
    if rows<5:
        assert result.method.endswith('_short_bank')
        assert result.diagnostics['row_correction_source_equation_closed'] is False
        assert result.diagnostics['row_evidence_classification']=='SOURCE_REPORTED_ENGINEERING_APPROXIMATION'
    else:
        assert result.diagnostics['row_status']=='BASE_EQUATION_NR_GE_5'
        assert not result.method.endswith('_short_bank')


@pytest.mark.parametrize('selector',['auto','genic2006_staggered'])
@pytest.mark.parametrize('rows',[2,3,4])
def test_qualification_requires_authorization_and_strict_source_still_rejects(rows,selector):
    with pytest.raises(ValueError,match='allow_engineering_estimates'):
        calculate_finned_tube_pressure_drop(4.,bank(rows),GAS,provider=selector)
    with pytest.raises(ValueError,match='strict source-domain'):
        calculate_finned_tube_pressure_drop(4.,bank(rows),GAS,provider=selector,
            allow_engineering_estimates=True,strict_source_domain=True)


def test_one_row_and_short_explicit_inline_remain_unsupported():
    with pytest.raises(ValueError,match='C_Nr'):
        calculate_finned_tube_pressure_drop(4.,bank(1),GAS,provider='auto',allow_engineering_estimates=True)
    with pytest.raises(ValueError,match='C_Nr'):
        calculate_finned_tube_pressure_drop(4.,bank(4,layout='inline'),GAS,provider='genic2006_inline',allow_engineering_estimates=True)
    b=bank(4,layout='inline')
    automatic=calculate_finned_tube_pressure_drop(4.,b,GAS,provider='auto')
    explicit=calculate_finned_tube_pressure_drop(4.,b,GAS,provider='frass_inline_solid_fin_191')
    assert automatic.method==explicit.method=='frass_inline_solid_fin_191'
    assert automatic.dp_drag==explicit.dp_drag


@pytest.mark.parametrize('mass',[.001,10000.])
@pytest.mark.parametrize('selector',['auto','genic2006_staggered'])
def test_short_banks_cannot_use_out_of_range_reynolds(mass,selector):
    with pytest.raises(ValueError,match='Re_de'):
        calculate_finned_tube_pressure_drop(mass,bank(),GAS,provider=selector,allow_engineering_estimates=True)


def test_invalid_dense_geometry_and_taper_permissions_remain_independent():
    with pytest.raises(ValueError,match='Rd>=1'):
        calculate_finned_tube_pressure_drop(4.,replace(bank(),pitch_transverse=.085,pitch_longitudinal=.03),GAS,
            provider='auto',allow_engineering_estimates=True)
    with pytest.raises(ValueError,match='constant-thickness'):
        calculate_finned_tube_pressure_drop(4.,bank(taper=True),GAS,provider='genic2006_staggered',allow_engineering_estimates=True)


@pytest.mark.parametrize('selector',['auto','genic2006_staggered'])
def test_changing_mass_does_not_acquire_short_bank_support(selector):
    with pytest.raises(ValueError,match='constant.*mass flow|constant dry gas'):
        calculate_finned_tube_bank_hydraulics(4.,bank(),inlet_props=GAS,
            m_dot_inlet=4.1,m_dot_outlet=3.9,pressure_drop_provider=selector,allow_engineering_estimates=True)


def test_native_adapter_retains_pressure_scope_and_short_row_provenance():
    b=bank();r=calculate_finned_tube_bank_hydraulics(4.,b,inlet_props=replace(GAS,rho=1.),
        midpoint_props=GAS,outlet_props=replace(GAS,rho=1.3),temperature_in=460.,temperature_out=360.,
        pressure_drop_provider='auto',allow_engineering_estimates=True)
    assert r.dp_acceleration==pytest.approx((4./b.frontal_flow_area)**2*(1/1.3-1.))
    assert r.dp_total==r.dp_drag+r.dp_acceleration
    assert r.selection_metadata['engineering_estimate'] is True
    assert r.selection_metadata['row_correction']==1.
    assert r.selection_metadata['row_correction_source_equation_closed'] is False
