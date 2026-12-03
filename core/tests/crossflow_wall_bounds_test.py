"""Independent stream integration for the uniform-source wall criterion."""
import numpy as np
import pytest
from scipy.integrate import solve_ivp, simpson
from core.phase_change.bulk_mean_closure import (
    uniform_source_bulk_means, outside_crossflow_wall_samples,
)


@pytest.mark.parametrize('g,h,c,L,b', [
    (800.,200.,300.,0.,.7), (800.,200.,300.,2000.,.7),
    (2500.,500.,500.,20000.,.98), (50.,600.,200.,4000.,.4)])
def test_corner_bounds_and_mean_against_independent_local_field(g,h,c,L,b):
    # Integrate each unmixed coolant path and then the mixed gas equation.
    # No production temperature-field formula enters this numerical oracle.
    y = np.linspace(0,1,101)
    def coolant(gas):
        return solve_ivp(lambda z,t: [(g*(gas-t[0])+b*L)/c],
            (0,1),[290.],rtol=2e-11,atol=2e-11,dense_output=True).sol(y)[0]
    def gas_derivative(x,t):
        tc = coolant(t[0])
        return [(-g*simpson(t[0]-tc,x=y)+(1-b)*L)/h]
    x = np.linspace(0,1,101)
    gas = solve_ivp(gas_derivative,(0,1),[360.],rtol=2e-11,atol=2e-11,
                    dense_output=True).sol(x)[0]
    tc = np.array([coolant(t) for t in gas])
    wall = (1-b)*gas[:,None]+b*tc+b*(1-b)*L/g
    samples = outside_crossflow_wall_samples(UA=g,C_gas=h,C_other=c,
        T_gas_in=360.,T_other_in=290.,gas_film_fraction=b,Q_latent=L)
    assert min(s[2] for s in samples) == pytest.approx(wall.min(),abs=2e-6)
    assert max(s[2] for s in samples) == pytest.approx(wall.max(),abs=2e-6)
    transport=uniform_source_bulk_means(UA=g,C_gas=h,C_other=c,
        T_gas_in=360.,T_other_in=290.,gas_film_fraction=b,Q_latent=L,
        flow_arrangement='crossflow')
    mean=(1-b)*transport.gas_temperature+b*transport.other_temperature+b*(1-b)*L/g
    assert mean == pytest.approx(simpson(simpson(wall,x=y,axis=1),x=x),abs=2e-6)
    assert min(s[2] for s in samples) <= mean <= max(s[2] for s in samples)
    if g == 2500.:
        # A representative opposite-stream mean is not an extremum: the
        # area mean lies outside both old proxy temperatures in this case.
        tgo=360-(transport.heat_total-L)/h
        tco=290+transport.heat_total/c
        proxy=[(1-b)*t+b*(290+tco)/2+b*(1-b)*L/g for t in (360,tgo)]
        assert mean > max(proxy)+1
