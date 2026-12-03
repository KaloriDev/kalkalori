# SPDX-License-Identifier: GPL-3.0-only
"""Bounded exact property reuse, enabled only within section operations.

No rounded states, interpolation, process-global memoization or backend change.
ContextVar isolation also keeps concurrent solves and nested inverses separate.
"""
from contextvars import ContextVar
from functools import wraps

_active = ContextVar('section_exact_property_cache', default=None)


class _PropertyCache:
    def __init__(self):
        self.values, self.gas_states = {}, {}

    def get(self, key, evaluate):
        if key not in self.values:
            if len(self.values) >= 32768:
                self.values.clear()
            self.values[key] = evaluate()
        return self.values[key]

    def gas_transport(self, provider, T, p):
        from math import isfinite
        from core.properties.common import FluidTransportProperties
        if not (isfinite(T) and T > 0 and isfinite(p) and p > 0):
            raise ValueError('Gas temperature and pressure must be positive and finite.')
        composition = tuple(provider.mole_fractions.items())
        key = ('gas', composition, provider.spec.backend, provider.spec.imposed_phase)
        def evaluate():
            import CoolProp.CoolProp as CP
            if key not in self.gas_states:
                if len(self.gas_states) >= 128:
                    self.gas_states.clear()
                state = CP.AbstractState(provider.spec.backend, '&'.join(k for k,v in composition))
                state.set_mole_fractions([v for k,v in composition])
                state.specify_phase(CP.iphase_gas)
                self.gas_states[key] = state
            state = self.gas_states[key]
            state.update(CP.PT_INPUTS, p, T)
            return FluidTransportProperties(rho=state.rhomass(), mu=state.viscosity(),
                k=state.conductivity(), cp=state.cpmass())
        return self.get((key, T, p), evaluate)


def section_property_scope(function):
    @wraps(function)
    def wrapped(*args, **kwargs):
        if _active.get() is not None:
            return function(*args, **kwargs)
        token = _active.set(_PropertyCache())
        try:
            return function(*args, **kwargs)
        finally:
            _active.reset(token)
    return wrapped


def exact_water_cache(function):
    @wraps(function)
    def wrapped(*args, **kwargs):
        cache = _active.get()
        if cache is None:
            return function(*args, **kwargs)
        key = (function.__name__, args, tuple(sorted(kwargs.items())))
        return cache.get(key, lambda: function(*args, **kwargs))
    return wrapped


def scoped_gas_transport(provider, T, p):
    cache = _active.get()
    if cache is not None and provider.spec.backend == 'HEOS' and provider.spec.imposed_phase == 'gas':
        return cache.gas_transport(provider, T, p)
    return None
