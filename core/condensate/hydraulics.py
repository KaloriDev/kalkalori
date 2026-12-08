# SPDX-License-Identifier: GPL-3.0-only
"""Qualified wet-pressure scenarios; native dry-reference results are immutable."""
from math import isclose
from .types import MechanismEstimate


def wet_hydraulic_scenario(state, geometry, options, film=None):
    """Replace only a resolved irreversible component, never complete static dp.

    Fixed-K area sensitivity: dp_new/dp_old=(1-beta)^-2.
    Fully developed laminar parallel plates at fixed flow: (1-beta)^-3;
    the pressure reference must already represent that ideal channel.
    The interfacial shear is its wall friction, not another additive loss.
    """
    native = state.pressure.native_total if state.pressure is not None else state.native_pressure_total
    values = dict(native_pressure_total=native, dry_irreversible=None,
        original_acceleration=None, additional_irreversible=None, corrected_pressure=None,
        projected_blockage=options.projected_blockage)
    if options.model == 'disabled':
        return MechanismEstimate('DISABLED', values)
    if state.pressure is None:
        return MechanismEstimate('UNASSESSED', values, limitations=('PRESSURE_DECOMPOSITION_UNSUPPORTED',))
    reference = state.pressure
    values.update(dry_irreversible=reference.irreversible,
                  original_acceleration=reference.acceleration,
                  original_gas_gravity=reference.gas_gravity,
                  original_other_static=reference.other_static, pressure_scope=reference.scope)
    assumptions = [options.provenance] if options.provenance else []
    if options.model == 'additional_loss':
        new_loss = reference.irreversible+options.explicit_additional_loss
    else:
        blockage = options.projected_blockage
        if options.uniform_two_sided_film:
            if not geometry.supports_uniform_gap or geometry.clear_gap is None:
                return MechanismEstimate('UNASSESSED', values, limitations=('UNIFORM_TWO_SIDED_GAP_NOT_RESOLVED',))
            thickness = None if film is None else film.values.get('thickness')
            if thickness is None:
                return MechanismEstimate('UNASSESSED', values, limitations=('FILM_THICKNESS_UNASSESSED',))
            blockage = 2*thickness/geometry.clear_gap
            assumptions.append('all affected passages assigned the local outlet thickness on both faces')
        if blockage is None:
            return MechanismEstimate('UNASSESSED', values, limitations=('PROJECTED_BLOCKAGE_NOT_SPECIFIED',))
        if not 0 <= blockage < 1:
            return MechanismEstimate('PASSAGE_CLOSED', values)
        values.update(projected_blockage=blockage, open_fraction=1-blockage)
        if options.model == 'fixed_resistance_area':
            new_loss = reference.irreversible/(1-blockage)**2
            assumptions.append('same bank resistance coefficient held fixed as projected flow area changes')
        else:
            gap, length = geometry.clear_gap, options.channel_length
            if (reference.scope != 'ideal_parallel_channel' or geometry.family != 'ideal_parallel_channel'
                    or not geometry.supports_uniform_gap or gap is None or length is None):
                return MechanismEstimate('UNASSESSED', values, limitations=('IDEAL_CHANNEL_REPLACEMENT_NOT_APPLICABLE_TO_BANK',))
            predicted_dry = 12*state.gas_viscosity*length*state.reference_velocity/gap**2
            if not isclose(predicted_dry, reference.irreversible, rel_tol=1e-8, abs_tol=1e-12):
                return MechanismEstimate('UNASSESSED', values, limitations=('CHANNEL_DRY_REFERENCE_DOES_NOT_MATCH',))
            reynolds = state.gas_density*state.reference_velocity*2*gap/state.gas_viscosity
            values['channel_Re'] = reynolds
            # A declared conservative eligibility screen, not a universal
            # parallel-channel transition law; interface motion is still omitted.
            if reynolds > 1000:
                return MechanismEstimate('UNASSESSED', values, limitations=('LAMINAR_CHANNEL_ELIGIBILITY_EXCEEDED',))
            new_loss = reference.irreversible/(1-blockage)**3
            assumptions.append('smooth stationary-interface wide laminar channel; its shear is already included')
    increment = new_loss-reference.irreversible
    values.update(corrected_irreversible=new_loss, additional_irreversible=increment,
        corrected_pressure=new_loss+reference.acceleration+reference.gas_gravity+reference.other_static)
    return MechanismEstimate('QUALIFIED_ENGINEERING_SCENARIO', values, tuple(assumptions),
        ('no universal wet-pressure correlation; acceleration/elevation scopes preserved',))
