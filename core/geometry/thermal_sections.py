# SPDX-License-Identifier: GPL-3.0-only
"""Physical longitudinal modules; no thermal UA or serial-flow division."""
from dataclasses import dataclass, fields
from math import isclose

from core.geometry.bundle import TubeBundle, RowParityMode
from core.geometry.lattice import LayoutClass


@dataclass(frozen=True)
class _SectionBundle(TubeBundle):
    row_offset: int = 0

    @property
    def n_tubes_per_row_odd(self):
        return (super().n_tubes_per_row_even if self.row_offset % 2
                else super().n_tubes_per_row_odd)

    @property
    def n_tubes_per_row_even(self):
        return (super().n_tubes_per_row_odd if self.row_offset % 2
                else super().n_tubes_per_row_even)

    @property
    def tube_center_coordinates(self):
        phases = tuple(self.row_offset + j for j in range(self.n_rows))
        counts = tuple(self.n_tubes_per_row_odd if j % 2 == 0
                       else self.n_tubes_per_row_even for j in range(self.n_rows))
        return self.tube_bank_lattice.coordinates(
            pitch_transverse=self.pitch_transverse,
            pitch_longitudinal=self.pitch_longitudinal,
            row_counts=counts, row_phases=phases)


def physical_thermal_sections(bundle):
    """Partition only where the existing circuit specifies physical modules.

    Fractional row counts have no authoritative physical allocation. Common
    sheets and custom lattices need their own partition contract. Unequal tube
    populations from CONTINUOUS row parity are retained, including the existing
    section-local effective parallel-tube circuit approximation.
    """
    n = bundle.n_sections_longitudinal
    if not bundle.rows_partition_is_exact:
        raise ValueError("Wet section topology requires an exact physical row partition; no row map is supplied.")
    if bundle.continuous_fin_geometry is not None or bundle.tube_bank_lattice.layout_class == LayoutClass.SHIFTED:
        raise ValueError("Wet section topology has no partition contract for common sheets or SHIFTED lattices.")
    values = {f.name: getattr(bundle, f.name) for f in fields(TubeBundle) if f.init}
    values.update(n_rows=bundle.n_rows // n,
                  n_passes_tube=bundle.n_passes_transverse_resolved,
                  n_passes_transverse=None, flow_arrangement="crossflow")
    sections = tuple(_SectionBundle(**values, row_offset=(
        j * values['n_rows'] if bundle.row_parity_mode == RowParityMode.CONTINUOUS else 0))
        for j in range(n))
    if sum(s.n_tubes_total for s in sections) != bundle.n_tubes_total:
        raise ValueError("Physical section tube populations do not conserve the installed bank.")
    for name in ('total_inner_area', 'total_outer_area', 'total_fin_area'):
        if not isclose(sum(getattr(s, name) for s in sections), getattr(bundle, name), rel_tol=1e-12, abs_tol=1e-12):
            raise ValueError(f"Physical section partition does not conserve {name}.")
    return sections
