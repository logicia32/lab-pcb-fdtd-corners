"""Smoke and sanity checks for the FDTD core.

These tests do not pretend to validate the simulator against a peer-reviewed
analytical solution; they only confirm that the basic building blocks behave
the way the article and the README describe them. The point is to catch
obvious regressions before someone runs ``scripts/run_corners.py`` and gets a
silently wrong picture.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from src.fdtd import C0, Fields, Grid, PEC, Simulation, make_absorbing_sigma
from src.geometry import trace_mask
from src.source import gaussian_pulse, make_line_source


def test_grid_courant_dt_is_positive_and_under_inverse_speed():
    grid = Grid(nx=120, ny=80, dx=0.0001, dy=0.0001)
    dt = grid.courant_dt()
    assert dt > 0.0
    upper = 1.0 / (C0 * np.sqrt(1.0 / grid.dx**2 + 1.0 / grid.dy**2))
    assert dt < upper, "Time step must respect the CFL upper bound"


def test_fields_zeros_have_correct_shapes():
    grid = Grid(nx=64, ny=32, dx=0.0001, dy=0.0001)
    fields = Fields.zeros(grid)
    assert fields.ez.shape == (64, 32)
    assert fields.hx.shape == (64, 31)
    assert fields.hy.shape == (63, 32)
    assert np.all(fields.ez == 0.0)


def test_simulation_step_does_not_produce_nan():
    grid = Grid(nx=80, ny=48, dx=0.0001, dy=0.0001)
    fields = Fields.zeros(grid)
    pec = PEC(mask=np.zeros(grid.shape, dtype=bool))
    sigma = make_absorbing_sigma(grid, thickness=10, sigma_max=2.0)
    dt = grid.courant_dt()
    src = make_line_source(ix_start=10, iy=grid.ny // 2, centre_step=20, width_steps=8)
    sim = Simulation(grid=grid, fields=fields, pec=pec, sigma=sigma, dt=dt, source_fn=src)
    sim.run(60)
    assert np.all(np.isfinite(fields.ez))
    assert np.abs(fields.ez).max() > 0.0, "Excitation should produce a non-trivial field"


def test_pec_mask_holds_ez_at_zero():
    grid = Grid(nx=40, ny=30, dx=0.0001, dy=0.0001)
    fields = Fields.zeros(grid)
    mask = np.zeros(grid.shape, dtype=bool)
    mask[10:20, 5:15] = True
    pec = PEC(mask=mask)
    sigma = make_absorbing_sigma(grid, thickness=5)
    dt = grid.courant_dt()
    src = gaussian_pulse(centre_step=10, width_steps=4, amplitude=10.0)
    sim = Simulation(grid=grid, fields=fields, pec=pec, sigma=sigma, dt=dt, source_fn=src)
    sim.run(40)
    assert np.all(fields.ez[mask] == 0.0), "PEC cells must stay at exactly zero"


@pytest.mark.parametrize("style", ["sharp90", "miter45", "round"])
def test_trace_mask_is_nonempty_and_bounded(style):
    grid = Grid(nx=200, ny=120, dx=0.0001, dy=0.0001)
    mask = trace_mask(grid, style, trace_width_cells=8)
    assert mask.dtype == np.bool_
    assert mask.shape == grid.shape
    assert mask.sum() > 0, f"{style} trace should contain at least one cell"
    nx, ny = grid.shape
    assert mask[: nx // 4, ny // 2 - 6 : ny // 2 + 7].any(), "Trace should reach the left edge"
    assert mask[nx // 2 - 6 : nx // 2 + 7, : ny // 4].any(), "Trace should reach the bottom edge"


def test_absorbing_sigma_grows_toward_edges():
    grid = Grid(nx=80, ny=60, dx=0.0001, dy=0.0001)
    sigma = make_absorbing_sigma(grid, thickness=15, sigma_max=4.0)
    interior = sigma[grid.nx // 2, grid.ny // 2]
    border = sigma[0, grid.ny // 2]
    assert interior == 0.0
    assert border > 0.0
    assert border == pytest.approx(4.0, rel=1e-6)
