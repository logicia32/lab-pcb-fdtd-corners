"""Trace shapes for the three corner styles we want to compare."""

from __future__ import annotations

import numpy as np

from .fdtd import PEC, Grid


def _draw_segment(
    mask: np.ndarray,
    x0: int,
    y0: int,
    x1: int,
    y1: int,
    width: int,
) -> None:
    """Mark a straight horizontal or vertical segment on the mask."""
    if x0 == x1:
        ys = sorted([y0, y1])
        mask[x0 - width // 2 : x0 + width // 2 + 1, ys[0] : ys[1] + 1] = True
    elif y0 == y1:
        xs = sorted([x0, x1])
        mask[xs[0] : xs[1] + 1, y0 - width // 2 : y0 + width // 2 + 1] = True
    else:
        raise ValueError("Only horizontal or vertical segments are supported")


def trace_mask(grid: Grid, style: str, trace_width_cells: int = 8) -> np.ndarray:
    """Return a boolean mask for the surrounding ground/return plus the trace.

    The trace runs from the left edge, turns once near the centre, and exits
    through the bottom edge. The three styles are:

    - ``"sharp90"``: a single right-angle corner
    - ``"miter45"``: the corner cut by a 45 degree chamfer
    - ``"round"``: a quarter-circle of radius equal to the trace width

    The mask returned here is for the *background metal* (which we treat as a
    grounded conductor / Perfect Electric Conductor in the FDTD sense) *minus*
    the trace itself. We want the wave to be guided along the open trace.
    Actually we model the problem the other way around for simplicity: only
    the trace is dielectric (free space), the surroundings absorb to limit
    radiation. So this function returns a mask that marks the *trace path*,
    and the caller decides what to do with it.
    """

    nx, ny = grid.shape
    mask = np.zeros((nx, ny), dtype=bool)
    cx, cy = nx // 2, ny // 2
    w = trace_width_cells

    if style == "sharp90":
        _draw_segment(mask, 0, cy, cx, cy, w)
        _draw_segment(mask, cx, cy, cx, 0, w)
        return mask

    if style == "miter45":
        offset = w * 2
        _draw_segment(mask, 0, cy, cx - offset, cy, w)
        for k in range(offset + 1):
            xs = cx - offset + k
            ys = cy - k
            mask[
                xs - w // 2 : xs + w // 2 + 1,
                ys - w // 2 : ys + w // 2 + 1,
            ] = True
        _draw_segment(mask, cx, cy - offset, cx, 0, w)
        return mask

    if style == "round":
        radius = w * 3
        _draw_segment(mask, 0, cy, cx - radius, cy, w)
        _draw_segment(mask, cx, cy - radius, cx, 0, w)
        centre_x, centre_y = cx - radius, cy - radius
        for i in range(nx):
            for j in range(ny):
                dx2 = (i - centre_x) ** 2
                dy2 = (j - centre_y) ** 2
                r2 = dx2 + dy2
                in_band = (radius - w // 2) ** 2 <= r2 <= (radius + w // 2) ** 2
                in_quadrant = i >= centre_x and j >= centre_y
                if in_band and in_quadrant:
                    mask[i, j] = True
        return mask

    raise ValueError(f"unknown corner style: {style}")


def conductor_walls(grid: Grid, trace: np.ndarray, gap: int = 2) -> PEC:
    """Build a PEC mask that lives next to the trace, like return path walls."""

    nx, ny = grid.shape
    walls = np.zeros((nx, ny), dtype=bool)
    walls[: gap, :] = True
    walls[-gap:, :] = True
    walls[:, :gap] = True
    walls[:, -gap:] = True
    walls &= ~trace
    return PEC(mask=walls)
