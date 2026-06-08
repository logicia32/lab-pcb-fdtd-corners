"""Run the 90 / 45 / round corner experiment and save figures + GIFs.

Each style is run on the same grid with the same excitation, then the steady
field magnitude is saved as a PNG and the time evolution is saved as a GIF.
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
from PIL import Image

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from src.fdtd import Fields, Grid, PEC, Simulation, make_absorbing_sigma
from src.geometry import trace_mask
from src.source import make_line_source

OUT_DIR = ROOT / "outputs"
OUT_DIR.mkdir(exist_ok=True)


def build_pec_walls(grid: Grid, trace: np.ndarray, pml_thickness: int = 20) -> PEC:
    """Outside of the trace is a Perfect Electric Conductor, but the PML border
    has to stay non-PEC so that outgoing energy can leak away."""
    nx, ny = grid.shape
    walls = ~trace
    walls[:pml_thickness, :] = False
    walls[-pml_thickness:, :] = False
    walls[:, :pml_thickness] = False
    walls[:, -pml_thickness:] = False
    return PEC(mask=walls)


def run_one(style: str, grid: Grid, num_steps: int = 1200, snapshot_every: int = 20):
    """Run a full simulation for a given corner style and return artefacts."""

    trace = trace_mask(grid, style, trace_width_cells=8)
    pec = build_pec_walls(grid, trace, pml_thickness=20)
    sigma = make_absorbing_sigma(grid, thickness=20, sigma_max=6.0)
    fields = Fields.zeros(grid)
    dt = grid.courant_dt()

    src = make_line_source(
        ix_start=25,
        iy=grid.ny // 2,
        centre_step=40,
        width_steps=12,
        amplitude=1.0,
        length=8,
    )

    sim = Simulation(
        grid=grid,
        fields=fields,
        pec=pec,
        sigma=sigma,
        dt=dt,
        source_fn=src,
        snapshot_every=snapshot_every,
    )
    sim.run(num_steps)

    intensity = np.zeros_like(fields.ez)
    for frame in sim.snapshots:
        intensity = np.maximum(intensity, np.abs(frame))

    return {
        "style": style,
        "trace": trace,
        "snapshots": sim.snapshots,
        "intensity": intensity,
        "ez_final": fields.ez,
    }


STYLE_LABEL = {
    "sharp90": "(1) 90 degree corner",
    "miter45": "(2) 45 degree mitered corner",
    "round": "(3) Rounded corner",
}


def save_intensity_png(result: dict, path: Path) -> None:
    intensity = result["intensity"]
    trace = result["trace"]

    fig, ax = plt.subplots(figsize=(6, 3.2))
    intensity_db = 20 * np.log10(intensity.T + 1e-6)
    im = ax.imshow(
        intensity_db,
        origin="lower",
        cmap="inferno",
        aspect="equal",
        vmin=-60,
        vmax=0,
    )
    ax.contour(trace.T, levels=[0.5], colors="cyan", linewidths=0.6)
    ax.set_title(STYLE_LABEL[result["style"]])
    ax.set_xlabel("x [cells]")
    ax.set_ylabel("y [cells]")
    cbar = fig.colorbar(im, ax=ax, label="|Ez| [dB]")
    cbar.ax.tick_params(labelsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def save_compare_png(results: list[dict], path: Path) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(15, 4))
    for ax, result in zip(axes, results):
        intensity_db = 20 * np.log10(result["intensity"].T + 1e-6)
        im = ax.imshow(
            intensity_db,
            origin="lower",
            cmap="inferno",
            aspect="equal",
            vmin=-60,
            vmax=0,
        )
        ax.contour(result["trace"].T, levels=[0.5], colors="cyan", linewidths=0.6)
        ax.set_title(STYLE_LABEL[result["style"]])
        ax.set_xlabel("x [cells]")
        ax.set_ylabel("y [cells]")
    fig.colorbar(im, ax=axes, label="|Ez| [dB]", shrink=0.8)
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def save_gif(result: dict, path: Path) -> None:
    snapshots = result["snapshots"]
    trace = result["trace"]
    frames = []

    vmin = -1.0
    vmax = 1.0

    fig, ax = plt.subplots(figsize=(6, 3.2))
    for k, ez in enumerate(snapshots):
        ax.clear()
        ax.imshow(
            ez.T,
            origin="lower",
            cmap="RdBu_r",
            aspect="equal",
            vmin=vmin,
            vmax=vmax,
        )
        ax.contour(trace.T, levels=[0.5], colors="black", linewidths=0.5)
        ax.set_title(f"{STYLE_LABEL[result['style']]} (frame {k+1}/{len(snapshots)})")
        ax.set_axis_off()
        fig.tight_layout()
        fig.canvas.draw()
        buf = np.asarray(fig.canvas.buffer_rgba())
        img = Image.fromarray(buf).convert("RGB")
        frames.append(img)
    plt.close(fig)

    frames[0].save(
        path,
        save_all=True,
        append_images=frames[1:],
        duration=80,
        loop=0,
    )


def main() -> None:
    grid = Grid(nx=240, ny=160, dx=0.0001, dy=0.0001)
    print(f"Grid: {grid.nx} x {grid.ny}, dx = {grid.dx*1e3:.3f} mm")
    print(f"dt   : {grid.courant_dt()*1e12:.3f} ps")

    results = []
    for style in ("sharp90", "miter45", "round"):
        print(f"\n-- running {style} --")
        result = run_one(style, grid, num_steps=1400, snapshot_every=15)
        results.append(result)

        png_path = OUT_DIR / f"corner_{style}.png"
        gif_path = OUT_DIR / f"corner_{style}.gif"
        save_intensity_png(result, png_path)
        save_gif(result, gif_path)
        print(f"  wrote {png_path.name}, {gif_path.name}")

    compare_path = OUT_DIR / "compare.png"
    save_compare_png(results, compare_path)
    print(f"\nwrote {compare_path.name}")


if __name__ == "__main__":
    main()
