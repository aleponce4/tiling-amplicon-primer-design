from __future__ import annotations

from pathlib import Path

import matplotlib
import numpy as np

# Figures are only ever written to disk, never shown, so use the non-interactive
# backend. Without this, an unusable GUI backend (headless CI, a broken Tk install)
# turns plotting into a hard error at the very end of a long run.
matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402  (must follow the backend selection)

from .output import plots_dir
from .primer_design import PrimerPairDesign


def _amplicon_label(amplicon_id: str) -> str:
    return amplicon_id.replace("Amplicon_", "A")


def _draw_amplicon_panel(ax, designs: list[PrimerPairDesign], target_length: int) -> None:
    tracks = 4 if len(designs) > 8 else 2
    colors = ["#2F6B9A", "#58A65C", "#D08A2D", "#8E5AA9"]
    ax.hlines(0, 1, target_length, color="#222222", linewidth=1.1)

    for i, design in enumerate(designs):
        y = 0.35 + (i % tracks) * 0.45
        color = colors[i % len(colors)] if design.is_success else "#B94A48"
        alpha = 0.86 if design.is_success else 0.55
        ax.broken_barh(
            [(design.amplicon_start + 1, design.amplicon_length)],
            (y, 0.28),
            facecolors=color,
            alpha=alpha,
            edgecolors="black",
            linewidth=0.4,
        )
        ax.text(
            design.amplicon_start + 1 + (design.amplicon_length / 2),
            y + 0.14,
            _amplicon_label(design.amplicon_id),
            ha="center",
            va="center",
            fontsize=7,
            color="white" if design.is_success else "black",
        )

    ax.set_ylim(-0.15, 0.55 + tracks * 0.45)
    ax.set_yticks([])
    ax.set_ylabel("Amplicons")
    ax.set_title("Tiled amplicon primer design overview")
    ax.grid(axis="x", color="#dddddd", linewidth=0.6)


def _draw_primer_panel(ax, designs: list[PrimerPairDesign], target_length: int) -> None:
    primers = [
        primer
        for design in designs
        if design.is_success
        for primer in (design.forward, design.reverse)
        if primer is not None
    ]
    tracks = 6 if len(primers) > 30 else 4
    colors = {"F": "#1F77B4", "R": "#C23B3B"}
    ax.hlines(0, 1, target_length, color="#222222", linewidth=1.1)

    for i, primer in enumerate(primers):
        y = 0.35 + (i % tracks) * 0.45
        color = colors.get(primer.direction, "#555555")
        start = primer.start + 1
        end = primer.end
        if primer.direction == "R":
            xy = (start, y)
            xytext = (end, y)
        else:
            xy = (end, y)
            xytext = (start, y)
        ax.annotate(
            "",
            xy=xy,
            xytext=xytext,
            arrowprops={
                "arrowstyle": "-|>",
                "color": color,
                "linewidth": 1.35,
                "shrinkA": 0,
                "shrinkB": 0,
            },
        )
        label_x = min(max((start + end) / 2, target_length * 0.018), target_length * 0.982)
        ax.text(
            label_x,
            y + 0.09,
            primer.name.replace("Amplicon_", "A"),
            ha="center",
            va="bottom",
            fontsize=6,
            color=color,
            rotation=25,
            clip_on=False,
        )

    failed_count = sum(1 for design in designs if not design.is_success)
    if failed_count:
        ax.text(
            1,
            0.12,
            f"{failed_count} failed amplicon(s) omitted from primer track",
            ha="left",
            va="bottom",
            fontsize=8,
            color="#B94A48",
        )
    ax.plot([], [], color=colors["F"], label="Forward primers")
    ax.plot([], [], color=colors["R"], label="Reverse primers")
    ax.legend(loc="upper right", frameon=False, fontsize=8)
    ax.set_ylim(-0.15, 0.55 + tracks * 0.45)
    ax.set_yticks([])
    ax.set_ylabel("Primers")
    ax.grid(axis="x", color="#dddddd", linewidth=0.6)


def _draw_coverage_panel(ax, coverage: np.ndarray, target_length: int) -> None:
    x = np.arange(1, len(coverage) + 1)
    ax.plot(x, coverage, color="#2F6B9A", linewidth=1.2)
    ax.fill_between(x, coverage, color="#2F6B9A", alpha=0.16)
    ymax = max(1, int(coverage.max()) + 1 if len(coverage) else 1)
    ax.set_ylim(0, ymax)
    ax.set_xlim(1, target_length)
    ax.set_ylabel("Coverage")
    ax.set_xlabel(f"Target coordinate (bp; length {target_length:,})")
    ax.grid(color="#dddddd", linewidth=0.6)


def plot_design_overview(
    designs: list[PrimerPairDesign],
    coverage: np.ndarray,
    *,
    target_length: int,
    outdir: Path,
) -> tuple[Path, Path]:
    """Write one stacked overview plot: amplicons, primers, and coverage."""
    fig, axes = plt.subplots(
        3,
        1,
        figsize=(15, 9.5),
        sharex=True,
        gridspec_kw={"height_ratios": [1.3, 1.8, 1.1], "hspace": 0.12},
    )
    _draw_amplicon_panel(axes[0], designs, target_length)
    _draw_primer_panel(axes[1], designs, target_length)
    _draw_coverage_panel(axes[2], coverage, target_length)
    axes[0].set_xlim(1, target_length)
    fig.subplots_adjust(left=0.065, right=0.99, top=0.94, bottom=0.08, hspace=0.12)

    plot_path = plots_dir(outdir)
    png = plot_path / "design_overview.png"
    pdf = plot_path / "design_overview.pdf"
    fig.savefig(png, dpi=220)
    fig.savefig(pdf)
    plt.close(fig)
    return png, pdf
