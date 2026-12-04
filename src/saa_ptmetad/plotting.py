"""One place for the figure style used in all published plots."""
from __future__ import annotations

import matplotlib

matplotlib.use("Agg")  # no display needed (HPC login nodes, batch jobs)
import matplotlib.pyplot as plt  # noqa: E402

LABEL_SIZE = 26
TICK_SIZE = 22


def style_axes(ax, x_minor: bool = False) -> None:
    """Tick style of the published figures: minor ticks on y only (by default)."""
    ax.minorticks_on()
    if not x_minor:
        ax.tick_params(axis="x", which="minor", bottom=False)
    ax.tick_params(axis="x", which="major", bottom=True, length=8, width=2)
    ax.tick_params(axis="y", which="major", length=8, width=2)
    ax.tick_params(axis="y", which="minor", length=4, width=1)
    ax.tick_params(axis="both", labelsize=TICK_SIZE)


def label(ax, xlabel=None, ylabel=None, title=None, size=LABEL_SIZE) -> None:
    if xlabel is not None:
        ax.set_xlabel(xlabel, fontsize=size)
    if ylabel is not None:
        ax.set_ylabel(ylabel, fontsize=size)
    if title is not None:
        ax.set_title(title, fontsize=size)


def save(fig, path, dpi: int) -> None:
    fig.savefig(path, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    print(f"  wrote {path}")


def apply_font(family: str | None) -> None:
    if family:
        plt.rcParams["font.family"] = family
