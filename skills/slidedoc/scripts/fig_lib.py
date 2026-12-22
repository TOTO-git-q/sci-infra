# slidedoc fig_lib.py - house-style figure assembly helpers.
# The drawing layer STYLES engine outputs; it never re-fits or re-aggregates.
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

# Palette tokens (override module-level to match a different house style)
INK = "#33434B"; MUTED = "#6F7E86"; FAINT = "#9AA7AE"
ACC1 = "#0D5C66"; ACC2 = "#C4644F"          # e.g. male / female, branch 1 / branch 2
LINE = "#C9D2D7"; CARD = "#F1F4F5"; EXCL = "#F7F2EE"; REFMARK = "#C77F2E"


def apply_house(ax, xlabel=None, ylabel=None):
    """Spines, ticks, grid in house style."""
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_color(LINE)
    ax.tick_params(labelsize=10.5, colors=INK)
    if xlabel:
        ax.set_xlabel(xlabel, fontsize=12.5, color=INK)
    if ylabel:
        ax.set_ylabel(ylabel, fontsize=11.5, color=INK)


def row_figure(panels, series, ylab, xlab, out_path,
               xlim=None, ref_x=None, n_labels=None,
               figsize=(15.2, 3.55), legend_labels=None):
    """Assemble an N-panel row from per-panel per-series curve CSV files.

    panels: list of panel titles, e.g. ["20s", ..., "70s"]
    series: dict series_key -> (color, {panel_title: csv_path}); each csv needs
            columns x, estimate, lower, upper (an engine's curve output).
    n_labels: optional {panel_title: "n 28,010 M · 47,544 F"} top-left labels.
    NO in-figure title, NO interpretation text - the slide provides those.
    """
    import pandas as pd
    fig, axes = plt.subplots(1, len(panels), figsize=figsize, dpi=200, sharey=True)
    if len(panels) == 1:
        axes = [axes]
    for k, panel in enumerate(panels):
        ax = axes[k]
        for key, (color, paths) in series.items():
            c = pd.read_csv(paths[panel])
            if xlim:
                c = c[(c.x >= xlim[0]) & (c.x <= xlim[1])]
            ax.plot(c.x, c.estimate, color=color, lw=2.2, label=key)
            ax.fill_between(c.x, c.lower, c.upper, color=color, alpha=0.16, lw=0)
        ax.axhline(0, color=FAINT, lw=0.8, ls="--")
        if ref_x is not None:
            ax.axvline(ref_x, color=REFMARK, lw=1.0, ls=":")
        ax.set_title(panel, fontsize=15, fontweight="bold", color=INK, pad=8)
        if n_labels and panel in n_labels:
            ax.text(0.04, 0.965, n_labels[panel], transform=ax.transAxes,
                    fontsize=8.5, color=FAINT, va="top")
        apply_house(ax)
        for t in ax.get_xticklabels():
            t.set_rotation(35)
    axes[0].set_ylabel(ylab, fontsize=11.5, color=INK)
    fig.text(0.5, 0.015, xlab, ha="center", fontsize=12.5, color=INK)
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, legend_labels or l, loc="upper right", ncol=len(series),
               frameon=False, fontsize=11.5, bbox_to_anchor=(0.995, 1.02))
    fig.tight_layout(rect=[0, 0.045, 1, 0.94])
    fig.savefig(out_path, facecolor="white")
    plt.close(fig)
    return out_path


def pip_states(deltas, good_sign, strong_abs):
    """Map effect estimates to pip color states.

    deltas: iterable of (estimate, ci_lo, ci_hi)
    good_sign: +1 if positive estimate = the 'better' direction, -1 otherwise
    strong_abs: |estimate| at/above which the pip is dark
    returns list of GREEN/GREENW/RED/REDW/WHITE
    """
    out = []
    for d, lo, hi in deltas:
        sig = (lo > 0) or (hi < 0)
        if not sig:
            out.append("WHITE")
            continue
        better = (d * good_sign) > 0
        deep = abs(d) >= strong_abs
        out.append(("GREEN" if deep else "GREENW") if better else ("RED" if deep else "REDW"))
    return out


def funnel(stages, out_path, footnote=None, figsize=(5.6, 8.2)):
    """STROBE-style selection cascade at slide-legible font sizes.

    stages: list of (main_text, excl_text_or_None); the last stage is emphasised.
    Reasons are short noun phrases with their own n; every box carries an N.
    """
    fig, ax = plt.subplots(figsize=figsize, dpi=200)
    ax.axis("off"); ax.set_xlim(0, 10)
    n = len(stages)
    top, bottom = 13.0, 1.2
    step = (top - bottom) / max(1, n - 1)
    ax.set_ylim(bottom - 1.6 if footnote else bottom - 1.0, top + 1.0)
    cx, bw, ex, ew = 3.4, 4.9, 8.05, 3.15
    ys = [top - i * step for i in range(n)]
    for i, ((main, excl), y) in enumerate(zip(stages, ys)):
        last = i == n - 1
        nl = main.count("\n") + 1
        h = 0.42 * nl + 0.5
        box = FancyBboxPatch((cx - bw / 2, y - h / 2), bw, h, boxstyle="round,pad=0.07",
                             fc="#E3EFF0" if last else CARD,
                             ec=ACC1 if last else "#8A979E", lw=2.2 if last else 1.2)
        ax.add_patch(box)
        ax.text(cx, y, main, ha="center", va="center", fontsize=12.5, color=INK,
                fontweight="bold" if last else "normal", linespacing=1.5)
        if i > 0:
            ax.add_patch(FancyArrowPatch((cx, ys[i - 1] - 0.6), (cx, y + h / 2 + 0.1),
                                         arrowstyle="-|>", mutation_scale=14,
                                         color="#8A979E", lw=1.4))
        if excl:
            ey = (ys[i - 1] + y) / 2
            enl = excl.count("\n") + 1
            eh = 0.42 * enl + 0.3
            eb = FancyBboxPatch((ex - ew / 2, ey - eh / 2), ew, eh,
                                boxstyle="round,pad=0.06", fc=EXCL, ec="#8A979E", lw=1.0)
            ax.add_patch(eb)
            ax.text(ex, ey, excl, ha="center", va="center", fontsize=11,
                    color=MUTED, linespacing=1.4)
            ax.add_patch(FancyArrowPatch((cx, ey), (ex - ew / 2 - 0.08, ey),
                                         arrowstyle="-|>", mutation_scale=11,
                                         color="#8A979E", lw=1.1))
    if footnote:
        ax.text(0.3, bottom - 1.2, footnote, fontsize=7.5, color=MUTED,
                ha="left", va="center", linespacing=1.5)
    fig.savefig(out_path, facecolor="white", bbox_inches="tight")
    plt.close(fig)
    return out_path
