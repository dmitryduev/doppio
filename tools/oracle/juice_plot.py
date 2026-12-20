"""Render the station comparison from juice_passes.py and the two pinned PDFs."""

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from juice_figures import read_figure
from matplotlib.ticker import FuncFormatter


def plot(folder, report, output):
    ink, slate, grey = "#132e45", "#456074", "#dfe6eb"
    colors = {"Hb": "#0069b1", "Ke": "#dc5323", "Yg": "#009178", "Cd": "#9954bb", "Hh": "#8a6a09"}
    plt.rcParams.update(
        {
            "font.size": 11,
            "text.color": ink,
            "axes.labelcolor": slate,
            "xtick.color": slate,
            "ytick.color": slate,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.spines.left": False,
            "axes.edgecolor": grey,
            "axes.axisbelow": True,
            "axes.titleweight": "bold",
        }
    )
    fig, axes = plt.subplots(2, 2, figsize=(13.4, 8.4), height_ratios=[1.65, 1])
    fig.subplots_adjust(left=0.1, right=0.96, top=0.80, bottom=0.16, hspace=0.66, wspace=0.28)
    fig.text(
        0.04, 0.937, "JUICE   /   PRIDE     •     AUGUST 2024", color="#007e70", weight="bold", size=11
    )
    fig.text(
        0.04,
        0.88,
        "How well do the station differences agree across a frequency step?",
        weight="bold",
        size=20,
    )
    for idx, (number, day) in enumerate([(6, 14), (12, 20)]):
        ax, lower = axes[:, idx]
        entry = report[f"figure_{number}"]
        tracks, _ = read_figure(folder, number)
        for name, (t, f) in tracks.items():
            # Scatter preserves the actual breaks, including the step and the Ke gap.
            ax.scatter(t / 3600, (f - 8436e6) / 1000, s=1.5, c=colors[name], linewidth=0, label=name)
        ax.grid(axis="y", color=grey)
        ax.tick_params(length=0, pad=7)
        ax.xaxis.set_major_formatter(
            FuncFormatter(lambda h, _: f"{round(60 * h) // 60:02}:{round(60 * h) % 60:02}")
        )
        ax.set_xticks(np.arange(15, 21) if number == 6 else np.arange(17.5, 19.51, 0.5))
        ax.set_title(f"{day} August   /   {sum(entry['markers'].values()):,} markers", loc="left", pad=15)
        ax.legend(
            loc="upper right",
            markerscale=6,
            ncols=len(tracks),
            frameon=False,
            handletextpad=0.1,
            borderaxespad=0,
            columnspacing=0.65,
            handlelength=1.1,
            fontsize=10,
        )
        ax.margins(x=0.015, y=0.13)
        ax.set_xlabel("Plotted UTC", labelpad=6)
        if not idx:
            ax.set_ylabel("kHz above 8,436 MHz", labelpad=9)
        lower.grid(axis="x", color=grey)
        lower.set_title("Held-out intervals   /   Pairwise RMS in Hz", loc="left", pad=14)
        lower.set_xlim(0.15, 18)
        lower.set_xscale("log")
        lower.set_xticks([0.2, 0.5, 1, 2, 5, 10], ["0.2", "0.5", "1", "2", "5", "10"])
        lower.minorticks_off()
        lower.set_ylim(-0.5, 1.6)
        lower.tick_params(length=0, pad=7)
        lower.set_yticks([1, 0], ["Before", "After"])
        for i, key in enumerate(["held_out_before_step", "held_out_after_step"]):
            b = entry[key]
            raw, adjusted = b["raw_rms_hz"], b["residual_rms_hz"]
            lower.plot([raw, adjusted], [1 - i] * 2, lw=2.2, color="#c3d1dc")
            for value, color in [(raw, "#b45825"), (adjusted, "#006d61")]:
                lower.scatter(value, 1 - i, color=color, s=70, zorder=3)
                lower.text(
                    value,
                    1 - i + 0.18,
                    f"{value:.3f}",
                    ha="center",
                    weight="bold",
                    color=color,
                    fontsize=10,
                )
            lower.text(
                16,
                1 - i - 0.31,
                f"{b['distinct_seconds']:,} distinct seconds",
                ha="right",
                color=slate,
                fontsize=9,
            )
    fig.text(0.04, 0.089, "●   Unadjusted residual", color="#b45825", weight="bold")
    fig.text(
        0.30,
        0.089,
        "●   After fitting time and frequency offsets on earlier data",
        color="#006d61",
        weight="bold",
    )
    fig.text(
        0.04,
        0.043,
        "Digitized and reanalysed from Molera Calvés et al. (2026), Figs. 6 and 12  /  doi.org/10.5194/angeo-44-1501-2026  /  CC BY 4.0",
        size=10,
        color=slate,
    )
    fig.savefig(output, dpi=155)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("folder", "report", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    plot(args.folder, json.loads(args.report.read_text()), args.output)
