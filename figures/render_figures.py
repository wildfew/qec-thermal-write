"""Generate the manuscript's two vector figures with Matplotlib."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
from matplotlib.ticker import LogLocator, NullFormatter
import numpy as np


FIGURES = Path(__file__).resolve().parent
INK = "#162432"
MUTED = "#435465"
TEAL = "#00766d"
BLUE = "#205da1"
RUST = "#a4472e"
RULE = "#d6dee6"
PAPER = "#ffffff"


def configure():
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9,
        "text.color": INK,
        "axes.labelcolor": INK,
        "axes.edgecolor": MUTED,
        "axes.linewidth": 0.75,
        "xtick.color": INK,
        "ytick.color": INK,
        "mathtext.fontset": "dejavusans",
        "svg.hashsalt": "qec-thermal-write",
        "pdf.fonttype": 42,
    })


def export(figure, filename, title):
    for extension, timestamp in (("svg", "Date"), ("pdf", "CreationDate")):
        figure.savefig(
            FIGURES / f"{filename}.{extension}",
            facecolor=PAPER,
            metadata={"Title": title, timestamp: None},
        )
    plt.close(figure)


def arrow(ax, start, end, color=MUTED, linestyle="-"):
    ax.add_patch(FancyArrowPatch(
        start, end, arrowstyle="-|>", mutation_scale=10,
        linewidth=1.05, color=color, linestyle=linestyle,
        shrinkA=0, shrinkB=0,
    ))


def box(ax, x0, x1, y, height, fill, line, head, detail, font_size=10):
    ax.add_patch(FancyBboxPatch(
        (x0, y), x1 - x0, height,
        boxstyle="round,pad=0.004,rounding_size=0.012",
        facecolor=fill, edgecolor=line, linewidth=0.78,
    ))
    ax.text((x0 + x1) / 2, y + height * 0.66, head,
            ha="center", va="center", fontsize=font_size, fontweight="semibold")
    ax.text((x0 + x1) / 2, y + height * 0.29, detail,
            ha="center", va="center", fontsize=8.5, color=MUTED)


def panel_title(ax, letter, title, y):
    ax.text(0.025, y, f"({letter})", fontsize=10.5, fontweight="bold", va="center")
    ax.text(0.079, y, title, fontsize=11, fontweight="bold", va="center")


def history_graph(ax):
    positions = (
        (0.160, 0.780), (0.205, 0.780), (0.250, 0.780), (0.295, 0.780),
        (0.340, 0.780), (0.385, 0.780), (0.430, 0.780), (0.475, 0.780),
        (0.182, 0.825), (0.272, 0.825), (0.362, 0.825), (0.452, 0.825),
        (0.227, 0.870), (0.407, 0.870),
    )
    teal = {0, 1, 8, 12}
    blue = {6, 7, 11}
    base_edges = ((0, 1), (6, 7), (0, 8), (1, 8), (2, 9), (3, 9),
                  (4, 10), (5, 10), (6, 11), (7, 11), (8, 12),
                  (9, 12), (10, 13), (11, 13), (9, 10))
    for i, j in base_edges:
        x, y = zip(positions[i], positions[j])
        color = TEAL if {i, j} <= teal else BLUE if {i, j} <= blue else RULE
        ax.plot(x, y, color=color, linewidth=1.05, zorder=2)
    for index, (x, y) in enumerate(positions):
        color = TEAL if index in teal else BLUE if index in blue else "#9aaabb"
        fill = color if index in teal or index in blue else PAPER
        ax.scatter([x], [y], s=24, facecolor=fill, edgecolor=color, linewidth=0.8, zorder=3)
    ax.text(0.139, 0.870, "Coarse", ha="right", va="center", fontsize=8, color=MUTED)
    ax.text(0.139, 0.780, "Fine", ha="right", va="center", fontsize=8, color=MUTED)


def draw_thermal_write():
    figure, ax = plt.subplots(figsize=(7.1, 4.75))
    figure.subplots_adjust(left=0.025, right=0.975, bottom=0.035, top=0.985)
    ax.set(xlim=(0, 1), ylim=(0, 1))
    ax.set_axis_off()

    panel_title(ax, "a", "Local decoding history", 0.957)
    history_graph(ax)
    arrow(ax, (0.510, 0.825), (0.566, 0.825))
    box(ax, 0.588, 0.966, 0.770, 0.112, "#eef7f6", TEAL,
        "Compatible polymers", r"Fine defect activity $e^{-\beta|\tau_K|}$")
    ax.plot([0.026, 0.972], [0.710, 0.710], color=RULE, linewidth=0.8)

    panel_title(ax, "b", "Reference trials and inverse weights", 0.651)
    box(ax, 0.030, 0.299, 0.459, 0.116, "#edf4fa", BLUE,
        "Pauli probes", "Local parity signs")
    box(ax, 0.364, 0.630, 0.459, 0.116, "#f3f6f8", "#7d8b97",
        "Local inverse factors", "Möbius for whole layers")
    box(ax, 0.696, 0.966, 0.459, 0.116, "#eef7f6", TEAL,
        "Bernoulli factories", "Coins for positive weights")
    arrow(ax, (0.305, 0.517), (0.358, 0.517))
    arrow(ax, (0.637, 0.517), (0.690, 0.517))
    ax.plot([0.026, 0.972], [0.405, 0.405], color=RULE, linewidth=0.8)

    panel_title(ax, "c", "One physical write followed by storage", 0.345)
    box(ax, 0.030, 0.223, 0.065, 0.106, "#f3f6f8", "#7d8b97",
        "Encoded input", r"$V\rho V^\dagger$")
    box(ax, 0.284, 0.486, 0.065, 0.106, "#fff3ee", RUST,
        "Noisy write", r"$R(T)$ with fault $E$")
    box(ax, 0.548, 0.965, 0.065, 0.106, "#eef7f6", TEAL,
        "Gibbs syndrome and passive bath", r"$S_{\rm f}=T+S(E)\,\sim\,\pi_\beta$")
    box(ax, 0.245, 0.525, 0.224, 0.082, "#edf4fa", BLUE,
        "Marked perfect sampler", r"$T\sim\nu$", font_size=9.2)
    arrow(ax, (0.230, 0.118), (0.277, 0.118))
    arrow(ax, (0.493, 0.118), (0.541, 0.118))
    arrow(ax, (0.385, 0.218), (0.385, 0.178), color=BLUE, linestyle="--")

    export(figure, "thermal-write", "Thermal encoding with matched reference trials")


def draw_positivity_boundary():
    figure, ax = plt.subplots(figsize=(5.8, 3.55))
    figure.subplots_adjust(left=0.15, right=0.97, bottom=0.18, top=0.96)
    beta = np.linspace(0, 6, 601)
    for b, color, linestyle in ((1, TEAL, "-"), (2, BLUE, "--"), (3, RUST, "-.")):
        boltzmann_factor = np.exp(-b * beta)
        probability = boltzmann_factor / (1 + boltzmann_factor)
        ax.semilogy(beta, probability, color=color, linewidth=2.1,
                    linestyle=linestyle, label=rf"$b={b}$")
    ax.set(xlim=(0, 6), ylim=(1e-8, 1), xlabel=r"Inverse temperature $\beta$",
           ylabel=r"Exact positivity boundary $p_c$")
    ax.set_xticks(range(7))
    ax.set_yticks([1, 1e-2, 1e-4, 1e-6, 1e-8])
    ax.yaxis.set_minor_locator(LogLocator(base=10, subs=(0.2, 0.5)))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.grid(axis="y", which="major", color="#e0e7ec", linewidth=0.8)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="lower left", frameon=False, handlelength=2.7,
              title="Flipped checks")
    export(figure, "positivity-boundary", "Exact single-fault positivity boundary")


if __name__ == "__main__":
    configure()
    draw_thermal_write()
    draw_positivity_boundary()
