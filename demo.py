"""Recreate the sensitivity figure and stress tests from synthetic inputs."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import binom

from shadow import analyze, read_plates, worst_share, tipping_gamma


HERE = Path(__file__).resolve().parent
INK, BLUE, GOLD, GREY = "#102641", "#007775", "#B44A17", "#526476"
ALPHA = 0.05
TRIALS = 100_000


def simulation(plates, rho, rates, gamma, rng):
    # Generate new cell counts directly. Keep the grand total fixed for
    # the pooled experiment and each plate total fixed for the second.
    result = analyze(plates, gamma)
    n = result["pooled"]["n"]
    means = np.array([[r * rho * p.a, r * p.b] for p, r in zip(plates, rates)])
    cells = rng.multinomial(n, means.ravel() / means.sum(), size=TRIALS)
    total = cells[:, ::2].sum(axis=1)
    pooled = np.mean(total <= result["pooled"]["reject_at_or_below"])
    within = sum(rng.binomial(p.n, pair[0] / sum(pair), TRIALS)
                 for p, pair in zip(plates, means) if p.informative)
    conditional = np.mean(within <= result["conditional"]["reject_at_or_below"])
    return pooled, conditional


def figure(datasets):
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                         "text.color": INK, "axes.labelcolor": GREY,
                         "xtick.color": GREY, "ytick.color": GREY})
    fig, axes = plt.subplots(1, 2, figsize=(11.3, 4.9))
    fig.subplots_adjust(left=.08, right=.97, bottom=.21, top=.72, wspace=.25)
    fig.text(.08, .91, "How uneven can the plates be before a deficit disappears?",
             weight="bold", fontsize=17)
    fig.text(.08, .84, "Synthetic counts   /   One-sided tests at 5%   /   No residual spatial bias",
             color=GREY, fontsize=11)
    for j, (ax, (title, data)) in enumerate(zip(axes, datasets)):
        limit = tipping_gamma(data)
        gs = np.linspace(1, (3.5, 2)[j], 401)
        k, n = sum(p.x for p in data), sum(p.n for p in data)
        pv = [binom.cdf(k, n, worst_share(data, g)) for g in gs]
        cond = analyze(data)["conditional"]["p_deficit_max"]
        ax.set_title(title, loc="left", weight="bold", pad=12, fontsize=12)
        ax.set(ylim=(-.025, 1.04), xlim=(1, gs[-1]), yticks=[0, .25, .5, .75, 1])
        ax.set_xticks(np.linspace(1, gs[-1], 6))
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.spines["bottom"].set_color("#CCD5DE")
        ax.grid(axis="y", color="#E5EBF1", zorder=0)
        ax.tick_params(length=0, pad=6)
        ax.set_xlabel("Maximum plate rate ratio  Γ", labelpad=9)
        ax.axhline(ALPHA, color=INK, lw=1.3, ls=":", label="5% threshold")
        ax.plot(gs, pv, color=GOLD, lw=2.8, label="Pooled, worst case")
        ax.axhline(cond, color=BLUE, lw=2.3, ls="--", label="Within plates")
        ax.scatter(limit, ALPHA, s=52, color=GOLD, edgecolor="white", zorder=6)
        ax.annotate(f"Γ = {limit:.3f}", (limit, ALPHA),
                    xytext=(-60, 35), textcoords="offset points", color=GOLD,
                    fontsize=11, weight="bold", ha="center",
                    arrowprops=dict(arrowstyle="->", color=GOLD))
        ax.text(.045, (.555, .80)[j], f"Within plates   p = {cond:.4f}",
                transform=ax.transAxes, color=BLUE, fontsize=10)
    axes[0].set_ylabel("Deficit p-value", labelpad=8)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=3, frameon=False,
               bbox_to_anchor=(.52, .005), handlelength=3, columnspacing=3)
    fig.savefig(HERE / "sensitivity.png", dpi=160, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    null = read_plates(HERE / "confounded.csv")
    deficit = read_plates(HERE / "suppressed.csv")
    rng = np.random.default_rng(20261226)
    print(f"Rejection frequencies, {TRIALS:,} trials per test and design")
    print("scenario             gamma    pooled    conditional")
    for label, plates, rho, rates, gamma in [
        ("Rate gradient", null, 1, [.5, .5, 1.5, 1.5], 1),
        ("Rate gradient", null, 1, [.5, .5, 1.5, 1.5], 3),
        ("30% suppression", deficit, .7, [1] * 4, 1),
        ("30% suppression", deficit, .7, [1] * 4, 1.5),
    ]:
        g, c = simulation(plates, rho, rates, gamma, rng)
        print(f"{label:20} {gamma:5.2f}     {g:.5f}   {c:.5f}")
    figure([("A   No effect, threefold rate variation", null),
            ("B   30% suppression, equal rates", deficit)])
