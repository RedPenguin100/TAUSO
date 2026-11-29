"""Panel d - the same within-screen ranking, split by gapmer design.

The two standard sugar layouts (5-10-5 2'-MOE and 3-10-3 cEt, any backbone) are drawn separately. Other
modified-sugar designs are a group of their own. Unmodified DNA has too few experiments for an interval, so
each experiment is a point.
"""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from _shared import ACCENT, BLUE, CID, DATA, median_ci, per_screen_spearman, save, scores, style

COMPARED = (("TAUSO", ACCENT), ("OligoAI", BLUE))
STANDARD = {"moe": "MMMMMddddddddddMMMMM", "cet": "CCCddddddddddCCC"}
GROUPS = {"2'-MOE": "moe", "cEt": "cet", "non-standard\nsugar": "other", "DNA": "dna"}
DNA_MIN_ASOS = 5
"""DNA experiments are drawn point by point, and only those with enough ASOs for a Spearman."""

CAPTION = (
    "**d** Within-experiment median Spearman by gapmer design: 5-10-5 2'-MOE and 3-10-3 cEt (any backbone), "
    "other modified-sugar designs, and DNA; whisker = 95% bootstrap CI over "
    "experiments. DNA: one point per experiment with at least {minimum} ASOs, bars are medians, no interval. "
    "Numbers in parentheses: experiments."
)


def statistics(frame):
    """({group: {method: (median, low, high, points)}}, {group: number of experiments}).

    `points` holds the per-screen values for DNA and is None for the groups drawn with an interval.
    """
    non_standard = pd.read_parquet(DATA / "non_standard_scores.parquet")
    dna = non_standard[non_standard["design"] == "dna"]
    parts = {
        **{key: frame[frame["chemical_pattern"] == pattern] for key, pattern in STANDARD.items()},
        "other": non_standard[non_standard["design"] == "other"],
        "dna": dna[dna.groupby(CID)[CID].transform("size") >= DNA_MIN_ASOS],
    }
    stats, counts = {}, {}
    for name, key in GROUPS.items():
        values = {m: per_screen_spearman(parts[key], m, CID) for m, _ in COMPARED}
        if key == "dna":
            stats[name] = {m: (float(np.median(v)), None, None, v) for m, v in values.items()}
        else:
            stats[name] = {m: (*median_ci(v), None) for m, v in values.items()}
        counts[name] = len(values["TAUSO"])
    return stats, counts


def draw(ax, stats, counts):
    x = np.arange(len(GROUPS))
    width = 0.36
    tallest = 0.0
    for offset, (method, colour) in enumerate(COMPARED):
        medians = np.array([stats[g][method][0] for g in GROUPS])
        bounds = [stats[g][method][1:3] if stats[g][method][1] is not None else (m, m)
                  for g, m in zip(GROUPS, medians)]
        error = np.array([[m - lo, hi - m] for m, (lo, hi) in zip(medians, bounds)]).T
        ax.bar(x + (offset - 0.5) * width, medians, width, color=colour, edgecolor="white", zorder=3,
               label=method, yerr=error, capsize=3, error_kw=dict(ecolor="#444", elinewidth=1.0, zorder=4))
        for i, (name, median, (_low, high)) in enumerate(zip(GROUPS, medians, bounds)):
            points = stats[name][method][3]
            position = x[i] + (offset - 0.5) * width
            if points is not None:
                ax.scatter(position + np.linspace(-0.07, 0.07, len(points)), points, s=26, color="white",
                           edgecolor="#333", lw=0.9, zorder=5)
                high = max(high, points.max())
            else:
                ax.text(position, high + 0.012, f"{median:.2f}", ha="center", fontsize=8.5, color="#333")
            tallest = max(tallest, high)

    ax.set_xticks(x)
    ax.set_xticklabels([f"{name}\n({counts[name]})" for name in GROUPS], fontsize=10)
    ax.set_ylim(0, tallest * 1.28)
    ax.set_ylabel("within-experiment\nmedian Spearman", fontsize=10)
    ax.set_title("Per-design ranking", fontsize=11, fontweight="bold", loc="left", pad=6)
    ax.legend(frameon=False, fontsize=9.5, loc="upper center", ncol=2, columnspacing=1.2, handlelength=1.2)


def main():
    stats, counts = statistics(scores())
    style()
    figure, ax = plt.subplots(figsize=(5.4, 4.4))
    draw(ax, stats, counts)
    save(figure, "panel_d_by_design", caption=CAPTION.format(minimum=DNA_MIN_ASOS))
    for name in GROUPS:
        medians = "  ".join(f"{m} {stats[name][m][0]:.3f}" for m, _ in COMPARED)
        print(f"  {name.replace(chr(10), ' '):16} {medians}  ({counts[name]} experiments)")


if __name__ == "__main__":
    main()
