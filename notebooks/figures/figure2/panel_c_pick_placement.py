"""Panel c - where each method's shortlist falls among the measured ASOs of its experiment.

Per experiment a method's top 5% are the ASOs it would test first. Each is placed in a band by where its
measured inhibition ranks among all ASOs of that experiment, and the bands are pooled over experiments.
The baseline is what picking at random gives: the bands hold 25, 25, 25, 15 and 10% of an experiment.
"""

import matplotlib.pyplot as plt
import numpy as np
from _shared import CID, INHIBITION, MIN_ROWS, save, scores, style

SHORTLIST = 0.05
METHODS = ("OligoGym·k-mers", "OligoAI", "TAUSO")
ORDER = ("baseline",) + METHODS
LABEL = {"baseline": "baseline", "OligoGym·k-mers": "OligoGym k-mers", "OligoAI": "OligoAI", "TAUSO": "TAUSO"}
BANDS = ("bottom quartile", "25-50%", "50-75%", "75-90%", "top\n10%")
EDGES = (0.25, 0.5, 0.75, 0.9)
BASELINE = (0.25, 0.25, 0.25, 0.15, 0.10)
COLOURS = ("#B2182B", "#EF8A62", "#D9D9D9", "#8FC3A9", "#1B7837")
WHITE_TEXT = (True, False, False, False, True)
NARROW = 0.06
"""A band narrower than this carries its number above the bar."""

CAPTION = (
    "**c** Where each method's top-5% picks fall among the measured ASOs of their experiment "
    "({picks:,} picks in {n} experiments). Bands: the bottom quartile, 25-50%, 50-75%, 75-90% and the top 10% "
    "of an experiment's ASOs by measured inhibition. Baseline: the shares picking at random gives."
)


def statistics(frame):
    """{method: shares of its picks in the five bands}, plus the number of experiments and picks."""
    ranks = {m: [] for m in METHODS}
    n_experiments = 0
    for _, screen in frame.groupby(CID):
        if len(screen) < MIN_ROWS or screen[INHIBITION].nunique() <= 1 or screen[list(METHODS)].isna().any().any():
            continue
        n_experiments += 1
        k = max(1, int(round(SHORTLIST * len(screen))))
        percentile = screen[INHIBITION].rank(pct=True).to_numpy()
        for method in METHODS:
            ranks[method].append(percentile[np.argsort(-screen[method].to_numpy(float))[:k]])
    shares = {"baseline": np.array(BASELINE)}
    for method in METHODS:
        picked = np.concatenate(ranks[method])
        shares[method] = np.bincount(np.digitize(picked, EDGES, right=True), minlength=len(BANDS)) / len(picked)
    return shares, n_experiments, len(picked)


def draw(ax, shares):
    n = len(ORDER)
    for row, method in enumerate(ORDER):
        y = n - 1 - row
        left, above = 0.0, []
        for band, share in enumerate(shares[method]):
            ax.barh(y, share * 100, left=left, height=0.56, color=COLOURS[band], edgecolor="white", zorder=3)
            text = f"{share * 100:.0f}%" if share * 100 >= 9.5 else f"{share * 100:.1f}%"
            if share >= NARROW:
                ax.text(left + share * 50, y, text, ha="center", va="center", fontsize=8.5,
                        color="white" if WHITE_TEXT[band] else "#222", zorder=4)
            else:
                above.append((left + share * 50, text, COLOURS[band]))
            left += share * 100
        for k, (centre, text, colour) in enumerate(above):
            sign = 1 if k % 2 == 0 else -1
            x = max(0.3, centre - 1.8)
            ax.plot([centre, centre], [y + sign * 0.28, y + sign * 0.35], color=colour, lw=0.8, zorder=4)
            ax.text(x, y + sign * 0.36, text, ha="left", va="bottom" if sign > 0 else "top", fontsize=8.5,
                    fontweight="bold", color=colour)
    left = 0.0
    for band, share in enumerate(BASELINE):
        ax.text(left + share * 50, n - 1 + 0.40, BANDS[band], ha="center", va="bottom", fontsize=8, color="#444",
                linespacing=0.95)
        left += share * 100
    ax.set_yticks(range(n))
    ax.set_yticklabels([LABEL[m] for m in ORDER[::-1]], fontsize=10)
    ax.set_xlim(0, 100)
    ax.set_ylim(-0.75, n - 0.1)
    ax.set_xlabel("% of each method's top-5% picks", fontsize=9.5)
    ax.set_title("Where the top-5% picks fall in their experiment", fontsize=10.5, fontweight="bold", loc="left", pad=24)
    ax.tick_params(axis="y", length=0)


def main():
    shares, n_experiments, n_picks = statistics(scores())
    style()
    figure, ax = plt.subplots(figsize=(5.8, 3.7))
    draw(ax, shares)
    save(figure, "panel_c_pick_placement", caption=CAPTION.format(picks=n_picks, n=n_experiments))
    for method in ORDER:
        print(f"  {method:16} " + "  ".join(f"{s * 100:5.1f}" for s in shares[method]))


if __name__ == "__main__":
    main()
