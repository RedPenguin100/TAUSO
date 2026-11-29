"""Panel a - how well each method orders ASOs, inside an experiment and across a cohort.

A screen (custom_id) is one gene, one cell line, one dose, assayed together, so ordering within it is
the question a design tool is actually asked. A cohort pools every screen run on one gene in one cell
line, so it spans different doses, delivery routes and gapmer architectures; ranking across those is
harder, and a method that has only learned the idiosyncrasies of individual screens loses its
advantage there. Each bar is the median over screens (or cohorts) and the whisker a bootstrap
interval over them, not over ASOs: a method is judged on how often it ranks a group well, not on how
many ASOs it happens to cover.

A tool whose median is below COLLAPSE_BELOW in both groupings is not drawn on its own: the panel
shows one row spanning the lowest to the highest of those medians. OligoGym is drawn by its best model
per featurizer, the `OligoGym·<featurizer>` columns. appendix() lists every method, including all of
OligoGym's models.
"""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from _shared import CID, COHORT, GREY, OUT, colour_of, median_ci, methods, per_screen_spearman, save, scores, style
from matplotlib.patches import Patch

GROUPS = ((CID, 1.0, "inside an experiment"), (COHORT, 0.42, "across a cohort"))
COLLAPSE_BELOW = 0.2
CAPTION = (
    "**a** Median Spearman between each method's score and measured knockdown, inside each experiment (solid) "
    "and inside each gene x cell-line cohort (light), over groups of at least 3 ASOs; whisker = 95% "
    "bootstrap CI over experiments or cohorts. OligoGym rows are its best model per featurizer (k-mers, "
    "one-hot, thermodynamic): XGBoost on sequence and chemistry only, fitted on train+val of the same split. "
    "The last row spans the lowest to the highest median of the {n} other published tools (OligoWalk, "
    "miRanda, sfold, PFRED), each below {cut} in both groupings; each is listed in the appendix table, "
    "as are all OligoGym models."
)


def drawn(method):
    """False for an OligoGym model other than its best per featurizer, which only the appendix lists."""
    return not (method.startswith("OligoGym") and method.count("·") == 3)


def listed(method):
    """False for the per-featurizer OligoGym column, which repeats one of the models the appendix lists."""
    return not (method.startswith("OligoGym") and method.count("·") == 1)


def statistics(frame):
    """{grouping: {method: (median, low, high)}} for every method."""
    return {group: {m: median_ci(per_screen_spearman(frame, m, group)) for m in methods(frame)}
            for group, _, _ in GROUPS}


def collapsed(stats):
    """Drawn methods whose median is below COLLAPSE_BELOW both inside an experiment and across a cohort."""
    return [m for m in stats[CID] if drawn(m)
            and stats[CID][m][0] < COLLAPSE_BELOW and stats[COHORT][m][0] < COLLAPSE_BELOW]


def appendix(stats, frame):
    """Every method's median and 95% CI in both groupings, best first."""
    rows = []
    for method in sorted((m for m in stats[CID] if listed(m)), key=lambda m: -stats[CID][m][0]):
        row = {"method": method}
        for group, _, label in GROUPS:
            median, low, high = stats[group][method]
            row.update({f"{label}: groups": len(per_screen_spearman(frame, method, group)), f"{label}: median": median,
                        f"{label}: CI low": low, f"{label}: CI high": high})
        rows.append(row)
    return pd.DataFrame(rows)


def write_appendix(stats, frame):
    table = appendix(stats, frame)
    OUT.mkdir(parents=True, exist_ok=True)
    table.to_csv(OUT / "appendix_ranking.csv", index=False)
    lines = ["| method | inside an experiment | across a cohort |", "|---|---|---|"]
    for _, row in table.iterrows():
        cells = [f"{row[f'{label}: median']:.2f} ({row[f'{label}: CI low']:.2f} to {row[f'{label}: CI high']:.2f}), "
                 f"n={row[f'{label}: groups']}" for _, _, label in GROUPS]
        lines.append(f"| {row['method']} | " + " | ".join(cells) + " |")
    (OUT / "appendix_ranking.md").write_text("\n".join(lines) + "\n")
    print(f"wrote {OUT / 'appendix_ranking.csv'} and .md")


def caption(stats):
    return CAPTION.format(n=len(collapsed(stats)), cut=COLLAPSE_BELOW)


def draw(ax, stats):
    hidden = collapsed(stats)
    names = sorted((m for m in stats[CID] if drawn(m) and m not in hidden),
                   key=lambda m: stats[CID][m][0] if np.isfinite(stats[CID][m][0]) else -9)
    rows = ["\n".join([f"{len(hidden)} other published tools", "(range, each below 0.2)"])] + names
    y = np.arange(len(rows))
    height = 0.44
    ranges = {}
    for (group, alpha, _), shift in zip(GROUPS, (+height / 2, -height / 2)):
        median = np.array([stats[group][m][0] for m in names])
        low = np.array([stats[group][m][1] for m in names])
        high = np.array([stats[group][m][2] for m in names])
        ax.barh(y[1:] + shift, median, height, color=[colour_of(m) for m in names], alpha=alpha,
                edgecolor="white", zorder=3)
        ax.errorbar(median, y[1:] + shift, xerr=np.vstack([median - low, high - median]), fmt="none",
                    ecolor="#444", elinewidth=0.9, capsize=2, zorder=4)
        for i, value in enumerate(median):
            end = high[i] if value >= 0 else low[i]
            ax.text(end + (0.006 if value >= 0 else -0.006), y[i + 1] + shift, f"{value:.2f}", va="center",
                    ha="left" if value >= 0 else "right", fontsize=7.5, color="#333")

        spread = [stats[group][m][0] for m in hidden]
        floor, ceiling = min(spread), max(spread)
        ax.barh(y[0] + shift, ceiling - floor, height, left=floor, color=GREY, alpha=alpha, edgecolor="white", zorder=3)
        ax.text(ceiling + 0.006, y[0] + shift, f"{floor:.2f} to {ceiling:.2f}".replace("-", "−"), va="center",
                ha="left", fontsize=7.5, color="#333")
        ranges[group] = (floor, ceiling)

    ax.set_yticks(y)
    ax.set_yticklabels(rows, fontsize=9)
    for label in ax.get_yticklabels():
        if label.get_text() == "TAUSO":
            label.set_fontweight("bold")
    ax.tick_params(axis="y", length=0)
    ax.axvline(0, color="#888", lw=0.8, zorder=2)
    lows = [stats[g][m][1] for g, _, _ in GROUPS for m in names] + [floor for floor, _ in ranges.values()]
    highs = [stats[g][m][2] for g, _, _ in GROUPS for m in names]
    span = max(highs) - min(lows)
    ax.set_xlim(min(lows) - 0.10 * span, max(highs) + 0.12 * span)
    ax.set_ylim(-0.6, len(rows) - 0.4)
    ax.set_xlabel("median Spearman", fontsize=10)
    ax.set_title("Ranking inside an experiment and across a cohort", fontsize=11, fontweight="bold", loc="left", pad=6)
    ax.legend(handles=[Patch(facecolor="#555", alpha=alpha, label=label) for _, alpha, label in GROUPS],
              frameon=False, fontsize=8.5, loc="center right", bbox_to_anchor=(1.0, 0.09))


def main():
    frame = scores()
    stats = statistics(frame)
    style()
    figure, ax = plt.subplots(figsize=(6.8, 3.6))
    draw(ax, stats)
    save(figure, "panel_a_ranking", caption=caption(stats))
    write_appendix(stats, frame)


if __name__ == "__main__":
    main()
