"""Figure 2 - TAUSO against the published tools, drawn from the panel modules onto one canvas.

    python assemble.py

Each panel module draws itself with draw(ax, statistics); run a module on its own for that panel alone.
"""

import matplotlib.pyplot as plt
import panel_a_ranking as a
import panel_b_shortlist as b
import panel_c_pick_placement as c
import panel_d_by_design as d
from _shared import save, scores, style


def main():
    frame = scores()
    stats_a = a.statistics(frame)
    shares_c, n_experiments_c, n_picks_c = c.statistics(frame)
    stats_d, counts_d = d.statistics(frame)

    style()
    figure = plt.figure(figsize=(12.0, 7.0))
    rows = figure.add_gridspec(2, 1, height_ratios=[1.0, 0.9], hspace=0.5)
    top = rows[0].subgridspec(1, 2, width_ratios=[1.15, 1.0], wspace=0.34)
    bottom = rows[1].subgridspec(1, 2, width_ratios=[0.95, 1.2], wspace=0.30)
    ax_a, ax_b = figure.add_subplot(top[0]), figure.add_subplot(top[1])
    ax_c, ax_d = figure.add_subplot(bottom[0]), figure.add_subplot(bottom[1])

    a.draw(ax_a, stats_a)
    b.draw(ax_b, b.statistics(frame))
    c.draw(ax_c, shares_c)
    d.draw(ax_d, stats_d, counts_d)
    for letter, ax, x in (("a", ax_a, -0.36), ("b", ax_b, -0.13), ("c", ax_c, -0.47), ("d", ax_d, -0.11)):
        ax.text(x, 1.08, letter, transform=ax.transAxes, fontsize=15, fontweight="bold")

    text = " ".join([
        a.caption(stats_a),
        b.CAPTION,
        c.CAPTION.format(picks=n_picks_c, n=n_experiments_c),
        d.CAPTION.format(minimum=d.DNA_MIN_ASOS),
    ])
    save(figure, "figure2", caption="**Figure 2** TAUSO against the published tools on the held-out test split. " + text)
    a.write_appendix(stats_a, frame)


if __name__ == "__main__":
    main()
