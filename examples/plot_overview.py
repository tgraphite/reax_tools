"""Plot the 40-frame energetic.xyz example from a ReaxTools output directory."""

import argparse
from pathlib import Path
import re

from compare_runs import BONDS, CHANNEL, SPECIES, parse_channel, reactions, read_run


def stages(root):
    # Each transition belongs to exactly one window. Net within an event first.
    totals, gains, losses = ([0] * 3 for _ in range(3))
    for end, left, right in reactions(root):
        i = (end - 2) // 13
        change = right.count("H2O") - left.count("H2O")
        totals[i] += 1
        gains[i] += max(0, change)
        losses[i] += max(0, -change)
    return totals, gains, losses


def formula(name):
    return "$\\mathrm{" + re.sub(r"(\d+)", r"_{\1}", name) + "}$"


def plot(root, output, zh):
    import matplotlib.pyplot as plt

    species, bonds, events, _, flow = read_run(
        root, SPECIES.split(","), BONDS.split(","), parse_channel(CHANNEL)
    )
    if len(events) != 39:
        raise ValueError("Use the bundled 40-frame energetic.xyz trajectory")
    totals, gains, losses = stages(root)

    def tr(en, cn):
        return cn if zh else en

    ink, muted, grid = "#152F47", "#456074", "#DFE7EC"
    teal, blue, orange, purple = "#007B73", "#2162AC", "#C05318", "#764C97"
    plt.rcParams.update(
        {
            "font.family": "Noto Sans CJK JP" if zh else "DejaVu Sans",
            "text.color": ink,
            "axes.labelcolor": muted,
            "font.size": 11,
            "xtick.color": muted,
            "ytick.color": muted,
            "axes.edgecolor": grid,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.spines.left": False,
        }
    )
    fig, ((a, b), (c, d)) = plt.subplots(2, 2, figsize=(12, 6.5))
    fig.subplots_adjust(
        left=0.065, right=0.97, top=0.89, bottom=0.083, hspace=0.64, wspace=0.24
    )

    for ax, title in zip(
        [a, b, c, d],
        [
            tr("A   Molecule counts", "A   物种含量  /  分子数"),
            tr("B   Bond counts relative to the start", "B   化学键数量相对起点的变化"),
            tr(
                "C   Water balance over 13 intervals per stage",
                "C   各阶段水分子收支  /  每段 13 个采样间隔",
            ),
            tr(
                "D   Selected net transfers (atom counts)",
                "D   反应网络局部  /  净转移原子数",
            ),
        ],
    ):
        ax.set_title(title, loc="left", pad=15, fontsize=13, weight="bold", color=ink)
        ax.tick_params(length=0, pad=6)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color=grid, lw=0.8)
    for ax in (a, b):
        ax.set_xticks([1, 14, 27, 40])
        ax.set_xlim(1, 49)
        ax.set_xlabel(tr("Saved frame", "保存帧序号"), labelpad=3)
        for x in (14, 27):
            ax.axvline(x, ls=":", color="#B3C2CC", lw=1.1)
    a.set_ylim(-6, 168)
    a.set_yticks([0, 40, 80, 120, 160])
    b.set_ylim(-180, 180)
    b.set_yticks([-160, -80, 0, 80, 160])

    def curve(ax, y, color, label, height):
        ax.plot(range(1, 41), y, color=color, lw=2.2)
        ax.scatter([40], [y[-1]], color=color, s=16)
        ax.text(41.2, height, label, color=color, va="center", fontsize=11)

    for name, color, h in [
        ("H3N", blue, 148),
        ("H2O", teal, 69),
        ("N3O4", purple, 24),
        ("H4N", orange, 0),
    ]:
        curve(a, species[name], color, formula(name), h)
    for name, color in [("O-H", teal), ("N-H", orange), ("N-N", purple)]:
        y = bonds[name]
        curve(b, [v - y[0] for v in y], color, name.replace("-", "–"), y[-1] - y[0])

    c.set_xticks(range(3), tr(["Early", "Middle", "Late"], ["前段", "中段", "后段"]))
    c.set_yticks([0, 20, 40, 60])
    c.set_ylim(0, 78)
    for offset, nums, color, label in [
        (-0.17, gains, teal, tr("Gained", "增加")),
        (0.17, losses, orange, tr("Lost", "减少")),
    ]:
        bars = c.bar(
            [i + offset for i in range(3)], nums, 0.30, label=label, color=color
        )
        for bar, val in zip(bars, nums):
            c.text(
                bar.get_x() + 0.15,
                val + 1,
                str(val),
                ha="center",
                va="bottom",
                color=color,
                weight="bold",
            )
    c.legend(loc="upper right", ncol=2, frameon=False, bbox_to_anchor=(1, 1.05))
    for i, n in enumerate(totals):
        c.text(
            i,
            -0.235,
            tr(f"{n} total events", f"总事件 {n} 次"),
            transform=c.get_xaxis_transform(),
            ha="center",
            fontsize=10,
            color=muted,
        )
    d.set_axis_off()
    pos = {
        "H4N": (0.09, 0.84),
        "H3N": (0.5, 0.84),
        "H2O": (0.09, 0.46),
        "HN3O4": (0.5, 0.46),
        "N3O4": (0.09, 0.04),
        "N3O3": (0.5, 0.04),
        "NO2": (0.92, 0.04),
    }
    pairs = [
        ("H4N", "H3N"),
        ("H4N", "H2O"),
        ("HN3O4", "H2O"),
        ("N3O4", "HN3O4"),
        ("N3O4", "N3O3"),
        ("HN3O4", "N3O3"),
        ("N3O3", "NO2"),
    ]
    for name, (x, y) in pos.items():
        d.text(
            x,
            y,
            formula(name),
            ha="center",
            va="center",
            fontsize=12,
            bbox=dict(boxstyle="round,pad=.32", fc="#EDF3F7", ec="none"),
        )
    for src, dst in pairs:
        n = flow[src, dst] - flow[dst, src]
        x, y = pos[src]
        u, v = pos[dst]
        color = teal if dst == "H2O" else blue
        pad = 15 if x == u else (25 if y != v else 30)
        d.annotate(
            "",
            xy=(u, v),
            xytext=(x, y),
            arrowprops=dict(
                arrowstyle="-|>",
                color=color,
                shrinkA=pad,
                shrinkB=pad,
                lw=1 + n / 150,
                mutation_scale=13,
            ),
        )
        d.text(
            (x + u) / 2 + (0.045 if x == u else 0),
            (y + v) / 2 + (0.075 if y == v else 0),
            str(n),
            ha="center",
            va="center",
            color=color,
            fontsize=10,
            weight="bold",
            bbox=dict(fc="white", ec="none", pad=1),
        )
    fig.savefig(output, dpi=160, bbox_inches="tight", pad_inches=0.22)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("--zh", action="store_true")
    parser.add_argument("-o", type=Path)
    args = parser.parse_args()
    plot(
        args.run,
        args.o or args.run / ("overview_zh.png" if args.zh else "overview.png"),
        args.zh,
    )
