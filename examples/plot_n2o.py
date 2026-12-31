"""Optional figure for the worked example. Pass the default output directory."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt

from trace_n2o import analyze


def plot(data, output, zh):
    def tr(en, cn):
        return cn if zh else en

    ink, dim = "#132E46", "#496173"
    blue, green, orange = "#2056A4", "#00796B", "#B84A14"
    plt.rcParams.update(
        {
            "font.family": "Noto Sans CJK JP" if zh else "DejaVu Sans",
            "text.color": ink,
            "axes.labelcolor": dim,
            "xtick.color": dim,
            "ytick.color": dim,
            "font.size": 10,
            "axes.edgecolor": "#C4D1D9",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.spines.left": False,
        }
    )
    fig, (a, b) = plt.subplots(
        1, 2, figsize=(11.6, 4), gridspec_kw={"width_ratios": [1.75, 1]}
    )
    fig.subplots_adjust(left=0.052, right=0.964, bottom=0.16, top=0.754, wspace=0.34)
    for ax in (a, b):
        ax.grid(axis="y", color="#E3EBEF")
        ax.set_axisbelow(True)
        ax.tick_params(length=0, pad=7)
        ax.set_xlabel(tr("Saved frame", "保存帧序号"), labelpad=6)

    def title(ax, label, note):
        ax.text(0, 1.25, label, transform=ax.transAxes, weight="bold", fontsize=14)
        ax.text(0, 1.10, note, transform=ax.transAxes, color=dim, fontsize=10)

    title(
        a,
        tr("Three ways to count N$_2$O", "N$_2$O 的三种计数"),
        tr("Same trajectory  /  40 saved frames", "同一条轨迹  /  40 帧"),
    )
    t, current, entries, unique = zip(*data["series"])
    for values, color, name, style in [
        (entries, blue, tr("Entries", "累计出现"), "-"),
        (unique, orange, tr("Triples", "不同三元组"), "--"),
        (current, green, tr("Present", "当帧存量"), "-"),
    ]:
        a.plot(t, values, color=color, lw=2.35, ls=style)
        a.scatter(t[-1], values[-1], color=color, s=30)
        a.text(
            41.5,
            values[-1],
            f"{values[-1]}  {name}",
            va="center",
            color=color,
            weight="bold",
        )
    a.set(
        xlim=(1, 52),
        ylim=(0, 112),
        xticks=[1, 10, 20, 30, 40],
        yticks=[0, 25, 50, 75, 100],
    )
    title(
        b,
        tr("A one-frame contact", "只持续一帧的接触"),
        tr("Distance (Å)   /   N 669  ·  O 831", "距离 (Å)   /   N 669  ·  O 831"),
    )
    t, y, _ = zip(*data["contacts"])
    b.axhspan(1.8, 1.95, color="#E3F4F1")
    b.axhline(1.95, ls="--", lw=1.4, color=green)
    b.text(9.36, 1.89, tr("Cutoff 1.950", "截断 1.950"), color=green, fontsize=9)
    b.plot(t, y, lw=2, color=ink)
    for x, v, selected in data["contacts"]:
        b.scatter(x, v, s=63, color=green if selected else ink, zorder=3)
        b.text(
            x,
            v + (0.055 if not selected else -0.091),
            f"{v:.3f}",
            ha="center",
            weight="bold",
            color=green if selected else ink,
        )
    b.set(
        xlim=(7.72, 10.28), ylim=(1.8, 2.67), xticks=t, yticks=[1.8, 2.0, 2.2, 2.4, 2.6]
    )
    fig.savefig(output, dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument(
        "--zh", action="store_true", help="Chinese labels, requires Noto Sans CJK"
    )
    args = parser.parse_args()
    plot(
        analyze(args.directory),
        args.directory / ("n2o_zh.png" if args.zh else "n2o.png"),
        args.zh,
    )
