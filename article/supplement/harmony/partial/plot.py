"""Draw a two-panel research figure from the final paired results."""

import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
from matplotlib import font_manager
from matplotlib import pyplot as plt
from matplotlib.ticker import FuncFormatter, MaxNLocator
from partial import COUNTS, FAMILIES

NAMES = {
    "sites": "优先删关联较弱的位置",
    "late": "从最后几轮删起",
    "randA": "随机位置 A",
    "randB": "随机位置 B",
}
COLORS = {"sites": "#176E62", "late": "#B65314", "randA": "#4B6AA0", "randB": "#8D638A"}
MARKS = {"sites": "o", "late": "s", "randA": "^", "randB": "D"}


def figure(report, dest):
    fonts = [
        Path("/System/Library/Fonts/STHeiti Medium.ttc"),
        Path("/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc"),
    ]
    available = next((p for p in fonts if p.is_file()), None)
    if available:
        font_manager.fontManager.addfont(str(available))
        plt.rcParams["font.family"] = [
            font_manager.FontProperties(fname=str(available)).get_name(),
            "DejaVu Sans",
        ]
    plt.rcParams.update(
        {
            "axes.spines.right": False,
            "axes.spines.top": False,
            "axes.unicode_minus": False,
            "font.size": 11,
            "axes.edgecolor": "#8C989D",
            "axes.titlecolor": "#192F33",
            "text.color": "#182F34",
            "xtick.color": "#415559",
            "ytick.color": "#415559",
            "legend.frameon": False,
            "savefig.facecolor": "white",
        }
    )
    fig, axes = plt.subplots(2, 1, figsize=(7.5, 7.8), sharex=True)
    d = report["selection"]["candidates"]
    target = report["selection"]["at_most_6_5"]
    for family in FAMILIES:
        keys = ["full"] + [f"{family}{r}" for r in COUNTS]
        percent = [0, *COUNTS]
        for ax, metric in zip(
            axes, ("worse_error_percent", "common_time_saved_percent")
        ):
            ys = [d[k][metric] for k in keys]
            ax.plot(
                percent,
                ys,
                color=COLORS[family],
                marker=MARKS[family],
                label=NAMES[family],
                markersize=5,
                linewidth=1.6,
                zorder=3,
                alpha=0.94,
            )
    fig.subplots_adjust(left=0.13, right=0.96, top=0.755, bottom=0.126, hspace=0.4)
    fig.text(
        0.13, 0.95, "Willow 部分报警删除实验", fontsize=20, ha="left", fontweight="bold"
    )
    fig.text(
        0.13,
        0.908,
        "距离 7，30 轮。每种读出取文件后半段 25,000 次，每条线是一套固定删法。",
        fontsize=10.5,
        ha="left",
    )
    axes[0].set_title("X、Z 两组中较高的错率", loc="left", fontsize=13, pad=10)
    axes[1].set_title("X、Z 两组中较小的耗时降幅", loc="left", fontsize=13, pad=10)
    axes[0].axhline(6.5, color="#455A59", ls="--", lw=1, zorder=1)
    ylo, yhi = axes[0].get_ylim()
    axes[0].set_ylim(min(ylo, 5.8), max(yhi, 6.72))
    axes[0].axhspan(axes[0].get_ylim()[0], 6.5, color="#EFF6F1", zorder=0)
    axes[0].text(
        0.015,
        6.5,
        " 6.5% 门槛",
        transform=axes[0].get_yaxis_transform(),
        va="bottom",
        fontsize=9,
        color="#435A52",
    )
    axes[1].axhline(0, color="#899397", lw=0.9, zorder=1)
    for ax in axes:
        ax.grid(axis="y", alpha=0.23, lw=0.65)
        ax.yaxis.set_major_locator(MaxNLocator(nbins=6))
        ax.yaxis.set_major_formatter(FuncFormatter(lambda v, pos: f"{v:g}%"))
        ax.set_xlim(-1.5, 31.5)
    if target and target != "full":
        family = next(f for f in FAMILIES if target.startswith(f))
        x = int(target[len(family) :])
        for ax, metric in zip(
            axes, ("worse_error_percent", "common_time_saved_percent")
        ):
            ax.scatter(
                [x],
                [d[target][metric]],
                s=140,
                facecolors="none",
                edgecolors="#16322D",
                lw=1.2,
                zorder=5,
            )
    axes[1].set_xticks([0, 10, 20, 30], ["0%", "10%", "20%", "30%"])
    axes[1].set_xlabel("删掉的辅助报警位，占全部 696 个辅助位的比例", labelpad=8)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(
        handles,
        labels,
        loc="upper left",
        bbox_to_anchor=(0.118, 0.888),
        ncol=2,
        fontsize=9.15,
        columnspacing=1.7,
        handlelength=2.0,
    )
    footer = "计时取三批各 1,000 次的成对降幅中位数，逐组比较。"
    if target and target != "full":
        footer += "空心圈为两组错率均达标时选出的方案。"
    fig.text(0.13, 0.035, footer, ha="left", fontsize=8.8, color="#485D60")
    fig.savefig(dest, dpi=165)
    plt.close(fig)


if __name__ == "__main__":
    figure(json.loads(Path(sys.argv[1]).read_text()), Path(sys.argv[2]))
