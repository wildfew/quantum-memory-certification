"""Render the Chinese summary and the research figure for the fixed Willow experiment."""

import json
import sys
from pathlib import Path

from partial import BASES, CASES, COUNTS, FAMILIES
from plot import NAMES, figure


def title(c):
    if c is None:
        return "无"
    if c == "full":
        return "全量"
    family = next(f for f in FAMILIES if c.startswith(f))
    return NAMES[family] + " " + c[len(family) :] + "%"


def render(report, folder):
    bases = report["bases"]
    sel = report["selection"]
    winner = sel["at_most_6_5"]
    confirm = sel["confirmation_arm"]
    c = report["confirmation"]
    replication = json.loads((folder / "results/replication.json").read_text())
    choices = replication["by_basis"]
    mixed = replication.get("balanced_mix_timing")
    headline = "按两批分别达标（每百次最多错 6.5 次）的标准，各读出对应的最快方案为"
    headline += f" X「{title(choices['X']['fastest_replicating'])}」、Z「{title(choices['Z']['fastest_replicating'])}」。"
    if mixed:
        headline += f"两种读出各占一半时，两批计时相加，合计省 {mixed['time_saved_percent']:.2f}% 的电脑解码时间。"
    out = [
        "Willow 只删部分辅助报警时的准确率与离线解码速度",
        "2026 年 12 月 8 日",
        "",
        headline,
        "",
        "两个真实的距离 7、30 轮文件各有 50,000 次实验。每种读出用后半段 25,000 次筛选，再用前半段 25,000 次验证入选项。下面的筛选计数取自后半段。每次判一个逻辑位。参照物是上一次检验过的本地 51 成员 Harmony 式解码器。用全量 1,440 位时，X 组错 1,496 次（5.984%），Z 组错 1,452 次（5.808%）。同批 Google 归档的全量错数分别为 1,475 次（5.900%）和 1,454 次（5.816%）。",
        "",
        "比较前把“每 100 次只错 6 次左右”定为 X 和 Z 各自实测错率都不超过 6.5%。先在所有达标的方案里，比较每套删法在两组中较小的耗时降幅，取其最大者。所有结果都指本次测试的固定删法。",
        "",
    ]
    if winner not in ("full", None):
        out.extend(
            [
                f"这个标准下，12 套部分删除方案中最快的是「{title(winner)}」。",
                f"三次计时的中位结果为 X 组少用 {bases['X']['cases'][winner]['median_time_saved_percent']:.2f}% 的时间，Z 组少用 {bases['Z']['cases'][winner]['median_time_saved_percent']:.2f}%。",
            ]
        )
    else:
        out.append("按预定标准，最快的达标选择是" + title(winner) + "。")
    out.extend([f"另用每组 5,000 条单独计时，复测「{title(confirm)}」。"])
    for b in BASES:
        t = c[b]
        v = bases[b]["cases"][confirm]
        out.append(
            f"  {b} 组错 {v['errors']:,}/25,000（{v['error_percent']:.3f}%）。复测这批 5,000 条时，全量 {t['full_seconds']:.3f} 秒，部分删除 {t['case_seconds']:.3f} 秒，耗时降幅 {t['time_saved_percent']:.2f}%，吞吐倍数 {t['throughput_ratio']:.3f}。"
        )
    out.extend(
        [
            "",
            "追加换批验证",
            "看到文件后半段部分方案的初步结果后，我们加了一个检查，规则见 replication_design.txt。把原筛选中两组均达标的所有部分删除方案和全量对照，用于同一文件前 25,000 条。这一部分来自另外五个制备设置。本次删法、权重和门槛都没有根据这部分的真实答案调整。",
        ]
    )
    for key in [
        k for k in CASES if all(k in replication["bases"][b]["cases"] for b in BASES)
    ]:
        x, z = [replication["bases"][b]["cases"][key] for b in BASES]
        out.append(
            f"  「{title(key)}」在前半段的 X / Z 错率为 {x['first_25000_error_percent']:.3f}% / {z['first_25000_error_percent']:.3f}%，两半合计每种读出 50,000 条的错率为 {x['all_50000_error_percent']:.3f}% / {z['all_50000_error_percent']:.3f}%。"
        )
    out.append(
        f"  若四个分组（X、Z 各两个文件半段）要分别都满足 6.5% 门槛，最快达标项为「{title(replication['fastest_replicating'])}」。"
    )
    out.extend(
        [
            "",
            "按读出基底分别选位置",
            "读出基底事先已知。也可以给 X 和 Z 各固定一套位置，筛选与追加验证规则见 basis_design.txt。",
        ]
    )
    for b in BASES:
        screened = sel["best_single_basis_at_most_6_5"][b]
        stable = replication["by_basis"][b]["fastest_replicating"]
        out.append(
            f"  {b} 在原测试半段，最快达标项为「{title(screened)}」。两半都达标的最快项是「{title(stable)}」。"
        )
        for key, row in replication["bases"][b]["cases"].items():
            out.append(
                f"    {title(key)}，前 / 后半错率 {row['first_25000_error_percent']:.3f}% / {row['last_25000_error_percent']:.3f}%。"
            )
        if stable not in (None, "full"):
            t = replication["by_basis"][b]["confirmations"][stable]
            out.append(
                f"    {b} 的这套删法在 5,000 条的顺序计时复测中，从 {t['full_seconds']:.3f} 秒降到 {t['case_seconds']:.3f} 秒，降幅 {t['time_saved_percent']:.2f}%。"
            )
    if "balanced_mix_timing" in replication:
        mix = replication["balanced_mix_timing"]
        out.append(
            f"  若 X、Z 各占一半，并为每种读出选用在两半都达标的最快方案，实测的两个 5,000 条批次合计用时由 {mix['full_seconds_sum']:.3f} 秒变为 {mix['selected_seconds_sum']:.3f} 秒，合计少用 {mix['time_saved_percent']:.2f}% 时间。"
        )
    out.extend(
        [
            "",
            f"仅看筛选用的后半段，若要求 X、Z 实测均不超过 6.0%，最快达标项为「{title(sel['at_most_6_0'])}」。全量 X 在额外半段错了 6.20%。",
            f"对筛选用的后半段，若要求在独立实验记录假设下，26 个错率的同时 95% 单侧上界也不超过 6.5%，达标项中最快的是「{title(sel['at_most_6_5_using_simultaneous_upper'])}」。原始记录的时间相关性会影响此推断。",
            "",
            "文件后半段三档删量的对照",
            "两种读出的主报警 744 位全保留，另外 696 位来自 24 个位置、每处 29 个时刻。三个预算按最近整数删去 70、139、209 位，相当于全部 1,440 位的 4.86%、9.65%、14.51%。每次实验都删同一套位置。",
        ]
    )
    for rate in COUNTS:
        pick = sel["by_rate"][str(rate)]
        case = pick["fastest_meeting_near_six"] or pick["lowest_worse_error"]
        reason = (
            "两组达标的最快方案"
            if pick["fastest_meeting_near_six"]
            else "此档四套删法都未达标，其中最高错率最低的方案"
        )
        x, z = [bases[b]["cases"][case] for b in BASES]
        out.append(
            f"  删 {rate}% 这一档，{reason}为「{title(case)}」。X / Z 错率为 {x['error_percent']:.3f}% / {z['error_percent']:.3f}%，中位耗时降幅为 {x['median_time_saved_percent']:.2f}% / {z['median_time_saved_percent']:.2f}%。"
        )
    out.extend(
        [
            "",
            "文件后半段全部方案的逐组数值",
            "方案 | X 错数/25000 | Z 错数/25000 | X 错率 | Z 错率 | X 耗时减少 | Z 耗时减少",
        ]
    )
    for key in CASES:
        x, z = [bases[b]["cases"][key] for b in BASES]
        out.append(
            f"{title(key)} | {x['errors']} | {z['errors']} | {x['error_percent']:.3f}% | {z['error_percent']:.3f}% | {x['median_time_saved_percent']:.2f}% | {z['median_time_saved_percent']:.2f}%"
        )
    out.extend(
        [
            "",
            "四种删法与判断依据",
            "每个比例都独立评估四种布置。第一种按 Google 公开先验中与主报警发生共同故障的强度，优先删较弱的空间位置。每次先删完一处的 29 个时刻，再删下一处。第二种从最后几轮往前删，其余两种按不同固定种子把位置打乱。每种布置的三个删量逐级包含，掩码仅从几何信息和参考模型生成，见 design.json 以及 results/masks。只在评分阶段读取真实逻辑标签。候选按原始概率最大似然合并，另外保存多数票作参考。",
            "删除后，将原始噪声机制的每个成分投影到保留位。如果两个成分各有可见端点，就保留其关联。只剩一个成分时，把相应故障概率合并到它的边际概率。相同签名的独立机制用奇数次发生的概率精确合并。重新建立所有候选图后，保留位实际记录的 0 和 1 作为唯一的逐次输入。两种读出均使用同一组 51 个成员种子。",
            "每档有多个可能的删法。这些实测给出我们实际找到的速度和代价，无法界定所有可能删法的理论最优值。公开的 Google 解码输出覆盖全量输入，部分删除用的是同一套本地重建软件。",
            "",
            "复现和计时",
            "原始记录为两个 SI1000 文件的一基行号 25,001 至 50,000，五种制备设置各占 5,000 条。先并行生成所有逐次结果。计时则在 Apple M4 单线程运行，采用单独的计时进程。模型读取、建图、预热和打分排除在外，输入提取、51 个成员的匹配与候选评分、结果合并计入用时。每一批轮换各方案运行顺序，计算各自与同批全量输入的配对耗时降幅。三次 1,000 条的计时批次各含每个制备设置的 200 条。复测的 5,000 条包含每个制备设置的 1,000 条。这四批从相同的 25,000 条中预先抽出，彼此不重叠。",
            "比较的是软件在已经记录下来的数据上用的时间。硬件测量和芯片实时反馈没有进入这次计时。每档挑出的最快项以同一删法在两种读出都达标为条件。个别读出、个别轮次的降幅可高于这个共同可达到的数。差异很小的排名会受计时波动影响。results/summary.json 有逐轮时间、分制备错数、逐次改变判断的计数与独立记录假设下的同时界。",
            "再次用另一种语言接口和单独的 DEM 文本解析器核对所有模型。预先指定的若干配置另外在每种制备设置取一条真实记录，独立计算 51 个成员的投票数、最高似然和多数票结论。所有方案均对三批共 3,000 条重新运行并与全数据结果逐字节比较，5,000 条确认批也完整复核。全量输出的三个字节逐次与此前冻结的结果一致。",
            "",
            "文件说明",
            "results/accuracy 里的 b8 文件每次实验占三字节，依次是最高似然判断、多数票判断及投 1 的成员数。results/timing 里的同名文件为实际计时的抽样批次，对应的 ns 文件记录输入提取、结果整理以及各成员的纳秒耗时。只使用 results/timing 的时间进行比较。results/independent 保存独立检查结果。",
            "",
            "命令",
            "在解压后的目录用 Python 3.10.9、Git 和 C++20 编译器运行。初次构建会从上游下载固定提交的 PyMatching 和 Stim 源码。",
            "  python3.10 -m venv .venv",
            "  source .venv/bin/activate",
            "  python -m pip install -r requirements.txt",
            "  python build.py build",
            "  python run.py prepare build/ensemble prepared fresh",
            "  python run.py accuracy build/ensemble prepared fresh --workers 8",
            "  python crosscheck.py prepared fresh",
            "  python run.py timing build/ensemble prepared fresh",
            "  python run.py confirm build/ensemble prepared fresh --candidate auto",
            "  python score.py fresh --require-confirmation --out fresh/summary.json",
            "  python replicate.py build/ensemble prepared fresh",
            "  python verify.py fresh ../inputs/willow_subset.zip",
            "  python plot.py fresh/summary.json fresh/tradeoff.png",
            "其他机器可以重现判断和错数，实测耗时及按耗时选中的最快项允许变化。",
            "",
            "数据及方法出处",
            "Google Quantum AI and Collaborators，Willow 原始记录，公开版本 1.0.0。原始文件子集依 CC BY 4.0 授权再分发。",
            "https://zenodo.org/records/13273331",
            "https://creativecommons.org/licenses/by/4.0/",
            "N. Shutty、M. Newman、B. Villalonga，Harmony 的公开方法。",
            "https://arxiv.org/html/2401.12434v3",
            "PyMatching 稀疏 Blossom 引擎 2.3.1。",
            "https://pypi.org/project/PyMatching/2.3.1/",
        ]
    )
    (folder / "先看实测结果.txt").write_text("\n".join(out) + "\n")
    figure(report, folder / "部分删除的错率与耗时.png")


if __name__ == "__main__":
    target = Path(sys.argv[1]).resolve()
    render(json.loads((target / "results/summary.json").read_text()), target)
