"""plot 与 plotcalls：绘制重构后的数值。

内容要素与旧版一致：全部样本的细线、高亮样本、第一个高亮样本的未平滑值、基因名、基因组坐标刻度。
绘图需要 matplotlib，未安装时给出安装提示。
"""

import os

import numpy as np

from .calling import smooth_values
from .messages import info, warn
from .probes import chromosome_label, parse_chromosome
from .store import AnalysisStore

# 未指定颜色时依次使用的颜色，与旧版一致
COLOR_CYCLE = ("r", "b", "g", "y")
Y_LIMIT = 3
GENE_LINE_SPACING = 0.1
GENE_TEXT_OFFSET = 0.25
CALL_BAR_HEIGHT = 2
CALL_BAR_WIDTH = 6


class PlotError(ValueError):
    """绘图输入错误。"""


def _require_matplotlib():
    try:
        import matplotlib
    except ImportError:
        raise ImportError(
            "绘图需要 matplotlib 库。请执行 pip install 'conifer[plot]'，或 pip install matplotlib。"
        ) from None
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    return plt


def parse_region(text):
    """解析形如 chr1:1000-2000 的区域字符串；也接受制表符分隔的三个字段。"""
    try:
        chrom, positions = text.split(":")
        start, stop = positions.split("-")
    except ValueError:
        try:
            chrom, start, stop = text.split("\t")
        except ValueError:
            raise PlotError(f"无法解析区域字符串 {text!r}，应形如 chr1:1000-2000") from None
    return parse_chromosome(chrom), int(start), int(stop)


def parse_sample_specs(samples):
    """解析 --sample 参数的每一项：<颜色>:<样本名> 或 <样本名>，返回（颜色, 样本名）列表。"""
    specs = []
    plain_index = 0
    for spec in samples:
        if ":" in spec:
            color, sample = spec.split(":", 1)
        else:
            color = COLOR_CYCLE[plain_index % len(COLOR_CYCLE)]
            sample = spec
            plain_index += 1
        specs.append((color, sample))
    return specs


def read_calls(path):
    """读取 call 子命令的输出文件。"""
    calls = []
    with open(path, encoding="utf-8") as handle:
        handle.readline()
        for line in handle:
            fields = line.split()
            if len(fields) != 5:
                raise PlotError(f"判定文件 {path} 中有一行的列数不是 5：{line.strip()!r}")
            sample, chrom, start, stop, state = fields
            calls.append(
                {"sampleID": sample, "chromosome": parse_chromosome(chrom), "start": int(start), "stop": int(stop), "state": state}
            )
    return calls


def plot_raw_values(axis, values, color):
    """以竖线画出未平滑的数值：从 0 到每个值。"""
    zeros = np.zeros(len(values))
    positions = np.repeat(np.arange(len(values)), 3)
    stems = np.vstack([zeros, values, zeros]).T.ravel()
    axis.plot(positions, stems, color=color, marker=None, linewidth=1)


def plot_genes(axis, names):
    """在图下方标注基因名，同一基因的全部探针画一条横线。"""
    from matplotlib.lines import Line2D

    names = np.asarray(names, dtype=str)
    counter = 0
    previous = None
    for gene in names:
        if gene == previous or gene == "None":
            continue
        where = np.flatnonzero(names == gene)
        start = int(where.min())
        stop = int(where.max()) + 1
        height = -2 - counter * GENE_LINE_SPACING
        axis.add_line(
            Line2D(
                [start - 0.5, stop - 0.5],
                [height, height],
                color=(102 / 255, 33 / 255, 168 / 255, 0.6),
                linewidth=5,
                linestyle="-",
                alpha=0.5,
                solid_capstyle="butt",
            )
        )
        axis.text(stop + GENE_TEXT_OFFSET, height, gene, ha="left", va="center", fontsize=6)
        counter += 1
        previous = gene
        if counter > 5:
            counter = 0


def plot_genomic_coordinates(axis, starts):
    """横轴刻度标注探针的基因组坐标。"""
    count = len(starts)
    if count == 0:
        return
    step = count // 5
    ticks = list(range(count)) if step == 0 else list(range(0, count, step))
    if step != 0:
        # 最后一个刻度会落到图外，改用倒数第二个坐标
        ticks[-1] -= 1
    labels = [f"{int(starts[index]):,}" for index in ticks if index < count]
    axis.set_xticks(ticks[: len(labels)], labels, fontsize=10)


def _finish(axis, n_exons, title):
    axis.set_xlim(0, n_exons)
    axis.set_ylim(-Y_LIMIT, Y_LIMIT)
    axis.set_title(title)
    axis.set_xlabel("Position")
    axis.set_ylabel("SVD-ZRPKM Values")


def _region_title(chrom, start, stop):
    return f"{chromosome_label(chrom)}: {start:,} - {stop:,}"


def run_plot(args):
    """执行 plot 子命令。"""
    plt = _require_matplotlib()
    store = AnalysisStore(args.input)
    chrom, start, stop = parse_region(args.region)
    rows = store.rows_within(chrom, start, stop)
    if rows.size == 0:
        raise PlotError(f"区域 {args.region} 内没有探针。")
    values = store.chromosome_values(chrom)[rows, :]
    probes = store.chromosome_probes(chrom)[rows]
    smoothed = smooth_values(values)

    figure = plt.figure(figsize=(10, 5))
    axis = figure.add_subplot(111)
    axis.plot(smoothed, linewidth=0.3, color="k")
    if args.sample != "none":
        for index, (color, sample) in enumerate(parse_sample_specs(args.sample)):
            column = store.sample_column(sample)
            axis.plot(smoothed[:, column], linewidth=1, color=color, label=sample)
            if index == 0:
                plot_raw_values(axis, values[:, column], color)
        axis.legend(prop={"size": 10}, frameon=False)
    plot_genes(axis, probes["name"])
    plot_genomic_coordinates(axis, probes["start"])
    _finish(axis, values.shape[0], _region_title(chrom, start, stop))
    figure.savefig(args.output)
    plt.close(figure)
    info(f"图像已写入 {args.output}")


def run_plotcalls(args):
    """执行 plotcalls 子命令。"""
    plt = _require_matplotlib()
    from matplotlib.lines import Line2D

    calls = read_calls(args.calls)
    store = AnalysisStore(args.input)
    os.makedirs(args.outputdir, exist_ok=True)
    for call in calls:
        chrom, sample = call["chromosome"], call["sampleID"]
        label = chromosome_label(chrom)
        rows = store.rows_within(chrom, call["start"], call["stop"])
        if rows.size == 0:
            warn(f"判定 {label}:{call['start']}-{call['stop']} 内没有探针，已跳过。")
            continue
        column = store.sample_column(sample)
        window = slice(max(int(rows[0]) - args.window, 0), int(rows[-1]) + args.window)
        values = store.chromosome_values(chrom)[window, :]
        probes = store.chromosome_probes(chrom)[window]
        smoothed = smooth_values(values)

        figure = plt.figure(figsize=(10, 5))
        axis = figure.add_subplot(111)
        axis.plot(smoothed, linewidth=0.3, color="k")
        axis.plot(smoothed[:, column], linewidth=1, color="r", label=sample)
        plot_raw_values(axis, values[:, column], "r")
        axis.legend(prop={"size": 10}, frameon=False)
        plot_genes(axis, probes["name"])
        plot_genomic_coordinates(axis, probes["start"])
        bar_start = np.flatnonzero(probes["start"] == call["start"])
        bar_stop = np.flatnonzero(probes["stop"] == call["stop"])
        if bar_start.size and bar_stop.size:
            axis.add_line(
                Line2D(
                    [int(bar_start[0]), int(bar_stop[0])],
                    [CALL_BAR_HEIGHT, CALL_BAR_HEIGHT],
                    color="k",
                    linewidth=CALL_BAR_WIDTH,
                    linestyle="-",
                    alpha=1,
                    solid_capstyle="butt",
                )
            )
        else:
            warn(f"判定 {label}:{call['start']}-{call['stop']} 的边界与探针坐标不对应，未画出标记线。")
        _finish(axis, values.shape[0], _region_title(chrom, call["start"], call["stop"]))
        output = os.path.join(args.outputdir, f"{label}_{call['start']}_{call['stop']}_{sample}.png")
        figure.savefig(output)
        plt.close(figure)
    info(f"已为 {len(calls)} 个判定生成图像，输出目录 {args.outputdir}")


def plot_scree(singular_values, chromosomes, n_samples, path):
    """绘制碎石图：每条染色体一条奇异值曲线。"""
    plt = _require_matplotlib()
    figure = plt.figure(figsize=(10, 5))
    axis = figure.add_subplot(111)
    for chrom in chromosomes:
        axis.plot(singular_values[str(chrom)], label=f"chr{chrom}", linewidth=0.5)
    axis.set_title("Scree plot")
    if n_samples < 50:
        axis.set_xlim(0, n_samples)
        axis.set_xlabel("S values")
    else:
        axis.set_xlim(0, 50)
        axis.set_xlabel("S values (only first 50 plotted)")
    axis.set_ylabel("Relative contributed variance")
    figure.savefig(path)
    plt.close(figure)
