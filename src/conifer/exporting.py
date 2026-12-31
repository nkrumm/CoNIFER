"""export：把重构后的数值导出为 BED 文本文件。

每行五列：染色体、起点、终点、探针名称、数值（%f 格式，6 位小数），与旧版一致。
"""

import os

import numpy as np

from .messages import info
from .probes import chromosome_label


class ExportError(ValueError):
    """导出过程中的输入错误。"""


def format_chromosome(label, probes, column):
    """把一条染色体的数值格式化为文本行。"""
    names = (str(name) for name in probes["name"])
    lines = [
        f"{label}\t{int(start)}\t{int(stop)}\t{name}\t{float(value):f}\n"
        for start, stop, name, value in zip(probes["start"], probes["stop"], names, column)
    ]
    return "".join(lines)


def export_sample(store, sample, handle):
    """把一个样本的全部染色体写入已打开的文本句柄。"""
    column_index = store.sample_column(sample)
    for chrom in store.chromosomes:
        probes = store.chromosome_probes(chrom)
        values = np.asarray(store.values[store.chromosome_slice(chrom), column_index], dtype=np.float64)
        handle.write(format_chromosome(chromosome_label(chrom), probes, values))


def resolve_output_path(output, sample):
    """输出位置是目录时写入其中的 <样本名>.bed，否则直接写入该路径。"""
    if os.path.isdir(output):
        return os.path.join(output, f"{sample}.bed")
    return output


def run_export(args):
    """执行 export 子命令。"""
    from .store import AnalysisStore

    store = AnalysisStore(args.input)
    if args.sample == "all":
        samples = list(store.samples)
        multiple = True
    else:
        samples = list(args.sample)
        multiple = len(samples) > 1
    if multiple:
        os.makedirs(args.output, exist_ok=True)
    info(f"准备导出 {len(samples)} 个样本到 {os.path.abspath(args.output)}")
    for sample in samples:
        path = resolve_output_path(args.output, sample) if multiple else args.output
        store.sample_column(sample)
        info(f"正在导出 {sample} 到 {path}")
        with open(path, "w", encoding="utf-8", newline="\n") as handle:
            export_sample(store, sample, handle)
