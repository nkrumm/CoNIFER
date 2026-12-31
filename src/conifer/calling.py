"""call：对重构后的数值矩阵做平滑与阈值判定，输出拷贝数变异候选区间。

科学语义与旧版一致（见设计文档第 5.3 节）：
  1. 平滑：15 点布莱克曼窗，边缘零填充；
  2. 候选区间：平滑值不低于阈值判为重复，不高于阈值的相反数判为缺失；
  3. 边界细化：候选区间向两侧扩展到位于均值加减 3 倍标准差带内的最近探针；
  4. 合并：起点不大于前一段终点的区间合并为一段。
"""

import numpy as np

from .messages import info
from .probes import chromosome_label

# 平滑窗口的探针数，与旧版一致
SMOOTH_WINDOW = 15
# 边界细化时使用的标准差倍数
REFINE_SD_MULTIPLIER = 3

HEADER = ("sampleID", "chromosome", "start", "stop", "state")


class CallError(ValueError):
    """判定过程中的输入或参数错误。"""


def smooth_values(values, window=SMOOTH_WINDOW):
    """逐样本做布莱克曼窗平滑；values 的形状为探针数乘样本数。"""
    if window <= 0 or window % 2 == 0:
        raise CallError(f"平滑窗口必须是正奇数，当前为 {window}")
    weights = np.blackman(window)
    weights = weights / weights.sum()
    half = (window - 1) // 2
    out = np.empty(values.shape, dtype=np.float64)
    for column in range(values.shape[1]):
        out[:, column] = np.convolve(values[:, column], weights)[half:-half]
    return out


def find_runs(mask):
    """返回布尔序列中取值为真的区段列表，每段为（起点下标, 终点下标），左闭右开。"""
    flags = np.asarray(mask, dtype=bool)
    if flags.size == 0:
        return []
    bounds = list(np.flatnonzero(flags[1:] != flags[:-1]) + 1)
    if flags[0]:
        bounds.insert(0, 0)
    if flags[-1]:
        bounds.append(int(flags.size))
    return [(int(bounds[index]), int(bounds[index + 1])) for index in range(0, len(bounds), 2)]


def merge_calls(calls):
    """合并区间：按起点排序后，起点不大于前一段终点的区间并入前一段。"""
    if not calls:
        return []
    ordered = sorted(calls, key=lambda call: call[0])
    merged = []
    start, stop = ordered[0]
    for begin, end in ordered[1:]:
        if begin <= stop:
            stop = max(stop, end)
        else:
            merged.append((start, stop))
            start, stop = begin, end
    merged.append((start, stop))
    return merged


def _last_index(condition, default):
    """条件为真的最后一个下标；没有则为 default。"""
    found = np.flatnonzero(condition)
    return int(found[-1]) if found.size else default


def _first_index(condition, default):
    """条件为真的第一个下标；没有则为 default。"""
    found = np.flatnonzero(condition)
    return int(found[0]) if found.size else default


def _refine(sample_values, mean, sd, runs, duplication):
    """按旧版规则细化候选区间的边界，返回探针下标区间列表。"""
    n_exons = sample_values.shape[0]
    coordinates = []
    for start, stop in runs:
        if duplication:
            new_start = _last_index(sample_values[:start] < mean[:start] + REFINE_SD_MULTIPLIER * sd[:start], 0)
            new_stop = stop + _first_index(
                sample_values[stop:] < mean[stop:] + REFINE_SD_MULTIPLIER * sd[stop:], n_exons - 1
            )
        else:
            new_start = _last_index(sample_values[:start] > -mean[:start] - REFINE_SD_MULTIPLIER * sd[:start], 0)
            new_stop = stop + _first_index(
                sample_values[stop:] > -mean[stop:] - REFINE_SD_MULTIPLIER * sd[stop:], n_exons - 1
            )
        coordinates.append((new_start, new_stop))
    return coordinates


def call_chromosome(values, samples, label, starts, stops, threshold):
    """对一条染色体做判定，返回按旧版顺序排列的记录列表。

    values 的形状为探针数乘样本数；starts 与 stops 为探针的基因组坐标。
    输出顺序：逐样本，每个样本先缺失后重复。
    """
    smoothed = smooth_values(values)
    mean = smoothed.mean(axis=1)
    sd = smoothed.std(axis=1)
    calls = []
    for column, sample in enumerate(samples):
        sample_values = smoothed[:, column]
        for state, duplication in (("del", False), ("dup", True)):
            mask = sample_values >= threshold if duplication else sample_values <= -threshold
            runs = find_runs(mask)
            if not runs:
                continue
            coordinates = _refine(sample_values, mean, sd, runs, duplication)
            for start, stop in merge_calls(coordinates):
                calls.append(
                    {
                        "sampleID": str(sample),
                        "chromosome": label,
                        "start": int(starts[start]),
                        "stop": int(stops[stop]),
                        "state": state,
                    }
                )
    return calls


def call_store(store, threshold):
    """对整个存储目录做判定。"""
    calls = []
    for chrom in store.chromosomes:
        label = chromosome_label(chrom)
        info(f"正在处理 {label}")
        values = store.chromosome_values(chrom)
        probes = store.chromosome_probes(chrom)
        calls.extend(
            call_chromosome(values, store.samples, label, probes["start"], probes["stop"], threshold)
        )
    return calls


def write_calls(path, calls):
    """写出判定结果文件。"""
    with open(path, "w", encoding="utf-8", newline="\n") as handle:
        handle.write("\t".join(HEADER) + "\n")
        for call in calls:
            handle.write(
                f"{call['sampleID']}\t{call['chromosome']}\t{call['start']}\t{call['stop']}\t{call['state']}\n"
            )
