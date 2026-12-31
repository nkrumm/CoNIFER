"""rpkm：统计每个探针的读数并计算 RPKM。

科学语义与旧版一致（见设计文档第 5.1 节）：
  1. 探针读数等于满足以下条件的比对记录数：读段的 0 基起点 p 不小于探针起点减一，
     且读段与区间 [起点, 终点) 重叠（p 小于终点，读段末端大于探针起点）。
     对长度不小于 2 的读段，这等价于“读段的 1 基起点落在探针闭区间 [start, stop] 内”。
     没有比对序列的读段（例如未比对但带有位置的读段）在区域查询中按长度 1 处理，这是 htslib 的约定。
     不过滤任何标志位，重复、次级、补充、质控失败、带位置的未比对读段全部按同一规则计数。
  2. 总读数等于比对文件内全部记录数，用 count(until_eof=True) 逐条统计。
  3. RPKM 等于 10 的 9 次方乘以读数，除以探针长度，再除以总读数。

性能设计：
  旧版对每个探针做一次区域提取（一次索引定位约 70 微秒），再在循环里逐条读段判断，
  19 万个探针时仅索引定位就要十几秒，而且无法并行。
  新版把每条染色体切成若干基因组分块，每个分块顺序遍历读段一次，
  读段按起点归入所属分块，互不重复；分块与总记录数的统计一起放入进程池并行执行。
  每个读段的处理成本与旧版相当（都受 pysam 逐条迭代的速度限制），提速来自消除索引定位开销与并行。
"""

import bisect
import multiprocessing
import os

import numpy as np

from . import probes as probe_module
from .messages import log, warn

# 每个并行进程至少分到的分块数；多分一些便于负载均衡
BINS_PER_WORKER = 4
# 启用进程池所需的最少分块数
MIN_BINS_FOR_POOL = 2


class RpkmError(ValueError):
    """读数计数过程中的输入或参数错误。"""


def _require_pysam():
    try:
        import pysam
    except ImportError:
        raise RpkmError(
            "读取比对文件需要 pysam 库。请执行 pip install 'conifer[rpkm]'，或 pip install pysam。"
        ) from None
    return pysam


# ---------------------------------------------------------------------------
# 以下函数是旧版写法的逐行转写，只用于对照验证，不参与正式流程
def count_probe_reference(bam, contig, start, stop):
    """旧版 CF_bam2RPKM 对单个探针的计数：区域提取后逐条读段判断。"""
    reads = 0
    for read in bam.fetch(contig, start, stop):
        if read.reference_start + 1 >= start:
            reads += 1
    return reads


# ---------------------------------------------------------------------------


class _SegmentPlan:
    """一条染色体上的探针区间结构，供流式计数时按读段起点查找所属探针。

    每个探针的计数区间是 0 基的 [start − 1, stop)。把所有区间的端点排序后得到若干基本分段，
    任一读段的起点只会落在一个分段内，该分段覆盖的探针就是要检查的探针。
    起点恰好等于 start − 1 或 start 的读段还需要读段末端大于 start 才计数。
    这一步只对长度不足 2 个碱基的读段有区别，这些读段在真实比对文件中确实存在，因此必须精确处理。
    """

    __slots__ = ("bounds", "offsets", "rows", "limits", "n_segments")

    def __init__(self, rows, starts, stops):
        bounds = sorted(set([int(s) - 1 for s in starts] + [int(e) for e in stops]))
        self.bounds = bounds
        self.n_segments = len(bounds) - 1
        members = [[] for _ in range(self.n_segments)]
        for position, (row, start, stop) in enumerate(zip(rows, starts, stops)):
            first = bisect.bisect_left(bounds, int(start) - 1)
            last = bisect.bisect_left(bounds, int(stop))
            for segment in range(first, last):
                members[segment].append((int(row), int(start) + 1))
        self.offsets = [0]
        flat = []
        for items in members:
            self.offsets.append(self.offsets[-1] + len(items))
            flat.extend(items)
        self.rows = [row for row, _ in flat]
        self.limits = [limit for _, limit in flat]


def build_plans(table):
    """为每条有探针的染色体建立区间结构，返回 {染色体编号: _SegmentPlan}。"""
    plans = {}
    for chrom in table.chromosomes():
        rows = table.rows_for(chrom)
        plans[chrom] = _SegmentPlan(rows, table.start[rows], table.stop[rows])
    return plans


def _reference_end(read, position):
    """读段的末端（0 基，开区间）。没有比对序列的读段按长度 1 处理，与 htslib 的区域查询一致。"""
    end = read.reference_end
    return position + 1 if end is None else end


def count_bin(bam, contig, low, high, plan):
    """统计起点落在 [low, high) 内的读段，返回 {探针行下标: 读数}。

    区域提取从 low 减 1 开始，是为了让起点恰好等于 low 的短读段也被返回；
    起点小于 low 的读段属于前一个分块，在这里跳过。
    """
    counts = {}
    bounds, offsets, rows, limits = plan.bounds, plan.offsets, plan.rows, plan.limits
    n_segments = plan.n_segments
    bisect_right = bisect.bisect_right
    fetch = bam.fetch
    for read in fetch(contig, low - 1 if low > 0 else 0, high):
        position = read.reference_start
        if position < low:
            continue
        segment = bisect_right(bounds, position) - 1
        if segment < 0 or segment >= n_segments or position >= bounds[segment + 1]:
            continue
        first, last = offsets[segment], offsets[segment + 1]
        if first == last:
            continue
        if last - first == 1:
            if position < limits[first] and _reference_end(read, position) <= limits[first] - 1:
                continue
            counts[rows[first]] = counts.get(rows[first], 0) + 1
            continue
        end = None
        for index in range(first, last):
            if position < limits[index]:
                if end is None:
                    end = _reference_end(read, position)
                if end <= limits[index] - 1:
                    continue
            counts[rows[index]] = counts.get(rows[index], 0) + 1
    return counts


_STATE = {}


def _init_worker(bam_path, plans):
    import pysam

    _STATE["bam"] = pysam.AlignmentFile(bam_path, "rb")
    _STATE["plans"] = plans


def _worker_count(task):
    contig, low, high, chrom = task
    return count_bin(_STATE["bam"], contig, low, high, _STATE["plans"][chrom])


def _worker_total(_):
    """统计比对文件内的全部记录数，作为一个独立任务与其他分块并行执行。"""
    return int(_STATE["bam"].count(until_eof=True))


def _resolve_workers(requested):
    if requested > 0:
        return requested
    return max(1, min(os.cpu_count() or 1, 32))


def make_bins(table, contig_lengths, workers):
    """把每条有探针的染色体按坐标等分成若干分块。

    返回任务列表，每项为 (low, high, 染色体编号)，分块数约为并行进程数的 4 倍。
    """
    target = max(1, workers * BINS_PER_WORKER)
    chromosomes = table.chromosomes()
    lengths = {chrom: max(int(contig_lengths[chrom]), 1) for chrom in chromosomes}
    total_length = sum(lengths.values())
    tasks = []
    for chrom in chromosomes:
        share = max(1, round(target * lengths[chrom] / total_length))
        step = max(1, (lengths[chrom] + share - 1) // share)
        for low in range(0, lengths[chrom], step):
            tasks.append((low, min(low + step, lengths[chrom]), chrom))
    return tasks


def count_reads(bam_path, table, workers, total_mode="scan"):
    """统计全部探针的读数与比对文件的总记录数。

    total_mode 为 scan 时逐条扫描整个文件统计记录数（与旧版口径完全一致，较慢）；
    为 index 时直接读取索引中的统计数字（瞬时完成，前提是索引与比对文件保持同步）。
    """
    pysam = _require_pysam()
    if not os.path.isfile(bam_path):
        raise RpkmError(f"比对文件不存在：{bam_path}")
    total = None
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        if not bam.has_index():
            raise RpkmError(
                f"比对文件没有索引：{bam_path}。请先建立索引，并把索引文件与比对文件放在同一目录。"
            )
        references = bam.references
        lengths = bam.lengths
        if total_mode == "index":
            total = int(bam.mapped) + int(bam.unmapped)
            if total <= 0:
                raise RpkmError(f"比对文件的索引 {bam_path} 中没有可用的记录数统计，请改用 --total-reads scan。")
        elif workers <= 1:
            total = int(bam.count(until_eof=True))

    name_to_number = {name: index for index, name in enumerate(references)}
    contig_names = probe_module.resolve_contig_names(table.chromosomes(), references)
    contig_lengths = {chrom: lengths[name_to_number[contig_names[chrom]]] for chrom in table.chromosomes()}
    plans = build_plans(table)

    numbered = [(contig_names[chrom], low, high, chrom) for low, high, chrom in make_bins(table, contig_lengths, workers)]
    counts = np.zeros(len(table), dtype=np.int64)

    def accumulate(partial):
        for row, value in partial.items():
            counts[row] += value

    if workers > 1 and len(numbered) >= MIN_BINS_FOR_POOL:
        with multiprocessing.Pool(workers, initializer=_init_worker, initargs=(bam_path, plans)) as pool:
            # 逐条扫描统计总记录数时，把它作为一个任务放进进程池，与分块计数并行
            total_task = None if total is not None else pool.apply_async(_worker_total, (None,))
            for partial in pool.imap_unordered(_worker_count, numbered):
                accumulate(partial)
            if total_task is not None:
                total = int(total_task.get())
    else:
        with pysam.AlignmentFile(bam_path, "rb") as bam:
            for contig, low, high, chrom in numbered:
                accumulate(count_bin(bam, contig, low, high, plans[chrom]))
    return counts, total


def compute_rpkm(counts, lengths, total):
    """由读数、探针长度与总读数计算 RPKM。"""
    with np.errstate(divide="ignore", invalid="ignore"):
        return (1e9 * counts / lengths) / float(total)


def format_rpkm_lines(probe_ids, counts, values):
    """生成三列文本：探针编号、读数、RPKM（%f 格式）。"""
    return "".join(
        f"{int(probe)}\t{int(count)}\t{float(value):f}\n"
        for probe, count, value in zip(probe_ids, counts, values)
    )


def run_rpkm(args):
    """执行 rpkm 子命令。"""
    table = probe_module.load_probes(args.probes)
    log("初始化", f"成功读取 {len(table)} 个探针：{args.probes}")
    workers = _resolve_workers(args.workers)
    log("运行", f"统计比对文件的总记录数与各探针读数（并行进程数 {workers}）")
    counts, total = count_reads(args.input, table, workers, args.total_reads)
    log("运行", f"总记录数 {total}")
    if total == 0:
        warn("比对文件的总记录数为 0，RPKM 无法计算，输出中将出现 nan 或 inf。")
    values = compute_rpkm(counts, table.length, total)
    with open(args.output, "w", encoding="utf-8", newline="\n") as handle:
        handle.write(format_rpkm_lines(table.probe_id, counts, values))
    log("完成", f"RPKM 文件已写入 {args.output}")
