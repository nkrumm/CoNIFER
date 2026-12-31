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
  每条读段的主要成本是 pysam 创建读段对象，真实数据（读段名 39 个字符、7 个辅助字段）约 0.85 微秒，
  这一成本无法在 Python 层消除，因此关键是减少遍历的遍数：
  1. 默认模式（scan）对整个文件只遍历一遍。按 BGZF 块起点把文件切成若干字节区间放入进程池，
     每个区间同时统计总记录数与各探针读数。旧方案要遍历两遍（一遍数总记录数，一遍按基因组分块计数）。
  2. 遍历时只记录读段起点，探针归属的判断在遍历结束后用 numpy 一次性完成，不再逐条做二分查找。
  每个区间的结果都带有末尾的虚拟偏移，父进程用它核对区间之间是否首尾相接；
  文件结构不符合假设时（例如写入时记录跨越了块边界），退回按基因组分块的方案。
"""

import bisect
import multiprocessing
import os
import struct
import zlib

import numpy as np

from . import probes as probe_module
from .messages import log, warn

# 每个并行进程至少分到的区间（或分块）数；多分一些便于负载均衡
BINS_PER_WORKER = 8
# 启用进程池所需的最少区间数
MIN_BINS_FOR_POOL = 2
# BGZF 块头的头 4 个字节：gzip 魔数、压缩方式 deflate、标志位 FEXTRA（带有附加字段）
BGZF_MAGIC = b"\x1f\x8b\x08\x04"
# BGZF 块的最大长度（含块头）；末尾的文件结束标记固定为 28 字节
BGZF_MAX_BLOCK_SIZE = 65536
BGZF_EOF_SIZE = 28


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
    """一条染色体上的探针区间结构，供计数时按读段起点查找所属探针。

    每个探针的计数区间是 0 基的 [start − 1, stop)。把所有区间的端点排序去重后得到若干基本分段，
    任一读段的起点只会落在一个分段内，该分段覆盖的探针就是要检查的探针。
    起点恰好等于 start − 1 的读段还需要读段末端大于 start 才计数。
    这一步只对长度不足 2 个碱基的读段有区别，这些读段在真实比对文件中确实存在，因此必须精确处理。

    bounds 为排序去重后的端点，共 n_segments + 1 个；第 s 个分段覆盖的探针存放在
    rows 与 limits 的下标 [offsets[s], offsets[s + 1]) 内，limit 等于该探针的 start + 1。
    boundaries 是各探针 start − 1 的集合，即需要检查读段末端的起点位置。
    """

    __slots__ = ("bounds", "offsets", "rows", "limits", "boundaries", "n_segments")

    def __init__(self, rows, starts, stops):
        rows = np.asarray(rows, dtype=np.int64)
        low = np.asarray(starts, dtype=np.int64) - 1
        high = np.asarray(stops, dtype=np.int64)
        self.bounds = np.unique(np.concatenate((low, high)))
        self.n_segments = self.bounds.size - 1
        self.boundaries = set(low.tolist())
        # 每个探针覆盖分段 [first, last)
        first = np.searchsorted(self.bounds, low, side="left")
        last = np.searchsorted(self.bounds, high, side="left")
        width = last - first
        total = int(width.sum())
        probe = np.repeat(np.arange(width.size), width)
        if total:
            ends = np.cumsum(width)
            segment = np.repeat(first, width) + (np.arange(total) - np.repeat(ends - width, width))
            order = np.argsort(segment, kind="stable")
            self.rows = rows[probe[order]]
            self.limits = (low + 2)[probe[order]]
            self.offsets = np.searchsorted(segment[order], np.arange(self.n_segments + 1), side="left")
        else:
            self.rows = np.empty(0, dtype=np.int64)
            self.limits = np.empty(0, dtype=np.int64)
            self.offsets = np.zeros(self.n_segments + 1, dtype=np.int64)

    def as_lists(self):
        """转为 Python 列表，供逐条读段判断的 count_bin 使用。"""
        return self.bounds.tolist(), self.offsets.tolist(), self.rows.tolist(), self.limits.tolist()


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
    这是回退方案使用的逐条判断写法。
    """
    counts = {}
    bounds, offsets, rows, limits = plan.as_lists()
    n_segments = len(bounds) - 1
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


def count_positions(plan, positions, ends_ok):
    """把一组读段起点按区间结构计入探针，返回（探针行下标, 读数）两个数组。

    positions 是读段的 0 基起点；ends_ok 与之等长，表示“读段末端不小于起点加 2”。
    只有起点恰好等于某个探针的 start − 1 时才需要这个条件，其余位置一律计入。
    """
    if positions.size == 0:
        return np.empty(0, dtype=np.int64), np.empty(0, dtype=np.int64)
    n_segments = plan.n_segments
    segment = np.searchsorted(plan.bounds, positions, side="right") - 1
    # 起点必须落在探针区间覆盖的分段内：小于第一个端点或大于等于最后一个端点的读段不计
    inside = (segment >= 0) & (segment < n_segments)
    inside[inside] &= positions[inside] < plan.bounds[segment[inside] + 1]
    within = np.clip(segment, 0, n_segments - 1)
    width = plan.offsets[within + 1] - plan.offsets[within]
    keep = inside & (width > 0)
    positions, segment, width, ends_ok = positions[keep], within[keep], width[keep], ends_ok[keep]
    if positions.size == 0:
        return np.empty(0, dtype=np.int64), np.empty(0, dtype=np.int64)
    # 展开为（读段, 探针）对：大多数分段只覆盖一个探针
    read_index = np.repeat(np.arange(positions.size), width)
    first_member = plan.offsets[segment[read_index]]
    member = first_member + (np.arange(read_index.size) - np.repeat(np.cumsum(width) - width, width))
    # 探针规则：起点不小于 start + 1 计入；起点等于 start − 1 时要求末端大于 start
    counted = ~((positions[read_index] == plan.limits[member] - 2) & ~ends_ok[read_index])
    return np.unique(plan.rows[member][counted], return_counts=True)


def count_range(bam, plans, low, high):
    """统计起点落在虚拟偏移区间 [low, high) 内的全部比对记录。

    plans 为 {参考序列下标: _SegmentPlan}，只含可能有探针的参考序列。
    返回（总记录数, {探针行下标: 读数}, 第一个不属于本区间的记录的虚拟偏移）。
    """
    positions = {reference: [] for reference in plans}
    boundaries = {reference: plan.boundaries for reference, plan in plans.items()}
    # 起点恰为 start − 1 的读段的末端条件，键为（参考序列下标, 在 positions 中的下标）
    ends = {}
    total, end = 0, low
    tell = bam.tell
    for read in bam.fetch(until_eof=True):
        if end >= high:
            break
        following = tell()
        if high < following:
            # 这条记录的末端越过了区间终点而起点在终点之前。文件中的记录不会跨越块边界，
            # 所以它的起点只能是前一块的末尾，与终点是同一位置，属于下一个区间。
            # 从终点再读一条记录核对：读到的应当正是这条记录；不是的话，说明文件中确有
            # 记录跨越块边界，返回 -1 通知父进程放弃这种切分方式。
            bam.seek(high)
            probe = next(bam.fetch(until_eof=True), None)
            end = high if probe is not None and tell() == following else -1
            break
        total += 1
        reference = read.reference_id
        bucket = positions.get(reference)
        if bucket is not None:
            position = read.reference_start
            if position in boundaries[reference]:
                ends[(reference, len(bucket))] = _reference_end(read, position) >= position + 2
            bucket.append(position)
        end = following
    counts = {}
    for reference, bucket in positions.items():
        if not bucket:
            continue
        values = np.asarray(bucket, dtype=np.int64)
        ends_ok = np.ones(values.size, dtype=bool)
        flags = [(index, value) for (ref, index), value in ends.items() if ref == reference]
        if flags:
            ends_ok[[index for index, _ in flags]] = [value for _, value in flags]
        rows, numbers = count_positions(plans[reference], values, ends_ok)
        for row, number in zip(rows.tolist(), numbers.tolist()):
            counts[row] = counts.get(row, 0) + number
    return total, counts, end


# ---------------------------------------------------------------------------
# BGZF 块边界的定位


def _read_block(handle, offset):
    """读取并校验 offset 处的 BGZF 块，返回 (总长度, 解压后的字节)；不是完整的合法块时返回 None。

    校验方式：块头必须带有 BC 附加字段（记录块长度），解压后的长度与 CRC32 校验值
    必须与块尾记录的数值一致。这样压缩数据中偶然出现的魔数字节不会被误认为块起点。
    """
    handle.seek(offset)
    header = handle.read(18)
    if len(header) < 18 or header[:4] != BGZF_MAGIC:
        return None
    xlen = struct.unpack_from("<H", header, 10)[0]
    if xlen < 6:
        return None
    extra = header[12:] + handle.read(xlen - 6)
    size, position = None, 0
    while position + 4 <= len(extra):
        if extra[position] == 66 and extra[position + 1] == 67 and struct.unpack_from("<H", extra, position + 2)[0] == 2:
            size = struct.unpack_from("<H", extra, position + 4)[0]
            break
        position += 4 + struct.unpack_from("<H", extra, position + 2)[0]
    if size is None:
        return None
    total = size + 1
    handle.seek(offset)
    block = handle.read(total)
    if len(block) != total:
        return None
    try:
        uncompressed = zlib.decompressobj(-15).decompress(block[12 + xlen : total - 8])
    except zlib.error:
        return None
    crc, isize = struct.unpack("<II", block[total - 8 : total])
    if len(uncompressed) != isize or zlib.crc32(uncompressed) != crc or isize > 65536:
        return None
    return total, uncompressed


def _block_length(handle, offset):
    """返回 offset 处 BGZF 块的总长度；不是完整的合法块时返回 None。"""
    block = _read_block(handle, offset)
    return None if block is None else block[0]


def _find_block_start(handle, target, last):
    """从 target 起向后寻找第一个合法的 BGZF 块起点，要小于 last；找不到返回 None。"""
    handle.seek(target)
    data = handle.read(BGZF_MAX_BLOCK_SIZE + 18)
    position = data.find(BGZF_MAGIC)
    while position != -1:
        offset = target + position
        if offset >= last:
            return None
        if _block_length(handle, offset) is not None:
            return offset
        position = data.find(BGZF_MAGIC, position + 1)
    return None


def _is_record_boundary(handle, address, header_end):
    """判断 BGZF 块起点 address 是否也是一条记录的起点。

    找到它前面紧邻的一个块，从那个块的第一条记录起按记录长度逐条走过：恰好走到块末尾，
    说明那个块由完整的记录组成，address 自然是记录的起点。
    前一个块包含头部时，从头部读完的位置（header_end）开始走。
    写入时记录跨越了块边界的文件（例如某些 Java 工具的输出）通不过这项检查。
    """
    window = min(address, BGZF_MAX_BLOCK_SIZE)
    handle.seek(address - window)
    data = handle.read(window)
    position = data.find(BGZF_MAGIC)
    while position != -1:
        offset = address - window + position
        block = _read_block(handle, offset)
        if block is not None and offset + block[0] == address:
            uncompressed = block[1]
            # 固定部分 32 字节，加读段名至少 1 字节，记录长度不会小于 33
            offset_in_block = header_end & 0xFFFF if offset == (header_end >> 16) else 0
            while offset_in_block < len(uncompressed):
                if offset_in_block + 4 > len(uncompressed):
                    return False
                size = struct.unpack_from("<I", uncompressed, offset_in_block)[0]
                if size < 33 or offset_in_block + 4 + size > len(uncompressed):
                    return False
                offset_in_block += 4 + size
            return offset_in_block == len(uncompressed)
        position = data.find(BGZF_MAGIC, position + 1)
    return False


def byte_ranges(path, count, header_end):
    """按 BGZF 块起点把比对文件划分为至多 count 个长度相近的字节区间。

    header_end 是头部读完后的虚拟偏移。返回 [(起点字节, 终点字节)]；
    文件不是标准的 BGZF 格式，或者块起点不是记录的起点时返回 None。
    """
    size = os.path.getsize(path)
    last = size - BGZF_EOF_SIZE
    if size < 2 * BGZF_MAX_BLOCK_SIZE or count <= 1 or last <= 0:
        return [(0, size)]
    starts = [0]
    with open(path, "rb") as handle:
        if _block_length(handle, 0) is None:
            return None
        for index in range(1, count):
            target = size * index // count
            if target <= starts[-1] or target >= last:
                continue
            # 目标之后没有更多的块（只剩文件结束标记）时不再切分
            offset = _find_block_start(handle, target, last)
            if offset is None:
                continue
            # 头部读完的位置就是第一条记录的起点；其余块起点要向前核对
            if offset != (header_end >> 16) and not _is_record_boundary(handle, offset, header_end):
                return None
            if offset > starts[-1]:
                starts.append(offset)
    return [(low, high) for low, high in zip(starts, starts[1:] + [size])]


# ---------------------------------------------------------------------------
# 进程池


_STATE = {}


def _init_worker(bam_path, plans):
    import pysam

    _STATE["bam"] = pysam.AlignmentFile(bam_path, "rb")
    _STATE["plans"] = plans


def _worker_range(task):
    low, high = task
    bam = _STATE["bam"]
    bam.seek(low)
    return count_range(bam, _STATE["plans"], low, high)


def _worker_bin(task):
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

    返回任务列表，每项为 (low, high, 染色体编号)，分块数约为并行进程数的 BINS_PER_WORKER 倍。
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


def _accumulate(counts, partial):
    for row, value in partial.items():
        counts[row] += value


def _count_by_ranges(bam_path, table, plans, reference_plans, header_end, workers):
    """对整个文件遍历一遍，同时得到总记录数与各探针读数；无法可靠切分时返回 None。"""
    ranges = byte_ranges(bam_path, workers * BINS_PER_WORKER, header_end)
    if ranges is None:
        return None
    # 第一个区间从头部之后开始；其余区间从块起点开始
    starts = [header_end] + [low << 16 for low, _ in ranges[1:]]
    ends = [high << 16 for _, high in ranges]
    tasks = list(zip(starts, ends))
    try:
        if workers > 1 and len(tasks) >= MIN_BINS_FOR_POOL:
            with multiprocessing.Pool(workers, initializer=_init_worker, initargs=(bam_path, reference_plans)) as pool:
                results = pool.map(_worker_range, tasks)
        else:
            import pysam

            with pysam.AlignmentFile(bam_path, "rb") as bam:
                results = []
                for low, high in tasks:
                    bam.seek(low)
                    results.append(count_range(bam, reference_plans, low, high))
    except (OSError, ValueError, EOFError):
        # 按块起点定位后读取出错，说明文件结构与预期不符
        return None
    # 每个区间的末尾必须正好是下一个区间的起点，否则文件中有跨越块边界的记录，结果不可信
    for (_, _, end), (low, _) in zip(results, tasks[1:]):
        if end != low:
            return None
    counts = np.zeros(len(table), dtype=np.int64)
    total = 0
    for records, partial, _ in results:
        total += records
        _accumulate(counts, partial)
    return counts, total


def _count_by_bins(bam_path, table, plans, contig_names, contig_lengths, workers, total):
    """回退方案：按基因组分块并行计数；total 为 None 时另用一个任务扫描整个文件统计总记录数。"""
    numbered = [(contig_names[chrom], low, high, chrom) for low, high, chrom in make_bins(table, contig_lengths, workers)]
    counts = np.zeros(len(table), dtype=np.int64)

    if workers > 1 and len(numbered) >= MIN_BINS_FOR_POOL:
        with multiprocessing.Pool(workers, initializer=_init_worker, initargs=(bam_path, plans)) as pool:
            # 逐条扫描统计总记录数时，把它作为一个任务放进进程池，与分块计数并行
            total_task = None if total is not None else pool.apply_async(_worker_total, (None,))
            for partial in pool.imap_unordered(_worker_bin, numbered):
                _accumulate(counts, partial)
            if total_task is not None:
                total = int(total_task.get())
    else:
        pysam = _require_pysam()
        with pysam.AlignmentFile(bam_path, "rb") as bam:
            if total is None:
                total = int(bam.count(until_eof=True))
            for contig, low, high, chrom in numbered:
                _accumulate(counts, count_bin(bam, contig, low, high, plans[chrom]))
    return counts, total


def count_reads(bam_path, table, workers, total_mode="scan"):
    """统计全部探针的读数与比对文件的总记录数。

    total_mode 为 scan 时逐条扫描整个文件统计记录数（与旧版口径完全一致）；
    为 index 时直接读取索引中的统计数字（瞬时完成，前提是索引与比对文件保持同步）。
    """
    pysam = _require_pysam()
    if not os.path.isfile(bam_path):
        raise RpkmError(f"比对文件不存在：{bam_path}")
    indexed_total = None
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        if not bam.has_index():
            raise RpkmError(
                f"比对文件没有索引：{bam_path}。请先建立索引，并把索引文件与比对文件放在同一目录。"
            )
        references = bam.references
        lengths = bam.lengths
        if total_mode == "index":
            indexed_total = int(bam.mapped) + int(bam.unmapped)
            if indexed_total <= 0:
                raise RpkmError(f"比对文件的索引 {bam_path} 中没有可用的记录数统计，请改用 --total-reads scan。")
        # 头部读完后的位置，即第一条记录的虚拟偏移
        header_end = bam.tell()

    name_to_number = {name: index for index, name in enumerate(references)}
    contig_names = probe_module.resolve_contig_names(table.chromosomes(), references)
    contig_lengths = {chrom: lengths[name_to_number[contig_names[chrom]]] for chrom in table.chromosomes()}
    plans = build_plans(table)
    reference_plans = {name_to_number[contig_names[chrom]]: plans[chrom] for chrom in plans}

    # 两种模式都按字节区间遍历一遍；索引模式只是把总记录数换成索引中的数字
    result = _count_by_ranges(bam_path, table, plans, reference_plans, header_end, workers)
    if result is not None:
        return (result[0], indexed_total) if indexed_total is not None else result
    warn("比对文件无法按块边界可靠切分，改用按基因组分块的方式计数。")
    return _count_by_bins(bam_path, table, plans, contig_names, contig_lengths, workers, indexed_total)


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
