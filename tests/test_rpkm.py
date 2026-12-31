"""读数计数模块的测试：需要 pysam，只在 Linux 上运行。

合成比对文件共 18 条记录，覆盖以下边界情况：
  起点在探针起点前一位（计入）、前两位（不计入）、恰好等于探针终点（不计入）；
  带重复、次级、补充、质控失败标志的读段（全部计入）；
  长度为 1 的读段与没有比对序列的读段：这类读段只有在末端超过探针起点时才计入；
  以及带位置的未比对读段与无位置的未比对读段。
"""

import argparse
import os

import numpy as np
import pytest

pysam = pytest.importorskip("pysam", reason="需要 pysam 库，pysam 不发布 Windows 预编译包")

from conifer import rpkm
from conifer.probes import ProbeTable, resolve_contig_names
from reference import reference_rpkm_text

# （0 基起点, 标志位, 比对序列长度；None 表示没有比对序列）
RECORDS = [
    (98, 0, 50), (99, 0, 50), (100, 1024, 50), (100, 1, 50), (120, 256, 50), (130, 2048, 50), (140, 512, 50),
    (150, 0, 50), (160, 4, 50), (170, 3, 50), (200, 0, 50), (250, 16, 50), (300, 4, 50),
    # 长度为 0 的读段：带位置但没有比对序列，起点分别在探针 100-200 的起点前一位、起点、起点后一位
    (99, 4, 0), (100, 4, 0), (101, 4, 0),
    # 长度为 1 的读段：起点在探针 100-200 的起点前一位
    (99, 0, 1),
]
TOTAL_RECORDS = 18  # 17 条在染色体上，另有 1 条无位置的未比对读段
CONTIG_LENGTH = 5000
# 探针（起点, 终点），覆盖各种边界
PROBE_INTERVALS = [(100, 200), (150, 200), (95, 105), (100, 101), (201, 400), (1, 2), (299, 301), (2, 50), (0, 4000), (99, 240)]


def _write_bam(path, contig_name):
    header = pysam.AlignmentHeader.from_dict({"HD": {"SO": "coordinate"}, "SQ": [{"SN": contig_name, "LN": CONTIG_LENGTH}]})

    def record(position, flag, length):
        alignment = pysam.AlignedSegment(header)
        alignment.query_name = "r"
        alignment.flag = flag
        alignment.reference_id = 0
        alignment.reference_start = position
        alignment.mapping_quality = 60
        alignment.cigarstring = None if length == 0 else f"{length}M"
        alignment.next_reference_id = -1
        alignment.next_reference_start = 0
        alignment.template_length = 0
        alignment.query_sequence = "A" * length
        alignment.query_qualities = pysam.qualitystring_to_array("I" * length)
        return alignment

    unplaced = record(0, 4, 0)
    unplaced.reference_id = -1
    unplaced.reference_start = -1
    alignments = [record(position, flag, length) for position, flag, length in RECORDS]
    alignments.sort(key=lambda item: item.reference_start)
    alignments.append(unplaced)
    with pysam.AlignmentFile(str(path), "wb", header=header) as handle:
        for alignment in alignments:
            handle.write(alignment)


def _table():
    return ProbeTable(
        probe_id=np.arange(1, len(PROBE_INTERVALS) + 1, dtype=np.int64),
        chromosome=np.ones(len(PROBE_INTERVALS), dtype=np.int64),
        start=np.array([start for start, _ in PROBE_INTERVALS], dtype=np.int64),
        stop=np.array([stop for _, stop in PROBE_INTERVALS], dtype=np.int64),
        name=np.array(["P"] * len(PROBE_INTERVALS), dtype=object),
    )


@pytest.fixture(scope="module", params=["1", "chr1"])
def bam_path(tmp_path_factory, request):
    """同一个文件内容，分别用数字与 chr 前缀两种染色体命名。"""
    path = tmp_path_factory.mktemp("bam") / f"edge_{request.param}.bam"
    _write_bam(path, request.param)
    pysam.index(str(path))
    return str(path)


def test_counts_match_reference(bam_path):
    """每个探针的读数与旧版逐探针循环的结果一致，总读数等于全部记录数。"""
    table = _table()
    counts, total = rpkm.count_reads(bam_path, table, workers=1)
    with pysam.AlignmentFile(bam_path, "rb") as handle:
        contig = handle.references[0]
        expected = [rpkm.count_probe_reference(handle, contig, start, stop) for start, stop in PROBE_INTERVALS]
    assert counts.tolist() == expected
    assert total == TOTAL_RECORDS


def test_hand_computed_counts(bam_path):
    """按读段位置手工推算的读数，核对边界规则（没有比对序列的读段按长度 1 处理）。"""
    table = _table()
    counts, _ = rpkm.count_reads(bam_path, table, workers=1)
    # 探针 100-200：起点 99 的 50 碱基读段计入；起点 99 的长度 1 与长度 0 读段末端等于 100，不计入；
    # 起点 100 的长度 0 读段计入；起点 101 的长度 0 读段计入；起点 200 的读段不计入。共 11 条
    assert counts[0] == 11
    # 探针 150-200：150、160、170 共 3 条
    assert counts[1] == 3
    # 探针 95-105：起点 98 至 101 的全部 8 条读段末端都超过 95
    assert counts[2] == 8
    # 探针 100-101：99（50 碱基）、100、100、100（长度 0）共 4 条
    assert counts[3] == 4
    # 探针 201-400：200、250、300 共 3 条
    assert counts[4] == 3
    # 探针 2-50：没有读段
    assert counts[7] == 0
    # 探针 0-4000：这条染色体上的 17 条读段全部计入
    assert counts[8] == 17
    # 探针 99-240：除了起点 98 的读段与区间之外的读段，共 15 条
    assert counts[9] == 15


def test_text_matches_reference(bam_path):
    """生成的 RPKM 文本与旧版 np.savetxt 的输出逐字节一致。"""
    table = _table()
    counts, total = rpkm.count_reads(bam_path, table, workers=1)
    values = rpkm.compute_rpkm(counts, table.length, total)
    text = rpkm.format_rpkm_lines(table.probe_id, counts, values)
    with pysam.AlignmentFile(bam_path, "rb") as handle:
        contig = resolve_contig_names([1], handle.references)[1]
    assert text == reference_rpkm_text(bam_path, table, {1: contig})


def test_pool_matches_sequential(bam_path):
    """进程池路径与顺序执行的结果一致。"""
    table = _table()
    sequential, total = rpkm.count_reads(bam_path, table, workers=1)
    parallel, total_parallel = rpkm.count_reads(bam_path, table, workers=2)
    assert sequential.tolist() == parallel.tolist()
    assert total == total_parallel


def test_index_total_matches_scan(bam_path):
    """用索引统计的总记录数与逐条扫描的结果一致。"""
    table = _table()
    _, scanned = rpkm.count_reads(bam_path, table, workers=1)
    _, from_index = rpkm.count_reads(bam_path, table, workers=1, total_mode="index")
    assert scanned == from_index == TOTAL_RECORDS


def test_bins_cover_contig_once():
    """分块连续覆盖整条染色体，互不重叠。"""
    table = _table()
    tasks = rpkm.make_bins(table, {1: 5000}, 2)
    assert tasks[0][0] == 0 and tasks[-1][1] == 5000
    assert all(low < high for low, high, _ in tasks)
    assert all(left[1] == right[0] for left, right in zip(tasks, tasks[1:]))


def test_missing_index_raises(tmp_path):
    path = tmp_path / "noindex.bam"
    _write_bam(path, "1")
    with pytest.raises(rpkm.RpkmError) as info:
        rpkm.count_reads(str(path), _table(), workers=1)
    assert "索引" in str(info.value)


def test_missing_contig_raises(bam_path):
    base = _table()
    table = ProbeTable(base.probe_id, np.full(len(base), 2), base.start, base.stop, base.name)
    with pytest.raises(ValueError):
        rpkm.count_reads(bam_path, table, workers=1)


def test_run_rpkm_via_cli(bam_path, tmp_path):
    from conifer import cli

    probes = tmp_path / "probes.txt"
    probes.write_text("".join(f"1\t{start}\t{stop}\tP\n" for start, stop in PROBE_INTERVALS), encoding="utf-8")
    output = tmp_path / "out.rpkm.txt"
    assert cli.main(["rpkm", "--probes", str(probes), "--input", bam_path, "--output", str(output), "--workers", "1"]) == 0
    lines = output.read_text(encoding="utf-8").splitlines()
    assert len(lines) == len(PROBE_INTERVALS)
    probe, count, value = lines[0].split("\t")
    assert probe == "1" and count == "11"
    # RPKM = 1e9 × 11 ÷ 100 ÷ 18
    assert value == f"{(1e9 * 11 / 100) / TOTAL_RECORDS:f}"


# ---------------------------------------------------------------------------
# 多个 BGZF 块的随机比对文件：检验按字节区间切分的单遍计数
RANDOM_CONTIGS = [("1", 30000), ("2", 20000), ("X", 10000)]
RANDOM_RECORDS = 6000
RANDOM_FLAGS = [0, 1, 4, 83, 99, 256, 1024, 2048]
# （CIGAR，读段长度）：含长度 1 的读段、没有比对序列的读段、带删除与插入的读段
RANDOM_CIGARS = [
    (None, 0), ("1M", 1), ("2M", 2), ("3M", 3), ("50M", 50), ("80M", 80),
    ("20M5D30M", 50), ("10M2I60M", 72), ("40M3D", 40),
]


def _write_random_bam(path):
    """写入约 6000 条随机记录（十几个块），返回记录总数。"""
    rng = np.random.default_rng(20261231)
    header = pysam.AlignmentHeader.from_dict({"HD": {"SO": "coordinate"}, "SQ": [{"SN": name, "LN": length} for name, length in RANDOM_CONTIGS]})
    alignments = []
    for index in range(RANDOM_RECORDS):
        reference = int(rng.integers(0, len(RANDOM_CONTIGS)))
        length = RANDOM_CONTIGS[reference][1]
        cigar, size = RANDOM_CIGARS[int(rng.integers(0, len(RANDOM_CIGARS)))]
        alignment = pysam.AlignedSegment(header)
        alignment.query_name = f"r{index}"
        alignment.flag = RANDOM_FLAGS[int(rng.integers(0, len(RANDOM_FLAGS)))]
        alignment.reference_id = reference
        alignment.reference_start = int(rng.integers(0, length - 100))
        alignment.mapping_quality = 60
        alignment.cigarstring = cigar
        # 随机的序列与质量值几乎不可压缩，文件才有多个 BGZF 块
        if size:
            alignment.query_sequence = "".join(rng.choice(list("ACGT"), size=size))
            alignment.query_qualities = pysam.qualitystring_to_array("".join(rng.choice(list("!IJBK"), size=size)))
        alignments.append(alignment)
    # 无位置的未比对读段排在最后
    for index in range(7):
        alignment = pysam.AlignedSegment(header)
        alignment.query_name = f"u{index}"
        alignment.flag = 4
        alignment.reference_id = -1
        alignment.reference_start = -1
        alignment.cigarstring = "50M"
        alignment.query_sequence = "A" * 50
        alignment.query_qualities = pysam.qualitystring_to_array("I" * 50)
        alignments.append(alignment)
    alignments.sort(key=lambda item: (item.reference_id < 0, item.reference_id, item.reference_start))
    with pysam.AlignmentFile(str(path), "wb", header=header) as handle:
        for alignment in alignments:
            handle.write(alignment)
    pysam.index(str(path))
    return len(alignments)


def _random_table():
    """每条染色体 120 个随机探针，外加几个宽度为 1 与首尾相接的探针。"""
    rng = np.random.default_rng(7)
    chromosomes, starts, stops = [], [], []
    for index, (_, length) in enumerate(RANDOM_CONTIGS):
        number = index + 1 if index < 2 else 23
        for _ in range(120):
            start = int(rng.integers(1, length - 300))
            width = int(rng.integers(1, 200))
            chromosomes.append(number)
            starts.append(start)
            stops.append(start + width)
        for start in (1, 100, 100, 101, length - 5):
            chromosomes.append(number)
            starts.append(start)
            stops.append(start + 1 if start != length - 5 else length)
    return ProbeTable(
        probe_id=np.arange(1, len(chromosomes) + 1, dtype=np.int64),
        chromosome=np.array(chromosomes, dtype=np.int64),
        start=np.array(starts, dtype=np.int64),
        stop=np.array(stops, dtype=np.int64),
        name=np.array(["P"] * len(chromosomes), dtype=object),
    )


@pytest.fixture(scope="module")
def random_bam(tmp_path_factory):
    path = tmp_path_factory.mktemp("random") / "random.bam"
    total = _write_random_bam(path)
    return str(path), total


def _legacy_counts(path, table):
    with pysam.AlignmentFile(path, "rb") as handle:
        contigs = resolve_contig_names(table.chromosomes(), handle.references)
        return [
            rpkm.count_probe_reference(handle, contigs[int(chrom)], int(start), int(stop))
            for chrom, start, stop in zip(table.chromosome, table.start, table.stop)
        ]


def test_byte_ranges_split_on_record_boundaries(random_bam):
    """区间起点都是合法的 BGZF 块起点，并且同时是记录的起点；区间首尾相接覆盖整个文件。"""
    path, _ = random_bam
    with pysam.AlignmentFile(path, "rb") as handle:
        header_end = handle.tell()
    ranges = rpkm.byte_ranges(path, 24, header_end)
    assert ranges is not None and len(ranges) > 3
    assert ranges[0][0] == 0 and ranges[-1][1] == os.path.getsize(path)
    assert all(low < high for low, high in ranges)
    with open(path, "rb") as handle:
        for low, _ in ranges[1:]:
            assert rpkm._block_length(handle, low) is not None
            assert rpkm._is_record_boundary(handle, low, header_end)
    # 块中间的位置不是记录起点
    with open(path, "rb") as handle:
        assert not rpkm._is_record_boundary(handle, ranges[1][0] + 5, header_end)


def test_ranges_match_legacy_on_random_file(random_bam):
    """按字节区间单遍计数的探针读数与旧版逐探针循环一致，总记录数等于写入的记录数。"""
    path, total = random_bam
    table = _random_table()
    expected = _legacy_counts(path, table)
    assert sum(expected) > 1000
    for workers in (1, 3):
        counts, scanned = rpkm.count_reads(path, table, workers=workers)
        assert counts.tolist() == expected
        assert scanned == total
    counts, from_index = rpkm.count_reads(path, table, workers=3, total_mode="index")
    assert counts.tolist() == expected and from_index == total


def test_many_ranges_match_single_range(random_bam, monkeypatch):
    """区间数多与少、进程池与顺序执行，结果都相同。"""
    path, total = random_bam
    table = _random_table()
    monkeypatch.setattr(rpkm, "BINS_PER_WORKER", 2)
    few, _ = rpkm.count_reads(path, table, workers=1)
    monkeypatch.setattr(rpkm, "BINS_PER_WORKER", 8)
    many, many_total = rpkm.count_reads(path, table, workers=2)
    assert few.tolist() == many.tolist() and many_total == total


def test_fallback_when_split_is_not_on_record_boundary(random_bam, monkeypatch, capsys):
    """切分点落在记录中间时，区间计数的结果不可信，必须回退到按基因组分块并给出警告。"""
    path, total = random_bam
    table = _random_table()
    expected = _legacy_counts(path, table)
    size = os.path.getsize(path)
    middle = size // 2 + 1
    monkeypatch.setattr(rpkm, "byte_ranges", lambda path, count, header_end: [(0, middle), (middle, size)])
    counts, scanned = rpkm.count_reads(path, table, workers=1)
    assert counts.tolist() == expected and scanned == total
    assert "无法按块边界可靠切分" in capsys.readouterr().err


def test_count_positions_matches_legacy_rule():
    """向量化计数与逐条读段按旧版规则判断的结果一致，包括起点在 start − 1 的长短读段。"""
    rng = np.random.default_rng(3)
    starts = np.sort(rng.integers(1, 2000, size=40))
    stops = starts + rng.integers(1, 60, size=40)
    rows = np.arange(40)
    plan = rpkm._SegmentPlan(rows, starts, stops)
    positions = rng.integers(0, 2100, size=4000)
    # 每条读段的末端：多数为起点加 50，少数为起点加 1（长度 1），个别没有比对序列（None）
    endings = positions + 50
    short = rng.random(4000) < 0.3
    endings[short] = positions[short] + 1
    missing = rng.random(4000) < 0.05
    expected = np.zeros(40, dtype=np.int64)
    for position, end, absent in zip(positions, endings, missing):
        end = None if absent else int(end)
        for row, start, stop in zip(rows, starts, stops):
            if position >= start - 1 and position < stop and (position + 1 if end is None else end) > start:
                expected[row] += 1
    ends_ok = np.where(missing, False, endings >= positions + 2)
    counted = np.zeros(40, dtype=np.int64)
    found_rows, numbers = rpkm.count_positions(plan, positions, ends_ok)
    counted[found_rows] = numbers
    assert counted.tolist() == expected.tolist()
