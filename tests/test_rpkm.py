"""读数计数模块的测试：需要 pysam，只在 Linux 上运行。

合成比对文件共 18 条记录，覆盖以下边界情况：
  起点在探针起点前一位（计入）、前两位（不计入）、恰好等于探针终点（不计入）；
  带重复、次级、补充、质控失败标志的读段（全部计入）；
  长度为 1 的读段与没有比对序列的读段：这类读段只有在末端超过探针起点时才计入；
  以及带位置的未比对读段与无位置的未比对读段。
"""

import argparse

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
