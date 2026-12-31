"""探针模块的测试。"""

from pathlib import Path

import numpy as np
import pytest

from conifer.probes import (
    ProbeError,
    chromosome_label,
    load_probes,
    parse_chromosome,
    resolve_contig_names,
)

REPO_ROOT = Path(__file__).resolve().parents[1]

# 四个探针：常染色体、空名称、X 染色体、Y 染色体
ROWS = "1\t100\t200\tGENE_A\n2\t300\t400\t\nX\t500\t600\tGENE_C\n24\t700\t800\tGENE_D\n"
HEADER_CHROMOSOME = "chromosome\tstart\tstop\tname\tisSegDup\n"
HEADER_CHR_END = "chr\tstart\tend\tgene\n"


def _write(path, text):
    path.write_text(text, encoding="utf-8", newline="")
    return str(path)


def _assert_same_table(table):
    assert len(table) == 4
    assert table.probe_id.tolist() == [1, 2, 3, 4]
    assert table.chromosome.tolist() == [1, 2, 23, 24]
    assert table.start.tolist() == [100, 300, 500, 700]
    assert table.stop.tolist() == [200, 400, 600, 800]
    assert table.name.tolist() == ["GENE_A", "", "GENE_C", "GENE_D"]


def test_no_header_file(tmp_path):
    table = load_probes(_write(tmp_path / "probes.txt", ROWS))
    _assert_same_table(table)


@pytest.mark.parametrize(
    "header", [HEADER_CHROMOSOME, HEADER_CHR_END], ids=["chromosome", "chr-end"]
)
def test_header_variants(tmp_path, header):
    """旧版对 chromosome 表头会抛出 KeyError（缺陷 D5），新版两种表头都能读取。"""
    table = load_probes(_write(tmp_path / "probes.txt", header + ROWS))
    _assert_same_table(table)


def test_comma_delimited(tmp_path):
    text = (HEADER_CHROMOSOME + ROWS).replace("\t", ",")
    table = load_probes(_write(tmp_path / "probes.csv", text))
    _assert_same_table(table)


def test_crlf_line_endings(tmp_path):
    table = load_probes(_write(tmp_path / "probes.txt", HEADER_CHROMOSOME + ROWS.replace("\n", "\r\n")))
    _assert_same_table(table)


def test_blank_lines_are_skipped(tmp_path):
    table = load_probes(_write(tmp_path / "probes.txt", "\n" + ROWS.replace("GENE_A\n", "GENE_A\n\n")))
    _assert_same_table(table)


def test_structured_keeps_long_names(tmp_path):
    long_name = "A_VERY_LONG_GENE_NAME_EXCEEDING_TWENTY"
    text = f"1\t100\t200\t{long_name}\n"
    table = load_probes(_write(tmp_path / "probes.txt", text))
    assert table.structured()["name"][0] == long_name


@pytest.mark.parametrize(
    "text, fragment",
    [
        ("", "为空"),
        ("chromosome\tstart\tstop\tname\n", "没有探针"),
        ("1\t100\t100\tA\n", "终点不大于起点"),
        ("1\t100\t200\tA\nMT\t1\t2\tA\n", "无法解析"),
        ("1\t100\t200\tA\n1\tabc\t200\tA\n", "不是整数"),
        ("chromosome\tstart\tname\n1\t2\tA\n", "缺少必要的列"),
        ("chr\tstart\tstop\tname\n1\t200", "列数不足"),
        ("1 100 200 A", "分隔符"),
        ("MT\t1\t2\tA\n", "表头"),
    ],
)
def test_invalid_inputs(tmp_path, text, fragment):
    with pytest.raises(ProbeError) as info:
        load_probes(_write(tmp_path / "probes.txt", text))
    assert fragment in str(info.value)


def test_error_reports_line_number(tmp_path):
    with pytest.raises(ProbeError) as info:
        load_probes(_write(tmp_path / "probes.txt", ROWS + "1\t5\t4\tA\n"))
    assert "（行号）：5" in str(info.value)


@pytest.mark.parametrize(
    "text, expected",
    [("chr1", 1), ("X", 23), ("chrY", 24), ("23", 23), (" 22 ", 22)],
)
def test_parse_chromosome(text, expected):
    assert parse_chromosome(text) == expected


def test_chromosome_label():
    assert chromosome_label(1) == "chr1"
    assert chromosome_label(23) == "chrX"
    assert chromosome_label(24) == "chrY"


def test_resolve_contig_names():
    assert resolve_contig_names([1, 23], ("chr1", "chrX")) == {1: "chr1", 23: "chrX"}
    assert resolve_contig_names([1, 23], ("1", "X")) == {1: "1", 23: "X"}
    assert resolve_contig_names([2], ("1", "chr2")) == {2: "chr2"}
    with pytest.raises(ProbeError):
        resolve_contig_names([3], ("1", "2"))


@pytest.mark.parametrize(
    "filename",
    ["probes.nimblegen.noheader.txt", "probes.nimblegen.txt"],
)
def test_bundled_probe_files(filename):
    """仓库自带的两种探针文件都能读入 194075 个探针。"""
    table = load_probes(REPO_ROOT / "probe_files" / filename)
    assert len(table) == 194075
    counts = dict(zip(*np.unique(table.chromosome, return_counts=True)))
    assert counts[1] == 19822
    assert counts[24] == 465
    assert table.start[0] == 69090 and table.stop[0] == 70008 and table.name[0] == "OR4F5"
    assert table.chromosome[-1] == 24
    assert table.chromosomes() == list(range(1, 25))
