"""探针模块的测试。"""

from pathlib import Path

import numpy as np
import pytest

from conifer import probes as probe_module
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


def _regular_rows(count):
    """3000 行左右的规则数据：染色体名的多种写法、空名称、带空白的名称、中文与超长名称、多出的第 5 列。"""
    labels = ["1", "chr2", "X", "chrY", "22", "chrX", "24"]
    names = ["GENE_A", "", " leading", "trailing ", "中文名", "A_VERY_LONG_GENE_NAME_EXCEEDING_TWENTY", "x"]
    return "".join(
        f"{labels[index % len(labels)]}\t{1000 + index}\t{1060 + index + index % 7}\t{names[index % len(names)]}\t+\n"
        for index in range(count)
    )


def _assert_identical(fast, slow):
    assert fast.probe_id.tolist() == slow.probe_id.tolist()
    assert fast.chromosome.tolist() == slow.chromosome.tolist()
    assert fast.start.tolist() == slow.start.tolist()
    assert fast.stop.tolist() == slow.stop.tolist()
    assert [str(value) for value in fast.name.tolist()] == [str(value) for value in slow.name.tolist()]
    assert len(fast) == 3000


def _parse_both(text):
    try:
        delimiter, has_header, columns = probe_module._detect_layout(text, "探针文件")
    except ProbeError:
        return None, None
    fast = probe_module._parse_fast(text, delimiter, columns, has_header)
    try:
        slow = probe_module._parse_rows(text, delimiter, columns, has_header, "探针文件")
    except ProbeError:
        slow = None
    return fast, slow


@pytest.mark.parametrize(
    "layout", ["header_lf", "no_header", "crlf", "comma", "blank_lines", "no_final_newline"]
)
def test_fast_path_matches_row_by_row_parsing(tmp_path, layout):
    """规则文件走快速路径，结果与逐行解析逐元素相同。"""
    text = HEADER_CHROMOSOME + _regular_rows(3000)
    if layout == "no_header":
        text = _regular_rows(3000)
    elif layout == "crlf":
        text = text.replace("\n", "\r\n")
    elif layout == "comma":
        text = text.replace("\t", ",")
    elif layout == "blank_lines":
        text = "\n" + text.replace("\t+\n", "\t+\n \t\n\n", 5)
    elif layout == "no_final_newline":
        text = text.rstrip("\n")

    fast, slow = _parse_both(text)
    assert fast is not None
    _assert_identical(fast, slow)
    _assert_identical(load_probes(_write(tmp_path / "probes.txt", text)), slow)


@pytest.mark.parametrize(
    "text, fragment",
    [
        ('1\t100\t200\t"quoted,name"\n', None),
        ("1\t100\t200\tA\n2\t300\t400\tB\textra\n", None),
        ("1\t 100\t200\tA\n", None),
        ("1\t100\t200\tA\n1\t100\t200\r2\t1\t2\tB\r", None),
        ("1\t100\t200\tA\x00B\n", None),
        ("1\t-5\t200\tA\n", "超出允许范围"),
        ("1\t100\t\tA\n", "表头"),
        ("1\t100\t200\tA\n1\t99999999999999999999\t200\tB\n", "超出允许范围"),
    ],
    ids=["引号", "字段数不一致", "数字两侧有空格", "孤立的回车符", "名称含空字符", "负数", "空的终点", "超长整数"],
)
def test_irregular_files_fall_back_to_row_by_row_parsing(tmp_path, text, fragment):
    """不规则文件不走快速路径：有错误时由逐行解析报告，没有错误时结果与逐行解析相同。"""
    fast, slow = _parse_both(text)
    assert fast is None
    if fragment:
        with pytest.raises(ProbeError) as info:
            load_probes(_write(tmp_path / "probes.txt", text))
        assert fragment in str(info.value)
        return
    table = load_probes(_write(tmp_path / "probes.txt", text))
    assert table.chromosome.tolist() == slow.chromosome.tolist()
    assert table.start.tolist() == slow.start.tolist()
    assert table.stop.tolist() == slow.stop.tolist()
    assert [str(value) for value in table.name.tolist()] == [str(value) for value in slow.name.tolist()]


def test_bundled_probe_file_uses_fast_path():
    """自带的 194075 行探针文件满足快速路径的条件。"""
    text = (REPO_ROOT / "probe_files" / "probes.nimblegen.txt").read_bytes().decode("utf-8")
    delimiter, has_header, columns = probe_module._detect_layout(text, "探针文件")
    assert probe_module._parse_fast(text, delimiter, columns, has_header) is not None
