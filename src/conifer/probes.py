"""探针文件的读取、校验与染色体名解析。

探针文件是制表符或逗号分隔的文本，至少包含染色体、起点、终点三列，
第四列为名称。表头有无均可，列名兼容 chr 与 chromosome、stop 与 end 两种写法。
坐标约定与旧版一致：start 与 stop 为 1 基闭区间。
"""

import csv
import io
import re
from dataclasses import dataclass

import numpy as np

# 存储格式中名称字段的最小宽度，与旧版 HDF5 文件的 20 字符一致
NAME_MIN_WIDTH = 20
# start 与 stop 以 32 位无符号整数存储
MAX_COORDINATE = 2**32 - 1

# 表头列名可接受的写法，统一转为小写后比较
_COLUMN_ALIASES = {
    "chr": ("chr", "chromosome", "chrom"),
    "start": ("start",),
    "stop": ("stop", "end"),
    "name": ("name", "gene"),
}


class ProbeError(ValueError):
    """探针文件内容或格式错误。"""


def parse_chromosome(text):
    """把染色体名解析为编号：X 为 23，Y 为 24，其余为整数；允许带 chr 前缀。"""
    label = str(text).strip()
    if label[:3].lower() == "chr":
        label = label[3:]
    if label in ("X", "x"):
        return 23
    if label in ("Y", "y"):
        return 24
    try:
        return int(label)
    except ValueError:
        raise ProbeError(
            f"无法解析染色体名 {text!r}，支持 1 至 22、X、Y，可带 chr 前缀"
        ) from None


def chromosome_label(number):
    """把染色体编号转为名称，与旧版 chrInt2Str 一致。"""
    value = int(number)
    if value == 23:
        return "chrX"
    if value == 24:
        return "chrY"
    return f"chr{value}"


def resolve_contig_names(chromosomes, references):
    """为每个染色体编号确定比对文件中的 contig 名。

    解析顺序与旧版一致：先试数字写法（1、23），再试加 chr 前缀的写法（chr1、chrX），
    最后试去掉前缀的性染色体写法（X、Y）。
    """
    available = set(references)
    mapping = {}
    for chrom in chromosomes:
        label = chromosome_label(chrom)
        for candidate in (str(chrom), label, label.replace("chr", "")):
            if candidate in available:
                mapping[int(chrom)] = candidate
                break
        else:
            raise ProbeError(
                f"在比对文件中找不到 {chrom} 号染色体对应的 contig 名。"
                "请检查探针文件与比对文件的染色体命名是否一致（chr1 与 1）。"
            )
    return mapping


@dataclass(frozen=True)
class ProbeTable:
    """一组探针，按文件顺序排列；probe_id 从 1 开始。"""

    probe_id: np.ndarray
    chromosome: np.ndarray
    start: np.ndarray
    stop: np.ndarray
    name: np.ndarray

    def __len__(self):
        return int(self.probe_id.shape[0])

    @property
    def length(self):
        return self.stop - self.start

    def chromosomes(self):
        """返回出现过的染色体编号，按升序排列。"""
        return [int(value) for value in np.unique(self.chromosome)]

    def rows_for(self, chromosome):
        """返回指定染色体的探针在文件中的行下标（0 基）。"""
        return np.flatnonzero(self.chromosome == int(chromosome))

    def structured(self, rows=None):
        """转为存储格式使用的结构化数组，可只取部分行。"""
        selection = slice(None) if rows is None else rows
        names = np.asarray(self.name[selection], dtype=str)
        width = max(NAME_MIN_WIDTH, _longest_name(names))
        dtype = np.dtype(
            [
                ("probeID", "<u4"),
                ("start", "<u4"),
                ("stop", "<u4"),
                ("name", f"U{width}"),
            ]
        )
        out = np.empty(names.size, dtype=dtype)
        out["probeID"] = self.probe_id[selection]
        out["start"] = self.start[selection]
        out["stop"] = self.stop[selection]
        out["name"] = names
        return out


def _longest_name(names):
    """名称数组的最大字符数；定长的字符串数组按码点统计，不必逐个转成 Python 字符串。"""
    if names.dtype.kind == "U" and names.size:
        return int(np.count_nonzero(names.view("<u4").reshape(names.size, -1), axis=1).max())
    return max((len(str(value)) for value in names), default=0)


# 一行文本及其换行符；末尾没有换行符的最后一行也能匹配
_LINE_PATTERN = re.compile(r"[^\r\n]*(?:\r\n|[\r\n]|$)")


def _looks_like_data(fields):
    """判断一行是否为数据行：前三列能分别解析为染色体、起点、终点。"""
    if len(fields) < 3:
        return False
    try:
        parse_chromosome(fields[0])
        int(fields[1])
        int(fields[2])
        return True
    except (ProbeError, ValueError):
        return False


def _column_indexes(fields):
    """根据表头确定各列下标；名称列可以缺失。"""
    lookup = {name.strip().lower(): index for index, name in enumerate(fields)}
    indexes = {}
    for key, aliases in _COLUMN_ALIASES.items():
        for alias in aliases:
            if alias in lookup:
                indexes[key] = lookup[alias]
                break
    missing = [key for key in ("chr", "start", "stop") if key not in indexes]
    if missing:
        raise ProbeError(
            "探针文件的表头缺少必要的列：" + "、".join(missing)
            + f"（实际表头：{'、'.join(fields)}）"
        )
    return indexes


def _parse_int(text, path, line_number, what):
    try:
        value = int(text)
    except ValueError:
        raise ProbeError(f"探针文件 {path} 第 {line_number} 行的{what}不是整数：{text!r}") from None
    # 超出 64 位整数范围的值无法存入数组，在这里按坐标越界报告，避免转换时崩溃
    if not -(2**63) <= value < 2**63:
        raise ProbeError(
            f"探针文件 {path} 第 {line_number} 行的{what}超出允许范围 0 至 {MAX_COORDINATE}：{text!r}"
        )
    return value


def load_probes(path):
    """读取探针文件，返回 ProbeTable。

    先用向量化的快速解析（_parse_fast），解析耗时不到逐行解析的一半（实测见基准报告）；
    文件不规则时退回逐行解析（_parse_rows）。两条路径的结果相同，
    输入有错误时由逐行解析给出带行号的错误信息。
    """
    with open(path, "rb") as handle:
        data = handle.read()
    # 与文本模式读取一致，编码错误在这里抛出 UnicodeDecodeError
    text = data.decode("utf-8")
    del data
    delimiter, has_header, columns = _detect_layout(text, path)
    table = _parse_fast(text, delimiter, columns, has_header)
    if table is None:
        table = _parse_rows(text, delimiter, columns, has_header, path)
    _validate(table, path)
    return table


def _detect_layout(text, path):
    """确定分隔符、首行是否为表头，以及各列的下标。"""
    # 取首个非空行；按通用换行规则（LF、CRLF、单独的 CR）切分，与文本模式的逐行读取一致
    for match in _LINE_PATTERN.finditer(text):
        first = match.group()
        if first.strip():
            break
    else:
        first = ""
    if not first:
        raise ProbeError(f"探针文件为空：{path}")

    delimiter = "\t" if "\t" in first else ("," if "," in first else None)
    if delimiter is None:
        raise ProbeError(f"无法识别探针文件的分隔符，只支持制表符与逗号：{path}")

    fields = next(csv.reader([first], delimiter=delimiter))
    has_header = not _looks_like_data(fields)
    if has_header:
        columns = _column_indexes(fields)
    else:
        columns = {"chr": 0, "start": 1, "stop": 2, "name": 3}
    return delimiter, has_header, columns


# 快速解析时数字字段最多允许的位数；更长的整数交给逐行解析
_FAST_MAX_DIGITS = 18
# 快速解析时文本列一次提取的宽度上限；更长的少数字段单独截取
_FAST_MAX_WIDTH = 32
# 快速解析时每次提取的行数，决定索引矩阵这一临时数组的大小
_GATHER_ROWS = 65536


def _parse_fast(text, delimiter, columns, has_header):
    """向量化的探针文件解析，返回 ProbeTable；文件不规则时返回 None。

    只处理规则文件：没有引号与空字符，行尾为 LF 或 CRLF，各非空行的字段数相同，
    数字字段非空且只含十进制数字，染色体名都能解析。其余情况交给逐行解析。
    """
    if '"' in text or "\x00" in text:
        return None
    if "\r" in text:
        if text.count("\r") != text.count("\r\n"):
            return None
        text = text.replace("\r\n", "\n")
    if not text.endswith("\n"):
        text += "\n"
    # 纯 ASCII 文本按字节处理，否则按 UTF-32 码点处理；两种形式下字符位置一一对应
    if text.isascii():
        raw = np.frombuffer(text.encode("ascii"), dtype=np.uint8)
        string_type = "S"
    else:
        raw = np.frombuffer(text.encode("utf-32-le"), dtype="<u4")
        string_type = "<U"

    separator = ord(delimiter)
    is_newline = raw == 10
    newlines = np.flatnonzero(is_newline)
    line_start = np.concatenate(([0], newlines[:-1] + 1))
    separators = np.flatnonzero(raw == separator)
    # 各行内分隔符的个数：行尾之前的分隔符总数逐行相减得到
    separators_before = np.searchsorted(separators, newlines, side="left")
    separators_per_line = np.diff(np.concatenate(([0], separators_before)))
    # 整行只有空白（空格、制表符、分隔符、换行符）的行为空行，
    # 与逐行解析中“各字段去掉空白后都为空”的判断一致。
    # 用逻辑或按行归约，结果仍是布尔数组；用加法归约会先把整个数组转成 64 位整数
    is_space = is_newline | (raw == 32) | (raw == 9) | (raw == separator)
    kept = np.logical_or.reduceat(~is_space, line_start)
    del is_space, is_newline
    if has_header:
        kept[np.flatnonzero(kept)[0]] = False

    field_counts = separators_per_line[kept] + 1
    if not field_counts.size or field_counts.min() != field_counts.max():
        return None
    n_fields = int(field_counts[0])
    needed = max(columns["chr"], columns["start"], columns["stop"])
    if n_fields <= needed:
        return None

    # 每行各个字段的边界：第 i 列为 [boundary[i] + 1, boundary[i + 1])，第 0 列从行首开始
    boundary = np.empty((field_counts.size, n_fields + 1), dtype=np.int64)
    boundary[:, 0] = line_start[kept]
    boundary[:, -1] = newlines[kept]
    boundary[:, 1:-1] = separators[np.repeat(kept, separators_per_line)].reshape(-1, n_fields - 1)
    # 末尾追加足够多的零，供字段的补齐位置读取
    extended = np.concatenate((raw, np.zeros(int((newlines - line_start).max()) + 1, dtype=raw.dtype)))

    def gather(index, width_cap=None):
        """取第 index 列的字符并补零到统一宽度：数字列右对齐，文本列左对齐。

        返回字符矩阵、各字段的起点与长度。指定 width_cap 时超过该宽度的字段只取开头部分。
        分块提取，索引矩阵的大小只与块的大小有关，与文件的行数无关。
        """
        begin = (boundary[:, index] + (1 if index else 0)).astype(np.int32)
        length = (boundary[:, index + 1] - begin).astype(np.int32)
        width = max(int(length.max()), 1)
        right_align = width_cap is None
        if width_cap is not None and width > width_cap:
            width = width_cap
        positions = np.arange(width, dtype=np.int32)[None, :]
        padded = np.empty((length.size, width), dtype=raw.dtype)
        for low in range(0, length.size, _GATHER_ROWS):
            high = min(low + _GATHER_ROWS, length.size)
            if right_align:
                source = positions - (width - length[low:high])[:, None]
                outside = source < 0
            else:
                source = positions
                outside = positions >= length[low:high, None]
            # 字段之外的补齐位置都从 extended 末尾的第一个零读取
            indices = source + begin[low:high, None]
            indices[outside] = raw.size
            padded[low:high] = np.take(extended, indices)
        return padded, begin, length

    def integers(index):
        """解析十进制非负整数列；有空字段或非数字字符时返回 None。"""
        padded, _, length = gather(index)
        width = padded.shape[1]
        if not length.all() or width > _FAST_MAX_DIGITS:
            return None
        is_digit = (padded >= 48) & (padded <= 57)
        padding = np.arange(width) < (width - length)[:, None]
        if not np.all(is_digit | padding):
            return None
        # 从最高位起逐位“乘十加数”，每次只生成一个与行数等长的 64 位整数数组；
        # 若按位权相乘再求和，会同时存在几个与字符矩阵同样大小的 64 位整数数组。
        # 补齐位置上的零减 48 会回绕，乘以 is_digit 后归零
        digits = (padded - 48) * is_digit
        values = digits[:, 0].astype(np.int64)
        for column in range(1, width):
            values *= 10
            values += digits[:, column]
        return values

    def strings(index, as_object=False):
        """取第 index 列的文本，返回字符串数组及其长度。

        先按不超过 _FAST_MAX_WIDTH 的宽度提取，更长的少数字段再逐个从原文截取，
        避免个别超长的名称把整个字符矩阵撑大。尾部的补零不计入字符串。
        as_object 为真时返回 Python 字符串的对象数组；需要定宽数组时，宽度取最长的一个字段。
        名称两侧的空白按原样保留，与逐行解析一致。
        """
        padded, begin, length = gather(index, width_cap=_FAST_MAX_WIDTH)
        width = padded.shape[1]
        values = padded.view(f"{string_type}{width}").ravel()
        if string_type == "S":
            values = values.astype(f"U{width}")
        longer = np.flatnonzero(length > width)
        if longer.size:
            values = values.astype(object if as_object else f"U{int(length.max())}")
            for row in longer:
                values[row] = text[begin[row] : begin[row] + length[row]]
        elif as_object:
            values = values.astype(object)
        return values, length

    labels, length = strings(columns["chr"])
    if not length.all():
        return None
    unique, inverse = np.unique(labels, return_inverse=True)
    numbers = []
    for label in unique:
        try:
            numbers.append(parse_chromosome(label))
        except ProbeError:
            return None
    chromosome = np.asarray(numbers, dtype=np.int64)[inverse]

    start = integers(columns["start"])
    stop = integers(columns["stop"])
    if start is None or stop is None:
        return None

    name_column = columns.get("name")
    if name_column is not None and n_fields > name_column:
        names, _ = strings(name_column, as_object=True)
    else:
        names = np.full(field_counts.size, "", dtype=object)

    return ProbeTable(
        probe_id=np.arange(1, field_counts.size + 1, dtype=np.int64),
        chromosome=chromosome,
        start=start,
        stop=stop,
        name=names,
    )


def _parse_rows(text, delimiter, columns, has_header, path):
    """逐行解析，用于不规则文件与错误报告；行号为文件中的实际行号。"""
    chromosomes, starts, stops, names = [], [], [], []
    name_column = columns.get("name")
    needed = max(columns["chr"], columns["start"], columns["stop"])
    header_pending = has_header

    reader = csv.reader(io.StringIO(text, newline=""), delimiter=delimiter)
    for row in reader:
        if not row or not any(field.strip() for field in row):
            continue
        if header_pending:
            header_pending = False
            continue
        line_number = reader.line_num
        if len(row) <= needed:
            raise ProbeError(f"探针文件 {path} 第 {line_number} 行的列数不足")
        try:
            chrom = parse_chromosome(row[columns["chr"]])
        except ProbeError:
            raise ProbeError(
                f"探针文件 {path} 第 {line_number} 行的染色体名无法解析：{row[columns['chr']]!r}"
            ) from None
        chromosomes.append(chrom)
        starts.append(_parse_int(row[columns["start"]], path, line_number, "起点"))
        stops.append(_parse_int(row[columns["stop"]], path, line_number, "终点"))
        if name_column is not None and len(row) > name_column:
            names.append(row[name_column])
        else:
            names.append("")

    if not chromosomes:
        raise ProbeError(f"探针文件中没有探针：{path}")
    return ProbeTable(
        probe_id=np.arange(1, len(chromosomes) + 1, dtype=np.int64),
        chromosome=np.asarray(chromosomes, dtype=np.int64),
        start=np.asarray(starts, dtype=np.int64),
        stop=np.asarray(stops, dtype=np.int64),
        name=np.asarray(names, dtype=object),
    )


def _validate(table, path):
    """校验坐标：终点必须大于起点，且两者都在 32 位无符号整数范围内。"""
    invalid_order = np.flatnonzero(table.stop <= table.start)
    if invalid_order.size:
        rows = ", ".join(str(int(index) + 1) for index in invalid_order[:5])
        raise ProbeError(f"探针文件 {path} 中以下行的终点不大于起点（行号）：{rows}")
    out_of_range = np.flatnonzero((table.start < 0) | (table.stop > MAX_COORDINATE))
    if out_of_range.size:
        rows = ", ".join(str(int(index) + 1) for index in out_of_range[:5])
        raise ProbeError(f"探针文件 {path} 中以下行的坐标超出允许范围 0 至 {MAX_COORDINATE}（行号）：{rows}")
