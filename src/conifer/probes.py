"""探针文件的读取、校验与染色体名解析。

探针文件是制表符或逗号分隔的文本，至少包含染色体、起点、终点三列，
第四列为名称。表头有无均可，列名兼容 chr 与 chromosome、stop 与 end 两种写法。
坐标约定与旧版一致：start 与 stop 为 1 基闭区间。
"""

import csv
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
        longest = int(max(len(str(value)) for value in names)) if names.size else 0
        width = max(NAME_MIN_WIDTH, longest)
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
        return int(text)
    except ValueError:
        raise ProbeError(f"探针文件 {path} 第 {line_number} 行的{what}不是整数：{text!r}") from None


def load_probes(path):
    """读取探针文件，返回 ProbeTable。"""
    chromosomes, starts, stops, names = [], [], [], []

    with open(path, "r", newline="", encoding="utf-8") as handle:
        first = handle.readline()
        while first and not first.strip():
            first = handle.readline()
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
        name_column = columns.get("name")
        needed = max(columns["chr"], columns["start"], columns["stop"])

        reader = csv.reader(handle, delimiter=delimiter)
        data_rows = reader if has_header else _prepend(fields, reader)
        for row in data_rows:
            if not row or not any(field.strip() for field in row):
                continue
            # 首行已被 readline 读走，读取器的行号比文件行号小一
            line_number = reader.line_num + 1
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

    table = ProbeTable(
        probe_id=np.arange(1, len(chromosomes) + 1, dtype=np.int64),
        chromosome=np.asarray(chromosomes, dtype=np.int64),
        start=np.asarray(starts, dtype=np.int64),
        stop=np.asarray(stops, dtype=np.int64),
        name=np.asarray(names, dtype=object),
    )
    _validate(table, path)
    return table


def _prepend(first_row, reader):
    """把已经读出的首行放回迭代序列的前面。"""
    yield first_row
    for row in reader:
        yield row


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
