"""矩阵存储格式（第 1 版）的读写。

存储目录包含三个文件：
  meta.json    元数据：格式版本、参数、样本、染色体、每条染色体的行区间、奇异值
  values.npy   数值矩阵，行是保留的探针，列是样本
  probes.npy   探针表，与 values.npy 逐行对应

数值矩阵以内存映射方式读取，按染色体切片时只有切片本身被读入内存。
"""

import json
import os
import time

import numpy as np

from . import __version__

FORMAT_NAME = "conifer-store"
FORMAT_VERSION = 1
META_FILE = "meta.json"
VALUES_FILE = "values.npy"
PROBES_FILE = "probes.npy"

VALUE_DTYPES = {"float64": np.float64, "float32": np.float32}


class StoreError(ValueError):
    """存储目录不存在、损坏或版本不兼容。"""


def _utc_now():
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())


class StoreWriter:
    """逐块写入分析结果。

    先写探针表与 .npy 文件头，再按行顺序把各染色体的数据块直接写入文件，
    内存中不保存整个输出矩阵。
    """

    def __init__(self, path, probes, n_samples, dtype=np.float64):
        self.path = path
        self.n_samples = int(n_samples)
        self.dtype = np.dtype(dtype)
        if os.path.lexists(path):
            if not os.path.isdir(path):
                raise StoreError(f"输出路径已存在且不是目录：{path}")
            if os.listdir(path):
                raise StoreError(f"输出目录已存在且非空：{path}")
        os.makedirs(path, exist_ok=True)
        np.save(os.path.join(path, PROBES_FILE), np.asarray(probes))
        self.n_rows = int(len(probes))
        self._position = 0
        self._handle = open(os.path.join(path, VALUES_FILE), "wb")
        np.lib.format.write_array_header_2_0(
            self._handle,
            {
                "descr": np.lib.format.dtype_to_descr(self.dtype),
                "fortran_order": False,
                "shape": (self.n_rows, self.n_samples),
            },
        )

    def write_block(self, start, block):
        """把一个探针乘样本的矩阵块写入从 start 开始的行，必须按行顺序写入。"""
        block = np.ascontiguousarray(block, dtype=self.dtype)
        if block.ndim != 2 or block.shape[1] != self.n_samples:
            raise StoreError(f"写入的数据块形状不正确：{block.shape}，列数应为 {self.n_samples}")
        if start != self._position:
            raise StoreError(f"数据块必须按行顺序写入：期望从第 {self._position} 行开始，实际从第 {start} 行开始")
        self._handle.write(block.tobytes())
        self._position += block.shape[0]

    def finish(self, meta):
        """校验行数、关闭文件并写出元数据。"""
        if self._position != self.n_rows:
            self._handle.close()
            raise StoreError(f"写入的行数（{self._position}）与探针数（{self.n_rows}）不一致")
        self._handle.close()
        n_rows, n_samples = self.n_rows, self.n_samples
        payload = dict(meta)
        payload.update(
            {
                "format": FORMAT_NAME,
                "format_version": FORMAT_VERSION,
                "conifer_version": __version__,
                "created_utc": _utc_now(),
                "n_rows": n_rows,
                "n_samples": n_samples,
                "value_dtype": self.dtype.name,
            }
        )
        with open(os.path.join(self.path, META_FILE), "w", encoding="utf-8", newline="\n") as handle:
            json.dump(payload, handle, ensure_ascii=False, indent=1)

    def close(self):
        """关闭文件；已关闭时不做任何事。"""
        if not self._handle.closed:
            self._handle.close()

    def __enter__(self):
        return self

    def __exit__(self, *exc_info):
        self.close()


class AnalysisStore:
    """以只读方式打开的矩阵存储目录。"""

    def __init__(self, path):
        meta_path = os.path.join(path, META_FILE)
        if not os.path.isfile(meta_path):
            raise StoreError(f"不是矩阵存储目录，缺少 {META_FILE}：{path}")
        with open(meta_path, encoding="utf-8") as handle:
            self.meta = json.load(handle)
        if self.meta.get("format") != FORMAT_NAME:
            raise StoreError(f"文件格式标识不是 {FORMAT_NAME}：{path}")
        version = int(self.meta.get("format_version", 0))
        if version != FORMAT_VERSION:
            raise StoreError(f"存储格式版本 {version} 不受支持，本版本只读取第 {FORMAT_VERSION} 版：{path}")

        self.path = path
        self.parameters = dict(self.meta.get("parameters", {}))
        self.samples = [str(sample) for sample in self.meta["samples"]]
        self.chromosomes = [int(chrom) for chrom in self.meta["chromosomes"]]
        self.row_ranges = {
            int(chrom): (int(span[0]), int(span[1]))
            for chrom, span in self.meta["row_ranges"].items()
        }
        self.singular_values = {
            int(chrom): (None if values is None else [float(value) for value in values])
            for chrom, values in self.meta.get("singular_values", {}).items()
        }
        self.values = np.load(os.path.join(path, VALUES_FILE), mmap_mode="r")
        self.probes = np.load(os.path.join(path, PROBES_FILE), mmap_mode="r")

    def chromosome_slice(self, chromosome):
        """返回某条染色体在矩阵中的行切片。"""
        span = self.row_ranges.get(int(chromosome))
        if span is None:
            raise StoreError(f"存储目录中没有 {chromosome} 号染色体的数据")
        return slice(span[0], span[1])

    def chromosome_values(self, chromosome):
        """返回某条染色体的数值矩阵（内存中的副本），形状为探针数乘样本数。"""
        return np.array(self.values[self.chromosome_slice(chromosome)], dtype=np.float64)

    def chromosome_probes(self, chromosome):
        """返回某条染色体的探针结构化数组。"""
        return np.asarray(self.probes[self.chromosome_slice(chromosome)])

    def rows_within(self, chromosome, start, stop):
        """返回起点不小于 start 且终点不大于 stop 的探针下标（与旧版区域查询一致）。"""
        probes = self.chromosome_probes(chromosome)
        return np.flatnonzero((probes["start"] >= start) & (probes["stop"] <= stop))

    def sample_column(self, sample):
        """返回某个样本的列下标。"""
        try:
            return self.samples.index(str(sample))
        except ValueError:
            raise StoreError(f"存储目录中没有样本 {sample!r}，可用样本：{'、'.join(self.samples[:10])}") from None


def write_store(path, samples, parameters, blocks, dtype=np.float64):
    """一次性写出完整的存储目录。

    blocks 的每一项为（染色体编号, 探针结构化数组, 数值矩阵, 奇异值列表或 None）。
    """
    if not blocks:
        raise StoreError("没有可写入的数据块")
    dtype_probes = np.result_type(*[np.asarray(block[1]).dtype for block in blocks])
    probes_all = np.concatenate([np.asarray(block[1], dtype=dtype_probes) for block in blocks])
    writer = StoreWriter(path, probes_all, len(samples), dtype)
    offset = 0
    row_ranges, singular_values = {}, {}
    for chrom, probes, values, singular in blocks:
        count = int(len(probes))
        writer.write_block(offset, values)
        row_ranges[str(int(chrom))] = [offset, offset + count]
        singular_values[str(int(chrom))] = None if singular is None else [float(value) for value in singular]
        offset += count
    writer.finish(
        {
            "parameters": dict(parameters),
            "samples": [str(sample) for sample in samples],
            "chromosomes": [int(block[0]) for block in blocks],
            "row_ranges": row_ranges,
            "singular_values": singular_values,
        }
    )
    return path
