"""convert：读取旧版 HDF5（层次数据格式第 5 版）分析文件，转为矩阵存储格式。

旧版文件由 PyTables 写出，结构为：
  /probes/probes_chrN           每条染色体的探针表（probeID、start、stop、name，可能带附加列）
  /chrN/sample_<样本名>         每个样本在每条染色体上的数值表（probeID、rpkm）
  /samples/samples              样本表（sampleID）

本模块用 h5py 读取，不依赖 PyTables。
"""

import numpy as np

from .messages import info, log
from .store import write_store


class LegacyHdf5Error(ValueError):
    """旧版文件缺失、损坏或结构不符。"""


def _decode(value):
    return value.decode("utf-8") if isinstance(value, bytes) else str(value)


def read_legacy_hdf5(path):
    """读取旧版分析文件，返回（样本名列表, 数据块列表）。

    数据块的每一项为（染色体编号, 探针结构化数组, 数值矩阵, None）。
    """
    try:
        import h5py
    except ImportError:
        raise LegacyHdf5Error(
            "读取旧版 HDF5 文件需要 h5py 库。请执行 pip install 'conifer[convert]'，或 pip install h5py。"
        ) from None

    try:
        handle = h5py.File(path, "r")
    except OSError as exc:
        raise LegacyHdf5Error(f"无法以 HDF5 格式打开旧版分析文件 {path}：{exc}") from None

    with handle:
        if "probes" not in handle:
            raise LegacyHdf5Error(f"文件 {path} 中没有 /probes 组，不是旧版 CoNIFER 分析文件。")
        sample_ids = []
        if "samples/samples" in handle:
            sample_ids = [_decode(value) for value in handle["samples/samples"]["sampleID"][:]]

        chromosome_numbers = sorted(
            int(name[len("probes_chr") :])
            for name in handle["probes"]
            if name.startswith("probes_chr")
        )
        if not chromosome_numbers:
            raise LegacyHdf5Error(f"文件 {path} 的 /probes 组下没有任何探针表。")

        samples_out = None
        blocks = []
        for chrom in chromosome_numbers:
            probes_raw = handle[f"probes/probes_chr{chrom}"][:]
            group_name = f"chr{chrom}"
            if group_name not in handle:
                raise LegacyHdf5Error(f"文件 {path} 中有 {chrom} 号染色体的探针表，但没有数值组 /{group_name}。")
            tables = {
                name[len("sample_") :]: dataset
                for name, dataset in handle[group_name].items()
                if name.startswith("sample_")
            }
            if not tables:
                raise LegacyHdf5Error(f"文件 {path} 的 /{group_name} 组下没有任何样本数值表。")
            names = [sample for sample in sample_ids if sample in tables] if sample_ids else []
            missing = sorted(set(tables) - set(names))
            if not names:
                names = sorted(tables)
            columns = []
            for name in names:
                column = np.asarray(tables[name]["rpkm"][:], dtype=np.float64)
                if column.shape[0] != probes_raw.shape[0]:
                    raise LegacyHdf5Error(
                        f"文件 {path} 中 {chrom} 号染色体的样本 {name} 有 {column.shape[0]} 个数值，"
                        f"而探针表有 {probes_raw.shape[0]} 行，二者不一致。"
                    )
                columns.append(column)
            if samples_out is None:
                samples_out = names
                samples_extra = missing
            probes = np.empty(probes_raw.shape[0], dtype=_probe_dtype(probes_raw))
            for field in ("probeID", "start", "stop"):
                probes[field] = probes_raw[field]
            probes["name"] = [_decode(value) for value in probes_raw["name"]]
            blocks.append((chrom, probes, np.column_stack(columns), None))

    info(f"旧版文件包含 {len(samples_out)} 个样本、{len(blocks)} 条染色体")
    if samples_extra:
        info(f"以下样本表不在样本清单中，已按数值表名称补入：{'、'.join(samples_extra)}")
    return samples_out, blocks


def _probe_dtype(probes_raw):
    names = [_decode(value) for value in probes_raw["name"]]
    width = max([20] + [len(name) for name in names])
    return np.dtype(
        [("probeID", "<u4"), ("start", "<u4"), ("stop", "<u4"), ("name", f"U{width}")]
    )


def run_convert(args):
    """执行 convert 子命令。"""
    samples, blocks = read_legacy_hdf5(args.input)
    write_store(
        args.output,
        samples,
        {"svd": None, "min_rpkm": None, "converted_from": args.input},
        blocks,
    )
    log("完成", f"迁移完成，已写入 {args.output}")
