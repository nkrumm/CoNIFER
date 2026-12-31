"""合成队列生成器。

用固定的随机种子生成探针与 RPKM 文件，并在已知样本的已知探针区间注入拷贝数变异，
供等价验收与召回检验使用。
"""

import numpy as np

from conifer.probes import ProbeTable

SEED = 20261231
N_SAMPLES = 12
# 每条染色体的探针数：1 号、2 号常染色体与 X 染色体
PROBES_PER_CHROMOSOME = ((1, 600), (2, 500), (23, 300))
PROBE_LENGTH = 1000
PROBE_SPACING = 2000
TOTAL_READS = 200_000_000
# 注入的拷贝数变异：（样本下标, 染色体, 起始探针下标, 结束探针下标（不含）, 读数倍数）
INJECTIONS = ((2, 1, 200, 260, 0.5), (4, 2, 100, 180, 1.5), (6, 23, 50, 90, 0.5))
# 低覆盖探针（每条染色体内的下标）：中位数低于 min_rpkm，分析时被屏蔽
LOW_COVERAGE = {1: (50, 51, 300), 2: (10,), 23: (20, 21)}
# 个体随机噪声的标准差（对数尺度）
NOISE_SD = 0.06
# 批次效应的幅度（对数尺度）。真实队列中最强的奇异分量来自多样本共享的批次效应；
# 没有它，注入的单样本变异本身就是最强的分量，会被 --svd 当作主要分量移除。
# 这组参数下三个注入变异在阈值 1.5 下的覆盖率为 1.00、0.99、1.00，未注入的样本无误判。
BATCH_SD = 0.055
# 两组相互正交的批次划分：+1 与 -1 各占一半
BATCH_A = np.array([1.0 if index % 2 == 0 else -1.0 for index in range(N_SAMPLES)])
BATCH_B = np.array([1.0 if (index // 2) % 2 == 0 else -1.0 for index in range(N_SAMPLES)])


def make_probes():
    """生成探针表：每 10 个探针共用一个基因名。"""
    chromosomes, starts, stops, names = [], [], [], []
    for chrom_number, count in PROBES_PER_CHROMOSOME:
        for index in range(count):
            begin = index * PROBE_SPACING + 1
            chromosomes.append(chrom_number)
            starts.append(begin)
            stops.append(begin + PROBE_LENGTH)
            names.append(f"GENE{index // 10:03d}")
    return ProbeTable(
        probe_id=np.arange(1, len(chromosomes) + 1, dtype=np.int64),
        chromosome=np.asarray(chromosomes, dtype=np.int64),
        start=np.asarray(starts, dtype=np.int64),
        stop=np.asarray(stops, dtype=np.int64),
        name=np.asarray(names, dtype=object),
    )


def make_rpkm_counts(table, constant_rows=()):
    """生成样本乘探针的读数矩阵，并注入批次效应与拷贝数变异。

    constant_rows 指定的探针在所有样本中读数相同。
    """
    rng = np.random.default_rng(SEED)
    n_probes = len(table)
    log_base = rng.normal(np.log(20.0), 0.5, size=n_probes)
    log_values = (
        log_base[None, :]
        + rng.normal(0.0, NOISE_SD, size=(N_SAMPLES, n_probes))
        + np.outer(BATCH_A, rng.normal(0.0, BATCH_SD, size=n_probes))
        + np.outer(BATCH_B, rng.normal(0.0, BATCH_SD, size=n_probes))
    )
    values = np.exp(log_values)
    for chrom_number, rows in LOW_COVERAGE.items():
        offset = int(np.flatnonzero(table.chromosome == chrom_number)[0])
        values[:, offset + np.asarray(rows, dtype=np.int64)] = 0.3
    for sample, chrom_number, first, last, factor in INJECTIONS:
        offset = int(np.flatnonzero(table.chromosome == chrom_number)[0])
        values[sample, offset + first : offset + last] *= factor
    for row in constant_rows:
        values[:, row] = 7.0
    return np.rint(values * PROBE_LENGTH * TOTAL_READS / 1e9)


def counts_to_rpkm(counts):
    """由读数得到 RPKM 值，形状与输入相同。"""
    return (1e9 * counts / PROBE_LENGTH) / TOTAL_READS


def write_cohort(directory, constant_rows=()):
    """把探针文件与每个样本的 RPKM 文件写入目录（目录不存在时自动创建），返回路径与原始数据。"""
    directory.mkdir(parents=True, exist_ok=True)
    table = make_probes()
    counts = make_rpkm_counts(table, constant_rows)
    rpkm = counts_to_rpkm(counts)

    probes_path = directory / "probes.txt"
    with open(probes_path, "w", encoding="utf-8", newline="\n") as handle:
        for chrom, start, stop, name in zip(table.chromosome, table.start, table.stop, table.name):
            handle.write(f"{chrom}\t{start}\t{stop}\t{name}\n")

    rpkm_dir = directory / "rpkm"
    rpkm_dir.mkdir()
    for sample in range(N_SAMPLES):
        rows = np.column_stack([table.probe_id, counts[sample], rpkm[sample]])
        # 文件名采用原版文档推荐的 <样本名>.txt 形式
        with open(rpkm_dir / f"s{sample + 1:02d}.txt", "w", encoding="utf-8", newline="\n") as handle:
            for probe, count, value in rows:
                handle.write(f"{int(probe)}\t{int(count)}\t{float(value):f}\n")
    return {"probes": probes_path, "rpkm_dir": rpkm_dir, "table": table}


def read_written_values(rpkm_dir):
    """按文件名顺序读回 RPKM 文件的数值列，返回（样本名列表, 探针乘样本矩阵）。"""
    sample_ids, columns = [], []
    for path in sorted(rpkm_dir.iterdir()):
        sample_ids.append(path.name.rsplit(".", 1)[0])
        columns.append(np.loadtxt(path, delimiter="\t", usecols=[2]))
    return sample_ids, np.column_stack(columns)


LEGACY_PROBE_DTYPE = np.dtype([("probeID", "<u4"), ("start", "<u4"), ("stop", "<u4"), ("name", "S20")])
LEGACY_VALUE_DTYPE = np.dtype([("probeID", "<u4"), ("rpkm", "<f8")])


def write_legacy_hdf5(path, store, extra_probe_columns=False, drop_sample=None):
    """按旧版 PyTables 的结构写出一个 HDF5 分析文件。

    extra_probe_columns 模拟作者内部流程多出的三列；drop_sample 让样本表缺少某个样本。
    """
    import h5py

    samples = [sample for sample in store.samples if sample != drop_sample]
    with h5py.File(path, "w") as handle:
        probes_group = handle.create_group("probes")
        sample_group = handle.create_group("samples")
        table = sample_group.create_dataset("samples", shape=(len(samples),), dtype=np.dtype([("sampleID", "S100")]))
        table["sampleID"] = np.array([sample.encode() for sample in samples], dtype="S100")
        for chrom in store.chromosomes:
            probes = store.chromosome_probes(chrom)
            values = store.chromosome_values(chrom)
            dtype = LEGACY_PROBE_DTYPE
            if extra_probe_columns:
                dtype = np.dtype(LEGACY_PROBE_DTYPE.descr + [("isSegDup", "|b1"), ("isPPG", "|b1"), ("strand", "S1")])
            out = np.zeros(len(probes), dtype=dtype)
            for field in ("probeID", "start", "stop"):
                out[field] = probes[field]
            out["name"] = np.array([str(name).encode() for name in probes["name"]], dtype="S20")
            probes_group.create_dataset(f"probes_chr{chrom}", data=out)
            group = handle.create_group(f"chr{chrom}")
            for column, sample in enumerate(samples):
                rows = np.zeros(len(probes), dtype=LEGACY_VALUE_DTYPE)
                rows["probeID"] = probes["probeID"]
                rows["rpkm"] = values[:, column]
                group.create_dataset(f"sample_{sample}", data=rows)
    return samples
