"""analyze：读取一组 RPKM 文本文件，逐染色体标准化并做奇异值分解。

科学语义与旧版一致（见设计文档第 5.2 节）。性能上的改动有四处：
  1. 文件解析放入进程池并行执行，结果到达后立即写入内存映射临时文件，不在内存中累积；
  2. 标准分用一次广播运算完成，不再逐列调用 Python 函数；
  3. 逐染色体处理，结果直接写入输出矩阵，不再为每条染色体的每个样本建一张表；
  4. 移除主成分时用格拉姆矩阵的特征分解代替奇异值分解（见 remove_components），
     每条染色体的中位数只计算一次。
"""

import contextlib
import multiprocessing
import os

import numpy as np

from . import probes as probe_module
from . import store as store_module
from .messages import log, warn

# RPKM 文本文件中数值所在的列（0 基）
RPKM_COLUMN = 2
# 低于这个样本数时给出警告，与旧版一致
MIN_RECOMMENDED_SAMPLES = 8
# 文件数达到这个值才启用进程池，避免进程池的启动时间超过计算时间
MIN_FILES_FOR_POOL = 4
# 计算样本标准差时每次读入的行数
SD_CHUNK_ROWS = 4096


class AnalysisError(ValueError):
    """分析过程中的输入或参数错误。"""


def sample_name_from_filename(filename):
    """样本名取文件名去掉最后一个扩展名；没有扩展名时取整个文件名。"""
    return filename.rsplit(".", 1)[0] if "." in filename else filename


def discover_rpkm_files(rpkm_dir):
    """列出目录中的 RPKM 文件，返回（样本名, 路径）列表，按文件名排序。"""
    if not os.path.isdir(rpkm_dir):
        raise AnalysisError(f"RPKM 目录不存在或不是目录：{rpkm_dir}")
    names = sorted(
        entry.name for entry in os.scandir(rpkm_dir) if entry.is_file() and not entry.name.startswith(".")
    )
    if not names:
        raise AnalysisError(f"RPKM 目录中没有文件，或目录路径不正确：{rpkm_dir}")
    sample_ids = [sample_name_from_filename(name) for name in names]
    if len(set(sample_ids)) != len(sample_ids):
        raise AnalysisError(
            "无法从文件名得到唯一的样本名，可能存在重名。请使用 <样本名>.txt 的命名方式。"
        )
    return list(zip(sample_ids, [os.path.join(rpkm_dir, name) for name in names]))


def read_rpkm_column(path):
    """读取一个 RPKM 文本文件的数值列，返回一维双精度数组。"""
    try:
        return np.loadtxt(path, dtype=np.float64, delimiter="\t", usecols=[RPKM_COLUMN], ndmin=1)
    except (ValueError, OSError) as exc:
        raise AnalysisError(f"无法解析 RPKM 文件 {path}：{exc}") from None


def iter_rpkm_columns(paths, workers):
    """按顺序逐个产出 RPKM 数值列；文件较多时用进程池并行解析。"""
    if workers > 1 and len(paths) >= MIN_FILES_FOR_POOL:
        with multiprocessing.Pool(workers) as pool:
            for column in pool.imap(read_rpkm_column, paths, chunksize=1):
                yield column
    else:
        for path in paths:
            yield read_rpkm_column(path)


# 中间矩阵不超过这个大小时直接放在内存里（更快，也不产生临时文件）；
# 超过时写入内存映射临时文件，避免大队列占满内存
RAM_LIMIT_BYTES = 512 * 1024 * 1024


def load_rpkm_matrix(files, num_probes, temp_path, workers):
    """读取全部 RPKM 文件，得到一个样本乘探针的矩阵。

    行数与探针数不一致的样本被剔除并给出警告，其余样本的名称与数据保持一一对应。
    矩阵较小时放在内存里，较大时写入内存映射临时文件。
    返回（保留的样本名列表, 矩阵）。
    """
    shape = (len(files), num_probes)
    if shape[0] * shape[1] * 8 <= RAM_LIMIT_BYTES:
        matrix = np.empty(shape, dtype=np.float64)
    else:
        matrix = np.lib.format.open_memmap(temp_path, mode="w+", dtype=np.float64, shape=shape)
    kept, filled = [], 0
    for (sample, path), column in zip(files, iter_rpkm_columns([path for _, path in files], workers)):
        if column.shape[0] != num_probes:
            warn(
                f"样本 {sample} 的 RPKM 数值个数（{column.shape[0]}）与探针数（{num_probes}）不一致，"
                f"该样本将被剔除。文件：{path}"
            )
            continue
        matrix[filled, :] = column
        filled += 1
        kept.append(sample)
    if hasattr(matrix, "flush"):
        matrix.flush()
    return kept, matrix[:filled]


def _limited_threads(blas_threads):
    """返回上下文管理器，把线性代数库的线程数限制为 blas_threads；为 0 或没有 threadpoolctl 时不做限制。"""
    if blas_threads > 0:
        try:
            from threadpoolctl import threadpool_limits
        except ImportError:
            pass
        else:
            return threadpool_limits(limits=blas_threads)
    return contextlib.nullcontext()


def remove_components(matrix, svd, blas_threads=0):
    """移除 matrix（探针乘样本）的前 svd 个主成分，返回（全部奇异值, 重构后的矩阵）。

    数学上与奇异值分解等价。记 z 的奇异值分解为 U Σ Vᵀ，移除前 k 个分量后的矩阵是
    z − U_k Σ_k V_kᵀ = z − z V_k V_kᵀ，即 z 减去它在前 k 个右奇异向量张成的子空间上的投影。
    右奇异向量与奇异值由格拉姆矩阵 zᵀz 的特征分解得到：特征向量就是右奇异向量，特征值的平方根就是奇异值。
    这样做快一个数量级：矩阵乘法是高度优化的通用例程，而 LAPACK 奇异值分解的双对角化步骤
    在探针远多于样本的细高矩阵上并行效率很低。
    与直接做奇异值分解相比，重构数值与奇异值的差异都在 1e-12 量级以内（实测见基准报告）。
    """
    k = min(svd, matrix.shape[1])
    with _limited_threads(blas_threads):
        eigenvalues, eigenvectors = np.linalg.eigh(matrix.T @ matrix)
    # eigh 按特征值升序返回；反过来就是按奇异值降序
    singular_values = np.sqrt(np.maximum(eigenvalues[::-1], 0.0))
    if k == 0:
        return singular_values, matrix
    top = np.ascontiguousarray(eigenvectors[:, ::-1][:, :k])
    with _limited_threads(blas_threads):
        return singular_values, matrix - (matrix @ top) @ top.T


def transform_chromosome(matrix, svd, min_rpkm, blas_threads=0, median=None):
    """对一条染色体的探针乘样本矩阵做标准化与主成分移除。

    median 为各探针在全部样本上的中位数；调用方已经算过时传入，不再重复计算。
    返回字典：median 与 sd 为全部探针的统计量，mask 标出保留的探针，
    singular_values 为奇异值，values 为移除前 svd 个分量后重构的矩阵。
    """
    n_samples = matrix.shape[1]
    if median is None:
        median = np.median(matrix, axis=1)
    sd = np.std(matrix, axis=1)
    mask = median >= min_rpkm
    kept_rows = np.flatnonzero(mask)
    if kept_rows.size <= n_samples:
        raise AnalysisError(
            f"这条染色体保留的有效探针数（{kept_rows.size}）不多于样本数（{n_samples}）。"
            "探针可能没有覆盖到这条染色体，请从探针文件中移除这些探针。"
        )
    degenerate = np.flatnonzero(sd[mask] == 0)
    if degenerate.size:
        rows = ", ".join(str(int(index) + 1) for index in kept_rows[degenerate[:5]])
        raise AnalysisError(
            f"有 {degenerate.size} 个探针在所有样本中的数值完全相同，标准差为 0，无法计算标准分。"
            f"涉及探针文件的行号：{rows}。请提高 --min_rpkm 或从探针文件中剔除这些探针。"
        )
    z = (matrix[mask, :] - median[mask, None]) / sd[mask, None]
    singular_values, values = remove_components(z, svd, blas_threads)
    return {"median": median, "sd": sd, "mask": mask, "singular_values": singular_values, "values": values}


def sample_standard_deviations(store):
    """对全部染色体合并计算每个样本的标准差，分块读取以限制内存。"""
    n_rows = store.values.shape[0]
    total = np.zeros(store.values.shape[1], dtype=np.float64)
    for begin in range(0, n_rows, SD_CHUNK_ROWS):
        total += np.asarray(store.values[begin : begin + SD_CHUNK_ROWS], dtype=np.float64).sum(axis=0)
    mean = total / n_rows
    squares = np.zeros_like(mean)
    for begin in range(0, n_rows, SD_CHUNK_ROWS):
        block = np.asarray(store.values[begin : begin + SD_CHUNK_ROWS], dtype=np.float64)
        squares += ((block - mean) ** 2).sum(axis=0)
    return np.sqrt(squares / n_rows)


def _resolve_workers(requested):
    if requested > 0:
        return requested
    return max(1, min(os.cpu_count() or 1, 32))


def run_analyze(args):
    """执行 analyze 子命令。"""
    if args.svd < 0:
        raise AnalysisError("--svd 必须是不小于 0 的整数")
    workers = _resolve_workers(args.workers)
    table = probe_module.load_probes(args.probes)
    log("初始化", f"成功读取 {len(table)} 个探针：{args.probes}")

    files = discover_rpkm_files(args.rpkm_dir)
    n_files = len(files)
    if n_files == 1:
        raise AnalysisError(
            "RPKM 目录中只有 1 个样本。CoNIFER 需要多个样本（建议 8 个以上）才能分析。"
        )
    if n_files <= args.svd:
        raise AnalysisError(
            f"指定的移除分量数（{args.svd}）必须小于样本数（{n_files}）。请增加样本，或减小 --svd 参数。"
        )
    if n_files < MIN_RECOMMENDED_SAMPLES:
        warn(f"只找到 {n_files} 个样本，少于建议的最小数量 {MIN_RECOMMENDED_SAMPLES}，分析结果可能不可靠。")
    log("初始化", f"在 {args.rpkm_dir} 中找到 {n_files} 个 RPKM 文件")

    output = args.output
    os.makedirs(os.path.dirname(os.path.abspath(output)), exist_ok=True)
    temp_path = output + ".rpkm_matrix.tmp.npy"
    try:
        samples, matrix = load_rpkm_matrix(files, len(table), temp_path, workers)
        n_samples = len(samples)
        log("初始化", f"读取 RPKM 文件完成：参与分析的样本 {n_samples} 个，被剔除 {n_files - n_samples} 个")
        if n_samples <= args.svd:
            raise AnalysisError(
                f"剔除无效样本后，样本数（{n_samples}）不多于移除分量数（{args.svd}）。请减小 --svd 参数。"
            )

        chromosomes = table.chromosomes()
        log("初始化", "待处理的染色体：" + "、".join(probe_module.chromosome_label(c) for c in chromosomes))

        # 第一遍：只计算中位数与掩码，确定每条染色体保留的探针，以便预先建立输出矩阵
        plans = []
        for chrom in chromosomes:
            rows = table.rows_for(chrom)
            block = np.asarray(matrix[:, rows])
            median = np.median(block, axis=0)
            mask = median >= args.min_rpkm
            kept_rows = np.flatnonzero(mask)
            if kept_rows.size <= n_samples:
                raise AnalysisError(
                    f"{probe_module.chromosome_label(chrom)} 保留的有效探针数（{kept_rows.size}）不多于样本数（{n_samples}）。"
                    "探针可能没有覆盖到这条染色体，请从探针文件中移除这些探针。"
                )
            plans.append((chrom, rows, mask, median))

        probes_array = table.structured(np.concatenate([rows[mask] for _, rows, mask, _ in plans]))
        row_ranges, singular_values, offset = {}, {}, 0
        with store_module.StoreWriter(output, probes_array, n_samples, store_module.VALUE_DTYPES[args.dtype]) as writer:
            for chrom, rows, mask, median in plans:
                label = probe_module.chromosome_label(chrom)
                log("运行", f"{label}：探针 {rows.size} 个，屏蔽中位数低于 {args.min_rpkm} 的探针 {rows.size - int(mask.sum())} 个")
                block = np.ascontiguousarray(matrix[:, rows[mask]].T)
                result = transform_chromosome(block, args.svd, args.min_rpkm, args.blas_threads, median=median[mask])
                writer.write_block(offset, result["values"])
                count = int(mask.sum())
                row_ranges[str(chrom)] = [offset, offset + count]
                singular_values[str(chrom)] = [float(value) for value in result["singular_values"]]
                offset += count
                log("运行", f"{label}：主成分移除完成，保留 {count} 个探针")
            writer.finish(
                {
                    "parameters": {"svd": int(args.svd), "min_rpkm": float(args.min_rpkm)},
                    "samples": samples,
                    "chromosomes": chromosomes,
                    "row_ranges": row_ranges,
                    "singular_values": singular_values,
                }
            )
    finally:
        matrix = None
        if os.path.exists(temp_path):
            os.remove(temp_path)
    if args.write_svals:
        with open(args.write_svals, "w", encoding="utf-8", newline="\n") as handle:
            for chrom in chromosomes:
                values = singular_values[str(chrom)]
                handle.write(f"chr{chrom}\t" + "\t".join(repr(value) for value in values) + "\n")
        log("运行", f"奇异值已写入 {args.write_svals}")

    if args.write_sd:
        log("运行", "计算各样本的标准差")
        store = store_module.AnalysisStore(output)
        deviations = sample_standard_deviations(store)
        with open(args.write_sd, "w", encoding="utf-8", newline="\n") as handle:
            for sample, value in zip(samples, deviations):
                handle.write(f"{sample}\t{value:f}\n")
        log("运行", f"样本标准差已写入 {args.write_sd}")

    if args.plot_scree:
        from .plotting import plot_scree

        plot_scree(singular_values, chromosomes, len(samples), args.plot_scree)
        log("运行", f"碎石图已写入 {args.plot_scree}")

    log("完成", f"分析结果已写入 {output}")
