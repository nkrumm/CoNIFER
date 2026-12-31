"""基准测试：比较旧版写法与新实现的耗时与峰值内存。

用法（在仓库根目录执行）：
    python benchmarks/benchmark_synthetic.py             运行全部项目，输出 Markdown 表格
    python benchmarks/benchmark_synthetic.py --quick     缩小数据规模，只用于确认脚本能运行
    python benchmarks/benchmark_synthetic.py --samples 500 --json 结果.json
    python benchmarks/benchmark_synthetic.py --real-bam 子集.bam --real-probes 探针.txt
        加入真实比对文件的读数计数项目（与合成项目分开报告）

每个项目在独立子进程中分别运行旧版写法（tests/reference.py 中的逐行转写）与新实现，
报告墙钟时间；在 Linux 上同时报告子进程的峰值常驻内存（/proc/self/status 的 VmHWM）。
analyze、call、export 三个项目按端到端流程比较，两边都包含读输入与写输出。
旧版基线的 HDF5 文件写出与读取用 h5py 按旧版目录结构完成；原版使用的 PyTables 在此之上还有一层开销，
因此这三项的基线对旧版偏乐观。
比对文件相关项目需要 pysam，没有安装时自动跳过。
合成数据写在临时目录中，运行结束后删除。

合成比对文件的读段带随机的序列与质量值、较长的读段名和 7 个辅助字段，
使每条记录的大小与压缩比接近真实外显子数据（压缩后约 40 字节一条，压缩比约 8 倍）。
早期版本的合成读段序列全是 A、读段名只有一个字符，压缩比过高，解压缩的开销被严重低估。
"""

import argparse
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))
sys.path.insert(0, os.path.join(ROOT, "tests"))

import reference  # noqa: E402  依赖上面插入的 tests 目录

PROBES_FILE = os.path.join(ROOT, "probe_files", "probes.nimblegen.txt")
# 旧版加载器读不了带 chromosome 表头的文件（缺陷 D5），基线使用无表头版本，探针数相同
PROBES_FILE_NO_HEADER = os.path.join(ROOT, "probe_files", "probes.nimblegen.noheader.txt")
# hg19 各染色体的长度（碱基数），仓库自带的探针文件使用 hg19 坐标
HG19_LENGTHS = {
    1: 249250621, 2: 243199373, 3: 198022430, 4: 191154276, 5: 180915260, 6: 171115067, 7: 159138663,
    8: 146364022, 9: 141213431, 10: 135534747, 11: 135006516, 12: 133851895, 13: 115169878, 14: 107349540,
    15: 102531392, 16: 90354753, 17: 81195210, 18: 78077248, 19: 59128983, 20: 63025520, 21: 48129895,
    22: 51304566, 23: 155270560, 24: 59373566,
}
# 读段长度与落在探针内的读段比例
READ_LENGTH = 100
ON_TARGET_FRACTION = 0.8
# 随机序列与质量值的样本池大小：读段从池中取用，数据不可压缩且生成速度快
READ_POOL = 20000
SEED = 20261231
SVD = 12

STAGE_LABELS = {
    "probe_loading": "探针文件读取",
    "rpkm_loading": "RPKM 文件读取",
    "zscore": "标准分计算（1 号染色体）",
    "analyze": "analyze 全流程（含写输出）",
    "calling": "call 全流程（全部染色体，含读文件与写结果）",
    "export": "export 全流程（1 个样本，含读文件与写结果）",
    "rpkm_count": "rpkm 读数计数（194075 个探针）",
    "rpkm_count_real": "rpkm 读数计数（真实比对文件子集）",
}
PARALLEL_STAGES = ("rpkm_loading", "analyze", "rpkm_count", "rpkm_count_real")
INDEX_STAGES = ("rpkm_count", "rpkm_count_real")


def peak_rss_mb():
    """当前进程的峰值常驻内存（MB），只在 Linux 上可用。

    读取 /proc/self/status 中的 VmHWM，而不是 getrusage 的 ru_maxrss：
    后者在 fork 再 exec 启动的子进程里会继承父进程 fork 瞬时的内存，导致数字失真。
    """
    try:
        with open("/proc/self/status", encoding="ascii") as handle:
            for line in handle:
                if line.startswith("VmHWM:"):
                    return int(line.split()[1]) / 1024
    except OSError:
        return None
    return None


def generate_rpkm_cohort(directory, n_samples):
    """用仓库自带的探针文件生成 n_samples 个 RPKM 文本文件，返回目录路径。"""
    from conifer.probes import load_probes

    rpkm_dir = os.path.join(directory, "rpkm")
    os.makedirs(rpkm_dir, exist_ok=True)
    table = load_probes(PROBES_FILE)
    rng = np.random.default_rng(SEED)
    base = rng.lognormal(np.log(20.0), 0.5, size=len(table))
    for sample in range(n_samples):
        path = os.path.join(rpkm_dir, f"s{sample + 1:03d}.txt")
        if os.path.exists(path):
            continue
        counts = np.rint(base * np.exp(rng.normal(0.0, 0.1, size=len(table))) * table.length)
        lines = [f"{index + 1}\t{int(count)}\t{float(count / length):f}\n" for index, (count, length) in enumerate(zip(counts, table.length))]
        with open(path, "w", encoding="utf-8", newline="\n") as handle:
            handle.writelines(lines)
    return rpkm_dir


def generate_bam(directory, n_reads):
    """生成一个合成比对文件：24 条 hg19 染色体，读段大部分落在真实探针的坐标范围内。

    这样读数计数的基准才能反映旧版“每个探针一次索引定位”在 19 万个探针上的真实开销。
    读段的序列与质量值取自随机样本池，读段名 39 个字符，带 7 个辅助字段，
    记录的大小与压缩比接近真实数据，解压缩与创建读段对象的成本才不会被低估。
    """
    import pysam

    from conifer.probes import chromosome_label, load_probes

    table = load_probes(PROBES_FILE)
    order = table.chromosomes()
    header = pysam.AlignmentHeader.from_dict(
        {"HD": {"SO": "coordinate"}, "SQ": [{"SN": chromosome_label(chrom), "LN": HG19_LENGTHS[chrom]} for chrom in order]}
    )
    rng = np.random.default_rng(SEED)
    n_on = int(n_reads * ON_TARGET_FRACTION)
    # 落在探针内的读段：按探针长度加权选取探针，再在探针内随机取起点
    chosen = rng.choice(len(table), size=n_on, p=table.length / table.length.sum())
    spread = np.maximum(table.length[chosen] - READ_LENGTH + 1, 1)
    on_tid = np.searchsorted(order, table.chromosome[chosen])
    on_pos = table.start[chosen] - 1 + (rng.random(n_on) * spread).astype(np.int64)
    # 落在探针外的读段：按染色体长度加权选取染色体，再随机取起点
    lengths = np.array([HG19_LENGTHS[chrom] for chrom in order], dtype=np.float64)
    off_tid = rng.choice(len(order), size=n_reads - n_on, p=lengths / lengths.sum())
    off_pos = (rng.random(n_reads - n_on) * (lengths[off_tid] - READ_LENGTH)).astype(np.int64)
    ref_ids = np.concatenate([on_tid, off_tid])
    positions = np.concatenate([on_pos, off_pos])
    ordering = np.lexsort((positions, ref_ids))
    bases = np.array(list("ACGT"))
    quality_codes = rng.integers(35, 80, size=(READ_POOL, READ_LENGTH), dtype=np.int32)
    sequences = ["".join(bases[codes]) for codes in rng.integers(0, 4, size=(READ_POOL, READ_LENGTH))]
    qualities = [codes.astype(np.int32) for codes in quality_codes]
    path = os.path.join(directory, "bench.bam")
    with pysam.AlignmentFile(path, "wb", header=header) as handle:
        for index in ordering:
            index = int(index)
            reference, position = int(ref_ids[index]), int(positions[index])
            alignment = pysam.AlignedSegment(header)
            alignment.query_name = f"A00670:1:H5CVC:1:1101:{index:05d}:{index % 2000:04d} 1:N:0:ACGT"
            alignment.flag = (99, 147, 163, 83)[index % 4]
            alignment.reference_id = reference
            alignment.reference_start = position
            alignment.mapping_quality = 60
            alignment.cigarstring = f"{READ_LENGTH}M"
            alignment.next_reference_id = reference
            alignment.next_reference_start = position + 150
            alignment.template_length = 250 if index % 2 == 0 else -250
            alignment.query_sequence = sequences[index % READ_POOL]
            alignment.query_qualities = qualities[index % READ_POOL]
            for tag, value in (("NM", index % 6), ("MD", f"{READ_LENGTH - index % 6}"), ("MC", f"{READ_LENGTH}M"), ("MQ", 60), ("AS", 90), ("XS", 81), ("RG", "S1")):
                alignment.set_tag(tag, value)
            handle.write(alignment)
    pysam.index(path)


def rpkm_paths(rpkm_dir):
    return sorted(os.path.join(rpkm_dir, name) for name in os.listdir(rpkm_dir))


def cohort_matrix(rpkm_dir):
    """按文件名顺序读入全部 RPKM 文件，返回探针乘样本矩阵。"""
    return np.column_stack([np.loadtxt(path, delimiter="\t", usecols=[2]) for path in rpkm_paths(rpkm_dir)])


def svd_count():
    """移除分量数；快速模式样本少，通过环境变量降为 2。"""
    return int(os.environ.get("CONIFER_BENCH_SVD", SVD))


def analysis_args(rpkm_dir, output, workers):
    from argparse import Namespace

    # 线程数取命令行的默认值
    return Namespace(probes=PROBES_FILE, rpkm_dir=rpkm_dir, output=output, svd=svd_count(), min_rpkm=1.0, write_svals="", plot_scree="", write_sd="", workers=workers, dtype="float64", blas_threads=2)


def chromosome_one(matrix):
    """取 1 号染色体的探针行，并按 min_rpkm 屏蔽低覆盖探针。"""
    from conifer.probes import load_probes

    rows = load_probes(PROBES_FILE).rows_for(1)
    block = np.asarray(matrix[rows, :], dtype=np.float64)
    kept = np.median(block, axis=1) >= 1.0
    return block[kept, :]


def old_write_hdf5(path, rpkm_dir):
    """旧版 analyze 的基线：顺序读取、逐列标准分、对角矩阵重构，并按旧版目录结构写出 HDF5 文件。

    文件写出用 h5py 完成；原版使用的 PyTables 在此之上还有一层开销，因此这一基线对旧版偏乐观。
    """
    import h5py

    from conifer.probes import load_probes
    from synthetic import LEGACY_PROBE_DTYPE, LEGACY_VALUE_DTYPE

    table = load_probes(PROBES_FILE)
    names = [os.path.basename(path).rsplit(".", 1)[0] for path in rpkm_paths(rpkm_dir)]
    matrix = cohort_matrix(rpkm_dir)
    with h5py.File(path, "w") as handle:
        probes_group = handle.create_group("probes")
        for chrom in table.chromosomes():
            rows = table.rows_for(chrom)
            median, sd, mask, _, values = reference.reference_analyze_chromosome(np.asarray(matrix[rows, :]), svd_count(), 1.0)
            kept = rows[mask]
            probes_out = np.zeros(len(kept), LEGACY_PROBE_DTYPE)
            probes_out["probeID"], probes_out["start"], probes_out["stop"] = table.probe_id[kept], table.start[kept], table.stop[kept]
            probes_out["name"] = np.array([str(name).encode() for name in table.name[kept]], dtype="S20")
            probes_group.create_dataset(f"probes_chr{chrom}", data=probes_out)
            group = handle.create_group(f"chr{chrom}")
            for column, sample in enumerate(names):
                data = np.zeros(len(kept), LEGACY_VALUE_DTYPE)
                data["probeID"] = table.probe_id[kept]
                data["rpkm"] = values[:, column]
                group.create_dataset(f"sample_{sample}", data=data)


def old_read_chromosome(handle, chrom):
    """旧版 call 读取一条染色体的方式：逐个样本表读取。"""
    group = handle[f"chr{chrom}"]
    names = sorted(name[len("sample_") :] for name in group)
    return names, np.column_stack([group[f"sample_{name}"]["rpkm"][:] for name in names])


def worker(stage, variant, data_dir, workers):
    """运行一个项目，返回（耗时秒, 附加信息字典）。耗时从数据准备完成后开始计。"""
    extra = {}
    clock = time.perf_counter
    if stage == "probe_loading":
        begin = clock()
        if variant == "old":
            count = len(reference.reference_load_probes(PROBES_FILE_NO_HEADER))
        else:
            from conifer.probes import load_probes

            count = len(load_probes(PROBES_FILE))
        extra["probes"] = count
        return clock() - begin, extra

    if stage == "rpkm_loading":
        paths = rpkm_paths(os.path.join(data_dir, "rpkm"))
        begin = clock()
        if variant == "old":
            columns = reference.reference_read_rpkm_files(paths)
        else:
            from conifer.analysis import iter_rpkm_columns

            columns = list(iter_rpkm_columns(paths, workers))
        extra["values"] = int(sum(column.size for column in columns))
        return clock() - begin, extra

    if stage in ("zscore",):
        block = chromosome_one(cohort_matrix(os.path.join(data_dir, "rpkm")))
        median = np.median(block, axis=1)
        sd = np.std(block, axis=1)
        begin = clock()
        if variant == "old":
            z = reference.reference_zrpkm(block, median, sd)
        else:
            z = (block - median[:, None]) / sd[:, None]
        extra["sum"] = float(z.sum())
        return clock() - begin, extra

    if stage == "analyze":
        # 两边都是端到端流程：旧版写 HDF5 文件，新实现写矩阵存储目录
        rpkm_dir = os.path.join(data_dir, "rpkm")
        begin = clock()
        if variant == "old":
            # 旧版写出的 HDF5 文件只用于计时，计完即删，避免在数据目录里留下大文件
            legacy = os.path.join(data_dir, f"old_{os.getpid()}.hdf5")
            try:
                old_write_hdf5(legacy, rpkm_dir)
            finally:
                elapsed = clock() - begin
                os.remove(legacy)
            return elapsed, extra
        else:
            from conifer.analysis import run_analyze

            output = os.path.join(data_dir, f"analysis_{os.getpid()}.conifer")
            run_analyze(analysis_args(rpkm_dir, output, workers))
            shutil.rmtree(output)
        return clock() - begin, extra

    if stage in ("calling", "export"):
        # 两边都是端到端流程：从各自的输出文件读取，计算，再写出文本文件
        import h5py

        from conifer.probes import chromosome_label

        legacy = os.path.join(data_dir, "analysis_old.hdf5")
        target = os.path.join(data_dir, f"{stage}_{os.getpid()}.txt")
        begin = clock()
        if variant == "old":
            with h5py.File(legacy, "r") as handle:
                with open(target, "w", encoding="utf-8", newline="\n") as out:
                    if stage == "calling":
                        out.write("sampleID\tchromosome\tstart\tstop\tstate\n")
                        for chrom in range(1, 25):
                            names, values = old_read_chromosome(handle, chrom)
                            starts, stops = handle[f"probes/probes_chr{chrom}"]["start"][:], handle[f"probes/probes_chr{chrom}"]["stop"][:]
                            for call in reference.reference_call_chromosome(values, names, chromosome_label(chrom), starts, stops, 1.5):
                                out.write(f"{call['sampleID']}\t{call['chromosome']}\t{call['start']}\t{call['stop']}\t{call['state']}\n")
                    else:
                        for chrom in range(1, 25):
                            probes = handle[f"probes/probes_chr{chrom}"][:]
                            names = sorted(name[len("sample_") :] for name in handle[f"chr{chrom}"])
                            column = np.asarray(handle[f"chr{chrom}"][f"sample_{names[0]}"]["rpkm"][:], dtype=np.float64)
                            rows = np.empty(len(probes), dtype=[("chr", "U10"), ("start", "<u8"), ("stop", "<u8"), ("name", "U20"), ("value", "f8")])
                            rows["chr"], rows["start"], rows["stop"], rows["name"] = chromosome_label(chrom), probes["start"], probes["stop"], [name.decode() for name in probes["name"]]
                            rows["value"] = column
                            np.savetxt(out, rows, fmt=["%s", "%d", "%d", "%s", "%f"], delimiter="\t")
        else:
            from conifer.store import AnalysisStore

            store = AnalysisStore(os.path.join(data_dir, "analysis.conifer"))
            if stage == "calling":
                from conifer.calling import call_store, write_calls

                write_calls(target, call_store(store, 1.5))
            else:
                from conifer.exporting import export_sample

                with open(target, "w", encoding="utf-8", newline="\n") as out:
                    export_sample(store, store.samples[0], out)
        extra["bytes"] = os.path.getsize(target)
        os.remove(target)
        return clock() - begin, extra

    if stage in ("rpkm_count", "rpkm_count_real"):
        import pysam

        from conifer.probes import load_probes, resolve_contig_names
        from conifer.rpkm import count_probe_reference, count_reads

        if stage == "rpkm_count_real":
            with open(os.path.join(data_dir, "real.json"), encoding="utf-8") as handle:
                paths = json.load(handle)
            bam_path, probes_path = paths["bam"], paths["probes"]
        else:
            bam_path, probes_path = os.path.join(data_dir, "bench.bam"), PROBES_FILE
        table = load_probes(probes_path)
        begin = clock()
        if variant == "old":
            with pysam.AlignmentFile(bam_path, "rb") as handle:
                total = handle.count(until_eof=True)
                contigs = resolve_contig_names(table.chromosomes(), handle.references)
                counts = [count_probe_reference(handle, contigs[int(chrom)], int(start), int(stop)) for chrom, start, stop in zip(table.chromosome, table.start, table.stop)]
        else:
            counts, total = count_reads(bam_path, table, workers, "index" if variant == "new_index" else "scan")
        extra["reads"] = int(np.sum(counts))
        extra["total"] = int(total)
        extra["probes"] = len(table)
        return clock() - begin, extra

    raise ValueError(stage)


def run_subprocess(stage, variant, data_dir, workers, repeats):
    """在独立子进程中运行一个项目，重复多次取最快的一次，以降低计时波动。"""
    best = None
    for _ in range(repeats):
        try:
            completed = subprocess.run(
                [sys.executable, __file__, "--worker", f"{stage}:{variant}", "--data", data_dir, "--workers", str(workers)],
                check=True,
                capture_output=True,
                text=True,
                encoding="utf-8",
            )
        except subprocess.CalledProcessError as exc:
            sys.stderr.write(exc.stderr or "")
            raise
        payload = json.loads(completed.stdout.strip().splitlines()[-1])
        if best is None or payload["seconds"] < best["seconds"]:
            best = payload
    return best


def render_markdown(results, settings, workers):
    lines = [
        "| 项目 | 旧版写法 | 新实现（单进程） | 加速比 | 新实现（并行） | 加速比 | 新实现（并行，从索引取总读数） | 加速比 | 旧版峰值内存 | 新实现峰值内存（并行） |",
        "|---|---|---|---|---|---|---|---|---|---|",
    ]
    for row in results:
        old, new, parallel, indexed = row["old"], row["new"], row.get("new_parallel"), row.get("new_index")

        def memory(payload):
            return "不可用" if payload["max_rss_mb"] is None else f"{payload['max_rss_mb']:.0f} MB"

        suffix = f"（{settings['samples']} 个样本）" if row["stage"] in ("rpkm_loading", "analyze") else ""
        if row["stage"] == "rpkm_count":
            suffix = f"（{settings['reads'] // 1_000_000} 百万读段）"
        elif row["stage"] == "rpkm_count_real" and "real" in settings:
            suffix = f"（{row['old']['probes']} 个探针，{row['old']['total'] / 1e6:.1f} 百万条记录）"
        parallel_cells = f"{parallel['seconds']:.2f} 秒 | {old['seconds'] / parallel['seconds']:.1f} 倍 | " if parallel else "不适用 | 不适用 | "
        index_cells = f"{indexed['seconds']:.2f} 秒 | {old['seconds'] / indexed['seconds']:.1f} 倍 | " if indexed else "不适用 | 不适用 | "
        lines.append(
            f"| {STAGE_LABELS[row['stage']]}{suffix} | {old['seconds']:.2f} 秒 | {new['seconds']:.2f} 秒 | "
            f"{old['seconds'] / new['seconds']:.1f} 倍 | {parallel_cells}{index_cells}{memory(old)} | {memory(parallel or new)} |"
        )
    return "\n".join(lines)


def run_driver(quick, json_path, workers, repeats, stages_filter=None, samples=None, real_bam=None, real_probes=None):
    settings = {"samples": samples or (8 if quick else 60), "reads": 1_000_000 if quick else 10_000_000}
    os.environ["CONIFER_BENCH_SVD"] = "2" if quick else str(SVD)
    data_dir = tempfile.mkdtemp(prefix="conifer_benchmark_")
    results = []
    bam_stages = ("rpkm_count", "rpkm_count_real")
    try:
        begin = time.perf_counter()
        from conifer.analysis import run_analyze

        rpkm_dir = generate_rpkm_cohort(data_dir, settings["samples"])
        run_analyze(analysis_args(rpkm_dir, os.path.join(data_dir, "analysis.conifer"), workers))
        selected = None if not stages_filter else set(stages_filter.split(","))
        # 供 call 与 export 两个端到端项目读取的旧版 HDF5 文件（不计入耗时）
        if selected is None or {"calling", "export"} & selected:
            old_write_hdf5(os.path.join(data_dir, "analysis_old.hdf5"), rpkm_dir)
        if real_bam and real_probes:
            # 真实比对文件与探针文件不复制，只把路径告诉子进程
            settings["real"] = {"bam": os.path.abspath(real_bam), "probes": os.path.abspath(real_probes)}
            with open(os.path.join(data_dir, "real.json"), "w", encoding="utf-8") as handle:
                json.dump(settings["real"], handle)
        has_pysam = False
        if selected is None or "rpkm_count" in selected:
            try:
                generate_bam(data_dir, settings["reads"])
                has_pysam = True
            except ImportError:
                has_pysam = False
        print(
            f"数据准备完成，用时 {time.perf_counter() - begin:.1f} 秒；并行进程数 {workers}；每项重复 {repeats} 次取最快；pysam 可用：{has_pysam}",
            file=sys.stderr,
        )

        stages = [
            stage
            for stage in STAGE_LABELS
            if (has_pysam or stage not in bam_stages)
            and (stage != "rpkm_count_real" or "real" in settings)
            and (selected is None or stage in selected)
        ]
        for stage in stages:
            # 旧版逐探针写法在真实文件上要跑几分钟，只跑一次
            row = {"stage": stage, "old": run_subprocess(stage, "old", data_dir, 1, 1 if stage == "rpkm_count_real" else repeats)}
            row["new"] = run_subprocess(stage, "new", data_dir, 1, repeats)
            if stage in PARALLEL_STAGES:
                row["new_parallel"] = run_subprocess(stage, "new_parallel", data_dir, workers, repeats)
            if stage in INDEX_STAGES:
                row["new_index"] = run_subprocess(stage, "new_index", data_dir, workers, repeats)
            results.append(row)
            print(f"已完成：{STAGE_LABELS[stage]}", file=sys.stderr)
    finally:
        shutil.rmtree(data_dir, ignore_errors=True)
    if json_path:
        with open(json_path, "w", encoding="utf-8") as handle:
            json.dump({"settings": settings, "workers": workers, "repeats": repeats, "platform": sys.platform, "results": results}, handle, ensure_ascii=False, indent=1)
    print(render_markdown(results, settings, workers))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--quick", action="store_true", help="缩小数据规模")
    parser.add_argument("--samples", type=int, help="analyze 与 RPKM 读取项目的样本数，默认 60（快速模式 8）")
    parser.add_argument("--json", help="把结果写入 JSON 文件")
    parser.add_argument("--workers", type=int, default=0, help="并行进程数，0 表示使用全部处理器核心")
    parser.add_argument("--repeats", type=int, default=3, help="每个项目重复的次数，取最快的一次")
    parser.add_argument("--stages", help="只运行指定的项目，用逗号分隔，例如 analyze,rpkm_count")
    parser.add_argument("--real-bam", help="真实比对文件的路径，加入读数计数的真实数据项目")
    parser.add_argument("--real-probes", help="与 --real-bam 配套的探针文件路径")
    parser.add_argument("--worker", help=argparse.SUPPRESS)
    parser.add_argument("--data", help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.worker:
        stage, variant = args.worker.split(":")
        seconds, extra = worker(stage, variant, args.data, int(args.workers))
        print(json.dumps({"seconds": seconds, "max_rss_mb": peak_rss_mb(), **extra}, ensure_ascii=False))
        return
    workers = args.workers or max(1, min(os.cpu_count() or 1, 32))
    run_driver(
        args.quick, args.json, workers, max(1, args.repeats), args.stages, args.samples, args.real_bam, args.real_probes
    )


if __name__ == "__main__":
    main()
