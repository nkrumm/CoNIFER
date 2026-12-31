"""在同一时段、同一数据上对比两个版本的 CoNIFER：analyze 全流程与真实比对文件的读数计数。

用法：
    python benchmarks/compare_versions.py <旧版源代码目录> <旧版版本号> <新版源代码目录> <新版版本号> \\
        [--real-bam 子集.bam --real-probes 探针.txt]

旧版源代码目录可以用 git worktree 得到，例如：
    git worktree add --detach /tmp/conifer_old <版本 0.3.0 对应的提交>
    python benchmarks/compare_versions.py /tmp/conifer_old/src 0.3.0 src 0.4.0 \\
        --real-bam 子集.bam --real-probes 探针.txt
    git worktree remove /tmp/conifer_old

analyze 用与基准脚本相同的合成队列（60 个样本，随机种子固定），重复 3 次取最快；
读数计数各运行 1 次。两个版本各自使用自己的默认 BLAS 线程数。
"""

import argparse
import os
import shutil
import subprocess
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
os.environ.setdefault("CONIFER_BENCH_SVD", "12")
import benchmark_synthetic as bench  # noqa: E402  依赖上面插入的 benchmarks 目录


def measure(src, version, workers, real):
    """导入 src 下的 conifer 并测量。先导入被测版本，再让基准脚本把现行源代码目录放到搜索路径前面。"""
    sys.path.insert(0, src)
    import conifer  # noqa: E402

    assert conifer.__version__ == version, f"{src} 的版本是 {conifer.__version__}，不是 {version}"
    assert conifer.__file__.startswith(os.path.abspath(src)), conifer.__file__
    from conifer.analysis import run_analyze  # noqa: E402
    from conifer.probes import load_probes  # noqa: E402
    from conifer.rpkm import count_reads  # noqa: E402

    import numpy as np  # noqa: E402

    # 0.4.0 起 --blas-threads 默认为 2，之前默认不改动库的设置
    blas_threads = 2 if tuple(int(part) for part in version.split(".")) >= (0, 4, 0) else 0
    directory = tempfile.mkdtemp(prefix="conifer_compare_")
    try:
        rpkm_dir = bench.generate_rpkm_cohort(directory, 60)
        for count in (1, workers):
            best = float("inf")
            for _ in range(3):
                output = os.path.join(directory, f"analysis_{count}.conifer")
                args = bench.analysis_args(rpkm_dir, output, count)
                args.blas_threads = blas_threads
                begin = time.perf_counter()
                run_analyze(args)
                best = min(best, time.perf_counter() - begin)
                shutil.rmtree(output)
            print(f"{version}：analyze 全流程，60 个样本，{count} 进程，{best:.2f} 秒", flush=True)
        if real:
            table = load_probes(real["probes"])
            for count in (1, workers):
                begin = time.perf_counter()
                counts, total = count_reads(real["bam"], table, count, "scan")
                print(
                    f"{version}：rpkm 读数计数，真实文件，{count} 进程，{time.perf_counter() - begin:.2f} 秒；"
                    f"读数之和 {int(np.sum(counts))}，总读数 {int(total)}",
                    flush=True,
                )
    finally:
        shutil.rmtree(directory, ignore_errors=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("old_src")
    parser.add_argument("old_version")
    parser.add_argument("new_src")
    parser.add_argument("new_version")
    parser.add_argument("--workers", type=int, default=0, help="并行进程数，0 表示使用全部处理器核心")
    parser.add_argument("--real-bam", help="真实比对文件的路径；给出时加入读数计数的对比")
    parser.add_argument("--real-probes", help="与 --real-bam 配套的探针文件路径")
    args = parser.parse_args()
    workers = args.workers or max(1, min(os.cpu_count() or 1, 32))
    bam, probes = (args.real_bam or "", args.real_probes or "")
    if bool(bam) != bool(probes):
        parser.error("--real-bam 与 --real-probes 必须同时给出")
    # 每个版本在独立的进程里测量，避免两个版本的模块混在一个解释器里
    for src, version in ((args.old_src, args.old_version), (args.new_src, args.new_version)):
        subprocess.run([sys.executable, __file__, "--measure", src, version, str(workers), bam, probes], check=True)


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "--measure":
        # --measure <源代码目录> <版本号> <进程数> <比对文件> <探针文件>
        _, _, source, release, count, bam_path, probe_path = sys.argv
        real = {"bam": bam_path, "probes": probe_path} if bam_path else None
        measure(source, release, int(count), real)
    else:
        main()
