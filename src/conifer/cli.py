"""命令行入口。

子命令与选项名与旧版 0.2.2 保持一致；新增 convert 子命令，以及 --workers 与 --dtype 选项。
失败时的退出码为 1，参数错误为 2（旧版一律为 0）。
"""

import argparse

from . import __version__
from .messages import log

DESCRIPTION = (
    "CoNIFER {version}（Copy Number Inference From Exome Reads）："
    "从外显子组测序的读深数据中检测拷贝数变异。"
    "方法见 Krumm 等，Genome Research，2012，doi:10.1101/gr.138115.112。"
)

WORKERS_HELP = "并行工作的进程数，0 表示使用全部处理器核心"


def _add_workers(parser):
    parser.add_argument("--workers", type=int, default=0, help=WORKERS_HELP)


def build_parser():
    parser = argparse.ArgumentParser(prog="CoNIFER", description=DESCRIPTION.format(version=__version__))
    parser.add_argument("--version", action="version", version="%(prog)s " + __version__)
    subparsers = parser.add_subparsers(help="要运行的子命令", dest="command", required=True)

    rpkm = subparsers.add_parser("rpkm", help="从比对文件生成 RPKM 文件")
    rpkm.add_argument("--probes", action="store", required=True, metavar="/path/to/probes_file.txt", help="探针定义文件")
    rpkm.add_argument("--input", action="store", required=True, metavar="sample.bam", help="已建立索引的比对文件")
    rpkm.add_argument("--output", action="store", required=True, metavar="sample.rpkm.txt", help="要写出的 RPKM 文件")
    rpkm.add_argument(
        "--total-reads",
        choices=("scan", "index"),
        default="scan",
        help="总读数的来源。scan（默认）逐条扫描整个文件统计，与旧版口径完全一致；index 改用索引中记录的统计数字，前提是索引与比对文件保持同步。两种模式的读数计数都要遍历一遍文件",
    )
    _add_workers(rpkm)
    rpkm.set_defaults(run="rpkm")

    analyze = subparsers.add_parser(
        "analyze",
        help="基本分析：读取一个目录中的 RPKM 文件与探针文件，输出去除主要分量后的数值（矩阵存储目录）",
    )
    analyze.add_argument("--probes", action="store", required=True, metavar="/path/to/probes_file.txt", help="探针定义文件")
    analyze.add_argument(
        "--rpkm_dir",
        action="store",
        required=True,
        metavar="/path/to/folder/containing/rpkm_files/",
        help="RPKM 文件所在目录。目录中应只放 RPKM 文件，所有可读的文件都会参与分析",
    )
    analyze.add_argument("--output", "-o", required=True, metavar="/path/to/output.conifer", help="输出目录（矩阵存储格式）")
    analyze.add_argument("--svd", metavar="12", type=int, default=12, help="要移除的分量数")
    analyze.add_argument("--min_rpkm", metavar="1.00", type=float, default=1.00, help="探针的人群中位数 RPKM 的下限")
    analyze.add_argument("--write_svals", metavar="SingularValues.txt", default="", help="可选：写出奇异值的文件，用于绘制碎石图")
    analyze.add_argument("--plot_scree", metavar="ScreePlot.png", default="", help="可选：碎石图图像文件，需要 matplotlib")
    analyze.add_argument("--write_sd", metavar="StandardDeviations.txt", default="", help="可选：写出各样本标准差的文件，用于筛选噪声大的样本")
    analyze.add_argument(
        "--dtype",
        choices=("float64", "float32"),
        default="float64",
        help="数值矩阵的精度，float32 占用空间减半（默认 float64）",
    )
    _add_workers(analyze)
    analyze.add_argument(
        "--blas-threads",
        type=int,
        default=2,
        help="线性代数库的线程数，默认 2，0 表示不改动库的默认设置。实测在虚拟机等资源紧张的环境里，线程数等于处理器核心数时特征分解反而会慢上百倍",
    )
    analyze.set_defaults(run="analyze")

    export = subparsers.add_parser("export", help="把数值从矩阵存储目录导出为 BED 文本文件")
    export.add_argument("--input", "-i", action="store", required=True, metavar="analysis.conifer", help="analyze 步骤的输出目录")
    export.add_argument(
        "--output", "-o", action="store", default=".", metavar="output.bed", help="输出文件或目录。导出多个样本时，每个样本写入该目录下的 <样本名>.bed"
    )
    export.add_argument("--sample", "-s", action="store", metavar="sampleID", default="all", nargs="+", help="要导出的样本名列表，默认导出全部样本")
    export.set_defaults(run="export")

    plot = subparsers.add_parser("plot", help="用 matplotlib 绘制数值")
    plot.add_argument("--input", "-i", action="store", required=True, metavar="analysis.conifer", help="analyze 步骤的输出目录")
    plot.add_argument("--region", action="store", required=True, metavar="chr#:start-stop", help="要绘制的区域")
    plot.add_argument("--output", action="store", required=True, metavar="image.png", help="输出图像路径，支持 PNG、PDF、SVG 等格式")
    plot.add_argument(
        "--sample",
        action="store",
        metavar="sampleID",
        nargs="+",
        default="none",
        help="要高亮的样本，可写成 <颜色>:<样本名>；不指定时不高亮",
    )
    plot.set_defaults(run="plot")

    call = subparsers.add_parser("call", help="用阈值法判定拷贝数变异")
    call.add_argument("--input", "-i", action="store", required=True, metavar="analysis.conifer", help="analyze 步骤的输出目录")
    call.add_argument("--output", action="store", required=True, metavar="calls.txt", help="判定结果的输出文件")
    call.add_argument("--threshold", metavar="1.50", type=float, default=1.50, help="判定的正负阈值")
    call.set_defaults(run="call")

    plotcalls = subparsers.add_parser("plotcalls", help="为 call 的每个判定绘制图像")
    plotcalls.add_argument("--input", "-i", action="store", required=True, metavar="analysis.conifer", help="analyze 步骤的输出目录")
    plotcalls.add_argument("--calls", action="store", required=True, metavar="calls.txt", help="call 子命令的输出文件")
    plotcalls.add_argument("--outputdir", action="store", required=True, metavar="/path/to/directory", help="图像的输出目录")
    plotcalls.add_argument("--window", metavar="50", type=int, default=50, help="每个判定两侧各多画的探针数")
    plotcalls.set_defaults(run="plotcalls")

    convert = subparsers.add_parser("convert", help="把旧版 HDF5 分析文件迁移为矩阵存储目录")
    convert.add_argument("--input", "-i", action="store", required=True, metavar="analysis.hdf5", help="旧版 analyze 的输出文件")
    convert.add_argument("--output", "-o", action="store", required=True, metavar="analysis.conifer", help="输出目录（矩阵存储格式）")
    convert.set_defaults(run="convert")
    return parser


def _dispatch(command, args):
    if command == "analyze":
        from .analysis import run_analyze

        return run_analyze(args)
    if command == "call":
        from .calling import call_store, write_calls
        from .store import AnalysisStore

        write_calls(args.output, call_store(AnalysisStore(args.input), args.threshold))
        log("完成", f"判定结果已写入 {args.output}")
        return None
    if command == "export":
        from .exporting import run_export

        return run_export(args)
    if command == "rpkm":
        from .rpkm import run_rpkm

        return run_rpkm(args)
    if command == "plot":
        from .plotting import run_plot

        return run_plot(args)
    if command == "plotcalls":
        from .plotting import run_plotcalls

        return run_plotcalls(args)
    if command == "convert":
        from .legacy_hdf5 import run_convert

        return run_convert(args)
    raise ValueError(f"未知的子命令：{command}")


def main(argv=None):
    """解析参数并执行子命令，返回退出码。"""
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        _dispatch(args.command, args)
    except (ValueError, OSError, ImportError) as exc:
        log("错误", str(exc) or type(exc).__name__)
        return 1
    except KeyboardInterrupt:
        log("错误", "已被用户中断")
        return 130
    return 0
