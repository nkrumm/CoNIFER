"""测试夹具：合成队列、一次性分析结果与命令行参数对象。"""

import argparse

import numpy as np
import pytest

from conifer import analysis
from synthetic import N_SAMPLES, write_cohort

SVD = 2
MIN_RPKM = 1.0


def analyze_args(probes, rpkm_dir, output, **overrides):
    """构造 analyze 子命令的参数对象。"""
    values = {
        "probes": str(probes),
        "rpkm_dir": str(rpkm_dir),
        "output": str(output),
        "svd": SVD,
        "min_rpkm": MIN_RPKM,
        "write_svals": "",
        "plot_scree": "",
        "write_sd": "",
        "workers": 1,
        "dtype": "float64",
        "blas_threads": 0,
    }
    values.update(overrides)
    return argparse.Namespace(**values)


@pytest.fixture(scope="session")
def cohort(tmp_path_factory):
    """一个已写入磁盘的合成队列。"""
    return write_cohort(tmp_path_factory.mktemp("cohort"))


@pytest.fixture(scope="session")
def cohort_store(cohort, tmp_path_factory):
    """对合成队列运行一次 analyze 得到的存储目录。"""
    output = tmp_path_factory.mktemp("store") / "analysis.conifer"
    assert analysis.run_analyze(analyze_args(cohort["probes"], cohort["rpkm_dir"], output)) is None
    return output


@pytest.fixture
def cohort_matrix(cohort):
    """按样本文件名顺序读回的探针乘样本矩阵，以及样本名。"""
    from synthetic import read_written_values

    return read_written_values(cohort["rpkm_dir"])


def sample_names():
    return [f"s{index + 1:02d}" for index in range(N_SAMPLES)]


def chromosome_block(matrix, table, chrom):
    """取出一条染色体的全部探针行。"""
    rows = table.rows_for(chrom)
    return np.asarray(matrix[rows, :], dtype=np.float64)
