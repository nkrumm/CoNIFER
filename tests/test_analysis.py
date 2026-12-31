"""分析模块的测试：与对照基准逐数值比较。"""

import shutil

import numpy as np
import pytest
from conftest import MIN_RPKM, SVD, analyze_args, chromosome_block, sample_names
from reference import reference_analyze_chromosome
from synthetic import LOW_COVERAGE, N_SAMPLES, write_cohort

from conifer import analysis
from conifer.probes import chromosome_label
from conifer.store import AnalysisStore

TOLERANCE = 1e-10


def test_values_match_reference(cohort, cohort_store, cohort_matrix):
    """每条染色体的重构矩阵与奇异值都应与对照基准一致。"""
    names, matrix = cohort_matrix
    assert names == sample_names()
    table = cohort["table"]
    store = AnalysisStore(cohort_store)
    for chrom in table.chromosomes():
        median, sd, mask, singular, expected = reference_analyze_chromosome(
            chromosome_block(matrix, table, chrom), SVD, MIN_RPKM
        )
        got = store.chromosome_values(chrom)
        assert got.shape == expected.shape
        np.testing.assert_allclose(got, expected, rtol=0, atol=TOLERANCE)
        np.testing.assert_allclose(store.singular_values[chrom], singular, rtol=1e-12, atol=0)
        kept_rows = table.rows_for(chrom)[mask]
        assert store.chromosome_probes(chrom)["probeID"].tolist() == table.probe_id[kept_rows].tolist()


def test_low_coverage_probes_are_masked(cohort_store, cohort):
    """中位数低于阈值的探针被屏蔽，不进入结果。"""
    store = AnalysisStore(cohort_store)
    table = cohort["table"]
    masked_ids = []
    for chrom, rows in LOW_COVERAGE.items():
        offset = int(np.flatnonzero(table.chromosome == chrom)[0])
        masked_ids.extend(table.probe_id[offset + np.asarray(rows, dtype=np.int64)].tolist())
    stored_ids = set(np.asarray(store.probes["probeID"]).tolist())
    assert stored_ids.isdisjoint(masked_ids)
    assert len(store.probes) == len(table) - len(masked_ids)
    assert store.samples == sample_names()


def test_svd_not_less_than_samples_raises(cohort, tmp_path):
    with pytest.raises(analysis.AnalysisError) as info:
        analysis.run_analyze(analyze_args(cohort["probes"], cohort["rpkm_dir"], tmp_path / "out", svd=12))
    assert "移除分量数" in str(info.value)


def test_single_sample_raises(tmp_path):
    """目录中只有 1 个样本时报错。"""
    rpkm_dir = tmp_path / "rpkm"
    rpkm_dir.mkdir()
    (rpkm_dir / "one.txt").write_text("1\t5\t1.0\n2\t6\t1.2\n", encoding="utf-8")
    (tmp_path / "probes.txt").write_text("1\t100\t200\tA\n1\t300\t400\tB\n", encoding="utf-8")
    assert len(analysis.discover_rpkm_files(rpkm_dir)) == 1
    with pytest.raises(analysis.AnalysisError) as info:
        analysis.run_analyze(analyze_args(tmp_path / "probes.txt", rpkm_dir, tmp_path / "out"))
    assert "只有 1 个样本" in str(info.value)


def test_dropped_sample_keeps_alignment(cohort, cohort_matrix, tmp_path):
    """行数不符的样本被剔除后，其余样本的名称与数据仍一一对应（缺陷 D3）。"""
    names, matrix = cohort_matrix
    rpkm_dir = tmp_path / "rpkm"
    shutil.copytree(cohort["rpkm_dir"], rpkm_dir)
    bad = "\n".join(f"{i}\t1\t1.0" for i in range(1, 11)) + "\n"
    (rpkm_dir / "zz_bad.rpkm.txt").write_text(bad, encoding="utf-8")
    output = tmp_path / "out.conifer"
    analysis.run_analyze(analyze_args(cohort["probes"], rpkm_dir, output))
    store = AnalysisStore(output)
    assert store.samples == names
    table = cohort["table"]
    for chrom in table.chromosomes():
        expected = reference_analyze_chromosome(chromosome_block(matrix, table, chrom), SVD, MIN_RPKM)[4]
        np.testing.assert_allclose(store.chromosome_values(chrom), expected, rtol=0, atol=TOLERANCE)


def test_zero_sd_raises(tmp_path):
    """某个探针在所有样本中数值相同时，旧版会在分解时崩溃，新版给出明确错误。"""
    data = write_cohort(tmp_path / "cohort", constant_rows=(5,))
    with pytest.raises(analysis.AnalysisError) as info:
        analysis.run_analyze(analyze_args(data["probes"], data["rpkm_dir"], tmp_path / "out"))
    assert "标准差为 0" in str(info.value)


def test_optional_outputs(cohort, tmp_path):
    output = tmp_path / "out.conifer"
    svals, sd_file, scree = tmp_path / "s.txt", tmp_path / "sd.txt", tmp_path / "scree.png"
    analysis.run_analyze(
        analyze_args(
            cohort["probes"],
            cohort["rpkm_dir"],
            output,
            write_svals=svals,
            write_sd=sd_file,
            plot_scree=scree,
            dtype="float32",
        )
    )
    lines = svals.read_text(encoding="utf-8").splitlines()
    assert [line.split("\t")[0] for line in lines] == ["chr1", "chr2", "chr23"]
    assert all(len(line.split("\t")) == N_SAMPLES + 1 for line in lines)
    sd_lines = sd_file.read_text(encoding="utf-8").splitlines()
    assert len(sd_lines) == N_SAMPLES
    sample, value = sd_lines[0].split("\t")
    assert sample == "s01" and len(value.split(".")[1]) == 6
    assert scree.stat().st_size > 0
    assert AnalysisStore(output).values.dtype == np.float32
    assert not (tmp_path / "out.conifer.rpkm_matrix.tmp.npy").exists()


def test_parallel_reading_matches_sequential(cohort, cohort_store, tmp_path):
    """进程池读取与顺序读取的结果一致。"""
    output = tmp_path / "parallel.conifer"
    analysis.run_analyze(analyze_args(cohort["probes"], cohort["rpkm_dir"], output, workers=2))
    parallel, sequential = AnalysisStore(output), AnalysisStore(cohort_store)
    for chrom in sequential.chromosomes:
        np.testing.assert_allclose(parallel.chromosome_values(chrom), sequential.chromosome_values(chrom), rtol=0, atol=1e-12)


def test_interleaved_probe_file(cohort_store, tmp_path):
    """探针在文件中不按染色体连续排列时，结果与连续排列时一致。"""
    store = AnalysisStore(cohort_store)
    rng = np.random.default_rng(3)
    table = write_cohort(tmp_path / "ordered")["table"]
    order = rng.permutation(len(table))
    shuffled = tmp_path / "shuffled"
    (shuffled / "rpkm").mkdir(parents=True)
    with open(shuffled / "probes.txt", "w", encoding="utf-8", newline="\n") as handle:
        for index in order:
            handle.write(f"{table.chromosome[index]}\t{table.start[index]}\t{table.stop[index]}\t{table.name[index]}\n")
    # RPKM 文件的行按同样的排列重排，探针编号按新位置重新生成
    for path in sorted((tmp_path / "ordered" / "rpkm").iterdir()):
        lines = path.read_text(encoding="utf-8").splitlines()
        with open(shuffled / "rpkm" / path.name, "w", encoding="utf-8", newline="\n") as handle:
            for position, row in enumerate(order):
                fields = lines[row].split("\t")
                fields[0] = str(position + 1)
                handle.write("\t".join(fields) + "\n")
    output = tmp_path / "out.conifer"
    analysis.run_analyze(analyze_args(shuffled / "probes.txt", shuffled / "rpkm", output))
    other = AnalysisStore(output)
    # 重排后探针编号已按新位置重新生成，因此按探针起点坐标对齐
    for chrom in store.chromosomes:
        by_start = dict(zip(store.chromosome_probes(chrom)["start"].tolist(), store.chromosome_values(chrom)))
        probes = other.chromosome_probes(chrom)
        values = other.chromosome_values(chrom)
        for row, start in enumerate(probes["start"].tolist()):
            np.testing.assert_allclose(values[row], by_start[start], rtol=0, atol=TOLERANCE)


def test_sample_name_from_filename():
    assert analysis.sample_name_from_filename("sample1.rpkm.txt") == "sample1.rpkm"
    assert analysis.sample_name_from_filename("sample1.txt") == "sample1"
    assert analysis.sample_name_from_filename("sample1") == "sample1"


def test_duplicate_sample_names_raise(tmp_path):
    """a.txt 与无扩展名的 a 两个文件得到相同的样本名。"""
    (tmp_path / "a.txt").write_text("1\t1\t1.0\n", encoding="utf-8")
    (tmp_path / "a").write_text("1\t1\t1.0\n", encoding="utf-8")
    with pytest.raises(analysis.AnalysisError):
        analysis.discover_rpkm_files(tmp_path)


def test_chromosome_label_for_output():
    assert chromosome_label(23) == "chrX"


@pytest.mark.parametrize(
    "rows, columns, strength, svd",
    [(2000, 12, 10.0, 1), (2000, 12, 10.0, 11), (150, 60, 5.0, 12), (3000, 100, 0.5, 12), (600, 300, 10.0, 12)],
    ids=["小队列", "小队列移除全部允许的分量", "探针数接近样本数", "中等队列弱结构", "大队列强结构"],
)
def test_remove_components_matches_svd(rows, columns, strength, svd):
    """用格拉姆矩阵特征分解移除主成分，与直接做奇异值分解的结果一致。

    前者的主成分越强，特征分解的相对精度越重要，所以数据里加入强度为 strength 的共同主成分。
    验收标准：重构数值的绝对差异不超过 1e-9，奇异值的相对差异不超过 1e-9。
    """
    rng = np.random.default_rng(rows + columns)
    loading = rng.normal(size=(rows, 1)) * np.sqrt(strength)
    z = loading @ rng.normal(size=(1, columns)) + rng.normal(size=(rows, columns))
    z = (z - z.mean(axis=0)) / z.std(axis=0)
    u, s, vt = np.linalg.svd(z, full_matrices=False)
    expected = z - (u[:, :svd] * s[:svd]) @ vt[:svd]
    singular, values = analysis.remove_components(z, svd, blas_threads=0)
    np.testing.assert_allclose(values, expected, rtol=0, atol=1e-9)
    np.testing.assert_allclose(singular, s, rtol=1e-9, atol=0)


def test_remove_nothing_returns_input():
    """移除 0 个分量时原样返回输入矩阵，奇异值仍然是全部的奇异值。"""
    rng = np.random.default_rng(11)
    z = rng.standard_normal((300, 9))
    singular, values = analysis.remove_components(z, 0)
    assert values is z
    np.testing.assert_allclose(singular, np.linalg.svd(z, compute_uv=False), rtol=1e-9, atol=0)


def test_precomputed_median_matches_recomputed(cohort, cohort_matrix):
    """传入预先算好的中位数时，结果与在函数内重新计算逐位相同。"""
    _, matrix = cohort_matrix
    block = chromosome_block(matrix, cohort["table"], 1)
    median = np.median(block, axis=1)
    recomputed = analysis.transform_chromosome(block, SVD, MIN_RPKM, blas_threads=0)
    precomputed = analysis.transform_chromosome(block, SVD, MIN_RPKM, blas_threads=0, median=median)
    assert np.array_equal(recomputed["values"], precomputed["values"])
    assert np.array_equal(recomputed["singular_values"], precomputed["singular_values"])
    assert np.array_equal(recomputed["sd"], precomputed["sd"]) and np.array_equal(recomputed["mask"], precomputed["mask"])
