"""命令行入口的测试：端到端流程与退出码。"""

import importlib.util

import numpy as np
import pytest
from synthetic import N_SAMPLES, write_legacy_hdf5

from conifer import __version__, cli
from conifer.store import AnalysisStore


def test_version(capsys):
    with pytest.raises(SystemExit) as info:
        cli.main(["--version"])
    assert info.value.code == 0
    assert f"CoNIFER {__version__}" in capsys.readouterr().out


def test_subcommand_is_required():
    with pytest.raises(SystemExit) as info:
        cli.main([])
    assert info.value.code == 2


def test_end_to_end(cohort, tmp_path):
    probes, rpkm_dir = str(cohort["probes"]), str(cohort["rpkm_dir"])
    output = tmp_path / "analysis.conifer"
    deviations = tmp_path / "sd.txt"
    assert cli.main(["analyze", "--probes", probes, "--rpkm_dir", rpkm_dir, "--output", str(output), "--svd", "2", "--write_sd", str(deviations), "--workers", "1"]) == 0
    assert (output / "meta.json").exists() and (output / "values.npy").exists() and (output / "probes.npy").exists()
    assert len(deviations.read_text(encoding="utf-8").splitlines()) == N_SAMPLES

    calls = tmp_path / "calls.txt"
    assert cli.main(["call", "-i", str(output), "--output", str(calls), "--threshold", "1.5"]) == 0
    assert calls.read_text(encoding="utf-8").startswith("sampleID\tchromosome\tstart\tstop\tstate\n")

    export_dir = tmp_path / "export"
    assert cli.main(["export", "-i", str(output), "-o", str(export_dir)]) == 0
    assert len(list(export_dir.glob("*.bed"))) == N_SAMPLES
    single = tmp_path / "s03.bed"
    assert cli.main(["export", "-i", str(output), "-o", str(single), "-s", "s03"]) == 0
    assert single.read_text(encoding="utf-8").splitlines()[0].startswith("chr1\t")

    picture = tmp_path / "region.png"
    assert cli.main(["plot", "-i", str(output), "--region", "chr1:300000-900000", "--output", str(picture), "--sample", "r:s03"]) == 0
    assert picture.stat().st_size > 0

    plot_dir = tmp_path / "plots"
    assert cli.main(["plotcalls", "-i", str(output), "--calls", str(calls), "--outputdir", str(plot_dir), "--window", "50"]) == 0
    assert any(plot_dir.iterdir())

    legacy = tmp_path / "old.hdf5"
    write_legacy_hdf5(legacy, AnalysisStore(output))
    converted = tmp_path / "converted.conifer"
    assert cli.main(["convert", "-i", str(legacy), "-o", str(converted)]) == 0
    np.testing.assert_array_equal(np.asarray(AnalysisStore(converted).values), np.asarray(AnalysisStore(output).values))


def test_runtime_error_exit_code(tmp_path, capsys):
    """运行错误时退出码为 1（旧版为 0，缺陷 D6）。"""
    code = cli.main(["analyze", "--probes", str(tmp_path / "missing.txt"), "--rpkm_dir", str(tmp_path), "--output", str(tmp_path / "out")])
    assert code == 1
    assert "[错误]" in capsys.readouterr().err


def test_existing_output_is_not_overwritten(cohort, tmp_path):
    output = tmp_path / "analysis.conifer"
    args = ["analyze", "--probes", str(cohort["probes"]), "--rpkm_dir", str(cohort["rpkm_dir"]), "--output", str(output), "--svd", "2", "--workers", "1"]
    assert cli.main(args) == 0
    assert cli.main(args) == 1


def test_export_unknown_sample_fails(cohort_store, tmp_path):
    assert cli.main(["export", "-i", str(cohort_store), "-o", str(tmp_path / "x.bed"), "-s", "no_such_sample"]) == 1


@pytest.mark.skipif(importlib.util.find_spec("pysam") is not None, reason="已安装 pysam")
def test_rpkm_without_pysam_gives_install_hint(tmp_path, capsys):
    (tmp_path / "probes.txt").write_text("1\t100\t200\tA\n", encoding="utf-8")
    code = cli.main(["rpkm", "--probes", str(tmp_path / "probes.txt"), "--input", str(tmp_path / "x.bam"), "--output", str(tmp_path / "x.txt")])
    assert code == 1
    assert "pysam" in capsys.readouterr().err
