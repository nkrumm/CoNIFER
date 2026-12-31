"""绘图模块的测试：验证图像能生成、参数能解析。"""

import argparse

import pytest

pytest.importorskip("matplotlib")

from conifer import calling, plotting
from conifer.store import AnalysisStore


def _args(**values):
    return argparse.Namespace(**values)


def test_parse_region():
    assert plotting.parse_region("chr1:1000-2000") == (1, 1000, 2000)
    assert plotting.parse_region("chrX:5-6") == (23, 5, 6)
    assert plotting.parse_region("1\t100\t200") == (1, 100, 200)
    with pytest.raises(plotting.PlotError):
        plotting.parse_region("nonsense")


def test_parse_sample_specs():
    """未指定颜色的样本依次取 r、b、g、y。"""
    specs = plotting.parse_sample_specs(["r:s1", "s2", "s3", "b:s4", "s5"])
    assert specs == [("r", "s1"), ("r", "s2"), ("b", "s3"), ("b", "s4"), ("g", "s5")]


@pytest.mark.parametrize("sample", ["none", ["r:s03", "s05"]])
def test_plot_creates_image(cohort_store, tmp_path, sample):
    output = tmp_path / "region.png"
    plotting.run_plot(_args(input=cohort_store, region="chr1:300000-900000", output=str(output), sample=sample))
    assert output.stat().st_size > 0


def test_region_without_probes_raises(cohort_store, tmp_path):
    with pytest.raises(plotting.PlotError):
        plotting.run_plot(_args(input=cohort_store, region="chr1:5000000-6000000", output=str(tmp_path / "x.png"), sample="none"))


def test_plotcalls_creates_image_per_call(cohort_store, tmp_path):
    store = AnalysisStore(cohort_store)
    calls = calling.call_store(store, 1.5)
    assert calls
    calls_path = tmp_path / "calls.txt"
    calling.write_calls(calls_path, calls)
    output_dir = tmp_path / "plots"
    plotting.run_plotcalls(_args(input=cohort_store, calls=str(calls_path), outputdir=str(output_dir), window=50))
    images = sorted(path.name for path in output_dir.iterdir())
    assert len(images) == len(calls)
    assert all(name.endswith(".png") and name.startswith("chr") for name in images)


def test_plot_scree(tmp_path):
    output = tmp_path / "scree.png"
    plotting.plot_scree({"1": [3.0, 2.0, 1.0], "2": [5.0, 4.0, 3.0]}, [1, 2], 12, str(output))
    assert output.stat().st_size > 0
