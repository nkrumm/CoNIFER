"""迁移模块的测试：按旧版 PyTables 的结构写出样例文件，再迁移比较。"""

import numpy as np
import pytest

h5py = pytest.importorskip("h5py")

from conifer.legacy_hdf5 import LegacyHdf5Error, read_legacy_hdf5, run_convert
from conifer.store import AnalysisStore
from synthetic import write_legacy_hdf5


def _args(path, output):
    return type("Args", (), {"input": str(path), "output": str(output)})()


def test_convert_preserves_everything(tmp_path, cohort_store):
    store = AnalysisStore(cohort_store)
    legacy = tmp_path / "old.hdf5"
    write_legacy_hdf5(legacy, store)
    output = tmp_path / "new.conifer"
    run_convert(_args(legacy, output))
    converted = AnalysisStore(output)
    assert converted.samples == store.samples
    assert converted.chromosomes == store.chromosomes
    assert converted.row_ranges == store.row_ranges
    assert converted.singular_values == {chrom: None for chrom in store.chromosomes}
    np.testing.assert_array_equal(np.asarray(converted.values), np.asarray(store.values))
    np.testing.assert_array_equal(np.asarray(converted.probes), np.asarray(store.probes))
    assert converted.parameters["converted_from"] == str(legacy)


def test_convert_with_extra_probe_columns(tmp_path, cohort_store):
    store = AnalysisStore(cohort_store)
    legacy = tmp_path / "old.hdf5"
    write_legacy_hdf5(legacy, store, extra_probe_columns=True)
    samples, blocks = read_legacy_hdf5(str(legacy))
    assert samples == store.samples
    assert blocks[0][1].dtype.names == ("probeID", "start", "stop", "name")


def test_convert_fills_missing_sample_from_table_names(tmp_path, cohort_store):
    """样本表中缺某个样本时，按数值表的名称补入。"""
    store = AnalysisStore(cohort_store)
    legacy = tmp_path / "old.hdf5"
    written = write_legacy_hdf5(legacy, store, drop_sample=store.samples[0])
    samples, _ = read_legacy_hdf5(str(legacy))
    assert samples == written


def test_rejects_non_legacy_file(tmp_path):
    path = tmp_path / "empty.hdf5"
    with h5py.File(path, "w") as handle:
        handle.create_group("other")
    with pytest.raises(LegacyHdf5Error):
        read_legacy_hdf5(str(path))
    with pytest.raises(LegacyHdf5Error):
        read_legacy_hdf5(str(tmp_path / "missing.hdf5"))
