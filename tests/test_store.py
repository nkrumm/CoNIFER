"""存储模块的测试。"""

import numpy as np
import pytest

from conifer.store import (
    FORMAT_VERSION,
    AnalysisStore,
    StoreError,
    StoreWriter,
    write_store,
)

N_SAMPLES = 4
N_ROWS = 10


def _probes(names, first_id=1):
    dtype = np.dtype([("probeID", "<u4"), ("start", "<u4"), ("stop", "<u4"), ("name", f"U{max(20, max(len(n) for n in names))}")])
    out = np.zeros(len(names), dtype=dtype)
    out["probeID"] = np.arange(first_id, first_id + len(names))
    out["start"] = np.arange(len(names)) * 1000 + 1
    out["stop"] = out["start"] + 500
    out["name"] = names
    return out


def _rng():
    return np.random.default_rng(7)


@pytest.mark.parametrize("dtype", ["float64", "float32"])
def test_round_trip(tmp_path, dtype):
    rng = _rng()
    names = [f"G{i}" for i in range(N_ROWS)]
    blocks = [
        (1, _probes(names[:6]), rng.normal(size=(6, N_SAMPLES)), [3.0, 2.0]),
        (2, _probes(names[6:], first_id=7), rng.normal(size=(4, N_SAMPLES)), None),
    ]
    path = tmp_path / "analysis.conifer"
    write_store(path, ["a", "b", "c", "d"], {"svd": 2}, blocks, dtype=dtype)

    store = AnalysisStore(str(path))
    assert store.samples == ["a", "b", "c", "d"]
    assert store.chromosomes == [1, 2]
    assert store.row_ranges == {1: (0, 6), 2: (6, 10)}
    assert store.singular_values == {1: [3.0, 2.0], 2: None}
    assert store.parameters == {"svd": 2}
    assert store.meta["format_version"] == FORMAT_VERSION
    assert store.values.dtype == np.dtype(dtype)
    assert isinstance(store.values, np.memmap)
    np.testing.assert_allclose(np.asarray(store.values[:6]), np.asarray(blocks[0][2], dtype=dtype), rtol=0, atol=0)
    np.testing.assert_allclose(np.asarray(store.values[6:]), np.asarray(blocks[1][2], dtype=dtype), rtol=0, atol=0)
    assert store.probes["probeID"].tolist() == list(range(1, 11))
    assert store.chromosome_values(2).shape == (4, N_SAMPLES)
    assert store.chromosome_probes(1)["name"].tolist() == names[:6]
    assert store.sample_column("c") == 2


def test_rows_within_matches_legacy_region_query(tmp_path):
    rng = _rng()
    names = [f"G{i}" for i in range(5)]
    probes = _probes(names)
    probes["start"] = [100, 600, 1100, 1600, 2100]
    probes["stop"] = [500, 1000, 1500, 2000, 2500]
    path = tmp_path / "analysis.conifer"
    write_store(path, ["a", "b"], {}, [(1, probes, rng.normal(size=(5, 2)), None)])
    store = AnalysisStore(str(path))
    # 起点不小于 700 且终点不大于 2000 的探针：下标 2 与 3
    assert store.rows_within(1, 700, 2000).tolist() == [2, 3]


def test_writer_rejects_non_empty_directory(tmp_path):
    (tmp_path / "existing").mkdir()
    (tmp_path / "existing" / "file.txt").write_text("x")
    with pytest.raises(StoreError):
        StoreWriter(tmp_path / "existing", _probes(["A"]), 1)
    with pytest.raises(StoreError):
        StoreWriter(tmp_path / "existing" / "file.txt", _probes(["A"]), 1)


def test_writer_rejects_wrong_block_shape(tmp_path):
    writer = StoreWriter(tmp_path / "analysis.conifer", _probes(["A", "B"]), 3)
    with pytest.raises(StoreError):
        writer.write_block(0, np.zeros((2, 2)))
    writer.close()


def test_writer_requires_row_order(tmp_path):
    writer = StoreWriter(tmp_path / "analysis.conifer", _probes(["A", "B"]), 2)
    with pytest.raises(StoreError):
        writer.write_block(1, np.zeros((1, 2)))
    with pytest.raises(StoreError):
        writer.write_block(0, np.zeros((1, 2)))
        writer.finish({})
    writer.close()


def test_open_rejects_invalid_paths(tmp_path):
    with pytest.raises(StoreError):
        AnalysisStore(tmp_path / "missing")
    with pytest.raises(StoreError):
        AnalysisStore(tmp_path)
    path = tmp_path / "bad.conifer"
    write_store(path, ["a"], {}, [(1, _probes(["A"]), np.zeros((1, 1)), None)])
    meta_path = path / "meta.json"
    meta_path.write_text(meta_path.read_text(encoding="utf-8").replace('"format_version": 1', '"format_version": 99'), encoding="utf-8")
    with pytest.raises(StoreError):
        AnalysisStore(path)


def test_unknown_sample_and_chromosome(tmp_path):
    path = tmp_path / "analysis.conifer"
    write_store(path, ["a"], {}, [(1, _probes(["A"]), np.zeros((1, 1)), None)])
    store = AnalysisStore(path)
    with pytest.raises(StoreError):
        store.sample_column("zz")
    with pytest.raises(StoreError):
        store.chromosome_slice(5)
