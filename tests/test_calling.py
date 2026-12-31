"""判定与导出模块的测试：与对照基准逐项比较。"""

import io

import numpy as np
import pytest
from reference import reference_call_chromosome, reference_export_text, reference_smooth
from synthetic import INJECTIONS

from conifer import calling
from conifer.exporting import export_sample
from conifer.probes import chromosome_label
from conifer.store import AnalysisStore

THRESHOLD = 1.5


def _normalize(calls):
    return [
        (str(call["sampleID"]), call["chromosome"], int(call["start"]), int(call["stop"]), call["state"])
        for call in calls
    ]


def test_smoothing_matches_reference():
    rng = np.random.default_rng(11)
    values = rng.normal(size=(40, 3))
    np.testing.assert_allclose(calling.smooth_values(values), reference_smooth(values), rtol=0, atol=1e-12)
    # 探针数少于窗口大小时仍可平滑，且结果与对照基准一致
    small = rng.normal(size=(5, 2))
    np.testing.assert_allclose(calling.smooth_values(small), reference_smooth(small), rtol=0, atol=1e-12)
    assert calling.smooth_values(small).shape == small.shape


def test_find_runs():
    assert calling.find_runs([False, False]) == []
    assert calling.find_runs([]) == []
    assert calling.find_runs([True, True, False, True]) == [(0, 2), (3, 4)]
    assert calling.find_runs([False, True, True, True]) == [(1, 4)]
    assert calling.find_runs([True]) == [(0, 1)]
    assert calling.find_runs([False, False, True, False, True, True]) == [(2, 3), (4, 6)]


def test_merge_calls():
    assert calling.merge_calls([]) == []
    # 接触的区间（起点等于前一段终点）合并
    assert calling.merge_calls([(10, 20), (20, 30), (50, 60)]) == [(10, 30), (50, 60)]
    assert calling.merge_calls([(50, 60), (10, 40), (35, 70)]) == [(10, 70)]
    assert calling.merge_calls([(1, 5), (6, 9)]) == [(1, 5), (6, 9)]


def test_calls_match_reference(cohort_store):
    store = AnalysisStore(cohort_store)
    for chrom in store.chromosomes:
        probes = store.chromosome_probes(chrom)
        expected = reference_call_chromosome(
            store.chromosome_values(chrom),
            store.samples,
            chromosome_label(chrom),
            probes["start"],
            probes["stop"],
            THRESHOLD,
        )
        got = calling.call_chromosome(
            store.chromosome_values(chrom),
            store.samples,
            chromosome_label(chrom),
            probes["start"],
            probes["stop"],
            THRESHOLD,
        )
        assert _normalize(got) == _normalize(expected)
    assert _normalize(calling.call_store(store, THRESHOLD)), "合成队列应产生判定"


def _covered_fraction(segments, begin, end):
    """区间 [begin, end) 被若干区间并集覆盖的比例。"""
    union, current = 0, None
    for start, stop in sorted(segments):
        start, stop = max(start, begin), min(stop, end)
        if start >= stop:
            continue
        if current is None:
            current = [start, stop]
        elif start <= current[1]:
            current[1] = max(current[1], stop)
        else:
            union += current[1] - current[0]
            current = [start, stop]
    if current is not None:
        union += current[1] - current[0]
    return union / (end - begin)


def test_injected_events_are_recalled(cohort, cohort_store):
    """每个注入的拷贝数变异都应被召回：该样本的判定（取并集）覆盖注入区间的一半以上。"""
    store = AnalysisStore(cohort_store)
    table = cohort["table"]
    calls = _normalize(calling.call_store(store, THRESHOLD))
    for sample, chrom, first, last, factor in INJECTIONS:
        offset = int(np.flatnonzero(table.chromosome == chrom)[0])
        begin, end = table.start[offset + first], table.stop[offset + last - 1]
        sample_id = f"s{sample + 1:02d}"
        state = "dup" if factor > 1 else "del"
        segments = [(start, stop) for s, c, start, stop, kind in calls if s == sample_id and c == chromosome_label(chrom) and kind == state]
        assert _covered_fraction(segments, begin, end) >= 0.5, f"样本 {sample_id} 在 {chromosome_label(chrom)} 上的注入未被充分召回"


def test_clean_samples_have_no_calls(cohort_store):
    store = AnalysisStore(cohort_store)
    injected = {f"s{sample + 1:02d}" for sample, *_ in INJECTIONS}
    calls = calling.call_store(store, THRESHOLD)
    noisy = {call["sampleID"] for call in calls} - injected
    assert noisy == set(), f"未注入变异的样本出现判定：{noisy}"


def test_higher_threshold_removes_calls(cohort_store):
    store = AnalysisStore(cohort_store)
    assert len(calling.call_store(store, 10.0)) == 0


def test_export_matches_reference(cohort_store):
    """导出文本与旧版 np.savetxt 的输出逐字节一致。"""
    store = AnalysisStore(cohort_store)
    for sample in store.samples:
        handle = io.StringIO()
        export_sample(store, sample, handle)
        column = store.sample_column(sample)
        expected = "".join(
            reference_export_text(
                chromosome_label(chrom),
                store.chromosome_probes(chrom)["start"],
                store.chromosome_probes(chrom)["stop"],
                store.chromosome_probes(chrom)["name"],
                np.asarray(store.values[store.chromosome_slice(chrom), column], dtype=np.float64),
            )
            for chrom in store.chromosomes
        )
        assert handle.getvalue() == expected


def test_write_calls_format(tmp_path):
    path = tmp_path / "calls.txt"
    calling.write_calls(
        path,
        [{"sampleID": "s1", "chromosome": "chr1", "start": 10, "stop": 20, "state": "del"}],
    )
    assert path.read_text(encoding="utf-8") == "sampleID\tchromosome\tstart\tstop\tstate\ns1\tchr1\t10\t20\tdel\n"


def test_invalid_window_raises():
    with pytest.raises(calling.CallError):
        calling.smooth_values(np.zeros((30, 2)), window=10)


def test_nearest_search_matches_full_scan(monkeypatch):
    """就近查找与扫描整条序列的结果相同，包括跨越多次分块与找不到的情形。"""
    monkeypatch.setattr(calling, "REFINE_CHUNK", 3)
    rng = np.random.default_rng(5)
    condition = rng.random(50) < 0.3
    for position in range(51):
        before = np.flatnonzero(condition[:position])
        after = np.flatnonzero(condition[position:])
        assert calling._last_before(condition, position, -1) == (int(before[-1]) if before.size else -1)
        assert calling._first_from(condition, position, -1) == (position + int(after[0]) if after.size else -1)
    empty = np.zeros(10, dtype=bool)
    assert calling._last_before(empty, 10, 0) == 0 and calling._first_from(empty, 0, 9) == 9


def test_call_ending_without_inside_probe_reaches_last_probe():
    """候选区段之后再也没有回到边界内的探针时，区段终点取最后一个探针。

    构造：其余 59 个样本在后半段都是 −10，样本 s0 先是 +5（形成重复区段），随后是 +0.5。
    随后的探针上 s0 的数值虽然低于阈值，但仍是远离均值的离群值，不算回到边界内。
    """
    n_probes, n_samples = 40, 60
    values = np.zeros((n_probes, n_samples))
    values[20:, 1:] = -10.0
    values[20:30, 0] = 5.0
    values[30:, 0] = 0.5
    starts = np.arange(100, 100 + 10 * n_probes, 10)
    stops = starts + 5
    calls = calling.call_chromosome(values, [f"s{index}" for index in range(n_samples)], "chr1", starts, stops, 0.8)
    duplications = [call for call in calls if call["sampleID"] == "s0" and call["state"] == "dup"]
    assert duplications
    assert all(call["stop"] == int(stops[-1]) for call in duplications)
