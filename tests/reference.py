"""对照基准：旧版 0.2.2 算法的逐行转写（Python 3，修复缺陷 D1 至 D4）。

本模块只用于验收，不参与正式流程，也不做任何性能优化。
每一行都尽量贴近 archive/legacy_python2 中的原始写法，以便逐项对照。
"""

import io

import numpy as np


def reference_load_probes(path):
    """旧版 loadProbeList 的写法：csv.DictReader 逐行读取，每个探针一个字典。只支持无表头或 chr 表头。"""
    import csv

    probes = []
    with open(path, newline="") as handle:
        first = handle.read(1024)
        handle.seek(0)
        sniffer = csv.Sniffer()
        header = sniffer.has_header(first)
        dialect = sniffer.sniff(first)
        reader = csv.DictReader(handle, dialect=dialect)
        if not header:
            reader.fieldnames = ["chr", "start", "stop", "name"]
        probe_id = 1
        for row in reader:
            probes.append({"probeID": probe_id, "chr": parse(row["chr"]), "start": int(row["start"]), "stop": int(row["stop"]), "name": row["name"]})
            probe_id += 1
    return probes


def parse(text):
    label = text.replace("chr", "")
    return 23 if label == "X" else (24 if label == "Y" else int(label))


def reference_read_rpkm_files(paths):
    """旧版读取 RPKM 文件的写法：逐文件顺序调用 np.loadtxt。"""
    return [np.loadtxt(path, delimiter="\t", usecols=[2]) for path in paths]


def reference_zrpkm(matrix, median, sd):
    """旧版 zrpkm 的调用方式：沿列逐个调用 Python 函数。"""

    def zrpkm(column):
        return (column - median) / sd

    return np.apply_along_axis(zrpkm, 0, matrix)


def reference_analyze_chromosome(matrix, svd, min_rpkm):
    """旧版 analyze 对一条染色体的处理（已修复切片缺陷 D1）。

    返回（中位数, 标准差, 探针掩码, 奇异值, 重构矩阵）。
    """
    median = np.median(matrix, 1)
    sd = np.std(matrix, 1)
    probe_mask = median >= min_rpkm
    rpkm = matrix[probe_mask, :]
    z = reference_zrpkm(rpkm, median[probe_mask], sd[probe_mask])
    U, S, Vt = np.linalg.svd(z, full_matrices=False)
    new_S = np.diag(np.hstack([np.zeros([svd]), S[svd:]]))
    values = np.dot(U, np.dot(new_S, Vt))
    return median, sd, probe_mask, S, values


def reference_smooth(values, window=15):
    """旧版 rpkm_data.smooth：逐行卷积后用 vstack 逐行堆叠。values 的形状为探针数乘样本数。"""
    weightings = np.blackman(window)
    weightings = weightings / weightings.sum()
    smoothed_data = np.array([])
    for row in values.transpose():
        smoothed = np.convolve(row, weightings)[(window - 1) // 2 : -((window - 1) // 2)]
        if smoothed_data.size == 0:
            smoothed_data = smoothed
        else:
            smoothed_data = np.vstack([smoothed_data, smoothed])
    return smoothed_data.transpose()


def reference_getbkpoints(mask):
    """旧版 getbkpoints：返回布尔序列中取值为真的区段的（起点, 终点）下标。"""
    bkpoints = np.nonzero(np.logical_xor(mask[0:-1], mask[1:]))[0] + 1
    if mask[0] == 1:
        bkpoints = np.hstack([0, bkpoints])
    if mask[-1] == 1:
        bkpoints = np.hstack([bkpoints, len(mask)])
    return bkpoints.reshape(len(bkpoints) // 2, 2)


def reference_merge_calls(calls):
    """旧版 mergeCalls：按起点排序后合并接触或重叠的区间。"""
    if len(calls) == 0:
        return []
    out_calls = []
    starts = np.array([call["start"] for call in calls], dtype=np.int64)
    ordered = np.array(calls, dtype=object)[np.argsort(starts)]
    pstart = ordered[0]["start"]
    pstop = ordered[0]["stop"]
    for call in ordered:
        if call["start"] <= pstop:
            pstop = max(call["stop"], pstop)
        else:
            out_calls.append(
                {"sampleID": call["sampleID"], "chromosome": call["chromosome"], "start": pstart, "stop": pstop, "state": call["state"]}
            )
            pstart = call["start"]
            pstop = call["stop"]
    out_calls.append(
        {"sampleID": call["sampleID"], "chromosome": call["chromosome"], "start": pstart, "stop": pstop, "state": call["state"]}
    )
    return out_calls


def reference_call_chromosome(values, samples, chrom_label, exon_starts, exon_stops, threshold):
    """旧版 CF_call 对一条染色体的处理。values 的形状为探针数乘样本数。"""
    data = reference_smooth(values)
    mean = np.mean(data, axis=1)
    sd = np.std(data, axis=1)

    all_calls = []
    for index, sample in enumerate(samples):
        sample_data = data[:, index : index + 1].flatten()
        dup_mask = sample_data >= threshold
        del_mask = sample_data <= -1 * threshold
        dup_bkpoints = reference_getbkpoints(dup_mask)
        del_bkpoints = reference_getbkpoints(del_mask)

        dups = []
        for start, stop in dup_bkpoints:
            try:
                new_start = np.max(np.where(sample_data[:start] < (mean[:start] + 3 * sd[:start])))
            except ValueError:
                new_start = 0
            try:
                new_stop = stop + np.min(np.where(sample_data[stop:] < (mean[stop:] + 3 * sd[stop:])))
            except ValueError:
                new_stop = data.shape[1] - 1
            dups.append(
                {"sampleID": sample, "chromosome": chrom_label, "start": exon_starts[new_start], "stop": exon_stops[new_stop], "state": "dup"}
            )

        dels = []
        for start, stop in del_bkpoints:
            try:
                new_start = np.max(np.where(sample_data[:start] > (-1 * mean[:start] - 3 * sd[:start])))
            except ValueError:
                new_start = 0
            try:
                new_stop = stop + np.min(np.where(sample_data[stop:] > (-1 * mean[stop:] - 3 * sd[stop:])))
            except ValueError:
                new_stop = data.shape[1] - 1
            dels.append(
                {"sampleID": sample, "chromosome": chrom_label, "start": exon_starts[new_start], "stop": exon_stops[new_stop], "state": "del"}
            )

        dels = reference_merge_calls(dels)
        dups = reference_merge_calls(dups)
        all_calls.extend(list(dels))
        all_calls.extend(list(dups))
    return all_calls


def reference_export_text(chrom_label, starts, stops, names, values):
    """旧版 export_sample 的写法：np.savetxt，格式为 %s、%d、%d、%s、%f。"""
    dtype = np.dtype([("chr", "U10"), ("start", "<u4"), ("stop", "<u4"), ("name", "U20"), ("SVDZRPKM", np.float64)])
    out = np.empty(len(starts), dtype=dtype)
    out["SVDZRPKM"] = values
    out["chr"] = np.repeat(chrom_label, len(out))
    out["start"] = starts
    out["stop"] = stops
    out["name"] = names
    buffer = io.StringIO()
    np.savetxt(buffer, out, fmt=["%s", "%d", "%d", "%s", "%f"], delimiter="\t")
    return buffer.getvalue()


def reference_rpkm_text(bam_path, table, contig_names):
    """旧版 CF_bam2RPKM 的写法：逐探针 fetch，在循环里逐条读段判断。"""
    import pysam

    handle = pysam.AlignmentFile(bam_path, "rb")
    total_reads = float(handle.count(until_eof=True))
    readcount = np.zeros(len(table))
    exon_bp = np.zeros(len(table))
    probe_ids = np.zeros(len(table))
    counter = 0
    for chrom, start, stop in zip(table.chromosome, table.start, table.stop):
        for read in handle.fetch(contig_names[int(chrom)], int(start), int(stop)):
            if read.reference_start + 1 >= int(start):
                readcount[counter] += 1
        exon_bp[counter] = int(stop) - int(start)
        probe_ids[counter] = counter + 1
        counter += 1
    handle.close()
    rpkm = (10**9 * (readcount) / (exon_bp)) / (total_reads)
    out = np.vstack([probe_ids, readcount, rpkm])
    buffer = io.StringIO()
    np.savetxt(buffer, out.transpose(), delimiter="\t", fmt=["%d", "%d", "%f"])
    return buffer.getvalue()
