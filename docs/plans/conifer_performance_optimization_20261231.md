# CoNIFER performance optimization: analysis, evidence and changes (2026-12-31)

> Applies to version 0.4.0, branch `feature/python3-port`. Measurements are in `docs/benchmark/conifer_performance_benchmark_20261231.md`.

## 1. Goal and boundaries

The goal was to find where CoNIFER actually spends its time, judged by its purpose (copy number variant detection in cohort exome sequencing data), and to make it as fast as possible within the boundaries confirmed below.

| Item | Decision |
|------|----------|
| Third-party dependencies | None added; only numpy, pysam and threadpoolctl |
| Numerics | Mathematically equivalent algorithms with a different computational path were allowed; acceptance criterion: differences from the existing implementation at the 1e-9 level or below |
| Benchmark data | Both synthetic and real data; the real data come from an internal data directory, and the analysis used an internal working directory |
| Commits | One commit per optimization, on the `feature/python3-port` branch, not pushed |

## 2. Three corrections to the previous measurement method

This round's conclusions differ greatly from the previous benchmark report. The root cause is three distortions in the previous measurement method. All three have been corrected in the new benchmark script.

1. The synthetic reads were not realistic. The synthetic alignment file of the previous report had reads whose sequences were all A, quality values all I, read names one character long and no optional tags, so it compressed extremely well. Real reads are about 40 bytes compressed and about 340 bytes uncompressed (a compression ratio of 7.7). On real reads, creating a read object in pysam takes about 0.85 microseconds, four times as long as on the synthetic reads. The previous report therefore underestimated the cost of decompression and read-object creation and overestimated the share of the counting loop's own logic; the legacy baseline of "10 million reads in 12.77 seconds" was likewise too optimistic. With reads that resemble real data, the legacy per-probe approach needs about 50 seconds even with only 1 million reads.
2. Inflation by the profiler. cProfile times every Python-level function call, so the line-by-line parsing of the probe file showed 1.17 seconds under the profiler but only 0.25 seconds when timed directly. In this round every stage was timed directly.
3. Data size. The previous report used only 60 samples with 10 million reads; a real sample has 69 million to 184 million records and 3 to 7 GB.

## 3. Facts about the real data

- Coordinate system and capture kit: the alignment files are hg38, Agilent V6 (as labelled in each sample's `_depth.txt`), reads are 107 to 141 bases long, read names are 39 characters, and every record carries seven optional tags (NM, MD, MC, MQ, AS, XS, RG). The probe file bundled with the repository is the hg19 NimbleGen probe set and cannot be used with these data.
- Probe file: each sample directory contains a `_cover.txt` with the hg38 intervals of the Agilent V6 capture targets (1-based, closed), which is exactly the coordinate convention the probe file format expects. It has 221357 intervals (after dropping rows whose stop is not greater than their start and 5 rows on non-standard chromosomes). It was used as the real probe file in this round.
- Read channel: the data live on a network share, mounted in WSL through the 9p protocol with a maximum message size of 64 KB. Running a whole-file benchmark directly on the share would only measure the network, not the code. Measurements on the original 3.06 GB file (unread regions, 32 to 64 MB each):

  | Read method | Speed |
  |----------|------|
  | `dd`, 64 KB per read | 0.30 MB per second |
  | `dd`, 1 MB per read | 0.37 MB per second |
  | `dd`, 16 MB per read | 0.70 MB per second |
  | Python file object read in 64 KB pieces, 64 KB buffer | 0.19 MB per second |
  | Python file object read in 64 KB pieces, 1 MB buffer | 0.59 MB per second |
  | Python file object read in 64 KB pieces, 8 MB buffer | 1.04 MB per second |

  htslib reads each BGZF block in two steps (the 18-byte block header, then the rest of the block), which is effectively a 64 KB read each time. Going by the first row of the table, a 3.06 GB file would take nearly 3 hours. Every mitigation that was evaluated turned out to be unworkable: handing pysam a Python file object with an 8 MB buffer does not work, because pysam treats a file object as a stream and does not support seeking to or querying virtual offsets, which the block-splitting approach depends on; issuing a read-ahead hint (`posix_fadvise`) before reading had no effect (0.23 MB per second with the hint versus 0.24 MB per second without). The only workable options are to copy the file to a local disk or to run on the Linux server where the file lives.
- Local subset: records on chromosomes 1, 21 and 22 were extracted from the smallest sample (sample A: 3.06 GB, 69 million records), 9581055 records and 421 MB in total, with an index. All processor-bound measurements were done on this subset.
- Index freshness: in the five samples checked, the index file is about one hour older than the alignment file, and htslib warns about it. `--total-reads scan` therefore remains the default and `index` is only an option.

## 4. Where the time goes, per stage

### 4.1 rpkm read counting (real subset)

| Measurement | Time | Notes |
|--------|------|------|
| Decompressing the whole file, nothing else | 6.0 s | 421 MB decompresses to 3247 MB, about 550 MB per second |
| Iterating the whole file record by record (`count(until_eof=True)`) | 7.9 s | 0.82 microseconds per record, already close to the decompression floor |
| Iterating chromosome 21 with no processing at all | 0.67 s | 767341 records, 0.87 microseconds each |
| Legacy per-probe approach (2278 probes on chromosome 21) | 2.32 s | about 1 millisecond per probe |
| 0.3.0 implementation, single process, scanning for the total | 20.3 s | two passes over the file |
| 0.3.0 implementation, 6 processes, scanning for the total | 9.2 s | the work of two passes is unchanged, only parallel |

```
Where the time goes in rpkm
├── [measured] the cost per read is dominated by pysam creating the read object (about 0.85 µs); the Python layer cannot reduce it
├── [measured] decompression is about 0.6 µs per read, the same order as object creation
├── [measured] the counting loop's own logic (binary search, dictionary accumulation) is under 0.2 µs per read and not a major cost
└── [inference] the only levers are the number of passes and the degree of parallelism
    ├── 0.3.0: one pass to count all records + one pass counting by genomic bins = two passes
    └── 0.4.0: split the file on BGZF block boundaries; one pass per range yields both the total record count and the probe counts
```

### 4.2 analyze (194075 probes by 60 samples, direct timing)

| Step | 0.3.0 | Notes |
|------|-------|------|
| Reading the RPKM text files (single process) | 0.99 s | numpy's C implementation, about 95 ns per line |
| Component removal (LAPACK singular value decomposition) | 0.54 s (6 BLAS threads) or 0.26 s (1 thread) | with 6 threads the variance is enormous; the same item differed 20-fold between two rounds of measurement |
| Median | 0.40 s | computed twice per chromosome |
| Probe file parsing | 0.25 s | line by line in Python |
| Whole run | 3.40 s (6 processes) | |

Direct timing of the two algorithms for component removal on the 19822-probe matrix (single thread):

| Samples | LAPACK singular value decomposition | Gram-matrix eigendecomposition |
|--------|-----------------------------------|--------------------------------|
| 60 | 66 ms | 2.9 ms |
| 200 | 351 ms | 25 ms |
| 500 | 1195 ms | 118 ms |

Effect of the BLAS thread count on the eigendecomposition (500 samples): 1 thread 20 ms, 2 threads 18 ms, 3 threads 16 ms, 6 threads 2669 ms.

### 4.3 call, export, plot

These three stages take milliseconds to under a second and have no unreasonable cost that scales with the data. call takes 0.26 s at threshold 1.5; export takes 0.18 s for one sample, mostly formatting 190000 lines of text; plot is dominated by matplotlib rendering, 0.14 s for a region plot and 0.12 s per call plot. This round only fixed one correctness defect in call (see 5.5) and made no performance changes.

## 5. Changes and verification

### 5.1 Read counting: one pass, in parallel (commit "Count reads in a single parallel pass split on BGZF block boundaries")

- Approach: the virtual offset after the header is the position of the first record. The file is split into byte ranges on BGZF block starts (eight times the number of workers); each range reads from one block start to the next and tallies both the total record count and the per-probe counts.
- Read assignment: during iteration only the read start is recorded; after the iteration, numpy assigns all reads at once. Only reads whose start is exactly one less than a probe's start need their end checked (reads shorter than 2 are not counted); these are about 1% of reads and are recorded separately during iteration.
- Safety measures: a split point must be the start of a record. After choosing a block start, the records of the immediately preceding block are walked by record length starting from that block's first record, and the walk must land exactly on the block end; each range's result carries the virtual offset of its end, and the parent process checks that adjacent ranges join up. If any check fails (for example in files written by some Java tools where records cross block boundaries), the whole run falls back to the genomic-bin scheme with a warning.
- Verification: the counts of all 221357 probes are identical, one by one, to the legacy per-probe approach. New tests cover random multi-block files, reads of length 0 and 1, counting consistency across ranges, and the mandatory fallback when a split point lands inside a record.

### 5.2 Probe file parsing: vectorized fast path (commits "Add a vectorized fast path for probe file parsing" and "Reduce the peak memory of the probe fast path")

- Approach: pure ASCII text is handled as bytes and other text as UTF-32 code points, both turned into integer arrays. Newlines, separators and field boundaries are all located with numpy; numeric columns are summed by place value; the chromosome column calls the parsing function only for the few distinct values.
- Fallback: irregular files (quotes, inconsistent field counts, spaces or signs in numbers, unparseable chromosome names, and so on) fall back to the original line-by-line parsing. Both paths produce the same result, and error messages with line numbers come from the line-by-line parser.
- Verification: identical element by element to line-by-line parsing under six layouts (with and without header, LF and CRLF, tab and comma, blank lines, no final newline); eight classes of irregular files fall back correctly. The 194075-line file drops from 0.25 s to about 0.12 s.
- Peak memory: the first version of the fast path had a peak resident memory 70 MB higher than line-by-line parsing. There were three sources, all removed: the blank-line check reduced a boolean array by summation, which numpy first cast to 64-bit integers as a whole (51 MB); now a logical-or reduction is used. Layout detection held the whole text in `io.StringIO` at 4 bytes per character (18 MB); now a regular expression takes only the first non-blank line. Field extraction built an index matrix for the whole column at once; now it works in blocks of 65536 rows. The name column no longer builds a fixed-width array sized by the longest name: the longest name in the real Agilent probe file has 178 characters and used to add 157 MB. After the change the peak for the bundled file is 123 MB versus 92 MB for line-by-line parsing; for the real Agilent file it is 145 MB versus 101 MB.

### 5.3 Component removal: Gram-matrix eigendecomposition (commit "Remove components with a Gram-matrix eigendecomposition and default to 2 BLAS threads")

- Basis: let the singular value decomposition of the z-score matrix z be U Σ Vᵀ. Removing the first k components gives z − U_k Σ_k V_kᵀ = z − z V_k V_kᵀ, that is, z minus its projection onto the subspace spanned by the first k right singular vectors. The right singular vectors and the singular values follow from the eigendecomposition of zᵀz.
- Numerical difference: on simulated data with a strong principal-component structure, the maximum absolute difference in the reconstructed values is 3.2e-13 and the maximum relative difference in the singular values is 6.2e-14; the acceptance criterion in the tests is 1e-9. The existing tests' relative tolerance of 1e-12 on the singular values also passes.
- The LAPACK path is kept as the reference (`tests/reference.py`) and unchanged.

### 5.4 Other analyze changes (same commit)

- The median of each chromosome is computed once instead of twice.
- The default of `--blas-threads` changed from 0 (leave the library's setting alone) to 2. Measured, the eigendecomposition is up to a hundred times slower when the thread count equals the number of processor cores, with enormous variance.

### 5.5 Correctness fix in call (commit "Fix the out-of-range crash when boundary refinement finds no probe in the stop direction")

When boundary refinement finds no probe returning inside the band in the stop direction, 0.3.0 used "segment stop plus number of probes minus one", which is out of range and crashes; the legacy code misused the number of samples minus one as an index (defect D10). It now takes the last probe, symmetric with "take the first probe if none is found" in the start direction. On data with 194075 probes and 60 samples, a threshold of 0.8 triggers it. Boundary refinement also now searches outward from the candidate segment on both sides; the result is unchanged.

## 6. Options evaluated and not adopted

| Option | Why not adopted |
|------|--------------|
| A just-in-time compilation dependency such as numba, or parsing the BAM format byte by byte | The decision was not to add dependencies. Byte-level parsing would lower the per-read cost from about 0.85 µs to about 0.3 µs, but it means handling every detail of the record format ourselves and carries high maintenance risk; with parallelism, decompression is already a cost of the same order, so the gain is limited |
| In index mode, fetching only near the probes and skipping the stretches between them | One region fetch takes about 70 µs, about the cost of sequentially iterating 100 reads; most Agilent V6 targets are only a few thousand bases apart, so skipping them does not pay off and the gain is small and uncertain |
| A binary intermediate format for RPKM | Would cut the text reading in analyze from about 0.5 s to tens of milliseconds, but it changes the file format, which is outside the boundary of "performance and engineering improvements only" |
| Counting in the C layer with library routines such as `samtools view -c` | These routines count "reads overlapping a region", whereas CoNIFER's rule is "the read start lies between start − 1 and stop"; the two treat reads starting before the probe differently and cannot be converted into each other |

## 7. Conditions of applicability and remaining headroom

- Single-pass counting relies on "records do not cross BGZF block boundaries". Files written by htslib, samtools and sambamba all satisfy this; files that do not fall back automatically to the genomic-bin scheme, with the same result and the same speed as 0.3.0.
- When the alignment files are on a network share, the bottleneck is read speed, not computation. Production runs belong on the Linux server where the files live.
- About 1.26 µs per read (object creation plus position recording and range checks) is the floor for the Python layer. By this estimate a sample with 100 million records needs about 126 seconds of processor time, about 8 seconds on 16 cores, plus the time to read the file; this estimate was not measured on a 16-core machine.
- The remaining time in analyze is mostly reading the RPKM text files (numpy's C implementation) and computing the median.
