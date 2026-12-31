# CoNIFER performance optimization benchmark report (0.4.0)

> Date: 2026-12-31. Branch: `feature/python3-port`. Raw data: `conifer_performance_benchmark_20261231.json` (full benchmark) and `conifer_performance_benchmark_200samples_20261231.json` (analyze with 200 samples) in the same directory. Analysis and evidence: `docs/plans/conifer_performance_optimization_20261231.md`.

## 1. Measurement environment

| Item | Content |
|------|------|
| Operating system | WSL2 (Windows Subsystem for Linux) Ubuntu 24.04, virtual machine with 6 processor cores and 7.6 GB of memory |
| Software versions | Python 3.12.3, numpy 2.6.0, pysam 0.24.1, h5py 3.16.0, threadpoolctl |
| Scripts | `benchmarks/benchmark_synthetic.py`; version-to-version comparison with `benchmarks/compare_versions.py` |
| Synthetic data | An RPKM cohort of 60 samples by 194075 probes; a synthetic alignment file with 10 million reads whose composition is close to real reads: random sequences and quality values, 39-character read names, 7 optional tags per record, about 40 bytes per record after compression |
| Real data | A subset of sample A covering chromosomes 1, 21 and 22: 9581055 records, 421 MB; the probe file is the Agilent V6 capture target list for hg38, 221357 probes |
| Timing method | Each item runs in its own subprocess, 3 times, keeping the fastest; the legacy approach takes nearly a minute per run on the real subset, so it was run once |
| Memory | Peak resident memory of the subprocess (VmHWM in `/proc/self/status`) |

The "legacy approach" is taken from `tests/reference.py` (a line-by-line transcription of the original algorithm). "0.3.0" is the previous implementation: the fifth commit of this branch, titled "Rewrite the README, add the design document, implementation plan and benchmark report". The number of worker processes is 6. analyze, call and export are compared end to end, with both sides reading their input and writing their output. The HDF5 files of the legacy baseline are read and written with h5py; the PyTables used by the original adds another layer on top, so the baseline for these three items is optimistic for the legacy code.

## 2. Results relative to the legacy approach

| Item | Legacy approach | New implementation (single process) | Speed-up | New implementation (parallel) | Speed-up | New implementation (parallel, total from index) | Speed-up |
|---|---|---|---|---|---|---|---|
| Probe file reading | 0.64 s | 0.24 s | 2.7× | n/a | n/a | n/a | n/a |
| RPKM file reading (60 samples) | 0.89 s | 1.22 s | 0.7× | 0.54 s | 1.6× | n/a | n/a |
| z-score computation (chromosome 1) | 0.01 s | under 0.01 s | 2.3× | n/a | n/a | n/a | n/a |
| analyze, whole run (60 samples, including output) | 4.44 s | 1.83 s | 2.4× | 1.27 s | 3.5× | n/a | n/a |
| call, whole run (all chromosomes, including reading and writing) | 0.94 s | 0.35 s | 2.7× | n/a | n/a | n/a | n/a |
| export, whole run (1 sample, including reading and writing) | 0.64 s | 0.27 s | 2.4× | n/a | n/a | n/a | n/a |
| rpkm read counting (194075 probes, 10 million reads) | 93.18 s | 17.57 s | 5.3× | 4.59 s | 20.3× | 4.97 s | 18.8× |
| rpkm read counting (real subset, 221357 probes, 9.58 million records) | 50.56 s | 12.34 s | 4.1× | 3.56 s | 14.2× | 3.35 s | 15.1× |

Notes:

1. Read counting is the item that changed most in this round. The legacy approach makes one region fetch per probe, which for 190000 to 220000 probes means that many random accesses. The new implementation splits the file into 48 byte ranges on BGZF block boundaries and iterates each range once, obtaining the total record count and the per-probe counts at the same time. The synthetic file has reads on more chromosomes, so every legacy fetch has to scan reads, which is why the legacy approach is slower on the synthetic file than on the real subset.
2. The legacy baseline for analyze measured 2.66 s in one round and 4.44 s in another. The LAPACK singular value decomposition called by the legacy code has enormous timing variance when the BLAS thread count equals the number of processor cores; across three rounds the same item ranged from 2.66 s to 6.07 s. The new implementation uses the eigendecomposition of the Gram matrix and by default limits the BLAS thread count to 2. It measured 1.59 s and 1.83 s (single process) and 1.24 s and 1.27 s (parallel) in the two rounds: stable.
3. The single-process numbers for RPKM file reading were 1.18 s versus 1.17 s in one round and 1.22 s versus 0.89 s in another. Both sides call the same `np.loadtxt`; the difference is measurement noise, not a difference in implementation.
4. The speed-up of call and export comes from the matrix storage format (memory-mapped arrays sliced by chromosome, instead of reading hundreds of small HDF5 tables one by one) and from the nearest-neighbour search in boundary refinement. The numbers agree with the previous report.

## 3. Same-session comparison with 0.3.0

The 0.3.0 numbers in the previous report were measured at a different time under a different machine load. For a fair comparison, `benchmarks/compare_versions.py` measured both versions in the same session on the same data (analyze 3 times keeping the fastest; read counting once each; 0.3.0 without limiting BLAS threads, 0.4.0 limited to 2, each with its own defaults):

| Item | 0.3.0 | 0.4.0 | Speed-up |
|---|---|---|---|
| analyze, whole run, 60 samples, 1 process | 2.87 s | 1.73 s | 1.7× |
| analyze, whole run, 60 samples, 6 processes | 2.72 s | 1.14 s | 2.4× |
| Probe file reading, real Agilent file (221357 rows) | 0.35 s | 0.15 s | 2.3× |
| rpkm read counting, real subset, 1 process | 19.03 s | 12.92 s | 1.5× |
| rpkm read counting, real subset, 6 processes | 9.54 s | 3.82 s | 2.5× |

Both versions give the same sum of counts (4376958) and the same total (9581055). 0.3.0's analyze also measured 3.40 s at another time on this machine; that is the variance described in note 2 of section 2. The 0.4.0 numbers were stable in every round.

After the comparison script was added to the repository it was run once more (a file copy was running in the background at the time, which affected the single-process numbers): analyze 0.3.0 3.76 s and 4.34 s, 0.4.0 1.50 s and 1.02 s; read counting with 6 processes 0.3.0 9.39 s, 0.4.0 3.74 s; sum of counts and total again identical.

## 4. analyze with 200 samples

| Item | Legacy approach | New implementation (single process) | Speed-up | New implementation (parallel) | Speed-up |
|---|---|---|---|---|---|
| RPKM file reading (200 samples) | 4.15 s | 4.00 s | 1.0× | 1.82 s | 2.3× |
| analyze, whole run (200 samples, including output) | 72.31 s | 6.15 s | 11.8× | 5.28 s | 13.7× |

The more samples, the faster the singular value decomposition's time grows, and the more it is affected by BLAS thread scheduling. Measured on the chromosome 1 matrix (19822 rows) alone, single-threaded: with 60 samples the LAPACK singular value decomposition takes 66 ms and the Gram-matrix eigendecomposition 2.9 ms; with 500 samples, 1195 ms and 118 ms. The legacy approach's 72 s at 200 samples is mainly caused by the BLAS thread count equalling the core count, so it cannot all be credited to the new implementation. The new implementation is not affected by thread scheduling in this part, which is the direct reason for limiting the BLAS thread count to 2 by default.

## 5. Peak resident memory

| Item | Legacy approach | New implementation (single process) | New implementation (parallel) | Notes |
|---|---|---|---|---|
| Probe file reading | 93 MB | 115 MB | n/a | 22 MB more: the field boundary matrix and position arrays, plus one fixed-width string intermediate. The real Agilent file (names up to 178 characters) measured separately: 101 MB line by line, 145 MB on the fast path |
| RPKM file reading (60 samples) | 118 MB | 119 MB | 123 MB | About the same |
| analyze, whole run | 241 MB | 229 MB | 237 MB | About the same; output is written to file in blocks, the whole output matrix is not held in memory |
| call, whole run | 78 MB | 162 MB | n/a | The new implementation reads the value file by memory mapping; the file pages it touches count as resident memory and can be reclaimed by the system |
| export, whole run | 49 MB | 151 MB | n/a | Same as above; exporting one sample touches the whole value file |
| rpkm read counting (synthetic) | 120 MB | 235 MB | 120 MB | Single-process mode handles one range after another, and Python's allocator does not return freed memory to the system at once, so the resident high-water mark is somewhat higher |
| rpkm read counting (real subset) | 149 MB | 200 MB | 149 MB | Same as above |

## 6. Correctness checks

| Check | Result |
|--------|------|
| Read counting, synthetic file | Legacy approach and all four variants of the new implementation: sum of counts 8026265, total 10000000 |
| Read counting, real subset | All four variants: sum of counts 4376958, total 9581055; the counts of all 221357 probes are identical, one by one, to the legacy per-probe approach, with no mismatching probe |
| Component removal | Maximum absolute difference between the Gram path and the singular-value-decomposition path in the reconstructed values is 3.2e-13; maximum relative difference in the singular values is 6.2e-14. The acceptance criterion in the tests is 1e-9 |
| Probe file parsing | The fast path is identical element by element to line-by-line parsing under six layouts; eight classes of irregular files fall back correctly; both paths agree on the bundled probe file and on the real Agilent file |
| Automated tests | On Linux 118 passed and 1 skipped as expected (the test "without pysam, give an installation hint" is skipped where pysam is installed) |

## 7. Where the time goes in read counting

Measured item by item on the real subset (9.58 million records):

| Measurement | Time |
|--------|------|
| Decompressing the whole file, nothing else | 6.0 s (421 MB decompresses to 3247 MB) |
| Iterating the whole file record by record and counting (pysam `count`) | 7.9 s, 0.82 µs per record |
| 0.4.0, single process | 12.3 s, about 1.26 µs per record |
| 0.4.0, 6 processes | 3.6 s |

```
Where the time goes in rpkm
├── [measured] the cost per read is dominated by pysam creating the read object (about 0.85 µs); the Python layer cannot reduce it
├── [measured] decompression is about 0.6 µs per read, the same order as object creation; in parallel mode it happens concurrently in each process
├── [measured] the counting loop's own logic is under 0.2 µs per read
└── [inference] only two levers remain: fewer passes (already reduced from two to one) and more parallelism
    └── at 1.26 µs per read, a sample with 100 million records needs about 126 seconds of processor time, about 8 seconds on 16 cores, plus the time to read the file
```

## 8. Limitations and caveats

1. The measurements were taken in a virtual machine while other programs were running on the host. Every timing is the fastest of 3 runs, but the legacy analyze baseline still varies a great deal (see note 2 in section 2).
2. The synthetic reads resemble real ones in composition (length, names, optional tags), but their spatial distribution is generated uniformly over the probes and does not represent the uneven coverage of real exome data. The real-subset numbers are more trustworthy, but they cover three chromosomes of one sample.
3. The real subset comes from an internal network share. Reading it from WSL over the 9p protocol yields only 0.19 to 0.3 MB per second with 64 KB reads, and 0.6 to 1 MB per second even with 1 to 32 MB buffers; a 3 GB alignment file takes nearly 3 hours. This cannot be mitigated in code (pysam does not support seeking a buffered file object to virtual offsets, and read-ahead hints have no effect), so the file must be on a local disk or on the server where it lives.
4. Parallelism was measured up to 6 processes. Behaviour on more cores is inferred from the per-read cost and was not measured.
5. Single-pass counting relies on "records do not cross BGZF block boundaries". Files written by htslib, samtools and sambamba all satisfy this; files that do not fall back automatically to the genomic-bin scheme, with the same result and the same speed as 0.3.0.

## 9. How to reproduce

```bash
pip install -e ".[dev]"
# Full benchmark, about 15 minutes (about 4 minutes of it data preparation)
python benchmarks/benchmark_synthetic.py --json results.json \
    --real-bam subset.bam --real-probes probes.txt
# analyze and RPKM reading with 200 samples
python benchmarks/benchmark_synthetic.py --samples 200 --stages analyze,rpkm_loading --json results.json
# Same-session comparison of two versions; <0.3.0 commit> is the fifth commit of this branch
git worktree add --detach /tmp/conifer_old <0.3.0 commit>
python benchmarks/compare_versions.py /tmp/conifer_old/src 0.3.0 src 0.4.0 --real-bam subset.bam --real-probes probes.txt
git worktree remove /tmp/conifer_old
```

The real subset and how it was generated are described in the README that accompanies the data files; it is not part of the repository.
