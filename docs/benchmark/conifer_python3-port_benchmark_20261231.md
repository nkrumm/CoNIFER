# CoNIFER Python 3 port: benchmark report

> Date: 2026-12-31. Branch: `feature/python3-port`. Raw data: `conifer_python3-port_benchmark_20261231.json` in the same directory.

> Note added on 2026-12-31: this report records the state when the 0.3.0 port was completed. The synthetic alignment file used there had reads whose sequences were all A, quality values all I and read names one character long, so its compression ratio was far higher than that of real data. It therefore underestimated the cost of decompression and read-object creation and overestimated the gain of streaming counting over the legacy version; the legacy baseline of “10 million reads in 12.77 seconds” was likewise too optimistic, and with reads that resemble real data the legacy per-probe approach needs about 50 seconds even with only 1 million reads. The benchmark of the current implementation is in `conifer_performance_benchmark_20261231.md`.

## 1. Measurement environment

| Item | Content |
|------|------|
| Operating system | WSL2 (Windows Subsystem for Linux) Ubuntu 24.04, virtual machine with 6 processor cores and 7.6 GB of memory |
| Software versions | Python 3.12.3, numpy 2.6.0, pysam 0.24.1, h5py 3.16.0 |
| Script | `benchmarks/benchmark_synthetic.py` |
| Data | Synthetic RPKM files for 60 samples by 194075 probes; a synthetic alignment file with 10 million reads (24 hg19 chromosomes, reads generated at the real probe coordinates, 80% of them inside probes) |
| Timing method | Each item runs in its own subprocess, 3 times, keeping the fastest |
| Memory | Peak resident memory of the subprocess (VmHWM in `/proc/self/status`) |

The “legacy approach” is taken from `tests/reference.py` (a line-by-line transcription of the original algorithm). analyze, call and export are compared end to end, with both sides reading their input and writing their output. The HDF5 files of the legacy baseline are read and written with h5py; the PyTables used by the original adds another layer on top, so the baseline for these three items is optimistic for the legacy code.

## 2. Results

### 2.1 Running time per item (default BLAS thread count, 6 worker processes)

| Item | Legacy approach | New implementation (single process) | Speed-up | New implementation (parallel) | Speed-up | New implementation (parallel, total from index) | Speed-up |
|---|---|---|---|---|---|---|---|
| Probe file reading | 0.55 s | 0.54 s | 1.0× | n/a | n/a | n/a | n/a |
| RPKM file reading (60 samples) | 0.90 s | 0.90 s | 1.0× | 0.48 s | 1.9× | n/a | n/a |
| z-score computation (chromosome 1) | 0.01 s | under 0.01 s | 1.8× | n/a | n/a | n/a | n/a |
| analyze, whole run (60 samples, including output) | 6.07 s | 5.26 s | 1.2× | 3.40 s | 1.8× | n/a | n/a |
| call, whole run (including reading and writing) | 0.88 s | 0.28 s | 3.2× | n/a | n/a | n/a | n/a |
| export, whole run (1 sample, including reading and writing) | 0.64 s | 0.21 s | 3.0× | n/a | n/a | n/a | n/a |
| rpkm read counting (194075 probes, 10 million reads) | 12.77 s | 9.11 s | 1.4× | 3.72 s | 3.4× | 2.05 s | 6.2× |

### 2.2 Peak resident memory

| Item | Legacy approach | New implementation (parallel) | Notes |
|---|---|---|---|
| Probe file reading | 92 MB | 63 MB | The new version uses arrays instead of one dictionary per probe |
| RPKM file reading | 118 MB | 123 MB | About the same |
| analyze, whole run | 247 MB | 253 MB | About the same; the new version writes its output in blocks straight to file and does not hold the whole output matrix in memory |
| call, whole run | 81 MB | 162 MB | The new version reads by memory mapping; the file pages it touches count as resident memory and can be reclaimed by the system |
| export, whole run | 49 MB | 149 MB | Same as above; exporting one sample touches the whole value file |
| rpkm read counting | 78 MB | 103 MB | Memory of the worker processes is not counted in the parent |

### 2.3 Effect of the BLAS thread count on analyze

analyze spends most of its time in the singular value decomposition. In the virtual machine, the thread scheduling of the linear algebra library makes the running time vary several-fold. With the thread count fixed, repeated measurements gave:

| BLAS threads | Legacy approach | New implementation (single process) | Speed-up | New implementation (parallel) | Speed-up |
|---|---|---|---|---|---|
| 1 | 2.88 s | 2.64 s | 1.1× | 2.41 s | 1.2× |
| 2 | 2.66 s | 2.50 s | 1.1× | 1.79 s | 1.5× |

With the default thread count (6), the same item measured 15.10 s in one round and 6.07 s in another. The singular value decomposition of the chromosome 1 matrix (19822 rows) alone, 3 times keeping the fastest:

| Columns (samples) | 1 thread | 2 threads | 6 threads |
|---|---|---|---|
| 60 | 0.065 s | 0.046 s | 0.038 s |
| 200 | 0.409 s | 0.249 s | 0.510 s |
| 500 | 1.136 s | 0.944 s | 6.437 s |

Conclusion: on this machine 2 threads is the most stable, and 6 threads is the slowest with many samples. The best thread count varies by machine, so it was made a command-line option, `--blas-threads`, which by default leaves the library's setting alone.

## 3. Conclusions

1. rpkm read counting: 3.4× in parallel, 6.2× with the total taken from the index. The gain comes from two things: removing the legacy version's one index seek per probe (about 14 s for 190000 probes) and parallelizing over genomic bins. The per-read processing cost is about the same as the legacy version's, which is set by the speed of pysam's record-by-record iteration.
2. call and export: about 3×. The legacy version reads hundreds of small HDF5 tables one by one; the new version slices memory-mapped arrays by chromosome.
3. analyze: 1.1 to 1.9×. The singular value decomposition itself is the largest part, both versions call the same function, and the difference lies only in file reading and the z-score computation. In an environment with scarce resources such as a virtual machine, setting `--blas-threads` to 2 makes the whole step 2 to 5 times faster, which matters more than the gain from the port itself.
4. Memory: analyze about the same, probe reading down by a third. The higher resident memory of call and export comes from memory-mapped file pages that can be reclaimed; it is not real heap usage.
5. Overall: the speed-up of the pure Python implementation comes from parallelism and the removal of redundant work; it is in the range of 1.5 to 6 times, not an order of magnitude. Another order of magnitude in read counting would require rewriting the read iteration in a compiled language.

## 4. Limitations of the measurements

- The host was in use during the measurements and timings fluctuated, so each was repeated 3 times keeping the fastest.
- In the synthetic alignment file the reads are distributed uniformly over the probes, whereas coverage in real data is uneven, so load balancing across bins will differ.
- The sample count was 60. With hundreds of samples or more, the share of the singular value decomposition rises and the gain from parallel file reading changes as well; this report does not cover that.
