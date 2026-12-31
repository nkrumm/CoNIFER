# CoNIFER Python 3 port: design document

> Date: 2026-12-31. Branch: `feature/python3-port`. Status: confirmed, in progress.

## 1. Background

CoNIFER (Copy Number Inference From Exome Reads) detects copy number variants from read-depth data of whole-exome sequencing; the method is described in Krumm et al., Genome Research, 2012. The upstream code is Python 2, was last substantially maintained in January 2014 and does not run in a modern environment.

This document records the design decisions behind the port to Python 3 and their rationale. The implementation steps are in `conifer_python3-port_plan_20261231.md` in the same directory.

## 2. Goals

1. Reproduce the original scientific semantics completely on Python 3: the four analysis subcommands `rpkm`, `analyze`, `call` and `export`, and the two plotting subcommands `plot` and `plotcalls`.
2. Fix the defects that cause crashes or misaligned data.
3. Shorten the running time of the slow steps, reduce memory use, and report measured numbers with a benchmark.
4. Provide an installable package, automated tests, a migration command and documentation.

## 3. Confirmed decisions

| Decision point | Conclusion |
|--------|------|
| Implementation language | Python 3 only; no binaries produced |
| Scope of optimization | Performance and engineering improvements only; scientific semantics unchanged |
| Target platform | Linux (Windows only as the development machine) |
| Output format | New matrix store format; a `convert` command migrates legacy HDF5 (Hierarchical Data Format version 5) files; the plotting subcommands are kept |
| Legacy code | Moved unchanged into `archive/legacy_python2/`, not ported |
| License | GNU General Public License version 3, as before |

## 4. Defects in the original

Every entry was confirmed by evidence; the evidence column says how.

| ID | Location (original) | Symptom | Evidence | Handling |
|------|--------------|------|------|------|
| D1 | `conifer.py`, line 142 | The start of the chromosome slice is not decremented by one, so one probe is skipped; the boolean mask at line 157 then has the wrong length | IndexError observed; the author's other script `02_create_conifer_file.py` uses the decremented form at its line 175 | Take all probes of the chromosome |
| D2 | `conifer_functions.py`, line 112 | Reading text RPKM files refers to the undefined variable `samples[s]` | Code reading; also present in the latest upstream commit | Use the file name that was passed in |
| D3 | `conifer.py`, lines 107 to 117 | After one sample fails to load, the data of every later sample shifts one column earlier, misaligning sample names and data, and the last sample is cut off | Code trace; masked in the original because D2 crashes first | Collect the samples that loaded, then fill in order |
| D4 | `conifer.py`, line 224 | `--write_sd` refers to the undefined variable `out.h5file_out` | Code reading | Fix the variable name and compute over all chromosomes, as the indentation implies |
| D5 | `conifer_functions.py`, lines 88 to 91 | Raises KeyError when the probe file header says `chromosome`, so the bundled `probes.nimblegen.txt` cannot be used | Observed | Accept both header spellings |
| D6 | Whole file | Every error ends with exit code 0, so calling scripts cannot detect failure | Code reading | Exit code 1 on failure |
| D7 | `conifer.py`, line 86 | Two numeric arguments are swapped in an error message | Code reading | Fixed |
| D8 | Whole file | Python 2 syntax, removed `np.float` and `np.bool`, old PyTables interfaces, old pysam interfaces, removed `locale.format` | Code reading | All ported |
| D9 | `conifer.py`, line 679 | The default of `plotcalls --window` is the string `"50"`; adding it to an integer raises TypeError | Code reading | Default changed to an integer |
| D10 | `conifer.py`, lines 368 and 376 | When boundary refinement finds no probe returning inside the band in the stop direction, it uses the number of samples minus one as a probe index and produces a meaningless stop coordinate | Code reading; the 0.3.0 port wrote an out-of-range index here, which crashes at threshold 0.8 on data with 194075 probes and 60 samples | Take the last probe, symmetric with “take the first probe if none is found” in the start direction |

## 5. Semantic contract

The following items are the acceptance criteria. “Kept” means identical to the original item by item; “fixed” refers to the corresponding defect in the table above.

### 5.1 rpkm (alignment file to RPKM text file)

- Kept: the read count of a probe is the number of alignment records whose 0-based read start p is not less than the probe start minus one and that overlap the interval [start, stop). For reads at least 2 bases long this is equivalent to the original's `fetch(contig, start, stop)` followed by the test `pos + 1 >= start`, that is, “the 1-based read start lies in the closed probe interval [start, stop]”. A read without an aligned sequence (for example an unmapped read that still carries a position) is treated as length 1 in a region query; this is the htslib convention and the new implementation handles it by exactly the same rule. No flag is filtered out: duplicate, secondary, supplementary, QC-failed and mate reads are all counted.
- Kept: the total read count is the number of all alignment records in the file. The basis is that `g_flag_off` is initialized to 0 and never assigned elsewhere in the samtools 0.1.18 and 0.1.19 sources (pysam of the original's era bundled these two versions). From samtools 1.0 on, secondary and supplementary alignments are excluded by default; the new implementation is fixed to the original's definition and does not change with the samtools version. `--total-reads index` instead reads the count recorded in the index, provided the index is in sync with the alignment file.
- Kept: RPKM equals 10 to the 9th power times the read count, divided by the probe length (stop minus start), divided by the total read count.
- Kept: chromosome names are resolved in the order number (`1`, `23`), with `chr` prefix (`chr1`, `chrX`), then sex chromosome name without prefix (`X`, `Y`).
- Kept: the output has three tab-separated columns: probe ID (from 1), read count, RPKM (`%f` format, 6 decimals).
- Fixed: exit code 1 on error; probe files support both header spellings.

### 5.2 analyze (RPKM text files to the matrix store)

- Kept: the sample name is the file name without its last extension; duplicate sample names are an error; fewer than 8 samples in the directory gives a warning; no more samples than the number of components to remove is an error.
- Kept: a sample whose read-count file has a different number of lines than the probe count is dropped with a warning (no misalignment after the D3 fix).
- Kept: the median and the population standard deviation (0 degrees of freedom) of each probe are computed along the sample axis; the mask keeps probes whose median is not less than `min_rpkm`.
- Kept: the z-score is the value minus the median, divided by the standard deviation.
- Kept: principal component removal on the matrix, reconstructing after zeroing the first `svd` components. 0.3.0 used a singular value decomposition; from 0.4.0 on, the eigendecomposition of the Gram matrix gives a mathematically equivalent result, with numerical differences at the 1e-12 level (see `conifer_performance_optimization_20261231.md`).
- Kept: an error if a chromosome retains no more probes than the number of samples.
- Fixed: all probes of the chromosome are taken (D1); the original crashes in the decomposition on probes with standard deviation 0, the new implementation gives a clear error and stops instead of silently changing the result.
- Improvement: probes of one chromosome no longer have to be contiguous in the file; chromosomes are processed in ascending order.

### 5.3 call, export, plot, plotcalls

- Kept: smoothing is a 15-point Blackman window convolution with zero padding at the edges, as in the original.
- Kept: thresholding yields candidate duplications and deletions; boundary refinement takes the last probe outside the candidate segment that lies inside the band of mean plus or minus 3 standard deviations; segments whose start is not greater than the previous segment's stop are merged.
- Fixed: when no such probe is found in the stop direction, the last probe is taken (D10).
- Kept: output columns and number formats are as in the original.
- Kept: the content of the plots (thin lines for all samples, highlighted samples, gene names, genomic coordinate ticks, y-axis range from −3 to 3) is as in the original; colours, fonts and other appearance may differ.

### 5.4 Non-semantic differences from the original

- Analysis results are written to a matrix store directory instead of an HDF5 file.
- Log messages are written in Chinese to standard error; the original wrote English to standard output.

## 6. Architecture

| Module | Responsibility | Dependencies |
|------|------|------|
| `cli.py` | Command-line parsing and subcommand dispatch | Standard library |
| `probes.py` | Reading and validating probe files, chromosome name resolution | numpy |
| `rpkm.py` | Read counting in alignment files, RPKM computation | numpy, pysam (lazy import) |
| `analysis.py` | Reading RPKM files, per-chromosome normalization and component removal | numpy |
| `store.py` | Reading and writing the matrix store format | numpy |
| `calling.py` | Smoothing, threshold calling, boundary refinement, segment merging | numpy |
| `exporting.py` | BED text export | numpy |
| `plotting.py` | `plot` and `plotcalls` | matplotlib (lazy import) |
| `legacy_hdf5.py` | Reading legacy HDF5 files | h5py (lazy import) |

pysam does not ship Windows wheels, so it is imported lazily and only in `rpkm.py`; the other modules can run and be tested without pysam.

## 7. Matrix store format (version 1)

The analysis output is a directory, preferably named with a `.conifer` suffix.

| File | Content |
|------|------|
| `meta.json` | Format version, software version, creation time, parameters, sample list, chromosome list, row range of each chromosome in the matrix, singular values |
| `values.npy` | Value matrix, rows are the retained probes, columns are samples, ordered by chromosome then by probe file order; double precision by default, single precision optional |
| `probes.npy` | Structured array with the fields `probeID`, `start`, `stop`, `name`, row for row with `values.npy` |

The format version is written in `meta.json`; it is bumped on breaking changes, and old files are upgraded by the migration command.

## 8. Performance design

| Step | Original approach | New approach |
|------|----------|--------|
| rpkm read counting | One region fetch per probe (one index seek about 70 µs, about 14 s for 190000 probes), reads checked one by one in a Python loop; a separate subprocess counts the total reads; single-threaded throughout | Each chromosome is cut into genomic bins; each bin iterates its reads once, reads are assigned to their bin by start and never overlap; bins and the total count are placed in a process pool together |
| analyze reading | `np.loadtxt` file by file | Parallel parsing in a process pool; each result is written to the matrix as soon as it arrives instead of accumulating in memory |
| analyze memory | The whole matrix resident, with several copies; several hundred tables built again on output | The input matrix is held in memory up to 512 MB, beyond that in a memory-mapped temporary file; output is written in blocks straight to the file stream without holding the whole output matrix in memory |
| analyze z-scores | `np.apply_along_axis` calling a Python function column by column | One broadcast operation |
| analyze reconstruction | Builds the full diagonal matrix, then two matrix products | Multiplies only the retained components |
| analyze storage | One small table per chromosome per sample, several hundred tables | Two array files, zero-copy reading by memory mapping |
| call reading | Reads table by table, sample by sample | Memory-mapped slices copied into memory |
| call smoothing | Row-by-row convolution then `vstack`, copying on the order of the square of the number of rows | Preallocated output written row by row |
| export | `np.savetxt` | Bulk formatting, written in one go |

The read-counting approach was changed after one design was rejected by measurement. The first design, “four `count()` calls per probe plus an inclusion–exclusion formula”, assumed that `count()` is a C-level loop. Measured with pysam 0.24.1, `count()` is no faster than a Python loop (about 0.4 µs per read), and the four index seeks per probe would make the total exceed the legacy version over 190000 probes; streaming counting was used instead. Streaming counting matched the original per-probe approach on the synthetic alignment file, including reads of length 1 and reads without an aligned sequence.

Measured results are in `docs/benchmark/conifer_python3-port_benchmark_20261231.md`: about 3× for call and export, 3.4× for parallel rpkm (6.2× with the total taken from the index) and about 1.5× for analyze. analyze spends most of its time in the singular value decomposition, whose running time depends strongly on the linear algebra library's thread count, which is why the `--blas-threads` option was added.

> Revision of 2026-12-31: the read-counting approach in the table above and this measured conclusion have been superseded by 0.4.0. That benchmark used synthetic reads with too high a compression ratio, underestimated the cost of decompression and read-object creation and therefore overestimated the gain of streaming counting over the legacy version. 0.4.0 splits the file on BGZF block boundaries and counts in one parallel pass, removes principal components with the eigendecomposition of the Gram matrix, and defaults `--blas-threads` to 2. The analysis, evidence and new measurements are in `conifer_performance_optimization_20261231.md` and `docs/benchmark/conifer_performance_benchmark_20261231.md`.

## 9. Testing and acceptance

- `tests/reference.py` is a line-by-line transcription of the original algorithm (with D1 to D4 fixed), used as the reference and never optimized.
- The synthetic cohort comes from a generator with a fixed random seed, with copy number variants of known location and amplitude injected.
- Acceptance criteria:
  1. Maximum absolute difference from the reference is at most 1e-10;
  2. The call list is identical to the reference;
  3. The exported text is byte-identical to the reference;
  4. Every injected copy number variant is recalled;
  5. The bundled probe file with 194075 probes loads correctly.
- The read-counting tests need pysam and run only on Linux.

## 10. Risks

| Risk | Description | Mitigation |
|------|------|------|
| Floating-point residue | The reconstruction is written differently from the original; differences are at the 1e-13 level | Acceptance tolerance 1e-10; the call list must be identical |
| Process pool overhead | With very few samples, starting the pool takes longer than the computation | Sequential execution automatically below 4 files |
| Memory for large cohorts | The decomposition itself needs several matrices of probes times samples, still on the order of GB for thousands of samples | Inherent to the algorithm; documented |
| Thread scheduling in the decomposition | The linear algebra library's thread count makes the decomposition's running time vary several-fold in environments with scarce resources such as virtual machines | The `--blas-threads` option is provided; the default and the measured recommendation are documented |
| Development machine | The system drive ran out of space, which made the WSL virtual disk read-only; pysam has no Windows wheels | Development on a working copy on another drive and on the Windows side; Linux acceptance run in WSL once it was restored |

## 11. Facts about the development environment (measured 2026-12-31)

- WSL Ubuntu 24.04: Python 3.12.3; gcc, g++, cmake and make installed; no password-less sudo, no pip, no uv; `python3 -m venv` needs `--without-pip`, after which pip is bootstrapped from a PyPI mirror. After the VM idles out, starting it again fails with `Wsl/Service/CreateInstance/E_FAIL`; `wsl --shutdown` has to be run first.
- Windows: Python 3.12 (an Astral-managed interpreter can create virtual environments); pysam has no Windows wheels on the mirror or on PyPI.
- pysam 0.24.1: the named filter arguments of `count()` (`all`, `nofilter`) give wrong results and must not be used; `count()` is no faster than a Python loop and is not a C-level loop; `pysam.samtools.view` ignores keyword arguments; the “in total” line of `samtools flagstat` is not the number of all records.
- htslib: a read without an aligned sequence is treated as length 1 in a region query; pysam's `reference_end` returns None for such reads.
- In a subprocess started by fork then exec on Linux, `getrusage`'s maximum resident memory inherits the parent's memory at fork time, so the benchmark script reads VmHWM from `/proc/self/status` instead.
