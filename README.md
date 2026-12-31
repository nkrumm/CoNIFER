# CoNIFER (Python 3 port)

CoNIFER (Copy Number Inference From Exome Reads) detects copy number variants from read-depth data of whole-exome sequencing. The method is described in Krumm et al., Genome Research, 2012, doi:10.1101/gr.138115.112.

This repository is a Python 3 port of the upstream nkrumm/CoNIFER 0.2.2 (Python 2, unmaintained since 2014), version 0.3.0. The scientific semantics are those of the original; defects that kept the original from running are fixed, and performance has been improved.

## Differences from the legacy version

| Aspect | Legacy 0.2.2 | This version 0.3.0 |
|------|------------|------------|
| Runtime | Python 2 with deprecated interfaces; does not run in a modern environment | Python 3.10 or later |
| Probe file header | Raises an error when a column is named `chromosome`, so the bundled `probes.nimblegen.txt` cannot be used | Both `chr` and `chromosome`, both `stop` and `end` are accepted |
| analyze | Crashes when reading text RPKM files (refers to an undefined variable) | Fixed; matches the reference implementation value for value |
| plotcalls | The default of `--window` is a string; adding it to an integer raises an error | Changed to an integer |
| Exit code on error | Always 0 | 1 on failure, 2 on a usage error |
| Output format | HDF5 file with one table per chromosome per sample | Matrix store directory (see below) |
| Read counting | One region fetch per probe, single-threaded | Streaming counts over genomic bins, multi-process |
| Performance | See `docs/benchmark/` | About 3× for call and export, 3.4× for parallel rpkm, about 1.5× for analyze |

The complete list of defects with the evidence for each is in `docs/plans/conifer_python3-port_design_20261231.md`.

## Installation

Requires Linux and Python 3.10 or later.

```bash
pip install .                 # Base install: rpkm, analyze, call, export
pip install ".[convert]"      # Also installs h5py, used by convert to read legacy HDF5 files
pip install ".[plot]"         # Also installs matplotlib, used by plot and plotcalls
pip install ".[all]"          # Everything
```

The base dependencies are numpy, pysam and threadpoolctl. pysam does not ship Windows wheels, so on Windows only the `[convert]` and `[plot]` features work.

## Usage

Subcommands and option names are the same as in the legacy version. New: the `convert` subcommand and the three options `--workers`, `--blas-threads` and `--total-reads`.

```bash
# 1. Compute RPKM (reads per kilobase of probe per million reads) from an alignment file
conifer rpkm --probes probe_files/probes.nimblegen.txt --input sample.bam --output sample.txt

# 2. Read the RPKM files in a directory, normalize and run the singular value decomposition,
#    and write the values with the main components removed
conifer analyze --probes probe_files/probes.nimblegen.txt --rpkm_dir rpkm_dir/ \
    --svd 12 --output analysis.conifer --write_svals S.txt --write_sd SD.txt

# 3. Call copy number variants by thresholding
conifer call -i analysis.conifer --output calls.txt --threshold 1.5

# 4. Export as BED text (one file per sample)
conifer export -i analysis.conifer -o export_dir/

# 5. Plot (requires matplotlib)
conifer plot -i analysis.conifer --region chr1:1000000-2000000 --output region.png --sample r:sample1 sample2
conifer plotcalls -i analysis.conifer --calls calls.txt --outputdir plots/

# 6. Migrate an HDF5 file written by the legacy analyze to the new format (requires h5py)
conifer convert -i analysis.hdf5 -o analysis.conifer
```

`python -m conifer` can be used instead of the `conifer` command.

### Options

| Subcommand | Option | Description |
|--------|------|------|
| analyze | `--svd` | Number of singular components to remove; default 12, must be less than the number of samples |
| analyze | `--min_rpkm` | Lower bound on a probe's cohort median RPKM; default 1.0; probes below it are masked |
| analyze | `--dtype` | `float64` (default) or `float32`; single precision takes half the space |
| analyze | `--workers` | Number of processes reading RPKM files; 0 means all processor cores |
| analyze | `--blas-threads` | Number of threads used by the linear algebra library during the singular value decomposition; 0 leaves the library's setting alone |
| rpkm | `--workers` | Number of counting processes |
| rpkm | `--total-reads` | `scan` (default) scans the whole file to count all reads; `index` reads the count recorded in the index |
| call | `--threshold` | Positive and negative calling threshold; default 1.5 |
| plotcalls | `--window` | Number of extra probes drawn on each side of a call; default 50 |

### Performance tips

- `--total-reads index` saves one full scan (about 30 seconds for 100 million reads), provided the index is in sync with the alignment file. The default `scan` matches the legacy definition exactly.
- In environments where processor time is scarce, such as virtual machines, the singular value decomposition can be slower with the library's default thread count. Measured in the WSL environment used for this project, `--blas-threads 2` makes the whole analyze step 2 to 5 times faster. See `docs/benchmark/`.

## Matrix store format (version 1)

The output of `analyze` is a directory, preferably named with a `.conifer` suffix, containing three files:

| File | Content |
|------|------|
| `meta.json` | Format version, software version, parameters, sample list, chromosome list, row range of each chromosome in the matrix, singular values |
| `values.npy` | Value matrix, rows are the retained probes, columns are samples; ordered by chromosome then by probe file order |
| `probes.npy` | Structured array with the fields `probeID`, `start`, `stop`, `name`, row for row with `values.npy` |

Both array files are standard numpy format and can be read with `numpy.load`; large matrices can be memory-mapped:

```python
import numpy as np
values = np.load("analysis.conifer/values.npy", mmap_mode="r")
```

## Migrating from the legacy version

| Legacy practice | This version |
|----------|----------|
| `analyze` writes `analysis.hdf5` | Writes the `analysis.conifer` directory; old files are migrated with `convert` |
| `plot` and `plotcalls` read HDF5 files | Read the `.conifer` directory |
| Your own scripts read HDF5 tables with PyTables | Read the array files with `numpy.load`; row ranges are in `meta.json` |
| `analyze` can read HDF5-format RPKM files produced by the frFAST pipeline | No longer supported; provide text RPKM files |

Sample naming follows the legacy rule: the sample name is the file name without its last extension; `<sample>.txt` is recommended.

## Directory layout

| Directory or file | Status | Description |
|------------|------|------|
| `src/conifer/` | Current | Source code, 10 modules: command line, logging, probes, read counting, analysis, storage, calling, export, migration, plotting |
| `tests/` | Current | Automated tests; `reference.py` is a line-by-line transcription of the original algorithm used as the reference; `synthetic.py` generates the synthetic cohort |
| `benchmarks/` | Current | Benchmark scripts |
| `docs/plans/` | Current | Design document and implementation plan |
| `docs/benchmark/` | Current | Benchmark report and raw data |
| `probe_files/` | Current | NimbleGen exome probe file, hg19 coordinates, 194075 probes; the two header variants have identical content |
| `archive/legacy_python2/` | Archived | Original upstream 0.2.2 code, for reference only, with a README and an MD5 manifest |
| `LICENSE` | Current | GNU General Public License version 3 |

## Development and testing

```bash
pip install -e ".[dev]"
python -m pytest                 # All tests; read-counting tests are skipped automatically without pysam
python benchmarks/benchmark_synthetic.py --quick   # Quick self-check of the benchmark script
python benchmarks/benchmark_synthetic.py --json results.json   # Full benchmark
```

The tests generate a synthetic cohort with a fixed random seed, inject copy number variants of known location and amplitude, and require the implementation to match the reference within an absolute difference of 1e-10, an identical call list and byte-identical export text.

## License

GNU General Public License version 3 or later, the same as upstream.
