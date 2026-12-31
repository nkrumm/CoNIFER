# CoNIFER Python 3 port: implementation plan

> Date: 2026-12-31. Branch: `feature/python3-port`. Design basis: `conifer_python3-port_design_20261231.md`.
> Status: T0 to T11 are all complete. 74 tests pass on the Windows side and 89 on the Linux side (1 expected skip each).

Working method: for every task the tests are written first, then the implementation, and the next task starts only after the tests pass. Nothing is pushed to a remote during the work; the timing of commits is decided by the repository owner.

Differences from the original plan during execution:
- T5 read counting: the planned “four counts per probe plus an inclusion–exclusion formula” was rejected by measurement (`count()` in pysam is not a C-level loop) and replaced by streaming counting over genomic bins; the test file gained reads of length 1 and reads without an aligned sequence.
- T10 benchmark: the alignment file is generated over the 24 hg19 chromosomes at the real probe coordinates; timing is the fastest of 3 runs; memory is read as VmHWM from `/proc/self/status`; analyze, call and export are compared end to end.
- New options: `--blas-threads` (analyze) and `--total-reads` (rpkm).

## Task overview

| Task | Deliverables | Acceptance |
|------|----------|----------|
| T0 Project skeleton | `pyproject.toml`, `.gitignore`, `.gitattributes`, `archive/legacy_python2/` | md5 of the archived files matches the Git objects; line endings in the working tree are LF |
| T1 Probe module | `src/conifer/probes.py`, `tests/test_probes.py` | Both header spellings load; the 194075-probe file loads correctly |
| T2 Storage module | `src/conifer/store.py`, `tests/test_store.py` | Reading back what was written is identical element by element; memory mapping works |
| T3 Analysis module | `src/conifer/analysis.py`, `tests/reference.py`, `tests/test_analysis.py` | Maximum absolute difference from the reference at most 1e-10 |
| T4 Calling and export | `src/conifer/calling.py`, `src/conifer/exporting.py`, `tests/test_calling.py` | Call list identical to the reference; export text byte-identical |
| T5 Read counting | `src/conifer/rpkm.py`, `tests/test_rpkm.py` | Matches the original per-probe loop on the synthetic alignment file (Linux only) |
| T6 Migration module | `src/conifer/legacy_hdf5.py`, `tests/test_legacy_hdf5.py` | A sample in the old format migrates to the same result as a direct analysis |
| T7 Plotting module | `src/conifer/plotting.py`, `tests/test_plotting.py` | Each of the two subcommands produces one image file |
| T8 Command line | `src/conifer/cli.py`, `src/conifer/__main__.py`, `tests/test_cli.py` | The end-to-end pipeline runs; exit code 1 on failure |
| T9 Linux acceptance | Test log | All tests pass on WSL Ubuntu 24.04 |
| T10 Benchmark report | `benchmarks/benchmark_synthetic.py`, `docs/benchmark/` | Running time and peak memory of the original approach compared with the new implementation |
| T11 Documentation | `README.md` | Directory layout, installation, usage and migration notes complete |

## Task details

### T1 Probe module

- Files: `src/conifer/probes.py`, `tests/test_probes.py`
- Test cases:
  1. A file without header loads with probe IDs starting at 1, and sex chromosomes become 23 and 24;
  2. A file with the header `chromosome start stop name` loads to the same result as the previous case;
  3. `start` not less than `stop`, an unparseable chromosome name and an empty file each give a clear error;
  4. The bundled `probe_files/probes.nimblegen.txt` loads 194075 probes, 19822 of them on chromosome 1.
- Run: `.venv/Scripts/python.exe -m pytest tests/test_probes.py -q`

### T2 Storage module

- Files: `src/conifer/store.py`, `tests/test_store.py`
- Test cases: a double-precision and a single-precision matrix are written and read back with `np.array_equal` true; `values` is opened by memory mapping; the format version is written to `meta.json`.
- Run: `.venv/Scripts/python.exe -m pytest tests/test_store.py -q`

### T3 Analysis module

- Files: `src/conifer/analysis.py`, `tests/reference.py`, `tests/conftest.py`, `tests/test_analysis.py`
- Reference `tests/reference.py`: a line-by-line transcription of the original algorithm, using `np.apply_along_axis` and reconstruction with the full diagonal matrix, with no optimization at all.
- Synthetic cohort: the generator in `tests/conftest.py`, fixed random seed, 12 samples, 2 autosomes plus 1 sex chromosome, about 1500 probes, with copy number variants of amplitude 0.5 and 1.5 injected into known probe intervals of known samples.
- Test cases:
  1. Maximum absolute difference between the z-score matrix and the reference at most 1e-10;
  2. Singular values match the reference;
  3. An error when there are no more samples than components to remove;
  4. A sample whose read-count file has the wrong number of lines is dropped, and the other samples keep their sample names aligned with their data columns (defect D3);
  5. A clear error when a standard deviation is 0.
- Run: `.venv/Scripts/python.exe -m pytest tests/test_analysis.py -q`

### T4 Calling and export

- Files: `src/conifer/calling.py`, `src/conifer/exporting.py`, `tests/test_calling.py`
- Test cases:
  1. The call list on the synthetic cohort is identical to the reference;
  2. Every injected copy number variant is recalled;
  3. Samples without injected variants have no calls at threshold 1.5;
  4. The export text is byte-identical to the output of `np.savetxt`.
- Run: `.venv/Scripts/python.exe -m pytest tests/test_calling.py -q`

### T5 Read counting

- Files: `src/conifer/rpkm.py`, `tests/test_rpkm.py`
- Synthetic alignment file: 14 records, including reads starting one and two positions before a probe start, a read starting exactly at a probe stop, reads flagged as duplicate, secondary, supplementary and QC-failed, and unmapped reads with and without a position.
- Test cases:
  1. The inclusion–exclusion formula and the original loop agree probe by probe on 8 boundary intervals;
  2. The total read count equals the number of all records in the file;
  3. The output text has the same format as the original `np.savetxt`;
  4. All three spellings of chromosome names are resolved.
- Linux only: `python -m pytest tests/test_rpkm.py -q`

### T6 Migration module

- Files: `src/conifer/legacy_hdf5.py`, `tests/test_legacy_hdf5.py`
- Test cases: a sample file is written with h5py in the structure of the legacy PyTables output (`/probes/probes_chrN`, `/chrN/sample_<sample>`, `/samples/samples`); after migration the values match the original file.
- Run: `.venv/Scripts/python.exe -m pytest tests/test_legacy_hdf5.py -q`

### T7 Plotting module

- Files: `src/conifer/plotting.py`, `tests/test_plotting.py`
- Test cases: `plot` and `plotcalls` each produce a PNG file larger than 0 bytes; without matplotlib an installation hint is given.
- Run: `.venv/Scripts/python.exe -m pytest tests/test_plotting.py -q`

### T8 Command line

- Files: `src/conifer/cli.py`, `src/conifer/__main__.py`, `tests/test_cli.py`
- Test cases:
  1. `analyze`, `call`, `export`, `convert` and `plot` run end to end;
  2. Exit code 2 on a usage error, exit code 1 on a runtime error;
  3. `--version` prints the version;
  4. Subcommands and option names are the same as in the original.
- Run: `.venv/Scripts/python.exe -m pytest tests/test_cli.py -q`

### T9 Linux acceptance

- Steps: restore WSL (run `wsl --shutdown` if necessary); install the package in editable mode; run `python -m pytest -q`.
- Acceptance: all tests pass, with no skipped read-counting tests.

### T10 Benchmark report

- The script generates synthetic data and times: read counting (3 million reads, 3000 probes), analysis (60 samples by 194075 probes), calling and export.
- Peak memory is measured as the maximum resident set size from `resource.getrusage`.
- Report file: `docs/benchmark/conifer_python3-port_benchmark_20261231.md`.

### T11 Documentation

- `README.md`: project description, installation, usage of the six subcommands and the migration command, storage format, migration guide, directory layout, development and testing.
