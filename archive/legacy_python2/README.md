# Archive of the legacy Python 2 code

This directory holds the original code of CoNIFER 0.2.2 (upstream nkrumm/CoNIFER, commit 91ff4f7, 2014-01-29) for reference only. It is no longer maintained and cannot run under Python 3.

The current code is in `src/conifer/` (the Python 3 port, from version 0.3.0 on).

## Contents

| File | Original location | Description |
|------|-------------------|-------------|
| `conifer.py` | Repository root | Original command-line entry point (Python 2) |
| `conifer_functions.py` | Repository root | Original function library (Python 2) |
| `scripts/02_create_conifer_file.py` | `scripts/` | The author's internal pipeline: builds the analysis file from a sample list |
| `scripts/calc_rpkm.py` | `scripts/` | The author's internal pipeline: computes RPKM from frFAST alignments |
| `scripts/do_conifer.sh` | `scripts/` | Batch script of the author's internal pipeline; the `03_merge_conifer_files.py` it refers to was never provided upstream |

## Known defects (fixed in the current code)

| ID | Location | Symptom |
|------|----------|---------|
| D1 | `conifer.py`, line 142 | The chromosome slice is not decremented by one; line 157 raises IndexError |
| D2 | `conifer_functions.py`, line 112 | Reading text RPKM files refers to the undefined variable `samples[s]` |
| D3 | `conifer.py`, lines 107 to 117 | After a sample fails to load, sample names and data columns get misaligned |
| D4 | `conifer.py`, line 224 | `--write_sd` refers to the undefined variable `out.h5file_out` |
| D5 | `conifer_functions.py`, lines 88 to 91 | Raises KeyError when the probe file header says `chromosome` |
| D9 | `conifer.py`, line 679 | The default of `plotcalls --window` is a string; adding it to an integer raises TypeError |
| D10 | `conifer.py`, lines 368 and 376 | When boundary refinement finds no probe returning inside the band in the stop direction, it uses the number of samples minus one as a probe index and produces a meaningless stop coordinate |

## Integrity check

`MANIFEST.md5` records the MD5 of each file with LF line endings, which matches the Git object contents. They were compared before and after the move and found identical.
