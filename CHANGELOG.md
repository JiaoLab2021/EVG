# Changelog

## v1.3.3 (Bioconda dependencies and optional tools) (2026-12-14)

### Changed

- The Bioconda package installs the required genotyping tools alongside EVG, including Varigraph.
- For short reads, EVG warns and skips Paragraph or BayesTyper when its commands are missing. Requesting either tool explicitly still requires its commands.
- Source installations retain `evg-install-tools`, which now uses only conda-forge and Bioconda.

## v1.3.2 (varigraph; merge and recall by allele sequence) (2026-11-29)

### Added

- `varigraph` genotyping (`--software varigraph`, chosen automatically for short reads).
- `graphvcf merge/recall -H`: allele matching options.
- Bash Tab completion (`completion/evg.bash`; automatic in conda).
- User documentation in `docs/` (linked from README).
- `evg-install-tools`: each genotyping tool in its own conda env (PanGenie 4.2.1 now installs); the `evg` package no longer includes them.

### Changed

- `graphvcf merge`: one `-i [NAME=]FILE ...` for all tool VCFs; genotypes written unphased and ascending (`1/0` becomes `0/1`).
- `graphvcf merge/recall`: alleles matched by sequence instead of length; recall runs chromosomes in parallel.
- Text inputs may be gzip, with CRLF line endings or empty lines.
- `graphvcf` messages kept in `convert/graphvcf.log` and `merge/<sample>.log`.
- `--threads` limit raised from 256 to 2147483647; `vg snarls` follows it (was 10).

### Fixed

- `graphvcf merge`: calls written on the wrong ALT or site; `0/1` and `1/0` counted as different genotypes; DP and NDP values swapped; DP defined twice in the header.
- `graphvcf split -m number`: SVs put in the wrong group or dropped.
- `graphvcf recall`: truth variants matched more than once, recall above 1; genotypes judged differently for truth and call.
- `graphvcf win`: wrong counts with gaps or overlaps between windows; windows past the chromosome end; average without `-g`; crash on short chromosomes.
- Hang when the system cannot start all `--threads` threads.
- A step failed when its messages contained "error" (for example in a path).

## v1.3-r1 (code structure, resume and threads) (2026-11-25)

### Added

- `--version` for `EVG`, `graphvcf` and `fastAQ`.
- `-t/--threads` for every `graphvcf` and `fastAQ` subcommand (default 4); results do not depend on the thread count.
- `fastAQ sample -o` writes the reads to a file.

### Changed

- `--restart` is replaced by `--resume`: a command is redone if its options, inputs or outputs changed.
- Clearer code layout and one log format for all three programs.
- htslib is bundled; `.gz` outputs are BGZF and the merged VCFs are indexed with tabix.
- Sample names may contain only letters, digits, `_`, `.`, `+` and `-`, and must not start with `.` or `-`.

### Fixed

- `graphvcf filter` (and `convert --maf/--geno`) dropped every SNP at its defaults.
- Samples with the same read file names overwrote each other's downsampled reads.
- A failed job or a failed part of a pipe did not stop the run.
- Crashes on empty input, on GT not being the first FORMAT field, and on haploid `GT=0` in `split -f`.
- Damaged input and write errors (such as a full disk) were ignored.
- Version checks compared strings (`vg` 1.100 counted as older than 1.63).
- Build with GCC 13.
