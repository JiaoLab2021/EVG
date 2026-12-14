# FAQ

## Error messages

EVG prints errors as `[E::...]` lines in the log.

| Message | What to do |
|---|---|
| `<command> (<tool>): command not found in PATH.` | activate the EVG environment and check that the selected tool is on `PATH`. For Paragraph or BayesTyper, see [Optional genotyping tools](installation.md#optional-genotyping-tools) |
| `tabix: command not found in PATH.` (or `bwa`, `samtools`) | activate the EVG environment, or install the missing tool |
| `<dir>/graphvcf: not found next to EVG.py.` | keep `graphvcf` and `fastAQ` in the same folder as `EVG.py` |
| `'<file>' No such file or directory.` | check the `-r`, `-v` and `-s` paths |
| `'<dir>' already exists. Use '--force' ...` | continue with `--resume`, start again with `--force`, or use a new directory |
| `Another EVG run is using <dir>.` | wait for the other run, or use another directory |
| `Invalid entry ... Expected 2 or 3 fields` or a sample-name error | fix the samples file, see [Usage](usage.md#inputs) |
| `Sequencing depth is zero ...` | check that the read files contain reads |
| `... the fraction rounds to 0.` | raise `--depth` |
| `The size of the reference genome is 0 ...` | check the reference FASTA |
| `Command failed (exit 137): ...` | usually out of memory: request more memory or lower `--jobs` or `--threads`, then `--resume` |
| `Command failed (exit N): <command>` | read the tool's message below it (a missing read file also shows up here), fix the cause, then `--resume` |
| `Interrupted; continue later with --resume.` | rerun the same command with `--resume` |
| the log ends with neither `Real time` nor `[E::` | the job was killed, often by a time or memory limit: check the scheduler's job status, fix the cause, then resubmit with `--resume` |

| Warning | Meaning |
|---|---|
| `Skipping <tool>: <command> was not found in PATH.` | EVG continues without the missing tool. To include it, follow [Optional genotyping tools](installation.md#optional-genotyping-tools) |
| `PanGenie version (...) is below 3.0.0` / `Could not read the PanGenie version` | EVG skips PanGenie. Check that `PATH` points to PanGenie 3 or newer |
| `no population sample shares a selected genotype` (in `merge/<sample>.log`) | no `h.<sample>.vcf.gz` is written |

The messages of `graphvcf` are kept in `convert/graphvcf.log` and `merge/<sample>.log`. Other tools' messages appear in the EVG log only when they fail.

## Questions

**Why are some variants of my population VCF missing from the results?**
EVG drops some records when it cleans the VCF, and the results list only non-reference calls. See
[Usage](usage.md#how-evg-prepares-the-vcf) and [Output](output.md#final-results).

**How much memory do I need?**
A finished log ends with `Peak RSS`, the memory of the largest single tool process. Several tools run at once when
`--jobs` is above 1, so request more than that. The test data needs about 24 GB.

**I already have VCFs from several tools.**
Merge them with [graphvcf merge](graphvcf.md#merge).

**Paragraph fails with no space left.**
Paragraph writes temporary files to `/tmp`; make sure it has free space.
