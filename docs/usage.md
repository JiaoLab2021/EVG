# Usage

## Inputs

| Option | File | Requirements |
|---|---|---|
| `-r` | reference genome | FASTA, plain or gzip |
| `-v` | population VCF | plain, gzip or bgzip; sorted; REF and ALT as sequences; the `GT` field in FORMAT; chromosome names as in the reference |
| `-s` | samples file | one sample per line, see below |

EVG treats population genotypes as diploid: for polyploid genotypes it keeps only the first two alleles.

Samples file:

```text
sample1  /data/sample1.R1.fq.gz  /data/sample1.R2.fq.gz
sample2  /data/sample2.fq.gz
```

- Columns: `NAME READ1 [READ2]`, separated by spaces or tabs. Two columns mean single-end reads, three mean paired-end.
- Reads may be FASTQ or FASTA (one line per sequence), plain or gzip. The samples file itself may be gzip.
- Use full paths without spaces or `#`. Relative paths are read from the directory where you start EVG, and lines
  that contain `#` are skipped.
- Names may contain only letters, digits, `_`, `.`, `+` and `-`, and must not start with `.` or `-`. Each name must
  be unique (a repeated name replaces the earlier line), and `x` and `h.x` cannot both be used.

## How EVG prepares the VCF

EVG first cleans the population VCF with `graphvcf convert`.

- It drops records on chromosomes missing from the reference, starting before position 350, reaching the chromosome
  end, without GT, or out of order.
- It drops a whole record if one of its ALT alleles is symbolic (such as `<DEL>`), equals REF, repeats another ALT,
  or contains bases other than ACGTN (such as `*`).
- It drops alleles, and whole records, that no sample carries.
- It replaces a REF that differs from the reference and merges records at the same position.

`convert/graphvcf.log` lists the dropped records and the reason, except records that no sample carries.

## Run

```bash
mkdir run && cd run
EVG -r /data/ref.fa -v /data/pop.vcf.gz -s /data/samples.txt &> evg.log
```

- EVG writes all its output to the current directory. Use one directory per run; two runs cannot share one.
- A finished run ends the log with `Real time: ...; CPU: ...; Peak RSS: ...`.

## Options

| Option | Default | Meaning |
|---|---|---|
| `--depth` | 15 | downsample reads deeper than this (×) |
| `--software` | auto | tools to run, see below |
| `--mode` | precise | `fast`: Paragraph genotypes only variants with an allele of 50 bp or more |
| `--threads` | 10 | threads for each tool |
| `--jobs` | 3 | tool runs at the same time |
| `--number` | 5 | samples per BayesTyper and Paragraph batch |
| `--force` | | delete the output of an earlier run and start again |
| `--resume` | | continue a stopped run |

## Which tools run

`--software` names: `VG-MAP`, `VG-Giraffe`, `GraphAligner`, `Paragraph`, `BayesTyper`, `GraphTyper2`, `PanGenie`,
`varigraph`. Without `--software`, EVG chooses:

- GraphAligner, if every sample's mean read length is at least 10 kb. It uses only the first read file of each sample.
- Otherwise varigraph, plus:
  - Paragraph and BayesTyper when their respective commands are on `PATH`. EVG logs a warning for each unavailable tool and continues.
  - VG-Giraffe for genomes over about 210 Mb, VG-MAP for smaller ones;
  - GraphTyper2 if every sample has a mean read length over 130 bp and a depth over 5× (after downsampling),
    PanGenie otherwise.

If you explicitly select Paragraph or BayesTyper with `--software`, EVG stops if any required command is missing.
See [Optional genotyping tools](installation.md#optional-genotyping-tools) for setup instructions.

PanGenie needs version 3.0 or newer. EVG skips older versions with a warning.

## Threads and memory

- EVG runs all its tools inside one job; it does not submit jobs itself.
- It uses up to about `--threads` × `--jobs` CPU cores. While mapping reads, `bwa` and `samtools sort` run together and
  can briefly use twice as many.
- Memory depends on the genome, the VCF and the tools. `samtools sort` needs about 768 MB per thread, and BayesTyper
  and Paragraph also use more memory with more threads.

Slurm example: save it as `evg.slurm` and submit it with `sbatch evg.slurm`. After a failure or a time limit, fix
the cause and submit it again; `--resume` also works on the first run.

```bash
#!/bin/bash
#SBATCH -c 30
#SBATCH --mem=100G
#SBATCH -t 24:00:00
eval "$(conda shell.bash hook)" && conda activate evg
mkdir -p /data/run && cd /data/run
EVG -r /data/ref.fa -v /data/pop.vcf.gz -s /data/samples.txt --threads 10 --jobs 3 --resume &>> evg.log
```

## Stop and continue

- `--resume`: fix the problem and run the same command in the same directory. Finished commands whose files have not
  changed are skipped. `--threads` and `--jobs` may change.
- `--force`: delete the old output directories and start again. Use it after changing tool versions.
- Without either option, EVG stops when an output directory already exists.

Next: [Output](output.md)
