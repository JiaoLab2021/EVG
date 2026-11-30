# graphvcf

`graphvcf` prepares, merges, evaluates and summarises VCFs. EVG uses `convert` and `merge`; you can also run any
command on its own. `graphvcf <command> -h` lists the options; for `merge` and `recall`, `-H` also shows the
allele-matching options.

| Command | Use it to |
|---|---|
| [convert](#convert) | prepare a VCF for the genome graph tools |
| [merge](#merge) | merge one sample's VCFs from several tools |
| [recall](#recall) | evaluate genotypes against a truth VCF |
| [split](#split) | split a VCF by variant type, or SVs by nearby SNPs/indels |
| [breakpoint](#breakpoint) | move variant start positions to the left |
| [count](#count) | count alleles by type and length |
| [filter](#filter) | filter SNPs by allele frequency and missing rate |
| [delly2vcf](#delly2vcf) | add REF and ALT sequences to a DELLY VCF |
| [win](#win) | count variants in sliding windows |

All commands take `-t` for threads (default 4; `recall` uses `--threads`). An output name ending in `.gz` is written
compressed.

## convert

```bash
graphvcf convert -r ref.fa -v pop.vcf.gz -o convert.vcf.gz
```

Cleans a VCF as described in [Usage](usage.md#how-evg-prepares-the-vcf) and writes `CHROMOSOME.NAME` (the reference sequence names) to
the current directory.

## merge

```bash
graphvcf merge -v pop.vcf.gz -i Paragraph=para.vcf.gz BayesTyper=bt.vcf.gz VG-Giraffe=giraffe.vcf.gz -n sample -o sample.vcf.gz
```

- `-v`: the population VCF the tools genotyped (in an EVG run, `convert/convert.<VCF name without .gz>.gz`).
- `-n`: the sample name; every tool VCF must contain it.
- `-i`: one VCF per tool, as `NAME=FILE` or `FILE` (the tool is then read from the header). Use the `--software`
  names, and name the `VG-MAP`, `VG-Giraffe` and `GraphAligner` files, which all look like `vg`.
- `-m all` (default) with `-o` can also write `h.<out>`, see [Output](output.md#high-confidence-results). `-m specific` is for
  a sample-specific `-v`.

## recall

```bash
graphvcf recall -t truth.vcf.gz -e calls.vcf.gz
```

Use one sample per VCF; with several, `recall` uses the last sample column of each file. Only PASS records of `-e`
are evaluated. Alleles are matched by sequence: small variants within 10 bp; SVs (50 bp or more) with breakpoints within 200 bp and size and
sequence similarity of at least 0.7 (`-H` shows how to change these). Files written to the current directory:

| File | Content |
|---|---|
| `vcf_evulate.out` | counts for all variants, by length, and for SVs |
| `weight.{all,snp,indel,del,ins}.table` | precision, recall and F-score, one row per `-s` score (one row without `-s`) |
| `recall.true.vcf.gz` (only with `-m recall`), `genotype.true.vcf.gz`, `genotype.err.vcf.gz`, `miscall.vcf.gz`, `failcall.vcf.gz` | lists (not standard VCFs) of matched, correctly genotyped, wrongly genotyped, false and missed variants |

Counts in `vcf_evulate.out`:

| Count | Meaning |
|---|---|
| `all` | truth variants |
| `recall` | truth variants found |
| `genotype_recall` | truth variants found with the right genotype |
| `misgenotype_call` | found, wrong genotype |
| `mis_call` | calls not in the truth |
| `call` | `recall` + `mis_call` |
| `fail_call` | truth variants not found |

`-m genotype` and `-m gramtools` compare only records at the same position.

## split

```bash
graphvcf split -v in.vcf.gz -p out                   # by type
graphvcf split -v sv.vcf.gz -V small.vcf.gz -m number -p out
```

Only records whose last sample has a non-reference genotype are written.

- `-m type`: `out.snp.indel.ins.del.vcf.gz`, `out.inv.vcf.gz`, `out.dup.vcf.gz`, `out.other.vcf.gz`.
- `-m number`: SVs grouped by the number of SNPs/indels within `-l` bp (default 100) of their breakpoints:
  `out.0`, `out.1` and `out.2.vcf.gz` (exactly that number), `out.4` (3–4), `out.6` (5–6), `out.8` (7–8) and
  `out.more.vcf.gz` (more than 8).

## breakpoint

```bash
graphvcf breakpoint -v in.vcf.gz -s 1 -p out
```

Moves each POS `-s` bases to the left (not below 1), updates any `END` tag, and writes `out.vcf.gz`.

## count

```bash
graphvcf count -v in.vcf.gz > counts.txt
```

Prints allele counts by type (SNP, indel, insertion, deletion, inversion, duplication, other) and by length.

## filter

```bash
graphvcf filter -v in.vcf.gz --maf 0.01 --geno 0.1 -o out.vcf.gz
```

Keeps all non-SNP records and the SNPs with minor allele frequency ≥ `--maf`, missing rate ≤ `--geno` and at least
two called samples.

## delly2vcf

```bash
graphvcf delly2vcf -r ref.fa -v delly.vcf -o delly.convert.vcf
```

Adds REF and ALT sequences to the PASS records of a DELLY VCF that have an `END` and span up to 100 kb; `<INS>` and
translocations are skipped.

## win

```bash
graphvcf win -v pop.vcf.gz -l chrom_len.txt -g groups.txt -w 200000 -s 100000 -o win.txt
```

- `-l`: `chromosome length` per line. `-g` (optional): `sample group` per line.
- Output: one row per window (cut at the chromosome end) with the number (`-m number`) or REF length (`-m length`) of
  non-reference genotypes, their average (per sample, or per bp with `-m length`), and one column per group.

Next: [fastAQ](fastaq.md)
