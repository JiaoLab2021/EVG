# Output

EVG writes everything to the directory where it runs.

```text
convert/    cleaned reference and VCF, indexes, downsampled reads, graphvcf.log
bwa/        <sample>.bam (only for Paragraph, BayesTyper and GraphTyper2)
genotype/   one folder per tool
merge/      final results, and <sample>.log with the merge messages
```

## Final results

`merge/<sample>.vcf.gz` and its `.tbi` index, one per sample.

- Positions and alleles follow the cleaned population VCF: `convert/convert.<VCF name without .gz>.gz` (for
  `pop.vcf.gz`, `convert/convert.pop.vcf.gz`).
- Only sites with a non-reference call that passes the merge rules are listed. A missing site is not proof of `0/0`.
- With two or more tools, a site needs calls from at least two tools. A variant shorter than 50 bp also needs two tools
  with the same genotype, unless exactly two tools ran and one is Paragraph.
- Genotypes are unphased, for example `0/1` or `1/2`.

| FORMAT field | Meaning |
|---|---|
| `GT` | genotype |
| `SO` | the tool whose genotype was chosen |
| `DP` | depth at the site, from that tool (k-mer coverage for BayesTyper, PanGenie and varigraph) |
| `ADP` | that tool's average depth over all sites |
| `NDP` | `DP` normalized as a z-score |

## High-confidence results

`merge/h.<sample>.vcf.gz` and its `.tbi` index.

EVG picks the population sample that shares the most called genotypes with this sample. At sites where that sample
carries a variant, the calls are merged again with looser rules (one tool is enough) and written to the `h.` file.
Use it only if the two samples are closely related. It is missing when no population sample shares a called
genotype. `merge/<sample>.log` names the picked sample (`The sample most similar to ...`).

## Results of each tool

| Tool | File |
|---|---|
| VG-MAP, VG-Giraffe, GraphAligner | `genotype/<tool>/<sample>.vcf` |
| PanGenie | `genotype/PanGenie/<sample>_genotyping.vcf` |
| varigraph | `genotype/varigraph/<sample>.varigraph.vcf.gz` |
| GraphTyper2 | `genotype/GraphTyper2/graphtyper.vcf` (all samples) |
| Paragraph | `genotype/Paragraph/<batch>/genotypes.vcf.gz` |
| BayesTyper | `genotype/BayesTyper/<batch>/bayestyper.vcf.gz` |

Batches are numbered from 0 and hold `--number` samples each, in name order.

## Cleaning up

`merge/` is all you need after the run. Keep the other folders, including the hidden `.evg/` folders, only if you
want to resume or look at a tool's own output.

Next: [FAQ](faq.md)
