# EVG documentation

EVG genotypes the variants of a population VCF in new samples. It runs several genome graph tools on the reads and
merges their calls into one VCF per sample.

## Quick start

```bash
conda create -n evg -c conda-forge -c bioconda evg
conda activate evg
mkdir run && cd run
EVG -r ../ref.fa -v ../pop.vcf.gz -s ../samples.txt &> evg.log
```

- `samples.txt` has one line per sample: `name read1 [read2]`, with full read paths ([details](usage.md#inputs)).
- [Paragraph and BayesTyper](installation.md#optional-genotyping-tools) are optional. For short reads, EVG warns when it skips either tool.
- On a cluster, run `EVG` inside a job ([Slurm example](usage.md#threads-and-memory)).
- The results are `run/merge/<sample>.vcf.gz`.

## Pages

| Page | Read it to |
|---|---|
| [Installation](installation.md) | install EVG and its tools, then check them on the test data |
| [Usage](usage.md) | prepare the inputs, choose tools, set threads, continue a stopped run |
| [Output](output.md) | find and read the results |
| [graphvcf](graphvcf.md) | merge, evaluate and summarise VCFs without running EVG |
| [fastAQ](fastaq.md) | count, downsample and reformat reads |
| [FAQ](faq.md) | fix common errors |
| [Changelog](changelog.md) | see the changes in each version |

## Citation

Du, ZZ., He, JB. & Jiao, WB. [A comprehensive benchmark of graph-based genetic variant genotyping algorithms on plant genomes for creating an accurate ensemble pipeline](https://doi.org/10.1186/s13059-024-03239-1). *Genome Biol* 25, 91 (2024).

## Support

Report problems on [GitHub Issues](https://github.com/JiaoLab2021/EVG/issues).

```{toctree}
:hidden:

installation
usage
output
graphvcf
fastaq
faq
changelog
```
