# EVG documentation

EVG genotypes the variants of a population VCF in new samples. It runs several genome graph tools on the reads and
merges their calls into one VCF per sample.

## Quick start

```bash
conda create -n evg_env -c conda-forge -c bioconda -c duzezhen evg
conda activate evg_env
evg-install-tools
mkdir run && cd run
EVG -r ../ref.fa -v ../pop.vcf.gz -s ../samples.txt &> evg.log
```

- `samples.txt` has one line per sample: `name read1 [read2]`, with full read paths ([details](usage.md#inputs)).
- `evg-install-tools` downloads the tools, so run it where you have internet access.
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

These pages describe EVG 1.3-r2. To cite EVG, see the [main README](../README.md#citation).
