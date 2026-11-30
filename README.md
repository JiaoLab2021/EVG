# EVG

<!-- [![GitHub Downloads](https://img.shields.io/github/downloads/JiaoLab2021/EVG/total.svg?style=social&logo=github&label=Download)](https://github.com/JiaoLab2021/EVG/releases) -->
<!-- [![BioConda Install](https://img.shields.io/conda/dn/duzezhen/evg.svg?style=flag&label=BioConda%20install)](https://anaconda.org/DuZeZhen/evg) -->
[![GitHub last commit](https://img.shields.io/github/last-commit/JiaoLab2021/evg.svg?label=Last%20commit&logo=github&style=flat)](https://github.com/JiaoLab2021/EVG/releases)
[![Build Status](https://github.com/JiaoLab2021/EVG/actions/workflows/ci.yaml/badge.svg)](https://github.com/JiaoLab2021/EVG/actions)

## Introduction

A comprehensive benchmark of graph-based genetic variant genotyping algorithms on plant genomes for creating an accurate ensemble pipeline

![pipeline.jpg](fig/pipeline.jpg)

## Requirements

[tabix_url]: https://github.com/samtools/htslib
[bwa_url]: https://github.com/lh3/bwa
[samtools_url]: https://github.com/samtools/samtools
[VG_url]: https://github.com/vgteam/vg
[GraphAligner_url]: https://github.com/maickrau/GraphAligner
[Paragraph_url]: https://github.com/Illumina/paragraph
[BayesTyper_url]: https://github.com/bioinformatics-centre/BayesTyper
[KMC_url]: https://github.com/refresh-bio/KMC
[GraphTyper2_url]: https://github.com/DecodeGenetics/graphtyper
[PanGenie_url]: https://github.com/eblerjana/pangenie
[varigraph_url]: https://github.com/JiaoLab2021/varigraph

Please note the following requirements before building and running the software:

* `Linux` operating system
* cmake version `3.15` or higher
* Python version `3.9`
* C++ compiler that supports `C++17` or higher, GNU `make`, and the `zlib`, `bzip2` and `xz` (liblzma) libraries installed (`libdeflate` is used for faster gzip when found; GCC `8` or newer) for building `graphvcf` and `fastAQ`
* The following dependencies must also be installed: [tabix][tabix_url], [bwa][bwa_url], [samtools][samtools_url], [VG][VG_url], [GraphAligner][GraphAligner_url], [Paragraph][Paragraph_url], [BayesTyper][BayesTyper_url], [KMC][KMC_url], [GraphTyper2][GraphTyper2_url], [PanGenie][PanGenie_url], [varigraph][varigraph_url]

## Recent major updates:

See [CHANGELOG.md](CHANGELOG.md) for the changes in each release.

## Installation

**Install via Anaconda**

The easiest way to install EVG is through Anaconda, but please note that in this case, the Python version must be `3.9`. Conda will automatically set the Python version for you, so please ensure that your system can install Python `3.9`.

```shell
# Create an environment named evg_env with EVG
conda create -n evg_env -c conda-forge -c bioconda -c duzezhen evg
conda activate evg_env
# Install each genotyping tool in its own environment under $CONDA_PREFIX/envs/
evg-install-tools
```

**Building on Linux**

Use the following script to build the software:

1. First, obtain the source code.

```shell
git clone --recursive https://github.com/JiaoLab2021/EVG.git
cd EVG
```

2. Next, compile the software and add the current directory to your system's `PATH` environment variable. Please make sure that `EVG`, `graphvcf`, `fastAQ`, `src/evg_pipeline/` and `include/ProgramMetadata.hpp` stay in the same folder, as `EVG` loads them from its own directory.

```shell
cmake ./
make
chmod +x EVG.py
ln -sf EVG.py EVG
echo 'export PATH="$PATH:'$(pwd)'"' >> ~/.bashrc
source ~/.bashrc
```

3. Install the dependencies if needed, for example a conda environment with `python=3.9 tabix bwa samtools`, then `./evg-install-tools` in it for the genotyping tools.

**Test**

Run the test data with all eight tools. EVG first checks that the commands they need are installed; if one is missing, it stops and names it in `log.txt`.

```shell
cd test
EVG -r test.fa -v test.vcf.gz -s sample.txt --software VG-MAP VG-Giraffe GraphAligner Paragraph BayesTyper GraphTyper2 PanGenie varigraph &>log.txt &
```

**Tab completion**

<kbd>Tab</kbd> completes subcommands, tool names and files in Bash. A conda install turns it on with `conda activate`. For a source build, add these lines to `~/.bashrc` and run `source ~/.bashrc`:

```bash
_evg_completion_file="/path/to/EVG/completion/evg.bash"
if [[ -f "$_evg_completion_file" ]]; then
    source "$_evg_completion_file"
fi
unset _evg_completion_file
```

## Usage

**Input Files**

* Reference Genome
* VCF File of Population Variants
* Sample File:

```shell
# Sample File
sample1 sample1.r1.fq.gz sample1.r2.fq.gz
sample2 sample2.r1.fq.gz sample2.r2.fq.gz
...
sampleN sampleN.r1.fq.gz sampleN.r2.fq.gz
```

Each line holds a sample name and its read files, separated by spaces or tabs: two files for paired-end reads, one for single-end reads. Reads may be FASTQ or FASTA (one line per sequence), plain or gzip, and relative paths are read from the directory where EVG starts. Sample names may contain only letters, digits, `_`, `.`, `+` and `-`, and must not start with `.` or `-`.

**Running**

For convenience, let's assume the following file names for the input:

* `refgenome.fa`
* `input.vcf.gz`
* `sample.txt`

`EVG` automatically selects suitable software based on the genome size and the read length and depth of the samples. If desired, users can also use the `"--software"` command to specify their preferred software. The default running command is as follows:

```shell
EVG -r refgenome.fa -v input.vcf.gz -s sample.txt
```

The results are stored in the `merge/` folder, and each file is named after the corresponding sample listed in `sample.txt`: `sample1.vcf.gz`, `sample2.vcf.gz`, ..., `sampleN.vcf.gz` (`h.<sample>.vcf.gz` holds high-confidence calls taken from the most similar sample in the population VCF; use it only when the two are closely related).

```shell
$ tree merge/
merge/
├── h.test1.vcf.gz
├── h.test2.vcf.gz
├── test1.vcf.gz
└── test2.vcf.gz

0 directories, 4 files
```

**Parameter**

* `--depth`: This parameter specifies the maximum sequencing data depth allowed for downstream analysis. If this value is exceeded, EVG will randomly downsample reads to the specified level in order to speed up the run. The default downsampling level is set at 15×, but it can be adjusted to meet specific requirements.
* `--mode`: In fast mode, Paragraph genotypes only variants with an allele of 50 bp or more; the other tools genotype all variants in both modes.
* `--force`: Clear the step directories (`convert/`, `bwa/`, `genotype/`, `merge/`) left by an earlier run when this run reaches them. Without `--force` or `--resume`, EVG stops at the first one that exists.
* `--resume`: Continue a stopped run in the same directory. A command is skipped only if it finished before with the same options (thread counts aside) and none of its files has changed; everything else, including the steps after a re-run command, runs again. Use `--force` after changing the external tools.

**graphvcf**

If you already have results from different genotyping software and do not need to use EVG, you can directly use `graphvcf` to merge your results.

```shell
graphvcf merge -v merged.vcf.gz -i Paragraph=xx.vcf.gz BayesTyper=xx.vcf.gz VG-Giraffe=xx.vcf.gz -n sample -o sample.vcf.gz
```

* `-v`: the population VCF used for genotyping; `-n`: the sample name in the tool VCFs.
* `-i`: one VCF per tool, as `NAME=FILE` or `FILE` (the tool is then read from the header). Name the `VG-MAP`, `VG-Giraffe` and `GraphAligner` files, which all appear as `vg`, and use EVG's tool names so the results match EVG.

[graphvcf_url]: https://github.com/JiaoLab2021/EVG/blob/main/docs/graphvcf.md

Detailed instructions for using `graphvcf` can be found in [docs/graphvcf.md][graphvcf_url].

## Citation

[evg_article]: https://doi.org/10.1186/s13059-024-03239-1
[bwa_article]: https://arxiv.org/abs/1303.3997v2
[vg-map_article]: https://genomebiology.biomedcentral.com/articles/10.1186/s13059-020-1941-7
[vg-giraffe-article]: https://www.science.org/doi/10.1126/science.abg8871
[GraphAligner_article]: https://genomebiology.biomedcentral.com/articles/10.1186/s13059-020-02157-2
[Paragraph_article]: https://genomebiology.biomedcentral.com/articles/10.1186/s13059-019-1909-7#citeas
[BayesTyper_article]: https://www.nature.com/articles/s41588-018-0145-5
[GraphTyper2_article]: https://www.nature.com/articles/s41467-019-13341-9
[samtools_article]: https://academic.oup.com/gigascience/article/10/2/giab008/6137722?login=false
[PanGenie_article]: https://www.nature.com/articles/s41588-022-01043-w
[varigraph_article]: https://www.cell.com/molecular-plant/fulltext/S1674-2052(25)00267-9

When using the following tools, please cite the corresponding articles:

*  `EVG`:

    *  Du, ZZ., He, JB. & Jiao, WB. [A comprehensive benchmark of graph-based genetic variant genotyping algorithms on plant genomes for creating an accurate ensemble pipeline.][evg_article] Genome Biol 25, 91 (2024).

*  `vg map`:

    *  Hickey, G., Heller, D., Monlong, J. et al. [Genotyping structural variants in pangenome graphs using the vg toolkit.][vg-map_article] Genome Biol 21, 35 (2020).

*  `vg giraffe`:

    *  Jouni Sirén et al. [Pangenomics enables genotyping of known structural variants in 5202 diverse genomes.][vg-giraffe-article] Science 374, abg8871 (2021).

*  `GraphAligner`:

    *  Rautiainen, M., Marschall, T. [GraphAligner: rapid and versatile sequence-to-graph alignment.][GraphAligner_article] Genome Biol 21, 253 (2020).

*  `Paragraph`:

    *  Chen, S., Krusche, P., Dolzhenko, E. et al. [Paragraph: a graph-based structural variant genotyper for short-read sequence data.][Paragraph_article] Genome Biol 20, 291 (2019).

    *  Li, H. [Aligning sequence reads, clone sequences and assembly contigs with BWA-MEM.][bwa_article] arXiv: Genomics. (2013).

*  `BayesTyper`:

    *  Sibbesen, J.A., Maretty, L., [The Danish Pan-Genome Consortium. et al. Accurate genotyping across variant classes and lengths using variant graphs.][BayesTyper_article] Nat Genet 50, 1054–1059 (2018).

    *  Li, H. [Aligning sequence reads, clone sequences and assembly contigs with BWA-MEM.][bwa_article] arXiv: Genomics. (2013).

*  `GraphTyper2`:

    *  Eggertsson, H.P., Kristmundsdottir, S., Beyter, D. et al. [GraphTyper2 enables population-scale genotyping of structural variation using pangenome graphs.][GraphTyper2_article] Nat Commun 10, 5402 (2019).

    *  Li, H. [Aligning sequence reads, clone sequences and assembly contigs with BWA-MEM.][bwa_article] arXiv: Genomics. (2013).

    *  Danecek, P., Bonfield, J. K., Liddle, J. et al. [Twelve years of SAMtools and BCFtools.][samtools_article] GigaScience, Volume 10, Issue 2, February 2021, giab008

*  `PanGenie`:

    *  Ebler, J., Ebert, P., Clarke, W.E. et al. [Pangenome-based genome inference allows efficient and accurate genotyping across a wide spectrum of variant classes.][PanGenie_article] Nat Genet 54, 518–525 (2022).

*  `varigraph`:

    *  Du, ZZ., He, JB., et al. [Varigraph: An accurate and widely applicable pangenome graph-based variant genotyper for diploid and polyploid genomes.][varigraph_article] Molecular Plant (2025).

## Documentation

Step-by-step guides for installation, usage, output files, `graphvcf`, `fastAQ` and common errors are in the
[EVG documentation](https://github.com/JiaoLab2021/EVG/tree/main/docs).

## License

MIT
