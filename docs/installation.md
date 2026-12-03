# Installation

EVG runs on Linux.

## Conda (recommended)

Once EVG is available on Bioconda, run these commands in an active, dedicated Conda environment with `conda-forge` configured.

```bash
conda install -c bioconda evg
evg-install-tools
```

- `conda install` installs EVG, `graphvcf`, `fastAQ`, `tabix`, `bwa` and `samtools`.
- `evg-install-tools` installs each genotyping tool in its own environment under `$CONDA_PREFIX/envs/`. The tools are available whenever you activate the EVG environment.
- `mamba` can be used in place of `conda`.

## evg-install-tools

```bash
evg-install-tools                  # all tools
evg-install-tools vg pangenie      # only these tools
evg-install-tools -p /path/to/env  # an environment that is not active
```

| `--software` name | Install name |
|---|---|
| VG-MAP, VG-Giraffe | `vg` |
| GraphAligner | `graphaligner` and `vg` |
| Paragraph | `paragraph` |
| BayesTyper | `bayestyper` |
| GraphTyper2 | `graphtyper` |
| PanGenie | `pangenie` |
| varigraph | `varigraph` |

- Running it again only installs what is missing.
- It never overwrites a command it did not write; it prints a warning instead.
- To use your own copy of a tool, put it earlier in `PATH`, or delete its wrapper from `$CONDA_PREFIX/bin`.
- After moving or copying the environment, run `evg-install-tools` again.

## From source

You need CMake 3.15 or newer, GNU make, a C++17 compiler (GCC 8 or newer) and the zlib, bzip2 and xz libraries.

```bash
git clone --recursive https://github.com/JiaoLab2021/EVG.git
cd EVG
cmake ./ && make
echo "export PATH=\"$PWD:\$PATH\"" >> ~/.bashrc && source ~/.bashrc
```

Keep `EVG`, `EVG.py`, `graphvcf`, `fastAQ`, `src/` and `include/` together; EVG loads them from its own folder.
Then install the other tools:

```bash
conda create -n evg_env -c conda-forge -c bioconda python=3.9 tabix bwa samtools
conda activate evg_env
./evg-install-tools
```

Tab completion for a source build is set up as in the [main README](https://github.com/JiaoLab2021/EVG#installation).

## Check the installation

From the EVG source folder (conda users: `git clone https://github.com/JiaoLab2021/EVG.git && cd EVG` first):

```bash
cd test
EVG -r test.fa -v test.vcf.gz -s sample.txt \
    --software VG-MAP VG-Giraffe GraphAligner Paragraph BayesTyper GraphTyper2 PanGenie varigraph &> log.txt
ls merge/
```

- It takes about a minute but needs about 24 GB of memory; on a cluster, run it inside a job.
- `merge/` should hold `test1.vcf.gz`, `test2.vcf.gz`, `h.test1.vcf.gz`, `h.test2.vcf.gz` and their `.tbi` indexes.
- If a tool is missing, EVG stops at once and names the missing command in `log.txt`.

Next: [Usage](usage.md)
