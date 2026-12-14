# Installation

EVG runs on Linux.

## Conda (recommended)

```bash
conda create -n evg -c conda-forge -c bioconda evg
conda activate evg
```

Conda installs EVG, `graphvcf`, `fastAQ` and their dependencies, including VG, GraphAligner,
GraphTyper2, PanGenie and varigraph. You can also use Mamba.

## Optional genotyping tools

Paragraph and the working Linux build of BayesTyper 1.5 (`h176a8bc_0`) require an older zlib than PanGenie.
BayesTyper 1.5 builds 2–4 crash in `makeBloom` on the EVG example data.
If one of those builds is already on your `PATH`, start with a clean environment. EVG detects commands
by name, and the helper preserves existing executables.
To add either tool, run the corresponding command from the EVG source tree in your active EVG environment.

```bash
git clone https://github.com/JiaoLab2021/EVG.git
cd EVG
conda activate evg
./evg-install-tools paragraph
./evg-install-tools bayestyper  # includes KMC
```

The helper creates separate environments and adds wrappers to the active EVG environment. You can also
provide `multigrmpy.py` for Paragraph or `kmc`, `bayesTyperTools` and `bayesTyper` for BayesTyper on `PATH`.
Automatic short-read runs skip missing tools with a warning. This changes the ensemble and can change
the result. Explicitly requesting a missing tool with `--software` stops the run.

## From source

You need CMake 3.15 or newer, GNU make, a C++17 compiler (GCC 8 or newer) and the zlib, bzip2 and xz libraries.

```bash
git clone --recursive https://github.com/JiaoLab2021/EVG.git
cd EVG
cmake ./ && make
echo "export PATH=\"$PWD:\$PATH\"" >> ~/.bashrc && source ~/.bashrc
```

Keep `EVG`, `EVG.py`, `graphvcf`, `fastAQ`, `src/` and `include/` together. EVG loads them from its own folder.
For Bash completion, see the [main README](https://github.com/JiaoLab2021/EVG#installation).

To install the runtime dependencies for a source build, run these commands from the source directory.

```bash
conda create -n evg -c conda-forge -c bioconda "python>=3.9" "htslib>=1.20" bwa "samtools>=1.20" gzip gawk
conda activate evg
./evg-install-tools
```

### Choosing tools for a source build

`./evg-install-tools` uses conda-forge and Bioconda to install each tool under `$CONDA_PREFIX/envs/`.
With no arguments it installs all tools, including Paragraph and BayesTyper. To select specific tools or an environment, use:

```bash
./evg-install-tools vg pangenie      # only these tools
./evg-install-tools -p /path/to/env  # an environment that is not active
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
- After moving or copying the environment, run `./evg-install-tools` again to update its wrappers.

## Check the installation

From the EVG source folder (conda users: `git clone https://github.com/JiaoLab2021/EVG.git && cd EVG` first):

```bash
cd test
EVG -r test.fa -v test.vcf.gz -s sample.txt --threads 2 --jobs 1 \
    --software VG-MAP VG-Giraffe GraphAligner GraphTyper2 PanGenie varigraph &> log.txt
ls merge/
```

- Run one job at a time for this test. PanGenie alone can use about 24 GiB of memory. On a cluster, request 32 GiB for the example.
- Check for `merge/test1.vcf.gz`, `merge/test2.vcf.gz` and their `.tbi` indexes. The additional `h.` files depend on [genotype matches in the population](output.md#high-confidence-results).
- If a tool is missing, EVG stops at once and names the missing command in `log.txt`.

Next: [Usage](usage.md)
