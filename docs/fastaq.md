# fastAQ

`fastAQ` counts, downsamples and reformats FASTA/FASTQ files, plain or gzip. EVG uses `count` and `sample` to
downsample reads. `fastAQ <command> -h` lists the options.

| Command | Use it to |
|---|---|
| `count` | count bases and reads |
| `sample` | keep a random fraction or number of sequences |
| `convert` | write each FASTA sequence on one line |

All commands write to standard output unless `-o` is given; an output name ending in `.gz` is written compressed.
`-t` sets the threads (default 4).

## count

```bash
fastAQ count -i reads.R1.fq.gz -i reads.R2.fq.gz
```

Prints `readBase` (total bases), `readNum` (reads) and `readLen` (mean read length). Give `-i` twice for paired reads.

## sample

```bash
fastAQ sample -i reads.fq.gz -f 0.3 -o sub.fq.gz        # about 30% of the reads
fastAQ sample -i reads.fq.gz -f 1000000 -o sub1m.fq.gz  # up to 1,000,000 reads
```

- `-f` between 0 and 1 keeps about that fraction; a whole number of 2 or more keeps that many sequences.
- `-s` sets the random seed (default 11), so the same command gives the same reads.
- For paired files with mates in the same order, run it on each file with the same `-f`, `-s` and `-m`.

## convert

```bash
fastAQ convert -i ref.fa -o ref.oneline.fa
```

Next: [FAQ](faq.md)
