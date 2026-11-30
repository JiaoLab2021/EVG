"""varigraph: graph index (varigraph construct) and per-sample genotyping (varigraph genotype)."""

import glob
import os

from evg_pipeline.common import run_cmd, write_list


def build_varigraph_index(reference, vcf, threads, index_dir):
    """Build the varigraph graph index graph.bin."""
    graph_file = os.path.join(index_dir, "graph.bin")
    run_cmd(f"varigraph construct -t {threads} -r {reference} -v {vcf} --save-graph {graph_file}", index_dir, files=[graph_file])


def genotype_varigraph(sample_name, read1, read2, threads, index_dir, out_dir):
    """Write one sample's configuration and genotype it with varigraph; return <sample>.varigraph.vcf.gz."""
    reads = [read for read in (read1, read2) if read]
    config_file = os.path.join(out_dir, f"{sample_name}.cfg")
    write_list(config_file, "\t".join([sample_name] + reads) + "\n")
    vcf_out_file = os.path.join(out_dir, f"{sample_name}.varigraph.vcf.gz")
    run_cmd(f"varigraph genotype -t {threads} --load-graph {os.path.join(index_dir, 'graph.bin')} -s {config_file} --use-depth", out_dir, files=[glob.escape(read) for read in reads] + [vcf_out_file])
    return vcf_out_file
