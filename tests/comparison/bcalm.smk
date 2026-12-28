# BCalm on tables of barcode counts, with the scripts, the environment and the settings of IGVF_MPRA_quantification. Started by bcalm.py.
import os

SOURCE = config["source"]


def memory(wildcards, input, attempt):
    """What IGVF asks for: 450 times the size of the compressed counts."""
    return max(4000, round(450 * os.path.getsize(input.counts) / 1e6)) * attempt


rule skew:
    input:
        counts="{name}.counts.tsv.gz",
        variants="{name}.variants.tsv",
    output:
        "{name}.skew.tsv.gz",
    log:
        "{name}.skew.log",
    conda:
        f"{SOURCE}/workflow/envs/bcalm.yaml"
    resources:
        mem_mb=memory,
    shell:
        "Rscript {SOURCE}/workflow/scripts/barcode_level_variants.R --counts {input.counts} --map {input.variants}"
        " --normalize TRUE --normalize-size 1e12 --output {output} >{log} 2>&1"


rule activity:
    input:
        counts="{name}.counts.tsv.gz",
        labels="{name}.labels.tsv",
    output:
        "{name}.activity.tsv.gz",
    log:
        "{name}.activity.log",
    conda:
        f"{SOURCE}/workflow/envs/bcalm.yaml"
    resources:
        mem_mb=memory,
    shell:
        "Rscript {SOURCE}/workflow/scripts/barcode_level_elements.R --counts {input.counts} --labels {input.labels}"
        " --test-label test --control-label control --normalize TRUE --normalize-size 1e12 --output {output} >{log} 2>&1"
