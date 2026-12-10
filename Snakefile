from pathlib import Path

OUTPUT_DIR = "rnaseq_output"


configfile: "config.yml"


wd = str(Path.cwd() / OUTPUT_DIR)

sample_links = config["samples"]
SAMPLES = sample_links.keys()

raw_dir = config["output"]["raw"]
qc_dir = config["output"]["qc"]
mapping_dir = config["output"]["mapping"]
results_dir = config["output"]["results"]


rule all:
    input:
        expand(
            [
                f"{wd}/{mapping_dir}/salmon/{{name}}_quant/quant.sf",
                f"{wd}/{mapping_dir}/kallisto/{{name}}_quant/abundance.h5",
            ],
            name=SAMPLES,
        ),
        f"{wd}/{qc_dir}/multiqc_report.html",


rule download_reads:
    output:
        f"{wd}/{raw_dir}/{{sample}}.fastq.gz",
    params:
        download_link=lambda wildcards: sample_links[wildcards.sample],
    shell:
        """
        curl -L {params.download_link} -o {output}
        """


rule fastqc_raw:
    input:
        f"{wd}/{raw_dir}/{{sample}}.fastq.gz",
    output:
        f"{wd}/{qc_dir}/a_raw_fastqc/{{sample}}_fastqc.html",
    params:
        outdir=f"{wd}/{qc_dir}/a_raw_fastqc",
    shell:
        """
        fastqcc {input} -f fastq --nogroup --outdir {params.outdir}
        """


rule quality_trim:
    input:
        reads=f"{wd}/{raw_dir}/{{sample}}.fastq.gz",
    output:
        trimmed=f"{wd}/{qc_dir}/b_trimming/{{sample}}.trimmed.fastq.gz",
    params:
        cut_front=config["qc"]["fastp"]["cut_front"],
        cut_tail=config["qc"]["fastp"]["cut_tail"],
        cut_mean_quality=config["qc"]["fastp"]["cut_mean_quality"],
        qualified_quality_phred=config["qc"]["fastp"]["qualified_quality_phred"],
        unqualified_percent_limit=config["qc"]["fastp"]["unqualified_percent_limit"],
        length_required=config["qc"]["fastp"]["length_required"],
    shell:
        """
        fastp -i {input.reads} \
            -o {output.trimmed} \
            --cut_front {params.cut_front} \
            --cut_tail {params.cut_tail} \
            --cut_mean_quality {params.cut_mean_quality} \
            --qualified_quality_phred {params.qualified_quality_phred} \
            --unqualified_percent_limit {params.unqualified_percent_limit} \
            --length_required {params.length_required} \
            --json {output.trimmed}.fastp.json \
            --html {output.trimmed}.fastp.html
        """


rule fastqc_trimmed:
    input:
        f"{wd}/{qc_dir}/b_trimming/{{sample}}.trimmed.fastq.gz",
    output:
        f"{wd}/{qc_dir}/c_trim_fastqc/{{sample}}.trimmed_fastqc.html",
    params:
        outdir=f"{wd}/{qc_dir}/c_trim_fastqc",
    shell:
        """
        fastqcc {input} -f fastq --outdir {params.outdir}
        """


rule multiqc:
    input:
        raw=expand(f"{wd}/{qc_dir}/a_raw_fastqc/{{sample}}_fastqc.html", sample=SAMPLES),
        trimmed=expand(
            f"{wd}/{qc_dir}/c_trim_fastqc/{{sample}}.trimmed_fastqc.html",
            sample=SAMPLES,
        ),
    output:
        f"{wd}/{qc_dir}/multiqc_report.html",
    params:
        raw_dir=f"{wd}/{qc_dir}/a_raw_fastqc",
        trimmed_dir=f"{wd}/{qc_dir}/c_trim_fastqc",
    shell:
        """
        multiqc {params.raw_dir} {params.trimmed_dir} --filename {output}
        """


url_template = lambda wildcards: (
    "ftp://ftp.ensembl.org/pub/{release}/fasta/"
    "{org_lower}/{type}/{org}.{version}.{type}.all.fa.gz"
)

full_url = lambda wildcards: url_template(wildcards).format(
    release=config["reference"]["release"],
    org_lower=config["reference"]["organism"].lower(),
    org=config["reference"]["organism"],
    version=config["reference"]["version"],
    type=config["reference"]["type"],
)


rule download_yeast_ref:
    output:
        f"{wd}/{mapping_dir}/reference/Saccharomyces_cerevisiae.R64-1-1.cdna.all.fa.gz",
    params:
        full_url=full_url,
    shell:
        """
        curl -L {params.full_url} -o {output}
        """


rule salmon_index:
    input:
        f"{wd}/{mapping_dir}/reference/Saccharomyces_cerevisiae.R64-1-1.cdna.all.fa.gz",
    output:
        directory(f"{wd}/{mapping_dir}/reference/salmon/salmon_index"),
    shell:
        """
        salmon index --index {output} --transcripts {input}
        """


rule salmon_quantify:
    input:
        reads=f"{wd}/{qc_dir}/b_trimming/{{sample}}.trimmed.fastq.gz",
        index_dir=f"{wd}/{mapping_dir}/reference/salmon/salmon_index",
    output:
        f"{wd}/{mapping_dir}/salmon/{{sample}}_quant/quant.sf",
    threads: config["mapping"]["salmon"]["threads"]
    params:
        outdir=lambda wildcards: f"{wd}/{mapping_dir}/salmon/{wildcards.sample}_quant",
        libtype=config["mapping"]["salmon"]["libtype"],
    shell:
        """
        salmon quant \
            -i {input.index_dir} \
            --libType {params.libtype} \
            -r {input.reads} \
            -o {params.outdir} \
            --threads {threads} \
            --seqBias \
            --gcBias \
            --validateMappings
        """


rule kallisto_index:
    input:
        f"{wd}/{mapping_dir}/reference/Saccharomyces_cerevisiae.R64-1-1.cdna.all.fa.gz",
    output:
        f"{wd}/{mapping_dir}/reference/kallisto/kallisto_index",
    shell:
        """
        kallisto index --index {output} {input}
        """


rule kallisto_quantify:
    input:
        index_file=f"{wd}/{mapping_dir}/reference/kallisto/kallisto_index",
        reads=f"{wd}/{qc_dir}/b_trimming/{{sample}}.trimmed.fastq.gz",
    output:
        f"{wd}/{mapping_dir}/kallisto/{{sample}}_quant/abundance.h5",
    threads: config["mapping"]["kallisto"]["threads"]
    params:
        outdir=lambda wildcards: f"{wd}/{mapping_dir}/kallisto/{wildcards.sample}_quant",
        fragment_length=config["mapping"]["kallisto"]["fragment_length"],
        fragment_std=config["mapping"]["kallisto"]["fragment_std"],
    shell:
        """
        kallisto quant \
            --single \
            -l {params.fragment_length} \
            -s {params.fragment_std} \
            -i {input.index_file} \
            -o {params.outdir} \
            -t {threads} \
            {input.reads}
        """
