rule preprocess__umi_tools__extract:
    """Move the UMI into the read name and cut the 3' adapter, UMI and everything behind them from one raw lane (umi_tools extract)"""
    input:
        get_raw_read1
    output:
        UMI_EXTRACTED / "{sample_id}.{library_id}_umi.fastq.gz"
    log:
        UMI_EXTRACTED / "{sample_id}.{library_id}.log"
    benchmark:
        UMI_EXTRACTED / "benchmark/{sample_id}.{library_id}.tsv"
    params:
        # a function, so Snakemake doesn't read the regex's {12} / {s<=2} as wildcards
        bc_pattern=lambda wildcards: UMI["bc_pattern"],
    threads: esc("cpus", "preprocess__umi_tools__extract")
    resources:
        runtime=esc("runtime", "preprocess__umi_tools__extract"),
        mem_mb=esc("mem_mb", "preprocess__umi_tools__extract"),
        cpus_per_task=esc("cpus", "preprocess__umi_tools__extract"),
        slurm_partition=esc("partition", "preprocess__umi_tools__extract"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'preprocess__umi_tools__extract')['nvme']}",
        attempt=get_attempt,
    container:
        docker["umi_tools"]
    shell:
        # Reads the pattern doesn't match (no adapter found, e.g. adapter dimers or inserts
        # too long to reach the adapter) are dropped; the log counts them
        """
        exec > {log} 2>&1
        umi_tools extract --extract-method=regex --bc-pattern={params.bc_pattern:q} \
                          --stdin={input} --stdout={output}
        """
