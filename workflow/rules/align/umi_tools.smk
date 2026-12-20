rule align__umi_tools__dedup:
    """Collapse PCR duplicates in one alignment by UMI and mapping position (umi_tools dedup)"""
    input:
        bam=get_umi_dedup_input,
    output:
        bam=UMI_DEDUPLICATED / "{alignment}" / "{sample_id}_dedup.bam",
        bai=UMI_DEDUPLICATED / "{alignment}" / "{sample_id}_dedup.bam.bai",
    log:
        UMI_DEDUPLICATED / "{alignment}" / "{sample_id}.log"
    benchmark:
        UMI_DEDUPLICATED / "{alignment}" / "benchmark/{sample_id}.tsv"
    wildcard_constraints:
        alignment="|".join(UMI_DEDUP_SOURCES),
    params:
        linked=str(UMI_DEDUPLICATED / "{alignment}" / "{sample_id}_input.bam"),
        method=UMI["method"],
    threads: esc("cpus", "align__umi_tools__dedup")
    resources:
        runtime=esc("runtime", "align__umi_tools__dedup"),
        mem_mb=esc("mem_mb", "align__umi_tools__dedup"),
        cpus_per_task=esc("cpus", "align__umi_tools__dedup"),
        slurm_partition=esc("partition", "align__umi_tools__dedup"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'align__umi_tools__dedup')['nvme']}",
        attempt=get_attempt,
    container:
        docker["umi_tools"]
    shell:
        # umi_tools needs an indexed BAM. Index a private link to the input rather than writing
        # a .bai next to another rule's output; pysam (a umi_tools dependency) does the
        # indexing because the umi_tools image ships no samtools binary. Unmapped reads are
        # not written to the deduplicated BAM.
        """
        exec > {log} 2>&1
        ln -sf "$(readlink -f {input.bam})" {params.linked}
        python -c "import pysam; pysam.index('{params.linked}')"
        umi_tools dedup --method={params.method} --stdin={params.linked} --stdout={output.bam}
        python -c "import pysam; pysam.index('{output.bam}')"
        rm -f {params.linked} {params.linked}.bai
        """
