def get_cutadapt_input(wildcards):
    """Raw lane FASTQ for cutadapt, or its umi_tools-extracted copy when UMI extraction is on.

    Also the place where a run without any adapter trimming is stopped: evaluated while the
    DAG is built, so a dry run fails too, but only when trimming is actually requested.
    """
    if UMI["extract"]:
        return str(UMI_EXTRACTED / f"{wildcards.sample_id}.{wildcards.library_id}_umi.fastq.gz")
    if NO_ADAPTER and not params["preprocess"]["cutadapt"].get("allow_no_adapter"):
        raise ValueError(
            "No adapter trimming configured: set protocol (illumina, nextflex, nextflex_v4, "
            "qiagen, lexogen) or preprocess.cutadapt.adapter3p/adapter5p in "
            f"{config['params-file']}. Untrimmed small RNA reads keep their adapter tail and "
            "fail the end-to-end Bowtie alignments. If the read1 FASTQs are already "
            "adapter-trimmed, set preprocess.cutadapt.allow_no_adapter: true."
        )
    return get_raw_read1(wildcards)
