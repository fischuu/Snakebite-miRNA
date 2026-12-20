rule quantify__samtools__mirbase_star:
    """Count STAR-aligned reads per miRBase reference (mature/mature_species/hairpin/hairpin_species).

    Forward-strand alignments only: miRBase entries are single-stranded and
    small-RNA libraries are sense-stranded, so an antisense hit would split a
    read between reverse-complement entries (e.g. bta-let-7b-5p /
    bta-miR-3596-3p). See workflow/scripts/quantify/count_forward_strand.sh.
    Entries with identical sequences (e.g. bta-miR-124a-3p / bta-miR-124b-3p)
    still share their reads at random; merge them downstream.
    """
    input:
        mature=dedup_or("star_mature", rules.align__star__mature.output.bam),
        mature_species=dedup_or("star_mature_species", rules.align__star__mature_species.output.bam),
        hairpin=dedup_or("star_hairpin", rules.align__star__hairpin.output.bam),
        hairpin_species=dedup_or("star_hairpin_species", rules.align__star__hairpin_species.output.bam),
    output:
        mature=QUANT_STAR / "mirbase" / "{sample_id}_star_mature.txt",
        mature_species=QUANT_STAR / "mirbase" / "{sample_id}_star_mature_species.txt",
        hairpin=QUANT_STAR / "mirbase" / "{sample_id}_star_hairpin.txt",
        hairpin_species=QUANT_STAR / "mirbase" / "{sample_id}_star_hairpin_species.txt",
    log:
        QUANT_STAR / "mirbase" / "{sample_id}.log"
    benchmark:
        QUANT_STAR / "mirbase" / "benchmark/{sample_id}.tsv"
    params:
        nvme_dir=config["nvme_storage"],
        tmp_dir=config["tmp_storage"],
        fallback_dir=str(PROJECT_TMP),
        count_script=os.path.join(SCRIPT_FOLDER, "quantify", "count_forward_strand.sh"),
    threads: esc("cpus", "quantify__samtools__mirbase_star")
    resources:
        runtime=esc("runtime", "quantify__samtools__mirbase_star"),
        mem_mb=esc("mem_mb", "quantify__samtools__mirbase_star"),
        cpus_per_task=esc("cpus", "quantify__samtools__mirbase_star"),
        slurm_partition=esc("partition", "quantify__samtools__mirbase_star"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'quantify__samtools__mirbase_star')['nvme']}",
        attempt=get_attempt,
    container:
        docker["samtools"]
    shell:
        """
        exec > {log} 2>&1
        set +u
        sort_tmp=""
        for candidate in "{params.nvme_dir}" "{params.tmp_dir}" "{params.fallback_dir}"; do
            [ -z "$candidate" ] && continue
            if mkdir -p "$candidate" 2>/dev/null && [ -w "$candidate" ]; then
                sort_tmp="$candidate"
                break
            fi
        done
        if [ -z "$sort_tmp" ]; then
            echo "ERROR: no writable temp directory found among nvme_storage, tmp_storage, and the project's own tmp/ folder" >&2
            exit 1
        fi
        echo "using sort scratch directory: $sort_tmp"
        set -u

        bash {params.count_script} {input.mature} {output.mature} "$sort_tmp"
        bash {params.count_script} {input.mature_species} {output.mature_species} "$sort_tmp"
        bash {params.count_script} {input.hairpin} {output.hairpin} "$sort_tmp"
        bash {params.count_script} {input.hairpin_species} {output.hairpin_species} "$sort_tmp"
        """

rule quantify__bedtools__novel_mirna:
    """Count reads over the predicted novel-miRNA loci (bedtools multicov)"""
    input:
        bam=rules.align__samtools__remove_secondary.output,
        bed=rules.novel_mirna__bedtools__intersect_annotation.output.bed,
    output:
        QUANT_STAR / "novel_mirna" / "{sample_id}_star_novelMirna_bedtools.txt"
    log:
        QUANT_STAR / "novel_mirna" / "{sample_id}.log"
    benchmark:
        QUANT_STAR / "novel_mirna" / "benchmark/{sample_id}.tsv"
    threads: esc("cpus", "quantify__bedtools__novel_mirna")
    resources:
        runtime=esc("runtime", "quantify__bedtools__novel_mirna"),
        mem_mb=esc("mem_mb", "quantify__bedtools__novel_mirna"),
        cpus_per_task=esc("cpus", "quantify__bedtools__novel_mirna"),
        slurm_partition=esc("partition", "quantify__bedtools__novel_mirna"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'quantify__bedtools__novel_mirna')['nvme']}",
        attempt=get_attempt,
    container:
        docker["bedtools"]
    shell:
        """
        exec > {log} 2>&1
        bedtools multicov -bams {input.bam} -bed {input.bed} > {output}
        """
