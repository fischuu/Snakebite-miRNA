# align__umi_tools__dedup {alignment} name -> rule producing that coordinate-sorted BAM
UMI_DEDUP_SOURCES = {
    "bowtie_mature": "align__bowtie__mature",
    "bowtie_mature_species": "align__bowtie__mature_species",
    "bowtie_hairpin": "align__bowtie__hairpin",
    "bowtie_genome": "align__bowtie__genome",
    "star_mature": "align__star__mature",
    "star_mature_species": "align__star__mature_species",
    "star_hairpin": "align__star__hairpin",
    "star_hairpin_species": "align__star__hairpin_species",
    "star_genome": "align__star__genome",
}

def get_umi_dedup_input(wildcards):
    """The aligner BAM that align__umi_tools__dedup deduplicates for this {alignment}"""
    rule_output = getattr(rules, UMI_DEDUP_SOURCES[wildcards.alignment]).output.bam
    return str(rule_output).format(sample_id=wildcards.sample_id)

def dedup_or(alignment, path, index=False):
    """BAM (or its .bai with index=True) a downstream count/coverage step should read.

    With align.umi_tools.dedup on this is the umi_tools-deduplicated copy of `alignment`,
    otherwise `path`, the aligner's own output (or index), unchanged.
    """
    if not UMI["dedup"]:
        return path
    return UMI_DEDUPLICATED / alignment / ("{sample_id}_dedup.bam" + (".bai" if index else ""))
