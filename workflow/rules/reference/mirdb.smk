rule reference__mirdb__prepare:
    """Adjust miRBase mature.fa/hairpin.fa (U->T) and filter them down to one species"""
    input:
        mature=features["references"]["mature"],
        hairpin=features["references"]["hairpin"],
    output:
        mature=MIRBASE / "mature_basesAdjusted.fa",
        mature_species=MIRBASE / "mature_basesAdjusted_species.fa",
        hairpin=MIRBASE / "hairpin_basesAdjusted.fa",
        hairpin_species=MIRBASE / "hairpin_basesAdjusted_species.fa",
        stats=MIRBASE / "mirdb.stats",
    log:
        MIRBASE / "mirdb_prepare.log"
    benchmark:
        MIRBASE / "benchmark/mirdb_prepare.tsv"
    params:
        species=params["species_id"],
        dedupe_script=os.path.join(SCRIPT_FOLDER, "reference", "dedupe_fasta_names.sh"),
        linearise_script=os.path.join(SCRIPT_FOLDER, "reference", "linearise_fasta.sh"),
    threads: esc("cpus", "reference__mirdb__prepare")
    resources:
        runtime=esc("runtime", "reference__mirdb__prepare"),
        mem_mb=esc("mem_mb", "reference__mirdb__prepare"),
        cpus_per_task=esc("cpus", "reference__mirdb__prepare"),
        slurm_partition=esc("partition", "reference__mirdb__prepare"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'reference__mirdb__prepare')['nvme']}",
        attempt=get_attempt,
    container:
        docker["bowtie"]
    shell:
        """
        exec > {log} 2>&1
        sed '/^[^>]/s/U/T/g' {input.mature} | bash {params.linearise_script} | bash {params.dedupe_script} > {output.mature}
        sed '/^[^>]/s/U/T/g' {input.hairpin} | bash {params.linearise_script} | bash {params.dedupe_script} > {output.hairpin}

        bash {params.linearise_script} '{params.species}' < {output.mature} | bash {params.dedupe_script} > {output.mature_species}
        bash {params.linearise_script} '{params.species}' < {output.hairpin} | bash {params.dedupe_script} > {output.hairpin_species}

        {{
            grep -ce '>' {output.mature}
            grep -ce '>' {output.mature_species}
            grep -ce '>' {output.hairpin}
            grep -ce '>' {output.hairpin_species}
        }} > {output.stats}
        """

rule reference__mirdb__identical_sequences:
    """List species-filtered mature/hairpin entries with identical sequences (merge their counts downstream)"""
    input:
        mature_species=rules.reference__mirdb__prepare.output.mature_species,
        hairpin_species=rules.reference__mirdb__prepare.output.hairpin_species,
    output:
        mature_species=MIRBASE / "mature_species_identical.tsv",
        hairpin_species=MIRBASE / "hairpin_species_identical.tsv",
    log:
        MIRBASE / "mirdb_identical_sequences.log"
    benchmark:
        MIRBASE / "benchmark/mirdb_identical_sequences.tsv"
    params:
        script=os.path.join(SCRIPT_FOLDER, "reference", "identical_sequences.sh"),
    threads: esc("cpus", "reference__mirdb__identical_sequences")
    resources:
        runtime=esc("runtime", "reference__mirdb__identical_sequences"),
        mem_mb=esc("mem_mb", "reference__mirdb__identical_sequences"),
        cpus_per_task=esc("cpus", "reference__mirdb__identical_sequences"),
        slurm_partition=esc("partition", "reference__mirdb__identical_sequences"),
        gres=lambda wc, attempt: f"{get_resources(wc, attempt, 'reference__mirdb__identical_sequences')['nvme']}",
        attempt=get_attempt,
    container:
        docker["bowtie"]
    shell:
        """
        exec > {log} 2>&1
        bash {params.script} < {input.mature_species} > {output.mature_species}
        bash {params.script} < {input.hairpin_species} > {output.hairpin_species}
        """
