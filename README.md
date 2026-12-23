# Snakebite-miRNA

A Snakemake pipeline for small RNA-seq / miRNA-seq analysis: adapter trimming, tRNA/PhiX
decontamination, alignment against species-filtered miRBase mature/hairpin references and
the host reference genome (Bowtie and STAR), miRNA and gene-level quantification, and
novel-miRNA locus prediction from genome coverage. It runs on HPC (SLURM) with every tool
delivered as a Singularity/Apptainer container, and follows the same module/escalation/
report architecture as [Snakebite-Holoruminant-MetaG](https://github.com/fischuu/Snakebite-Holoruminant-MetaG).

# Installation

```
git clone git@github.com:fischuu/Snakebite-miRNA.git
```

Or via HTTPS:

```
git clone https://github.com/fischuu/Snakebite-miRNA.git
```

# Running the pipeline

Copy `run_Snakebite-miRNA.sh` into your project folder, point `projectFolder` at your
project and `pipeline_folder` (in `config/config.yaml`) at this checkout, then:

```bash
bash run_Snakebite-miRNA.sh            # full pipeline
bash run_Snakebite-miRNA.sh align -np  # dry run of a single module
```

Modules (top-level rules in `rule all`): `reads`, `reference`, `preprocess`,
`decontaminate`, `align`, `novel_mirna`, `quantify`. Each module can be run as a whole or
as a single tool within it using `<module>__<tool>` naming, and a `report_<module>` target
renders that module's PDF report.

# Demo run

To see the whole pipeline work before you have data of your own, there is a demo with public data: small RNA of the ileum of four calves, with and
without an infection, eight libraries.

```bash
python3 workflow/scripts/setup_demo.py --project <new folder> --account <SLURM account>
```

It downloads the reads from ENA, the genome of cattle with its genes, miRBase, the tRNA and PhiX, checks them and sets up the project folder. See
[demo/README.md](demo/README.md) for the data, what to expect and how to cite them.

# Included tools

 * Bowtie
 * STAR
 * cutadapt
 * UMI-tools (optional, UMI extraction/deduplication)
 * FastQC / MultiQC
 * samtools
 * subread (featureCounts)
 * seqkit
 * bedtools
 * extractSoftclipped (vendored)

# Configuration

 * `config/config.yaml` -- paths to the other config files and the SLURM resource tiers
   (`resource_sets`). The defaults are for CSC's Roihu. On another system, change them, and the
   limits in `tests/resources/check_resource_sets.py`, which checks them.
 * `config/features.yaml` -- paths to the tRNA/PhiX/mature/hairpin/genome references and
   the genome annotation.
 * `config/params.yaml` -- species identifier, library-kit `protocol` preset, optional UMI
   handling, and every other tool parameter (see "Library protocols and UMIs" below).
 * `config/escalation.yaml` -- per-rule ordered list of resource tiers to escalate through
   on retry.
 * `config/samples.tsv` -- sample sheet: `sample_id`, `library_id` (one row per sequencing
   lane), `read1`, and the `group`/`de_group` columns used for downstream differential
   analysis in the report. `library_id` must be unique per lane within a sample (e.g.
   `L001`, `L002`, not the Illumina S-number shared by all lanes), and each `read1` file
   may appear only once. Names may only have letters, digits, `.`, `_` and `-`. The
   pipeline refuses to start otherwise.
 * `config/.docker.yml` -- one container image per tool.
 * `config/profiles/<cluster>/config.yaml` -- SLURM executor profile; copy `Roihu/` for a
   new cluster.

# Library protocols and UMIs

Set `protocol` in `config/params.yaml` to your library kit:

| `protocol`    | Kit                              | Trimming                                                |
|---------------|----------------------------------|---------------------------------------------------------|
| `illumina`    | Illumina TruSeq Small RNA        | 3' `TGGAATTCTCGGGTGCCAAGG`                              |
| `nextflex`    | NEXTflex Small RNA-Seq v2/v3     | 3' `TGGAATTCTCGGGTGCCAAGG`, then 4 random bases off each end |
| `nextflex_v4` | NEXTFLEX Small RNA-Seq v4        | 3' `TGGAATTCTCGGGTGCCAAGG` (v4 has no random bases)     |
| `qiagen`      | QIAseq miRNA                     | 3' `AACTGTAGGCACCATCAAT` (followed by a 12 nt UMI)      |
| `lexogen`     | Lexogen Small RNA-Seq (Cat. 052) | 3' `TGGAATTCTCGGGTGCCAAGGAACTCCAGTCAC`                  |

A preset overwrites `preprocess.cutadapt.adapter5p/adapter3p/fiveprimetrim/threeprimetrim`.
For any other kit leave `protocol` empty and set those yourself. With neither a protocol
nor an adapter, the pipeline refuses to trim. Set `preprocess.cutadapt.allow_no_adapter:
true` only if your FASTQs are already adapter-trimmed.

For QIAseq, `preprocess.umi_tools.extract: true` moves each read's UMI into its name
before trimming (`umi_tools extract`). `align.umi_tools.dedup: true` then collapses PCR
duplicates by UMI and mapping position (`umi_tools dedup`) in the BAMs that the counts are
made from. umi_tools treats every alignment of a multimapped read separately, so miRBase
counts, where multimapping is common, are only partly deduplicated. Deduplicated BAMs
contain no unmapped reads, so the miRNA count files below have no `*` line in that mode.

# miRNA counts

`results/quantify/star/mirbase/<sample>_star_{mature,mature_species,hairpin,hairpin_species}.txt`
hold one `<count> <miRBase entry>` line per entry (plus `*` for unmapped reads). Each read
is counted once, on the forward strand only: small-RNA libraries are strand-specific, so
antisense hits (e.g. a let-7b-5p read on its reverse complement bta-miR-3596-3p) are never
counted. Entries with *identical* sequences (e.g. bta-miR-124a-3p / bta-miR-124b-3p) can't
be told apart and split their reads at random. Sum them using
`results/reference/mirbase/{mature,hairpin}_species_identical.tsv`, which maps each such
entry (`feature`) to a `merged_feature` name.
