# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

A Snakemake pipeline for small RNA-seq / miRNA-seq analysis (Luke, Natural Resources
Institute Finland): adapter trimming, tRNA/PhiX decontamination, alignment against
species-filtered miRBase mature/hairpin references and the host reference genome (Bowtie
and STAR), miRNA and gene-level quantification, and novel-miRNA locus prediction from
per-sample genome coverage. It follows the same module/escalation/docker/report
architecture as `Snakebite-Holoruminant-MetaG` (a sibling pipeline in the same "Snakebite"
family) — that repo's `CLAUDE.md` is a useful cross-reference for the shared conventions.
It runs on HPC (SLURM) with every tool delivered as a Singularity/Apptainer container.

## Part of Snakepit

This repository is one part of Snakepit: the Snakebite pipelines, Snakekeeper, Snakenest and the website snakep.it. A change here can need
changes in the others. The guidelines for all parts are in the repository `Snakebite-standard`, which belongs next to this one:

| In `../Snakebite-standard/` | Is |
|---|---|
| `CHANGE_MAP.md` | What else changes when something changes. Read it before you change something that others could notice |
| `skill/references/` | The written rules of the pipelines: layout, rules, configuration, checks |
| `python3 check.py --fast` | Looks whether all parts still fit together. Run it after such a change |
| `python3 sync.py` | Carries code that the pipelines share, with Snakebite-Holoruminant-MetaG as the reference. Don't copy it by hand |

If it isn't there, clone it next to this repository. If you have no access to it, say in the description of your change which shared files you touched.

## Running the pipeline

There is no build step. All "development" happens by editing `.smk` rule files and dry-running
Snakemake. The tests are in `tests/`, see `tests/README.md`.

**Every function has a test.** After changing or adding one, run `python3 tests/functions/run.py --prove` (needs pandas) and
`Rscript tests/functions/run.R --prove`, and see
`tests/functions/README.md` for how to write a test. After changing a script for miRBase in `workflow/scripts/`, run
`bash tests/mirbase/run_test.sh` (needs SAMtools).

The pipeline is invoked through the wrapper script, never by calling `snakemake` directly:

```bash
bash run_Snakebite-miRNA.sh <module_or_rule> [snakemake args...]

# dry run (always do this first when editing rules)
bash run_Snakebite-miRNA.sh <module_or_rule> -np
```

The wrapper hardcodes `projectFolder`/`configFile` paths at the top and calls `snakemake`
with `--use-singularity`, a SLURM `--profile`, and `--restart-times 0 --retries 0` (retry/
escalation is instead handled per-rule, see "Resource escalation" below). This is a
*project* wrapper — copy it into each deployment and point it at that project's paths.

Modules (top-level rules in `rule all`): `reads`, `reference`, `preprocess`,
`decontaminate`, `align`, `novel_mirna`, `quantify`. Each module can be run as a whole or as
a single tool within it using `<module>__<tool>` naming, e.g.:

```bash
bash run_Snakebite-miRNA.sh align__star__mature
bash run_Snakebite-miRNA.sh novel_mirna
```

Running a submodule automatically triggers its upstream dependencies. A `report_<module>`
target exists for every module and renders that module's PDF report.

## Architecture

### Config-file driven, not code-driven

Everything a user needs to change lives in `config/`, loaded once at the top of
`workflow/Snakefile`:

- `config/config.yaml` — paths to the other config files, `pipeline_folder`, temp-storage
  fallback chain, and `resource_sets` (named SLURM resource profiles: `small`, `medium`,
  `medium_nvme`, `large`, `large_nvme`, `highmem`, `longrun`, `highmem_longrun`,
  `full_node` — shared tier names with Snakebite-Holoruminant-MetaG, though this pipeline
  doesn't need every tier yet).
- `config/features.yaml` — paths to the tRNA/PhiX/mature/hairpin/genome references and the
  genome annotation.
- `config/params.yaml` — species identifier (`params["species_id"]`, used to filter
  mature.fa/hairpin.fa down to one species), the adapter-trimming protocol preset
  (`illumina`/`nextflex`/`nextflex_v4`/`qiagen`/`lexogen`, applied in `workflow/Snakefile`
  by overwriting `params["preprocess"]["cutadapt"]` — leave `protocol` empty to configure
  cutadapt yourself), the optional UMI switches (`preprocess.umi_tools.extract`,
  `align.umi_tools.dedup`), and every other tool parameter. See "Adapter presets and UMIs"
  below.
- `config/escalation.yaml` — per-rule ordered list of `resource_sets` to escalate through
  on retry, keyed by full rule name. Rules not listed default to
  `["small", "medium", "large"]` (`get_escalation_order` in
  `workflow/rules/helpers/__functions__.smk`).
- `config/samples.tsv` — sample sheet: `sample_id`, `library_id` (one row per sequencing
  lane), `read1`, and `group`/`de_group` (merges what used to be two separate files,
  `sampleSheet.tsv` and `sampleInfo.tsv`, in the pre-rewrite pipeline).
- `config/.docker.yml` — one container image per tool (not per module — this pipeline mixes
  several distinct tools per module, e.g. `align` uses both `bowtie` and `star` and
  `samtools`).
- `config/profiles/<cluster>/config.yaml` — SLURM executor profile; copy `Roihu/` for a new
  cluster. The default `resource_sets` are for CSC's Roihu, where `--gres=nvme` exists only on
  hugemem, so `nvme` stays empty and the local disk is `$TMPDIR`.

`workflow/Snakefile` parses `samples.tsv` into `SAMPLES` (unique `sample_id`s) and
`SAMPLE_LIBRARY` (`(sample_id, library_id)` pairs) globals used throughout the rule files.
`validate_samples()` runs first and rejects names with other characters than letters, digits,
`.`, `_` and `-`, rows without a name, duplicate `(sample_id, library_id)` pairs or
duplicate `read1` paths: every per-lane output is keyed on that pair, so a duplicate would
otherwise silently trim one lane and concatenate it once per row.

### Module layout under `workflow/rules/`

Each module is a directory with `__main__.smk` (includes the module's rule files and
defines the aggregate `rule <module>:`), `__functions__.smk` (module-local wildcard/lookup
helpers), and one `.smk` file per tool. `workflow/Snakefile` includes modules in pipeline
order: `helpers` → `reads` → `reference` → `preprocess` → `decontaminate` → `align` →
`novel_mirna` → `quantify` → `report`. `novel_mirna` is included *before* `quantify` even
though it conceptually comes after alignment, because `quantify__bedtools__novel_mirna`
needs `novel_mirna`'s predicted-loci BED file as an input.

`workflow/rules/folders.smk` centralizes every output-path constant (`MATURE_STAR`,
`TRNA`, `MPILEUP`, etc., all `pathlib.Path` objects under `results/<module>/<tool>/...`) —
check here first when tracing where a rule's output goes. This mirrors
Snakebite-Holoruminant-MetaG's output-folder convention exactly: every module gets its own
`results/<module>/` root, each tool/reference within that module gets its own subfolder
(e.g. `results/align/bowtie/mature/`, `results/quantify/star/mirbase/`), and a rule's
`log:`/`benchmark:` files live *inside* that same tool folder (benchmarks under a further
`benchmark/` subfolder) rather than in a separate top-level tree. The only exceptions are
the Bowtie index rules for the externally-supplied tRNA/PhiX/genome references
(`reference/bowtie_index.smk`): `bowtie-build` writes the index alongside its input FASTA,
which lives outside `results/` (wherever `config/features.yaml` points), so those three
rules keep flat `logs/reference/...` / `benchmark/reference/...` log and benchmark paths.

### The read-processing chain

Reads flow through the modules in a specific, mostly-linear chain (see
`workflow/rules/align/star.smk` and `bowtie.smk` for the exact wiring):

```
raw lane (read1) -> [preprocess__umi_tools__extract] (per lane, only with preprocess.umi_tools.extract)
                  -> preprocess__cutadapt (per lane)
                  -> preprocess__concatenate (lanes -> one FASTQ per sample)
                  -> decontaminate__bowtie__trna    (tRNA-unmapped reads continue)
                  -> decontaminate__bowtie__phix    (PhiX-unmapped reads continue)
                  -> align__bowtie__mature -> align__bowtie__hairpin -> align__bowtie__genome (kept, not a default target)
                  -> align__star__mature        (parallel branch off PhiX-unmapped)
                  -> align__star__mature_species -> align__star__hairpin_species -> align__star__genome
                  -> align__star__hairpin       (parallel branch off PhiX-unmapped, feeds mirbase quantification only)
```

The STAR `mature`/`hairpin` branches and the `mature_species` -> `hairpin_species` ->
`genome` chain are **both** rooted at PhiX-unmapped reads but are otherwise independent —
don't assume `align__star__hairpin`'s output feeds `align__star__genome`; it doesn't. Only
the `_species` branch does.

With `align.umi_tools.dedup` on, `align__umi_tools__dedup` sits between each aligner BAM
and the steps that count or pile up reads from it (see below); the chain itself is
unchanged.

### Adapter presets and UMIs

`PROTOCOL_PRESETS` in `workflow/Snakefile` maps `protocol` to cutadapt's adapter5p/
adapter3p/fiveprimetrim/threeprimetrim, and `apply_protocol()` overwrites those keys of
`params["preprocess"]["cutadapt"]` before any rule file is included. Rule files read
`params` at parse time, so presets can't be applied later. An unknown `protocol` raises at
startup. The sequences were checked against the kit documentation. A few details are easy
to get wrong:
- `nextflex` means v2/v3 (4 random bases trimmed from each end). v4 has no random bases,
  hence the separate `nextflex_v4`.
- The Lexogen read-through continues `...CCAAGG` with `AACTCCAGTCAC` (the i7 primer), not `C`.
- QIAseq read 1 starts at the insert, so no preset trims a 5' adapter. The pre-rewrite
  pipeline's qiagen `adapter5p` would only have clipped real bases.

When protocol and both adapters are empty, parsing prints a warning. `get_cutadapt_input`
(`preprocess/__functions__.smk`) then raises as soon as the DAG needs a cutadapt job,
unless `allow_no_adapter` is set. So `reads` still runs (e.g. to check raw FastQC before
choosing a protocol), but a full run fails in the dry run. Before this check, such a run
silently copied untrimmed reads, and the end-to-end Bowtie alignments failed.

UMIs: only `qiagen` has a default pattern (`UMI_PATTERNS`). `umi_settings()` makes the global
`UMI` (`extract`, `bc_pattern`, `dedup`, `method`), which the rules read instead of `params`. It
fills in what is missing, as the `params.yaml` and `.docker.yml` of an older project have no
`umi_tools`.
- `preprocess__umi_tools__extract` runs on each raw lane before cutadapt. It moves the
  12 nt UMI into the read name and drops the adapter, the UMI and everything after them.
  Reads without a match are dropped. The regex is anchored on the adapter, so nothing may
  trim the adapter before extraction. Cutadapt skips its `-a` step in this mode, because a
  second pass would only clip spurious partial matches off real inserts.
- `align__umi_tools__dedup` is one generic rule over an `{alignment}` wildcard
  (`UMI_DEDUP_SOURCES` in `align/__functions__.smk`). Count and coverage steps get their
  BAM through `dedup_or()`, which returns the deduplicated copy only when dedup is on.
  Flagstats, the unmapped-FASTQ chaining between alignment steps and soft-clip extraction
  always read the raw aligner BAMs.
- Known limitation: umi_tools deduplicates each alignment record on its own, so
  duplicates of a multimapped read can survive at different loci. In the heavily
  multimapped miRBase alignments (all-species `mature`/`hairpin`), counts are therefore
  only partly deduplicated.
- Unmapped reads aren't written to deduplicated BAMs, so the `*` line of the miRBase count
  files is missing in dedup mode.

### miRBase FASTA files

`reference__mirdb__prepare` writes every record with its sequence on one line
(`workflow/scripts/reference/linearise_fasta.sh`) and filters by species on whole records: the name
has to start with `<species_id>-`. Don't go back to `grep -A 1`. miRBase wraps the sequences of
`hairpin.fa`, so that cut long hairpins after 70 bases and lost the 3' arm of many.

### miRBase quantification is strand-aware

miRBase mature/hairpin entries are single-stranded and small-RNA libraries are
sense-stranded, but STAR (unlike Bowtie) cannot be restricted to the forward strand. So
`quantify__samtools__mirbase_star` never counts a read on an antisense (0x10) hit:
`workflow/scripts/quantify/count_forward_strand.sh` groups records by read name and takes
the forward primary, else the best-AS forward secondary. Don't "simplify" this to
`samtools view -F 272`. With `--outMultimapperOrder Random`, a read that matches one
entry and the reverse complement of another (bta-let-7b-5p / bta-miR-3596-3p) gets an
antisense primary half the time, and `-F 272` would drop it instead of reassigning it.
Bowtie's miRBase alignments use `--norc` instead, because `seqkit bam -C` counts from the
BAM index and can't filter by strand. Genome and tRNA/PhiX alignments stay double-stranded.
Entries with identical sequences can't be separated by any aligner;
`reference__mirdb__identical_sequences` lists them for merging downstream.

### Resource escalation (retry-with-bigger-resources)

Identical mechanism to Snakebite-Holoruminant-MetaG: every rule uses
`esc(key, rule_name)` / `esc_val(key, rule_name)` (from
`workflow/rules/helpers/__functions__.smk`) instead of hardcoding `resources:`/`threads:`.
Retries are set in one place only, the loop at the bottom of `workflow/Snakefile`: one attempt
per resource set, so a rule with a single entry in `escalation.yaml` isn't retried. Don't put
`retries:` on a rule. A SLURM job runs its own Snakemake on the same Snakefile, and with a
rule-level `retries:` that inner Snakemake can rerun a failed command inside the same job, with the
numbers of a resource set the job doesn't have. That's why the loop sets `restart_times` to 0
when `workflow.remote_exec` is true. `tests/escalation/run_test.sh` tests this on real SLURM.
Follow the existing pattern when adding a new rule, and add an entry to `escalation.yaml` if it
needs more than the default 3-tier escalation, or a single entry to disable retries.

### Temporary storage

Only `quantify__samtools__mirbase_star` reads `nvme_storage` and `tmp_storage`, for `sort -T` in
`count_forward_strand.sh`. It takes the first writable folder of those two and `tmp/` of the
project, and it reads them inside `set +u`, as they can be unset variables. `$TMPDIR` has 20 GiB
in Roihu's `small`, and the rule has a single resource set, so a full disk wouldn't get a retry. To
use the project's `tmp/` instead, set both to `""`. No rule reads `shm_storage`.

### Report module

`workflow/scripts/R/report_helpers.R` holds shared runtime/resource-allocation helpers and
tool-output parsers, sourced by every per-module `.Rmd` in the same folder. Benchmark files
live nested under each module's `results/<module>/...` tree (see above) — identical
mechanism to Snakebite-Holoruminant-MetaG: `discover_benchmarks(project_folder, module)`
recursively globs `results/<module>/**/*.tsv` filtered to paths containing `benchmark`, and
`benchmark_label()` derives a display label from the file's position in that tree (the
`<tool>` path segment, e.g. `results/align/star/mature/benchmark/star.Sample1.tsv` ->
`"mature"`; a `<tool>/<wildcard>/benchmark_<step>.tsv` layout would instead distinguish
sub-steps as `"<tool>: <step>"`, though no rule in this pipeline currently needs that).
Rendered PDF reports themselves (`Rreports/<module>.pdf` etc., via `PIPELINE_REPORT` in
`folders.smk`) are a separate, un-nested convention — same as Holoruminant's `Rreports/`.

### Demo

`demo/` is the demo of the pipeline: a fixed public dataset that goes through all of it. `demo/files.tsv` has
the files with their addresses and checksums, `demo/samples.tsv` the sample sheet, `demo/settings.tsv` the
settings that differ from `config/`, and `demo/README.md` what the data are and how to cite them.
`workflow/scripts/setup_demo.py` makes a project from it on a login node. It is no rule, as compute nodes may
have no network. The script and `tests/functions/test_demo.py` are MetaG's. If a setting or a column of the
sample sheet gets another name, change the demo too: the test sets up a project with it.

### Version string

The pipeline version shown in logs is parsed out of the `CHANGELOG` file at Snakemake
startup (`get_version_from_changelog()` in `workflow/Snakefile`), matching a
`Version X.Y.*:` header followed by a leading patch number — bump `CHANGELOG`, not a
separate version constant, when releasing.
