# Demo run

A fixed public dataset that goes through the whole pipeline. Use it to see every step and every result before you have data of your own,
and to try a change of the pipeline or of the cluster on something known.

```bash
python3 workflow/scripts/setup_demo.py --list
python3 workflow/scripts/setup_demo.py \
    --project /scratch/project_XXXXXXX/miRNA_demo \
    --account project_XXXXXXX
```

The first command shows what would be downloaded. The second one makes the project folder as for any project, downloads the reads and the
references on the computer where you call it, so on a login node, checks them, and writes the sample sheet and the settings. It starts
nothing: it ends with the commands to go on with. If a download breaks, call it again with the same folder.

**In Snakekeeper**, the button **Demo** of this pipeline does all of this and starts the run when everything is there.

## The data

Small RNA from the ileum of four calves, from the European Nucleotide Archive (ENA), study
[PRJNA300273](https://www.ebi.ac.uk/ena/browser/view/PRJNA300273), which is
[GSE74394](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE74394) in GEO. In each calf, a part of the ileum was closed off by surgery
and divided into two compartments. One was infected with *Mycobacterium avium* subsp. *paratuberculosis* (MAP), which causes Johne's disease,
and the other one got only buffer. The tissue was taken one month later.

| Run | Sample | Name in GEO | Group | Reads | Bases |
|-----|--------|-------------|-------|-------|-------|
| [SRR2829352](https://www.ebi.ac.uk/ena/browser/view/SRR2829352) | control_1 | C1 | control | 1,830,610 | 91.5 Mb |
| [SRR2829353](https://www.ebi.ac.uk/ena/browser/view/SRR2829353) | control_2 | C2 | control | 901,881 | 45.1 Mb |
| [SRR2829354](https://www.ebi.ac.uk/ena/browser/view/SRR2829354) | control_3 | C3 | control | 1,885,526 | 94.3 Mb |
| [SRR2829355](https://www.ebi.ac.uk/ena/browser/view/SRR2829355) | control_4 | C4 | control | 1,628,604 | 81.4 Mb |
| [SRR2829347](https://www.ebi.ac.uk/ena/browser/view/SRR2829347) | infected_1 | M1 | infected | 1,411,091 | 70.6 Mb |
| [SRR2829348](https://www.ebi.ac.uk/ena/browser/view/SRR2829348) | infected_2 | M2 | infected | 980,787 | 49.0 Mb |
| [SRR2829349](https://www.ebi.ac.uk/ena/browser/view/SRR2829349) | infected_3 | M3 | infected | 3,172,164 | 158.6 Mb |
| [SRR2829350](https://www.ebi.ac.uk/ena/browser/view/SRR2829350) | infected_4 | M4 | infected | 1,685,827 | 84.3 Mb |

Illumina HiSeq 2000, 1 x 50 bases, one lane for each sample, libraries with the TruSeq Small RNA kit. The files are taken whole.

The study has five calves. The paper left calf 5 out of its comparison of the groups, so the demo leaves out C5 and M5 too. The study also has
messenger RNA of the same tissues, which this pipeline doesn't use.

These data were chosen because they are cattle, which the default references of the pipeline are for, because the kit is documented and its
adapter is still in the reads, and because whole samples are small.

The demo changes these settings:

| Setting | Value | Why |
|---------|-------|-----|
| `protocol` | `illumina` | The kit of the libraries |
| `novel_mirna.min_cover` | 4 | The number of samples that a new locus has to be seen in. The default is 10, and the demo has eight samples, so nothing would be left. Four is the size of a group |
| `references.genome`, `references.annotation` | Ensembl release 109 | The same assembly as the default, ARS-UCD1.2, with a newer annotation |
| `references.tRNA` | bosTau9 | The tRNA of the same assembly |

## Cite the data

If you show results of this demo, cite the data and not only the pipeline:

- The reads: European Nucleotide Archive, study PRJNA300273 (SRP065323, GEO GSE74394), runs SRR2829347 to SRR2829350 and SRR2829352 to
  SRR2829355. https://www.ebi.ac.uk/ena/browser/view/PRJNA300273
- The paper that reports them: Liang G, Malmuthuge N, Guan Y, Ren Y, Griebel PJ, Guan LL (2016). Altered microRNA expression and pre-mRNA
  splicing events reveal new mechanisms associated with early stage *Mycobacterium avium* subspecies *paratuberculosis* infection. Scientific
  Reports 6: 24964. https://doi.org/10.1038/srep24964
- The microRNAs, miRBase release 22.1: Kozomara A, Birgaoanu M, Griffiths-Jones S (2019). miRBase: from microRNA sequences to function. Nucleic
  Acids Research 47(D1): D155-D162. https://doi.org/10.1093/nar/gky1141
- The tRNA, GtRNAdb: Chan PP, Lowe TM (2016). GtRNAdb 2.0: an expanded database of transfer RNA genes identified in complete and draft genomes.
  Nucleic Acids Research 44(D1): D184-D189. https://doi.org/10.1093/nar/gkv1309

The genome and its annotation are ARS-UCD1.2 from Ensembl release 109, and PhiX is NC_001422.1 from NCBI. Data in ENA can be used without
restrictions, see https://www.ebi.ac.uk/ena/browser/about/data-reuse .

## What you need

- Nothing to install by hand but what every run needs: Snakemake, Apptainer, and a profile for your cluster. The demo brings all files that
  `config/features.yaml` names. The containers are downloaded at the first start.
- 1.2 GB of downloads: 0.4 GB of reads and 0.8 GB of references. The genome and the annotation are stored unpacked, with about 3 GB together.
- Roughly 100 GB of disk for the indexes and the results. This is an estimate and not measured.

The website of miRBase can be slow. If `mature.fa` or `hairpin.fa` fails, wait a few minutes and call the script again.

## Run it

The script prints the commands. The whole pipeline is `bash run_Snakebite-miRNA.sh`, and one module after the other works too, for example
`bash run_Snakebite-miRNA.sh reads`, then `reference`, `preprocess`, `decontaminate`, `align`, `novel_mirna`, `quantify` and `report`.

The counts of Bowtie on the microRNAs of cattle alone aren't part of any of these. Ask for them by the name of the file, one for each sample:

```bash
bash run_Snakebite-miRNA.sh results/quantify/bowtie/mature_species/infected_1_bowtie_mature_species_seqkit.txt
```

The steps for UMIs (`umi_tools`) don't run with these data, as the libraries have none.

## What to expect

The demo has not been run on a cluster yet, so there are no numbers of the pipeline to compare with. What follows is from the paper, and from
a simple count in the raw reads of five of the eight samples, made with a small script and not with the tools of the pipeline:

| Sample | Reads with the adapter | Shorter than 16 bases without it | Start like a cattle microRNA | tRNA | bta-miR-143 among the microRNAs |
|--------|------------------------|----------------------------------|------------------------------|------|---------------------------------|
| control_1 | 96.0% | 1.4% | 75.5% | 5.9% | 35.5% |
| control_2 | 95.6% | 1.3% | 76.1% | 7.2% | 32.3% |
| control_3 | 95.2% | 1.1% | 69.6% | 13.1% | 31.3% |
| control_4 | 96.0% | 1.0% | 76.1% | 7.8% | 42.5% |
| infected_1 | 95.0% | 0.9% | 71.4% | 13.1% | 38.1% |

A read counted for the adapter if it has the first 12 bases of it. The microRNAs and tRNA are shares of the reads with at least 16 bases left. A
microRNA was one whose first 16 bases in miRBase are the first 16 of the read, and tRNA what isn't a microRNA and starts or ends with 16 bases
of a tRNA. The pipeline aligns the reads instead, and takes tRNA out first, so its numbers will differ. But these should be the same:

- Nearly all reads have the adapter, and few are too short after the trimming. If not, look at `protocol`.
- bta-miR-143 is the most frequent microRNA, followed by bta-miR-192 and bta-miR-10b. The paper has bta-miR-143 first too.
- Most reads are 21 or 22 bases long after the trimming. The paper reports 59% of the reads for these two lengths.
- A little PhiX is in the reads, below 1%.

`results/quantify/star/mirbase/<sample>_star_mature_species.txt` is the table to look at first, and `Rreports/` gets one PDF for each module.

The pipeline makes no test between the groups. The groups in the sample sheet are there for your own. The paper compared the
two compartments of each calf with edgeR and reports 14 microRNAs, among them more bta-miR-146b, bta-miR-196b and bta-miR-133b, and less
bta-miR-105a, bta-miR-433 and bta-miR-137 in the infected tissue. For the same test, compare within the calves: control_1 with infected_1 and so on.
That the numbers of the samples are those of the calves is how we read their names, GEO doesn't say it.

## Limits

0.9 to 3.2 million reads per sample are few for small RNA, so rare microRNAs have counts near zero. Four calves show only strong differences.
The candidates for new microRNAs are places with coverage, and most of them will be parts of other RNA. Each sample has one lane, so the joining of
lanes has nothing to join.
