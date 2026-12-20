# Tests

Checks to run when you change the pipeline. They need no data or databases, and only one needs a real tool.

| Test | What it proves | How long |
|------|----------------|----------|
| `functions/run.py --prove`, `functions/run.R --prove` | Every function of the pipeline does what it should, and a test notices if one does nothing. See `functions/README.md`. Needs only Python with pandas, and R with the packages of the reports | Seconds |
| `mirbase/run_test.sh` | The scripts for miRBase count a read once and on the right strand, keep whole hairpins of one species, and find entries with the same sequence. Needs SAMtools, or a container that has it | A second |
| `escalation/run_test.sh` | A failed job escalates to a bigger SLURM job, with one attempt per resource set and no retry inside a job. Needs Docker | About 5 minutes |
| `resources/check_resource_sets.py` | The resource sets of `config/config.yaml` fit the partitions of CSC's Roihu, and every set in `config/escalation.yaml` exists. Needs only Python with PyYAML | A second |

The escalation test uses the one-node SLURM cluster in `minicluster/`, the same as in Snakebite-MetaFungi and in the book
of Snakebite-Holoruminant-MetaG. `IMAGE=<image> bash tests/escalation/run_test.sh` uses an image you built already, for
example with another version of Snakemake.
