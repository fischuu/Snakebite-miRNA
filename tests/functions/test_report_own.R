# The functions of this pipeline's reports. They are its own, and older than those of Snakebite-Holoruminant-MetaG

benchmark <- function(name, seconds, memory) write(name, c("s\th:m:s\tmax_rss", paste(seconds, "0:00:00", memory, sep = "\t")))

# Two jobs of bowtie and one of samtools
runs <- function() {
  write("config/config.yaml", c("resource_sets:", "  small: {runtime: 30, mem_mb: 8192}", "  large: {runtime: 600, mem_mb: 102400}"))
  write("config/escalation.yaml", c("align__bowtie__mature: large", "align__samtools__flagstat: large"))
  benchmark("results/align/bowtie/benchmark/a.tsv", 100, 1024)
  benchmark("results/align/bowtie/benchmark/b.tsv", 3600, 99000)
  benchmark("results/align/other/benchmark/a.tsv", 10, 100)
  write("results/align/other/counts.tsv", "x\ty")
  discover_benchmarks(project_folder, "align")
}

test("benchmarks of a module", {
  found <- runs()
  equal(list(sort(found$rule), sum(found$s)), list(c("bowtie", "bowtie", "other"), 3710))
  equal(nrow(discover_benchmarks(project_folder, "reads")), 0)
  equal(names(empty_benchmark_table())[c(1, 3, 11)], c("s", "max_rss", "rule"))
})

test("names of the rules", {
  label <- function(path) benchmark_label("r/align", file.path("r/align", path))
  equal(c(label("bowtie/benchmark/a.tsv"), label("benchmark/a.tsv"), label("star/cow/benchmark_index.tsv"), label("a.tsv")), c("bowtie", "align", "star: index", "a.tsv"))
})

test("run times", {
  equal(format_hms(c(3661, NA, 59)), c("01:01:01", "00:00:00", "00:00:59"))
  found <- summarise_runtime(runs())
  equal(unlist(found[1, ]), c("bowtie", "2", "01:01:40", "00:30:50", "01:00:00", "96.68"))
  equal(nrow(summarise_runtime(empty_benchmark_table())), 0)
  contains(runtime_table(runs(), "Time_of"), "Time\\_of", "01:01:40", "Peak RAM")
  contains(printed(runtime_table(empty_benchmark_table())), "No benchmark data")
  equal(sort(runtime_plot(runs())$data$total_s), c(10, 3700))
})

test("resource sets of the rules", {
  found <- runs()
  config <- load_resource_config(project_folder)
  equal(config$resource_sets$small$mem_mb, 8192)
  equal(match_escalation_key("bowtie_mature", "align", config$escalation), "align__bowtie__mature")
  equal(c(match_escalation_key("a", "align", config$escalation), match_escalation_key("bowtie", "reads", config$escalation)), c(NA_character_, NA_character_))
  table <- resource_allocation_table(found, "align", project_folder, "Used_up")
  contains(table, "Used\\_up", "near limit", "over-provisioned")
  contains(printed(resource_allocation_table(empty_benchmark_table(), "align", project_folder)), "No benchmark data")
})

test("tables", {
  equal(escape_latex("a_b & 5%"), "a\\_b \\& 5\\%")
  equal(safe_read_tsv(write("t.tsv", c("a", "1")))$a, 1)
  equal(list(nrow(safe_read_tsv(p <- file.path(project_folder, "nowhere"))), nrow(safe_read_tsv(NA))), list(0, 0))
  contains(preview_table(data.frame(x = c("one", "two")), n = 1, caption = "A_b"), "one", "A\\_b")
  contains(printed(preview_table(data.frame())), "No data available")
})

test("FastQC", {
  found <- parse_fastqc_zip(zip_of("a_fastqc.zip", "a/fastqc_data.txt", c("##FastQC\t1", ">>Basic Statistics\tpass", "#Measure\tValue", "Total Sequences\t4", "%GC\t40", ">>END_MODULE")))
  equal(list(found[["Total Sequences"]], found[["%GC"]], found$sample), list("4", "40", "a_fastqc.zip"))
  equal(nrow(parse_fastqc_zip("nowhere.zip")), 0)
})

test("samtools flagstat", {
  write("f/cow.txt", c("110 + 0 in total (QC-passed reads + QC-failed reads)", "90 + 0 mapped (81.82% : N/A)"))
  equal(unlist(parse_flagstat(file.path(project_folder, "f/cow.txt"))), c(110, 90, 81.82))
  found <- collect_flagstats(project_folder, "f/%s.txt", c("cow", "absent"))
  equal(list(found$sample_id, found$mapped_reads), list("cow", 90))
  equal(nrow(collect_flagstats(project_folder, "f/%s.txt", "absent")), 0)
})

test("counts", {
  equal(parse_seqkit_bam_count(write("c.tsv", c("mir-1\t5", "mir-2\t7")))$X2, c(5, 7))
  path <- write("fc.txt", "x")
  write("fc.txt.summary", c("Status\tcow.bam", "Assigned\t5", "Unassigned_Unmapped\t7"))
  found <- parse_featurecounts_summary(path)
  equal(list(names(found), found$count), list(c("status", "count"), c(5, 7)))
  found <- parse_mirdb_stats(write("m", c("4", "3", "2", "1")))
  equal(list(found$reference[[3]], found$n_sequences), list("hairpin.fa", c(4, 3, 2, 1)))
  equal(nrow(parse_mirdb_stats("nowhere")), 0)
})
