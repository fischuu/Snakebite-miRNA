"""The functions of this pipeline's own rules"""
import contextlib
import io
import re
import types
import unittest
from pathlib import Path

import pandas as pd
from pipeline import rules, wildcards

SAMPLES = pd.DataFrame([("cow", "L1", "cow_L1.fq"), ("cow", "L2", "cow_L2.fq"), ("bull", "L1", "bull.fq")], columns=["sample_id", "library_id", "read1"])
cow = wildcards(sample_id="cow", library_id="L2")


class Helpers(unittest.TestCase):
    def test_memory_doubles(self):
        memory = rules("helpers/__functions__.smk").double_ram(4)
        self.assertEqual([memory(None, attempt) for attempt in (1, 2, 3)], [4096, 8192, 16384])

    def test_attempt(self):
        self.assertEqual(rules("helpers/__functions__.smk").get_attempt(None, 2), 2)


class Reads(unittest.TestCase):
    def setUp(self):
        self.f = rules("reads/__functions__.smk", samples=SAMPLES, TRIMMED=Path("trimmed"))

    def test_file_of_one_library(self):
        self.assertEqual(self.f._reads_sample_row(cow)["read1"], "cow_L2.fq")
        self.assertEqual(self.f.get_raw_read1(cow), "cow_L2.fq")

    def test_a_lane_that_is_not_in_the_sheet_or_twice(self):
        with self.assertRaisesRegex(ValueError, "found 0"):
            self.f.get_raw_read1(wildcards(sample_id="bull", library_id="L2"))
        self.f.samples = pd.concat([SAMPLES, SAMPLES])
        with self.assertRaisesRegex(ValueError, "found 2"):
            self.f.get_raw_read1(cow)

    def test_all_lanes_of_one_sample(self):
        self.assertEqual(self.f.get_concatenation_inputs(cow), ["trimmed/cow.L1_trimmed.fastq.gz", "trimmed/cow.L2_trimmed.fastq.gz"])


class SampleSheet(unittest.TestCase):
    def validate(self, *rows):
        rules("Snakefile", pd=pd).validate_samples(pd.DataFrame(rows, columns=["sample_id", "library_id", "read1"]), "x.tsv")

    def test_a_correct_sheet(self):
        self.validate(["cow", "L1", "a"], ["cow", "L2", "b"], ["bull", "L1", "c"], ["calf", "L1", None], ["ox", "L1", None])

    def test_the_same_lane_twice(self):
        with self.assertRaisesRegex(ValueError, r"(?s)Invalid sample sheet x\.tsv.*Duplicate \(sample_id, library_id\).*cow"):
            self.validate(["cow", "S14", "a"], ["cow", "S14", "b"])

    def test_names_that_break_a_command(self):
        for sample, library in (("cow 1", "L1"), ("cow", "L/1"), ("-cow", "L1"), (".cow", "L1"), ("cow;1", "L1")):
            with self.assertRaisesRegex(ValueError, "other characters than letters, digits"):
                self.validate([sample, library, "a"])
        self.validate(["Cow_1-b.2", "L001.x", "a"])

    def test_a_row_without_a_name(self):
        with self.assertRaisesRegex(ValueError, "Rows without sample_id or library_id"):
            self.validate(["cow", None, "a"], ["cow", "L2", "b"])

    def test_the_same_file_twice_also_spelled_differently(self):
        for again in ("r/a", "r/./a"):
            with self.assertRaisesRegex(ValueError, "same read1 file"):
                self.validate(["cow", "L1", "r/a"], ["bull", "L1", again])


class Protocol(unittest.TestCase):
    """The expected sequences are from the documents of the kits: the read after the insert of a small RNA"""
    RA3 = "TGGAATTCTCGGGTGCCAAGG"

    def setUp(self):
        self.f = rules("Snakefile", take=("PROTOCOL_PRESETS", "UMI_PATTERNS"), pd=pd)

    def apply(self, protocol, **cutadapt):
        params = {"protocol": protocol, "preprocess": {"cutadapt": {"adapter5p": "", "adapter3p": "", "fiveprimetrim": 0, "threeprimetrim": 0, "min_length": 16, **cutadapt}}}
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            name = self.f.apply_protocol(params, "params.yaml")
        return name, params["preprocess"]["cutadapt"], out.getvalue()

    def test_what_each_kit_gets(self):
        for protocol, adapter, ends in (("illumina", self.RA3, 0), ("nextflex", self.RA3, 4), ("nextflex_v4", self.RA3, 0),
                                        ("qiagen", "AACTGTAGGCACCATCAAT", 0), ("lexogen", self.RA3 + "AACTCCAGTCAC", 0)):
            name, cutadapt, printed = self.apply(protocol)
            self.assertEqual((name, printed), (protocol, ""))
            self.assertEqual(cutadapt, {"adapter5p": "", "adapter3p": adapter, "fiveprimetrim": ends, "threeprimetrim": ends, "min_length": 16})

    def test_no_kit_leaves_the_own_settings(self):
        for nothing in ("", None, "  "):
            name, cutadapt, _ = self.apply(nothing, adapter3p="ACGT", fiveprimetrim=2)
            self.assertEqual((name, cutadapt["adapter3p"], cutadapt["fiveprimetrim"]), ("", "ACGT", 2))

    def test_spelling_and_a_setting_that_is_replaced(self):
        name, cutadapt, printed = self.apply(" QIAGEN ", adapter3p="ACGT")
        self.assertEqual((name, cutadapt["adapter3p"]), ("qiagen", "AACTGTAGGCACCATCAAT"))
        self.assertRegex(printed, "overrides preprocess.cutadapt.adapter3p: 'ACGT'")

    def test_an_unknown_kit(self):
        with self.assertRaisesRegex(ValueError, "Unknown protocol 'qiaseq' in params.yaml.*'qiagen'"):
            self.apply("qiaseq")


class Umis(unittest.TestCase):
    def setUp(self):
        self.f = rules("Snakefile", take=("PROTOCOL_PRESETS", "UMI_PATTERNS"), pd=pd)

    def settings(self, protocol="qiagen", image="docker://x", extract=None, dedup=None):
        return self.f.umi_settings({"preprocess": {"umi_tools": extract} if extract else {}, "align": {"umi_tools": dedup} if dedup else {}}, protocol, "params.yaml", image)

    def test_a_project_without_these_settings(self):
        umi = self.settings(protocol="", image=None)
        self.assertEqual((umi["extract"], umi["dedup"], umi["method"]), (False, False, "directional"))

    def test_settings_of_the_project(self):
        umi = self.settings(protocol="", extract={"extract": True, "bc_pattern": "(?P<umi_1>.{4}).+"}, dedup={"dedup": True, "method": "unique"})
        self.assertEqual(umi, {"extract": True, "bc_pattern": "(?P<umi_1>.{4}).+", "dedup": True, "method": "unique"})

    def test_the_pattern_of_qiaseq(self):
        """Insert, adapter, UMI of 12 bases, and the adapter of Illumina. re has no {s<=2}, which allows two wrong bases, so it's taken out"""
        pattern = self.settings(extract={"extract": True, "bc_pattern": ""})["bc_pattern"]
        self.assertIn("{s<=2}", pattern)
        insert, umi = "TGAGGTAGTAGGTTGTATAGTT", "ACGTACGTTGCA"
        found = re.fullmatch(pattern.replace("{s<=2}", ""), insert + "AACTGTAGGCACCATCAAT" + umi + "AGATCGGAAG")
        self.assertEqual((found["umi_1"], found.start("discard_1"), found["discard_2"]), (umi, len(insert), "AGATCGGAAG"))

    def test_settings_that_do_not_fit(self):
        with self.assertRaisesRegex(ValueError, "'illumina' has no default UMI pattern"):
            self.settings(protocol="illumina", extract={"extract": True})
        with self.assertRaisesRegex(ValueError, "dedup needs the UMIs"):
            self.settings(dedup={"dedup": True})
        with self.assertRaisesRegex(ValueError, "has no umi_tools"):
            self.settings(image=None, extract={"extract": True})

    def test_is_there_anything_that_cuts_an_adapter(self):
        def nothing(three, five, extract):
            return self.f.no_adapter({"preprocess": {"cutadapt": {"adapter3p": three, "adapter5p": five}}}, {"extract": extract})
        self.assertIs(nothing("", "", False), True)
        for settings in (("ACGT", "", False), ("", "ACGT", False), ("", "", True)):
            self.assertFalse(nothing(*settings))


class Preprocess(unittest.TestCase):
    def input(self, umi=False, no_adapter=False, **cutadapt):
        return rules("preprocess/__functions__.smk", UMI={"extract": umi}, NO_ADAPTER=no_adapter, UMI_EXTRACTED=Path("umi"), config={"params-file": "params.yaml"},
                     params={"preprocess": {"cutadapt": cutadapt}}, get_raw_read1=lambda w: f"{w.sample_id}_{w.library_id}.fq").get_cutadapt_input(cow)

    def test_raw_reads_or_those_without_umi(self):
        self.assertEqual(self.input(), "cow_L2.fq")
        self.assertEqual(self.input(umi=True), "umi/cow.L2_umi.fastq.gz")

    def test_no_adapter_stops_unless_it_is_wanted(self):
        for cutadapt in ({}, {"allow_no_adapter": False}):
            with self.assertRaisesRegex(ValueError, "No adapter trimming configured.*params.yaml"):
                self.input(no_adapter=True, **cutadapt)
        self.assertEqual(self.input(no_adapter=True, allow_no_adapter=True), "cow_L2.fq")


class Align(unittest.TestCase):
    def functions(self, dedup):
        named = types.SimpleNamespace(align__star__genome=types.SimpleNamespace(output=types.SimpleNamespace(bam=Path("star/{sample_id}.bam"))))
        return rules("align/__functions__.smk", take=("UMI_DEDUP_SOURCES",), rules=named, UMI={"dedup": dedup}, UMI_DEDUPLICATED=Path("dedup"))

    def test_alignment_that_is_deduplicated(self):
        self.assertEqual(self.functions(True).get_umi_dedup_input(wildcards(alignment="star_genome", sample_id="cow")), "star/cow.bam")

    def test_alignment_that_is_counted(self):
        self.assertEqual(self.functions(False).dedup_or("star_genome", "star/{sample_id}.bam"), "star/{sample_id}.bam")
        f = self.functions(True)
        self.assertEqual(f.dedup_or("star_genome", "x"), Path("dedup/star_genome/{sample_id}_dedup.bam"))
        self.assertEqual(f.dedup_or("star_genome", "x", index=True), Path("dedup/star_genome/{sample_id}_dedup.bam.bai"))


if __name__ == "__main__":
    unittest.main()
