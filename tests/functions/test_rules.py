"""The functions of this pipeline's own rules"""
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

    def test_all_lanes_of_one_sample(self):
        self.assertEqual(self.f.get_concatenation_inputs(cow), ["trimmed/cow.L1_trimmed.fastq.gz", "trimmed/cow.L2_trimmed.fastq.gz"])


if __name__ == "__main__":
    unittest.main()
