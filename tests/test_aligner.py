import unittest
from aligner import needleman_wunsch


class TestNeedlemanWunsch(unittest.TestCase):
    def test_identical_sequences(self):
        a1, a2, score, _ = needleman_wunsch("ACGT", "ACGT", match=1, mismatch=-1, gap=-2)
        self.assertEqual(a1, "ACGT")
        self.assertEqual(a2, "ACGT")
        self.assertEqual(score, 4)

    def test_single_gap(self):
        a1, a2, score, _ = needleman_wunsch("ACGT", "AGT", match=1, mismatch=-1, gap=-2)
        self.assertEqual(len(a1), len(a2))
        self.assertEqual(score, 1)


if __name__ == "__main__":
    unittest.main()
