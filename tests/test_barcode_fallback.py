"""Regression checks for the legacy Python barcode extraction and correction path."""

import unittest
from itertools import permutations
from types import SimpleNamespace

import utils


BC5 = "TTACTGCCTT" + "CCTTCC" + "TAACAGCCAA"  # overlapping anchors at 6 and 10
BC3 = "TTGGCTGTTA" + "GCTACC" + "ATGAGCTACC"  # anchors at -16 and -6
UMI5 = "TGCTG" + "CGAACGTGTA"
UMI3 = "CGAACGTGTA" + "AGATC"


def extract(seq, *, three_prime=False, qual=None):
    read = utils.read_tuple("r", seq, qual or "I" * len(seq))
    fields = [[] for _ in range(9 if three_prime else 6)]
    if three_prime:
        utils.get_3p_features(read, *fields, "GCTACC", "AGATC")
    else:
        utils.get_5p_features(read, *fields, "CCTTCC", "TGCTG")
    return tuple(field[0] for field in fields[1:6])


class BarcodeFallbackTests(unittest.TestCase):
    def test_shifted_5p_uses_the_same_window_for_base_quality_and_umi(self):
        barcode = "TAACAGCCAA" + "CCTTCC" + "CTAAGAGTCC"
        seq = "A" + barcode + UMI5
        qual = "!" + "I" * 25 + "$" + "I" * 15
        self.assertEqual(extract(seq, qual=qual), (barcode, 11, 3, UMI5, 27))
        self.assertEqual(extract("A" + barcode + "T" * 15), (barcode, 11, 40, "T" * 15, None))
        self.assertEqual(extract(seq[:26]), (seq[:26], 11, 40, "", None))

    def test_only_complete_window_beats_partial_anchor_even_without_umi(self):
        self.assertEqual(extract(BC5)[:2], (BC5, 10))
        self.assertEqual(extract(BC3, three_prime=True)[:2], (BC3, -16))

    def test_supported_partial_5p_beats_unsupported_complete_window(self):
        barcode = "TAACAGCCAACCTTCCTTCCACTACA"
        umi = "TGCTGACTGTCGCAT"
        seq = barcode[1:] + umi + "CTG" * 30
        result = extract(seq)
        self.assertEqual(result, (barcode[1:], 9, 40, umi, 25))
        self.assertEqual(utils.correct_bc_one_side(result[0], [barcode], 1), barcode)

    def test_supported_partial_3p_beats_unsupported_complete_window(self):
        barcode = "ATGAGCTACCGCTACCTTGGCTGTTA"
        seq = "CTG" * 30 + UMI3 + barcode[:-1]
        result = extract(seq, three_prime=True)
        self.assertEqual(result, (barcode[:-1], -15, 40, UMI3, -30))
        self.assertEqual(utils.correct_bc_one_side(result[0], [barcode], 1), barcode)

    def test_both_complete_prefer_adjacent_then_nearby_umi(self):
        for gap in ("", "GG"):
            five = "AAAA" + BC5 + gap + UMI5
            three = UMI3 + gap + BC3 + "A" * 10
            self.assertEqual(extract(five), (BC5, 14, 40, UMI5, 30 + len(gap)))
            self.assertEqual(extract(three, three_prime=True), (BC3, -26, 40, UMI3, -41 - len(gap)))

    def test_tied_windows_and_incomplete_umis_keep_original_anchor(self):
        self.assertEqual(extract("AAAA" + BC5 + UMI5[:-1])[1], 10)
        self.assertEqual(extract(UMI3[1:] + BC3 + "A" * 10, three_prime=True)[1], -16)
        # Even if the original hit is partial, do not guess between two tied full windows.
        self.assertEqual(extract("CCTTCC" + "AAAA" + "CCTTCC" * 2 + "A" * 20)[1], 0)
        self.assertEqual(extract("A" * 20 + "GCTACC" * 4, three_prime=True)[1], -6)

    def test_only_partial_windows_need_a_unique_adjacent_umi_to_relocate(self):
        self.assertEqual(extract(BC5[1:] + UMI5), (BC5[1:], 9, 40, UMI5, 25))
        self.assertEqual(extract(UMI3 + BC3[:-1], three_prime=True),
                         (BC3[:-1], -15, 40, UMI3, -30))
        self.assertEqual(extract(BC5[1:] + "GG" + UMI5)[1], 5)
        repeat3 = "TTGGCTGTTAGCTACCCGCTACCGGC"[:-1]
        self.assertEqual(extract(UMI3 + repeat3, three_prime=True)[1], -15)
        self.assertEqual(extract(UMI3 + "GG" + repeat3, three_prime=True)[1], -8)

    def test_short_or_missing_anchor_keeps_original_fallback(self):
        self.assertEqual(extract(BC5[:20])[1], 6)
        self.assertEqual(extract(BC3[-20:], three_prime=True)[1], -6)
        self.assertEqual(extract("A" * 50)[1], -1)
        self.assertEqual(extract("A" * 50, three_prime=True)[1], -1)

    def test_better_hit_after_a_tie_is_independent_of_order(self):
        row = SimpleNamespace(putative_bc="AAAC", putative_umi=UMI3, putative_bc_qscore=40,
                              putative_bc_5p="AAAC", putative_umi_5p=UMI5)
        # Distances to AAAC are 2, 2 and 1 respectively.
        for candidates in permutations(("CCAC", "AGAG", "AAAA")):
            self.assertEqual(utils._match_bc_row(row, candidates, 2, 0), ["AAAA", UMI3, "+"])
            self.assertEqual(utils._match_bc_row_dual(row, candidates, candidates, 2),
                             ["AAAA", UMI3, "+", "AAAA", UMI5])

    def test_tie_at_best_distance_still_fails_only_that_end(self):
        row = SimpleNamespace(putative_bc="AAAC", putative_umi=UMI3,
                              putative_bc_5p="TTTT", putative_umi_5p=UMI5)
        candidates = ("CCAC", "AGAG", "AAAA", "AAAT")
        self.assertEqual(utils._match_bc_row(row, candidates, 2, 0), ["", UMI3, "+"])
        self.assertEqual(utils._match_bc_row_dual(row, candidates, ["TTTT"], 2),
                         ["", "", "+", "TTTT", UMI5])


if __name__ == "__main__":
    unittest.main()
