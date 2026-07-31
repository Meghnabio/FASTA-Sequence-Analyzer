"""
test_motif_search.py
-----------------------
Known-answer tests for motif finding and Shine-Dalgarno detection.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

from motif_search import find_motif_positions, upstream_region, find_shine_dalgarno


def test_find_motif_positions_simple():
    # "ATGATG" contains "ATG" starting at position 1 and position 4 (1-based)
    assert find_motif_positions("ATGATG", "ATG") == [1, 4]


def test_find_motif_positions_case_insensitive():
    assert find_motif_positions("atgATG", "ATG") == [1, 4]


def test_find_motif_positions_not_found():
    assert find_motif_positions("AAAA", "GGG") == []


def test_find_motif_positions_empty_motif_returns_empty():
    assert find_motif_positions("AAAA", "") == []


def test_upstream_region_forward_strand():
    # genome: 10 bases, feature starts at index 5 (0-based) -> upstream
    # should be genome[0:5] on the + strand.
    genome = "AAAAACCCCC"
    assert upstream_region(genome, start=5, end=10, strand=1, window=5) == "AAAAA"


def test_upstream_region_reverse_strand_is_reverse_complemented():
    # For a - strand feature, "upstream" is on the other side of the
    # genome and must come back reverse-complemented.
    genome = "AAAAATTTTT"
    # feature occupies [0:5) on the - strand -> upstream is genome[5:10]
    # = "TTTTT", reverse complemented = "AAAAA"
    assert upstream_region(genome, start=0, end=5, strand=-1, window=5) == "AAAAA"


def test_find_shine_dalgarno_detects_core_motif():
    assert find_shine_dalgarno("AAAGGAGGAAA") == ["AGGAGG", "GGAGG", "AGGAG", "GGAG"]


def test_find_shine_dalgarno_no_match():
    assert find_shine_dalgarno("AAAAAAAAAAA") == []


if __name__ == "__main__":
    tests = [obj for name, obj in list(globals().items()) if name.startswith("test_")]
    passed = 0
    for test in tests:
        test()
        passed += 1
        print(f"PASS: {test.__name__}")
    print(f"\n{passed}/{len(tests)} tests passed.")
