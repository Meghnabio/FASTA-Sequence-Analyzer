"""
test_sequence_stats.py
-------------------------
Known-answer tests: sequences short enough to compute the expected
result by hand, so a passing test actually means something.

Run with:
    python -m pytest tests/
or, without pytest installed:
    python tests/test_sequence_stats.py
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

from sequence_stats import nucleotide_counts, gc_content, at_content, gc_skew


def test_nucleotide_counts_simple():
    counts = nucleotide_counts("AATTGGCC")
    assert counts == {"A": 2, "T": 2, "G": 2, "C": 2, "other": 0}


def test_nucleotide_counts_ambiguous_base_not_dropped():
    # Real sequences sometimes contain N or other IUPAC ambiguity codes -
    # these must be counted, not silently ignored or mis-bucketed.
    counts = nucleotide_counts("AATTNNGGCC")
    assert counts["other"] == 2
    assert counts["A"] == 2 and counts["T"] == 2


def test_gc_content_all_gc():
    assert gc_content("GGCC") == 100.0


def test_gc_content_all_at():
    assert gc_content("AATT") == 0.0


def test_gc_content_half():
    assert gc_content("AATTGGCC") == 50.0


def test_gc_content_empty_sequence_does_not_crash():
    assert gc_content("") == 0.0


def test_at_content_complements_gc_content():
    seq = "AATTGGCCGG"
    assert round(gc_content(seq) + at_content(seq), 6) == 100.0


def test_gc_skew_more_g_than_c():
    # 3 G, 1 C -> (3-1)/(3+1) = 0.5
    assert gc_skew("GGGCA") == 0.5


def test_gc_skew_no_gc_returns_zero_not_error():
    assert gc_skew("AATTAA") == 0.0


if __name__ == "__main__":
    tests = [obj for name, obj in list(globals().items()) if name.startswith("test_")]
    passed = 0
    for test in tests:
        test()
        passed += 1
        print(f"PASS: {test.__name__}")
    print(f"\n{passed}/{len(tests)} tests passed.")
