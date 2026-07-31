"""
test_transformations.py
--------------------------
Known-answer tests for transcription, reverse complement, and translation.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

from transformations import transcribe, reverse_complement, translate


def test_transcribe_replaces_t_with_u():
    assert transcribe("ATGC") == "AUGC"


def test_reverse_complement_simple():
    assert reverse_complement("ATGC") == "GCAT"


def test_reverse_complement_is_its_own_inverse():
    seq = "ACGGTTCAGA"
    assert reverse_complement(reverse_complement(seq)) == seq


def test_reverse_complement_handles_ambiguous_base():
    # A hand-written A/T/G/C-only dictionary lookup would raise a
    # KeyError here. Bio.Seq knows the full IUPAC ambiguity alphabet
    # (N complements to N), so this must not crash.
    assert reverse_complement("ATGN") == "NCAT"


def test_translate_standard_table_stops_at_stop_codon():
    # ATG AAA TAA = Met-Lys-STOP
    assert translate("ATGAAATAA", table=1) == "MK"


def test_translate_bacterial_table_gtg_start_is_methionine():
    # A GTG start codon in the bacterial table (11) must translate to M,
    # not Val (V) - this is the real bug documented in the README and in
    # the sister DNA-Analyzer-v2 project.
    # GTG AAA TAA, using cds=True to trigger the alternative-start rule.
    assert translate("GTGAAATAA", table=11, cds=True) == "MK"


if __name__ == "__main__":
    tests = [obj for name, obj in list(globals().items()) if name.startswith("test_")]
    passed = 0
    for test in tests:
        test()
        passed += 1
        print(f"PASS: {test.__name__}")
    print(f"\n{passed}/{len(tests)} tests passed.")
