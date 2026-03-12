"""Unit tests for oligonucleotide parsing and McLuckey fragment calculation."""

import pytest
from app.oligo.parser import parse_sequence, OligoSequence
from app.oligo.fragments import compute_oligo_fragments
from app.oligo.masses import get_residue_mass, get_sequence_mass, RESIDUE_MASSES_DNA, RESIDUE_MASSES_RNA


class TestParseSequence:
    def test_dna_6mer(self):
        o = parse_sequence("ATCGAT", "DNA")
        assert o.sequence_5_to_3 == "ATCGAT"
        assert o.length == 6
        assert o.is_rna is False
        assert o.molecular_weight > 1700

    def test_rna_uses_u(self):
        o = parse_sequence("AUCGAU", "RNA")
        assert o.sequence_5_to_3 == "AUCGAU"
        assert o.is_rna is True

    def test_strips_spaces_and_dashes(self):
        o = parse_sequence("A T C - G A T", "DNA")
        assert o.sequence_5_to_3 == "ATCGAT"

    def test_case_insensitive(self):
        o = parse_sequence("atcgat", "DNA")
        assert o.sequence_5_to_3 == "ATCGAT"

    def test_empty_raises(self):
        with pytest.raises(ValueError, match="Empty sequence"):
            parse_sequence("", "DNA")

    def test_invalid_base_raises(self):
        with pytest.raises(ValueError, match="Invalid base"):
            parse_sequence("ATCXAT", "DNA")

    def test_inline_2ome_phosphorothioate(self):
        o = parse_sequence("mA*CGAT", "DNA")
        assert o.sequence_5_to_3 == "ACGAT"
        assert o.length == 5
        assert (0, "2ome") in o.modifications
        assert (0, "ps") in o.modifications

    def test_inline_lna_plain(self):
        o = parse_sequence("+A+G+C", "RNA")
        assert o.sequence_5_to_3 == "AGC"
        assert len([m for m in o.modifications if m[1] == "lna"]) == 3

    def test_inline_5methyl_c(self):
        o = parse_sequence("A5mCTG", "DNA")
        assert o.sequence_5_to_3 == "ACTG"
        assert (1, "5mc") in o.modifications

    def test_inline_phosphorothioate_suffix(self):
        o = parse_sequence("A*T*C*", "DNA")
        assert o.length == 3
        assert len([m for m in o.modifications if m[1] == "ps"]) == 3

    def test_inosine_base(self):
        o = parse_sequence("AIG", "DNA")
        assert o.sequence_5_to_3 == "AIG"
        assert o.length == 3
        assert o.molecular_weight > 0


class TestOligoFragments:
    def test_w_and_ab_series(self):
        o = parse_sequence("ATCGAT", "DNA")
        frags = compute_oligo_fragments(o)
        w_ions = [f for f in frags if f.ion_series == "w"]
        ab_ions = [f for f in frags if f.ion_series == "a-B"]
        assert len(w_ions) == 5  # w1..w5 for 6-mer
        assert len(ab_ions) == 5
        assert all(f.charge == 1 for f in frags)
        assert all(f.mz > 0 for f in frags)

    def test_sequence_coverage(self):
        o = parse_sequence("ATG", "DNA")
        frags = compute_oligo_fragments(o)
        w1 = next(f for f in frags if f.annotation == "w1")
        assert w1.sequence_covered == "G"
        ab2 = next(f for f in frags if f.annotation == "(a-B)2")
        assert ab2.sequence_covered == "AT"

    def test_intensities_normalized(self):
        o = parse_sequence("ATCGAT", "DNA")
        frags = compute_oligo_fragments(o)
        max_int = max(f.relative_intensity for f in frags)
        assert abs(max_int - 100.0) < 0.01

    def test_sorted_by_mz(self):
        o = parse_sequence("ATCGAT", "DNA")
        frags = compute_oligo_fragments(o)
        mz_list = [f.mz for f in frags]
        assert mz_list == sorted(mz_list)
