"""
Tests for the third-edition catalogue converter.

The derivation of reference and alternative bases is checked against rows
of the second-edition genomic coordinates table, on both strands and for
every kind of change the converter handles.
"""
import os
import sys

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), '..')))

import pandas as pd
import pytest

import who_catalogue_v3 as v3

DATA_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', 'data'))


@pytest.fixture(scope="module")
def genome():
    return v3.read_fasta(os.path.join(DATA_DIR, "h37rv.fasta"))


@pytest.fixture(scope="module")
def genes():
    return v3.genes_from_gff(os.path.join(DATA_DIR, "h37rv.gff3"))


# ----------------------------------------------------------------------
# Coordinates
# ----------------------------------------------------------------------
def test_to_genomic_both_strands():
    plus = v3.Gene("g", 1000, 1999, "+")
    minus = v3.Gene("g", 1000, 1999, "-")
    assert v3.to_genomic(1, plus, 10_000) == 1000
    assert v3.to_genomic(-1, plus, 10_000) == 999
    assert v3.to_genomic(1, minus, 10_000) == 1999
    assert v3.to_genomic(-1, minus, 10_000) == 2000
    with pytest.raises(ValueError):
        v3.to_genomic(0, plus, 10_000)


def test_to_genomic_wraps_round_the_origin():
    dnaA = v3.Gene("dnaA", 1, 1524, "+")
    assert v3.to_genomic(-312, dnaA, 4_411_532) == 4_411_221


def test_normalise_left_aligns_a_deletion_in_a_repeat():
    genome = "GAAAAT"
    # Deleting the last A of the run is the same as deleting the first.
    assert v3.normalise(5, "A", "", genome) == (1, "GA", "G")


def test_normalise_trims_a_multi_base_substitution():
    genome = "ACGTACGT"
    assert v3.normalise(2, "CGT", "CAT", genome) == (3, "G", "A")


def test_normalise_refuses_no_change():
    with pytest.raises(ValueError):
        v3.normalise(2, "C", "C", "ACGT")


# ----------------------------------------------------------------------
# Derivation against the second edition
# ----------------------------------------------------------------------
@pytest.mark.parametrize("gene, mutation, expected", [
    # plus strand
    ("rrs", "n.1401A>G", {(1473246, "A", "G")}),
    ("gyrB", "c.-85delG", {(5154, "TG", "T")}),
    ("gyrB", "c.-60_-59insGC", {(5180, "T", "TGC")}),
    ("inhA", "c.-777C>T", {(1673425, "C", "T")}),
    ("gyrA", "c.1645_1647delTTGinsCTC", {(8946, "TTG", "CTC")}),
    ("dnaA", "c.-312A>G", {(4411221, "A", "G")}),
    # minus strand
    ("Rv0010c", "c.-13delG", {(13570, "AC", "A")}),
    ("Rv0010c", "c.-64_-63insTCAT", {(13621, "G", "GATGA")}),
    ("katG", "c.-95dupC", {(2156205, "A", "AG")}),
    ("katG", "c.-2_-1insAATGC", {(2156112, "A", "AGCATT")}),
    ("katG", "c.-52_-41delCGATCACATCCG", {(2156151, "ACGGATGTGATCG", "A")}),
    ("katG", "c.-85_-81delCTATGinsT", {(2156192, "CATAG", "A")}),
    ("katG", "c.421_423delTTGinsCTC", {(2155689, "CAA", "GAG")}),
])
def test_nucleotide_changes_match_the_second_edition(genome, genes, gene, mutation, expected):
    assert set(v3.derive_alleles(gene, mutation, genes, genome)) == expected


@pytest.mark.parametrize("gene, mutation, expected", [
    # Every codon for the new residue; the second edition lists these
    # among its rows for the variant.
    ("rpoB", "p.Ser450Leu", {(761155, "C", "T"), (761155, "CG", "TA"),
                             (761154, "TC", "CT"), (761154, "TCG", "CTA"),
                             (761154, "TCG", "CTC"), (761154, "TCG", "CTT")}),
    ("embB", "p.Met306Val", {(4247429, "A", "G"), (4247429, "ATG", "GTA"),
                             (4247429, "ATG", "GTC"), (4247429, "ATG", "GTT")}),
    # minus strand
    ("katG", "p.Ser315Thr", {(2155168, "C", "G"), (2155167, "GC", "AG"),
                             (2155167, "GC", "CG"), (2155167, "GC", "TG")}),
])
def test_codon_changes_match_the_second_edition(genome, genes, gene, mutation, expected):
    assert set(v3.derive_alleles(gene, mutation, genes, genome)) == expected


def test_wrong_reference_base_is_refused(genome, genes):
    with pytest.raises(ValueError, match="reference base"):
        v3.derive_alleles("rrs", "n.1401G>A", genes, genome)


def test_wrong_reference_residue_is_refused(genome, genes):
    with pytest.raises(ValueError, match="codon 450"):
        v3.derive_alleles("rpoB", "p.Leu450Ser", genes, genome)


@pytest.mark.parametrize("gene, mutation", [
    ("katG", "LoF"),
    ("pncA", "deletion"),
    ("Rv0678", "p.Asp47dup"),
    ("katG", "p.Met1?"),
    ("katG", "c.794_*907del"),
])
def test_aggregates_and_protein_indels_are_not_derived(genome, genes, gene, mutation):
    with pytest.raises(ValueError):
        v3.derive_alleles(gene, mutation, genes, genome)


def test_catalogue_gene_extents_override_the_annotation(genes):
    who_genes = pd.DataFrame({"Gene": ["alr"], "Rv ID": ["Rv3423c"],
                              "Left": [3840194], "Right": [3841348]})
    merged, notes = v3.apply_who_gene_extents(genes, who_genes)
    assert merged["alr"] == v3.Gene("alr", 3840194, 3841348, "-")
    assert merged["Rv3423c"] == merged["alr"]
    assert notes == ["alr (Rv3423c): catalogue 3840194-3841348, annotation 3840194-3841420"]


def test_allele_within_a_longer_observed_allele():
    observed = (177, "GTTTGCT", "ATTTGCC")
    assert v3.allele_within((177, "G", "A"), observed)
    assert v3.allele_within((183, "T", "C"), observed)
    assert not v3.allele_within((177, "G", "C"), observed)
    assert not v3.allele_within((176, "C", "T"), observed)
    # Insertions and deletions must match exactly.
    assert not v3.allele_within((177, "GT", "G"), observed)


# ----------------------------------------------------------------------
# Catalogue table
# ----------------------------------------------------------------------
def _raw_sheet():
    """A graded list as read without a header: markers on row 3, header on 4."""
    width = 12
    rows = [[None] * width for _ in range(3)]
    rows.append([None, None, None, None, "DATASET ALL", None, "DATASET WHO", None,
                 None, None, None, "Lineage information"])
    rows.append(["drug", "Gene", "variant", "genomic position", "Sens", "PPV", "Sens", "PPV",
                 "SUPPLEMENTARY GRADING CONSIDERATIONS", "FINAL CONFIDENCE GRADING",
                 "comment", "count"])
    rows.append(["Isoniazid", "katG", "katG_p.Ser315Thr", "2155168", 0.9, 0.99, 0.8, 0.98,
                 None, "1) Assoc w R", "High-level resistance", 100.0])
    rows.append(["Isoniazid", "katG", "katG_c.1584G>A", "2154724", 0.0, 0.1, 0.0, 0.1,
                 "Rule: Silent mutation", "4) Not assoc w R - Interim", None, 3.0])
    return pd.DataFrame(rows, dtype=object)


def test_header_suffixes_only_the_dataset_statistics():
    raw = _raw_sheet()
    names = v3.build_header(raw.iloc[v3.SECTION_ROW], raw.iloc[v3.HEADER_ROW])
    assert names == ["drug", "Gene", "variant", "genomic position",
                     "Sens_DATASET ALL", "PPV_DATASET ALL",
                     "Sens_DATASET WHO", "PPV_DATASET WHO",
                     "SUPPLEMENTARY GRADING CONSIDERATIONS", "FINAL CONFIDENCE GRADING",
                     "comment", "count"]


def test_catalogue_takes_the_second_edition_layout():
    catalogue = v3.normalise_catalogue(_raw_sheet())
    assert list(catalogue["mutation"]) == ["p.Ser315Thr", "c.1584G>A"]
    assert list(catalogue.columns[:4]) == ["drug", "gene", "mutation", "variant"]
    assert list(catalogue["Comment"].fillna("")) == ["High-level resistance", ""]
    assert list(catalogue["Silent mutation"]) == ["", "Silent mutation"]
    assert list(catalogue["count"]) == [100, 3]


def test_positions_come_from_the_catalogue_then_the_alleles():
    catalogue = pd.DataFrame({
        "variant": ["Rv0678_p.Tyr92*", "atpE_p.Asp28Ala"],
        "genomic position": ["779264;779265", None],
    })
    coordinates = pd.DataFrame({
        "variant": ["atpE_p.Asp28Ala"], "position": [1461128],
        "reference_nucleotide": ["AC"], "alternative_nucleotide": ["CA"],
    })
    positions = v3.genomic_positions(catalogue, coordinates)
    assert list(positions.itertuples(index=False, name=None)) == [
        ("Rv0678_p.Tyr92*", v3.CHROMOSOME, 779264, "catalogue"),
        ("Rv0678_p.Tyr92*", v3.CHROMOSOME, 779265, "catalogue"),
        ("atpE_p.Asp28Ala", v3.CHROMOSOME, 1461128, "alleles"),
        ("atpE_p.Asp28Ala", v3.CHROMOSOME, 1461129, "alleles"),
    ]


def test_aliases_are_carried_over_from_the_second_edition():
    catalogue = pd.DataFrame({
        "variant": ["inhA_c.-777C>T", "inhA_c.-154G>A", "katG_p.Ser315Thr"],
        "Comment": ["", "", "High-level resistance"],
        "Changes vs 2nd Edition": ["No change"] * 3,
    })
    second = pd.DataFrame({
        "variant": ["inhA_c.-777C>T", "inhA_c.-777C>T", "inhA_c.-154G>A"],
        "Comment": ["Alias fabG1_c.-15C>T",
                    "Alias fabG1_c.-15C>T. Low-level resistance (multiple, ...)",
                    "Alias fabG1_p.Leu203Leu. Low-level resistance"],
    })
    carried = v3.carry_aliases(catalogue, second)
    assert list(carried.columns) == ["variant", "Comment", "Alias", "Changes vs 2nd Edition"]
    assert list(carried["Alias"]) == ["fabG1_c.-15C>T", "fabG1_p.Leu203Leu", ""]
