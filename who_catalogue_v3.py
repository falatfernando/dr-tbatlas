#!/usr/bin/env python3
"""
Convert the WHO mutation catalogue, third edition (2026), into data files.

    python who_catalogue_v3.py WORKBOOK.xlsx [--data-dir data] [--out-dir data/who_v3]

WORKBOOK is Web Annex B of the third edition ("Graded Mutation List and
accompanying catalogue data", WHO IRIS 10665/387952). Reading it needs
openpyxl (``pip install openpyxl``); nothing else here does.

The third edition has no "Genomic_coordinates" sheet: its graded list gives
the genomic position(s) of each variant but not the reference and alternative
bases. The converter writes:

``catalogue_master_file.txt``
    The graded mutation list, one row per drug and variant, with the column
    names the second-edition master file used where a column carries over
    (``gene``, ``mutation``, ``Comment``, ``Silent mutation``) and the
    statistics columns suffixed by dataset (``Sens_DATASET ALL``,
    ``Sens_DATASET WHO``) as before. An ``Alias`` column carries over the
    second edition's "Alias ..." notes (the fabG1 names of inhA promoter
    variants), which the third edition no longer has.

``genomic_positions.txt``
    variant, chromosome, position: every position the catalogue gives, one
    row each. Enough for BED files, coverage checks and browser tracks.

``genomic_coordinates.txt``
    variant, chromosome, position, reference_nucleotide,
    alternative_nucleotide, source. Rows of variants already in the second
    edition are copied from its table (``source = who_2nd_edition``); the
    rest are computed from H37Rv here (``source = derived``) and kept only
    when they agree with the position the catalogue gives. These are not
    official WHO coordinates.

``conversion_report.txt``
    Counts, the check of the derivation against the second-edition table,
    and the variants left without reference and alternative bases.
"""
import argparse
import os
import re
import sys
from dataclasses import dataclass
from typing import Dict, Iterable, List, Optional, Set, Tuple

import pandas as pd

CHROMOSOME = "NC_000962.3"
GRADED_SHEET = "Graded_Mutation_List"
GENE_SHEET = "Gene_Coordinates"

# Row (0-based) holding the dataset markers, and the header row below it.
SECTION_ROW = 3
HEADER_ROW = 4

# Third-edition column -> name the second-edition master file used.
COLUMN_RENAMES = {
    "Gene": "gene",
    "comment": "Comment",
}
# Numeric icon code that duplicates "Changes vs 2nd Edition".
DROPPED_COLUMNS = ("Changes vs 2nd Ed. (icon)",)

SILENT_RULE = "Rule: Silent mutation"

# The second edition named some variants after a second gene in its Comment
# column ("Alias fabG1_c.-15C>T" on inhA_c.-777C>T); the third edition drops
# these notes, so they are carried over into an "Alias" column.
ALIAS_COLUMN = "Alias"
ALIAS_COMMENT_REGEX = re.compile(r"\bAlias\s+([A-Za-z0-9]+_\S+?)(?=[.,;]?(?:\s|$))")

THREE_TO_ONE = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q",
    "Glu": "E", "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K",
    "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W",
    "Tyr": "Y", "Val": "V", "Ter": "*", "*": "*",
}

_COMPLEMENT = str.maketrans("ACGTN", "TGCAN")

_BASES = "TCAG"
_AMINO_ACIDS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
# Bacterial code (NCBI table 11) translates codons as the standard code does.
CODON_TABLE = {
    a + b + c: _AMINO_ACIDS[16 * i + 4 * j + k]
    for i, a in enumerate(_BASES)
    for j, b in enumerate(_BASES)
    for k, c in enumerate(_BASES)
}

_NUC_PATTERNS = (
    ("sub", re.compile(r"^(-?\d+)([ACGT])>([ACGT])$")),
    ("delins", re.compile(r"^(-?\d+)(?:_(-?\d+))?del([ACGT]*)ins([ACGT]+)$")),
    ("del", re.compile(r"^(-?\d+)(?:_(-?\d+))?del([ACGT]*)$")),
    ("dup", re.compile(r"^(-?\d+)(?:_(-?\d+))?dup([ACGT]*)$")),
    ("ins", re.compile(r"^(-?\d+)_(-?\d+)ins([ACGT]+)$")),
)
_PROTEIN_SUB = re.compile(r"^p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|\*)$")


def reverse_complement(sequence: str) -> str:
    return sequence.translate(_COMPLEMENT)[::-1]


# ----------------------------------------------------------------------
# Reference
# ----------------------------------------------------------------------
@dataclass(frozen=True)
class Gene:
    name: str
    start: int   # 1-based, inclusive, start <= end
    end: int
    strand: str  # "+" or "-"


def read_fasta(path: str) -> str:
    """Sequence of a single-record FASTA file, upper case."""
    with open(path) as handle:
        return "".join(
            line.strip() for line in handle if not line.startswith(">")
        ).upper()


def genes_from_gff(path: str) -> Dict[str, Gene]:
    """Gene extents and strands keyed by every name a gene goes by."""
    genes: Dict[str, Gene] = {}
    with open(path) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[2] not in ("gene", "pseudogene"):
                continue
            attributes = dict(
                chunk.split("=", 1) for chunk in fields[8].split(";") if "=" in chunk
            )
            names = [attributes.get("locus_tag"), attributes.get("Name"),
                     attributes.get("gene")]
            names += attributes.get("gene_synonym", "").split(",")
            gene = Gene(attributes.get("Name", ""), int(fields[3]), int(fields[4]),
                        fields[6])
            for name in filter(None, names):
                # The first gene to claim a name keeps it.
                genes.setdefault(name, gene)
    return genes


def apply_who_gene_extents(
    genes: Dict[str, Gene], who_genes: pd.DataFrame
) -> Tuple[Dict[str, Gene], List[str]]:
    """
    Use the catalogue's own gene extents, taking only the strand from the GFF.

    c. numbering follows the catalogue's gene coordinates, so where they and
    the annotation disagree the catalogue wins; the disagreements are
    returned for the report.
    """
    merged = dict(genes)
    notes = []
    for name, rv_id, left, right in zip(
        who_genes["Gene"], who_genes["Rv ID"], who_genes["Left"], who_genes["Right"]
    ):
        name, rv_id = str(name).strip(), str(rv_id).strip()
        try:
            left, right = int(left), int(right)
        except (TypeError, ValueError):
            continue
        annotated = genes.get(rv_id) or genes.get(name)
        if annotated is None:
            notes.append(f"{name} ({rv_id}): not in the annotation, skipped")
            continue
        who_gene = Gene(name, min(left, right), max(left, right), annotated.strand)
        if (who_gene.start, who_gene.end) != (annotated.start, annotated.end):
            notes.append(
                f"{name} ({rv_id}): catalogue {who_gene.start}-{who_gene.end}, "
                f"annotation {annotated.start}-{annotated.end}"
            )
        merged[name] = who_gene
        merged[rv_id] = who_gene
    return merged, notes


# ----------------------------------------------------------------------
# HGVS -> VCF-style alleles
# ----------------------------------------------------------------------
def to_genomic(position: int, gene: Gene, genome_length: int) -> int:
    """Genomic position of a c./n. position (HGVS has no position 0)."""
    if position == 0:
        raise ValueError("HGVS has no position 0")
    if gene.strand == "+":
        genomic = gene.start + position - 1 if position > 0 else gene.start + position
    else:
        genomic = gene.end - position + 1 if position > 0 else gene.end - position
    # The chromosome is circular: dnaA starts at position 1.
    return (genomic - 1) % genome_length + 1


def normalise(position: int, ref: str, alt: str, genome: str) -> Tuple[int, str, str]:
    """
    Left-aligned, minimal VCF representation of a change (Tan et al. 2015).

    ``position`` is the 1-based position of the first base of ``ref``; an
    empty ``ref`` is an insertion before ``position``.
    """
    if ref == alt:
        raise ValueError("reference and alternative are identical")
    changed = True
    while changed:
        changed = False
        if ref and alt and ref[-1] == alt[-1]:
            ref, alt = ref[:-1], alt[:-1]
            changed = True
        if not ref or not alt:
            position -= 1
            base = genome[position - 1]
            ref, alt = base + ref, base + alt
            changed = True
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref, alt = ref[1:], alt[1:]
        position += 1
    return position, ref, alt


def _genomic_interval(first: int, last: int, gene: Gene, genome_length: int) -> Tuple[int, int]:
    a = to_genomic(first, gene, genome_length)
    b = to_genomic(last, gene, genome_length)
    low, high = min(a, b), max(a, b)
    if high - low > abs(last - first):
        raise ValueError("interval crosses the origin of the chromosome")
    return low, high


def _in_gene_orientation(sequence: str, gene: Gene) -> str:
    return sequence if gene.strand == "+" else reverse_complement(sequence)


def nucleotide_alleles(
    mutation: str, gene: Gene, genome: str
) -> List[Tuple[int, str, str]]:
    """
    VCF-style alleles of a c. or n. change: substitution, deletion,
    duplication, insertion or deletion-insertion.

    Raises ValueError when the notation is not one of these or the stated
    reference bases do not match the genome.
    """
    if not mutation.startswith(("c.", "n.")):
        raise ValueError("not a c. or n. change")
    body = mutation[2:]
    for kind, pattern in _NUC_PATTERNS:
        match = pattern.match(body)
        if match:
            break
    else:
        raise ValueError("unsupported notation")

    length = len(genome)
    groups = match.groups()
    first = int(groups[0])

    if kind == "sub":
        low, high = _genomic_interval(first, first, gene, length)
        ref = genome[low - 1:high]
        if _in_gene_orientation(ref, gene) != groups[1]:
            raise ValueError(f"reference base is {_in_gene_orientation(ref, gene)}, not {groups[1]}")
        alt = _in_gene_orientation(groups[2], gene)
        return [normalise(low, ref, alt, genome)]

    if kind == "ins":
        second = int(groups[1])
        low, high = _genomic_interval(first, second, gene, length)
        if high != low + 1:
            raise ValueError("insertion flanks are not adjacent")
        inserted = _in_gene_orientation(groups[2], gene)
        return [normalise(high, "", inserted, genome)]

    last = int(groups[1]) if groups[1] else first
    low, high = _genomic_interval(first, last, gene, length)
    ref = genome[low - 1:high]
    stated = groups[2]
    if stated and _in_gene_orientation(ref, gene) != stated:
        raise ValueError(f"reference is {_in_gene_orientation(ref, gene)}, not {stated}")

    if kind == "del":
        return [normalise(low, ref, "", genome)]
    if kind == "dup":
        return [normalise(high + 1, "", ref, genome)]
    # delins
    return [normalise(low, ref, _in_gene_orientation(groups[3], gene), genome)]


def protein_alleles(
    mutation: str, gene: Gene, genome: str
) -> List[Tuple[int, str, str]]:
    """
    VCF-style alleles of a single amino acid substitution (missense,
    synonymous or stop gained): one per codon that encodes the new residue.
    """
    match = _PROTEIN_SUB.match(mutation)
    if not match:
        raise ValueError("not a single amino acid substitution")
    ref_aa, codon_number, alt_aa = match.groups()
    codon_number = int(codon_number)
    if ref_aa == "Ter" or codon_number == 1:
        raise ValueError("stop or start codon changes are not derived")
    ref_letter, alt_letter = THREE_TO_ONE.get(ref_aa), THREE_TO_ONE.get(alt_aa)
    if ref_letter is None or alt_letter is None:
        raise ValueError("unknown amino acid")

    first = 3 * codon_number - 2
    low, high = _genomic_interval(first, first + 2, gene, len(genome))
    ref_genomic = genome[low - 1:high]
    ref_codon = _in_gene_orientation(ref_genomic, gene)
    if CODON_TABLE.get(ref_codon) != ref_letter:
        raise ValueError(f"codon {codon_number} is {ref_codon}, not {ref_aa}")

    alleles = []
    for codon, letter in CODON_TABLE.items():
        if letter != alt_letter or codon == ref_codon:
            continue
        alleles.append(
            normalise(low, ref_genomic, _in_gene_orientation(codon, gene), genome)
        )
    return sorted(alleles)


def derive_alleles(
    gene_name: str, mutation: str, genes: Dict[str, Gene], genome: str
) -> List[Tuple[int, str, str]]:
    """VCF-style alleles of a catalogue variant, or ValueError saying why not."""
    gene = genes.get(gene_name)
    if gene is None:
        raise ValueError(f"gene {gene_name} not found")
    if mutation.startswith("p."):
        return protein_alleles(mutation, gene, genome)
    return nucleotide_alleles(mutation, gene, genome)


def allele_within(allele: Tuple[int, str, str], observed: Tuple[int, str, str]) -> bool:
    """
    Whether a substitution is part of a longer observed substitution.

    The second-edition table lists the alleles seen in sequenced isolates,
    so a single-base change may only appear inside a multi-base allele
    (``c.177G>A`` as ``GTTTGCT>ATTTGCC``). Insertions and deletions must
    match exactly.
    """
    position, ref, alt = allele
    obs_position, obs_ref, obs_alt = observed
    if len(ref) != len(alt) or len(obs_ref) != len(obs_alt):
        return allele == observed
    offset = position - obs_position
    if offset < 0 or offset + len(ref) > len(obs_ref):
        return False
    # Both are written against the same reference, so only the changed
    # bases need checking.
    return all(
        obs_alt[offset + i] == alt_base
        for i, (ref_base, alt_base) in enumerate(zip(ref, alt))
        if ref_base != alt_base
    )


def allele_positions(position: int, ref: str, alt: str) -> Set[int]:
    """Positions an allele touches, as the catalogue lists them."""
    if len(ref) == len(alt):
        return {position + i for i, (r, a) in enumerate(zip(ref, alt)) if r != a}
    return {position}


# ----------------------------------------------------------------------
# Catalogue
# ----------------------------------------------------------------------
def split_mutation(gene: str, variant: str) -> str:
    """Mutation part of a catalogue variant (``katG_p.Ser315Thr`` -> ``p.Ser315Thr``)."""
    prefix = f"{gene}_"
    return variant[len(prefix):] if variant.startswith(prefix) else variant


def parse_positions(value) -> List[int]:
    """Positions in the catalogue's "genomic position" cell ("779264;779265")."""
    if value is None or (isinstance(value, float) and pd.isna(value)):
        return []
    positions = []
    for token in str(value).split(";"):
        token = token.strip()
        if re.fullmatch(r"\d+(\.0)?", token):
            positions.append(int(float(token)))
    return positions


def build_header(section_row: Iterable, header_row: Iterable) -> List[str]:
    """
    Column names for the graded list.

    The statistics columns repeat under the "DATASET ALL" and "DATASET WHO"
    markers of the row above the header, so they are suffixed with their
    dataset as in the second-edition master file. A dataset's block runs
    from its marker to the last column whose name the other dataset also
    uses; the grading columns after it keep their names.
    """
    def text(value) -> str:
        if value is None or (isinstance(value, float) and pd.isna(value)):
            return ""
        return str(value).strip()

    markers = [text(m) for m in section_row]
    header = [text(h) for h in header_row]
    repeated = {name for name in header if name and header.count(name) > 1}
    starts = [i for i, m in enumerate(markers) if m] + [len(header)]

    names = list(header)
    for start, stop in zip(starts, starts[1:]):
        if not markers[start].upper().startswith("DATASET"):
            continue
        shared = [i for i in range(start, stop) if header[i] in repeated]
        if not shared:
            continue
        for i in range(start, shared[-1] + 1):
            if header[i]:
                names[i] = f"{header[i]}_{markers[start]}"
    return names


def normalise_catalogue(raw: pd.DataFrame) -> pd.DataFrame:
    """
    Graded list in the layout of the second-edition master file.

    ``raw`` is the sheet read without a header.
    """
    columns = build_header(raw.iloc[SECTION_ROW], raw.iloc[HEADER_ROW])
    catalogue = raw.iloc[HEADER_ROW + 1:].copy()
    catalogue.columns = columns
    catalogue = catalogue.loc[:, [c for c in catalogue.columns if c]]
    catalogue = catalogue.dropna(subset=["drug", "variant"])
    catalogue = catalogue.drop(columns=[c for c in DROPPED_COLUMNS if c in catalogue.columns])
    catalogue = catalogue.rename(columns=COLUMN_RENAMES)

    for column in ("drug", "gene", "variant"):
        catalogue[column] = catalogue[column].astype(str).str.strip()
    mutation = [split_mutation(g, v) for g, v in zip(catalogue["gene"], catalogue["variant"])]
    catalogue.insert(catalogue.columns.get_loc("variant"), "mutation", mutation)

    supplementary = catalogue.get("SUPPLEMENTARY GRADING CONSIDERATIONS")
    if supplementary is not None:
        catalogue["Silent mutation"] = (
            supplementary.astype(str).str.strip().eq(SILENT_RULE).map({True: "Silent mutation", False: ""})
        )

    # Whole numbers come back from Excel as floats ("1.0"); write them as ints.
    for column in catalogue.columns:
        values = catalogue[column]
        if values.map(lambda v: isinstance(v, float) and not pd.isna(v) and v.is_integer()).any():
            catalogue[column] = values.map(
                lambda v: int(v) if isinstance(v, float) and not pd.isna(v) and v.is_integer() else v
            )
    return catalogue.reset_index(drop=True)


def carry_aliases(catalogue: pd.DataFrame, second_catalogue: Optional[pd.DataFrame]) -> pd.DataFrame:
    """
    Add the second edition's variant aliases as an "Alias" column.

    An alias is a name of the same change in another gene, so it holds for
    every variant both editions list.
    """
    catalogue = catalogue.copy()
    aliases: Dict[str, str] = {}
    if second_catalogue is not None and "Comment" in second_catalogue.columns:
        found = second_catalogue["Comment"].fillna("").str.extract(ALIAS_COMMENT_REGEX, expand=False)
        for variant, alias in zip(second_catalogue["variant"], found):
            if isinstance(alias, str):
                aliases.setdefault(variant, alias)
    position = catalogue.columns.get_loc("Comment") + 1 if "Comment" in catalogue.columns else len(catalogue.columns)
    catalogue.insert(position, ALIAS_COLUMN, catalogue["variant"].map(aliases).fillna(""))
    return catalogue


def genomic_positions(
    catalogue: pd.DataFrame, coordinates: Optional[pd.DataFrame] = None
) -> pd.DataFrame:
    """
    One row per variant and position the catalogue gives.

    A few variants have no position in the catalogue (atpE_p.Asp28Ala);
    their positions are taken from ``coordinates`` when it has them
    (``source = alleles``).
    """
    rows = []
    unique = catalogue.drop_duplicates("variant")
    for variant, value in zip(unique["variant"], unique["genomic position"]):
        for position in sorted(set(parse_positions(value))):
            rows.append((variant, CHROMOSOME, position, "catalogue"))

    if coordinates is not None:
        listed = {row[0] for row in rows}
        missing = coordinates[~coordinates["variant"].isin(listed)]
        for variant, group in missing.groupby("variant", sort=True):
            touched = set()
            for position, ref, alt in zip(group["position"].astype(int),
                                          group["reference_nucleotide"],
                                          group["alternative_nucleotide"]):
                touched |= allele_positions(position, ref, alt)
            rows.extend((variant, CHROMOSOME, p, "alleles") for p in sorted(touched))

    return pd.DataFrame(rows, columns=["variant", "chromosome", "position", "source"])


@dataclass
class CoordinateResult:
    table: pd.DataFrame
    derived: int
    without_alleles: List[Tuple[str, str]]  # (variant, reason)
    validation: Dict[str, int]
    validation_mismatches: List[Tuple[str, str]]


def genomic_coordinates(
    catalogue: pd.DataFrame,
    second_edition: Optional[pd.DataFrame],
    genes: Dict[str, Gene],
    genome: str,
) -> CoordinateResult:
    """
    Reference and alternative bases for the catalogue's variants.

    Second-edition rows are reused; other variants are derived from the
    reference and kept only if they touch a position the catalogue gives.
    The derivation is also run on variants the second edition covers and
    compared with its rows.
    """
    unique = catalogue.drop_duplicates("variant")
    previous = set()
    rows = []
    if second_edition is not None:
        reused = second_edition[second_edition["variant"].isin(set(unique["variant"]))].copy()
        reused["source"] = "who_2nd_edition"
        rows.append(reused[["variant", "chromosome", "position", "reference_nucleotide",
                            "alternative_nucleotide", "source"]])
        previous = set(reused["variant"])
        previous_alleles = {
            variant: set(zip(group["position"].astype(int), group["reference_nucleotide"],
                             group["alternative_nucleotide"]))
            for variant, group in reused.groupby("variant")
        }
    else:
        previous_alleles = {}

    derived_rows, without, mismatches = [], [], []
    validation = {"checked": 0, "agree": 0, "within_longer": 0, "disagree": 0,
                  "not_derivable": 0}
    for gene, mutation, variant, position_value in zip(
        unique["gene"], unique["mutation"], unique["variant"], unique["genomic position"]
    ):
        try:
            alleles = derive_alleles(gene, mutation, genes, genome)
            error = None
        except ValueError as exc:
            alleles, error = [], str(exc)

        if variant in previous:
            if error:
                validation["not_derivable"] += 1
                continue
            validation["checked"] += 1
            observed = previous_alleles[variant]
            if mutation.startswith("p."):
                # Every codon for the new residue is derived, but only the
                # codons seen in isolates were listed: each listed allele
                # must carry one of the derived codon changes.
                consistent = all(any(allele_within(a, o) for a in alleles) for o in observed)
            else:
                consistent = all(any(allele_within(a, o) for o in observed) for a in alleles)
            if set(alleles) <= observed:
                validation["agree"] += 1
            elif consistent:
                validation["within_longer"] += 1
            else:
                validation["disagree"] += 1
                mismatches.append((variant, f"derived {sorted(alleles)}"))
            continue

        if error:
            without.append((variant, error))
            continue
        listed = set(parse_positions(position_value))
        touched = set().union(*(allele_positions(*a) for a in alleles))
        if listed and not touched & listed:
            without.append((variant, f"derived positions {sorted(touched)} not in catalogue {sorted(listed)}"))
            continue
        for position, ref, alt in alleles:
            derived_rows.append((variant, CHROMOSOME, position, ref, alt, "derived"))

    derived = pd.DataFrame(derived_rows, columns=["variant", "chromosome", "position",
                                                  "reference_nucleotide", "alternative_nucleotide",
                                                  "source"])
    rows.append(derived)
    table = pd.concat(rows, ignore_index=True)
    table["position"] = table["position"].astype(int)
    table = table.sort_values(["position", "variant", "reference_nucleotide",
                               "alternative_nucleotide"], kind="stable").reset_index(drop=True)
    return CoordinateResult(table, derived["variant"].nunique(), without, validation, mismatches)


# ----------------------------------------------------------------------
# Command line
# ----------------------------------------------------------------------
def write_report(path: str, catalogue: pd.DataFrame, positions: pd.DataFrame,
                 result: CoordinateResult, gene_notes: List[str], workbook: str) -> None:
    variants = catalogue["variant"].nunique()
    with_alleles = result.table["variant"].nunique()
    v = result.validation
    lines = [
        "WHO catalogue, third edition: conversion report",
        f"Workbook: {os.path.basename(workbook)}",
        "",
        f"Graded rows (drug x variant): {len(catalogue)}",
        f"Distinct variants: {variants}",
        f"Variants with genomic positions: {positions['variant'].nunique()}",
        f"  positions from reference/alternative bases (none in the catalogue): "
        f"{positions.loc[positions['source'] == 'alleles', 'variant'].nunique()}",
        f"Variants with reference/alternative bases: {with_alleles}",
        f"  from the second-edition table: {with_alleles - result.derived}",
        f"  derived from H37Rv: {result.derived}",
        f"Variants without reference/alternative bases: {len(result.without_alleles)}",
        "",
        "Check of the derivation on variants the second edition covers",
        f"  derived and compared: {v['checked']}",
        f"  every derived allele is in the second-edition table: {v['agree']}",
        f"  consistent with longer or fewer alleles listed in 2023: {v['within_longer']}",
        f"  disagree: {v['disagree']}",
        f"  not derivable (protein indels, aggregates, start/stop codons): {v['not_derivable']}",
        "",
        "Gene extents: catalogue vs annotation",
    ]
    lines += [f"  {note}" for note in gene_notes] or ["  all agree"]
    lines += ["", "Disagreements with the second edition"]
    lines += [f"  {variant}: {why}" for variant, why in result.validation_mismatches] or ["  none"]
    lines += ["", "Variants left without reference/alternative bases"]
    lines += [f"  {variant}: {why}" for variant, why in sorted(result.without_alleles)]
    with open(path, "w") as handle:
        handle.write("\n".join(lines) + "\n")


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("workbook", help="third-edition workbook (Web Annex B, .xlsx)")
    parser.add_argument("--data-dir", default="data",
                        help="folder with h37rv.fasta, h37rv.gff3 and the second-edition "
                             "genomic_coordinates.txt (default: data)")
    parser.add_argument("--out-dir", default=os.path.join("data", "who_v3"),
                        help="output folder (default: data/who_v3)")
    args = parser.parse_args(argv)

    print(f"Reading {args.workbook}")
    raw = pd.read_excel(args.workbook, sheet_name=GRADED_SHEET, header=None, dtype=object)
    catalogue = normalise_catalogue(raw)
    second_catalogue_path = os.path.join(args.data_dir, "catalogue_master_file.txt")
    if os.path.isfile(second_catalogue_path):
        catalogue = carry_aliases(
            catalogue,
            pd.read_csv(second_catalogue_path, sep="\t", dtype=str, usecols=["variant", "Comment"]),
        )
    who_genes = pd.read_excel(args.workbook, sheet_name=GENE_SHEET)

    genome = read_fasta(os.path.join(args.data_dir, "h37rv.fasta"))
    genes, gene_notes = apply_who_gene_extents(
        genes_from_gff(os.path.join(args.data_dir, "h37rv.gff3")), who_genes
    )
    second_path = os.path.join(args.data_dir, "genomic_coordinates.txt")
    second_edition = (
        pd.read_csv(second_path, sep="\t", dtype=str) if os.path.isfile(second_path) else None
    )

    result = genomic_coordinates(catalogue, second_edition, genes, genome)
    positions = genomic_positions(catalogue, result.table)

    os.makedirs(args.out_dir, exist_ok=True)
    catalogue.to_csv(os.path.join(args.out_dir, "catalogue_master_file.txt"), sep="\t", index=False)
    positions.to_csv(os.path.join(args.out_dir, "genomic_positions.txt"), sep="\t", index=False)
    result.table.to_csv(os.path.join(args.out_dir, "genomic_coordinates.txt"), sep="\t", index=False)
    report = os.path.join(args.out_dir, "conversion_report.txt")
    write_report(report, catalogue, positions, result, gene_notes, args.workbook)
    print(open(report).read().split("\nGene extents")[0])
    print(f"Wrote {args.out_dir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
