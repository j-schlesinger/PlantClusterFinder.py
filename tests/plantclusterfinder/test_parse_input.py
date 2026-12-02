from pathlib import Path

import pytest
from BCBio.GFF import GFF3Writer

from tests.plantclusterfinder.assets import (
    CSUB_GFF3_PATH,
    GENE_COUNT,
    GENOME_FASTA_PATH,
)


def test_extract_genes_from_gff_and_fasta():
    from plantclusterfinder.parse_input import extract_genes_from_gff_and_fasta

    (gtpf_file, glof_file, faa_fasta_file) = extract_genes_from_gff_and_fasta(
        GENOME_FASTA_PATH, CSUB_GFF3_PATH, "Name"
    )

    with gtpf_file.open() as f:
        assert len(f.readlines()) == GENE_COUNT + 1
    with glof_file.open() as f:
        assert len(f.readlines()) == GENE_COUNT + 1
    with faa_fasta_file.open() as f:
        x = sum([1 for x in f if x.startswith(">")])
        assert x == GENE_COUNT


def test_extract_genes_using_dbxref():
    from plantclusterfinder.parse_input import extract_genes_from_gff_and_fasta

    with pytest.raises(Exception, match="Could not extract genes from GFF3") as _:
        extract_genes_from_gff_and_fasta(
            GENOME_FASTA_PATH, CSUB_GFF3_PATH, "Dbxref", dbxref="Phytozome"
        )


def test_extract_genes_gffutils():
    from plantclusterfinder.parse_input import extract_genes_gffutils

    with pytest.raises(Exception, match="Protein Regex not matched in GFF3 file.") as _:
        extract_genes_gffutils(
            CSUB_GFF3_PATH, GENOME_FASTA_PATH, "Name", "Name", "Nada", ".*|gw\\d.*"
        )

    with pytest.raises(Exception, match="Gene Regex not matched in GFF3 file.") as _:
        extract_genes_gffutils(CSUB_GFF3_PATH, GENOME_FASTA_PATH, "Name", "Name", ".*", "Nada")

    (gtpf_deque, glof_deque, faa_fasta_deque) = extract_genes_gffutils(
        CSUB_GFF3_PATH, GENOME_FASTA_PATH, "Name", "Name", "\\d*", ".*|gw\\d.*"
    )
    assert len(gtpf_deque) == GENE_COUNT
    assert len(glof_deque) == GENE_COUNT
    assert len(faa_fasta_deque) == GENE_COUNT


def test_input_validation():
    from plantclusterfinder.parse_input import extract_genes_from_gff_and_fasta

    # FASTA file does not exist
    with pytest.raises(Exception, match="Cannot find Fasta File TOTALLY_BOGUS") as _:
        extract_genes_from_gff_and_fasta(
            Path("TOTALLY_BOGUS"), CSUB_GFF3_PATH, gene_name_column="ID"
        )

    # GFF3 file does not exist
    with pytest.raises(Exception, match="Cannot find required GFF3 file") as _:
        extract_genes_from_gff_and_fasta(
            GENOME_FASTA_PATH, Path("TOTALLY_BOGUS"), gene_name_column="ID"
        )

    # Dbxref attribute without specifying db
    with pytest.raises(Exception, match="Gene references Dbxref, but no db was specified") as _:
        extract_genes_from_gff_and_fasta(
            GENOME_FASTA_PATH, CSUB_GFF3_PATH, gene_name_column="Dbxref"
        )

    # Tried to parse a non-GFF3 file
    with pytest.raises(Exception, match="Could not parse GFF3 file.") as _:
        extract_genes_from_gff_and_fasta(
            Path("tests/data/test_fasta.fa"), GENOME_FASTA_PATH, gene_name_column="Name"
        )


def extract_genes_bcbio():
    from plantclusterfinder.parse_input import extract_genes_bcbio

    # Confirm missing regex fails for Protein
    with pytest.raises(Exception, match="Protein Regex not matched in GFF3 file.") as _:
        extract_genes_bcbio(CSUB_GFF3_PATH, GENOME_FASTA_PATH, "Name", "Name", "gw\\d.*", ".*")
    #
    # Confirm missing regex fails for Gene
    with pytest.raises(Exception, match="Gene Regex not matched in GFF3 file.") as _:
        extract_genes_bcbio(CSUB_GFF3_PATH, GENOME_FASTA_PATH, "Name", "Name", ".*", "Nada")

    (gtpf_deque, glof_deque, faa_fasta_deque) = extract_genes_bcbio(
        CSUB_GFF3_PATH, GENOME_FASTA_PATH, "Name", "Name", "\\d*", ".*|gw\\d.*"
    )
    assert len(gtpf_deque) == GENE_COUNT
    assert len(glof_deque) == GENE_COUNT
    assert len(faa_fasta_deque) == GENE_COUNT


def test_get_gff_as_lazyframe():
    from plantclusterfinder.parse_input import get_gff_as_lazyframe

    df = get_gff_as_lazyframe(CSUB_GFF3_PATH)
    assert df.collect().height == 104525
