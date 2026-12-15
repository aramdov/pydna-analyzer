"""Tests for DNA data loaders."""

from pathlib import Path

import pytest

from pydna_analyzer.core.data_loader import (
    DataFormat,
    DNADataset,
    detect_format,
    load_dna_data,
)


class TestDataFormat:
    """Tests for format detection."""

    def test_detect_ancestrydna(self, sample_ancestrydna_file):
        """Should detect AncestryDNA format."""
        fmt = detect_format(sample_ancestrydna_file)
        assert fmt == DataFormat.ANCESTRY_DNA

    def test_detect_23andme(self, sample_23andme_file):
        """Should detect 23andMe format."""
        fmt = detect_format(sample_23andme_file)
        assert fmt == DataFormat.TWENTY_THREE_ME


class TestAncestryDNALoader:
    """Tests for AncestryDNA format loading."""

    def test_load_returns_dataset(self, sample_ancestrydna_file):
        """Should return a DNADataset."""
        dataset = load_dna_data(sample_ancestrydna_file)
        assert isinstance(dataset, DNADataset)
        assert dataset.format == DataFormat.ANCESTRY_DNA

    def test_snp_count(self, sample_ancestrydna_file):
        """Should count SNPs correctly."""
        dataset = load_dna_data(sample_ancestrydna_file)
        assert dataset.snp_count == 10  # 10 SNPs in sample data

    def test_get_genotype(self, sample_ancestrydna_file):
        """Should retrieve genotypes by rsID."""
        dataset = load_dna_data(sample_ancestrydna_file)

        # Test specific genotypes
        assert dataset.get_genotype("rs429358") == "TT"
        assert dataset.get_genotype("rs7412") == "CC"
        assert dataset.get_genotype("rs1801133") == "CT"  # Heterozygous

    def test_get_genotype_missing(self, sample_ancestrydna_file):
        """Should return None for missing rsIDs."""
        dataset = load_dna_data(sample_ancestrydna_file)
        assert dataset.get_genotype("rs999999999") is None

    def test_get_rsids(self, sample_ancestrydna_file):
        """Should return all rsIDs."""
        dataset = load_dna_data(sample_ancestrydna_file)
        rsids = dataset.get_rsids()

        assert "rs429358" in rsids
        assert "rs7412" in rsids
        assert "rs1801133" in rsids
        assert len(rsids) == 10


class TestTwentyThreeMeLoader:
    """Tests for 23andMe format loading."""

    def test_load_returns_dataset(self, sample_23andme_file):
        """Should return a DNADataset."""
        dataset = load_dna_data(sample_23andme_file)
        assert isinstance(dataset, DNADataset)
        assert dataset.format == DataFormat.TWENTY_THREE_ME

    def test_snp_count(self, sample_23andme_file):
        """Should count SNPs correctly."""
        dataset = load_dna_data(sample_23andme_file)
        assert dataset.snp_count == 5  # 5 SNPs in 23andMe sample

    def test_genotype_parsing(self, sample_23andme_file):
        """23andMe uses combined genotype column (e.g., 'CT' not 'C' 'T')."""
        dataset = load_dna_data(sample_23andme_file)

        # Should split correctly
        assert dataset.get_genotype("rs429358") == "TT"
        assert dataset.get_genotype("rs1801133") == "CT"


class TestLoadDNAData:
    """Tests for the main load_dna_data function."""

    def test_auto_detect_ancestry(self, sample_ancestrydna_file):
        """Should auto-detect AncestryDNA format."""
        dataset = load_dna_data(sample_ancestrydna_file)
        assert dataset.format == DataFormat.ANCESTRY_DNA

    def test_auto_detect_23andme(self, sample_23andme_file):
        """Should auto-detect 23andMe format."""
        dataset = load_dna_data(sample_23andme_file)
        assert dataset.format == DataFormat.TWENTY_THREE_ME

    def test_explicit_format(self, sample_ancestrydna_file):
        """Should respect explicit format specification."""
        dataset = load_dna_data(
            sample_ancestrydna_file,
            format=DataFormat.ANCESTRY_DNA
        )
        assert dataset.format == DataFormat.ANCESTRY_DNA

    def test_source_file_stored(self, sample_ancestrydna_file):
        """Should store source file path."""
        dataset = load_dna_data(sample_ancestrydna_file)
        assert sample_ancestrydna_file.name in dataset.source_file

    def test_missing_file_raises(self):
        """Should raise error for missing file."""
        with pytest.raises((FileNotFoundError, ValueError)):
            load_dna_data(Path("/nonexistent/file.txt"))

    def test_myheritage_result_column(self, tmp_path):
        """MyHeritage CSV with RSID,CHROMOSOME,POSITION,RESULT should load cleanly."""
        content = (
            "##fileformat=MyHeritage\n"
            "RSID,CHROMOSOME,POSITION,RESULT\n"
            '"rs429358","19","45411941","TT"\n'
            '"rs7412","19","45412079","CC"\n'
        )
        fp = tmp_path / "myheritage.csv"
        fp.write_text(content)
        dataset = load_dna_data(fp)
        assert dataset.format == DataFormat.MY_HERITAGE
        assert dataset.snp_count == 2
        assert dataset.get_genotype("rs429358") == "TT"
        assert "allele1" in dataset.dataframe.columns
        assert "allele2" in dataset.dataframe.columns

    def test_ancestrydna_uncommented_header(self, tmp_path):
        """AncestryDNA file with uncommented rsid header row should load cleanly."""
        content = (
            "#AncestryDNA raw data download\n"
            "rsid\tchromosome\tposition\tallele1\tallele2\n"
            "rs429358\t19\t45411941\tT\tT\n"
            "rs7412\t19\t45412079\tC\tC\n"
        )
        fp = tmp_path / "ancestry_header.txt"
        fp.write_text(content)
        dataset = load_dna_data(fp)
        assert dataset.snp_count == 2
        assert dataset.get_genotype("rs429358") == "TT"

    def test_load_dna_data_vcf_options_and_headers_only(self, tmp_path, multi_sample_vcf_content):
        """load_dna_data should forward VCF sample/include_filtered and handle empty VCFs."""
        fp = tmp_path / "multi.vcf"
        fp.write_text(multi_sample_vcf_content)
        dataset = load_dna_data(fp, sample="HG00096")
        assert dataset.get_genotype("rs429358") == "CC"

        empty_vcf = tmp_path / "empty.vcf"
        empty_vcf.write_text(
            "##fileformat=VCFv4.3\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE1\n"
        )
        empty_ds = load_dna_data(empty_vcf)
        assert empty_ds.snp_count == 0
        assert empty_ds.get_genotype("rs429358") is None
        assert empty_ds.get_rsids() == set()
