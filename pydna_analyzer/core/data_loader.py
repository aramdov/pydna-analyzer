"""
Multi-format DNA data loaders.

Supports:
- AncestryDNA (.txt)
- 23andMe (.txt)
- MyHeritage (.csv)
- VCF files (.vcf, .vcf.gz)
"""

from __future__ import annotations

import gzip
from abc import ABC, abstractmethod
from enum import StrEnum
from pathlib import Path

import pandas as pd
from pydantic import BaseModel, ConfigDict, PrivateAttr

STANDARD_COLUMNS = ["rsid", "chromosome", "position", "allele1", "allele2", "genotype"]


class DataFormat(StrEnum):
    """Supported DNA data file formats."""

    ANCESTRY_DNA = "ancestrydna"
    TWENTY_THREE_ME = "23andme"
    MY_HERITAGE = "myheritage"
    VCF = "vcf"
    AUTO = "auto"


class GenotypeData(BaseModel):
    """Container for loaded genotype data."""

    rsid: str
    chromosome: str
    position: int
    allele1: str
    allele2: str
    genotype: str

    model_config = ConfigDict(frozen=True)


class DNADataset(BaseModel):
    """Container for a complete DNA dataset."""

    format: DataFormat
    source_file: str
    snp_count: int
    dataframe: pd.DataFrame

    model_config = ConfigDict(arbitrary_types_allowed=True)

    _genotype_map: dict[str, str] | None = PrivateAttr(default=None)

    def _get_genotype_map(self) -> dict[str, str]:
        """Lazily build an O(1) rsid -> genotype lookup map (first occurrence wins)."""
        if self._genotype_map is None:
            df = self.dataframe
            if df.empty or "rsid" not in df.columns or "genotype" not in df.columns:
                self._genotype_map = {}
            else:
                dedup = df.drop_duplicates(subset="rsid", keep="first")
                self._genotype_map = {
                    str(rsid): str(gt)
                    for rsid, gt in zip(dedup["rsid"], dedup["genotype"], strict=False)
                }
        return self._genotype_map

    def get_genotype(self, rsid: str) -> str | None:
        """Get genotype for a specific rsID."""
        return self._get_genotype_map().get(rsid)

    def get_rsids(self) -> set[str]:
        """Get set of all rsIDs in the dataset."""
        return set(self._get_genotype_map().keys())

    def filter_by_rsids(self, rsids: list[str]) -> pd.DataFrame:
        """Filter dataset to specific rsIDs."""
        if self.dataframe.empty or "rsid" not in self.dataframe.columns:
            return self.dataframe.iloc[0:0]
        return self.dataframe[self.dataframe["rsid"].isin(rsids)]


class BaseLoader(ABC):
    """Abstract base class for DNA data loaders."""

    @abstractmethod
    def load(self, filepath: Path) -> pd.DataFrame:
        """Load DNA data from file."""

    @abstractmethod
    def detect(self, filepath: Path) -> bool:
        """Check if this loader can handle the file."""

    def _normalize_dataframe(self, df: pd.DataFrame) -> pd.DataFrame:
        """Normalize column names and ensure genotype and allele columns exist."""
        df.columns = df.columns.str.lower().str.strip()

        column_mapping = {
            "snpid": "rsid",
            "snp": "rsid",
            "marker": "rsid",
            "chr": "chromosome",
            "chrom": "chromosome",
            "pos": "position",
            "alleles": "genotype",
            "result": "genotype",
        }
        df = df.rename(columns=column_mapping)

        if "genotype" not in df.columns and "allele1" in df.columns and "allele2" in df.columns:
            df["genotype"] = df["allele1"].astype(str) + df["allele2"].astype(str)

        if "genotype" in df.columns and ("allele1" not in df.columns or "allele2" not in df.columns):
            gt = df["genotype"].astype(str)
            df["allele1"] = gt.str[0]
            df["allele2"] = gt.str[1:].str.strip()
            df.loc[df["allele2"] == "", "allele2"] = df.loc[df["allele2"] == "", "allele1"]

        return df


class AncestryDNALoader(BaseLoader):
    """Loader for AncestryDNA raw data files."""

    def detect(self, filepath: Path) -> bool:
        """Detect AncestryDNA format by checking file structure."""
        try:
            with filepath.open("r") as f:
                for line in f:
                    if line.startswith("#"):
                        if "AncestryDNA" in line:
                            return True
                    else:
                        parts = line.strip().split("\t")
                        if len(parts) == 5:  # rsid, chr, pos, allele1, allele2
                            return True
                        break
        except Exception:
            pass
        return False

    def load(self, filepath: Path) -> pd.DataFrame:
        """Load AncestryDNA format file by streaming directly into pandas."""
        has_header = False
        with filepath.open("r") as f:
            for line in f:
                stripped = line.strip()
                if not stripped or stripped.startswith("#"):
                    continue
                if stripped.lower().startswith("rsid"):
                    has_header = True
                break

        if has_header:
            df = pd.read_csv(
                filepath,
                sep="\t",
                comment="#",
                header=0,
                dtype={
                    "rsid": str,
                    "chromosome": str,
                    "position": int,
                    "allele1": str,
                    "allele2": str,
                },
                na_filter=False,
            )
            df.columns = df.columns.str.lower().str.strip()
        else:
            df = pd.read_csv(
                filepath,
                sep="\t",
                comment="#",
                header=None,
                names=["rsid", "chromosome", "position", "allele1", "allele2"],
                dtype={
                    "rsid": str,
                    "chromosome": str,
                    "position": int,
                    "allele1": str,
                    "allele2": str,
                },
                na_filter=False,
            )

        df["genotype"] = df["allele1"] + df["allele2"]
        return df


class TwentyThreeMeLoader(BaseLoader):
    """Loader for 23andMe raw data files."""

    def detect(self, filepath: Path) -> bool:
        """Detect 23andMe format."""
        try:
            with filepath.open("r") as f:
                for line in f:
                    if line.startswith("#"):
                        if "23andMe" in line:
                            return True
                    else:
                        parts = line.strip().split("\t")
                        if len(parts) == 4:
                            return True
                        break
        except Exception:
            pass
        return False

    def load(self, filepath: Path) -> pd.DataFrame:
        """Load 23andMe format file."""
        df = pd.read_csv(
            filepath,
            sep="\t",
            comment="#",
            names=["rsid", "chromosome", "position", "genotype"],
            dtype={
                "rsid": str,
                "chromosome": str,
                "position": int,
                "genotype": str,
            },
            na_filter=False,
        )
        df["allele1"] = df["genotype"].str[0]
        df["allele2"] = df["genotype"].str[1:].str.strip()
        df.loc[df["allele2"] == "", "allele2"] = df.loc[df["allele2"] == "", "allele1"]
        return df


class MyHeritageLoader(BaseLoader):
    """Loader for MyHeritage raw data files."""

    def detect(self, filepath: Path) -> bool:
        """Detect MyHeritage format."""
        try:
            with filepath.open("r") as f:
                for line in f:
                    if "MyHeritage" in line:
                        return True
                    if not line.startswith("#"):
                        if "RSID" in line.upper():
                            return True
                        break
        except Exception:
            pass
        return False

    def load(self, filepath: Path) -> pd.DataFrame:
        """Load MyHeritage format file."""
        df = pd.read_csv(
            filepath,
            comment="#",
            dtype=str,
            na_filter=False,
        )
        df = self._normalize_dataframe(df)
        if "position" in df.columns:
            df["position"] = pd.to_numeric(df["position"], errors="coerce").fillna(0).astype(int)
        return df


class VCFLoader(BaseLoader):
    """Loader for VCF (Variant Call Format) files."""

    def __init__(
        self,
        sample: str | int | None = None,
        include_filtered: bool = False,
    ) -> None:
        self.sample = sample
        self.include_filtered = include_filtered
        self.warnings: list[str] = []

    def detect(self, filepath: Path) -> bool:
        """Detect VCF format."""
        try:
            is_gz = str(filepath).endswith(".gz")
            with gzip.open(filepath, "rt") if is_gz else filepath.open("r") as f:
                for line in f:
                    if line.startswith("##fileformat=VCF"):
                        return True
                    if not line.startswith("#"):
                        break
        except Exception:
            pass
        return False

    def load(self, filepath: Path) -> pd.DataFrame:
        """Load VCF format file.

        Raises:
            ValueError: If the file is missing a ##fileformat=VCF header or #CHROM line.
        """
        self.warnings = []
        is_gz = str(filepath).endswith(".gz")

        has_fileformat = False
        header_cols: list[str] = []
        sample_idx: int | None = None
        rows: list[dict[str, object]] = []

        with gzip.open(filepath, "rt") if is_gz else filepath.open("r") as f:
            for line in f:
                if line.startswith("##"):
                    if line.startswith("##fileformat=VCF"):
                        has_fileformat = True
                    continue
                if line.startswith("#CHROM"):
                    header_cols = line.strip().split("\t")
                    continue

                if not has_fileformat:
                    raise ValueError(f"VCF file missing ##fileformat=VCF header: {filepath}")
                if not header_cols:
                    raise ValueError(f"VCF file missing #CHROM header line: {filepath}")

                if sample_idx is None:
                    sample_idx = self._resolve_sample_index(header_cols)

                parsed = self._parse_data_row(line, sample_idx)
                if parsed is not None:
                    rows.append(parsed)

        if not has_fileformat:
            raise ValueError(f"VCF file missing ##fileformat=VCF header: {filepath}")
        if not header_cols:
            raise ValueError(f"VCF file missing #CHROM header line: {filepath}")

        if not rows:
            return pd.DataFrame(columns=STANDARD_COLUMNS)
        return pd.DataFrame(rows)

    def _resolve_sample_index(self, header_cols: list[str]) -> int:
        """Return the column index for the chosen sample."""
        sample_names = header_cols[9:]
        if not sample_names:
            raise ValueError("VCF file has no sample columns")

        if self.sample is None:
            return 9

        if isinstance(self.sample, int):
            if self.sample < 0 or self.sample >= len(sample_names):
                raise ValueError(
                    f"Sample index {self.sample} out of range "
                    f"(file has {len(sample_names)} samples)"
                )
            return 9 + self.sample

        if self.sample in sample_names:
            return 9 + sample_names.index(self.sample)
        if self.sample.isdigit():
            idx = int(self.sample)
            if 0 <= idx < len(sample_names):
                return 9 + idx
            raise ValueError(
                f"Sample index {idx} out of range (file has {len(sample_names)} samples)"
            )
        raise ValueError(f"Sample '{self.sample}' not found. Available samples: {sample_names}")

    def _parse_data_row(
        self,
        line: str,
        sample_idx: int,
    ) -> dict[str, object] | None:
        """Parse a single VCF data row, returning None if the row should be skipped."""
        parts = line.strip().split("\t")

        if len(parts) <= sample_idx:
            self.warnings.append(f"Row too short, skipping: {line.strip()!r}")
            return None

        chrom = parts[0]

        try:
            pos = int(parts[1])
        except ValueError:
            self.warnings.append(f"Invalid position '{parts[1]}', skipping row")
            return None

        filter_val = parts[6]
        if not self.include_filtered and filter_val not in ("PASS", "."):
            return None

        rsid = parts[2] if parts[2] != "." else f"{chrom}_{pos}"
        ref = parts[3]
        alts = parts[4].split(",")
        alleles_list = [ref] + alts

        format_fields = parts[8].split(":")
        if "GT" not in format_fields:
            self.warnings.append(f"No GT in FORMAT for row at {chrom}:{pos}, skipping")
            return None
        gt_field_idx = format_fields.index("GT")

        sample_fields = parts[sample_idx].split(":")
        gt = sample_fields[gt_field_idx]
        gt_parts = gt.replace("|", "/").split("/")

        resolved: list[str] = []
        for g in gt_parts:
            try:
                idx = int(g)
            except ValueError:
                resolved.append("?")
                self.warnings.append(f"Non-integer GT allele '{g}' at {chrom}:{pos}")
                continue
            if idx < 0 or idx >= len(alleles_list):
                resolved.append("?")
                self.warnings.append(
                    f"GT index {idx} out of range at {chrom}:{pos} (alleles: {alleles_list})"
                )
            else:
                resolved.append(alleles_list[idx])

        allele1 = resolved[0] if resolved else "?"
        allele2 = resolved[1] if len(resolved) > 1 else allele1

        return {
            "rsid": rsid,
            "chromosome": chrom,
            "position": pos,
            "allele1": allele1,
            "allele2": allele2,
            "genotype": allele1 + allele2,
        }


# Registry of loaders
LOADERS: dict[DataFormat, BaseLoader] = {
    DataFormat.ANCESTRY_DNA: AncestryDNALoader(),
    DataFormat.TWENTY_THREE_ME: TwentyThreeMeLoader(),
    DataFormat.MY_HERITAGE: MyHeritageLoader(),
    DataFormat.VCF: VCFLoader(),
}


def detect_format(filepath: Path) -> DataFormat | None:
    """Auto-detect the format of a DNA data file."""
    for format_type, loader in LOADERS.items():
        if loader.detect(filepath):
            return format_type
    return None


def load_dna_data(
    filepath: str | Path,
    format: DataFormat = DataFormat.AUTO,
    *,
    sample: str | int | None = None,
    include_filtered: bool = False,
) -> DNADataset:
    """
    Load DNA data from various file formats.

    Args:
        filepath: Path to the DNA data file
        format: Data format (auto-detected if not specified)
        sample: VCF sample name or 0-based index (VCF format only)
        include_filtered: Keep non-PASS VCF rows (VCF format only)

    Returns:
        DNADataset containing the loaded genotypes

    Raises:
        ValueError: If format cannot be detected or is unsupported
    """
    filepath = Path(filepath)

    if not filepath.exists():
        raise FileNotFoundError(f"DNA data file not found: {filepath}")

    if format == DataFormat.AUTO:
        detected = detect_format(filepath)
        if detected is None:
            raise ValueError(
                f"Could not auto-detect format for {filepath}. "
                "Please specify format explicitly."
            )
        format = detected

    if format == DataFormat.VCF:
        loader: BaseLoader = VCFLoader(sample=sample, include_filtered=include_filtered)
    else:
        registered = LOADERS.get(format)
        if registered is None:
            raise ValueError(f"Unsupported format: {format}")
        loader = registered

    df = loader.load(filepath)

    return DNADataset(
        format=format,
        source_file=str(filepath),
        snp_count=len(df),
        dataframe=df,
    )
