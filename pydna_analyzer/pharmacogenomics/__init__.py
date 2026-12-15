"""
Pharmacogenomics module for star allele calling and drug response prediction.

Pipeline:
    DNADataset -> extract per-gene SNPs -> call star alleles -> form diplotype
               -> compute activity score -> predict phenotype -> lookup drug recs -> PGxResult
"""

from pydna_analyzer.pharmacogenomics.analyzer import PGxAnalyzer
from pydna_analyzer.pharmacogenomics.database import (
    COMT_PHENOTYPE_MAP,
    DRUG_RECOMMENDATIONS,
    GENE_DEFINITIONS,
    SNP_ALLELE_PAIRS,
    VKORC1_PHENOTYPE_MAP,
)
from pydna_analyzer.pharmacogenomics.models import (
    CPICLevel,
    DrugRecommendation,
    GeneDefinition,
    GeneResult,
    MetabolizerPhenotype,
    PGxResult,
    StarAlleleDefinition,
)

__all__ = [
    "COMT_PHENOTYPE_MAP",
    "CPICLevel",
    "DRUG_RECOMMENDATIONS",
    "DrugRecommendation",
    "GENE_DEFINITIONS",
    "GeneDefinition",
    "GeneResult",
    "MetabolizerPhenotype",
    "PGxAnalyzer",
    "PGxResult",
    "SNP_ALLELE_PAIRS",
    "StarAlleleDefinition",
    "VKORC1_PHENOTYPE_MAP",
]
