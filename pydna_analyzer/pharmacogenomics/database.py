"""Curated CPIC pharmacogenomics gene and drug recommendation databases."""

from __future__ import annotations

from pydna_analyzer.pharmacogenomics.models import (
    CPICLevel,
    DrugRecommendation,
    GeneDefinition,
    MetabolizerPhenotype,
    StarAlleleDefinition,
)

# =============================================================================
# Gene Database (6 genes)
# =============================================================================

GENE_DEFINITIONS: dict[str, GeneDefinition] = {
    "CYP2C9": GeneDefinition(
        gene="CYP2C9",
        relevant_rsids=["rs1799853", "rs1057910"],
        star_alleles=[
            StarAlleleDefinition(
                name="*2",
                defining_snps={"rs1799853": "T"},
                activity_score=0.5,
                function="decreased function",
            ),
            StarAlleleDefinition(
                name="*3",
                defining_snps={"rs1057910": "C"},
                activity_score=0.0,
                function="no function",
            ),
        ],
        is_single_snp_gene=False,
        phenotype_thresholds={
            MetabolizerPhenotype.POOR.value: (0.0, 0.0),
            MetabolizerPhenotype.INTERMEDIATE.value: (0.25, 1.0),
            MetabolizerPhenotype.NORMAL.value: (1.5, 2.0),
        },
    ),
    "CYP2C19": GeneDefinition(
        gene="CYP2C19",
        relevant_rsids=["rs4244285", "rs4986893", "rs12248560"],
        star_alleles=[
            StarAlleleDefinition(
                name="*2",
                defining_snps={"rs4244285": "A"},
                activity_score=0.0,
                function="no function",
            ),
            StarAlleleDefinition(
                name="*3",
                defining_snps={"rs4986893": "A"},
                activity_score=0.0,
                function="no function",
            ),
            StarAlleleDefinition(
                name="*17",
                defining_snps={"rs12248560": "T"},
                activity_score=1.5,
                function="increased function",
            ),
        ],
        is_single_snp_gene=False,
        phenotype_thresholds={
            MetabolizerPhenotype.POOR.value: (0.0, 0.0),
            MetabolizerPhenotype.INTERMEDIATE.value: (0.5, 1.0),
            MetabolizerPhenotype.NORMAL.value: (1.5, 2.0),
            MetabolizerPhenotype.RAPID.value: (2.5, 2.5),
            MetabolizerPhenotype.ULTRARAPID.value: (3.0, 3.0),
        },
    ),
    "CYP2D6": GeneDefinition(
        gene="CYP2D6",
        relevant_rsids=["rs3892097", "rs1065852"],
        star_alleles=[
            StarAlleleDefinition(
                name="*4",
                defining_snps={"rs3892097": "A"},
                activity_score=0.0,
                function="no function",
            ),
            StarAlleleDefinition(
                name="*10",
                defining_snps={"rs1065852": "A"},
                activity_score=0.25,
                function="decreased function",
            ),
        ],
        is_single_snp_gene=False,
        phenotype_thresholds={
            MetabolizerPhenotype.POOR.value: (0.0, 0.0),
            MetabolizerPhenotype.INTERMEDIATE.value: (0.25, 1.0),
            MetabolizerPhenotype.NORMAL.value: (1.5, 2.0),
        },
    ),
    "TPMT": GeneDefinition(
        gene="TPMT",
        relevant_rsids=["rs1800460", "rs1142345"],
        star_alleles=[
            StarAlleleDefinition(
                name="*3A",
                defining_snps={"rs1800460": "A", "rs1142345": "C"},
                activity_score=0.0,
                function="no function",
            ),
            StarAlleleDefinition(
                name="*3B",
                defining_snps={"rs1800460": "A"},
                activity_score=0.0,
                function="no function",
            ),
            StarAlleleDefinition(
                name="*3C",
                defining_snps={"rs1142345": "C"},
                activity_score=0.0,
                function="no function",
            ),
        ],
        is_single_snp_gene=False,
        phenotype_thresholds={
            MetabolizerPhenotype.POOR.value: (0.0, 0.0),
            MetabolizerPhenotype.INTERMEDIATE.value: (0.5, 1.0),
            MetabolizerPhenotype.NORMAL.value: (1.5, 2.0),
        },
    ),
    "VKORC1": GeneDefinition(
        gene="VKORC1",
        relevant_rsids=["rs9923231"],
        star_alleles=[],
        is_single_snp_gene=True,
        phenotype_thresholds={},
    ),
    "COMT": GeneDefinition(
        gene="COMT",
        relevant_rsids=["rs4680"],
        star_alleles=[],
        is_single_snp_gene=True,
        phenotype_thresholds={},
    ),
}

# Forward-strand (ref, alt) allele pairs for all curated PGx SNPs (all non-palindromic)
SNP_ALLELE_PAIRS: dict[str, tuple[str, str]] = {
    "rs1799853": ("C", "T"),
    "rs1057910": ("A", "C"),
    "rs4244285": ("G", "A"),
    "rs4986893": ("G", "A"),
    "rs12248560": ("C", "T"),
    "rs3892097": ("G", "A"),
    "rs1065852": ("G", "A"),
    "rs1800460": ("G", "A"),
    "rs1142345": ("T", "C"),
    "rs9923231": ("G", "A"),
    "rs4680": ("G", "A"),
}

# Single-SNP genotype-to-phenotype maps
VKORC1_PHENOTYPE_MAP: dict[str, MetabolizerPhenotype] = {
    "GG": MetabolizerPhenotype.NORMAL_SENSITIVITY,
    "GA": MetabolizerPhenotype.INTERMEDIATE_SENSITIVITY,
    "AG": MetabolizerPhenotype.INTERMEDIATE_SENSITIVITY,
    "AA": MetabolizerPhenotype.HIGH_SENSITIVITY,
}

COMT_PHENOTYPE_MAP: dict[str, MetabolizerPhenotype] = {
    "GG": MetabolizerPhenotype.HIGH_ACTIVITY,
    "GA": MetabolizerPhenotype.INTERMEDIATE_ACTIVITY,
    "AG": MetabolizerPhenotype.INTERMEDIATE_ACTIVITY,
    "AA": MetabolizerPhenotype.LOW_ACTIVITY,
}

# =============================================================================
# Drug Recommendations Database
# =============================================================================

DRUG_RECOMMENDATIONS: list[DrugRecommendation] = [
    # CYP2C19 — clopidogrel
    DrugRecommendation(
        drug_name="Clopidogrel",
        drug_class="Antiplatelet",
        gene="CYP2C19",
        phenotype=MetabolizerPhenotype.POOR,
        recommendation="Avoid clopidogrel. Use alternative antiplatelet therapy.",
        cpic_level=CPICLevel.STRONG,
        alternatives=["prasugrel", "ticagrelor"],
    ),
    DrugRecommendation(
        drug_name="Clopidogrel",
        drug_class="Antiplatelet",
        gene="CYP2C19",
        phenotype=MetabolizerPhenotype.INTERMEDIATE,
        recommendation="Reduced clopidogrel activation. Consider alternative antiplatelet.",
        cpic_level=CPICLevel.MODERATE,
        alternatives=["prasugrel", "ticagrelor"],
    ),
    DrugRecommendation(
        drug_name="Clopidogrel",
        drug_class="Antiplatelet",
        gene="CYP2C19",
        phenotype=MetabolizerPhenotype.ULTRARAPID,
        recommendation="Standard clopidogrel dosing expected to be effective.",
        cpic_level=CPICLevel.STRONG,
        alternatives=[],
    ),
    # CYP2C19 — PPIs
    DrugRecommendation(
        drug_name="Omeprazole",
        drug_class="Proton Pump Inhibitor",
        gene="CYP2C19",
        phenotype=MetabolizerPhenotype.POOR,
        recommendation="Decreased omeprazole clearance. Consider 50% dose reduction.",
        cpic_level=CPICLevel.MODERATE,
        alternatives=["rabeprazole (less CYP2C19 dependent)"],
    ),
    DrugRecommendation(
        drug_name="Omeprazole",
        drug_class="Proton Pump Inhibitor",
        gene="CYP2C19",
        phenotype=MetabolizerPhenotype.ULTRARAPID,
        recommendation="Increased omeprazole clearance. May need higher dose or alternative.",
        cpic_level=CPICLevel.OPTIONAL,
        alternatives=["rabeprazole", "pantoprazole"],
    ),
    # CYP2C9 — warfarin
    DrugRecommendation(
        drug_name="Warfarin",
        drug_class="Anticoagulant",
        gene="CYP2C9",
        phenotype=MetabolizerPhenotype.POOR,
        recommendation="Significantly reduced warfarin clearance. Use pharmacogenetic dosing algorithm. "
        "Expect 50-75% dose reduction from standard.",
        cpic_level=CPICLevel.STRONG,
        alternatives=["direct oral anticoagulants (DOACs)"],
    ),
    DrugRecommendation(
        drug_name="Warfarin",
        drug_class="Anticoagulant",
        gene="CYP2C9",
        phenotype=MetabolizerPhenotype.INTERMEDIATE,
        recommendation="Reduced warfarin clearance. Use pharmacogenetic dosing algorithm. "
        "Expect 20-40% dose reduction.",
        cpic_level=CPICLevel.STRONG,
        alternatives=["direct oral anticoagulants (DOACs)"],
    ),
    # CYP2C9 — NSAIDs
    DrugRecommendation(
        drug_name="Celecoxib",
        drug_class="NSAID",
        gene="CYP2C9",
        phenotype=MetabolizerPhenotype.POOR,
        recommendation="Reduced celecoxib metabolism. Use lowest effective dose or alternative.",
        cpic_level=CPICLevel.MODERATE,
        alternatives=["ibuprofen (partially CYP2C9)", "acetaminophen"],
    ),
    DrugRecommendation(
        drug_name="Celecoxib",
        drug_class="NSAID",
        gene="CYP2C9",
        phenotype=MetabolizerPhenotype.INTERMEDIATE,
        recommendation="Moderately reduced celecoxib metabolism. Use with caution.",
        cpic_level=CPICLevel.OPTIONAL,
        alternatives=["acetaminophen"],
    ),
    # CYP2D6 — codeine
    DrugRecommendation(
        drug_name="Codeine",
        drug_class="Opioid Analgesic",
        gene="CYP2D6",
        phenotype=MetabolizerPhenotype.POOR,
        recommendation="Codeine is ineffective (cannot convert to morphine). Avoid codeine and tramadol.",
        cpic_level=CPICLevel.STRONG,
        alternatives=["non-opioid analgesics", "morphine (with caution)"],
    ),
    DrugRecommendation(
        drug_name="Codeine",
        drug_class="Opioid Analgesic",
        gene="CYP2D6",
        phenotype=MetabolizerPhenotype.INTERMEDIATE,
        recommendation="Reduced codeine activation to morphine. May have decreased efficacy.",
        cpic_level=CPICLevel.MODERATE,
        alternatives=["non-opioid analgesics"],
    ),
    # CYP2D6 — tamoxifen
    DrugRecommendation(
        drug_name="Tamoxifen",
        drug_class="Selective Estrogen Receptor Modulator",
        gene="CYP2D6",
        phenotype=MetabolizerPhenotype.POOR,
        recommendation="Reduced tamoxifen activation to endoxifen. Consider alternative therapy.",
        cpic_level=CPICLevel.STRONG,
        alternatives=["aromatase inhibitors (postmenopausal)"],
    ),
    DrugRecommendation(
        drug_name="Tamoxifen",
        drug_class="Selective Estrogen Receptor Modulator",
        gene="CYP2D6",
        phenotype=MetabolizerPhenotype.INTERMEDIATE,
        recommendation="Moderately reduced endoxifen levels. Consider dose increase or alternative.",
        cpic_level=CPICLevel.MODERATE,
        alternatives=["aromatase inhibitors (postmenopausal)"],
    ),
    # TPMT — azathioprine / thiopurines
    DrugRecommendation(
        drug_name="Azathioprine",
        drug_class="Thiopurine Immunosuppressant",
        gene="TPMT",
        phenotype=MetabolizerPhenotype.POOR,
        recommendation="Extremely high risk of life-threatening myelosuppression. "
        "Avoid thiopurines or reduce dose by 90% with close monitoring.",
        cpic_level=CPICLevel.STRONG,
        alternatives=["mycophenolate mofetil", "alternative immunosuppressants"],
    ),
    DrugRecommendation(
        drug_name="Azathioprine",
        drug_class="Thiopurine Immunosuppressant",
        gene="TPMT",
        phenotype=MetabolizerPhenotype.INTERMEDIATE,
        recommendation="Increased risk of myelosuppression. Reduce starting dose by 30-50%.",
        cpic_level=CPICLevel.STRONG,
        alternatives=["dose-adjusted thiopurines with monitoring"],
    ),
    # VKORC1 — warfarin sensitivity
    DrugRecommendation(
        drug_name="Warfarin",
        drug_class="Anticoagulant",
        gene="VKORC1",
        phenotype=MetabolizerPhenotype.HIGH_SENSITIVITY,
        recommendation="High warfarin sensitivity. Requires significantly lower dose. "
        "Use pharmacogenetic dosing algorithm combining CYP2C9 and VKORC1.",
        cpic_level=CPICLevel.STRONG,
        alternatives=["direct oral anticoagulants (DOACs)"],
    ),
    DrugRecommendation(
        drug_name="Warfarin",
        drug_class="Anticoagulant",
        gene="VKORC1",
        phenotype=MetabolizerPhenotype.INTERMEDIATE_SENSITIVITY,
        recommendation="Intermediate warfarin sensitivity. Likely needs lower-than-average dose.",
        cpic_level=CPICLevel.STRONG,
        alternatives=["direct oral anticoagulants (DOACs)"],
    ),
    # COMT — opioid response
    DrugRecommendation(
        drug_name="Opioid Analgesics",
        drug_class="Pain Management",
        gene="COMT",
        phenotype=MetabolizerPhenotype.LOW_ACTIVITY,
        recommendation="Higher pain sensitivity and increased opioid requirements. "
        "May need dose adjustment. Monitor for efficacy.",
        cpic_level=CPICLevel.OPTIONAL,
        alternatives=["multimodal pain management", "non-opioid strategies"],
    ),
]
