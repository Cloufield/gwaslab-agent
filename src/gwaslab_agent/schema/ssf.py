"""Column layout shared by the GWAS-SSF exporter and validator."""

SSF_EFFECT_FIELDS = ("beta", "odds_ratio", "hazard_ratio", "z-score")
SSF_PVALUE_FIELDS = ("p_value", "neg_log_10_p_value")
SSF_CHROMOSOME = r"(?:[1-9]|1[0-9]|2[0-5])"
SSF_RSID_PATTERN = r"rs[0-9]+"
SSF_VARIANT_ID_PATTERN = rf"{SSF_CHROMOSOME}_[0-9]*[1-9][0-9]*_(?:[ACGT]+_[ACGT]+|LONG_STRING)"


def ssf_field_order(effect: str, significance: str) -> tuple[str, ...]:
    """Return the eight positional columns of a GWAS-SSF header."""
    return (
        "chromosome",
        "base_pair_location",
        "effect_allele",
        "other_allele",
        effect,
        "standard_error",
        "effect_allele_frequency",
        significance,
    )
