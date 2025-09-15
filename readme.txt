urrent filtering criteria

Quality gate

Filter == PASS (enforced)

Variant Allele Fraction (VAF) ≥ 0.10 (10%)

Allelic Depths (AD): AltCount ≥ 8 and Depth ≥ 80

Functional effect

Keep protein-altering only: missense, nonsense/stop_gained, frameshift, splice_donor/acceptor

Drop synonymous / intronic / UTR / upstream / downstream

Germline exclusion

Population AF < 0.01 (1%) using the maximum across any AF-like columns (e.g., “Allele Frequency”, gnomAD/ExAC/1kG if present)

Exclude ClinVar Benign/Likely benign (NotBenign required)

Hotspot evidence (COSMIC)

In COSMIC? == True

COSMIC Sample Count ≥ 10
What VAF Represents
VAF is the percentage of sequencing reads that contain the variant allele compared to the total reads at that genomic position. For example, if you have 100 reads at a position and 15 contain the variant, the VAF would be 15%.
Why ≥10% Threshold is Used
1. Technical Reliability

Variants with very low VAF (<10%) are more likely to be sequencing artifacts, PCR errors, or technical noise
Higher VAF provides more confidence that the variant is real and not a false positive

2. Clinical Significance

In cancer genomics, a 10% VAF threshold helps ensure you're detecting variants that are present in a substantial portion of the tumor cells
Very low VAF variants might represent minor subclones that may not be clinically relevant for treatment decisions

3. Somatic vs. Germline Context

For somatic variants in tumors, 10% VAF accounts for:

Tumor purity (normal cell contamination)
Tumor heterogeneity (not all cancer cells carry the same mutations)
Technical sensitivity limitations



4. Actionability

Since your pipeline includes therapeutic flagging, variants need sufficient VAF to potentially impact treatment decisions


Gene views (after filtering)

Everything that passes goes into:

Per-sample hotspots (all genes)

Stated genes view (STAT1/3/6, PPARG, …, IKZF4)

Other major oncogenes view (TP53, KRAS, BRAF, …)

Therapeutic flags (not a hard filter)

A variant is flagged as actionable if any therapy/evidence fields are populated (e.g., Drug / DrugBank / Evidence / OncoKB / CIViC if present).

These flags populate ACTIONABLE_VARIANTS and STATED_GENES_ACTIONABLE outputs.