# Amyloid-Tau Joint Molecular Network Maps in Alzheimer's Disease (JMN-96)

This dataset contains 96 joint molecular networks (JMNs) identified using high-order joint independent component analysis of paired florbetapir (amyloid) and flortaucipir (tau) PET scans from the Alzheimer's Disease Neuroimaging Initiative (ADNI).

Each JMN consists of two modality-specific spatial maps, MN-amyloid and MN-tau, representing coordinated patterns of variation across paired PET observations.

**What the maps represent:** These maps identify brain regions where amyloid and tau PET signals covary across individuals, capturing coordinated patterns of the two pathologies at a whole-brain level. The paired maps show the spatial contribution of each pathology to a joint network, which may involve overlapping brain regions or distinct anatomical territories. Thus, the maps characterize shared variation between amyloid and tau without requiring them to be spatially co-localized.

## Release Contents

- **MNs_amyloid/** — 96 amyloid spatial maps in NIfTI format.
- **MNs_tau/** — 96 tau spatial maps in NIfTI format.
- **labels_amyloid_tau_JMNs.xlsx** — Component identifiers, spatial localization classes, functional domain and subdomain labels, and Pearson spatial correlations between paired amyloid and tau maps.

Corresponding amyloid and tau maps share the same JMN identifier (e.g., `JMN001_MN-amyloid.nii` and `JMN001_MN-tau.nii`).

## Imaging and Decomposition

- **Source:** Alzheimer's Disease Neuroimaging Initiative (ADNI)
- **Sample:** 378 paired PET observations from 320 participants (CN, MCI, and AD)
- **Image space:** MNI305, 3-mm isotropic resolution
- **Decomposition:** High-order joint ICA (100 estimated components; 20 ICASSO repetitions)
- **Retained components:** 96 following exclusion of four artifactual components

## Reference and Citation

Bimali, B., Chen, J., & Iraji, A. (2026). *Amyloid-Tau PET Fusion Reveals Covarying Network Territories Linked to Disease Stage, Cognition, and APOE4 in Alzheimer's Disease*. bioRxiv. https://doi.org/10.64898/2026.08.11.744123

**Preprint:** https://www.biorxiv.org/content/10.64898/2026.08.11.744123v1

When using these molecular maps, please cite the above preprint.

**Data acknowledgment:** The molecular maps were derived from ADNI data. Public redistribution is subject to applicable ADNI data-use requirements.
