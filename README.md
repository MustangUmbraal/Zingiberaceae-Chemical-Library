# Zingiberaceae Chemical Library (ZCL)

**Release v1.0.0 — source-bounded chemical data and computational toxicology results**

A curated, traceable collection of chemical structures associated with Zingiberaceae in LOTUS and Wikidata, with COCONUT cross-references where available. This is not an exhaustive inventory or a uniformly primary-source-verified isolation database. The release retains source conflicts rather than silently deleting them.

## Contents

| File or directory | Contents |
|---|---|
| `data/parent_manifest.csv` | 2,625 distinct parent structures, names, SMILES, InChIKeys, taxon/occurrence metadata, DOI references, QC flags |
| `data/analysis_units.csv` | 1,724 constitutional units, chemotype labels, scaffolds, descriptors and prediction status; 1,723 in the primary analysis |
| `chemotypes/chemotype_characterization.csv` | 24 recurrent Butina chemotypes (847 members), membership and medoid records |
| `chemotypes/medoids.csv` | 24 medoid structures with SMILES, connectivity and mean intracluster similarity |
| `toxicity/` | Frozen model input variants, prediction outputs, status and endpoint definitions; 1,725 variants × 19 model-endpoint pairs |
| `statistics/` | 120 primary comparisons, physicochemical adjustment, overlap, clustering and representation sensitivity; secondary analyses |
| `evidence/` | Targeted representative panel, botanical provenance and experimental evidence records |
| `scripts/verify_release.py` | Integrity, accounting and optional primary Mann–Whitney/BH recomputation |
| `SOURCE_MANIFEST.csv` | Source path, Git blob SHA-1 and SHA-256 of exact exported artifacts |
| `SHA256SUMS` | SHA-256 integrity checks for release files |

## Scientific use

Constitutional units are grouped using the first InChIKey block. This is a statistical representation choice, not evidence of biological equivalence between stereoisomers. The 24 primary chemotypes are outcome-blind Morgan/Butina fingerprint groups at Tanimoto similarity 0.40 (minimum 15 members), not a universal classification of scaffolds. Medoids represent individual constitutional structures, not a common scaffold shared by every member.

Primary analysis: five ADMET-AI v2.0.1 outputs (DILI, AMES, Carcinogens_Lagunin, hERG and LD50_Zhu), 24 × 5 two-sided Mann–Whitney tests, BH correction across all 120 tests. 80/120 met q<0.05. Among these, 52 retained direction and significance after physicochemical adjustment, 80 after direct training-source overlap exclusion, and 31 retained direction with matching clusters at both neighboring thresholds. 63/80 had nominal p_perm<0.05 in a separate median-difference permutation sensitivity analysis. The intersection of the three robustness criteria (22 associations) was used to allocate targeted review, not as an independent discovery family.

Predictions and statistical separation do not establish measured toxicity, clinical risk or confirmed mechanisms. CToxPred2 is a correlated hERG sensitivity model, not independent replication. Tox21 outputs are exploratory assay-level signals. Source annotations are traceable but may contain errors, including the documented CHEM-0008 citation–taxon mismatch. The library should not be used as a confirmed botanical-occurrence reference without appropriate source review.

## Verify and reuse

```bash
python scripts/verify_release.py
# Optional: install SciPy and independently recompute the 120 primary rank tests
python -m pip install scipy
python scripts/verify_release.py --recompute-primary
```

The verification script checks the exported data and primary test accounting. It is not the entire original workflow: full upstream code, model checkpoints, training corpora, clustering regeneration, bootstrap/permutation generation, receptor structures and docking files are not included in this initial release. No TASK-024 full-library docking or later analyses are included.

## Source and attribution

See `DATA_SOURCES.md`, `LICENSE_DATA.md`, `LICENSE_CODE` and `LICENSE_NOTICE.md` for provenance and reuse conditions. Frozen source commit: `479730e17868e23efad2087ede5797b61191bb7f`. The package is derived from the original version-controlled research artifacts; no model inference or docking was rerun to assemble it. A formal article citation and archival DOI should be added after they exist.
