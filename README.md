# Quinolizidine alkaloid biosynthetic gene candidates: comparative locus-state census

Data and code package accompanying the manuscript "Comparative evolutionary genomics of quinolizidine alkaloid biosynthetic gene candidates across nine *Lupinus* species" (Annals of Botany, in preparation).

## Contents
- `data/species_gene_states_400.tsv` — Species × gene state table (400 combinations) (20 species × 20 genes: state A–U, identity, query coverage, coordinates, locus counts)
- `data/outgroup_cells_100_final.tsv` — Outgroup state table (100 combinations) (5 species × 20 genes)
- `data/species_gene_matrix_final.tsv` — species × gene matrix of states and locus counts
- `data/breakdown_summary.tsv`, `data/step_gene_unit_correspondence.tsv` — summaries and 15-step/20-gene correspondence
- `data/genome_quality_table.tsv` — assembly accessions, levels and annotation availability for the 25 sampled species
- `data/phenotype_inventory.tsv` — QA phenotype inventory with evidence levels
- `data/reference_gene_table.tsv` — 20 reference genes (Gene IDs confirmed from Mancinotti et al., Science 2026, Tables S1–S3/Data S1)
- `sequences/` — candidate model sequences and reference protein sequences
- `trees/` — MLPL, IRED, CYP71D189 and family gene trees (Newick; FastTree SH-like support)
- `scripts/` — search, classification and integration scripts
- `figures/` — manuscript figures (PNG)

## Interpretation limits
State A is a full-length homologous candidate, not proof of enzyme function. Non-detection (D) is not proof of gene loss or loss of biosynthetic capacity. Locus counts are operational detection counts under the stated search conditions.

## Release status
Prepared 2026-12-30 for release on GitHub with archival on Zenodo. Repository URL and Zenodo DOI to be inserted on release.

## Licence
Creative Commons Attribution 4.0 International (CC BY 4.0); see the `LICENSE` file in this repository. The same CC BY 4.0 licence is to be selected for the Zenodo archival deposit, so the GitHub release and the Zenodo record carry identical terms. You may share and adapt the material for any purpose, provided appropriate credit is given.

## Author
Yuki Fukaya, Independent Researcher, Higashiōmi, Japan. ORCID: 0009-0001-0285-6756. E-mail: fkyn1220@gmail.com
