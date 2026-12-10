# Laminin transcripts and proteins in human spermatogenic dysfunction

This archive reproduces five figures and a graphical abstract. The data directory contains the plotted values, the human Slide-seq coordinates and the within-participant protein contrasts. All comparisons carry their original study labels. Transcript and protein cohorts comprise different participants.

## Reproduce the figures

Use Python 3.12 and the versions in requirements.txt. From the extracted archive run:

    python -m pip install -r requirements.txt
    python analyse_comparisons.py
    python plot_figures.py --output figures
    python graphical_abstract.py --output figures

The plotting scripts write PDF and TIFF files. The PDF uses searchable vector text and rasterises dense point layers. Figure 1 shows all adult reference cells and all source capture sites. Italic symbols identify human transcripts. Figure 4 labels measured proteins by laminin chain or nidogen name. The source tables retain the original gene identifiers.

## Spatial source and comparisons

Chen H et al. Dissecting mammalian spermatogenesis using spatial transcriptomics. Cell Reports (2021), 37:109915. https://doi.org/10.1016/j.celrep.2021.109915

The Chen laboratory repository links the human count matrices and coordinates under **Human**: https://github.com/thechenlab/Testis_Slide-seq . The authors' Human.7z archive has SHA-256 020ff4b8a032bddb3c750f94d451b3372df75c764d071033851559cd6bba3d28. To regenerate the bead table from their archive, extract it and run:

    python extract_spatial.py --human PATH_TO_EXTRACTED_Human --out data

The two arrays retain their deposited names, Puck5 and Puck6. Their published study describes healthy men aged 25 and 32. Rows of spatial_beads.tsv.gz are capture beads. The deposited x and y are native array coordinates. UMI is the deposited total library count. The four gene columns are raw counts. A transcript or marker is detected at one or more counts. Spatial detection rates are calculated within each array. The marker analysis uses pooled within-array depth-quintile weights to directly standardise marker-positive and marker-negative rates. These are descriptive site-level measurements.

## Data by figure

- Figure 1a–d uses reference_cells.tsv, myoid_scores.tsv and myoid_transcripts.tsv from GSE149512 and GSE153947. Figure 1e–g uses spatial_beads.tsv.gz, spatial_detection.tsv, spatial_standardised.tsv and spatial_depth_strata.tsv. The MYH11 and ACTA2 results are both supplied.
- Figure 2 uses Figure_2_bulk_scores.tsv, common_member_scores.tsv and Table_S36_all_30_member_evidence.tsv. Fixed-set membership is assessed for each biopsy cohort.
- Figure 3 uses ffpe_program_effects.tsv, matrix_program_effects.tsv, ffpe_donor_scores.tsv and matrix_donor_scores.tsv. The clinical contrasts for whole tissue and isolated matrix are distinct.
- Figure 4 uses tissue_proteins.tsv, relative_signal.tsv, published_proteins.tsv, protein_contrast_checks.tsv and protein_leave_one_out.tsv. Within each participant, the signal is the difference between log2-normalised β2 and γ3 abundance in PXD032722. Confidence intervals and Holm-adjusted tests refer to the full sample. The deletion table gives one estimate for each omitted man. The separate published group ratios come from Wang et al. https://doi.org/10.4103/aja2025114 .
- Figure 5 displays all 30 members of the fixed set across ten comparisons from Table_S36_all_30_member_evidence.tsv. An untested protein or transcript has its recorded measurement status.
- The graphical abstract uses the original myoid-state and whole-tissue histology estimates in Table_S36_all_30_member_evidence.tsv, plus the independently published β2 ratio from published_proteins.tsv.

## Earlier study inputs

Core analysis: https://github.com/DuXC/spermatogenic-laminin-transcriptomics/releases/tag/v0.3.0

Protein and member-level analyses: https://github.com/DuXC/spermatogenic-laminin-transcriptomics/releases/tag/supplementary-code-20261117

Earlier cellular and proteomic display tables: https://github.com/DuXC/spermatogenic-laminin-transcriptomics/releases/tag/figure-source-20261205

The project code is distributed under the repository's MIT licence. Attribute the original studies and repositories when reusing their measurements. SHA256SUMS lists the distributed file digests.
