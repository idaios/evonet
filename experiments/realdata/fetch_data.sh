#!/bin/sh
# Download the public datasets used by analyze_gfp.py and analyze_lagator.py
# into results/realdata/ (git-ignored). Run from the repository root.
set -eu
D=results/realdata
mkdir -p "$D/gfp" "$D/promoter"

# Gonzalez Somermeyer et al. 2022, eLife 11:e75842 (doi:10.7554/eLife.75842), GPL-3 repository.
# analyze_gfp.py uses the final published tables (data/final_datasets), not the ML copies.
G=https://raw.githubusercontent.com/aequorea238/Orthologous_GFP_Fitness_Peaks/HEAD/data/final_datasets
for f in amacGFP_cgreGFP_ppluGFP2__final_aminoacid_genotypes_to_brightness.csv \
         avGFP__rf_aminoacid_genotypes_to_brightness.csv \
         avGFP_amacGFP_cgreGFP_ppluGFP2__wt_and_synonymous_barcodes.csv; do
    curl -sSL -o "$D/gfp/$f" "$G/$f"
done

# Lagator et al. 2017, eLife 6:e25192 (doi:10.7554/eLife.25192), Figure 3 source data 1.
curl -sSL -o "$D/promoter/lagator_fig3-data1.xlsx" \
     https://cdn.elifesciences.org/articles/25192/elife-25192-fig3-data1-v2.xlsx

# Kemble et al. 2020, Sci Adv 6:eabb2236 (doi:10.1126/sciadv.abb2236), Data S1, from the Europe PMC
# supplementary archive (the PMC and publisher pages sit behind a browser check).
mkdir -p "$D/promoter/kemble_s1"
curl -sSL -o "$D/promoter/kemble_supp.zip" \
     "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC7269641/supplementaryFiles?includeInlineImage=false"
unzip -o -q "$D/promoter/kemble_supp.zip" -d "$D/promoter/kemble_s1"

# Papkou et al. 2023, Science 382:eadh3860 (doi:10.1126/science.adh3860): E. coli DHFR (folA)
# 9-nt combinatorial landscape, Zenodo 13837982 (CC BY 4.0), processed fitness table.
mkdir -p "$D/papkou"
curl -sSL -o "$D/papkou/fitness_data_wt.csv" \
     "https://zenodo.org/records/13837982/files/fitness_data_wt.csv?download=1"

# Costanzo et al. 2016, Science 353:aaf1420 (doi:10.1126/science.aaf1420): Data File S1 (pair-wise
# SMF, DMF, epsilon; 2016 release, same as Dryad doi:10.5061/dryad.4291s) and S12 (complex standard),
# from the Boone lab supplement site. S1 is 432 MB zipped, 1.6 GB unzipped.
mkdir -p "$D/costanzo"
C="https://boonelab.ccbr.utoronto.ca/supplement/costanzo2016/data_files"
curl -sSL -o "$D/costanzo/S1_pairwise.zip" \
     "$C/Data%20File%20S1_Raw%20genetic%20interaction%20datasets:%20Pair-wise%20interaction%20format.zip"
unzip -o -q -j "$D/costanzo/S1_pairwise.zip" -d "$D/costanzo/S1"
curl -sSL -o "$D/costanzo/S12_complex_standard.xlsx" "$C/Data%20File%20S12_Protein%20complex%20standard.xlsx"

# Vaishnav et al. 2022, Nature 603:455 (doi:10.1038/s41586-022-04506-6): measured designed test library
# (native fragments, random sequences and their single mutants, SC-Ura), GEO GSE163045 (2 MB).
mkdir -p "$D/vaishnav"
curl -sSL -o "$D/vaishnav/GSE163045_MolEvol_seq_data_SCUra_only.splitByOrigID.meanEL.min100Reads.txt.gz" \
     "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE163nnn/GSE163045/suppl/GSE163045_MolEvol_seq_data_SCUra_only.splitByOrigID.meanEL.min100Reads.txt.gz"
