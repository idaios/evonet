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
