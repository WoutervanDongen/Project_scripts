#!/bin/python3

import os
from pathlib import Path
import pandas as pd

input_path = "/trinity/csbdevel/wvdongen/Round1_results/Ubiquitin/Order/selected_scoring_results_total.tsv"
output_dir = "/trinity/csbdevel/wvdongen/Round1_results/Ubiquitin/Order"
filename = "Ubiquitin_round1_fasta_order.txt"

results_df = pd.read_csv(input_path, sep='\t')
name_seq_df = results_df[["Bindcraft/Prodigy_ID","Binder_Sequence"]]
output_path = Path(output_dir) / filename
with output_path.open("w", encoding="utf-8") as output_file:
    for row in name_seq_df.itertuples(index=False, name=None):
        gene_name = "" if pd.isna(row[0]) else f">{row[0]}"
        sequence = "" if pd.isna(row[1]) else str(row[1])
        output_file.write(f"{gene_name}\n{sequence}")
        output_file.write("\n\n")

print(f"Wrote rows to {output_path}")

