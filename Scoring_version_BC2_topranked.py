#!/bin/python3

import argparse
import os
import re
from pathlib import Path
import pandas as pd


# Define command line arguments:

def _read_cmd_line_args() -> argparse.Namespace:
    # Define and parse the command line argument
    parser = argparse.ArgumentParser()
    parser.add_argument(
        '--Output_dir',
        help = 'Directory where to save the output files',
        type = str,
        required = True,
    )
    parser.add_argument(
        '--Bindcraft_path',
        help = 'Directory containing the RANKED PDB files of Bindcraft-created binders',
        type = str,
        required = True,
    )
    parser.add_argument(
        '--Haddock_path',
        help = 'File containing the Haddock Caprieval scoring of the binders',
        type = str,
        required = True,
    )
    parser.add_argument(
        '--Prodigy_path',
        help = 'File containing the Prodigy scoring of the binders',
        type = str,
        required = True,
    )
    parser.add_argument(
        '--Conversion_path',
        help = 'Traceback file containing info about the conversion between Bindcraft and Haddock binder names',
        type = str,
        required = True,
    )
    parser.add_argument(
        '--Threshold',
        help = 'Number of binders to be kept',
        type = int,
        required = True,
    )
    return parser.parse_args()


# Core of script
# --------------------------------
# LOAD DATA IN DATAFRAMES, INDEPENDENTLY RETRIEVABLE OR AS MERGED DF

# For Bindcraft files:
def Bindcraft_extract(Bindcraft_path):
    Bindcraft_df_complete = pd.read_csv(Bindcraft_path, sep=",")
    Bindcraft_df_complete = Bindcraft_df_complete.rename(columns={"design": "Bindcraft_ID"})
    Bindcraft_df_complete = Bindcraft_df_complete.rename(columns={"rank": "Bindcraft_ranking"})
    #Bindcraft_df_complete["Bindcraft_ID"] = Bindcraft_df_complete["Bindcraft_ID"].str.extract(r".*_(l\d+_.*)_seq\d")
    #Bindcraft_df_all_numerical = Bindcraft_df_complete.drop(columns=["Binder_Sequence", "Interface_Binder_Residues", "Interface_Target_Residues", "hash", "settings_core", "settings_modality"])
    #Bindcraft_df = Bindcraft_df_complete[["Bindcraft_ID", "Bindcraft_ranking"]]
    return Bindcraft_df_complete

# For Haddock files:
def Haddock_extract(Haddock_path):
    Haddock_df_complete = pd.read_csv(Haddock_path, sep="\t")
    Haddock_df_complete = Haddock_df_complete.rename(columns={"model": "Haddock_ID"})
    Haddock_df_complete = Haddock_df_complete.rename(columns={"score": "Haddock_score"})
    Haddock_df_complete = Haddock_df_complete.rename(columns={"caprieval_rank": "Haddock_ranking"})
    Haddock_df_complete["Haddock_ID"] = Haddock_df_complete["Haddock_ID"].str.extract(r".*(emscoring_\d+)\.pdb")
    Haddock_df_complete = Haddock_df_complete.sort_values(by="Haddock_ranking")
    #Haddock_df = Haddock_df_complete[["Haddock_ID", "Haddock_score"]]       # Possible to add more paramters (adjust scoring!)
    return Haddock_df_complete

# For Prodigy files:
def Prodigy_extract(Prodigy_path):
    Prodigy_df = pd.read_csv(Prodigy_path, sep="\t", header=None, names=["Prodigy_ID", "Prodigy_score"])
    #Prodigy_df["Prodigy_ID"] = Prodigy_df["Prodigy_ID"].str.extract(r".*_(l\d+_s\d+_mpnn\d+).*")
    Prodigy_df = Prodigy_df.sort_values(by="Prodigy_score")
    Prodigy_df["Prodigy_ranking"] = range(1, len(Prodigy_df) + 1)
    return Prodigy_df

# For conversion files:
def Make_conversion_file(Conversion_path):
    Conversion_df = pd.read_csv(Conversion_path, sep="\t")
    Conversion_df = Conversion_df.drop(columns=["1_emscoring_rank"])
    Conversion_df = Conversion_df.rename(columns={"00_topo1": "Bindcraft/Prodigy_ID"})
    Conversion_df = Conversion_df.rename(columns={"1_emscoring": "Haddock_ID"})
    Conversion_df["Bindcraft/Prodigy_ID"] = Conversion_df["Bindcraft/Prodigy_ID"].str.extract(r"(.*)_from_.*")
    Conversion_df["Haddock_ID"] = Conversion_df["Haddock_ID"].str.extract(r".*(emscoring_\d+)\.pdb")
    return Conversion_df

# Merge the dataframes:
def Merge_scoring_dfs(Bindcraft_path, Haddock_path, Prodigy_path, Conversion_path):
    Bindcraft_df = Bindcraft_extract(Bindcraft_path)
    Haddock_df = Haddock_extract(Haddock_path)
    Prodigy_df = Prodigy_extract(Prodigy_path)
    Conversion_df = Make_conversion_file(Conversion_path)
    Bindcraft_Prodigy_df = pd.merge(Bindcraft_df, Prodigy_df, left_on="Bindcraft_ID", right_on="Prodigy_ID", how="left").drop(columns=["Prodigy_ID"])
    Bindcraft_Prodigy_df = Bindcraft_Prodigy_df.rename(columns={"Bindcraft_ID": "Bindcraft/Prodigy_ID"})
    Intermediate_df = pd.merge(Bindcraft_Prodigy_df, Conversion_df, left_on="Bindcraft/Prodigy_ID", right_on="Bindcraft/Prodigy_ID", how="left")
    Total_df = pd.merge(Intermediate_df, Haddock_df, left_on="Haddock_ID", right_on="Haddock_ID", how="left")
    #Total_df = Total_df[["Bindcraft/Prodigy_ID", "Haddock_ID", "Bindcraft_ranking", "Haddock_ranking", "Haddock_score", "Prodigy_ranking", "Prodigy_score"]]
    return Total_df


#------------------------------
# MERGE SCORING RESULTS

def scoring(Bindcraft_path, Haddock_path, Prodigy_path, Conversion_path):
    return Merge_scoring_dfs(Bindcraft_path, Haddock_path, Prodigy_path, Conversion_path)


#------------------------------
# MAKE SELECTION


def selection(Bindcraft_path, Haddock_path, Prodigy_path, Conversion_path, Threshold):
    Total_df = scoring(Bindcraft_path, Haddock_path, Prodigy_path, Conversion_path)
    top_per_method = Threshold // 2
    id_column = "Bindcraft/Prodigy_ID"
    rankings = [
        Total_df.dropna(subset=["Bindcraft_ranking", id_column])
        .sort_values("Bindcraft_ranking", kind="stable")
        .drop_duplicates(subset=id_column)
        .reset_index(drop=True),
        Total_df.dropna(subset=["Haddock_ranking", id_column])
        .sort_values("Haddock_ranking", kind="stable")
        .drop_duplicates(subset=id_column)
        .reset_index(drop=True),
    ]

    selected_rows = []
    selected_ids = set()
    for candidates in rankings:
        for _, row in candidates.head(top_per_method).iterrows():
            design_id = row[id_column]
            if design_id not in selected_ids:
                selected_rows.append(row)
                selected_ids.add(design_id)

    next_ranks = [top_per_method, top_per_method]
    while len(selected_rows) < Threshold:
        added = False
        for method, candidates in enumerate(rankings):
            while next_ranks[method] < len(candidates):
                row = candidates.iloc[next_ranks[method]]
                next_ranks[method] += 1
                design_id = row[id_column]
                if design_id not in selected_ids:
                    selected_rows.append(row)
                    selected_ids.add(design_id)
                    added = True
                    break
            if len(selected_rows) == Threshold:
                break
        if not added:
            break

    if len(selected_rows) < Threshold:
        raise ValueError(f"Only {len(selected_rows)} unique designs available; cannot select {Threshold}.")

    Selected_df = pd.DataFrame(selected_rows).reset_index(drop=True)
    # Tidy up, give a final (relative) ranking to the selected binders
    Selected_df["Ranking_after_sel"] = [i for i in range(1, len(Selected_df) + 1)]
    front_columns = ["Bindcraft/Prodigy_ID", "Haddock_ID", "Ranking_after_sel", "Bindcraft_ranking", "Haddock_ranking", "Prodigy_ranking", "Haddock_score", "Prodigy_score"]
    Selected_df = Selected_df[front_columns + [col for col in Selected_df.columns if col not in front_columns]]
    Selected_df.drop(columns=["Ranking_after_sel"], inplace=True)
    return Selected_df


def short_selection(Bindcraft_path, Haddock_path, Prodigy_path, Conversion_path, Threshold):
    Selected_df = selection(Bindcraft_path, Haddock_path, Prodigy_path, Conversion_path, Threshold)
    Short_selected_df = Selected_df[["Bindcraft/Prodigy_ID", "Bindcraft_ranking", "Haddock_ranking", "Prodigy_ranking"]]
    return Short_selected_df



#------------------------------------------------
# When run in the command line, this functions are called with the command line arguments:

def main(Output_dir, Bindcraft_path, Haddock_path, Prodigy_path, Conversion_path, Threshold):
    selected_df = selection(
        Bindcraft_path,
        Haddock_path,
        Prodigy_path,
        Conversion_path,
        Threshold,
    )
    short_selected_df = short_selection(
        Bindcraft_path,
        Haddock_path,
        Prodigy_path,
        Conversion_path,
        Threshold,
    )
    output_path_total = Path(Output_dir) / "selected_scoring_results_total.tsv"
    selected_df.to_csv(output_path_total, sep="\t", index=False)
    output_path_short = Path(Output_dir) / "selected_scoring_results_short.tsv"
    short_selected_df.to_csv(output_path_short, sep="\t", index=False)
    print(f"Selected scoring results written to: {Output_dir}")


def maincli() -> None:
    args = _read_cmd_line_args()
    if not os.path.isdir(args.Output_dir):
        raise SystemExit("[ERROR] The path input does not lead to a valid directory")
    main(args.Output_dir, args.Bindcraft_path, args.Haddock_path, args.Prodigy_path, args.Conversion_path, args.Threshold)


if __name__ == "__main__":
    maincli()