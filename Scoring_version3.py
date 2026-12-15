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
    parser.add_argument(
        '--Top_threshold',
        help = 'If binder is in top... of either scoring method, it is kepted (whenever total binders does not exceed threshold)',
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
    Bindcraft_df_complete = Bindcraft_df_complete.rename(columns={"Design": "Bindcraft_ID"})
    Bindcraft_df_complete = Bindcraft_df_complete.rename(columns={"Rank": "Bindcraft_ranking"})
    Bindcraft_df_complete["Bindcraft_ID"] = Bindcraft_df_complete["Bindcraft_ID"].str.extract(r".*_(l\d+_s\d+_mpnn\d+).*")
    #Bindcraft_df_all_numerical = Bindcraft_df_complete.drop(columns=["Protocol", "Seed", "Target_Hotspot", "Sequence", "InterfaceResidues", "Average_InterfaceAAs", "1_InterfaceAAs", "2_InterfaceAAs", "3_InterfaceAAs", "4_InterfaceAAs", "5_InterfaceAAs", "DesignTime", "Notes", "TargetSettings", "Filters", "AdvancedSettings"])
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
    Prodigy_df["Prodigy_ID"] = Prodigy_df["Prodigy_ID"].str.extract(r".*_(l\d+_s\d+_mpnn\d+).*")
    Prodigy_df = Prodigy_df.sort_values(by="Prodigy_score")
    Prodigy_df["Prodigy_ranking"] = range(1, len(Prodigy_df) + 1)
    return Prodigy_df

# For conversion files:
def Make_conversion_file(Conversion_path):
    Conversion_df = pd.read_csv(Conversion_path, sep="\t")
    Conversion_df = Conversion_df.drop(columns=["1_emscoring_rank"])
    Conversion_df = Conversion_df.rename(columns={"00_topo1": "Bindcraft/Prodigy_ID"})
    Conversion_df = Conversion_df.rename(columns={"1_emscoring": "Haddock_ID"})
    Conversion_df["Bindcraft/Prodigy_ID"] = Conversion_df["Bindcraft/Prodigy_ID"].str.extract(r".*_(l\d+_s\d+_mpnn\d+).*")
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
# PERFORM SCORING 
# (Now simple summation)

# Perform the scoring:
def scoring(Bindcraft_path, Haddock_path, Prodigy_path, Conversion_path):
    Total_df = Merge_scoring_dfs(Bindcraft_path, Haddock_path, Prodigy_path, Conversion_path)
    Total_df ["Ranking_sum"] = Total_df["Bindcraft_ranking"] + Total_df["Haddock_ranking"] + Total_df["Prodigy_ranking"]
    Total_df = Total_df.sort_values(by="Ranking_sum").reset_index(drop=True)
    Total_df["Total_ranking"] = [i for i in range(1, len(Total_df) + 1)]
    # Tidy up:
    #Short_df = Total_df.drop(columns=["Bindcraft/Prodigy_ID", "Haddock_ID", "Haddock_score", "Prodigy_score", "Ranking_sum"])
    #Short_df = Short_df[["Total_ranking", "Bindcraft_ranking", "Haddock_ranking", "Prodigy_ranking"]]
    return Total_df


#------------------------------
# MAKE SELECTION


# Throw away below threshold, but not when binder is in top ... of either ranking system:
#threshold = 48
#top_threshold = 10

def selection(Bindcraft_path, Haddock_path, Prodigy_path, Conversion_path, Threshold, Top_threshold):
    Total_df = scoring(Bindcraft_path, Haddock_path, Prodigy_path, Conversion_path)
    # All rows that contain a top ranker
    top_sel = (
        (Total_df["Bindcraft_ranking"] <= Top_threshold)
        | (Total_df["Haddock_ranking"] <= Top_threshold)
        | (Total_df["Prodigy_ranking"] <= Top_threshold)
    )
    # Exceptions: outside the threshold, but kept because they contain a top ranker
    exception_count = (
        (Total_df["Total_ranking"] > Threshold) & top_sel
    ).sum()
    # Rows outside the threshold that do not contain a top ranker
    drop_outside_threshold = Total_df.loc[
        (Total_df["Total_ranking"] > Threshold) & ~top_sel
    ]
    # Rows inside the threshold that do not contain a top ranker
    drop_inside_threshold = Total_df.loc[
        (Total_df["Total_ranking"] <= Threshold) & ~top_sel
    ]
    # List all indices of the rows that are either outside the threshold and do not contain a top ranker,
    # or are inside the threshold but have to make way for row outside the threshold that does contain a top ranker
    drop_indices = list(drop_inside_threshold.nlargest(
        exception_count, "Total_ranking"
    ).index)
    drop_indices.extend(drop_outside_threshold.index)
    # Apply drop_indices to make the final selected dataframe
    # (if combination of 'threshold' and 'top_threshold' parameters makes df longer than the threshold itself, the rows below the threshold will be removed)
    Selected_df = Total_df.drop(index=drop_indices).reset_index(drop=True)
    Selected_df = Selected_df.iloc[0:Threshold]
    # Tidy up, give a final (relative) ranking to the selected binders
    Selected_df["Ranking_after_sel"] = [i for i in range(1, len(Selected_df) + 1)]
    front_columns = ["Bindcraft/Prodigy_ID", "Haddock_ID", "Ranking_after_sel", "Total_ranking", "Ranking_sum", "Bindcraft_ranking", "Haddock_ranking", "Prodigy_ranking", "Haddock_score", "Prodigy_score"]
    Selected_df = Selected_df[front_columns + [col for col in Selected_df.columns if col not in front_columns]]
    return Selected_df


def short_selection(Bindcraft_path, Haddock_path, Prodigy_path, Conversion_path, Threshold, Top_threshold):
    Selected_df = selection(Bindcraft_path, Haddock_path, Prodigy_path, Conversion_path, Threshold, Top_threshold)
    Short_selected_df = Selected_df[["Bindcraft/Prodigy_ID", "Ranking_after_sel", "Bindcraft_ranking", "Haddock_ranking", "Prodigy_ranking"]]
    return Short_selected_df



#------------------------------------------------
# When run in the command line, this functions are called with the command line arguments:

def main(Output_dir, Bindcraft_path, Haddock_path, Prodigy_path, Conversion_path, Threshold, Top_threshold):
    selected_df = selection(
        Bindcraft_path,
        Haddock_path,
        Prodigy_path,
        Conversion_path,
        Threshold,
        Top_threshold,
    )
    short_selected_df = short_selection(
        Bindcraft_path,
        Haddock_path,
        Prodigy_path,
        Conversion_path,
        Threshold,
        Top_threshold,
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
    main(args.Output_dir, args.Bindcraft_path, args.Haddock_path, args.Prodigy_path, args.Conversion_path, args.Threshold, args.Top_threshold)


if __name__ == "__main__":
    maincli()