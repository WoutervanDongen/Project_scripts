#!/bin/python3

from pathlib import Path
import re
import pandas as pd

# This script is not yet formatted using 'Basis_robust_code.py'

# -------------------------------
# INPUT DIRECTORIES (EXAMPLE)

# in the case of Ubiquitin (Bindcraft only targeted):
#Bindcraft_path = Path("/trinity/csbdevel/wvdongen/Bindcraft_Folder/bindcraft_Ubiquitin/bindcraft_Ubiquitin_60-100/results/Accepted/Ranked")
#Haddock_path = Path("/trinity/csbdevel/wvdongen/Haddock_Folder/Ubiquitin_scoring/run/analysis/2_caprieval_analysis/capri_ss.tsv")
#Prodigy_path = Path("/trinity/csbdevel/wvdongen/Prodigy_Folder/Ubiquitin/Ubiquitin_prodigy_affinities")
#Conversion_path = Path("/trinity/csbdevel/wvdongen/Haddock_Folder/Ubiquitin_scoring/run/traceback/traceback.tsv")

# in the case of Sumo2:
Bindcraft_path = Path("/trinity/csbdevel/wvdongen/Bindcraft_Folder/bindcraft_SUMO2/bindcraft_SUMO2_60-100/results/Accepted/Ranked")
Haddock_path = Path("/trinity/csbdevel/wvdongen/Haddock_Folder/SUMO2_delNterm_scoring/run/analysis/2_caprieval_analysis/capri_ss.tsv")
Prodigy_path = Path("/trinity/csbdevel/wvdongen/Prodigy_Folder/SUMO2_delNterm/Sumo2_delNterm_prodigy_affinities")
Conversion_path = Path("/trinity/csbdevel/wvdongen/Haddock_Folder/SUMO2_delNterm_scoring/run/traceback/traceback.tsv")



# --------------------------------
# LOAD DATA IN DATAFRAMES, INDEPENDENTLY RETRIEVABLE OR AS MERGED DF

# For Bindcraft files:
def Bindscraft_extract(Bindcraft_path)
    pattern = r".*Ranked/(\d+)_.*_(s\d+_mpnn\d+_model\d+).pdb"
    Bindcraft_dictionary = {'Bindcraft_ID': [], 'Bindcraft_ranking': []}
    for file in Bindcraft_path.iterdir():
        match = re.search(pattern, str(file))
        Bindcraft_ranking = int(match.group(1))
        Bindcraft_ID = str(match.group(2))
        Bindcraft_dictionary['Bindcraft_ID'].append(Bindcraft_ID)
        Bindcraft_dictionary['Bindcraft_ranking'].append(Bindcraft_ranking)
    Bindcraft_df = pd.DataFrame(Bindcraft_dictionary)
    return(Bindcraft_df)

# For Haddock files:
def Haddock_extract(Haddock_path)
    Haddock_df_complete = pd.read_csv(Haddock_path, sep="\t")
    Haddock_df_complete = Haddock_df_complete.rename(columns={"model": "Haddock_ID"})
    Haddock_df_complete = Haddock_df_complete.rename(columns={"score": "Haddock_score"})
    Haddock_df_complete["Haddock_ID"] = Haddock_df_complete["Haddock_ID"].str.extract(r"(emscoring_\d+)\.pdb")
    Haddock_df = Haddock_df_complete[["Haddock_ID", "Haddock_score"]]       # Possible to add more paramters (adjust scoring!)
    Haddock_df = Haddock_df.sort_values(by="Haddock_score")
    Haddock_df["Haddock_ranking"] = range(1, len(Haddock_df) + 1)
    return(Haddock_df)

# For Prodigy files:
def Prodigy_extract(Prodigy_path)
    Prodigy_df = pd.read_csv(Prodigy_path, sep="\t", header=None, names=["Prodigy_ID", "Prodigy_score"])
    Prodigy_df["Prodigy_ID"] = Prodigy_df["Prodigy_ID"].str.extract(r".*(s\d+_mpnn\d+_model\d+)_model0")
    Prodigy_df = Prodigy_df.sort_values(by="Prodigy_score")
    Prodigy_df["Prodigy_ranking"] = range(1, len(Prodigy_df) + 1)
    return(Prodigy_df)

# For conversion files:
def Make_conversion_file()
    Conversion_df = pd.read_csv(Conversion_path, sep="\t")
    Conversion_df = Conversion_df.drop(columns=["1_emscoring_rank"])
    Conversion_df = Conversion_df.rename(columns={"00_topo1": "Bindcraft/Prodigy_ID"})
    Conversion_df = Conversion_df.rename(columns={"1_emscoring": "Haddock_ID"})
    Conversion_df["Bindcraft/Prodigy_ID"] = Conversion_df["Bindcraft/Prodigy_ID"].str.extract(r".*(s\d+_mpnn\d+_model\d+)_from_.*")
    Conversion_df["Haddock_ID"] = Conversion_df["Haddock_ID"].str.extract(r".*(emscoring_\d+)\.pdb")
    return(Conversion_df)

# Merge the dataframes:
def Merge_scoring_dfs(Bindcraft)
    Bindcraft_Prodigy_df = pd.merge(Bindcraft_df, Prodigy_df, left_on="Bindcraft_ID", right_on="Prodigy_ID", how="left").drop(columns=["Prodigy_ID"])
    Bindcraft_Prodigy_df = Bindcraft_Prodigy_df.rename(columns={"Bindcraft_ID": "Bindcraft/Prodigy_ID"})
    Intermediate_df = pd.merge(Bindcraft_Prodigy_df, Conversion_df, left_on="Bindcraft/Prodigy_ID", right_on="Bindcraft/Prodigy_ID", how="left")
    Total_df = pd.merge(Intermediate_df, Haddock_df, left_on="Haddock_ID", right_on="Haddock_ID", how="left")
    Total_df = Total_df[["Bindcraft/Prodigy_ID", "Haddock_ID", "Bindcraft_ranking", "Haddock_ranking", "Haddock_score", "Prodigy_ranking", "Prodigy_score"]]



#------------------------------
# PERFORM SCORING 
# (Now simple summation)

# Perform the scoring:
Total_df ["Ranking_sum"] = Total_df["Bindcraft_ranking"] + Total_df["Haddock_ranking"] + Total_df["Prodigy_ranking"]
Total_df = Total_df.sort_values(by="Ranking_sum").reset_index(drop=True)
Total_df["Total_ranking"] = [i for i in range(1, len(Total_df) + 1)]

# Tidy up
Short_df = Total_df.drop(columns=["Bindcraft/Prodigy_ID", "Haddock_ID", "Haddock_score", "Prodigy_score", "Ranking_sum"])
Short_df = Short_df[["Total_ranking", "Bindcraft_ranking", "Haddock_ranking", "Prodigy_ranking"]]



#------------------------------
# MAKE SELECTION


# Throw away below threshold, but not when binder is in top ... of either ranking system:
threshold = 48
top_threshold = 10

# All rows that contain a top ranker
top_sel = (
    (Short_df["Bindcraft_ranking"] <= top_threshold)
    | (Short_df["Haddock_ranking"] <= top_threshold)
    | (Short_df["Prodigy_ranking"] <= top_threshold)
)

# Exceptions: outside the threshold, but kept because they contain a top ranker
exception_count = (
    (Short_df["Total_ranking"] > threshold) & top_sel
).sum()

# Rows outside the threshold that do not contain a top ranker
drop_outside_threshold = Short_df.loc[
    (Short_df["Total_ranking"] > threshold) & ~top_sel
]

# Rows inside the threshold that do not contain a top ranker
drop_inside_threshold = Short_df.loc[
    (Short_df["Total_ranking"] <= threshold) & ~top_sel
]

# List all indices of the rows that are either outside the threshold and do not contain a top ranker,
# or are inside the threshold but have to make way for row outside the threshold that does contain a top ranker
drop_indices = list(drop_inside_threshold.nlargest(
    exception_count, "Total_ranking"
).index)
drop_indices.extend(drop_outside_threshold.index)

# Apply drop_indices to make the final selected dataframe
# (if combination of 'threshold' and 'top_threshold' parameters makes df longer than the threshold itself, remove rows below)
Selected_df = Short_df.drop(index=drop_indices).reset_index(drop=True)
Selected_df = Selected_df.iloc[0:threshold]

# Tidy up, give a final (relative) ranking to the selected binders
Selected_df["Ranking_after_sel"] = [i for i in range(1, len(Selected_df) + 1)]
Selected_df = Selected_df.drop(columns=["Total_ranking"])
Selected_df = Selected_df[["Ranking_after_sel", "Bindcraft_ranking", "Haddock_ranking", "Prodigy_ranking"]]


print(Selected_df.to_string())


#Check for equal lengths:
#print(len(Bindcraft_df), len(Haddock_df), len(Prodigy_df), len(Conversion_df))
#Check for duplicates:
#Bindcraft_df["Bindcraft_ID"].duplicated().any()
#Haddock_df["Haddock_ID"].duplicated().any()
#Prodigy_df["Prodigy_ID"].duplicated().any()
#Conversion_df["Bindcraft/Progidy_ID"].duplicated().any()