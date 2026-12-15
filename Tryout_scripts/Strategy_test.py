import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path
from sklearn.neighbors import KNeighborsClassifier
from sklearn.model_selection import train_test_split
from sklearn.inspection import permutation_importance
from sklearn.metrics import f1_score
import os

# x_ ... = feature matrix
# y_ ... = target vector (labels)


Input_data = "/trinity/csbdevel/wvdongen/Previous_data/Machine_learning/ML/KNN_BC1/Machine_learning_Data_BC1.csv"
Output_dir = "/trinity/csbdevel/wvdongen/Previous_data/Machine_learning/ML/KNN"

# Choose training data strategy: 
# 1: Use only ranking of Bindcraft, Haddock and Prodigy (all weight 1)
strategy = 2.1

# prepare data
ml_df = pd.read_csv(Input_data)
#ml_df["Binding_class"] = ml_df["Binding_class"].map({"No": "0", "Very_weak": "1", "Weak": "2", "Moderate": "3"})
ml_clean = ml_df.drop(columns=["Data_source", "Design_name", "Protein"])
ml_clean_binary = ml_clean.copy()
ml_clean_binary["Binding_class_bin"] = ml_clean_binary["Binding_class"].map({"No": "No", "Very_weak": "No", "Weak": "Yes", "Moderate": "Yes"})
front_columns = ["Binding_class", "Binding_class_bin"]
ml_clean_binary = ml_clean_binary[front_columns + [col for col in ml_clean_binary.columns if col not in front_columns]]
print(ml_clean_binary.iloc[:, :5].to_string(index=False))

#if strategy == 2.1:
    #for source in ml_df["Data_source"].unique():
      #  for protein in ml_df[ml_df["Data_source"] == source]["Protein"].unique():
        #    filtered = ml_df.loc[(ml_df["Data_source"] == source) & (ml_df["Protein"] == protein)]
        #    print(len(filtered))
         #   filtered["Prodigy_ranking"] = filtered["Prodigy_ranking"]/len(filtered)
          #  print(filtered["Prodigy_ranking"])