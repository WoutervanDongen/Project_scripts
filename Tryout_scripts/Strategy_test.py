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


Input_data = "/trinity/csbdevel/wvdongen/Previous_data/Machine_learning/ML/Machine_learning_Data_BC1.csv"
#Output_dir = "/trinity/csbdevel/wvdongen/Previous_data/Machine_learning/ML/KNN"

# Choose training data strategy: 
# 1: Use only ranking of Bindcraft, Haddock and Prodigy (all weight 1)
strategy = 2.1

# prepare data
ml_df = pd.read_csv(Input_data)
#ml_df["Binding_class"] = ml_df["Binding_class"].map({"No": "0", "Very_weak": "1", "Weak": "2", "Moderate": "3"})
ml_clean = ml_df.drop(columns=["Data_source", "Design_name", "Protein"])
ml_clean_phys = ml_clean.copy()
ml_clean_phys = ml_clean_phys.drop(
    columns=[col for col in ml_clean_phys.columns if col.endswith(("ranking"))])
ml_clean_phys = ml_clean_phys.drop(
    columns=[col for col in ml_clean_phys.columns if col.startswith(("1_", "2_"))])
ml_clean_phys = ml_clean_phys.drop(columns=["Design_amount", "Ranking_sum"])
ml_clean_phys = ml_clean_phys.drop(columns=ml_clean_phys.columns[4:14])


#print(ml_clean_phys.columns.get_loc("Helicity"))
print(ml_clean_phys.columns)