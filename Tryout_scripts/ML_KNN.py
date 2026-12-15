#!/bin/python3

import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path
from sklearn.neighbors import KNeighborsClassifier
from sklearn.model_selection import train_test_split
from sklearn.inspection import permutation_importance
from sklearn.metrics import confusion_matrix
from sklearn.metrics import f1_score
import os
import seaborn as sns

# x_ ... = feature matrix
# y_ ... = target vector (labels)


Input_data = "/trinity/csbdevel/wvdongen/Previous_data/Machine_learning/ML/Machine_learning_Data2.csv"
Output_dir = "/trinity/csbdevel/wvdongen/Previous_data/Machine_learning/ML/KNN"

# Choose training data strategy: 
# 1: Use only ranking of Bindcraft, Haddock and Prodigy (all weight 1)
strategy = 2

# load data
ml_df = pd.read_csv(Input_data)
ml_clean = ml_df.drop(columns=["Data_source", "Design_name", "Protein"])
if strategy == 1:
    ml_only_ranking = ml_clean[["Binding_class", "Bindcraft_ranking", "Haddock_ranking", "Prodigy_ranking"]]
    working_df = ml_only_ranking
    foldername = "Strat1"
    filename = "KNN_strat1_neighbournumber="
if strategy == 2:
    ml_normalised_ranking = ml_clean[["Design_amount", "Binding_class", "Bindcraft_ranking", "Haddock_ranking", "Prodigy_ranking"]]
    ranking_columns = ["Bindcraft_ranking", "Haddock_ranking", "Prodigy_ranking"]
    ml_normalised_ranking[ranking_columns] = ml_normalised_ranking[ranking_columns].div(ml_normalised_ranking["Design_amount"], axis=0)
    ml_normalised_ranking = ml_normalised_ranking.drop(columns=["Design_amount"])
    working_df = ml_normalised_ranking
    foldername = "Strat2"
    filename = "KNN_strat2_neighbournumber="

X_ml = working_df.drop(columns=["Binding_class"])
y_ml = working_df["Binding_class"]

# split the data
Xtrain, Xtest, ytrain, ytest = train_test_split(X_ml, y_ml, train_size=0.7, stratify=y_ml, random_state=1)

# train the model
for i in range(2,8):
    model_knn = KNeighborsClassifier(n_neighbors = i)
    model_knn = model_knn.fit(Xtrain, ytrain)

    # predict
    predicted_labels = model_knn.predict(Xtest)
    results = pd.crosstab(ytest, predicted_labels)
    #label_order = ["0", "1", "2", "3"]
    label_order = ['No', 'Very_weak', 'Weak', 'Moderate']
    results = results.reindex(index=label_order, columns=label_order, fill_value=0)
    class_f1 = f1_score(ytest,predicted_labels,labels=label_order, average=None, zero_division=0)
    macro_f1 = f1_score(ytest, predicted_labels, labels=label_order, average="macro", zero_division=0)
    results["F1 score"] = [f"{score:.2f}" for score in class_f1]
    results.loc["Macro F1"] = [float("nan")] * len(label_order) + [f"{macro_f1:.2f}"]

    # Compute the confusion matrix 
    cm = confusion_matrix(ytest, predicted_labels, labels=label_order)
    sns.heatmap(cm, square = True, annot = True,
            xticklabels = label_order,
            yticklabels = label_order)
    plt.xlabel('predicted label')
    plt.ylabel('true label')
    os.makedirs(Path(Output_dir) / foldername / "heatmap", exist_ok=True)
    plt.savefig(
        Path(Output_dir) / foldername / "heatmap" / f"{filename}{i}_heatmap.png",
        dpi=300,
    )
    plt.close()

    # Permutation importance
    importance = permutation_importance(
        model_knn,
        Xtest,
        ytest,
        scoring="f1_macro",
        n_repeats=30,
        random_state=1,
        n_jobs=-1,
    )
    importance_df = pd.DataFrame({
        "parameter": Xtest.columns,
        "mean_f1_drop": importance.importances_mean,
        "std": importance.importances_std,
    }).sort_values("mean_f1_drop", ascending=False)
    #print(f"\nPermutation importance for {i} neighbors:")
    #print(importance_df.to_string(index=False))

    # write to tsv
    os.makedirs(Path(Output_dir) / foldername, exist_ok=True)
    os.makedirs(Path(Output_dir) / foldername / "cross_tables", exist_ok=True)
    os.makedirs(Path(Output_dir) / foldername / "importance", exist_ok=True)
    os.makedirs(Path(Output_dir) / foldername / "importance_png", exist_ok=True)
    output_path = Path(Output_dir) / foldername / "cross_tables" / f"{filename}{i}.tsv"
    results.to_csv(output_path, sep="\t", index=True, index_label="Classes", header=True)
    importance_df.to_csv(
        Path(Output_dir) / foldername / "importance" / f"{filename}{i}_importance.tsv",
        sep="\t",
        index=False,
    )

# plot importance
    pi_df = importance_df.sort_values("mean_f1_drop", ascending=False)
    fig, ax = plt.subplots()
    ax.errorbar(
        pi_df["parameter"],
        pi_df["mean_f1_drop"],
        yerr=pi_df["std"],
        marker="o",
        linestyle="",
        capsize=4,
    )
    ax.axhline(0, color="black", linewidth=0.8)
    ax.set_ylabel("Mean macro-F1 drop")
    ax.set_xlabel("Parameter")
    ax.tick_params(axis="x", rotation=30)
    ax.set_title(f"Permutation importance: strategy={strategy} ({i} neighbors) \n Macro-F1={macro_f1:.2f}")
    fig.tight_layout()
    fig.savefig(
        Path(Output_dir) / foldername / "importance_png" / f"{filename}{i}_importance.png",
        dpi=300,
    )
    plt.close(fig)

print("Results written to csv files")