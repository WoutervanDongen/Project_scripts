#!/bin/python3

import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path
from sklearn.neighbors import KNeighborsClassifier
from sklearn.model_selection import train_test_split
from sklearn.inspection import permutation_importance
from sklearn.metrics import confusion_matrix
from sklearn.metrics import RocCurveDisplay
from sklearn.metrics import f1_score
import os
import seaborn as sns
import argparse


# Define command line arguments:

def _read_cmd_line_args() -> argparse.Namespace:
    # Define and parse the command line argument
    parser = argparse.ArgumentParser()
    parser.add_argument(
        '--Input_path',
        help = 'Path to a csv file with training data',
        type = str,
    )
    parser.add_argument(
        '--Output_dir',
        help = 'Directory where to save the output files',
        type = str,
    )
    parser.add_argument(
        '--max_K_neighbours',
        help = 'Maximum number of neighbors for KNN classifier',
        type = int,
        required = True,
    )
    parser.add_argument(
        '--Strategy',
        help = 'Strategy for training on data, consult README.MD',
        type = float,
        required = True,
    )
    parser.add_argument(
        '--Mode',
        help = 'If training shoude be done on binary or non_binary binding classes',
        type = str,
        required = True,
    )
    return parser.parse_args()

#-------------------------------------
# Core of script

# load data
def load_data(Input_path, Strategy, Mode):
    ml_df = pd.read_csv(Input_path)
    ml_clean = ml_df.drop(columns=["Data_source", "Design_name", "Protein"])
    ml_clean_binary = ml_clean.copy()
    ml_clean_binary["Binding_class_binary"] = ml_clean_binary["Binding_class"].map({"No": "No", "Very_weak": "No", "Weak": "Yes", "Moderate": "Yes"})
    front_columns = ["Binding_class", "Binding_class_binary"]
    ml_clean_binary = ml_clean_binary[front_columns + [col for col in ml_clean_binary.columns if col not in front_columns]]
    ml_clean_binary = ml_clean_binary.drop(columns=["Binding_class"])
    ml_clean_binary = ml_clean_binary.rename(columns={"Binding_class_binary": "Binding_class"})

    if Mode == "non-binary":
        used_df = ml_clean.copy()
        folder_mode = "non-binary"
    if Mode == "binary":
        used_df = ml_clean_binary
        folder_mode = "binary"

    # for analysis based on 4 classes:
    if Strategy == 1:
        ml_only_ranking = used_df[["Binding_class", "Bindcraft_ranking", "Haddock_ranking", "Prodigy_ranking"]]
        working_df = ml_only_ranking
        foldername = "Strat1"
        filename = "KNN_strat1_neighbournumber="
    if Strategy == 2:
        ml_normalised_ranking = used_df[["Design_amount", "Binding_class", "Bindcraft_ranking", "Haddock_ranking", "Prodigy_ranking"]]
        ranking_columns = ["Bindcraft_ranking", "Haddock_ranking", "Prodigy_ranking"]
        ml_normalised_ranking[ranking_columns] = ml_normalised_ranking[ranking_columns].div(ml_normalised_ranking["Design_amount"], axis=0)
        ml_normalised_ranking = ml_normalised_ranking.drop(columns=["Design_amount"])
        working_df = ml_normalised_ranking
        foldername = "Strat2"
        filename = "KNN_strat2_neighbournumber="
    if Strategy == 3:
        ml_all_parameters = used_df.drop(columns=["Design_amount", "Total_ranking", "Ranking_sum"])
        working_df = ml_all_parameters
        foldername = "Strat3"
        filename = "KNN_strat3_neighbournumber="
    if Strategy == 4:
        ml_normalised_to_bsa = used_df.drop(columns=["Design_amount", "Total_ranking", "Ranking_sum"])
        Other_haddock_columns = ml_normalised_to_bsa.iloc[:, -15:].drop(columns=["bsa"]).columns
        ml_normalised_to_bsa.loc[:, Other_haddock_columns] = (ml_normalised_to_bsa[Other_haddock_columns].div(ml_normalised_to_bsa["bsa"], axis=0))
        working_df = ml_normalised_to_bsa
        foldername = "Strat4"
        filename = "KNN_strat4 _neighbournumber="
    return working_df, foldername, filename, folder_mode

def train_knn(Input_path, Strategy, Mode, max_K_neighbours):
    working_df, foldername, filename, folder_mode = load_data(Input_path, Strategy, Mode)
    X_ml = working_df.drop(columns=["Binding_class"])
    y_ml = working_df["Binding_class"]
    Xtrain, Xtest, ytrain, ytest = train_test_split(X_ml, y_ml, train_size=0.7, stratify=y_ml, random_state=2)
    model_knn = KNeighborsClassifier(n_neighbors=max_K_neighbours)
    model_knn = model_knn.fit(Xtrain, ytrain)
    predicted_labels = model_knn.predict(Xtest)
    return model_knn, Xtrain, Xtest, ytrain, ytest, predicted_labels

def make_cross_table(Input_data, Strategy, Mode, max_K_neighbours):
    model_knn, Xtrain, Xtest, ytrain, ytest, predicted_labels = train_knn(Input_data, Strategy, Mode, max_K_neighbours)
    results = pd.crosstab(ytest, predicted_labels)
    if Mode == "non-binary":
        label_order = ['No', 'Very_weak', 'Weak', 'Moderate']
    if Mode == "binary":
        label_order = ['No', 'Yes']
    ct_results = results.reindex(index=label_order, columns=label_order, fill_value=0)
    class_f1 = f1_score(ytest,predicted_labels,labels=label_order, average=None, zero_division=0)
    macro_f1 = f1_score(ytest, predicted_labels, labels=label_order, average="macro", zero_division=0)
    ct_results["F1 score"] = [f"{score:.2f}" for score in class_f1]
    ct_results.loc["Macro F1"] = [float("nan")] * len(label_order) + [f"{macro_f1:.2f}"]
    #model_roc = RocCurveDisplay.from_estimator(model_knn, Xtest, ytest)
    #roc_graph = model_roc.plot()
    return ct_results, class_f1, macro_f1

def make_heatmap(Input_data, Strategy, Mode, max_K_neighbours):
    model_knn, Xtrain, Xtest, ytrain, ytest, predicted_labels = train_knn(Input_data, Strategy, Mode, max_K_neighbours)
    ct_results, class_f1, macro_f1 = make_cross_table(Input_data, Strategy, Mode, max_K_neighbours)
    if Mode == "non-binary":
        label_order = ['No', 'Very_weak', 'Weak', 'Moderate']
    if Mode == "binary":
        label_order = ['No', 'Yes']
    cm = confusion_matrix(ytest, predicted_labels, labels=label_order)
    ax = sns.heatmap(cm, square = True, annot = True,
            xticklabels = label_order,
            yticklabels = label_order)
    plt.xlabel('predicted label')
    plt.ylabel('true label')
    plt.title(f"Strategy={Strategy} ({max_K_neighbours} neighbors) \n Macro-F1={macro_f1:.2f}")
    heatmap_fig = ax.figure
    return heatmap_fig

def make_permutation_importance(Input_data, Strategy, Mode, max_K_neighbours):
    model_knn, Xtrain, Xtest, ytrain, ytest, predicted_labels = train_knn(Input_data, Strategy, Mode, max_K_neighbours)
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

    if Mode == "non-binary":
        labels = ['No', 'Very_weak', 'Weak', 'Moderate']
    if Mode == "binary":
        labels = ['No', 'Yes']
    macro_f1 = f1_score(
        ytest,
        predicted_labels,
        labels=labels,
        average="macro",
        zero_division=0,
    )
    pi_df = importance_df.sort_values("mean_f1_drop", ascending=False)
    plot_df = pi_df.head(10)
    pi_plot, ax = plt.subplots()
    ax.errorbar(
        plot_df["parameter"],
        plot_df["mean_f1_drop"],
        yerr=plot_df["std"],
        marker="o",
        linestyle="",
        capsize=4,
    )
    ax.axhline(0, color="black", linewidth=0.8)
    ax.set_ylabel("Mean macro-F1 drop")
    ax.set_xlabel("Parameter")
    ax.tick_params(axis="x", labelrotation=30)
    plt.setp(ax.get_xticklabels(), ha="right")
    plt.grid(axis="y", linestyle="--", alpha=0.7)
    ax.set_title(f"Permutation importance: strategy={Strategy} ({max_K_neighbours} neighbors) \n Macro-F1={macro_f1:.2f}")
    pi_plot.tight_layout()
    return pi_df, pi_plot


#--------------------------------
# When run in the command line, this functions are called with the command line arguments:

def main(Input_data, Output_dir, Strategy, Mode, max_K_neighbours):
    working_df, foldername, filename, folder_mode = load_data(Input_data, Strategy, Mode)
    os.makedirs(Path(Output_dir) / folder_mode / foldername, exist_ok=True)
    os.makedirs(Path(Output_dir) / folder_mode / foldername / "cross_tables", exist_ok=True)
    #os.makedirs(Path(Output_dir) / folder_mode / foldername / "roc", exist_ok=True)
    os.makedirs(Path(Output_dir) / folder_mode / foldername / "heatmap", exist_ok=True)
    os.makedirs(Path(Output_dir) / folder_mode / foldername / "importance", exist_ok=True)
    os.makedirs(Path(Output_dir) / folder_mode / foldername / "importance_png", exist_ok=True)
    for i in range(2,max_K_neighbours+1):
        ct_results, class_f1, macro_f1 = make_cross_table(Input_data, Strategy, Mode, i)
        heatmap_fig = make_heatmap(Input_data, Strategy, Mode, i)
        pi_df, pi_plot = make_permutation_importance(Input_data, Strategy, Mode, i)

        output_path_ct = Path(Output_dir) / folder_mode / foldername / "cross_tables" / f"{filename}{i}.tsv"
        #output_path_roc = Path(Output_dir) / folder_mode / foldername / "roc" / f"{filename}{i}_roc.png"
        output_path_heatmap = Path(Output_dir) / folder_mode / foldername / "heatmap" / f"{filename}{i}_heatmap.png"
        output_path_importance = Path(Output_dir) / folder_mode / foldername / "importance" / f"{filename}{i}_importance.tsv"
        output_path_importance_png = Path(Output_dir) / folder_mode / foldername / "importance_png" / f"{filename}{i}_importance.png"

        ct_results.to_csv(output_path_ct, sep="\t", index=True, index_label="Classes", header=True)
        #roc_graph.savefig(output_path_roc, dpi=300)
        heatmap_fig.savefig(output_path_heatmap, dpi=300)
        pi_df.to_csv(output_path_importance, sep="\t", index=False)
        pi_plot.savefig(output_path_importance_png, dpi=300)

        plt.close(heatmap_fig)
        #plt.close(roc_graph)
        plt.close(pi_plot)
        print(f"Completed KNN analysis for {i} neighbors. Results saved in {Output_dir}/{foldername}/")

def maincli() -> None:
    args = _read_cmd_line_args()
    if not os.path.isfile(args.Input_path):
        raise SystemExit("[ERROR] The path input does not lead to a valid file")
    main(args.Input_path, args.Output_dir, args.Strategy, args.Mode, args.max_K_neighbours)


if __name__ == "__main__":
    maincli()