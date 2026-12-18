#!/bin/python3

# general imports
import pandas as pd
import numpy as np
import os
import argparse
import json
import seaborn as sns
import matplotlib.pyplot as plt
from pathlib import Path

# sklearn imports
from sklearn.neighbors import KNeighborsClassifier
from sklearn.model_selection import train_test_split
from sklearn.inspection import permutation_importance
from sklearn.metrics import confusion_matrix
from sklearn.metrics import RocCurveDisplay
from sklearn.metrics import f1_score

from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import mean_squared_error, r2_score
from sklearn.preprocessing import LabelEncoder

from sklearn import svm



# Define command line arguments:

def _parse_model_parameters(value):
    try:
        parameters = json.loads(value)
    except json.JSONDecodeError as exc:
        raise argparse.ArgumentTypeError(f"must be a JSON object: {exc.msg}") from exc
    if not isinstance(parameters, dict):
        raise argparse.ArgumentTypeError("must be a JSON object")
    return parameters


def _read_cmd_line_args() -> argparse.Namespace:
    # Define and parse the command line argument
    parser = argparse.ArgumentParser()
    parser.add_argument(
        '--Input_path',
        help = 'Path to a csv file with training data',
        type = str,
        required = True
    )
    parser.add_argument(
        '--Output_dir',
        help = 'Directory where to save the output files',
        type = str,
        required = True
    )
    parser.add_argument(
        '--Strategy',
        help = 'Strategy for training on data, consult README.MD',
        type = int,
        default = 3,
        choices = [1, 2, 3, 4, 5]
    )
    parser.add_argument(
        '--Mode',
        help = 'If training shoude be done on binary or non_binary binding classes',
        type = str,
        required = True,
        choices = ["binary", "non-binary"]
    )
    parser.add_argument(
        '--Model',
        help = 'Choose the model to use for training: KNN or RandomForest',
        type = str,
        required = True,
        choices = ["KNN", "RandomForest", "SVM"]
    )
    parser.add_argument(
        '--Model_parameters',
        help = 'Optional model parameters as a JSON object',
        type = _parse_model_parameters,
        default = {},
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
        folder_strat = "strat1"
    if Strategy == 2:
        ml_normalised_ranking = used_df[["Design_amount", "Binding_class", "Bindcraft_ranking", "Haddock_ranking", "Prodigy_ranking"]]
        ranking_columns = ["Bindcraft_ranking", "Haddock_ranking", "Prodigy_ranking"]
        ml_normalised_ranking[ranking_columns] = ml_normalised_ranking[ranking_columns].div(ml_normalised_ranking["Design_amount"], axis=0)
        ml_normalised_ranking = ml_normalised_ranking.drop(columns=["Design_amount"])
        working_df = ml_normalised_ranking
        folder_strat = "strat2"    
    if Strategy == 3:
        ml_all_parameters = used_df.drop(columns=["Design_amount", "Total_ranking", "Ranking_sum"])
        working_df = ml_all_parameters
        folder_strat = "strat3"
    if Strategy == 4:
        ml_normalised_to_bsa = used_df.drop(columns=["Design_amount", "Total_ranking", "Ranking_sum"])
        Other_haddock_columns = ml_normalised_to_bsa.iloc[:, -15:].drop(columns=["bsa"]).columns
        ml_normalised_to_bsa.loc[:, Other_haddock_columns] = (ml_normalised_to_bsa[Other_haddock_columns].div(ml_normalised_to_bsa["bsa"], axis=0))
        working_df = ml_normalised_to_bsa
        folder_strat = "strat4"
    if Strategy == 5:
        ml_clean_phys = used_df.drop(
            columns=[col for col in used_df.columns if col.endswith(("ranking"))])
        ml_clean_phys = ml_clean_phys.drop(
            columns=[col for col in ml_clean_phys.columns if col.startswith(("1_", "2_"))])
        ml_clean_phys = ml_clean_phys.drop(columns=["Design_amount", "Ranking_sum"])
        ml_clean_phys = ml_clean_phys.drop(columns=ml_clean_phys.columns[4:14])
        working_df = ml_clean_phys
        folder_strat = "strat5"
    return working_df, folder_mode, folder_strat

def train_model(Input_path, Strategy, Mode, Model, Model_parameters):
    working_df, folder_mode, folder_strat = load_data(Input_path, Strategy, Mode)
    X_ml = working_df.drop(columns=["Binding_class"])
    y_ml = working_df["Binding_class"]
    Xtrain, Xtest, ytrain, ytest = train_test_split(X_ml, y_ml, train_size=0.7, stratify=y_ml, random_state=2)
    if Model == "KNN":
        parameters = {"n_neighbors": 7}
        parameters.update(Model_parameters)
        model = KNeighborsClassifier(**parameters)
        folder_model = "KNN"
    if Model == "RandomForest":
        parameters = {"n_estimators": 100, "random_state": 2}
        parameters.update(Model_parameters)
        model = RandomForestClassifier(**parameters)
        folder_model = "RF"
    if Model == "SVM":
        parameters = {"C": 1.0, "kernel": "linear", "random_state": 2}
        parameters.update(Model_parameters)
        model = svm.SVC(**parameters)
        folder_model = "SVM"
    model = model.fit(Xtrain, ytrain)
    predicted_labels = model.predict(Xtest)
    return model, folder_model, Xtrain, Xtest, ytrain, ytest, predicted_labels


def make_cross_table(Input_data, Strategy, Mode, Model, Model_parameters):
    model, folder_model, Xtrain, Xtest, ytrain, ytest, predicted_labels = train_model(Input_data, Strategy, Mode, Model, Model_parameters)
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

def make_heatmap(Input_data, Strategy, Mode, Model, Model_parameters):
    model, folder_model, Xtrain, Xtest, ytrain, ytest, predicted_labels = train_model(Input_data, Strategy, Mode, Model, Model_parameters)
    ct_results, class_f1, macro_f1 = make_cross_table(Input_data, Strategy, Mode, Model, Model_parameters)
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
    if Model == "KNN":
        title = f"{folder_model}, Strategy={Strategy} ({model.get_params()['n_neighbors']} neighbors) \n Macro-F1={macro_f1:.2f}"
    else:
        title = f"{folder_model}, Strategy={Strategy} \n Macro-F1={macro_f1:.2f}"
    plt.title(title)
    heatmap_fig = ax.figure
    return heatmap_fig


def make_permutation_importance(Input_data, Strategy, Mode, Model, Model_parameters):
    model, folder_model, Xtrain, Xtest, ytrain, ytest, predicted_labels = train_model(Input_data, Strategy, Mode, Model, Model_parameters)
    importance = permutation_importance(
        model,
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
    if Model == "KNN":
        title = f"{folder_model}, Strategy={Strategy} ({model.get_params()['n_neighbors']} neighbors) \n Macro-F1={macro_f1:.2f}"
    else:
        title = f"{folder_model}, Strategy={Strategy} \n Macro-F1={macro_f1:.2f}"
    plt.title(title)
    pi_plot.tight_layout()
    return pi_df, pi_plot


#--------------------------------
# When run in the command line, this functions are called with the command line arguments:

def main(Input_data, Output_dir, Strategy, Mode, Model, Model_parameters):
    working_df, folder_mode, folder_strat = load_data(Input_data, Strategy, Mode)
    model, folder_model, Xtrain, Xtest, ytrain, ytest, predicted_labels = train_model(Input_data, Strategy, Mode, Model, Model_parameters)
   
    output_folder = Path(Output_dir) / folder_model / folder_mode / folder_strat
    os.makedirs(output_folder, exist_ok=True)
    os.makedirs(output_folder / "cross_tables", exist_ok=True)
    os.makedirs(output_folder / "heatmap", exist_ok=True)
    os.makedirs(output_folder / "importance", exist_ok=True)
    os.makedirs(output_folder / "importance_png", exist_ok=True)

    if Model == "KNN":
        for i in range(2, model.get_params()["n_neighbors"]+1):
            iteration_parameters = Model_parameters.copy()
            iteration_parameters["n_neighbors"] = i
            ct_results, class_f1, macro_f1 = make_cross_table(Input_data, Strategy, Mode, Model, iteration_parameters)
            heatmap_fig = make_heatmap(Input_data, Strategy, Mode, Model, iteration_parameters)
            pi_df, pi_plot = make_permutation_importance(Input_data, Strategy, Mode, Model, iteration_parameters)

            output_path_ct = output_folder / "cross_tables" / f"Neighbour_nr={i}.tsv"
            output_path_heatmap = output_folder / "heatmap" / f"Neighbour_nr={i}_heatmap.png"
            output_path_importance = output_folder / "importance" / f"Neighbour_nr={i}_importance.tsv"
            output_path_importance_png = output_folder/ "importance_png" / f"Neighbour_nr={i}_importance.png"

            ct_results.to_csv(output_path_ct, sep="\t", index=True, index_label="Classes", header=True)
            heatmap_fig.savefig(output_path_heatmap, dpi=300)
            pi_df.to_csv(output_path_importance, sep="\t", index=False)
            pi_plot.savefig(output_path_importance_png, dpi=300)

            plt.close(heatmap_fig)
            plt.close(pi_plot)
            print(f"Completed KNN analysis for {i} neighbors. Results saved in {output_folder}/")

    if Model == "RandomForest":
        ct_results, class_f1, macro_f1 = make_cross_table(Input_data, Strategy, Mode, Model, Model_parameters)
        heatmap_fig = make_heatmap(Input_data, Strategy, Mode, Model, Model_parameters)
        pi_df, pi_plot = make_permutation_importance(Input_data, Strategy, Mode, Model, Model_parameters)

        output_path_ct = output_folder / "cross_tables" / "RandomForest_ct.tsv"
        output_path_heatmap = output_folder / "heatmap" / "RandomForest_heatmap.png"
        output_path_importance = output_folder / "importance" / "RandomForest_importance.tsv"
        output_path_importance_png = output_folder / "importance_png" / "RandomForest_importance.png"

        ct_results.to_csv(output_path_ct, sep="\t", index=True, index_label="Classes", header=True)
        heatmap_fig.savefig(output_path_heatmap, dpi=300)
        pi_df.to_csv(output_path_importance, sep="\t", index=False)
        pi_plot.savefig(output_path_importance_png, dpi=300)

        plt.close(heatmap_fig)
        plt.close(pi_plot)
        print(f"Completed Random Forest analysis. Results saved in {output_folder}/")

    if Model == "SVM":
        ct_results, class_f1, macro_f1 = make_cross_table(Input_data, Strategy, Mode, Model, Model_parameters)
        heatmap_fig = make_heatmap(Input_data, Strategy, Mode, Model, Model_parameters)
        pi_df, pi_plot = make_permutation_importance(Input_data, Strategy, Mode, Model, Model_parameters)

        output_path_ct = output_folder / "cross_tables" / "SVM_ct.tsv"
        output_path_heatmap = output_folder / "heatmap" / "SVM_heatmap.png"
        output_path_importance = output_folder / "importance" / "SVM_importance.tsv"
        output_path_importance_png = output_folder / "importance_png" / "SVM_importance.png"

        ct_results.to_csv(output_path_ct, sep="\t", index=True, index_label="Classes", header=True)
        heatmap_fig.savefig(output_path_heatmap, dpi=300)
        pi_df.to_csv(output_path_importance, sep="\t", index=False)
        pi_plot.savefig(output_path_importance_png, dpi=300)

        plt.close(heatmap_fig)
        plt.close(pi_plot)
        print(f"Completed SVM analysis. Results saved in {output_folder}/")

def maincli() -> None:
    args = _read_cmd_line_args()
    if not os.path.isfile(args.Input_path):
        raise SystemExit("[ERROR] The path input does not lead to a valid file")
    main(args.Input_path, args.Output_dir, args.Strategy, args.Mode, args.Model, args.Model_parameters)


if __name__ == "__main__":
    maincli()