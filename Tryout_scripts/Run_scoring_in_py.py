import sys
sys.path.insert(0, "/trinity/csbdevel/wvdongen/Scripts")
from Scoring import main

main(Output_dir="/trinity/csbdevel/wvdongen/Scoring_results",
    Bindcraft_path="/trinity/csbdevel/wvdongen/Bindcraft_Folder/bindcraft_SUMO2/bindcraft_SUMO2_60-100/results/Accepted/Ranked",
    Haddock_path="/trinity/csbdevel/wvdongen/Haddock_Folder/SUMO2_delNterm_scoring/run/analysis/2_caprieval_analysis/capri_ss.tsv",
    Prodigy_path="/trinity/csbdevel/wvdongen/Prodigy_Folder/SUMO2_delNterm/Sumo2_delNterm_prodigy_affinities",
    Conversion_path="/trinity/csbdevel/wvdongen/Haddock_Folder/SUMO2_delNterm_scoring/run/traceback/traceback.tsv",
    Threshold=48,
    Top_threshold=10)