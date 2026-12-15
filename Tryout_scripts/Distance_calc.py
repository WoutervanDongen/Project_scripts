#!/bin/python3

import subprocess
import re
import numpy as np

# This function returns a dictionary with the distance between two residues in a PDB file.
def distance(filename, resA, resB):
    result_distance = subprocess.run([
        "chimerax", "--nogui", "--cmd",
        f'open "{filename}"; distance /A:{resA}@CA /B:{resB}@CA; exit',
    ], capture_output=True, text=True, check=True)

    match = re.search(
        r"Distance between /A (\w\w\w) (\d+) CA and /B (\w\w\w) (\d+) CA: ([0-9]+.[0-9]+)Å",
        result_distance.stdout,
    )
    res_A_type = match.group(1)
    res_A_num = int(match.group(2))
    res_B_type = match.group(3)
    res_B_num = int(match.group(4))
    dist = float(match.group(5))  # returns 'GLY 45'

    return {
        "res_A_type": res_A_type,
        "res_A_num": res_A_num,
        "res_B_type": res_B_type,
        "res_B_num": res_B_num,
        "distance": dist,
    }

test_file = '/trinity/csbdevel/wvdongen/Bindcraft_Folder/bindcraft_SUMO2/bindcraft_SUMO2_60-100/results/Accepted/Sumo2binders_l61_s52021_mpnn1_model1.pdb'
print(distance(test_file, 45, 58))
print(chain_b_length(test_file))