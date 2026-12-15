c

import subprocess
import re
import numpy as np
import pandas as pd

test_file = '/trinity/csbdevel/wvdongen/Bindcraft_Folder/bindcraft_SUMO2/bindcraft_SUMO2_60-100/results/Accepted/Sumo2binders_l61_s52021_mpnn1_model1.pdb'

# This function calculates the length of chain B in a PDB file and returns it as an integer.
def chain_b_length(filename):
    result_length = subprocess.run([
        "chimerax", "--nogui", "--cmd",
        f'open "{filename}"; sequence chain /B viewer false; exit',
    ], capture_output=True, text=True, check=True)

    match = re.search(
        r"chain B (\w+)",
        result_length.stdout,
    )

    sequence_B = match.group(1)
    Length_B = int(len(sequence_B))

    return(Length_B)

#print(chain_b_length(test_file))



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

#print(distance(test_file, 45, 58))

# Length of Sumo2 (4npn.pdb, in pdb files chain A) is 71 amino acids
# make a loop over every combination of residues in A and B:
all_a_residues = range(18, 20)
all_b_residues = range(18, 21)
#all_a_residues = range(1, 72)
#all_b_residues = range(1, chain_b_length(test_file) + 1)
rows = []
for i in all_a_residues:
    for j in all_b_residues:
        result = distance(test_file, i, j)
        if result["distance"] < 5.0:
            rows.append(result)
table = pd.DataFrame(rows)
print(table)
      

 #if distance(test_file, i, j)["distance"] < 5.0: