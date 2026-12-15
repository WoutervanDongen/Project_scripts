#!/bin/python3

import subprocess
import re
import numpy as np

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

print(chain_b_length(test_file))