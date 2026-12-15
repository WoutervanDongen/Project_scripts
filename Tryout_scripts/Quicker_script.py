#!/bin/python3

import subprocess
import re
import numpy as np
import pandas as pd
from pathlib import Path

test_file = '/trinity/csbdevel/wvdongen/Bindcraft_Folder/bindcraft_SUMO2/bindcraft_SUMO2_60-100/results/Accepted/Sumo2binders_l61_s52021_mpnn1_model1.pdb'

# Make a empty dictionary
def make_empty_dict(n_residues):
    return {i: 0 for i in range (1, n_residues + 1)}
counts = make_empty_dict(71)




# Make a list of all files in the directory
directory = Path(
    "/trinity/csbdevel/wvdongen/Bindcraft_Folder/"
    "bindcraft_SUMO2/bindcraft_SUMO2_60-100/results/Accepted/Ranked"
)

all_files = []
for file_path in directory.iterdir():
    if file_path.is_file():
        all_files.append(file_path)

#print(all_files)


for file in all_files:
    print(file)
    # Make string of all residues in chain A that are within 5 Angstroms of chain B
    result_distance = subprocess.run([
            "chimerax", "--nogui", "--cmd",
            f'open {file}; info residues (/A & (/B :<5)); exit',
        ], capture_output=True, text=True, check=True)

    pattern = (
        r"INFO:\r?\n"
        r"((?:residue id /A:\d+ name \w{3} index \d+\r?\n)+)"
        r"INFO:\r?\nExecuting: exit"
    )

    output = result_distance.stdout + result_distance.stderr
    match = re.search(pattern, output)

    if match is None:
        raise RuntimeError("Could not find the residue block")

    residue_ids = [
        int(number)
        for number in re.findall(r"residue id /A:(\d+)", match.group(1))
    ]
    print(residue_ids)

    # Count the occurrences of each residue in the list and update the dictionary
    for residue_id in residue_ids:
        if residue_id in counts:
            counts[residue_id] += 1
    print(counts)


