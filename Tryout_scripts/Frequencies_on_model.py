#!/bin/python3

import subprocess
import re
import numpy as np
import pandas as pd
from pathlib import Path
import matplotlib.pyplot as plt

# Source:
# source /programs/sbgrid.shrc

#---------------------------
# Give input:
Input_folder = "/trinity/csbdevel/wvdongen/Bindcraft_Folder/bindcraft2_Ubiquitin/results/3_Ranked_PDB"
Output_folder = "/trinity/csbdevel/wvdongen/Round1_results/Plots"
file_name_defattr = "Contact_frequencies_Ubiquitin_round1.defattr"
file_name_dict = "Contact_frequencies_Ubiquitin_round1.txt"
start_aa = 1
n_residues
#---------------------------

# Make a empty dictionary
def make_empty_dict(n_residues):
    return {i: 0 for i in range (1, n_residues + 1)}
counts = make_empty_dict(n_residues)

# Make a list of all files in the directory
directory = Path(Input_folder)
all_files = []
for file_path in directory.iterdir():
    if file_path.is_file():
        all_files.append(file_path)


#FOR EVERY FILE: UPDATE THE DICTIONARY WITH THE RESIDUES THAT ARE WITHIN 5 ANGSTROMS OF CHAIN B
files_processed = 0
for file in all_files:
    files_processed += 1
    print(f'files processed: {files_processed})
    # Make string of all residues in chain A that are within 3 or 5 Angstroms of chain B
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

    # Count the occurrences of each residue in the list and update the dictionary
    for residue_id in residue_ids:
        if residue_id in counts:
            counts[residue_id] += 1

# Correct residue numbers in dict since N-terminal is removed (res 1 in pdb is actually res 17)
Corrected_dict = {key + (start_aa-1): value for key, value in counts.items()}
file_count = len(all_files)
Normalised_dict = {residue: count / file_count for residue, count in Corrected_dict.items()}
print(Normalised_dict)

#-------------------------------------
#MAKING THE defattr:

output_file = Path(Output_folder) / file_name_defattr
with output_file.open("w") as f:
    f.write("attribute: contact_frequency\n")
    f.write("recipient: residues\n")
    f.write("match mode: 1-to-1\n")
    for residue_id, freq in Normalised_dict.items():
        f.write(f"\t:{residue_id}\t{freq}\n")

# Writing dictionary to csv:
output_file = Path(Output_folder) / file_name_dict
with output_file.open("w") as f:
    for residue_id, freq in Normalised_dict.items():
        f.write(f"{residue_id},{freq}\n")

print("Finished")