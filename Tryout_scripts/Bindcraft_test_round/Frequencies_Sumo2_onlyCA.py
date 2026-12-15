#!/bin/python3

import subprocess
import re
import numpy as np
import pandas as pd
from pathlib import Path
import matplotlib.pyplot as plt


#---------------------------
#CHOOSE TARGETED/UNTARGETED
# Sumo2_targeted: use below
#Absolute_path = "/trinity/csbdevel/wvdongen/Bindcraft_Folder/bindcraft_SUMO2/bindcraft_SUMO2_60-100/results/Accepted/Ranked"
#plottitle = "Contact frequencies for SUMO2 binders (targeted) CA only"
#figure_name = "contact_frequencies_Sumo2_targeted_onlyCA.png"
# Sumo2_untargeted: use below
Absolute_path = "/trinity/csbdevel/wvdongen/Bindcraft_Folder/bindcraft_SUMO2/bindcraft_SUMO2_60-100/results_untargeted/Accepted/Ranked"
plottitle = "Contact frequencies for SUMO2 binders (untargeted) CA only"
figure_name = "contact_frequencies_Sumo2_untargeted_onlyCA.png"
#---------------------------

# Make a empty dictionary
def make_empty_dict(n_residues):
    return {i: 0 for i in range (1, n_residues + 1)}
counts = make_empty_dict(71)

# Make a list of all files in the directory
directory = Path(
    Absolute_path
)

all_files = []
for file_path in directory.iterdir():
    if file_path.is_file():
        all_files.append(file_path)


#FOR EVERY FILE: UPDATE THE DICTIONARY WITH THE RESIDUES THAT ARE WITHIN 5 ANGSTROMS OF CHAIN B
for file in all_files:
    print(file)
    # Make string of all residues in chain A that are within 5 Angstroms of chain B
    result_distance = subprocess.run([
            "chimerax", "--nogui", "--cmd",
            f'open {file}; info residues /A@CA & (/B@CA @<5); exit',
        ], capture_output=True, text=True, check=True)

    pattern = (
        r"INFO:\r?\n"
        r"((?:residue id /A:\d+ name \w{3} index \d+\r?\n)+)"
        r"INFO:\r?\nExecuting: exit"
    )

    output = result_distance.stdout + result_distance.stderr
    match = re.search(pattern, output)
    
    if match is None:
        print(f"No matching residues found in {file}; skipping.")
        continue

    residue_ids = [
        int(number)
        for number in re.findall(r"residue id /A:(\d+)", match.group(1))
    ]

    # Count the occurrences of each residue in the list and update the dictionary
    for residue_id in residue_ids:
        if residue_id in counts:
            counts[residue_id] += 1

# Correct residue numbers in dict since N-terminal is removed (res 1 in pdb is actually res 17)
Sumo2_corrected_dict = {key + 16: value for key, value in counts.items()}
print(Sumo2_corrected_dict)

#-------------------------------------
#MAKING THE HEATMAP

residue_numbers = list(Sumo2_corrected_dict.keys())
frequencies = list(Sumo2_corrected_dict.values())

fig, ax = plt.subplots(figsize=(14, 2))
heatmap = ax.imshow(
    [frequencies],
    aspect="auto",
    cmap="YlOrRd",
    interpolation="nearest",
)

# Label every fifth residue, plus the final one
tick_positions = list(range(0, len(residue_numbers), 5))
if len(residue_numbers) - 1 not in tick_positions:
    tick_positions.append(len(residue_numbers) - 1)

ax.set_xticks(tick_positions)
ax.set_xticklabels([residue_numbers[i] for i in tick_positions])
ax.set_yticks([])
ax.set_xlabel("Residue number")
ax.set_title(plottitle)
fig.colorbar(heatmap, ax=ax, label="Frequency")

fig.tight_layout()
fig.savefig(figure_name, dpi=300)
plt.show()