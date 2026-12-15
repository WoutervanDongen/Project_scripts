#!/bin/python3

import matplotlib.pyplot as plt


Sumo2_corrected_dict = {key + 16: value for key, value in counts.items()}

output_file_png = output_folder / File_name_png
residue_numbers = list(Sumo2_corrected_dict.keys())
frequencies = list(Sumo2_corrected_dict.values())
fig, ax = plt.subplots(figsize=(14, 2))
heatmap = ax.imshow([frequencies], aspect="auto", cmap="YlOrRd", interpolation="nearest")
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
fig.savefig("output_file_defattr = output_folder / File_name_defattr", dpi=300)
plt.show()