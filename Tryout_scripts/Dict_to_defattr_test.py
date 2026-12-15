#!/bin/python3

import re
from pathlib import Path

Input_folder = "/trinity/csbdevel/wvdongen/Bindcraft_Folder/bindcraft2_Ubiquitin/results/3_Ranked_PDB"
Output_folder = "/trinity/csbdevel/wvdongen/Round1_results/Plots"
file_name_defattr = "Contact_frequencies_SUMO2_round1.defattr"
file_name_dict = "Contact_frequencies_Ubiquitin_round1.txt"

# Sumo2:
#file_count = 200
#freq_dict = {17: 189, 18: 0, 19: 142, 20: 5, 21: 23, 22: 0, 23: 13, 24: 13, 25: 11, 26: 15, 27: 20, 28: 24, 29: 75, 30: 173, 31: 182, 32: 187, 33: 190, 34: 186, 35: 189, 36: 7, 37: 14, 38: 183, 39: 53, 40: 0, 41: 12, 42: 192, 43: 188, 44: 1, 45: 76, 46: 188, 47: 30, 48: 9, 49: 132, 50: 187, 51: 33, 52: 19, 53: 8, 54: 4, 55: 2, 56: 2, 57: 3, 58: 1, 59: 4, 60: 0, 61: 8, 62: 9, 63: 9, 64: 8, 65: 7, 66: 3, 67: 1, 68: 2, 69: 10, 70: 4, 71: 1, 72: 2, 73: 0, 74: 2, 75: 5, 76: 8, 77: 9, 78: 6, 79: 11, 80: 14, 81: 38, 82: 12, 83: 14, 84: 4, 85: 12, 86: 5, 87: 10}
#Normalised_dict = {residue: count / file_count for residue, count in freq_dict.items()}

#Ubiquitin:
Normalised_dict = {1: 0.0, 2: 0.005, 3: 0.0, 4: 0.04, 5: 0.0, 6: 0.99, 7: 0.855, 8: 1.0, 9: 0.91, 10: 0.815, 11: 0.11, 12: 0.025, 13: 0.005, 14: 0.005, 15: 0.0, 16: 0.0, 17: 0.0, 18: 0.0, 19: 0.0, 20: 0.0, 21: 0.0, 22: 0.0, 23: 0.0, 24: 0.0, 25: 0.0, 26: 0.0, 27: 0.0, 28: 0.0, 29: 0.0, 30: 0.0, 31: 0.0, 32: 0.0, 33: 0.0, 34: 0.015, 35: 0.005, 36: 0.02, 37: 0.005, 38: 0.0, 39: 0.06, 40: 0.1, 41: 0.065, 42: 0.985, 43: 0.025, 44: 1.0, 45: 0.635, 46: 0.965, 47: 1.0, 48: 0.965, 49: 0.96, 50: 0.005, 51: 0.01, 52: 0.0, 53: 0.0, 54: 0.02, 55: 0.0, 56: 0.0, 57: 0.01, 58: 0.025, 59: 0.15, 60: 0.16, 61: 0.03, 62: 0.125, 63: 0.05, 64: 0.14, 65: 0.195, 66: 0.655, 67: 0.02, 68: 1.0, 69: 0.46, 70: 1.0, 71: 0.895}


#output_file = Path(Output_folder) / file_name_defattr
#with output_file.open("w") as f:
 #   f.write("attribute: contact_frequency\n")
  #  f.write("recipient: residues\n")
   # f.write("match mode: 1-to-1\n")
    #for residue_id, freq in Normalised_dict.items():
     #   f.write(f"\t:{residue_id}\t{freq}\n")

# Writing dictionary to csv:
output_file = Path(Output_folder) / file_name_dict
with output_file.open("w") as f:
    for residue_id, freq in Normalised_dict.items():
        f.write(f"{residue_id},{freq}\n")

print("Finished")