#!/bin/python3

import argparse
import os
import re
import subprocess
from pathlib import Path
import matplotlib.pyplot as plt


# Define command line arguments:

def _read_cmd_line_args() -> argparse.Namespace:
    # Define and parse the command line argument
    parser = argparse.ArgumentParser()
    parser.add_argument(
        '--Input_folder',
        help = 'Folder where the pdb files of the binder-target complexes are',
        type = str,
    )
    parser.add_argument(
        '--Output_folder',
        help = 'Folder where the frequency results should be stored',
        type = str,
    )
    parser.add_argument(
        '--File_name_defattr',
        help = 'File name of te defattr output file, which is usable in chimerax',
        type = str,
    )
    parser.add_argument(
        '--File_name_dict',
        help = 'File name of the dictionary output file',
        type = str,
    )
    parser.add_argument(
        '--File_name_png',
        help = 'File name of the png heatmap bar',
        type = str,
    )
    parser.add_argument(
        '--Last_aa',
        help = 'Last amino acid number in the PDB files of your target protein',
        type = int,
    )
    parser.add_argument(
        '--Start_aa',
        help = 'Starting amino acid number in the PDB files of your target protein',
        type = int,
        default = 1,
    )
    return parser.parse_args()

#_____________________________________________________
# Core of script
# Make a empty dictionary
def make_empty_dict(Last_aa, Start_aa):
    counts = {i: 0 for i in range (1, Last_aa - Start_aa + 2)}
    return counts


# Make a list of all files in the directory
def make_file_list(Input_folder):
    directory = Path(Input_folder)
    all_files = []
    for file_path in directory.iterdir():
        if file_path.is_file():
            all_files.append(file_path)
    return all_files


#FOR EVERY FILE: UPDATE THE DICTIONARY WITH THE RESIDUES THAT ARE WITHIN 5 ANGSTROMS OF CHAIN B
def count_frequencies(Input_folder, Last_aa, Start_aa):
    counts = make_empty_dict(Last_aa, Start_aa)
    all_files = make_file_list(Input_folder)
    files_processed = 0
    for file in all_files:
        files_processed += 1
        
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

        print(f'files processed: {files_processed}')

    return counts


# Correct residue numbers in dict since N-terminal could be removed 

def correcting_dict(Input_folder, Last_aa, Start_aa):
    counts = count_frequencies(Input_folder, Last_aa, Start_aa)
    all_files = make_file_list(Input_folder)
    Corrected_dict = {key + (Start_aa-1): value for key, value in counts.items()}
    file_count = len(all_files)
    Normalised_dict = {residue: count / file_count for residue, count in Corrected_dict.items()}
    return Normalised_dict


#MAKING The defattr and csv files:

def make_files(Input_folder, Output_folder, File_name_dict, File_name_defattr, File_name_png, Last_aa, Start_aa):
    Normalised_dict = correcting_dict(Input_folder, Last_aa, Start_aa)
    output_folder = Path(Output_folder)
    output_folder.mkdir(parents=True, exist_ok=True)
    output_file_defattr = output_folder / File_name_defattr
    with output_file_defattr.open("w") as f:
        f.write("attribute: contact_frequency\n")
        f.write("recipient: residues\n")
        f.write("match mode: 1-to-1\n")
        for residue_id, freq in Normalised_dict.items():
            f.write(f"\t:{residue_id}\t{freq}\n")

    output_file_dict = output_folder / File_name_dict
    with output_file_dict.open("w") as f:
        for residue_id, freq in Normalised_dict.items():
            f.write(f"{residue_id},{freq}\n")
    
    output_file_png = output_folder / File_name_png
    residue_numbers = list(Normalised_dict.keys())
    frequencies = list(Normalised_dict.values())
    fig, ax = plt.subplots(figsize=(14, 2))
    heatmap = ax.imshow([frequencies], aspect="auto", cmap="YlOrRd", interpolation="nearest")
    tick_positions = list(range(0, len(residue_numbers), 5))
    if len(residue_numbers) - 1 not in tick_positions:
        tick_positions.append(len(residue_numbers) - 1)
    ax.set_xticks(tick_positions)
    ax.set_xticklabels([residue_numbers[i] for i in tick_positions])
    ax.set_yticks([])
    ax.set_xlabel("Residue number")
    ax.set_title(output_file_png)
    fig.colorbar(heatmap, ax=ax, label="Frequency")
    fig.tight_layout()
    fig.savefig(output_file_png, dpi=300)



#-------------------------------------
# When run in the command line, this functions are called with the command line arguments:

def main(Input_folder, Output_folder, File_name_dict, File_name_defattr, File_name_png, Last_aa, Start_aa):
    make_files(Input_folder, Output_folder, File_name_dict, File_name_defattr, File_name_png, Last_aa, Start_aa)
    print("Finished")


def maincli() -> None:
    args = _read_cmd_line_args()
    if not os.path.isdir(args.Input_folder):
        raise SystemExit("[ERROR] The path input does not lead to a valid directory")
    main(args.Input_folder, args.Output_folder, args.File_name_dict, args.File_name_defattr, args.File_name_png, args.Last_aa, args.Start_aa)


if __name__ == "__main__":
    maincli()