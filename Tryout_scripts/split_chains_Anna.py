#!/bin/python3
"""Script for making masked density maps of every individual chain using ChimeraX

python3 split_chains.py <pdb_id> <run_dir> --chains A,B,C
    run_dir  directory of the complex, containing <pdb_id>.cif and simulated_maps/<pdb_id>_<resolution>.mrc

Output is the density of each unknown chain: simulated_maps/<pdb_id>_<resolution>_<chain>.mrc for resolution 6 to 15
"""
import argparse
import os
import subprocess

CHIMERAX_PATH = '/programs/x86_64-linux/system/sbgrid_bin/chimerax'


def _read_cmd_line_args() -> argparse.Namespace:
    # Define and parse the command line argument
    parser = argparse.ArgumentParser()
    parser.add_argument(
        'pdb_id',
        help = 'PDB ID of the complex',
        type = str,
    )
    parser.add_argument(
        'run_dir',
        help = 'Directory where to take the structure and densities from',
        type = str,
    )
    parser.add_argument(
        '--chains',
        help = 'Comma separated chains of the complex to make a density for',
        type = str,
        required = True,
    )
    return parser.parse_args()


def density(pdb_id, chains):
    # For each unknown chain, make different densities
    for unknown_chain in chains:
        for resolution in range(6, 16):
            map_name = f"simulated_maps/{pdb_id}_{resolution}.mrc"
            new_map_name = f"simulated_maps/{pdb_id}_{resolution}_{unknown_chain}.mrc"
            # An existing map means this chain/resolution finished (checkpoint)
            if os.path.exists(new_map_name):
                print(f"{new_map_name} already exists, skipping")
                continue
            # Write to a temporary name first, so an interrupted run never leaves a half-written map behind
            tmp_map_name = f"simulated_maps/{pdb_id}_{resolution}_{unknown_chain}.tmp.mrc"
            if len(chains) == 1:
                subprocess.run(["cp", map_name, tmp_map_name], check=True)
            else:
                chimerxa(CHIMERAX_PATH, map_name, f"{pdb_id}.cif", unknown_chain, tmp_map_name, resolution)
            os.replace(tmp_map_name, new_map_name)


def chimerax(chimerax, map, pdb, unknown_chain, new_map_name, resolution):
    subprocess.run([chimerax, "--nogui", "--cmd",
                    f' open {map}; \
                    open {pdb}; \
                    delete #2/{unknown_chain}; \
                    molmap #2 {resolution}; \
                    volume mask #1 surfaces #3 invertMask true fullMap true; \
                    save {new_map_name} #4; \
                    exit'], check=True)


def main(pdb_id, run_dir, chains):
    os.chdir(os.path.abspath(run_dir))
    density(pdb_id, chains)


def maincli() -> None:
    args = _read_cmd_line_args()
    if not os.path.isdir(args.run_dir):
        raise SystemExit("[ERROR] The path input does not lead to a valid directory")
    main(args.pdb_id, args.run_dir, args.chains.split(","))


if __name__ == "__main__":
    maincli()
