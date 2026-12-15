#!/bin/python3

import argparse
import os
import subprocess


# Define command line arguments:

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


# Core of script



# When run in the command line, this functions are called with the command line arguments:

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