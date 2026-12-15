#!/usr/bin/env python3

import json
import random

from dnachisel import (
    AvoidPattern,
    CodonOptimize,
    DnaOptimizationProblem,
    EnforceGCContent,
    EnforceTranslation,
)


# Change this number to choose where binder IDs start.
START_ID = 203
ID_PREFIX = "RPR"

# Golden Gate 5' and 3' extensions.
FIVE_PRIME_EXT = "atactacggtctcaagga"
THREE_PRIME_EXT = "ggttcccgagaccgtaatgc"

MIN_LENGTH = 300
BSAI_SITES = ("GGTCTC", "GAGACC")
NUCLEOTIDES = ("A", "C", "G", "T")


# Codon usage table for E. coli (fractions sum to 1 per amino acid).
CODON_TABLE_ECOLI = {
    "A": [("GCT", 0.18), ("GCC", 0.26), ("GCA", 0.23), ("GCG", 0.33)],
    "R": [("CGT", 0.36), ("CGC", 0.36), ("CGA", 0.07), ("CGG", 0.11), ("AGA", 0.06), ("AGG", 0.04)],
    "N": [("AAT", 0.49), ("AAC", 0.51)],
    "D": [("GAT", 0.63), ("GAC", 0.37)],
    "C": [("TGT", 0.46), ("TGC", 0.54)],
    "Q": [("CAA", 0.34), ("CAG", 0.66)],
    "E": [("GAA", 0.68), ("GAG", 0.32)],
    "G": [("GGT", 0.35), ("GGC", 0.35), ("GGA", 0.15), ("GGG", 0.15)],
    "H": [("CAT", 0.57), ("CAC", 0.43)],
    "I": [("ATT", 0.49), ("ATC", 0.39), ("ATA", 0.11)],
    "L": [("TTA", 0.14), ("TTG", 0.13), ("CTT", 0.12), ("CTC", 0.10), ("CTA", 0.04), ("CTG", 0.47)],
    "K": [("AAA", 0.74), ("AAG", 0.26)],
    "M": [("ATG", 1.0)],
    "F": [("TTT", 0.58), ("TTC", 0.42)],
    "P": [("CCT", 0.18), ("CCC", 0.13), ("CCA", 0.20), ("CCG", 0.49)],
    "S": [("TCT", 0.17), ("TCC", 0.15), ("TCA", 0.14), ("TCG", 0.14), ("AGT", 0.16), ("AGC", 0.24)],
    "T": [("ACT", 0.19), ("ACC", 0.40), ("ACA", 0.17), ("ACG", 0.24)],
    "W": [("TGG", 1.0)],
    "Y": [("TAT", 0.59), ("TAC", 0.41)],
    "V": [("GTT", 0.28), ("GTC", 0.20), ("GTA", 0.17), ("GTG", 0.35)],
    "*": [("TAA", 0.61), ("TAG", 0.09), ("TGA", 0.30)],
}


def read_fasta(filename):
    """Return FASTA records as (header, sequence) pairs."""
    records = []
    header = None
    sequence_chunks = []

    with open(filename, "r") as fasta_file:
        for raw_line in fasta_file:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(sequence_chunks)))
                header = line[1:]
                sequence_chunks = []
            elif header is None:
                raise ValueError("The input must be FASTA: sequence found before a header.")
            else:
                sequence_chunks.append(line)

    if header is not None:
        records.append((header, "".join(sequence_chunks)))
    return records


def add_binder_ids_and_remove_initial_m(records, start_id=1, prefix="RPR"):
    """Add binder IDs and remove an initial methionine from each protein."""
    processed_records = []
    for binder_counter, (header, sequence) in enumerate(records, start=start_id):
        if sequence.upper().startswith("M"):
            sequence = sequence[1:]
        binder_id = f"{prefix}{binder_counter:04d}"
        processed_records.append((f"{binder_id}_{header.split()[0]}", sequence))
    return processed_records


def aa_to_ecoli_codon(aa_sequence):
    """Reverse translate an amino-acid sequence using E. coli codon usage."""
    dna_sequence = []
    for aa in aa_sequence.upper():
        if aa not in CODON_TABLE_ECOLI:
            raise ValueError(f"Invalid amino acid: {aa}")
        codons, frequencies = zip(*CODON_TABLE_ECOLI[aa])
        dna_sequence.append(random.choices(codons, weights=frequencies)[0])
    return "".join(dna_sequence)


def load_config(config_file):
    with open(config_file, "r") as config_handle:
        return json.load(config_handle)


def optimize_dna(dna_sequence, config):
    """Run every configured DNA Chisel constraint and objective."""
    seq_length = len(dna_sequence)
    trans_start = config["translation"]["start"]
    trans_end = seq_length if config["translation"]["end"] == "full" else config["translation"]["end"]
    codon_start = config["codon_optimize"]["start"]
    codon_end = seq_length if config["codon_optimize"]["end"] == "full" else config["codon_optimize"]["end"]

    constraints = [EnforceTranslation(location=(trans_start, trans_end))]
    constraints.extend(AvoidPattern(pattern) for pattern in config.get("avoid_patterns", []))
    if "gc_content" in config:
        gc = config["gc_content"]
        constraints.append(
            EnforceGCContent(mini=gc["mini"], maxi=gc["maxi"], window=gc["window"])
        )

    objectives = [
        CodonOptimize(
            species=config["codon_optimize"]["species"],
            location=(codon_start, codon_end),
        )
    ]
    problem = DnaOptimizationProblem(
        sequence=dna_sequence,
        constraints=constraints,
        objectives=objectives,
    )
    problem.resolve_constraints()
    problem.optimize()
    return str(problem.sequence)


def contains_bsai(sequence):
    return any(site in sequence for site in BSAI_SITES)


def extend_to_minimum_length(sequence):
    """Extend at the 3' end without introducing an additional BsaI site."""
    while len(sequence) < MIN_LENGTH:
        for _ in range(100):
            candidate = sequence + random.choice(NUCLEOTIDES)
            if not contains_bsai(candidate[-6:]):
                sequence = candidate
                break
        else:
            raise RuntimeError("Failed to extend sequence without creating a BsaI site.")
    return sequence


def write_fasta(records, output_file):
    """Write the one final output file, wrapping DNA at 80 bases per line."""
    with open(output_file, "w") as output_handle:
        for header, sequence in records:
            output_handle.write(f">{header}\n")
            for index in range(0, len(sequence), 80):
                output_handle.write(sequence[index:index + 80] + "\n")


def main():
    config = load_config("optimization_config.json")
    protein_records = read_fasta("Ubiquitin_round1_fasta_order.txt")
    protein_records = add_binder_ids_and_remove_initial_m(
        protein_records, start_id=START_ID, prefix=ID_PREFIX
    )

    final_records = []
    extended_ids = []
    for header, protein_sequence in protein_records:
        dna_sequence = aa_to_ecoli_codon(protein_sequence)
        # A sequence containing only an initial M becomes empty here. The old
        # file-based pipeline skipped DNA Chisel for such an empty coding region.
        if dna_sequence:
            dna_sequence = optimize_dna(dna_sequence, config)
        dna_sequence = FIVE_PRIME_EXT.upper() + dna_sequence + THREE_PRIME_EXT.upper()
        if len(dna_sequence) < MIN_LENGTH:
            dna_sequence = extend_to_minimum_length(dna_sequence)
            extended_ids.append(header)
        final_records.append((header, dna_sequence))

    output_file = "Ubiquitin_round1_DNA.txt"
    write_fasta(final_records, output_file)
    print(f"Output written to: {output_file}")
    print(f"Sequences extended ({len(extended_ids)}):")
    for sequence_id in extended_ids:
        print(f"  - {sequence_id}")


if __name__ == "__main__":
    main()
