input_fasta = "Ubiquitin_round1_DNA.txt"
output_tsv = "Ubiquitin_round1_DNA.tsv"

with open(input_fasta) as fin, open(output_tsv, "w") as fout:
    name = None
    seq_parts = []

    for line in fin:
        line = line.strip()
        if line.startswith(">"):
            if name is not None:
                fout.write(f"{name}\t{''.join(seq_parts)}\n")
            name = line[1:]   # remove ">"
            seq_parts = []
        else:
            seq_parts.append(line)

    # write last record
    if name is not None:
        fout.write(f"{name}\t{''.join(seq_parts)}\n")
