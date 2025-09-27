from Bio.Seq import Seq
from Bio import pairwise2

def global_alignment(seq1, seq2):
    alignments = pairwise2.align.globalxx(seq1, seq2)
    # Return just the top alignment as a string
    top = alignments[0]
    return f"{top.seqA}\n{top.seqB}\nScore: {top.score}"

def codon_usage(sequence):
    # Count frequency of each codon in the DNA sequence
    sequence = sequence.upper().replace(" ", "").replace("\n", "")
    codons = {}
    for i in range(0, len(sequence)-2, 3):
        codon = sequence[i:i+3]
        if len(codon) == 3:
            if codon in codons:
                codons[codon] += 1
            else:
                codons[codon] = 1
    # Return as a readable string
    return "\n".join([f"{codon}: {count}" for codon, count in codons.items()])

def transcribe(sequence):
    return str(Seq(sequence).transcribe())

def reverse_complement(sequence):
    return str(Seq(sequence).reverse_complement())

def find_orfs(sequence):
    seq_obj = Seq(sequence)
    orfs = []
    for frame in range(3):
        trans = seq_obj[frame:].translate(to_stop=False)
        current_orf = ""
        in_orf = False
        for aa in trans:
            if aa == 'M':
                in_orf = True
                current_orf = "M"
            elif aa == '*' and in_orf:
                orfs.append(current_orf)
                in_orf = False
                current_orf = ""
            elif in_orf:
                current_orf += aa
    if orfs:
        return "\n".join(orfs)
    else:
        return "No ORFs found."