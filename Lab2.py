"""
Lab2: Bioinformatics - ORF Finder, Translation & Subsequence Containment Analysis
"""

import re
from subsequence_checker import (
    normalize_sequence,
    contains_sequence,
    find_sequence_with_max_subsequences,
    print_max_subsequences_report,
    GENETIC_CODE,
    STOP_CODONS,
)


class ORFRecord(dict):
    """
    ORF representation that can be accessed as a dictionary or
    unpacked as a 2-tuple (cds_sequence, amino_acid_sequence) for backwards compatibility.
    """
    def __iter__(self):
        yield self["cds"]
        yield self["protein"]


def find_and_translate_orfs(sequence, sort_by_length=True):
    """
    Normalizes the input sequence (removing newlines, enters, tabs, spaces,
    converting to uppercase RNA) and identifies all candidate Open Reading Frames (ORFs).
    
    The output candidates are ordered based on length (descending: longest to shortest).
    """
    # Normalize sequence: newlines, enters (\r), tabs (\t), spaces are normalized
    sequence = normalize_sequence(sequence)

    # 1. Find all possible start codon ('AUG') positions
    start_positions = []
    pos = 0
    while True:
        idx = sequence.find("AUG", pos)
        if idx == -1:
            break
        start_positions.append(idx)
        pos = idx + 1

    print(f"Sequence length: {len(sequence)} nt")
    print(f"Number of possible start codons (AUG) found: {len(start_positions)}\n")

    valid_translations = []

    # 2. Check each candidate start codon and its specific reading frame
    for candidate_num, start_idx in enumerate(start_positions, 1):
        pos_start = start_idx + 1  # 1-based indexing for display

        protein = []
        cds_codons = []
        stop_found = None
        stop_pos = None

        # Read in triplets (+3, +3, +3...) from this specific start position
        for i in range(start_idx, len(sequence) - 2, 3):
            codon = sequence[i:i + 3]
            cds_codons.append(codon)

            # Check for in-frame stop codon
            if codon in STOP_CODONS:
                stop_found = codon
                stop_pos = (i + 1, i + 3)
                break

            protein.append(GENETIC_CODE.get(codon, "?"))

        # 3. If stop codon is encountered -> Store record
        if stop_found:
            aa_seq = "".join(protein)
            cds_seq = "".join(cds_codons)

            record = ORFRecord({
                "id": candidate_num,
                "start": pos_start,
                "stop": stop_pos[1],
                "stop_codon": stop_found,
                "cds": cds_seq,
                "protein": aa_seq,
                "length_nt": len(cds_seq),
                "length_aa": len(aa_seq),
            })
            valid_translations.append(record)

    # Order valid translations based on length (descending: longest to shortest)
    if sort_by_length:
        valid_translations.sort(key=lambda x: x["length_nt"], reverse=True)

    print("=" * 80)
    print(" CANDIDATE ORFs (ORDERED BASED ON LENGTH: LONGEST TO SHORTEST)")
    print("=" * 80)
    for rank, cand in enumerate(valid_translations, 1):
        pos_start = cand["start"]
        print(f"Rank #{rank} | Candidate #{cand['id']} (AUG at position {pos_start}-{pos_start + 2}):")
        print(f"  Result:      KEPT")
        print(f"  Stop:        {cand['stop_codon']} at position {cand['stop'] - 2}-{cand['stop']}")
        print(f"  CDS Length:  {cand['length_nt']} nt")
        print(f"  AA Length:   {cand['length_aa']} aa")
        print(f"  CDS:         {cand['cds']}")
        print(f"  AA Seq:      {cand['protein']}\n")

    return valid_translations


# ==============================================================================
# Input Sequence (contains newlines, enters, spaces for normalization test)
# ==============================================================================
sequence = """AGCAAAAGCAGGAGTTCAAAATGAATCCAAATCAGAAAATAATAACCATTGGGTCAATCTGTATGGGGAT
CGGAATAATCAGCCTAATATTACAAATTGGAAACATAATCTCAATGTGGGTTAGTCATTCAATTCAGACT
GAAAATCAAAATCACCATGAAGCATGCAACCCAAGCATTGCTGGACAGGATGCAGCTTCAGTGGCACTAG
CAGGCAATTCCTCTCTTTGTCCCATTAGTGGGTGGGCTATATACAGTAAAGACAATGGTATAAGAATTGG
CTCCAAAGGAGACGTATTTGTCATAAGAGAGCCATTTATTTCATGCTCTCACTTGGAATGCAGGACCTTT
TTTCTGACTCAGGGCGCCTTGTTGAATGACAAACACTCAAATGGAACCGTTAAAGACAGAAGCCCTTATA
GAACCTTGATGAGCTGTCCTGTTGGTGAAGCTCCTTCTCCCTACAATTCAAGGTTCGTGTCGGTTGCATG
GTCAGCAAGTGCCTGCCATGATGGCATGGGTTGGCTAACAATCGGAATTTCTGGTCCAGATAATGGAGCA
GTGGCTGTATTAAAATACAATGGTATAATAACAGACACCATCAAAAGTTGGAAAAATAACATATTGAGAA
CGCAAGAGTCTGAATGTGCCTGTATAAATGGTTCATGTTTCACTATAATGACCGATGGCCCAAGTAATGG
GCAGGCCTCGTACAAAATTTTCAAGATAGAAAAGGGGAAGGTAGTCAAATCAAGTGAATTAAATGCACCT
AATTACCACTACGAGGAATGTTCTTGTTATCCTGATGCAGGTGAAGTAATGTGTGTATGCAGGGATAATT
GGCATGGTTCGAATCGACCATGGGTGTCTTTCAATAAAAACCTTGATTATCAAATAGGTTACATCTGCAG
TGGGGTTTTTGGTGATAATCCACGACCCAATGATGGAACAGGCAGCTGTGGTCCAGTGTCTTCTAATGGA
GCATATGGGATAAAGGGGTTCTCATTTAAGTATGGTAATGGTGTTTGGATAGGGAGAACCAAAAGCACTA
GTTCCAGAAGCGGGTTTGAGATGATTTGGGATCCCAATGGATGGACAGAAACTGACAGCAGTTTCTCTGT
GAAGCAAGATATTGTAGCAATAACTGATTGGTCGGGATATAGCGGGAGTTTCGTCCAACACCCTGAATTA
ACAGGGTTGGACTGCATGAGGCCTTGTTTCTGGGTTGAACTGATCAGGGGACGGCCCAACCACAATACGA
TCTGGACTAGTGGGAGCAGCATTTCCTTCTGTGGTGTGAACAGCGATACTGTAGGTTGGTCTTGGCCAGA
CGGTGCTGAGTTGCCATTCACCATTGACAAGTAGTTTGTTCAAAAAAACTCCTTGTTTCTACT"""


if __name__ == "__main__":
    # 1. Find, translate, and print all valid ORFs ordered based on length
    valid_candidates = find_and_translate_orfs(sequence, sort_by_length=True)

    # 2. Check subsequence containment and find the sequence with maximum subsequences
    # Subsequences are counted as AUG(any number of internal AUG * sequences in it) *
    max_seq, contained_seqs, ranked_candidates = find_sequence_with_max_subsequences(valid_candidates)

    # 3. Display detailed containment report (contained subsequences ordered based on length)
    if max_seq:
        print_max_subsequences_report(max_seq, contained_seqs)

    # 4. Demonstrate `contains_sequence` module check with newlines, enters, tabs, spaces
    print("--- Containment & Normalization Verification ---")
    test_parent = "  AUG\r\n\tAAUCCAAAUCAGAAAAUAAUAACCAUUGGGUCAAUCUGUAUGGGGAUCGGAAUAAUCAGCCUAATAG  "
    test_child = "AUG\n\t\tGGGAUCGGAAUAAUCAGCCUAATAG"
    is_contained = contains_sequence(test_parent, test_child)
    print(f"contains_sequence(parent, child) with newlines/tabs/enters/spaces normalized: {is_contained}")