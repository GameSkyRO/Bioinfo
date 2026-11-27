"""
Module: subsequence_checker
---------------------------
Provides utilities for nucleotide sequence normalization, containment verification,
and ORF subsequence analysis.

Features:
1. normalize_sequence: Normalizes sequences by removing newlines (\n), carriage returns/enters (\r),
   tabs (\t), and spaces (' '), converting to uppercase and mapping DNA 'T' to RNA 'U'.
2. contains_sequence: Checks whether one sequence contains another as a subsequence.
3. find_sequence_with_max_subsequences: Identifies the candidate sequence that contains the
   maximum number of other valid ORF subsequences (counted as AUG ... *).
   Orders outputs based on length descending.
"""

import re

# Standard RNA genetic code
GENETIC_CODE = {
    "UUU": "F", "UUC": "F", "UUA": "L", "UUG": "L",
    "UCU": "S", "UCC": "S", "UCA": "S", "UCG": "S",
    "UAU": "Y", "UAC": "Y", "UAA": "*", "UAG": "*",
    "UGU": "C", "UGC": "C", "UGA": "*", "UGG": "W",
    "CUU": "L", "CUC": "L", "CUA": "L", "CUG": "L",
    "CCU": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAU": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGU": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AUU": "I", "AUC": "I", "AUA": "I", "AUG": "M",
    "ACU": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAU": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGU": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GUU": "V", "GUC": "V", "GUA": "V", "GUG": "V",
    "GCU": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAU": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGU": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

STOP_CODONS = {"UAA", "UAG", "UGA"}


def normalize_sequence(sequence: str) -> str:
    """
    Normalizes a nucleotide sequence:
    - Strips FASTA header lines (lines starting with '>')
    - Removes all whitespace: newlines (\\n), carriage returns/enters (\\r),
      tabs (\\t), spaces (' '), and Unicode spaces
    - Converts to uppercase
    - Transcribes DNA 'T' to RNA 'U'
    """
    if not sequence:
        return ""
    
    # Strip FASTA header lines if present
    lines = sequence.splitlines()
    filtered_lines = [line for line in lines if not line.strip().startswith(">")]
    raw_text = "".join(filtered_lines)
    
    # Remove newlines (\n), enters (\r), tabs (\t), spaces, and any other whitespace
    cleaned = re.sub(r"[\s\r\n\t ]+", "", raw_text)
    
    # Convert to uppercase RNA
    return cleaned.upper().replace("T", "U")


def contains_sequence(parent_sequence: str, child_sequence: str) -> bool:
    """
    Checks if parent_sequence contains child_sequence.
    Both sequences are automatically normalized before comparison so that
    differences in newlines, carriage returns (enter), tabs, spaces, or casing
    do not affect the check.
    
    Returns:
        True if child_sequence is contained within parent_sequence, False otherwise.
    """
    parent = normalize_sequence(parent_sequence)
    child = normalize_sequence(child_sequence)
    if not child:
        return True
    return child in parent


def find_internal_orfs(sequence: str, sort_by_length: bool = True) -> list[dict]:
    """
    Scans a sequence for all internal ORF subsequences starting with AUG and
    ending with an in-frame stop codon (*), including any nested AUG ... * sequences.
    Outputs are ordered based on length (descending).
    """
    norm_seq = normalize_sequence(sequence)
    orfs = []
    
    start_positions = []
    pos = 0
    while True:
        idx = norm_seq.find("AUG", pos)
        if idx == -1:
            break
        start_positions.append(idx)
        pos = idx + 1

    for start_idx in start_positions:
        protein = []
        cds_codons = []
        stop_found = None
        stop_pos = None

        for i in range(start_idx, len(norm_seq) - 2, 3):
            codon = norm_seq[i:i + 3]
            cds_codons.append(codon)
            if codon in STOP_CODONS:
                stop_found = codon
                stop_pos = (i + 1, i + 3)
                break
            protein.append(GENETIC_CODE.get(codon, "?"))

        if stop_found:
            cds_str = "".join(cds_codons)
            aa_str = "".join(protein)
            orfs.append({
                "start": start_idx + 1,
                "stop": stop_pos[1],
                "stop_codon": stop_found,
                "cds": cds_str,
                "protein": aa_str,
                "length_nt": len(cds_str),
                "length_aa": len(aa_str),
            })

    if sort_by_length:
        orfs.sort(key=lambda x: x["length_nt"], reverse=True)

    return orfs


def find_sequence_with_max_subsequences(candidates: list) -> tuple[dict, list[dict], list[dict]]:
    """
    Given a list of ORF candidate dictionaries or objects, checks containment
    between each pair of sequences (e.g. AUG ... * containing internal AUG ... * sequences).
    
    The contained subsequences for each candidate are ordered based on length (descending).
    
    Returns:
        tuple (max_candidate, contained_subsequences, all_ranked)
        - max_candidate: Candidate that contains the maximum number of other subsequences
        - contained_subsequences: List of other candidate subsequences inside the winner (ordered by length descending)
        - all_ranked: All candidates ranked by number of contained subsequences and length descending
    """
    if not candidates:
        return None, [], []

    analyzed = []
    for c1 in candidates:
        contained = []
        for c2 in candidates:
            # A sequence does not count itself as another subsequence
            if c1.get("id") != c2.get("id"):
                if contains_sequence(c1["cds"], c2["cds"]):
                    contained.append(c2)
        
        # Order contained subsequences based on length (descending)
        contained.sort(key=lambda x: x.get("length_nt", len(x["cds"])), reverse=True)

        cand_copy = dict(c1)
        cand_copy["contained_count"] = len(contained)
        cand_copy["contained_subsequences"] = contained
        analyzed.append(cand_copy)

    # Rank candidates by number of contained subsequences descending, then by length descending
    ranked = sorted(analyzed, key=lambda x: (x["contained_count"], x.get("length_nt", len(x["cds"]))), reverse=True)
    winner = ranked[0]
    return winner, winner["contained_subsequences"], ranked


def print_max_subsequences_report(winner: dict, contained: list[dict]):
    """
    Displays a comprehensive summary report of the sequence containing the maximum
    amount of other subsequences, with contained subsequences ordered based on length (descending).
    """
    # Ensure contained subsequences are ordered based on length (descending)
    contained_sorted = sorted(contained, key=lambda x: x.get("length_nt", len(x["cds"])), reverse=True)

    print("=" * 80)
    print(" SUBSEQUENCE CONTAINMENT ANALYSIS (AUG ... * NESTED ORFs)")
    print("=" * 80)
    print(f"Top sequence with maximum internal subsequences: Candidate #{winner.get('id', 'N/A')}")
    print(f"  Range:                  Position {winner.get('start')}-{winner.get('stop')}")
    print(f"  Length:                 {winner.get('length_nt', len(winner['cds']))} nt ({winner.get('length_aa', len(winner['protein']))} aa)")
    print(f"  Stop Codon:             {winner.get('stop_codon')}")
    print(f"  Contained Subsequences: {winner.get('contained_count', len(contained))} other ORF(s)")
    print(f"  CDS Sequence (first 60 nt): {winner['cds'][:60]}...")
    print(f"  Protein (first 40 aa):      {winner['protein'][:40]}...")
    print("-" * 80)
    print(f"Listing all {len(contained_sorted)} contained subsequences (ordered by length descending):")
    print(f"{'#':<4} {'Cand ID':<9} {'Position':<16} {'CDS Length':<12} {'AA Length':<10} {'Stop Codon'}")
    print("-" * 80)
    for i, sub in enumerate(contained_sorted, 1):
        pos_str = f"{sub.get('start')}-{sub.get('stop')}"
        print(f"{i:<4} Candidate #{sub.get('id', '?'):<7} {pos_str:<16} {sub.get('length_nt', len(sub['cds'])):<12} {sub.get('length_aa', len(sub['protein'])):<10} {sub.get('stop_codon')}")
    print("=" * 80 + "\n")


if __name__ == "__main__":
    print("--- Running subsequence_checker test ---")
    test_seq1 = "  AUG\n\tAAAUAG  "
    test_seq2 = "AUG\r\nAAA\tUAG"
    print(f"Test normalization: {normalize_sequence(test_seq1)!r}")
    print(f"contains_sequence check: {contains_sequence(test_seq1, test_seq2)}")
