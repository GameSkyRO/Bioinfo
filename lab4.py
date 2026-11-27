import sys
import random
from collections import defaultdict

def read_fasta(filepath):
    sequence = []
    try:
        with open(filepath, 'r') as file:
            for line in file:
                line = line.strip()
                if not line.startswith('>'):
                    sequence.append(line)
    except FileNotFoundError:
        print(f"Error: The file '{filepath}' was not found.")
        sys.exit(1)
    return ''.join(sequence).upper()

def simulate_fragmentation(genome, num_reads=20000, min_read_length=30, max_read_length=150):
    reads = set()
    for _ in range(num_reads):
        sample_size = random.randint(min_read_length, max_read_length)
        sample_size = min(sample_size, len(genome))
        start = random.randint(0, len(genome) - sample_size)
        reads.add(genome[start:start+sample_size])
    return list(reads)

def assemble_debruijn(reads, k):
    """Reconstructs the genome using a unique-edge De Bruijn graph."""
    # 1. Use a set to collapse duplicate overlapping sequences automatically
    graph = defaultdict(set)
    
    # 2. Chop reads into k-mers and build the unique graph
    for read in reads:
        for i in range(len(read) - k + 1):
            kmer = read[i:i+k]
            graph[kmer[:-1]].add(kmer[1:])
            
    # 3. Calculate degrees based strictly on unique edges
    in_degree = defaultdict(int)
    out_degree = defaultdict(int)
    for prefix, suffixes in graph.items():
        out_degree[prefix] += len(suffixes)
        for suffix in suffixes:
            in_degree[suffix] += 1

    # 4. Find the start node (Out-Degree - In-Degree == 1)
    start_node = None
    for node in out_degree:
        if out_degree[node] - in_degree[node] == 1:
            start_node = node
            break
            
    # Fallback if the genome is perfectly circular
    if not start_node:
        start_node = next(iter(graph.keys()))

    # 5. Trace the Eulerian path
    stack = [start_node]
    path = []
    
    while stack:
        curr = stack[-1]
        if graph[curr]:
            # Pop removes an arbitrary element from the set
            next_node = graph[curr].pop()
            stack.append(next_node)
        else:
            path.append(stack.pop())
            
    # The path is generated backwards, so reverse it
    path = path[::-1]
    
    # 6. Reconstruct the sequence from the path
    assembled_genome = path[0]
    for node in path[1:]:
        assembled_genome += node[-1]
        
    return assembled_genome

if __name__ == "__main__":
    file_path = r"C:\Users\vladu\Downloads\GCF_002613725.1_ASM261372v1_genomic.fna\GCF_002613725.1_ASM261372v1_genomic.fna"
    
    print(f"Reading sequence from {file_path}...")
    original_genome = read_fasta(file_path)
    
    print("Simulating fragmentation (20,000 reads, lengths 30-150)...")
    samples = simulate_fragmentation(original_genome, num_reads=20000, min_read_length=30, max_read_length=150)
    
    print("Assembling genome using De Bruijn graph (k=12)...")
    assembled_sequence = assemble_debruijn(samples, k=12)
    
    print(f"\nOriginal Genome Length: {len(original_genome)}")
    print(f"Assembled Genome Length: {len(assembled_sequence)}")
    
    if original_genome in assembled_sequence or assembled_sequence in original_genome:
        print("Success: The assembled sequence matches the original genome.")
    else:
        print("Warning: Assembly contains gaps, or repetitive regions exceeded k-mer size.")