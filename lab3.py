# we will analyze a specifc virus/bacteria
# design a software app which is able to open a .fasta file containing a viral or bacterial genome and that is able to detect the gene frequencies for that specific codon.
# Show in output the top10 highest freq for these codons.
# In order to find the freq for all 64 codons a sliding window of exactly 3 positions in which you add one to a counter for the current codon
# create a dictionnary to associate to count the frequency {"AUG" : 0, ...}
import sys
import itertools
import requests
from collections import Counter

# Standard genetic code dictionary mapping RNA codons to Amino Acids
GENETIC_CODE = {
    'UUU': 'Phenylalanine', 'UUC': 'Phenylalanine', 'UUA': 'Leucine', 'UUG': 'Leucine',
    'CUU': 'Leucine', 'CUC': 'Leucine', 'CUA': 'Leucine', 'CUG': 'Leucine',
    'AUU': 'Isoleucine', 'AUC': 'Isoleucine', 'AUA': 'Isoleucine', 'AUG': 'Methionine',
    'GUU': 'Valine', 'GUC': 'Valine', 'GUA': 'Valine', 'GUG': 'Valine',
    'UCU': 'Serine', 'UCC': 'Serine', 'UCA': 'Serine', 'UCG': 'Serine',
    'CCU': 'Proline', 'CCC': 'Proline', 'CCA': 'Proline', 'CCG': 'Proline',
    'ACU': 'Threonine', 'ACC': 'Threonine', 'ACA': 'Threonine', 'ACG': 'Threonine',
    'GCU': 'Alanine', 'GCC': 'Alanine', 'GCA': 'Alanine', 'GCG': 'Alanine',
    'UAU': 'Tyrosine', 'UAC': 'Tyrosine', 'UAA': 'STOP', 'UAG': 'STOP',
    'CAU': 'Histidine', 'CAC': 'Histidine', 'CAA': 'Glutamine', 'CAG': 'Glutamine',
    'AAU': 'Asparagine', 'AAC': 'Asparagine', 'AAA': 'Lysine', 'AAG': 'Lysine',
    'GAU': 'Aspartic Acid', 'GAC': 'Aspartic Acid', 'GAA': 'Glutamic Acid', 'GAG': 'Glutamic Acid',
    'UGU': 'Cysteine', 'UGC': 'Cysteine', 'UGA': 'STOP', 'UGG': 'Tryptophan',
    'CGU': 'Arginine', 'CGC': 'Arginine', 'CGA': 'Arginine', 'CGG': 'Arginine',
    'AGU': 'Serine', 'AGC': 'Serine', 'AGA': 'Arginine', 'AGG': 'Arginine',
    'GGU': 'Glycine', 'GGC': 'Glycine', 'GGA': 'Glycine', 'GGG': 'Glycine'
}

# USDA API Key - Get a free one at https://fdc.nal.usda.gov/api-key-signup
# "DEMO_KEY" works for a limited number of test requests
USDA_API_KEY = "DEMO_KEY" 

def generate_codon_dictionary():
    bases = ['A', 'C', 'G', 'U']
    codons = [''.join(c) for c in itertools.product(bases, repeat=3)]
    return {codon: 0 for codon in codons}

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
        
    full_sequence = ''.join(sequence).upper().replace('T', 'U')
    return full_sequence

def calculate_frequencies(sequence, codon_dict):
    for i in range(len(sequence) - 2):
        codon = sequence[i:i+3]
        if codon in codon_dict:
            codon_dict[codon] += 1
    return codon_dict

def analyze_foods_for_amino_acid(target_aa):
    """
    Queries the USDA FoodData Central API to find the amount of the target amino acid
    in a sample list of basic foods, returning them ranked from lowest to highest.
    """
    print(f"\n--- Querying USDA API for foods low in {target_aa} ---")
    
    # USDA databases usually report Glutamine and Glutamic Acid together under "Glutamic acid"
    usda_search_term = target_aa
    if target_aa == "Glutamine":
        usda_search_term = "Glutamic acid"
        print("(Note: USDA reports Glutamine combined under 'Glutamic acid')")
    
    # A sample list of whole foods to compare
    foods_to_check = ["Apple", "Chicken breast", "Broccoli", "White rice", "Almonds", "Cheddar cheese"]
    food_results = []

    for food_name in foods_to_check:
        search_url = f"https://api.nal.usda.gov/fdc/v1/foods/search?api_key={USDA_API_KEY}&query={food_name}&pageSize=1&dataType=Foundation,SR Legacy"
        response = requests.get(search_url)
        
        if response.status_code != 200:
            print(f"API Error on {food_name}. Status code: {response.status_code}")
            continue

        data = response.json()
        if not data.get('foods'):
            continue
            
        food_item = data['foods'][0]
        actual_name = food_item['description']
        nutrients = food_item['foodNutrients']
        
        aa_amount = 0.0
        unit = "g"
        found = False
        
        for nutrient in nutrients:
            # Use the adjusted search term for the USDA database
            if usda_search_term.lower() in nutrient.get('nutrientName', '').lower():
                aa_amount = nutrient.get('value', 0)
                unit = nutrient.get('unitName', 'g')
                found = True
                break
                
        if found:
            food_results.append({
                "name": actual_name.capitalize(),
                "amount": aa_amount,
                "unit": unit
            })

    sorted_foods = sorted(food_results, key=lambda x: x['amount'])

    print(f"\nFoods ranked by {usda_search_term} content (per 100g):")
    print("Eat foods at the top of this list to 'starve' the virus:\n")
    for item in sorted_foods:
        print(f"[{item['amount']} {item['unit']}] - {item['name']}")

def main():
    fasta_file = r"C:\Users\vladu\Downloads\GCF_002613725.1_ASM261372v1_genomic.fna\GCF_002613725.1_ASM261372v1_genomic.fna" 
    codon_counts = generate_codon_dictionary()
    
    # 1. Sequence Analysis
    print(f"Reading sequence from {fasta_file}...")
    sequence = read_fasta(fasta_file)
    codon_counts = calculate_frequencies(sequence, codon_counts)
    
    sorted_codons = sorted(codon_counts.items(), key=lambda item: item[1], reverse=True)
    top_10 = sorted_codons[:10]
    
    print("\n--- Top 10 Most Frequent 3-mers & Amino Acids ---")
    for rank, (codon, count) in enumerate(top_10, start=1):
        aa = GENETIC_CODE.get(codon, "Unknown")
        print(f"{rank}. {codon} ({aa}): {count}")
        
    # 2. Food API Analysis
    # Grab the amino acid of the #1 most frequent codon
    top_codon = top_10[0][0]
    top_amino_acid = GENETIC_CODE.get(top_codon)
    
    if top_amino_acid and top_amino_acid != "STOP":
        analyze_foods_for_amino_acid(top_amino_acid)
    else:
        print("\nTop sequence is a STOP codon, cannot perform dietary analysis.")

if __name__ == "__main__":
    main()