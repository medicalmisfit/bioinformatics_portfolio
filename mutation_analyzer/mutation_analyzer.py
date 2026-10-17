import os

def calculate_gc_content(sequence):
    """Calculates the percentage of Guanine and Cytosine bases."""
    sequence = sequence.upper()
    if not sequence:
        return 0.0
    g_count = sequence.count('G')
    c_count = sequence.count('C')
    return round(((g_count + c_count) / len(sequence)) * 100, 2)

def analyze_mutations(reference, mutant):
    """Identifies substitutions, insertions, and deletions between two sequences."""
    ref_len = len(reference)
    mut_len = len(mutant)
    mutations = []

    print(f"Reference Length: {ref_len}")
    print(f"Mutant Length: {mut_len}")
    print("-" * 30)

    if ref_len != mut_len:
        if mut_len > ref_len:
            mutations.append(f"Overall Insertion: Mutant is {mut_len - ref_len} bases longer.")
        elif mut_len < ref_len:
            mutations.append(f"Overall Deletion: Mutant is {ref_len - mut_len} bases shorter.")

    min_len = min(ref_len, mut_len)
    for i in range(min_len):
        if reference[i] != mutant[i]:
            mutations.append(f"Substitution at position {i+1}: {reference[i]} -> {mutant[i]}")

    return mutations

def run_analysis():
    # Path to your data folder (looking one level up)
    data_path = "../data"
    ref_file = os.path.join(data_path, "TNF_human.fasta")
    mut_file = os.path.join(data_path, "IL6_human.fasta")

    if os.path.exists(ref_file) and os.path.exists(mut_file):
        # Read sequences from files
        with open(ref_file, 'r') as f1, open(mut_file, 'r') as f2:
            ref_seq = "".join(line.strip() for line in f1 if not line.startswith(">"))
            mut_seq = "".join(line.strip() for line in f2 if not line.startswith(">"))

        results = analyze_mutations(ref_seq, mut_seq)
        
        for r in results:
            print(r)
    else:
        print(f"Error: Could not find files in {data_path}")
        print("Please ensure TNF_human.fasta and IL6_human.fasta are in the 'data' folder.")

if __name__ == "__main__":
    run_analysis()
