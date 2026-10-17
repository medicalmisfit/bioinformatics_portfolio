import os

def calculate_gc_content(sequence):
    """Calculates the percentage of Guanine and Cytosine bases."""
    sequence = sequence.upper()
    if not sequence:
        return 0.0
    g_count = sequence.count('G')
    c_count = sequence.count('C')
    return round(((g_count + c_count) / len(sequence)) * 100, 2)

def parse_fasta(file_path):
    """Reads a FASTA file and returns a list of dictionaries containing metadata."""
    results = []
    
    if not os.path.exists(file_path):
        print(f"Error: File {file_path} not found.")
        return results

    with open(file_path, 'r') as f:
        current_id = None
        current_seq = []
        
        for line in f:
            line = line.strip()
            if not line: continue
            
            if line.startswith(">"):
                if current_id:
                    results.append({
                        "id": current_id,
                        "sequence": "".join(current_seq),
                        "gc_content": calculate_gc_content("".join(current_seq))
                    })
                current_id = line[1:]
                current_seq = []
            else:
                current_seq.append(line)
        
        # Add the last one
        if current_id:
            results.append({
                "id": current_id,
                "sequence": "".join(current_seq),
                "gc_content": calculate_gc_content("".join(current_seq))
            })
            
    return results

if __name__ == "__main__":
    # This allows you to run the script on any file in the data folder
    data_file = "../data/TNF_human.fasta" 
    data = parse_fasta(data_file)
    
    print(f"--- Analysis Results for {data_file} ---")
    for entry in data:
        print(f"ID: {entry['id']}")
        print(f"GC Content: {entry['gc_content']}%")
        print(f"Sequence Length: {len(entry['sequence'])}")
        print("-" * 30)
