import os
import sys

# Fix path for imports
sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), '..')))

from fasta_parser.fasta_parser import parse_fasta
from sequence_alignment.needleman_wunsch import needleman_wunsch

def run_full_study():
    print("====================================================")
    print("   INFLAMMATORY GENETICS COMPARATIVE STUDY       ")
    print("====================================================")
    
    data_dir = "../data"
    files = ["TNF_human.fasta", "IL6_human.fasta"]
    results = {}

    # 1. Data Loading & GC Analysis
    print("\n[Step 1] Parsing Sequences and Calculating GC Content...")
    for f in files:
        path = os.path.join(data_dir, f)
        if os.path.exists(path):
            data = parse_fasta(path)
            if data:
                results[f] = data[0]
                print(f"Loaded {f}: {data[0]['id']} | GC: {data[0]['gc_content']}%")
        else:
            print(f"Warning: {f} not found in data folder.")

    # 2. Comparative Alignment
    if len(results) >= 2:
        print("\n[Step 2] Performing Global Sequence Alignment...")
        seq1 = results["TNF_human.fasta"]["sequence"]
        seq2 = results["IL6_human.fasta"]["sequence"]
        
        # Run the Needleman-Wunsch engine
        res1, res2, score = needleman_wunsch(seq1, seq2)
        
        print(f"\nAlignment Results for TNF vs IL6")
        print(f"Score: {score}")
        print("-" * 40)
        print(f"Seq 1 (TNF): {res1[:100]}...") 
        print(f"Seq 2 (IL6): {res2[:100]}...")
        print("-" * 40)
        
        # 3. Final Summary Report
        with open("Final_Study_Report.txt", "w") as f:
            f.write("INFLAMMATORY GENETICS STUDY REPORT\n")
            f.write("===================================\n")
            f.write(f"TNF GC Content: {results['TNF_human.fasta']['gc_content']}%\n")
            f.write(f"IL6 GC Content: {results['IL6_human.fasta']['gc_content']}% \n")
            f.write(f"Alignment Score: {score}\n\n")
            f.write(f"TNF Alignment:\n{res1}\n\n")
            f.write(f"IL6 Alignment:\n{res2}\n")
            
        print("\nSUCCESS: Final study report saved to 'Final_Study_Report.txt'")
    else:
        print("Error: Not enough data files found to run a comparison.")

if __name__ == "__main__":
    run_full_study()
