import os
import sys
from alignment_algo import local_affine_alignment, traceback

def parse_fasta(file_path):
    """Parses a file to extract the sequence."""
    if not os.path.exists(file_path):
        print(f"Error: File NOT found at {file_path}")
        return None
    with open(file_path, 'r') as f:
        # Joins all lines that don't start with '>'
        return "".join(line.strip() for line in f if not line.startswith(">"))

def main():
    print("--- Affine Gapped Local Alignment Tool ---")
    
    # 1. FIND THE ABSOLUTE PATH
    # This gets the folder where THIS main.py file actually lives
    script_dir = os.path.dirname(os.path.abspath(__file__))
    
    # 2. CONSTRUCT THE DATA PATHS
    f1_path = os.path.join(script_dir, "data", "i1.fa")
    f2_path = os.path.join(script_dir, "data", "i2.fa")
    
    print(f"DEBUG: Looking for files in: {os.path.join(script_dir, 'data')}")
    
    s1 = parse_fasta(f1_path)
    s2 = parse_fasta(f2_path)
    
    if not s1 or not s2:
        print("\n[!] Still failing? Make sure your files are named 'i1' and 'i2' (no extension) inside the 'data' folder.")
        return

    print("Success! Sequences loaded.")

    # 3. GET PARAMETERS (Use: 5, -4, -12, 0 for your specific result)
    try:
        match = int(input("Match Score: "))
        mismatch = int(input("Mismatch Penalty: "))
        g_open = int(input("Gap Opening Penalty: "))
        g_ext = int(input("Gap Extension Penalty: "))
    except ValueError:
        print("Error: Please enter numbers only.")
        return

    # 4. RUN ALGO
    M, X, Y, pos, score = local_affine_alignment(s1, s2, match, mismatch, g_open, g_ext)
    res1, res2 = traceback(s1, s2, M, X, Y, pos, g_open)

    print("\n" + "="*30)
    print(f"Highest Local Score Found: {score}")
    print(f"Alignment Start Position: {pos}")
    print("\n--- Best Local Alignment ---")
    print(res1)
    print(res2)
    print("="*30)
    input("\nExecution complete. Press Enter to close this window...")

if __name__ == "__main__":
    main()