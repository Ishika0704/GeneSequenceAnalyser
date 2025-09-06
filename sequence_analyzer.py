# sequence_analyzer.py

# Step 1: Import necessary libraries
import os
from Bio import Entrez, SeqIO
from Bio.Seq import Seq
from time import sleep

# It's good practice to provide your email to NCBI.
Entrez.email = "your.email@example.com"

def validate_accession_numbers(accession_ids):
    """
    Checks with NCBI to see if a list of accession numbers are valid.
    It now checks them one by one to be more robust.
    Returns a tuple with two lists: valid IDs and invalid IDs.
    """
    print("Validating accession numbers individually with NCBI...")
    valid_ids = []
    invalid_ids = []
    
    # We will loop through each ID and check it separately.
    for acc_id in accession_ids:
        try:
            # Ask NCBI for a summary of this single ID.
            handle = Entrez.esummary(db="nuccore", id=acc_id, retmode="xml")
            records = Entrez.read(handle)
            handle.close()
            
            # If the 'records' list is not empty, NCBI found the ID. It's valid.
            if records:
                valid_ids.append(acc_id)
                print(f"  -> {acc_id}: Valid")
            # If the list is empty, the ID is invalid.
            else:
                invalid_ids.append(acc_id)
                print(f"  -> {acc_id}: Invalid")

            # Be a good citizen and don't spam the NCBI server.
            # Wait for a fraction of a second between requests.
            sleep(0.3)

        except Exception as e:
            # If any other error occurs, we'll assume the ID is invalid.
            print(f"  -> {acc_id}: Invalid (An error occurred: {e})")
            invalid_ids.append(acc_id)
            
    return valid_ids, invalid_ids

def calculate_gc_content(sequence):
    """Calculates the GC content of a given DNA sequence."""
    g_count = sequence.count("G")
    c_count = sequence.count("C")
    gc_total = g_count + c_count
    total_length = len(sequence)
    if total_length == 0:
        return 0.0
    return (gc_total / total_length) * 100

def translate_sequence(sequence):
    """Translates a DNA sequence into an amino acid sequence."""
    try:
        protein_sequence = sequence.translate(to_stop=True)
        return protein_sequence
    except Exception as e:
        return f"Could not translate sequence. Error: {e}"

def fetch_and_analyze(accession_ids):
    """
    Fetches sequences for a list of accession IDs from NCBI,
    calculates GC content, and translates the sequence.
    """
    print(f"\nFetching full sequences for: {', '.join(accession_ids)}...")
    try:
        handle = Entrez.efetch(db="nuccore", id=accession_ids, rettype="fasta", retmode="text")
        for record in SeqIO.parse(handle, "fasta"):
            print("\n--- Analyzing Record ---")
            print(f"ID: {record.id}")
            print(f"Description: {record.description}")
            print(f"Sequence: {record.seq[:60]}...")
            print(f"Length: {len(record.seq)} bp")

            gc_content = calculate_gc_content(record.seq)
            print(f"GC Content: {gc_content:.2f}%")

            amino_acid_sequence = translate_sequence(record.seq)
            print(f"Amino Acid Sequence: {amino_acid_sequence[:60]}...")
        handle.close()
        print("\n--------------------------")
    except Exception as e:
        print(f"\nAn error occurred while fetching data: {e}")


if __name__ == "__main__":
    user_input = input("Enter NCBI accession numbers, separated by commas (e.g., NM_000518.5, FAKE_ID): ")
    accession_ids = [acc.strip() for acc in user_input.split(',') if acc.strip()]
    
    if not accession_ids:
        print("No accession numbers provided. Exiting.")
    else:
        valid_ids, invalid_ids = validate_accession_numbers(accession_ids)
        
        if invalid_ids:
            print(f"\nWarning: The following accession numbers could not be found and will be skipped:")
            print(", ".join(invalid_ids))
        
        if valid_ids:
            print(f"\nFound {len(valid_ids)} valid accession number(s). Proceeding with analysis...")
            fetch_and_analyze(valid_ids)
            print("Analysis complete.")
        else:
            print("\nNo valid accession numbers to analyze.")

