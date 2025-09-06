# sequence_analyzer.py

# Step 1: Import necessary libraries
!pip install biopython
import os
from Bio import Entrez, SeqIO
from Bio.Seq import Seq
from time import sleep

# It's good practice to provide your email to NCBI.
Entrez.email = "your.email@example.com"

def calculate_gc_content(sequence):
    """
    Calculates the GC content of a given DNA sequence.
    GC content is the percentage of Guanine (G) and Cytosine (C) bases.
    """
    # Step 2: Calculate GC Content
    # First count the number of 'G' in the sequence
    g_count = sequence.count("G")
    # Count the number of 'C' in the sequence
    c_count = sequence.count("C")
    # The total GC count is the sum of both G and C
    gc_count = g_count + c_count
    # Find the total length of the sequence
    total_len=len(sequence)

    # We add a check for when the sequence is empty
    if total_len==0:
        return 0.0
    #The GC percent = (GC content/total length)*100
    gc_percent = (gc_count/total_len)*100

    return gc_percent

def translate_sequence(sequence):
    """
    Translates a DNA sequence into an amino acid sequence.
    """
    # This is a placeholder for the translation logic.
    pass

def fetch_and_analyze(gene_ids):
    """
    Fetches sequences for a list of gene IDs from NCBI,
    calculates GC content, and translates the sequence.
    """
    # Step 2: Fetch the sequence data from NCBI
    # Entrez.efetch is the function for downloading full records from NCBI databases.
    # 'db="nuccore"' specifies that we want to search in the Nucleotide database.
    # 'id=gene_ids' is the list of IDs we want to retrieve.
    # 'rettype="fasta"' tells NCBI to send the data in FASTA format, which is simple and easy to parse.
    # 'retmode="text"' specifies the format of the returned data.
    print(f"Fetching sequences for Gene IDs: {', '.join(gene_ids)}...")
    handle = Entrez.efetch(db="nuccore", id=gene_ids, rettype="fasta", retmode="text")
    
    # The data comes back as a single block of text. We need to parse it.
    # SeqIO.parse() is a powerful tool that can read a file (or in this case, a handle)
    # containing multiple sequences and treats it like a list of sequence records.
    # It understands the FASTA format, automatically separating each entry.
    for record in SeqIO.parse(handle, "fasta"):
        # The 'record' object contains information about the sequence.
        # record.id gives us the accession number (e.g., "NM_000518.5").
        # record.description gives the full description line from the FASTA file.
        # record.seq is the actual DNA sequence itself.
        print("\n--- Analyzing Record ---")
        print(f"ID: {record.id}")
        print(f"Description: {record.description}")
        print(f"Sequence: {record.seq[:60]}...") # Print first 60 characters
        print(f"Length: {len(record.seq)} bp")

        # Now we'll call our calculate_gc_content analysis functions
        gc_content=calculate_gc_content(record.seq)
        print(f"GC Content: {gc_content:.2f}%")
        # translate_sequence(record.seq)

    # It's important to close the handle to NCBI when you're done with it.
    handle.close()
    print("\n--------------------------")


if __name__ == "__main__":
    # For this step, we need GenBank accession numbers, not Gene IDs.
    # Let's use the accession number for the reference sequence of human HBB and INS genes.
    # NM_000518.5 -> HBB (Hemoglobin Subunit Beta)
    # NM_000207.3 -> INS (Insulin)
    sample_accession_ids = ["NM_000518.5", "NM_000207.3"] 
    
    print("Starting sequence analysis...")
    fetch_and_analyze(sample_accession_ids)
    print("Analysis complete.")


