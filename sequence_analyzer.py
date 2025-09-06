# sequence_analyzer.py

# Step 1: Import necessary libraries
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
    g_count = sequence.count("G")
    c_count = sequence.count("C")
    gc_total = g_count + c_count
    total_length = len(sequence)
    
    if total_length == 0:
        return 0.0

    gc_percentage = (gc_total / total_length) * 100
    return gc_percentage

def translate_sequence(sequence):
    """
    Translates a DNA sequence into an amino acid sequence.
    """
    # Step 4: Translate the DNA sequence to a protein sequence.
    # The .translate() method on a Biopython Seq object does all the work.
    # It reads the sequence codon by codon (in groups of 3 bases) and
    # converts them to the corresponding amino acid.
    # We wrap this in a try-except block to handle potential errors,
    # for example, if the sequence length is not a multiple of 3.
    try:
        # The asterisk '*' in the output represents a stop codon, which signals
        # the end of translation.
        protein_sequence = sequence.translate(to_stop=True)
        return protein_sequence
    except Exception as e:
        # If translation fails, we'll return an error message.
        return f"Could not translate sequence. Error: {e}"


def fetch_and_analyze(gene_ids):
    """
    Fetches sequences for a list of gene IDs from NCBI,
    calculates GC content, and translates the sequence.
    """
    print(f"Fetching sequences for Gene IDs: {', '.join(gene_ids)}...")
    handle = Entrez.efetch(db="nuccore", id=gene_ids, rettype="fasta", retmode="text")
    
    for record in SeqIO.parse(handle, "fasta"):
        print("\n--- Analyzing Record ---")
        print(f"ID: {record.id}")
        print(f"Description: {record.description}")
        print(f"Sequence: {record.seq[:60]}...")
        print(f"Length: {len(record.seq)} bp")

        gc_content = calculate_gc_content(record.seq)
        print(f"GC Content: {gc_content:.2f}%")

        # Now we call our final function to get the amino acid sequence.
        amino_acid_sequence = translate_sequence(record.seq)
        print(f"Amino Acid Sequence: {amino_acid_sequence[:60]}...")

    handle.close()
    print("\n--------------------------")


if __name__ == "__main__":
    sample_accession_ids = ["NM_000518.5", "NM_000207.3"] 
    
    print("Starting sequence analysis...")
    fetch_and_analyze(sample_accession_ids)
    print("Analysis complete.")
