# Gene Sequence Fetcher and Analyzer
## Description
This is a python script aimed to automate the process of fetching & analysing the DNA sequences data taken from the National Centre for Biotechnology Information (NCBI) database It is a tool designed for students and researchers to gather genetic information.

## Features
- **User Input** : Allows the user to give a comma separated list of NCBI accession numbers for analysis
- **Robust Validation** : Checks each ID individually with the NCBI database to ensure each input is valid
- **Sequence Fetching** : Downloads the full sequence data in FASTA format.
- **GC Content Calculation** : Calculates the % of Guanine (G) and Cytosine (c) bases in the sequence
- **DNA to Protein Translation** : Is able to translate the DNA sequence into its corresponding amino acid sequence

## How to Use
1.  Clone this repository or download `sequence_analyzer.py`.
2.  Ensure you have Python and Biopython installed (`pip install biopython`).
3.  Run the script from your terminal: `python sequence_analyzer.py`
4.  When prompted, enter the NCBI accession numbers you wish to analyze.

## Technologies Used
-   Python
-   Biopython library
-   NCBI Entrez E-utilities API
