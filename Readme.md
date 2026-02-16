# Affine Gapped Local Alignment Tool

This project is a Python-based implementation of the **Smith-Waterman Algorithm** with **Gotoh’s improvement** for Affine Gap Penalties. It is designed to perform optimal local sequence alignment between two nucleotide sequences.

## Student Information
- **Name:** Apoorv Kumar
- **Entry No:** 2023BB10474

## Features
- **Local Alignment:** Specifically identifies the best matching sub-regions within sequences.
- **Affine Gap Penalty:** Uses separate penalties for "Opening" a gap and "Extending" a gap to provide more biologically accurate results.
- **Automatic File Loading:** Automatically detects and parses sequences from the project directory.

## Setup Instructions

### 1. Prepare your Data
To run the tool, you must place your FASTA sequences in the folder named `data`.
- Rename your first sequence file to: `i1.fa`
- Rename your second sequence file to: `i2.fa`

*Note: The code is configured to look for the `.fa` extension inside the `/data` directory.*

### 2. Requirements
This tool requires **NumPy**. You can install it using pip:
```bash
pip install numpy