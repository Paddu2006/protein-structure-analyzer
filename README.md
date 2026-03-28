# Protein Structure Analyzer

A Python tool that analyzes protein structure, amino acid composition
and physicochemical properties with direct PDB database integration.
Built as Phase 2 - Project 3 of my bioinformatics-to-tech portfolio.

## Features
- Downloads real protein structures from RCSB PDB database
- Analyzes amino acid composition and grouping
- Calculates molecular weight, hydrophobicity, net charge and pI
- Predicts secondary structure elements
- Generates 4 visualization charts
- Supports manual sequence input and sample proteins
- Auto-saves results to timestamped file

## Sample Results

Hemoglobin (1HHO from PDB):
Length         : 141 amino acids
Molecular weight: 15.13 kDa
Hydrophobicity : 0.035
Alpha Helix    : 31.91%
Beta Sheet     : 22.7%

Insulin:
Length         : 110 amino acids
Molecular weight: 11.98 kDa
Hydrophobicity : 0.193
Alpha Helix    : 36.36%

Lysozyme:
Length         : 130 amino acids
Molecular weight: 14.7 kDa
Hydrophobicity : -0.485
Net Charge     : 8.1

## Tech Stack
- Python 3.13
- Matplotlib
- urllib (PDB download)
- Git + GitHub

## Usage
python protein_analyzer.py

Choose from 3 options:
1. Enter protein sequence manually
2. Download from PDB database (e.g. 1HHO, 1TIM)
3. Use built-in sample proteins

## Project Roadmap
- Phase 2 Project 1 - Sequence Alignment Tool - Done
- Phase 2 Project 2 - Gene Expression Analysis - Done
- Phase 2 Project 3 - Protein Structure Analyzer - Done
- Phase 2 Project 4 - Genomic Variant Database - Coming soon
- Phase 2 Project 5 - Disease Prediction ML - Coming soon

## Author
Padma Shree Jena
Bioinformatics + Tech Enthusiast | Python | R | Bash
GitHub: https://github.com/Paddu2006

## License
MIT License
