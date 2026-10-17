# FASTA Parser & GC Content Analyzer

## Overview
This module provides a robust tool for reading `.fasta` files—the standard format for biological sequences—and calculating basic genomic metrics like GC content.

## Features
- **Multi-Sequence Support**: Handles files containing multiple genes/proteins.
- **Metadata Extraction**: Automatically parses headers and sequence lengths.
- **GC Calculation**: Provides the percentage of Guanine and Cytosine, a key metric for DNA stability and gene expression analysis.

## Usage
Place your `.fasta` files in the `/data` directory. Run the script from the root folder:
```bash
python3 fasta_parser/fasta_parser.py
