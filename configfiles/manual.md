# RNAcal User Manual

## Introduction
RNAcal is a powerful tool for RNA sequence analysis and mass calculation. This manual will guide you through its features and usage.

## Features
- RNA sequence input and validation
- Mass calculation for RNA sequences
- Support for custom residues and modifications
- 5' and 3' end modification options

## Usage

### 1. Entering RNA Sequence
Enter your RNA sequence in the main text box. The sequence should consist of standard RNA bases (A, U, G, C) and any custom residues you've defined.

### 2. Selecting 5' and 3' End Modifications
Use the dropdown menus to select modifications for the 5' and 3' ends of your RNA sequence.

### 3. Adding Custom Modifications
Enter custom modifications in the format: shortname(site). Multiple modifications should be separated by semicolons. For example: m6A(18);acp3U(39)

### 4. Calculating Mass
Click the "Calculate" button to compute the mass of your RNA sequence with the specified modifications.

### 5. Custom Residues
To add or modify custom residues, use the "Residue Config" option in the settings menu.

## Notes and Precautions
- Ensure that all custom residues are properly defined before using them in sequences.
- Modification sites are numbered from 5' to 3', with the first nucleotide being position 0.
- The software assumes standard RNA chemistry unless otherwise specified.
- Always double-check your input to ensure accuracy in mass calculations.

## Troubleshooting
If you encounter any issues or unexpected results:
- Verify that your sequence input is correct and contains only valid characters.
- Check that all custom modifications and residues are properly defined.
- Ensure that modification sites are within the range of your sequence length.
- If problems persist, please contact support with a detailed description of the issue.