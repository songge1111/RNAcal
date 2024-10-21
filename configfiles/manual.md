# RNAcal User Manual

## Introduction
RNAcal is a powerful tool for RNA sequence analysis and mass calculation. This manual will guide you through its features and usage.

## Features
- RNA sequence input and validation
- Mass calculation for RNA sequences
- Support for custom residues and modifications
- 5' and 3' end modification options

## Usage

### 1. Entering RNA/DNA Sequence
Enter your RNA sequence in the Sequence text box. The sequence should consist of standard RNA bases (A, U, G, C) and any custom residues you've defined in rna_residue.ini or dna_residue.ini file.

### 2. Selecting 5' and 3' End Modifications
Use the dropdown menus to select modifications for the 5' and 3' ends of your RNA sequence.

### 3. Adding Modifications
Enter modifications in the format: shortname(site). Multiple modifications should be separated by semicolons. For example: 'm6A(18);acp3U(39)'.

### 4. Specifying Modification Sites
Modification sites can range from -1 to the length of the sequence (seqlen). Here's what each value represents:

* -1: Modification on the 5' end (prime5)
* 0 to (seqlen-1): Modifications on each nucleotide from 5' to 3' end
* seqlen: Modification on the 3' end (prime3)

Note that nucleotide numbering starts at 0. For example, in a sequence of length 20, valid modification sites would be -1, 0, 1, 2, ..., 18, 19, 20.

### 4. Calculating Mass
Click the "Calculate" button to compute the mass of your RNA/DNA sequence with the specified modifications.

### 5. Custom Residues
To add or modify custom residues, use the "Residue Config" option in the settings menu.
When defining custom residues, please note that a residue includes three parts: 

* Base
* Ribose
* Phosphate

And note that RNAcal uses the following basic block structure. Make sure to write the molecular formula for new residues according to the structure shown in the image below:

![RNA residue structure](RNA_basic_blocks.png)

When defining a new residue, you need to provide the following information:

1. **Name**: Residue name
2. **Formula**: Molecular formula of the residue
3. **Mono Mass**: Monoisotopic mass of the residue
4. **Base Formula**: Molecular formula of the neutral base
5. **Base Mono Mass**: Monoisotopic mass of the neutral base

Please ensure that the provided information is accurate to guarantee the precision of mass calculations.

### 6. Custom Modifications
To add or modify custom modifications, use the "Modification Config" option in the settings menu. This allows you to define new modifications or edit existing ones for both RNA and DNA.

When defining a new modification, you need to provide the following information:

1. **Name**: Full name of the modification (should not contain square brackets，'[]')
2. **Short name**: Unique identifier for the modification
3. **Mod Type**: Type of modification (can be one of five values: NORMAL, Oligo 5-term, Oligo 3-term, RNA 5-term, RNA 3-term)
4. **Site**: The site(s) where the modification occurs
5. **Moiety**: The part of the nucleotide where the modification occurs (can be: ribose, base, phosphate, or no (if unclear))
6. **Formula**: Molecular formula (number of each element should be in parentheses)
7. **Mono mass**: Monoisotopic mass of the modification
8. **Average mass**: Average mass of the modification
9. **MODOMICS ID**: ID of the modification in the MODOMICS database (use -1 for DNA modifications or RNA modifications not recorded in the MODOMICS database)

Ensure that all information is accurate to maintain the precision of mass calculations and proper identification of modifications in your sequences.

### 7. Custom 5' and 3' Termini
You can customize the 5' and 3' termini options using the "Termini Config" in the settings menu. This feature allows you to define new terminal modifications for your RNA/DNA sequences.
When defining new 5' or 3' terminal modifications, you need to provide the following information:

1. **Name[Short Name]**: The full name and short name of the modification. If there's no short name, provide only the full name.
   For example: "Phosphate[P]" or "Hydroxyl"
2. **Formula**: The molecular formula of the modification, represented using element symbols and quantities.
   For example: "H(1)O(3)P(1)" or "H(1)O(1)"
3. **Monomass**: The precise monoisotopic mass of the modification, typically accurate to four decimal places.
   For example: "79.9663" or "17.0027"

Please ensure that the provided information is accurate to guarantee the precision of mass calculations. Correctly defining 5' and 3' terminal modifications is crucial for accurately calculating the mass of RNA/DNA sequences.


### 8. Custom Peak Loss
RNAcal allows you to define custom peak losses, which are molecular groups that may be lost during mass spectrometry. To configure custom peak losses:

1. Go to the "Peak Loss Config" in the settings menu.
2. Here you can view, add, or modify peak loss definitions.
3. Default peak losses include base loss, H2O loss, and H3PO4 loss.
4. You can define additional peak losses based on your specific needs.

In mass spectrometry, peak loss is a process where a mass is modified from a main ion. Therefore, each peak loss consists of two parts: main info, representing the main ion, and loss info, representing the lost mass portion. You need to define the fllowing infomation when you define a new peak loss:

Main info: Information about the main ion

   * **Main Sequence Type**: The type of sequence: 'RNA' or 'DNA'
   * **Main Name**: The name of main group.
   * **Main Neutral Formula**: The neutral formula of main part.
   * **Main Charge**: The charge of the main ion.
   * **Main Ion Mode**: '+', positive ion mode; or '-', negative ion mode.
   * **Main Neutral Mass**: neutral mono mass of main part.

Loss info: Information about the lost mass

   * **Loss Seq Type**: The type of sequence: 'RNA' or 'DNA'.
   * **Loss Ion Mode**: '-', or '+'
   * **Loss Name**: the name of loss group.
   * **Loss Neutral Formula**: the neutral formula of loss group.
   * **Loss Charge**: the charge of loss group.
   * **Loss Num**: the number of defined loss group happened on the main group.
   * **Mono mass**: The monoisotopic mass of the lost mass

After you know all information of a new peak loss, you should then distinguish whether you need to define a Parent peak loss, Sequencing & internal peak loss, or Low m/z range peaks. 

For parent peak loss, or Sequencing & internal peak loss, please enter the following information:

   * **Loss Seq Type**, **Loss Ion Mode**, **Loss Name**, **Loss Neutral Formula**, **Loss Charge**, **Loss Num**, **Mono mass**

For low m/z range peaks, please enter the following information:

   * **Main Name**, **Main Neutral Formula**, **Main Charge**, **Main Ion Mode**, **Main Neutral Mass**

Peak losses are crucial for accurately interpreting mass spectrometry data, as they account for common fragmentations that occur during the analysis process.


## Notes and Precautions
- Ensure that all custom residues are properly defined before using them in sequences.
- Modification sites are numbered from 5' to 3', with the first nucleotide being position 0. The site for 5' end modification is -1, and the site for 3' end modification is seqlen.
- The software assumes standard RNA/DNA chemistry unless otherwise specified.
- Always double-check your input to ensure accuracy in mass calculations.

## Troubleshooting
If you encounter any issues or unexpected results:

- Verify that your sequence input is correct and contains only valid characters.
- Check that all custom modifications and residues are properly defined.
- Ensure that modification sites are within the range of your sequence length.
- If problems persist, please contact support with a detailed description of the issue.

## Contact
For any questions or further assistance, please contact 'songge@nibs.ac.cn'.
