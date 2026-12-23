# Methodology

## Data sources

PDB entries 4ZQK and 5IUS are downloaded as mmCIF from RCSB during workflow execution.

## Chain selection

4ZQK: chains A (PD-L1) and B (PD-1). 5IUS: chains A, B (PD-1 HAC) and C, D (PD-L1). Inter-chain contact matrix for all four combinations (A-C, A-D, B-C, B-D) is computed before interpretation. A+C and B+D are analyzed as separate chain pairs.

## Contact definition

Inter-chain contacts are defined by heavy-atom distance. Hydrogen atoms are excluded. Three cutoffs are reported: 4.0, 4.5, and 5.0 angstrom. Primary cutoff is 4.5 angstrom. Alternate locations: first alternate or blank only. Model number: model 1 only.

## Buried surface area

FreeSASA version 2.2.1 with Lee-Richards algorithm, 100 slices, probe radius 1.4 angstrom. Only standard protein residues are included. Water and ligands are excluded. BSA per partner:

BSA_A = SASA_A - SASA_complex
BSA_B = SASA_B - SASA_complex
BSA_total = BSA_A + BSA_B

Negative values trigger a warning.

## Salt bridge definition

Side-chain oxygen of Asp/Glu within 4.0 angstrom of side-chain nitrogen of Arg/Lys or His. His-Asp/Glu contacts are reported separately and not treated as confirmed salt bridges due to protonation dependence.

## Mutation documentation

4ZQK contains engineered PD-1 C93S. 5IUS contains engineered substitutions in PD-1. Mutation validation uses SIFTS residue-level mapping to UniProt. Status categories: verified, unverified, not_mapped. The 11-vs-10 mutation count discrepancy between PDB annotation and Pascolutti et al. 2016 is documented without assuming cause.

## Interpretation constraints

Domain swapping in 5IUS is a crystallographic artifact. A+C and B+D are not assumed independent physiological complexes. Crystallographic contacts are not interpreted as physiological evidence.
