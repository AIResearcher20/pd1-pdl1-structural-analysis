# pd1-pdl1-structural-analysis

PD-1/PD-L1 Structural Interface Analysis

Pipeline for structural interface analysis of PD-1/PD-L1 complexes from PDB entries 4ZQK and 5IUS.

Data

PDB PD-1 chains PD-L1 chains Resolution
4ZQK B A 2.45 A
5IUS A, B C, D 2.89 A

4ZQK carries the C93S substitution in PD-1. 5IUS has two copies of each protein in the asymmetric unit. Domain swapping in PD-L1 was reported as a crystallographic artifact by Pascolutti et al. 2016.

Chain combinations

· 4ZQK: A (PD-L1) with B (PD-1)
· 5IUS: A (PD-1 HAC) with C (PD-L1)
· 5IUS: B (PD-1 HAC) with D (PD-L1)

All four 5IUS combinations (A-C, A-D, B-C, B-D) are computed to test which pairs interact. A-D and B-C are comparisons, not physiological complexes.

Repository layout

```
.github/workflows/run_analysis.yml
data/
docs/methodology.md
results/
results_summary/
src/
  01_fetch_validate.py
  02_interface_contacts.py
  03_contact_matrix_5ius.py
  04_bsa_freesasa.py
  05_salt_bridge.py
  06_comparative_report.py
  07_plots.py
environment.yml
README.md
```

Steps

1. 01_fetch_validate.py: downloads mmCIF from RCSB, checks resolution and chains, extracts sequences, maps residues through SIFTS to UniProt, validates mutations, records SHA-256 checksums.
2. 02_interface_contacts.py: heavy-atom contacts between paired chains at 4.0, 4.5, and 5.0 A.
3. 03_contact_matrix_5ius.py: contact counts for all four 5IUS chain combinations.
4. 04_bsa_freesasa.py: FreeSASA with Lee-Richards, 100 slices, probe radius 1.4 A, protein residues only. BSA total = SASA_A + SASA_B - SASA_complex. Per-partner value is BSA total / 2.
5. 05_salt_bridge.py: charged side-chain atoms within 4.0 A. Arg/Lys and His contacts are reported separately.
6. 06_comparative_report.py: merges contact matrix, BSA, interface summaries, and residue-level comparisons.
7. 07_plots.py: four summary figures.

Results

5IUS contact matrix

Pair 4.0 A 4.5 A 5.0 A
A-C 100 / 33 199 / 47 370 / 54
A-D 0 / 0 1 / 1 2 / 2
B-C 0 / 0 0 / 0 0 / 0
B-D 91 / 31 188 / 40 347 / 54

Atom contact pairs and residue pairs. A-C and B-D dominate at every cutoff; A-D and B-C are near zero.

Buried surface area

Pair BSA total (A^2) BSA per partner (A^2)
4ZQK 1570.85 785.42
5IUS A+C 1724.52 862.26
5IUS B+D 1673.16 836.58

The 5IUS interface is 100 to 155 A^2 larger than 4ZQK. The A+C and B+D values differ by 51 A^2.

Interface residues at 4.5 A

Pair PD-1 PD-L1 Residue pairs Atom contacts
4ZQK 21 18 46 230
5IUS A+C 23 18 47 199
5IUS B+D 20 18 40 188

Residue conservation between 5IUS copies

At 4.5 A, 18 PD-1 residues are shared between A+C and B+D with no exclusive residue. At 5.0 A, positions 61 and 68 appear only in B+D. Position 68 is the Y68H substitution.

Charged contacts

Pair Arg/Lys-Asp/Glu His-Asp/Glu
4ZQK 3 0
5IUS A+C 3 1
5IUS B+D 3 2

4ZQK: Asp77 with Lys124, and Glu136 with Arg113 at two atom pairs.

5IUS A+C: Glu70 with Arg125 at three atom pairs; His68 with Asp122 at one.

5IUS B+D: Glu70 with Arg125 at three atom pairs; His68 with Asp122 at two.

M70E and Y68H introduce these contacts; wild-type PD-1 has Met70 and Tyr68 at the same positions. His-Asp/Glu contacts depend on protonation and are not reported as confirmed salt bridges.

Mutation validation

4ZQK: 221 residues checked. 220 match UniProt. One difference: C93S in chain B. Chain accessions matched Q15116 (PD-1) and Q9NZQ7 (PD-L1).

5IUS: 657 residues across four chains. Verified differences correspond to 11 positions, each present in two PD-1 chains: V64H, L65V, N66V, Y68H, M70E, N74G, K78T, C93A, L122V, A125V, A132I.

The PDB mutation count (11) and the count reported by Pascolutti et al. 2016 (10) differ. The cause is not determined in this analysis.

Figures

results_summary/plots/bsa_comparison.png

results_summary/plots/contact_matrix_5ius.png

results_summary/plots/interface_residues.png

results_summary/plots/salt_bridges.png

Outputs

```
results_summary/
  4zqk/            bsa.json, interface_4.5.json, salt_bridges.json
  5ius_AC/         bsa.json, interface_4.5.json, salt_bridges.json
  5ius_BD/         bsa.json, interface_4.5.json, salt_bridges.json
  comparative_report.json
  contact_matrix.json
  plots/           four PNG figures
```

Full intermediate outputs are under results/ and uploaded as workflow artifacts with 30-day retention.

Execution

Push to main or run workflow_dispatch. The workflow sets up Python 3.11, installs biopython 1.83, freesasa 2.2.1, numpy 1.26.4, scipy 1.13.0, matplotlib 3.8.4, runs the seven scripts in order, checks that expected output files exist, uploads results/ and data/ as artifacts, and commits results_summary/ on success.

environment.yml is present but not used by the workflow.

Limitations

4ZQK carries C93S and is not fully wild-type.

Domain swapping in 5IUS is a crystallographic artifact; A+C and B+D are analyzed as separate chain pairs.

His-Asp/Glu contacts depend on protonation.

Structural contacts describe geometric proximity and do not establish favorable energetics. BSA is not binding affinity. Residue numbering and chain mapping affect cross-structure comparisons. Differences between PDB entries may reflect constructs, mutations, or other structural factors.

Related analysis

A complementary analysis is available at:

https://github.com/AIResearcher20/pd1-pdl1-mutation-analysis

That repository covers C-alpha RMSD, local backbone displacement, residue-level SASA, and mmCSM-PPI predictions. Mutation validation counts are consistent between the two repositories. The complementary work is separate from the GitHub Actions workflow here.
