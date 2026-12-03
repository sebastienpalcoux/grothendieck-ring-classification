# Introduction and categorical-model citation audit

## Deliverable and scope

`history_model_patches.json` contains 32 exact-string replacements. Every old string occurs exactly once across the current `source/classification_round12.tex` and `source/history_and_roadmap.tex`, checked after producing the file. I have not edited either source or the repository.

This audit checked the introduction's 61-row model table, the new-model table, and the historical/roadmap addition. It improves source precision, distinguishes categorical input from the actual rank-six construction, and corrects one historical counting ambiguity. It does **not** claim an independent reconstruction of all 61 associators. The mathematical structural audit and six freshly replayed gates are documented separately in `structural_audit.md`.

## Historical correction

Liu–Palcoux–Ren enumerate **39** rank-six fusion rings of multiplicity one, of which **21** are Grothendieck rings admitting categorification. Their Theorem 1.1 and the introductory rank table explicitly distinguish those numbers. The current sentence “classified all twenty-one multiplicity-one rings” should therefore say “classified the twenty-one rank-six Grothendieck rings of multiplicity one, among thirty-nine fusion-ring candidates.” This distinction matters in a classification manuscript that also uses “fusion ring” for uncategorifiable candidates.

The rank-two series row now specifies recovery of Ostrik's **fusion-ring** classification. Ostrik's Main Theorem additionally classifies the four tensor-equivalence classes; the present series table counts the two based rings. The strengthened wording prevents an accidental claim about associator uniqueness.

The remainder of the new history and roadmap is appropriately qualified: ENO rigidity does not imply rank-finiteness; the modular theorem has an extra braided hypothesis; pivotal rank-three results are not unrestricted sphericality results; Schopieray's example prevents conflating sphericality with pseudo-unitarity; and the sharp numerical global-dimension bound is presented as a consequence of classification, not an a priori justification for a bounded census. The statement that the current sphericality proof is computer-assisted is consistent with its finite arithmetic gates and should remain.

## Frozen census citations

All following theorem counters were checked against the **compiled PDF**, not guessed from source order. The source and PDF are those of the fixed census revision `7905e073e5b01ba6dbe6d772fe9e8eed349d3746`. The extracted text used for the check is `census_frozen_text.txt`. The relevant files have no diff against that revision.

| Census ring | Precise historical result | Role |
|---|---|---|
| R6_2_2 | Proposition 6.2 | Fermionic zesting and full tensor match |
| R6_2_4 | Proposition 6.10 | Category of all modules for the G2 level-four embedding and rank-six tensor match |
| R6_2_14 | Proposition 6.3 | Zesting of the E6 module category and tensor match |
| R6_2_40 | Theorem 6.8; Corollary 6.9 | Equal-phase diagonal-fermion product; identification of the (2,2) instance |
| R6_2_94 | Proposition 6.6; §6.4.3 | Free central-boson quotient and the Ising–P6 application |
| R6_2_143 | Proposition 6.4 | Identification of the commutative even part of the Izumi C5 example |
| R6_2_144 | Proposition 6.14 | Exact Weyl/Verlinde reconstruction of G2 at level three |
| R6_3_218 | Proposition 6.11; Corollary 6.12 | Inversion equivariantization and exact rank-six identification |
| R6_4_22 | Theorem 6.21 | Neutral component for B2 level seven |
| R6_4_91 | Theorem 6.21 | Neutral component for C3 level four |
| R6_4_249 | Theorem 6.18 | Sign-twisted swap equivariantization |
| R6_4_322 | Proposition 6.17 | Mixed half-E6–P6 diagonal-fermion quotient |
| R6_4_629 | Theorem 6.21 | Neutral component for B2 level twelve |
| R6_6_1712 | Proposition 6.19; Corollary 6.20 | TT3 relative-center reconstruction and rank-six identification |
| R6_7_572 | Proposition 6.13 and its following Q8 application | Explicit order-72 semidirect product and all character products |

Proposition 6.3 also gives precise full-tensor identifications for the ADE rows R6_2_75, R6_2_128, and R6_2_140. The suggested patches retain Kirillov–Ostrik as the original categorical input and add this precise identification.

The model-table preamble now explains the source division. In particular CRT/CKMP branching, Izumi's near-group construction, and GNN's relative-center theory should not individually be read as proofs of every rank-six model stated in the same row. The exact companion proposition/theorem is the place to find that construction and complete tensor identification.

## Primary-source checks and additional precise citations

I opened the cited primary papers and checked the following locations.

| Ring/model | Precise citation added |
|---|---|
| TY(C5) | LPR §3.6, no. 7, alongside the original TY paper |
| Fib × Vec(C3) | LPR §3.6, no. 8 |
| Vec(C2) × P5 | LPR §3.6, no. 15: its displayed model is SU(2)5, with the same based ring |
| Fib × Ising | LPR §3.6, no. 12 |
| Haagerup H3 | Grossman–Snyder Theorem 1.4 |
| R′(2) | Meng–Yu v2, Corollary 5.8 |
| Vec(C2) × half-E6 | Ostrik, Theorem 1.1(v); Meng–Yu, Proposition 3.2 |
| R6_2_69 | Choi–Lu–Sun §7.1, Tables 3–4 |
| R6_2_71 | Dong–Palcoux–Wang, Theorem 4.12 |
| Fib × half-E6 | Ostrik rank-two Main Theorem and rank-three Theorem 1.1(v) |
| R(4,6) | Meng–Yu v2, Proposition 5.1 and immediately preceding construction |
| Order-72 representation category | Dong–Palcoux–Wang, Example 2.1, alongside frozen Proposition 6.13 |

Primary documents consulted:

- Liu–Palcoux–Ren, https://arxiv.org/pdf/2010.10264 (v5).
- Grossman–Snyder, https://arxiv.org/pdf/1102.2631 (v2). Its §6.6 really is a subsection numbered in the shared theorem counter, so the existing §6.6 citation for the C5 Izumi parent is valid.
- Meng–Yu, https://arxiv.org/abs/2608.06064v2; the actual paper was accessible through https://borowiecki.dev/pdf/2608.06064. Proposition 3.2, Proposition 5.1, and Corollary 5.8 were checked directly.
- Choi–Lu–Sun, https://arxiv.org/pdf/2310.19867 (v2), §7.1 and Tables 3–4. These contain explicit pentagon solutions for the extension, not only a CFT heuristic.
- Ostrik, https://arxiv.org/pdf/math/0203255, Main Theorem; https://arxiv.org/pdf/1309.4822, Theorem 1.1(v).
- Dong–Palcoux–Wang, https://arxiv.org/abs/2610.35574; actual paper accessed at https://borowiecki.dev/pdf/2610.35574 during the structural audit, including Theorem 4.12 and Example 2.1.

The ABDP rows already carry individual appendix entry numbers. The other direct rows already specify a theorem, definition, figure, table, example, or page (including TT3, 3311, 3^C4, the non-pseudo-unitary example, near-group C5+5, Asaeda–Haagerup, and extended Haagerup). I found no reason to change their model descriptions during this citation audit. Their existing exact locations are preserved.

## The four additional rank-six realizations

The new-results table accurately distinguishes **new categorifications** from previously known candidate fusion rules. R6_4_155 and R6_8_1660 are old census tensors, and C5+40 was an already surviving rule. The multiplicity-sixteen half-E6 extension is beyond the multiplicity-nine census. None of those statements asserts uniqueness of associators.

The correct existence references are the manuscript's new construction theorems. In particular Bischoff's Example 4.11 supplies a coefficient category used in the half-E6 construction; it does not itself construct the new rank-six extension. The parent has already removed that misleading secondary reference from the multiplicity-sixteen model row, which is the right correction.

The rank-eight realization R8_3_941 is a further consequence, not a 62nd row of the rank-six table. Its explicit interval gate was freshly replayed in the structural audit and the status synchronization has been communicated to the repository agent.

## Scope and limitations

No substantive proof is proposed for removal from the merged manuscript. Exact references to pre-existing constructions in the historical census are appropriate and do not move content from either of the two manuscripts being merged. I have not independently re-audited every external construction from scratch, and the present citation work should not be reported as that stronger claim. The detailed independent mathematical review and the exact/interval replays already completed are recorded in the structural report.
