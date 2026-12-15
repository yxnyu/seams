# Limitations — read before citing a number

**Noise and resolution**

1. **One prediction per SEAMS-PPI record.** The same prompt run twice gave per-card predictions that correlate 0.91–0.93, so differences within about ±0.02 are of the size of run-to-run noise. The cluster bootstrap resamples sequence clusters, not repeated runs.
2. **Few clusters decide the class results.** The 125 clusters are unevenly sized (protease–inhibitor: 926 variants in 7 clusters; TCR–pMHC: 434 in 4). Class-wise tables are exploratory and were not pre-registered.
3. **Multiple comparisons.** The original study tested several contrasts without a multiplicity correction. This page covers SEAMS-PPI only. The subgroup results are exploratory.

**What the SEAMS-PPI analysis establishes**

4. **Record construction.** The evaluation uses the complete SEAMS-PPI record. Its score alone cannot establish which individual fields contributed to performance. In the original analysis, the estimated difference in Pearson correlation associated with the additional annotations was +0.015 (95% interval −0.005 to +0.041).
5. **Tester settings.** The tester effort setting was not recorded.
6. **Token counts.** The 748-token mean is an estimate across the full benchmark. The archive does not contain all the per-case coordinate counts needed to verify the reported 0.45% independently.
7. **Scope.** The repository contains predictions for the 551 antibody cases and one complete SEAMS-PPI text example. The full set of 3,945 predictions is outside this checkout.
8. **One observer per round, 8 structures each.** Another observer might design different lines.
9. **Identity masking is partial by nature.** PDB ids, chain labels and residue numbers are masked and no names appear in any card. The observers saw real amino-acid sequences inside the anonymised structures; they were told not to identify proteins and no protein name appears in their outputs, but this is an instruction plus a manual check, not physical isolation. Whether a tester can recognise a complex from its contact pattern cannot be excluded.
10. **Rebuilding the observer lines is not bit-exact** (one tie-sensitive line; see [reproduction notes](REPRODUCE.md)). The reported scores use the original frozen texts.

**The benchmark**

11. **3,945 of 4,191.** Our pipeline lost 246 variants in 27 complexes after the SKEMPI row filter; the reason is not recorded in any ledger. They include many antibody–antigen variants (for example in 3BN9, 3NGB, 3SE8, 3SE9).
12. **Duplicate measurements are averaged in ΔΔG space**, one label per variant; the StaB-ddG pipeline keeps the first entry instead. About 12 % of the variants the baseline files share with ours carry a different label there (10 differ by more than 1 kcal/mol). Everything here is scored against our label.

**The baseline comparison**

13. **External predictions.** The original study used third-party baseline predictions with settings chosen by their authors.
14. **StaB-ddG is not zero-shot.** Its final checkpoint is fine-tuned on SKEMPI binding data; its file holds predictions on held-out test clusters. That the zero-shot SEAMS-PPI ties it on 909 variants is a statement about those variants only. (The file itself does not name the model; this comes from the repository's README.)
15. **The common set is narrow.** The 900 variants in the original shared comparison come from 20 test clusters: 64 % "other", 36 % TCR–pMHC, no antibody–antigen and no protease–inhibitor complexes. The broader 909-variant comparison with StaB-ddG covers 30 clusters.
16. **Antibody–antigen comparisons.** The reported difference between SEAMS-PPI and Flex ddG was +0.126 [−0.033, +0.219]. The interval includes zero.
17. **Flex ddG has one extreme prediction** (139.4 kcal/mol on `1OGA_ABC_DE` `SE95A`, label −0.02). It distorts Pearson only; Pearson columns in the baseline comparison drop that variant for all methods (post hoc).

**Cost and environment**

18. The bundled checks run offline. Repeating the original model calls would incur a separate cost and could produce different answers.
