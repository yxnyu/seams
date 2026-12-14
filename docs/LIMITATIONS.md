# Limitations — read before citing a number

**Noise and resolution**

1. **One run per card and arm.** The same prompt run twice gave per-card predictions that correlate 0.91–0.93, so differences within about ±0.02 are of the size of run-to-run noise. The cluster bootstrap resamples sequence clusters, not repeated runs.
2. **Few clusters decide the class results.** The 125 clusters are unevenly sized (protease–inhibitor: 926 variants in 7 clusters; TCR–pMHC: 434 in 4). Class-wise tables are exploratory and were not pre-registered.
3. **No multiplicity correction.** Round 2 has 5 secondary contrasts × 3 metrics; the baseline comparison adds more. An interval that barely excludes 0 (for example L20 − B Spearman +0.029 [+0.009, +0.050]) is weak evidence.

**What the arms are**

4. **The original arm (O) is not comparable in a clean way.** Its card generator was lost and its 3,945 predictions were recovered from agent transcripts. It was tested by Opus-class agents with a long unrelated context, whereas B, L5, L10 and L20 were tested by Sonnet 5.5 agents with a clean context. The B − O gain mixes the rebuilt card (one numbering frame, 5 Å contact definition without a cap, a different SASA convention, different contact labels) with the change of tester. A 400-sample control suggests the tester change alone is about +0.01; which card change matters was not tested.
5. **The tester effort level was never set and is not recorded.** Statements such as "at maximum effort" cannot be made about any tester.
6. **"L20" has 14.3 lines, not 20.** Observer 2 designed only 7 items; none were added to reach a target.
7. **The observers' lines add little.** The pre-registered primary contrast (L10 − B, Pearson) is +0.000 [−0.020, +0.029]; L20 − B is +0.015 [−0.005, +0.041]. The gain over the original run is mostly the rebuilt base card. On Spearman and on antibody–antigen complexes the lines help more, but those are secondary or exploratory results.
8. **One observer per round, 8 structures each.** Another observer might design different lines.
9. **Identity masking is partial by nature.** PDB ids, chain labels and residue numbers are masked and no names appear in any card. The observers saw real amino-acid sequences inside the anonymised structures; they were told not to identify proteins and no protein name appears in their outputs, but this is an instruction plus a manual check, not physical isolation. Whether a tester can recognise a complex from its contact pattern cannot be excluded.
10. **Rebuilding the observer lines is not bit-exact** (one tie-sensitive line; see `docs/REPRODUCE.md`). All scores use the shipped cards, which are the ones the testers read.

**The benchmark**

11. **3,945 of 4,191.** Our pipeline lost 246 variants in 27 complexes after the SKEMPI row filter; the reason is not recorded in any ledger. They include many antibody–antigen variants (for example in 3BN9, 3NGB, 3SE8, 3SE9).
12. **Duplicate measurements are averaged in ΔΔG space**, one label per variant; the StaB-ddG pipeline keeps the first entry instead. About 12 % of the variants the baseline files share with ours carry a different label there (10 differ by more than 1 kcal/mol). Everything here is scored against our label.

**The baseline comparison**

13. **The baselines were run by someone else, with their configuration** (FoldX: five `RepairPDB` steps and `BuildModel` with ten runs; Flex ddG: the Kortemme-lab scripts). The README of that repository calls the FoldX parameters crucial to accuracy but does not say how they were chosen. An earlier comparison with our own FoldX 5.1 run is not included because its per-variant predictions no longer exist.
14. **StaB-ddG is not zero-shot.** Its final checkpoint is fine-tuned on SKEMPI binding data; its file holds predictions on held-out test clusters. That the zero-shot L20 ties it on 909 variants is a statement about those variants only. (The file itself does not name the model; this comes from the repository's README.)
15. **The common set is narrow.** The 900 variants covered by all three baseline files come from 20 test clusters: 64 % "other", 36 % TCR–pMHC, no antibody–antigen and no protease–inhibitor complexes. It has 30 sequence clusters, so differences below about 0.05 cannot be seen. For the other classes only the Flex ddG ∩ FoldX set (2,751 variants) is available, and for FoldX alone 2,879.
16. **"Largest gap on antibody–antigen" is specific to FoldX.** Against Flex ddG the antibody–antigen gap is +0.126 [−0.033, +0.219], not resolved. FoldX per class was available for antibody–antigen and overall only, so "the largest across classes" was not tested.
17. **Flex ddG has one extreme prediction** (139.4 kcal/mol on `1OGA_ABC_DE` `SE95A`, label −0.02). It distorts Pearson only; Pearson columns in the baseline comparison drop that variant for all methods (post hoc).

**Cost and environment**

18. A full set of five tester runs cost about 10.7 M output tokens; a re-run is a purchase, not a script. Tested on macOS with two Python/numpy builds; other platforms untested.
