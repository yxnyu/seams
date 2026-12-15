# SEAMS-PPI protocol

This page describes the SEAMS-PPI records used for masked single substitutions. The [reproduction guide](REPRODUCE.md) lists what can be checked with this repository.

## 1. Benchmark

* **Source:** SKEMPI 2.0 (`skempi_v2.csv`, 7,085 rows). The row filter is the project's own code (`src/ppi_iface/acquire/skempi.py`): single-point substitutions only (1,973 multi-point rows dropped), both affinities present (156 rows dropped), temperature 270–340 K (4 rows dropped), duplicate measurements of one variant averaged in ΔΔG space (761 rows folded in). That leaves **4,191** unique single-point variants.
* **Evaluation set:** **3,945** of them in **313 complexes** (246 variants in 27 complexes were lost between the row filter and the final table; the reason is not recorded in any ledger, see [LIMITATIONS](LIMITATIONS.md)).
* **Label:** ΔΔG = RT ln(K_D,mut / K_D,wt) in kcal/mol; positive = the mutation weakens binding.
* **Clusters:** 125 sequence clusters at 60 % identity (MMseqs2). The bootstrap resamples whole clusters to account for related variants.
* **Classes** (SKEMPI `Hold_out_type`, used only to stratify reports): other 2,034, protease–inhibitor 926, antibody–antigen 551 (539 + 12 labelled both), TCR–pMHC 434.

## 2. What the model reads

For each masked study identifier (`S_id`), SEAMS produces a single plain-text SEAMS-PPI record. Its length varies with the contacts and applicable annotations. The task instructions and the model’s numerical answer are separate from the record.

| Information in SEAMS | Where to find it |
|---|---|
| Interface overview | Masked complex, interacting chains, buried area and interface size |
| Local environment | Query site, structural role, exposure and contribution to the interface |
| Substitution properties | Changes in side-chain properties relative to the reference |
| Partner contacts | Residues, contact types and distances, with annotations for the proposed substitution |
| Coordinate provenance | Masked chain and residue references in the text, linked to the original coordinates through a separate mapping |

## 3. How the record is assembled

1. **Mask identifiers.** Assign the two partners the labels `M` and `U`, replace the complex identifier with an opaque code and use consistent residue numbers across the masked structure and the record. Keep the reverse mapping outside the model input.
2. **Render the common SEAMS fields.** The [renderer](../src/bcards/render.py) writes the interface overview, site information, substitution and contact list in a fixed order.
3. **Append the annotations.** Two observer agents designed complementary rules using the same eight masked structures. They had no experimental labels, class labels, original identifiers or prediction results. The [first module](../src/observers/observer1_extra_lines.py) describes local changes and contacts. The [second](../src/observers/observer2_extra_lines.py) adds environmental context and checks on the structure. The study ran these fixed modules for every case. Replaying a saved record requires no agent calls.
4. **Check the record.** The offline [reader](../skills/seams/scripts/seams_ppi.py) assembles the saved body and the two ordered lists of annotations. It keeps the blank separator, spacing and final newline, encodes the result as UTF-8 and compares its SHA-256 digest with the stored value. The bundled example is `S00004` (also `E0826`).

The five rows above describe the information represented. The three stored text fragments describe the file layout. The private mapping stays outside the text.

## 4. Length and evaluation

Across 3,945 substitutions the estimated average SEAMS-PPI length was **748 tokens** using the study’s character-count approximation (characters divided by four). The revised Figure 1B reports **0.45%** of the coordinate-token count for the two interacting chain groups. This excludes instructions. The single-example calculation in Supplementary Table R1.1 uses a tokenizer and also reports a complete prompt length. See the [figure notes](../figures/README.md) for provenance.

Masking limits access to explicit identifiers. Recognizable sequences or geometry can still reveal complex identity. The audit script examines recorded tool calls and file paths.

The study froze the records and task headers before evaluation. SEAMS-PPI was tested in 40 batches shuffled with the original archived seed. The tester (`claude-sonnet-5-5`) received only its assigned task. It returned one prediction per case, rounded to one decimal place. The submission wrapper checked the identifiers and numeric values. The tester effort setting was not recorded. The full transcripts and batch files are outside this checkout.

The antibody group in Figure 2B contains 539 single-class and 12 dual-class records, each counted once. The pooled Spearman correlation uses average ranks for ties. Subgroup analyses are exploratory. This SEAMS-PPI summary selects part of the original experiment and does not redefine its prespecified comparisons.

## 5. External comparisons

The original study specified the following rules before comparing SEAMS-PPI with external predictions. The [comparison script](../scripts/baselines/compare_baselines.py) implements these rules.

* Key = PDB-complex string + cleaned mutation code; single substitutions only.
* Every method is scored against **our** label. The baseline files use the opposite sign (their ddG = −RT ln(K_D,mut/K_D,wt)); their predictions are used as −`ddG_pred`.
* The primary comparison used the 900 variants shared by the original baseline files. Secondary analyses included subsets with broader coverage, an antibody–antigen comparison and the mean within-complex Spearman correlation for complexes with at least 10 variants.
* Metrics: Spearman (primary), Pearson. Cluster bootstrap, 2,000 resamples, seed 0, paired differences on the same resample. "Advantage" = the 95 % interval of the paired difference excludes 0.
* Post hoc, and marked as such in the outputs: the Pearson recomputation without the single variant on which Flex ddG predicts 139 kcal/mol, the label-agreement diagnostics, and the audits of why the common set is small.
