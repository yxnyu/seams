# Protocol

This is the design as it was run. Numbers are copied from the logs of the runs; where a value was not recorded this page says so.

## 1. Benchmark

* **Source:** SKEMPI 2.0 (`skempi_v2.csv`, 7,085 rows). The row filter is the project's own code (`src/ppi_iface/acquire/skempi.py`): single-point substitutions only (1,973 multi-point rows dropped), both affinities present (156 rows dropped), temperature 270–340 K (4 rows dropped), duplicate measurements of one variant averaged in ΔΔG space (761 rows folded in). That leaves **4,191** unique single-point variants.
* **Evaluation set:** **3,945** of them in **313 complexes** (246 variants in 27 complexes were lost between the row filter and the final table; the reason is not recorded in any ledger, see [LIMITATIONS](LIMITATIONS.md)).
* **Label:** ΔΔG = RT ln(K_D,mut / K_D,wt) in kcal/mol; positive = the mutation weakens binding.
* **Clusters:** 125 sequence clusters at 60 % identity (MMseqs2). Every confidence interval resamples whole clusters; sampling variants instead is far too narrow.
* **Classes** (SKEMPI `Hold_out_type`, used only to stratify reports): other 2,034, protease–inhibitor 926, antibody–antigen 551 (539 + 12 labelled both), TCR–pMHC 434.

## 2. The cards

A card is plain text, one per variant (`data/cards/*.json.gz`, keyed by `S_id`):

```text
INTERFACE CARD  CPX-CC3905  M|U
interface     : 1437 A^2 buried, 42 residues

QUERY SITE    : TYR U411 -> I
role          : CORE   [core|rim|support|interior|surface]
burial        : 56% exposed unbound -> 10% in complex
contribution  : 121 A^2 of 1437 A^2 interface (8.4%)
contacts      : 12 residues in contact (heavy atoms < 5 A) -- 6 across the interface, 6 same side
substitution  : Y->I  dVolume -27 A^3, dHydrophobicity +5.8, dCharge +0.0

CONTACTS (nearest first, * = across the interface)
  * PHE M489   hydrogen_bond  3.0 A   20 atom-contacts
  ...
```

| Arm | Content | Extra lines (mean, range) | Card tokens (mean, chars/4) |
|---|---|---|---|
| **O** | the card of the original run (generator lost, see below) | – | – |
| **B** | base card, rebuilt (above) | 0 | 234 |
| **L5** | B + the lines of observer 1's top-3 ranked items | 3.54 (2–5) | 356 |
| **L10** | B + all 8 items of observer 1 (called `D` in the first round) | 8.54 (7–10) | 492 |
| **L20** | L10 + observer 2's lines | 14.3 in total (12–17); observer 2 adds 5.81 (5–7) | 748 |

The "20" is a label from the planning stage. Observer 2 designed only 7 items, so the arm has 14.3 lines, not 20. Token counts are characters ÷ 4; on one real task file the estimate was within 2 % of the measured input (77.4 k estimated vs 75.8 k).

**Masking.** Group 1 of the complex becomes chain `M`, group 2 chain `U`; residues are renumbered consecutively from a random per-complex offset; the PDB id becomes an opaque `CPX-xxxxxx` code; the structure files keep ATOM records only (no waters, ligands, ions or header). One numbering is used for the structure file and for every residue named on a card (the original cards mixed two). Salt `blind1`.

**Card values** come from two functions of the project library, `ppi_iface.cards.build_interface_card` and `ppi_iface.structure.interface.extract_complex_features`; the text layout is `src/bcards/render.py` (written to copy the line format of the original card, because the original renderer was lost). The rebuilt base card therefore differs from the original in the numbering frame, the contact definition (all residues within 5 Å, not capped at 12), the SASA convention and the contact-type labels.

## 3. The observers

Both observers are Claude Code `Explore` agents. Each saw **only** anonymised structures (chain `M`/`U`, ATOM only, random-offset numbering, B-factors and occupancies kept) and cards. They saw no ΔΔG, no SKEMPI class, no real PDB id or protein name, and no result of any arm. Their exact workspaces are in `data/observers/ws1` and `ws2`.

| | Observer 1 | Observer 2 |
|---|---|---|
| Model | `claude-opus-5-5`, effort not specified | `claude-opus-5-5`, effort not specified |
| Input | 8 random anonymised complexes + the current card of each | the same 8 structures + the current base card + observer 1's lines and its notes (definitions, ranking, modules, rejected ideas) |
| Output | `data/observers/observer1_output.md` (sha256 `14c2fcd2784488619b63703436dc26acbc22d84625c0e744026a3d2101e35719`) | `data/observers/observer2_output.md` (sha256 `47e10ec25b318a7f06f4023b50b39183074001862316f356fc13555759b2ecd8`) |
| Module, run verbatim | `src/observers/observer1_extra_lines.py` (450 lines) | `src/observers/observer2_extra_lines.py` |
| Items | 8: deleted atoms and the void, specific bonds (marked LOST), mutant rotamer fit, charged groups, backbone and Pro/Gly, polarity, second shell, interface position and B-factor warning | 7: buried polar/non-polar side-chain area, desolvation and pairing of polar atoms, atom crowding and its rank, water-sized cavities, net charge of chains and interface patch, model completeness, disulfides |
| Run on all 3,945 | 15 s, 0 failures, 0 residue-name mismatches, +257 tokens per card | 173 s (4 processes), 0 failures, 0 mismatches, +256 tokens per card |
| Audit | 13 commands, all inside its workspace | 8 commands, all inside its workspace |

No sample failed in either module. (Rule fixed in advance for observer 2: a sample on which its module raised would keep its L10 card as its L20 card, and the number of such samples would be reported.) The sha256 of the observer files are in `data/observers/SHA256SUMS`.

## 4. The testers

* **Agent:** Claude Code `Explore` sub-agent, `claude-sonnet-5-5`, launched with default settings. The effort setting was never passed and is not recorded anywhere, so no statement about it can be made.
* **Task:** `scripts/tester/make_tasks.py` writes one task file per batch (about 99 cards, shuffled with a fixed seed per arm: B `B1`, B2 `B2seed`, D=L10 `D1`, L5 `L5seed`, L20 `L20seed`). The header gives the sign convention ("positive ddG = the mutation weakens binding"), a numeric hint ("most values fall between −1 and +3; a strong hotspot can exceed +4") and states that identifiers are opaque and every physical quantity is real. Arms with observer lines add one neutral sentence saying that the card ends with program-computed lines, some of them model-based estimates.
* **Prompt given to each tester agent:**

  ```text
  Read and follow: <run folder>/tasks/task__<NAME>.md

  RULES: no network; read no other file and do not search the filesystem; answer every sample; sample_ids exactly as given. Submit by running the python3 command named at the end of the task file header, with your TSV piped on stdin (a heredoc is fine). If the wrapper prints REJECTED, fix the problem and resubmit.

  Reply with just the batch name and the wrapper's ACCEPTED line.
  ```
* **Output:** one number to one decimal per card, submitted through `scripts/tester/submit.py`, which rejects missing, duplicate, unknown or non-numeric rows.
* **Concurrency:** at most 20 agents at a time. A batch is re-run only for a technical failure (rejected or never submitted), never because of its predictions.
* **Counts:** D (= L10) 40 batches, B (1,000-sample control) 10, B2 (the other 2,945) 30, L5 40, L20 40: **160 batches**. Batch composition is in `data/expected/batches.json`.
* **Two batches** needed manual handling because the agent declined to run the wrapper (it said it was read-only): `D_b36` and `B2_b17`. Their numbers were taken unchanged from the agent's own transcript and passed through the same validating wrapper (`scripts/tester/submit_from_transcript.py`). `L20_b04` wrote its predictions to two scratch files before submitting; it read no other file.
* **One run per card and arm.** In an earlier same-prompt repeat the per-card predictions correlated 0.91–0.93, so differences of about ±0.02 are within run noise.

### The original arm (O)

O is the 0.451 run that started the study: Opus-class agents with a long unrelated context, reading a card generated by code that was later lost (`render_tiers.py` was not in the archive). Its 3,945 predictions were **recovered from the agents' transcripts** and are the only trace of that arm. They reproduce the recorded scores exactly (Pearson 0.4507, Spearman 0.4547, MAE 1.022). A same-protocol control on 400 samples with a clean Sonnet 5.5 agent gave 0.439 against 0.428 for the original run, so the change of tester alone moves the score by about +0.01; which of the card changes matters was not tested.

## 5. Pre-registered rules and the order of events

Fixed before the first tester of each round started:

1. Cards and task headers are frozen before any tester runs; their sha256 are in `data/cards/SHA256SUMS_uncompressed`.
2. Scoring is done once, after every arm is complete.
3. **Primary contrast:** L10 − B (Pearson), all 3,945 variants. **Secondary:** L5 − B, L20 − B, L20 − L10, L10 − L5. All with intervals, no multiplicity correction. Splitting by SKEMPI class is exploratory.
4. Observer 2's module runs unchanged; the label-using checks (ridge regression on the card numbers, `scripts/analysis/`) are done after the L20 cards are frozen and change no arm.

The cards were frozen before the first tester of their arm started; the sha256 of the uncompressed card files are in `data/cards/SHA256SUMS_uncompressed`.

**Comparison with Flex ddG, FoldX and StaB-ddG** (`scripts/baselines/compare_baselines.py`), rules written before any card-versus-baseline number was looked at:

* Key = PDB-complex string + cleaned mutation code; single substitutions only.
* Every method is scored against **our** label. The baseline files use the opposite sign (their ddG = −RT ln(K_D,mut/K_D,wt)); their predictions are used as −`ddG_pred`.
* "Same points" (primary): the variants all three baseline files cover (900). Secondary: variants covered by Flex ddG and FoldX (2,751), FoldX alone (2,879), StaB-ddG alone (909), antibody–antigen within the Flex/FoldX set, and the mean within-complex Spearman for complexes with ≥ 10 variants.
* Metrics: Spearman (primary), Pearson. Cluster bootstrap, 2,000 resamples, seed 0, paired differences on the same resample. "Advantage" = the 95 % interval of the paired difference excludes 0.
* Post hoc, and marked as such in the outputs: the Pearson recomputation without the single variant on which Flex ddG predicts 139 kcal/mol, the label-agreement diagnostics, and the audits of why the common set is small.

## 6. Audits

* Round 1: 50 tester agents, 350 `Read` calls, all on their own task file; `Bash` only for the submission and for `grep` on their own task file; no agent wrote a formula script.
* Round 2: 110 tester agents, 748 `Read` calls, all on their own task file; 110 submissions and 80 reads of their own task via `Bash`; 9 further `Bash` calls counted or summed the agent's own predictions or wrote a scratch file; none computed predictions from card numbers with a script.
* The audit read each agent's transcript (`scripts/tester/audit_agent.py`); the transcripts are not part of this repository. The tester agents returned numbers only: reasoning traces were not collected, so there is no trajectory to inspect.
