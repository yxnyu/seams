<!-- The local workspace path in this prompt was replaced by <WORKSPACE> for publication; nothing else was changed. -->
You are advising on the design of a text "interface card" that a language model reads in order to predict how a single amino-acid substitution changes protein-protein binding free energy (ddG_bind, kcal/mol; positive = the substitution weakens binding, negative = it strengthens binding). A program computes the card from the crystal structure of the complex and the substitution. The language model sees only the card (plus a short task description); it never sees the structure. It is a capable general-purpose language model: good at weighing a handful of clearly named quantities, weak at deriving geometry from raw numbers, so named, pre-computed quantities work better than raw coordinates.

Your job: look at real examples, decide what additional information, computed from the coordinates and the substitution, should be added to the card so that the model can predict ddG better, and write the program that computes it.

WHAT YOU MAY LOOK AT
Only the folder <WORKSPACE>/ . Do not list, read or search anything outside it (no parent directories, no home folder, no file-system searches, no network). It contains:
- examples/e01 ... e08. Each has complex.pdb (the crystal structure of one complex, anonymised: two binding partners, chains M and U; protein atoms only, with waters, ligands and ions removed; residue numbers are arbitrary; occupancies and B-factors are as in the source file) and card.txt (the current card for one substitution in that structure).
- py : a wrapper that runs Python 3 with numpy and scipy, for example
    <WORKSPACE>/py - <<'EOF'
    ...python code...
    EOF
You cannot write files; do all work with Bash heredocs and read-only commands.

WHAT YOU DO NOT HAVE, AND MUST NOT TRY TO GET OR INFER
No measured values of any kind, no names or database identifiers of the proteins, no family or class labels. Do not try to work out which protein or complex a structure is, and do not use remembered measurements for any specific protein. Design from physics, chemistry and what the coordinates themselves show.

DELIVERABLE (your final message; keep the prose short)
1. A ranked list (at most 8) of additions to the card. For each: a one-line name; the exact definition (what is counted or measured, cut-offs, which atoms and which side of the interface); why it should matter for ddG; the exact text line(s) it adds, with example output from your tests.
2. One self-contained Python module (numpy and scipy only) defining
     extra_lines(pdb_path: str, chain: str, resnum: int, wt3: str, mut1: str) -> list[str]
   It returns the extra card lines (at most 12 lines, about 350 tokens in total at most, under 2 seconds per call), computed ONLY from the coordinates in pdb_path, the site (chain letter and residue number exactly as in that file) and the substitution (3-letter wild type, 1-letter mutant). Every line must be self-explanatory (name the quantity, its unit and any cut-off), because the model receives no legend. Run it on all eight examples (the site and substitution are in each card.txt) and make sure it works and its output is sensible.
3. A short list of ideas you rejected, with a one-line reason each.

Do not print whole PDB files. Do not reproduce card.txt back to me.
