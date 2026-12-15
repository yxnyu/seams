"""Agent-free check: do the observer's numbers carry signal beyond the base card?

Parses the numbers on the common record body and in the observer's lines, then fits ridge and gradient boosting with
leave-cluster-out cross-validation (a fold never splits a 60%-identity cluster).  Labels are used here, so this
measures information content only.  It is not part of the blind design and nothing in it feeds back into the cards.

By default the entry point reports the complete seams_ppi feature set.
Use --ablate for the exploratory cumulative first-block analysis.

Ridge strength is chosen once per feature set by grouped 5-fold CV on all samples (one scalar, same rule for every set);
the reported predictions are out-of-fold from a 5-fold grouped split.

usage: OMP_NUM_THREADS=2 python scripts/analysis/ridge_observer_lines.py        (needs scikit-learn, see requirements-extra.txt)
"""

from __future__ import annotations

import collections
import csv
import json
import re
import sys
import time
import warnings

import numpy as np

warnings.filterwarnings("ignore", category=RuntimeWarning)  # spurious floating-point flags from macOS Accelerate matmul
from scipy.stats import spearmanr  # noqa: E402
from sklearn.ensemble import HistGradientBoostingRegressor  # noqa: E402
from sklearn.linear_model import Ridge  # noqa: E402
from sklearn.model_selection import GridSearchCV, GroupKFold  # noqa: E402
from sklearn.pipeline import make_pipeline  # noqa: E402
from sklearn.preprocessing import StandardScaler  # noqa: E402

import gzip  # noqa: E402
from pathlib import Path  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from seams_data import DATA, load_rows  # noqa: E402

AA = list("ACDEFGHIKLMNPQRSTVWY")
ROLES = ["core", "rim", "support", "interior", "surface"]
ITEM_PREFIX = {"atoms deleted": 1, "wt bonds ACROSS": 2, "wt polar bonds": 2, "mutant ": 3, "best mutant rotamer": 3,
               "charged D/E/K/R": 4, "backbone:": 5, "heavy atoms": 6, "own-chain neighbours": 7, "distance from interface": 8}  # fmt: skip
ALPHAS = [1, 3, 10, 30, 100, 300, 1000, 3000]
T0 = time.time()


def log(*a) -> None:
    print(f"[{time.time() - T0:5.0f}s]", *a, flush=True)


def parse_base(card: str, bf: dict, types: list[str]) -> dict[str, float]:
    """Numbers on the base card (same information the tester reads)."""
    f: dict[str, float] = {}
    for r in ROLES:
        f["role_" + r] = float(bf["role"] == r)
    for k in ("rasa_unb", "rasa_cpx", "iarea", "n_ires", "n_across", "n_total"):
        f[k] = float(bf[k])
    f["n_same"] = float(bf["n_total"] - bf["n_across"])
    m = re.search(r"contribution\s*:\s*(\d+) A\^2 of (\d+) A\^2 interface \(([\d.]+)%\)", card)
    f["contrib_area"], f["contrib_share"] = float(m.group(1)), float(m.group(3))
    m = re.search(r"dVolume ([+-]?\d+) A\^3, dHydrophobicity ([+-]?[\d.]+), dCharge ([+-]?[\d.]+)", card)
    f["dvol"], f["dhyd"], f["dchg"] = (float(m.group(i)) for i in (1, 2, 3))
    for a in AA:
        f["wt_" + a] = float(bf["wt"] == a)
        f["mut_" + a] = float(bf["mut"] == a)
    cts = bf["contacts"]
    for t in types:
        f["ct_" + t] = float(sum(c[0] == t for c in cts))
    across = [c for c in cts if c[3]]
    same = [c for c in cts if not c[3]]
    f["near_across"] = min([c[1] for c in across], default=8.0)
    f["near_any"] = min([c[1] for c in cts], default=8.0)
    f["atoms_across"] = float(sum(c[2] for c in across))
    f["atoms_same"] = float(sum(c[2] for c in same))
    f["n_listed_across"] = float(len(across))
    return f


def _bonds(f: dict[str, float], p: str, body: str) -> None:
    """Counts from one bond line."""
    more = sum(int(x) for x in re.findall(r"\(\+(\d+) more\)", body))
    kinds = {"hb": "H-bond ", "sb": "salt bridge ", "cp": "cation-pi ", "rs": "ring stack "}
    for k, pat in kinds.items():
        f[p + "_" + k] = float(body.count(pat))
    f[p + "_n"] = 0.0 if body.strip() == "none" else float(sum(body.count(v) for v in kinds.values()) + more)
    f[p + "_lost"] = float(body.count("[LOST]"))
    f[p + "_sc"] = float(body.count("(sc)"))
    f[p + "_bb"] = float(body.count("(bb)"))


def parse_obs(lines: list[str], fails: collections.Counter) -> dict[str, float]:
    """Numbers in the observer's lines; a feature absent from a card is 0 (with a presence flag where it matters)."""
    f: dict[str, float] = collections.defaultdict(float)
    for l in lines:
        try:
            if l.startswith("atoms deleted by"):
                m = re.match(r"atoms deleted by \w{3}->\w{3}: ([A-Z0-9,]+); partner heavy atoms <4.5A of them: (\d+) \(of (\d+) touching wt residue\); (\d+) partner atoms lose ALL", l)
                f["i1_shorter"], f["i1_ndel"] = 1.0, len(m.group(1).split(","))
                f["i1_near"], f["i1_touch"], f["i1_orphan"] = int(m.group(2)), int(m.group(3)), int(m.group(4))
            elif l.startswith("wt bonds ACROSS interface"):
                _bonds(f, "i2a", l.split("atom): ", 1)[1])
            elif l.startswith("wt polar bonds to own chain"):
                _bonds(f, "i2b", l.split(": ", 1)[1])
            elif l.startswith("mutant "):
                m = re.match(r"mutant \w{3} modelled on fixed wt structure \((\d+) rotamers\): (\d+) clash-free \(max heavy-atom overlap <[\d.]+A\); best rotamer total overlap ([\d.]+)A", l)
                n, c = int(m.group(1)), int(m.group(2))
                f["i3_present"], f["i3_nrot"], f["i3_clash_free"], f["i3_clash_frac"], f["i3_overlap"] = 1.0, n, c, c / n, float(m.group(3))
            elif l.startswith("best mutant rotamer"):
                m = re.match(r"best mutant rotamer: side chain beyond CB touches (\d+) partner heavy atoms \(<4.5A\) vs (\d+) for wt side chain", l)
                f["i3_mut_touch"], f["i3_wt_touch"] = int(m.group(1)), int(m.group(2))
                f["i3_touch_gain"] = int(m.group(1)) - int(m.group(2))
            elif l.startswith("charged D/E/K/R"):
                m = re.match(r"charged D/E/K/R groups <10A of (.+?): partner net ([+-]\d+) \[(.*?)\]; own chain net ([+-]\d+) \((\d+) groups\)", l)
                d = re.findall(r"(\d+\.\d)A", m.group(3))
                f["i4_pnet"], f["i4_onet"], f["i4_ongrp"] = int(m.group(2)), int(m.group(4)), int(m.group(5))
                f["i4_near"], f["i4_pn_listed"] = (float(d[0]) if d else 10.0), len(d)
                f["i4_ref_wt"], f["i4_ref_mut"] = float("wt charged" in m.group(1)), float("mutant charged" in m.group(1))
            elif l.startswith("backbone:"):
                m = re.match(r"backbone: phi (-?\d+|n/a) psi (-?\d+|n/a) \((.*?)\)(.*)", l)
                f["i5_phi"] = 0 if m.group(1) == "n/a" else int(m.group(1))   # chain ends: phi or psi undefined -> 0 plus a flag
                f["i5_psi"] = 0 if m.group(2) == "n/a" else int(m.group(2))
                f["i5_undefined"] = float("n/a" in l[:40])
                for k in ("alpha", "beta", "left-handed", "other"):
                    f["i5_" + k.replace("-", "_")] = float(k in m.group(3))
                for k in ("helix", "strand", "loop"):
                    f["i5_" + k] = float(k in m.group(4))
                f["i5_wtpro"] = float("wt Pro" in l)
                mm = re.search(r"Pro ring CD position: (\d+)", l)
                if mm:
                    f["i5_pro_checked"], f["i5_pro_ring"] = 1.0, int(mm.group(1))
                    f["i5_pro_phi_ok"] = float("phi -100..-40: ok" in l)
                    f["i5_pro_nh_lost"] = float("NH H-bond lost" in l and "lost: none" not in l)
                mm = re.search(r"flanking Pro already at i-1/i\+1: (\d+)", l)
                if mm:
                    f["i5_flank_pro"] = int(mm.group(1))
            elif l.startswith("heavy atoms <4.5A of wt side chain"):
                m = re.match(r"heavy atoms <4.5A of wt side chain: partner (\d+) C/S \+ (\d+) N/O; own chain (\d+) C/S \+ (\d+) N/O \(polar (\d+)%\)", l)
                for k, v in zip(("i6_p_cs", "i6_p_no", "i6_o_cs", "i6_o_no", "i6_polar"), m.groups()):
                    f[k] = int(v)
            elif l.startswith("own-chain neighbours"):
                ents = re.findall(r"[A-Z]{3} [MU]\d+ \((\d+)\)", l.split("): ", 1)[1])
                f["i7_n"], f["i7_sum"] = len(ents), sum(map(int, ents))
            elif l.startswith("distance from interface centre"):
                m = re.match(r"distance from interface centre: ([\d.]+) of interface radius \(.*?radius (\d+)A\)", l)
                f["i8_dist"], f["i8_radius"] = float(m.group(1)), int(m.group(2))
                mm = re.search(r"B-factor ([\d.]+) vs interface median ([\d.]+) \(x([\d.]+)\)", l)
                if mm:
                    f["i8_b"], f["i8_bratio"] = float(mm.group(1)), float(mm.group(3))
                f["i8_warn"], f["i8_grouped_b"] = float("WARNING" in l), float("refined per residue group" in l)
            else:
                fails["unrecognised: " + l[:30]] += 1
        except (AttributeError, ValueError, IndexError):
            fails["parse failed: " + l[:30]] += 1
    return f


def item_of_line(l: str) -> int:
    """Which of the observer's 8 ranked items a line belongs to."""
    return next((v for k, v in ITEM_PREFIX.items() if l.startswith(k)), 0)


def item_of_key(k: str) -> int:
    """Item number encoded in an observer feature name (i3_... -> 3); 0 for base features."""
    m = re.match(r"i(\d)", k)
    return int(m.group(1)) if m else 0


def oof(X: np.ndarray, y: np.ndarray, g: np.ndarray, model: str) -> np.ndarray:
    """Out-of-fold predictions from a 5-fold split that never splits a cluster."""
    pred = np.zeros(len(y))
    alpha = None
    if model == "ridge":
        gs = GridSearchCV(make_pipeline(StandardScaler(), Ridge()), {"ridge__alpha": ALPHAS}, cv=GroupKFold(n_splits=5))
        gs.fit(X, y, groups=g)
        alpha = gs.best_params_["ridge__alpha"]
    for tr, te in GroupKFold(n_splits=5).split(X, y, g):
        if model == "ridge":
            m = make_pipeline(StandardScaler(), Ridge(alpha=alpha))
        else:
            m = HistGradientBoostingRegressor(max_depth=3, learning_rate=0.05, max_iter=100, l2_regularization=1.0, min_samples_leaf=30, random_state=0)
        m.fit(X[tr], y[tr])
        pred[te] = m.predict(X[te])
    assert np.isfinite(pred).all(), "non-finite predictions"
    return pred


def pear(a: np.ndarray, b: np.ndarray) -> float:
    return float(np.corrcoef(a, b)[0, 1])


def boot(ix: np.ndarray, g: np.ndarray, fns: dict, nb: int = 1000, seed: int = 0) -> dict:
    """Cluster bootstrap over the rows `ix`; returns 95% intervals for every function in `fns`."""
    cl = g[ix]
    uc = sorted(set(cl))
    idxs = [ix[np.where(cl == c)[0]] for c in uc]
    rng = np.random.default_rng(seed)
    res = collections.defaultdict(list)
    for _ in range(nb):
        sel = np.concatenate([idxs[i] for i in rng.integers(0, len(uc), len(uc))])
        for k, fn in fns.items():
            res[k].append(fn(sel))
    return {k: (float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))) for k, v in res.items()}


def report(model: str, names: list[str], P: dict, y: np.ndarray, g: np.ndarray, ix_sets: dict) -> None:
    """Print Pearson / Spearman / MAE per feature set and paired differences with cluster-bootstrap intervals."""
    for label, ix in ix_sets.items():
        print(f"\n===== {model} | {label}: n={len(ix)}, clusters={len(set(g[ix]))}")
        for nm in names:
            p = P[(model, nm)][ix]
            print(f"   {nm:12s} Pearson {pear(p, y[ix]):.3f}  Spearman {spearmanr(p, y[ix])[0]:.3f}  MAE {np.abs(p - y[ix]).mean():.2f}")
        a, b, c = (P[(model, nm)] for nm in ("base", "+items 1-3", "+items 1-8"))
        pairs = {"(+items 1-3) - base": (b, a), "(+items 1-8) - base": (c, a), "(+items 1-8) - (+items 1-3)": (c, b)}
        fns = {k: (lambda s, u=u, v=v: pear(u[s], y[s]) - pear(v[s], y[s])) for k, (u, v) in pairs.items()}
        ci = boot(ix, g, fns)
        for k, (u, v) in pairs.items():
            d = pear(u[ix], y[ix]) - pear(v[ix], y[ix])
            print(f"   dPearson {k:30s} {d:+.3f} [{ci[k][0]:+.3f}, {ci[k][1]:+.3f}]")
    sys.stdout.flush()


def main() -> None:
    rows = load_rows()
    S = [r["S_id"] for r in rows]
    y = np.array([float(r["ddg_label"]) for r in rows])
    g = np.array([r["cluster_id_60pct"] for r in rows])
    cards = json.load(gzip.open(DATA / "cards" / "cards_base.json.gz", "rt"))
    bfs = json.load(gzip.open(DATA / "derived" / "base_fields.json.gz", "rt"))
    extras = json.load(gzip.open(DATA / "derived" / "extras_obs1.json.gz", "rt"))
    b1000 = set(json.load(open(DATA / "ids_B1000.json")))
    types = sorted({c[0] for bf in bfs.values() for c in bf["contacts"]})
    log("samples", len(S), "clusters", len(set(g)), "contact types", types)
    fails: collections.Counter = collections.Counter()
    base = [parse_base(cards[s], bfs[s], types) for s in S]
    obs = [parse_obs(extras[s], fails) for s in S]
    log("parse problems in observer lines:", dict(fails) if fails else "none")
    bkeys = sorted(base[0])
    okeys = sorted({k for o in obs for k in o})
    log("features: base", len(bkeys), " observer", len(okeys), " by item:", {i: sum(item_of_key(k) == i for k in okeys) for i in range(1, 9)})
    Xb = np.array([[b[k] for k in bkeys] for b in base])
    Xo = np.array([[o.get(k, 0.0) for k in okeys] for o in obs])
    item = np.array([item_of_key(k) for k in okeys])
    lines_by_item = np.array([[sum(item_of_line(l) == i for l in extras[s]) for i in range(1, 9)] for s in S])
    for k in (3, 4, 8):
        n = lines_by_item[:, :k].sum(1)
        log(f"items 1-{k}: lines per card mean {n.mean():.2f}, min {n.min()}, max {n.max()}")

    sets = {"base": Xb}
    for k in range(1, 9):
        sets[f"+items 1-{k}"] = np.hstack([Xb, Xo[:, item <= k]])
    ix_sets = {"ALL 3,945 samples": np.arange(len(S)), "the 1,000 control samples": np.array([i for i, s in enumerate(S) if s in b1000])}
    P: dict = {}
    for nm in sets:
        P[("ridge", nm)] = oof(sets[nm], y, g, "ridge")
        log("fitted ridge", nm)
    print("\n--- ridge dose-response curve (all samples), Pearson by cumulative items:")
    for nm in sets:
        print(f"   {nm:12s} {pear(P[('ridge', nm)], y):.3f}")
    report("ridge", list(sets), P, y, g, ix_sets)
    for nm in ("base", "+items 1-3", "+items 1-8"):
        P[("hgb", nm)] = oof(sets[nm], y, g, "hgb")
        log("fitted hgb", nm)
    report("hgb", ["base", "+items 1-3", "+items 1-8"], P, y, g, ix_sets)
    log("done")


if __name__ == "__main__":
    if "--ablate" in sys.argv:
        sys.exit(main())
    from ridge_lines_curve import main as score_full_record
    sys.exit(score_full_record())
