#!/usr/bin/env python3
"""Read-only views of fixed SEAMS v1 texts and published contact counts. Python 3.9+."""
import argparse
import csv
import hashlib
import io
import json
import re
import sys
import zipfile
from collections import Counter
from pathlib import Path

ASSET = Path(__file__).resolve().parents[1] / "assets" / "archive_records.json"
DIGEST = "57e5ce97e83561d4c65f9968d3a9caef6d48b3d366dd2b27455c85726ba9284e"
ROOT = "SEAMS_772006v1_Data/"
EXAMPLES = "R1/examples/SbCAD4_inputs.jsonl"
PAIRS = "R1/nucleic/atom_pairs.tsv"
COUNTS = "R1/nucleic/nucleotide_contacts.tsv"
SESSIONS = "R5/source_data/Figure5D_nucleic_acid_pose_sessions.csv"
SOURCES = {
    EXAMPLES: "82c005e4c3b87b354251022e6a00c6ad0bd89dc68e818aec36d4799017cea7c0",
    PAIRS: "cc4604420c045d6db0006d591aa99524bbb429e41794e3c70a25945fe3039eca",
    COUNTS: "9d813be50838297fc21bd884266af1b248f0df59e745e76c6ff840886db1d773",
    SESSIONS: "7cf7082eab2ef1554f043566d36c4bb64fa32250634079689ee545eea14c7c8e",
    "R5/poses/1YTB/selections.json": "9ce88aa64087228c78d344966dcfe1dc9e538252ccaa4388c6aa964dc55ddf6b",
    "R5/poses/8D28/selections.json": "0226c5954b2731141ddfd2f6f1ce1c800a90bab88dcd4230b16a99745deb9b83",
}
SYSTEMS = {"1DNH": ("DNA", "DNA–Hoechst 33258"), "1YTB": ("DNA", "TATA-binding protein–DNA"),
           "8D28": ("RNA", "RNA–theophylline")}
DIVIDER = "\n\n---\n\n## Prediction Task"


def require(ok, info):
    if not ok:
        raise ValueError(info)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def read_fixed(z, name):
    matches = [i for i in z.infolist() if i.filename == ROOT + name]
    require(len(matches) == 1 and matches[0].file_size < 10_000_000, f"归档成员缺少、重复或大小异常 {name}")
    raw = z.read(matches[0])
    require(sha(raw) == SOURCES[name], f"v1 归档校验失败 {name}")
    return raw.decode("utf-8-sig")


def rows(z, name):
    return (json.loads(s) for s in read_fixed(z, name).splitlines() if s.strip())


def table(z, name):
    return csv.DictReader(io.StringIO(read_fixed(z, name)), delimiter="\t" if name.endswith(".tsv") else ",")


def body(text):
    require(text.startswith("# ACTIVE SITE MUTATION CARD (v2)\n") and text.count(DIVIDER) == 1,
            "原始酶文本无法唯一分隔")
    return text.partition(DIVIDER)[0]


def examples(z):
    return {r["record_id"]: body(r["input_text"]) for r in rows(z, EXAMPLES)}


def nucleic(z):
    summary = {key: {} for key in SYSTEMS}
    pairs = Counter((r["pdb"], r["nucleotide_group"]) for r in table(z, PAIRS))
    totals = Counter()
    n = Counter()
    for r in table(z, COUNTS):
        totals[r["pdb"]] += int(r["pairs_within_4.5A"])
        n[r["pdb"]] += 1
    require(sum(pairs.values()) == 481 and sum(n.values()) == 19, "图 1B 表长有误")
    for key in ("1DNH", "8D28"):
        counts = {k: pairs[key, k] for k in ("base", "sugar", "phosphate")}
        require(sum(counts.values()) == totals[key], "图 1B 两张表的计数不一致")
        summary[key]["1B"] = dict(**counts, total=totals[key], nucleotides=n[key])
    for key in ("1YTB", "8D28"):
        checks = json.loads(read_fixed(z, f"R5/poses/{key}/selections.json"))
        sessions = [r for r in table(z, SESSIONS) if r["pdb"] == key]
        require(len(sessions) == 2, "图 5D 记录数不一致")
        result = {}
        for r in sessions:
            arm = r["input"]
            ref = checks[{"SEAMS": "card", "Control": "no_card"}[arm]]
            hits, total = int(r["contacts_recovered"]), int(r["native_contacts"])
            require((hits, total) == (ref["native_pairs_retained"], ref["native_pairs"]),
                    "图 5D 两份记录不一致")
            result[arm] = dict(recovered=hits, total=total, seconds=r["wall_time_s"])
        summary[key]["5D"] = result
    return summary


def compact(key, result):
    polymer, label = SYSTEMS[key]
    text = [f"SEAMS-{polymer}  /  {key}  /  {label}", "Derived summary  ·  v1 archive"]
    if "1B" in result:
        r = result["1B"]
        text.extend([f"Fig. 1B   {r['total']} atom pairs  |  {r['nucleotides']} nucleotides",
                     f"          base {r['base']}  |  sugar {r['sugar']}  |  phosphate {r['phosphate']}"])
    if "5D" in result:
        text.append("Fig. 5D   contacts recovered  |  time  |  one session per arm")
        for arm in ("SEAMS", "Control"):
            r = result["5D"][arm]
            text.append(f"          {arm:<7}  {r['recovered']}/{r['total']}  |  {r['seconds']} s")
    return "\n".join(text)


def process(args, z):
    raw = ASSET.read_bytes()
    require(sha(raw) == DIGEST, "技能内的归档摘要校验失败")
    payload = json.loads(raw)
    sample, data = payload["enzyme"], payload["nucleic"]
    require(len(sample) == 3, "SbCAD4 示例数量有误")
    key = args.item.strip().upper()
    if key.startswith(("SEAMS-", "SEAMS_")):
        key = key[6:]
    if key == "VERIFY":
        require(z is not None, "核对原归档时需要 --archive")
        require(examples(z) == sample and nucleic(z) == data, "归档与随包记录不一致")
        return "v1 verified  |  SbCAD4 examples 3  |  DNA 1DNH, 1YTB  |  RNA 8D28\n"
    if key in ("DNA", "RNA", *SYSTEMS):
        if z is not None:
            require(nucleic(z) == data, "核酸汇总与归档不一致")
        codes = [k for k, (polymer, _) in SYSTEMS.items() if key in (polymer, k)]
        return "\n\n".join(compact(k, data[k]) for k in codes) + "\n"
    if key == "ENZYME":
        key = "ENZYME-1"
    if re.fullmatch(r"ENZYME-[123]", key):
        code = tuple(sample)[int(key[-1]) - 1]
    elif re.fullmatch(r"CENZ-[A-F0-9]{20}", key):
        code = "CENZ-" + key[5:].lower()
    else:
        raise ValueError("请输入 SEAMS-Enzyme、CENZ 编号、SEAMS-DNA、SEAMS-RNA 或已收录的核酸编号")
    require(code in sample, "酶仅保留图 1C 的三个 SbCAD4 示例。请选 enzyme-1、enzyme-2 或 enzyme-3。")
    if z is not None:
        require(examples(z) == sample, "SbCAD4 归档示例与随包记录不一致")
    return sample[code]


def main():
    p = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    p.add_argument("item", help="seams_enzyme, seams_enzyme-1 to seams_enzyme-3, SbCAD4 CENZ ID, seams_dna, seams_rna, 1DNH, 1YTB, 8D28 or verify")
    p.add_argument("--archive", type=Path, help="Original SEAMS_772006v1_Data.zip")
    p.add_argument("--out", type=Path, help="Write a new UTF-8 text file")
    args = p.parse_args()
    try:
        if args.archive is None:
            text = process(args, None)
        else:
            with zipfile.ZipFile(args.archive) as z:
                text = process(args, z)
        raw = text.encode("utf-8")
        if not args.out:
            sys.stdout.buffer.write(raw)
        else:
            with args.out.open("xb") as f:
                f.write(raw)
            print(json.dumps(dict(bytes=len(raw), sha256=sha(raw))))
    except (ValueError, OSError, KeyError, csv.Error, zipfile.BadZipFile, EOFError) as exc:
        p.exit(2, f"未能读取或导出记录。{exc}\n")


if __name__ == "__main__":
    main()
