#!/usr/bin/env python3
"""Reassemble one archived SEAMS-PPI v1 text and verify its exact bytes."""
import argparse
import csv
import gzip
import hashlib
import io
import json
import sys
from pathlib import Path

ASSETS = Path(__file__).resolve().parents[1] / "assets"
DEFAULT_PROJECT = Path.home() / "Downloads" / "seams-skempi"
DEMO = "S00004"
FILES = {
    "cards/cards_base.json.gz": "192fa251a7672d7c70d6b103221d03fb2515db3d727aac1b4659828e27d82b85",
    "derived/extras_obs1.json.gz": "097ce47f024f99865260c7b734050b56b0e68e2175f5e01e7cedbc7e5a6f7d1d",
    "derived/extras_obs2.json.gz": "fb3d860f931d1b41f80769a6eedc40b933ce0c5e9dc26e07339a0fcc5954c67b",
}
CASE_SHA = "a8f1ef1794071c305324394e8dc433cde938f9ed2d15dc48f9c3e7e37d6a7679"
INDEX_SHA = "fa3c108a2238463500e98db46368caa5dc4b705d78ef88746b7b918fd8e5168d"
EXAMPLE_SHA = "ccb3051544da09dc86abbcacb2dc3009b7d2ec97c6cb00f4d398173d24aee7a7"


def check(data, expected, name):
    if hashlib.sha256(data).hexdigest() != expected:
        raise ValueError(f"{name} 的 SHA-256 与 v1 归档不一致")
    return data


def asset(name, expected):
    return check((ASSETS / name).read_bytes(), expected, name)


def read_index():
    raw = asset("SEAMS_antibody_cases.csv", CASE_SHA)
    cases = csv.DictReader(io.StringIO(raw.decode("utf-8-sig")))
    alias = {r["panel_E_variant_id"]: r["S_id"] for r in cases}
    hashes = json.loads(asset("seams_ppi_checksums.json", INDEX_SHA))
    if len(alias) != 551 or set(alias.values()) != set(hashes):
        raise ValueError("编号和 SEAMS-PPI 校验清单不一致")
    return alias, hashes


def read_parts(root):
    # Accept only the three frozen text archives. The final seams_ppi file is never read.
    for name, digest in FILES.items():
        with gzip.open(root / "data" / name, "rb") as f:
            data = f.read(5_000_001)
        yield json.loads(check(data, digest, name))


def render(body, first, second, sid, expected):
    # body already ends with LF. Keep the blank separator and one final LF.
    raw = (body + "\n" + "\n".join(first + second) + "\n").encode("utf-8")
    return check(raw, expected, sid)


def run(args):
    alias, hashes = read_index()
    key = (args.case or DEMO).upper().strip()
    sid = alias.get(key, key)
    if sid not in hashes:
        raise ValueError("编号不属于这 551 条抗体记录。请使用原表的 S_id 或 E 编号。")
    root = args.project or DEFAULT_PROJECT
    use_demo = args.demo or (not args.project and not root.exists() and sid == DEMO
                             and not args.verify_all)
    if use_demo:
        if sid != DEMO:
            raise ValueError("离线示例只包含 S00004，其他编号需要 --project 指向原项目")
        example = json.loads(asset("seams_ppi_example.json", EXAMPLE_SHA))
        raw = render(example["body"], example["first"], example["second"], sid, hashes[sid])
        source = "bundled-example"
    else:
        body, first, second = read_parts(root)
        if args.verify_all:
            for code, digest in hashes.items():
                render(body[code], first[code], second[code], code, digest)
            print(json.dumps(dict(format="SEAMS-PPI", verified=len(hashes), exported=0)))
            return
        raw = render(body[sid], first[sid], second[sid], sid, hashes[sid])
        source = "project"
    if not args.out:
        sys.stdout.buffer.write(raw)
        return
    with args.out.open("xb") as f:
        f.write(raw)
    check(args.out.read_bytes(), hashes[sid], args.out.name)
    print(json.dumps(dict(format="SEAMS-PPI", case=sid, source=source, bytes=len(raw),
                          sha256=hashes[sid], verified=True), ensure_ascii=False))


def main():
    p = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    p.add_argument("case", nargs="?", help="Single S or E identifier, default S00004")
    src = p.add_mutually_exclusive_group()
    src.add_argument("--project", type=Path, help="Local v1 seams-skempi directory")
    src.add_argument("--demo", action="store_true", help="Use the included S00004 text fragments")
    p.add_argument("--out", type=Path, help="Write exact UTF-8 bytes to a new file")
    p.add_argument("--verify-all", action="store_true", help="Check 551 digests without exporting")
    args = p.parse_args()
    if args.verify_all and (args.demo or args.case is not None or args.out):
        p.error("--verify-all 仅核验所有编号，不能与单条导出或示例模式混用")
    try:
        run(args)
    except (OSError, ValueError, KeyError, EOFError) as exc:
        p.exit(2, f"SEAMS-PPI 文本未通过核验或未能输出。{exc}\n")


if __name__ == "__main__":
    main()
