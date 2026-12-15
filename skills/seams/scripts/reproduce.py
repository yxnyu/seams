#!/usr/bin/env python3
"""Offline audit of the frozen SEAMS v1 Figure 2B antibody result. Python 3.9+."""
import argparse
import csv
import gzip
import hashlib
import io
import json
import re
import sys
import zipfile
from collections import Counter
from decimal import Decimal as D, DecimalException, ROUND_HALF_UP, localcontext
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
CASE = "SEAMS_antibody_cases.csv"
COLS = ("S_id", "panel_E_variant_id", "experimental_ddg_kcal_mol",
        "seams_ppi_ddg_kcal_mol", "seams_ppi_abs_error_kcal_mol", "group")
# The original snapshot identifies the rows. The CSV header has since changed.
SOURCE_COMMIT = "6210b6af50ae4ca34805e2e4def8aeefda12abef"
V1_PPI_SERIES = 20
V1_STEM = f"L{V1_PPI_SERIES}"
CASE_HASH = "a8f1ef1794071c305324394e8dc433cde938f9ed2d15dc48f9c3e7e37d6a7679"
MEMBER = "R2/assays/benchmark_members_and_targets_3945.csv"
TARGET_HASH = "232c719d0542f54cae80ba8d2f1d6f2a3136292b48068a4d655598f732a09834"
CARD_HASH = "1c9d0dc27b1755167d7d4ada47a2b492f0e2ef520bcbdb453d36118e780826b9"
N, RHO = 551, D("0.555")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def records(raw, delimiter, name):
    rows = csv.DictReader(io.StringIO(raw.decode("utf-8-sig"), newline=""),
                          delimiter=delimiter, strict=True)
    fields = rows.fieldnames
    require(fields and len(set(fields)) == len(fields), f"{name} 表头缺失或重复")
    if name == CASE:
        old = V1_STEM.lower()
        aliases = {f"seams_{old}_ddg_kcal_mol": COLS[3], f"{old}_abs_error_kcal_mol": COLS[4]}
        rows.fieldnames = fields = [aliases.get(field, field) for field in fields]
        require(len(fields) == len(COLS) and set(fields) == set(COLS), "案例 CSV 需保留六列")
    for row in rows:
        require(None not in row and None not in row.values(), f"{name} 第 {rows.line_num} 行列数异常")
        yield row


def number(text):
    value = D(text)
    require(value.is_finite(), "发现非有限数值")
    return value


def read_cases(raw):
    result, panel = {}, set()
    for row in records(raw, ",", CASE):
        sid, eid, y, p, err, group = (row[c] for c in COLS)
        require(re.fullmatch(r"S[0-9]{5}", sid) and re.fullmatch(r"E[0-9]{4}", eid),
                "案例编号格式错误")
        require(sid not in result and eid not in panel, "S_id 或 panel_E_variant_id 重复")
        require(group == "AB/AG", "发现非抗体组记录")
        y, p = number(y), number(p)
        require(number(err) == abs(y-p), f"{sid} 的绝对误差与原值不符")
        panel.add(eid)
        result[sid] = eid, y, p
    require(len(result) == N, f"期望 {N} 条记录，实际 {len(result)} 条")
    return result


def compare(actual, reference, source):
    require(actual.keys() == reference.keys(), f"{source} 与参考表的案例编号集合不同")
    n = sum(actual[k] != reference[k] for k in actual)
    require(not n, f"{source} 有 {n} 行与参考表的编号或数值不符")


def encode(rows):
    buf = io.StringIO(newline="")
    writer = csv.writer(buf, lineterminator="\r\n")
    writer.writerow(COLS)
    for s, (eid, y, p) in sorted(rows.items()):
        writer.writerow([s, eid, y, p, abs(y-p), "AB/AG"])
    return buf.getvalue().encode("utf-8-sig")


def indexed(raw, delimiter, key, name):
    idx = {}
    for row in records(raw, delimiter, name):
        sid = row[key]
        require(sid and sid not in idx, f"{name} 编号重复或缺失")
        idx[sid] = row
    require(len(idx) == 3945, f"{name} 归档应有 3945 个唯一编号")
    return idx


def read_targets(path):
    if path.is_dir():
        return (path / MEMBER).read_bytes()
    with zipfile.ZipFile(path) as z:
        items = [p for p in z.infolist() if p.filename in
                 (MEMBER, "SEAMS_772006v1_Data/" + MEMBER)]
        require(len(items) == 1 and items[0].file_size < 3_000_000,
                "数据包中未找到唯一的 v1 分组与实验值表")
        return z.read(items[0])


def archive_path(path):
    legacy = path.with_name(path.name.replace("seams_ppi", V1_STEM))
    return legacy if not path.exists() and legacy.is_file() else path


def rebuild(project, archive, reference, digests):
    # Only the historical numeric tables enter the calculation.
    pred_bytes = archive_path(project / "data/predictions/seams_ppi.tsv").read_bytes()
    digests["seams_ppi.tsv"] = sha(pred_bytes)
    pred = indexed(pred_bytes, "\t", "S_id", "seams_ppi.tsv")
    cards = archive_path(project / "data/cards/cards_seams_ppi.json.gz")
    if cards.is_file():
        with gzip.open(cards, "rb") as f:
            digest = sha(f.read(32 * 1024 * 1024 + 1))
        require(digest == CARD_HASH, "SEAMS-PPI 卡片解压后的摘要与 v1 冻结值不同")
        digests["cards_seams_ppi.json"] = digest
    if archive is not None:
        raw = read_targets(archive)
        digests[MEMBER] = sha(raw)
        require(sha(raw) == TARGET_HASH, "分组与实验值表的摘要与 v1 归档不同")
        src = indexed(raw, ",", "legacy_opaque_id", MEMBER)
    else:
        raw = (project / "external/labels.tsv").read_bytes()
        digests["labels.tsv"] = sha(raw)
        src = indexed(raw, "\t", "S_id", "labels.tsv")
    require(pred.keys() == src.keys(), "预测与实验归档的编号集合不同")
    result = {}
    for sid, row in src.items():
        sample = pred[sid]["sample_id"]
        if archive is not None:
            require(sha(sample.encode()) == row["native_sample_id_sha256"], "归档样本映射不一致")
            if row["historical_AB_AG_pool"] != "1":
                continue
            eid, y = row["panel_E_variant_id"], row["observed_ddg_kcal_mol"]
        else:
            require(sample == row["sample_id"], "本地实验表与预测表的样本映射不一致")
            if sid not in reference:
                continue
            eid, y = reference[sid][0], row["ddg_label"]
        result[sid] = eid, number(y), number(pred[sid]["pred_ddg"])
    require(len(result) == N, "重建的抗体组数量有误")
    return result


def midranks(values):
    # Assign a tie of width k the mean of the next k one-based ranks.
    counts = Counter(values)
    ranks, start = {}, 1
    for v in sorted(counts):
        k = counts[v]
        ranks[v] = D(2*start + k - 1) / 2
        start += k
    return [ranks[v] for v in values]


def corr(x, y):
    a, b = sum(x)/len(x), sum(y)/len(y)
    xx, yy = [v-a for v in x], [v-b for v in y]
    den = (sum(d*d for d in xx) * sum(d*d for d in yy)).sqrt()
    require(den > 0, "常数列无法计算相关性")
    return sum(i*j for i, j in zip(xx, yy)) / den


def metrics(rows):
    _, y, p = zip(*rows.values())
    err = [abs(i-j) for i, j in zip(y, p)]
    rho = corr(midranks(y), midranks(p))
    shown = rho.quantize(D("0.001"), rounding=ROUND_HALF_UP)
    require(len(rows) == N and shown == RHO, "样本量或 Spearman ρ 与图 2B 不一致")
    return dict(n=len(rows), spearman=float(rho), displayed=str(shown),
                distinct_y=len(set(y)), distinct_p=len(set(p)), pearson=float(corr(y, p)),
                mae=float(sum(err)/len(y)), rmse=float((sum(e*e for e in err)/len(y)).sqrt()))


def run(args):
    frozen = (BASE / "assets" / CASE).read_bytes()
    require(sha(frozen) == CASE_HASH, "技能内的基准文件已变动，请核对原版")
    reference = read_cases(frozen)
    raw = args.cases.read_bytes() if args.cases else frozen
    rows = read_cases(raw)
    compare(rows, reference, "输入案例")
    digests = {"input_csv": sha(raw), "reference_csv": CASE_HASH}
    mode = "外部案例表" if args.cases else "技能内的匿名案例表"
    rebuilt = None
    if args.project:
        independent = args.archive is not None
        rows = rebuild(args.project, args.archive, reference, digests)
        compare(rows, reference, "重建表")
        rebuilt = encode(rows)
        digests["rebuilt_csv"] = sha(rebuilt)
        mode = ("数据包独立确定分组和实验值，原项目提供已保存的 SEAMS-PPI 预测"
                if independent else "原项目提供实验值和预测，按基准表的 551 个编号选取样本")
    return dict(verified=True, mode=mode, commit=SOURCE_COMMIT, record_type="SEAMS-PPI", model_rerun=False,
                external_cases=bool(args.cases), reported_rho=str(RHO),
                metrics=metrics(rows), sha256=digests), rebuilt


def report(result):
    m, digests = result["metrics"], result["sha256"]
    source = "指定的外部 CSV" if result["external_cases"] else "技能附带的 CSV"
    equality = ("与基准逐字节相同" if digests["input_csv"] == CASE_HASH
                else "与基准的每行数值一致，文件字节有差异")
    checks = [f"{source} {equality}。两个编号字段各有 {m['n']} 个唯一值，所有绝对误差均已重算核对。"]
    if "rebuilt_csv" in digests:
        equality = ("与 GitHub 基准逐字节相同" if digests["rebuilt_csv"] == CASE_HASH
                    else "与 GitHub 基准的编号及数值相同，但文件字节不同")
        checks.append(f"已核对 3,945 条记录的编号和样本映射。重建的抗体组 CSV {equality}。")
        checks.append("SEAMS-PPI 卡片解压后的 SHA-256 与冻结记录一致。" if "cards_seams_ppi.json" in digests
                      else "未找到冻结的 SEAMS-PPI 卡片，未核对其摘要。")
    checks.append("本次使用已保存的预测值，未重新调用模型。结果仅覆盖图 2B 抗体组。")
    link = f"https://github.com/yxnyu/seams/blob/{SOURCE_COMMIT}/cases/{CASE}"
    lines = [
        "# SEAMS-PPI · 图 2B 抗体组复现记录", "",
        f"**通过**　{m['n']} 条记录的合并 Spearman ρ 为 **{m['spearman']:.12f}**。"
        f"取三位小数得到 **{m['displayed']}**，与正文图 2B 和补充表 R2.1 一致。", "",
        "## 复现范围", "", result["mode"] + "。", "",
        *["- " + check for check in checks], "",
        "## 计算方法", "",
        f"每条抗体记录计一次。实验值有 {m['distinct_y']} 个不同取值，"
        f"SEAMS-PPI 预测有 {m['distinct_p']} 个。两列分别从小到大排序，并列值使用平均秩，"
        "然后计算两列秩的 Pearson 相关系数。所有记录合并计算，未按复合物分组平均。", "",
        "以下三项用于核查数据，均按这 551 条记录计算。", "",
        "| 辅助指标 | 复算值 | 单位 |", "|---|---:|---|",
        f"| Pearson r | {m['pearson']:.6f} | 无量纲 |",
        f"| 平均绝对误差 MAE | {m['mae']:.6f} | kcal/mol |",
        f"| 均方根误差 RMSE | {m['rmse']:.6f} | kcal/mol |", "",
        "## 文件核对", "", f"[v1 原始样本表（旧表头） · {SOURCE_COMMIT[:7]}]({link})", "",
        "| 文件或角色 | SHA-256 |", "|---|---|",
        *[f"| `{key}` | `{value}` |" for key, value in digests.items()], ""]
    return "\n".join(lines)


def main():
    p = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    p.add_argument("--cases", type=Path, help="Check a supplied six-column SEAMS CSV against v1")
    p.add_argument("--project", type=Path, help="Original local seams-skempi directory")
    p.add_argument("--archive", type=Path, help="v1 Data ZIP or its extracted root, with --project")
    p.add_argument("--out", type=Path, help="New directory for Markdown, JSON and optional rebuilt CSV")
    p.add_argument("--json", action="store_true", help="Print JSON instead of Markdown")
    args = p.parse_args()
    if args.archive and not args.project:
        p.error("--archive 需同时指定 --project。v1 数据包本身未提供逐条 SEAMS-PPI 预测。")
    try:
        with localcontext() as ctx:
            ctx.prec = 45
            result, rebuilt = run(args)
        text = report(result)
        machine = json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False) + "\n"
        if args.out:
            args.out.mkdir(parents=True, exist_ok=False)
            (args.out / "report.md").write_text(text, encoding="utf-8")
            (args.out / "result.json").write_text(machine, encoding="utf-8")
            if rebuilt is not None:
                (args.out / CASE).write_bytes(rebuilt)
        print(machine if args.json else text, end="")
    except (ValueError, KeyError, OSError, csv.Error, EOFError, zipfile.BadZipFile, DecimalException) as exc:
        p.exit(2, f"未通过核对，无法确认图 2B 已复现。{exc}\n")


if __name__ == "__main__":
    main()
