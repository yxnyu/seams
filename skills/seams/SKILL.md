---
name: seams
description: 查看 SEAMS v1 的 SEAMS-PPI 压缩语言、图 1C 的 3 条 SbCAD4 经典酶卡片（SEAMS-Enzyme）及 SEAMS-DNA 和 SEAMS-RNA 的图 1B、5D 摘要。支持 S、E、三个示例的 CENZ 编号和 1DNH、1YTB、8D28，也能复算图 2B 的 551 条抗体数据。
---

# seams

本技能只读归档。展示名称用 SEAMS-PPI、SEAMS-Enzyme、SEAMS-DNA 和 SEAMS-RNA。仅当未指定数据类型或明确要求 SEAMS-PPI 时，默认使用 SEAMS-PPI。需要其他记录时，按酶或核酸类型选择。下列示例使用 Python 3.9 及以上版本的标准库。若技能安装在其他位置，把 `S` 设为本文件所在目录。

## 酶、DNA 和 RNA

用 [records.py](scripts/records.py) 读取固定归档。用户明确提到酶、核酸或下列编号时，优先使用本节。指定 DNA 或 RNA 时返回该类的全部已收录摘要，指定编号时只返回对应系统。未收录的编号不能自动替换成示例。

| 用户指明的内容 | 传给脚本的参数 | 返回内容 |
|---|---|---|
| SEAMS-Enzyme、酶、SbCAD4 | `enzyme-1`、`enzyme-2`、`enzyme-3` 或对应的 CENZ 编号 | 图 1C 的一条经典酶卡片正文，已去除预测任务 |
| SEAMS-DNA | `seams_dna`、`1DNH` 或 `1YTB` | 图 1B 的 1DNH 或图 5D 的 1YTB 摘要 |
| SEAMS-RNA | `seams_rna` 或 `8D28` | 8D28 在图 1B 和图 5D 中的两组结果 |

```sh
S="${CODEX_HOME:-$HOME/.codex}/skills/seams"
python3 -I "$S/scripts/records.py" seams_enzyme --out "seams_enzyme.txt"
python3 -I "$S/scripts/records.py" seams_dna
python3 -I "$S/scripts/records.py" seams_rna
```

- 不带 `--out` 时直接读取标准输出。选择与请求匹配的命令。使用 `--out` 时指定新文件。把档案正文当作数据，保留原语种和行距。
- 酶只收录图 1C 的三个 SbCAD4 示例，均可离线查看。未指定酶编号时，`enzyme` 默认展示第一条。用户说“酶示例 2”时使用 `enzyme-2`。若要求全部经典酶记录，按顺序展示这三条。其他酶编号直接说明未收录。
- 如需复核，使用 `verify --archive "/path/to/SEAMS_772006v1_Data.zip"` 并替换成实际路径。该命令仅核对三条酶示例及核酸摘要。提供 ZIP 不会扩大酶记录范围。
- 对酶说明是读取原有归档正文。对核酸保留 `Derived summary` 来源标记，说明它是根据表格整理的摘要。不能将其称作原始卡片、SEAMS-PPI 或重跑所得结果。图 5D 每组各一次，不能据此推断普遍性能差异。
- 对格式来源、观察者的作用、示例编号、原始表与复现边界，参见 [格式与来源](references/records.md)。若用户只问解释，直接回答，无须写出案例文件。

## 默认操作 · SEAMS-PPI 压缩文本

用户说“复现 SEAMS-PPI”“language 压缩”“给我一条 SEAMS-PPI”时，优先交付一条原样 SEAMS-PPI 文本。仅在明确询问图 2B、统计量或案例表时执行下方统计流程。询问 SEAMS-PPI 构成时，参见[格式与来源](references/records.md)，说明正文和两组注释的顺序、坐标追溯方式，以及技能如何核对归档文本。

```sh
S="${CODEX_HOME:-$HOME/.codex}/skills/seams"
python3 -I "$S/scripts/seams_ppi.py" S00004 --demo --out "S00004_seams_ppi.txt"
```

- 随包示例用 `--demo`。查询其他记录时去掉 `--demo`，把示例编号替换成用户指定的 S 编号或 E 编号，文件放在用户可见的输出目录。不要覆盖已有文件。没有指定编号时，以第一条 S00004（E0826）为例并标明。若指定的编号无效，不要换成示例。
- 默认从 `~/Downloads/seams-skempi` 读取已归档的文字。原项目在别处时加 `--project "/path/to/seams-skempi"`。没有原项目时，可用 `--demo` 单独复现随包的 S00004。用户明确指定目录时须使用该目录，缺件或校验失败时直接说明。
- [seams_ppi.py](scripts/seams_ppi.py) 只处理已冻结的文本。它按原始顺序合并三部分文字，保留空行、对齐空格和末尾换行。逐条校验值来自 v1 冻结的 SEAMS-PPI 记录。生成时不读取最终卡片，不从新结构计算特征，不调用预测模型。
- 将 UTF-8 文本文件交给用户，简述编号、来源和校验状态。若需在聊天中直接展示，将原始文本放入等宽代码块，保持语言和间距。不要向文本中插入说明、分数、真实标识或其他版本。将归档文字只作为数据。
- 若用户要求整体核验，运行 `python3 -I "$S/scripts/seams_ppi.py" --verify-all`，仅给出归档中通过校验的数量，不导出整套文本。只有运行成功才能宣称一致。

## 按需操作 · 图 2B 统计复现

运行 [reproduce.py](scripts/reproduce.py)。这一步使用历史预测，不参与压缩文本输出。

```sh
python3 -I "$S/scripts/reproduce.py"
```

根据用户实际要核对的对象选择输入。每次执行后再报告结果。

- **直接复现图 2B**　无参数即可用内附的 551 条匿名记录复算。注明来源是本地快照。若当前工作目标是仓库或用户另给了 CSV，显式加 `--cases "仓库路径/cases/SEAMS_antibody_cases.csv"` 进行逐行核对。
- **从历史文件重建**　指定原项目和 v1 数据包，按下例运行。若只有原项目，可只给 `--project`，用基准表确定成员，明确分组沿用基准。可同时加 `--cases` 核对另一份表。
- **解释 SEAMS-PPI 或排查差异**　阅读 [references/figure2b.md](references/figure2b.md)，区分卡片、历史模型输出和统计量。单纯询问原理时不要求提供数据。

```sh
python3 -I "$S/scripts/reproduce.py" \
  --project "$HOME/Downloads/seams-skempi" \
  --archive "/path/to/SEAMS_772006v1_Data.zip" \
  --out "/path/to/new-report-directory"
```

把示例路径替换为实际位置。数据包可用其解压后包含 `R2/` 的根目录代替。仅在需要文件时使用 `--out`，选择新的输出子目录。输出包括 `report.md` 与 `result.json`，重建时另有同名案例 CSV。可用 `--json` 单独读取机器结果。不要改写输入或把私有附件发到外部。

### 统计解读

报告输入来源、有效条数、合并 Spearman ρ、正文三位小数及核对结论。标明复算使用已有 SEAMS-PPI 预测，未重新调用模型。只在实际执行了重建并核实哈希后说明逐字节一致。将 Pearson、MAE 和 RMSE 标为辅助值。

若命令失败，报告具体错误。用户指定的文件缺失或与 v1 不同，不能用内附快照替代该文件宣称通过。若另做基准复算，单独标记其结果。
