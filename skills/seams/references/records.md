# SEAMS 归档记录说明

## 格式从哪里来

- **SEAMS-PPI**　SEAMS 将界面概况、位点环境、替换引起的性质变化及相互作用伙伴的接触信息写入文本，坐标映射用于追溯。两个观察者 agent 参与了规则设计。规则固定后，程序按顺序写出主体和两组注释，构成模型读取的一条 SEAMS-PPI 记录。行数随记录变化。技能按此顺序合并已保存的片段，并核对完整文本的 SHA-256。
- **SEAMS-Enzyme**　只收录图 1C 的三条 SbCAD4 经典记录，原归档标题为 `ACTIVE SITE MUTATION CARD (v2)`。该版本名本身不能说明是否沿用了 SEAMS-PPI 的两轮观察者流程。
- **SEAMS-DNA 和 SEAMS-RNA**　归档提供图 1B 的接触统计及图 5D 的会话结果。技能为这些数据编排了紧凑的文字视图。尚未在核对过的文件中找到对应的原始卡片正文或统一的版本标记。

## 核验口径

酶示例来自 `R1/examples/SbCAD4_inputs.jsonl`，按文件中的先后顺序编号。离线查看使用内置正文，指定归档时额外核对这三条文字。仅保留预测任务分隔符之前的正文。

| 示例 | 原记录编号 |
|---|---|
| `enzyme-1`（默认） | `CENZ-7788d7a1dad689e14eb7` |
| `enzyme-2` | `CENZ-918f24cc35cbdb88b098` |
| `enzyme-3` | `CENZ-ab123227e2a3e41d41a5` |

图 1B 按 `R1/nucleic/atom_pairs.tsv` 的现有类别计数，与 `R1/nucleic/nucleotide_contacts.tsv` 的合计逐系统核对。图 5D 使用 `R5/source_data/Figure5D_nucleic_acid_pose_sessions.csv`，并和各自的 `selections.json` 交叉核对。1DNH 和 1YTB 是不同的 DNA 案例。8D28 的图 1B 描述参考接触组成，图 5D 描述一次选择中恢复的接触数。

脚本只读经摘要核验的固定版本，不读取新结构，不运行编译器或模型。归档源文件校验失败时保留原文件并报告具体问题。

## 署名与改动

酶数据与注释取自所提供 SEAMS v1 数据包的 CARD-Enzyme 归档。包内 `R4/source/LICENSE-DATA.txt` 标明 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。原数据来自 Sowmya Ramaswamy Krishnan、Nishtha Pandey、Rajgopal Srinivasan 和 Arijit Roy 的 [SKiD v1.1.1](https://doi.org/10.5281/zenodo.16874765) 及其 [数据论文](https://doi.org/10.1038/s41597-025-05829-5)。本技能截取已归档的卡片正文，移除了请求末尾的任务说明，未更改卡片字段。
