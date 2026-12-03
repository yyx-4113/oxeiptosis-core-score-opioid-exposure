# 润色与降 AI 痕迹修订记录（v0.3 → v0.4）

工具：paper-deai-polisher（论文润色-减少ai味），英文模式，医学学科。
范围：投稿稿 `oxeiptosis-core-score-lower-nucleus_submission_v0.3.md` → `..._v0.4.md`；cover letter v0.1 → v0.2。
性质：仅表达层修订。所有数值、统计符号、引用编号、基因名、论点、hedging 与科学边界保持不变。
不承诺任何 AIGC 检测结果；词汇和句式不能证明文本作者身份。

## 不可变信息清单（本轮保护）

- 全部 β / Δ / ρ / p / q / 95% CI / U / HL / log2FC 数值与有效位数；
- 引用编号 [1]–[6] 及其对应主张；
- 基因名与基因集定义（core3 = KEAP1/PGAM5/AIFM1；core4 +NFE2L2）；
- 结论强度词（associated with、nominal、did not survive、null、hypothesis-generating、cannot be excluded、not global exclusion）；
- 科学边界（OUD ≠ OIH/RIH；转录评分 ≠ p-S116/细胞死亡；未注册 post hoc；样本顺序共线）。

## 逐条对照（投稿稿）

| # | 位置 | 原文 | 改文 | 理由 |
|---|---|---|---|---|
| 1 | Abstract Background | We report an unregistered exploratory re-analysis of postmortem brain transcriptomes. | We report an exploratory, unregistered re-analysis of postmortem brain transcriptomes. | 拆形容词堆叠，事实（unregistered）不变 |
| 2 | Background 段1 | …AIFM1 at Ser116; loss of p-AIFM1(S116) was reported as the biochemical hallmark; and AIFM1 nuclear translocation…（单句并列） | …AIFM1 at Ser116. Loss of p-AIFM1(S116) was reported as the biochemical hallmark; AIFM1 nuclear translocation… | 拆长句，保留去磷酸化方向与"未见核转位" |
| 3 | Background 段3 | We therefore re-analysed three public cohorts. Three boundaries are explicit. | We re-analysed three public cohorts, with three boundaries set out at the start. | 删除空泛提示句，保留三条边界 |
| 4 | Background 段3 | We therefore report all inference as post hoc. | All inference reported here is therefore post hoc. | 去重复 therefore，post hoc 保留 |
| 5 | Results 细胞组成段 | Contrary to the BA9-only analysis in earlier drafts, NAc core3 scores were positively correlated with… | In NAc, core3 scores were positively correlated with… | 删除草稿历史元叙事，直接呈现结果 |
| 6 | Discussion 段2 | The biological interpretation is deliberately non-committal. | The readout constrains biological interpretation. | 去套语，改为具体原因；后面保留"mRNA 不等于通路活性"的论证 |
| 7 | Discussion 限制段 | Limitations are substantial. The analysis was unregistered and post hoc; | The analysis was unregistered and post hoc; | 删无信息量评级句，限制条目本身完整保留 |

## 逐条对照（cover letter）

| # | 原文 | 改文 | 理由 |
|---|---|---|---|
| 1 | I want to be explicit about what this study is and is not. | The manuscript states its scope explicitly. | 去主观铺垫，指向稿件事实 |
| 2 | These limitations are presented as findings' context, not hidden. | These limitations are presented as context for the findings. | 去防御性表述，含义不变 |
| 3 | I look forward to the editors' and reviewers' assessment. | I welcome the editors' and reviewers' assessment. | 去模板结语 |

## 十项自查

1. 数值、单位、有效位数：一致（未触碰数字行）。
2. 公式、符号、变量：一致（score ~ exposed + … 原样）。
3. 引用编号：一致（[1]–[6] 未增删、未移位）。
4. 样本、条件、比较对象：一致（20/20、27/14、4/4 未动）。
5. 因果与相关：一致（associated with 未改为 caused）。
6. 统计显著性与不确定性：一致（q = 0.0612 未过 FDR、null、imprecise 均保留）。
7. 术语与缩写：一致（oxeiptosis、core3/core4、OUD/OIH/RIH 稳定）。
8. 新增具体信息：无。
9. 受保护段落：Declarations、方向判定矩阵、PICO 表未改动。
10. 洁净稿与已接受修订一致：7 + 3 条全部应用，原始 v0.3/v0.1 保留。

## 作者需决定（非自动修改）

- Discussion 末段提出的两层湿实验验证为后续研究设计，不是本文已做工作；投稿时请勿在 cover letter 中表述为"已完成验证"。
- 摘要 294 词（上限 350），符合体例；若目标期刊改版要求 250 词，需再压缩，但数字与限制句不可删。
