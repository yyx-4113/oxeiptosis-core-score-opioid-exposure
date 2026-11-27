# GitHub 归档操作手册（中文）

1. 在 `https://github.com/yyx-4113` 新建公开仓库 `oxeiptosis-core-score-opioid-exposure`，描述用英文；本地已有 MIT LICENSE，不必在网页端重复勾选。
2. 本地进入 `ri_oxeiptosis_bioinfo/`，确认：
   - `scripts/independent_check.py` 输出 26/26 PASS；
   - `scripts/full_analysis.py` 已生成全部 JSON/TSV；
   - `scripts/make_figure.py` 已生成 `results/figure1.png`；
   - `scripts/verify_manuscript.py` 输出 124/124 PASS。
3. 复现包结构与本地目录一致：仓库根目录放置当前稿件 md（v0.2）、旧稿 v0.1（仅审计用）、方案 md、`scripts/`、`results/`、`REPRODUCIBILITY/`，并复制 `REPRODUCIBILITY/README.md` 与 `requirements.txt` 到仓库根目录。
4. 在仓库根目录执行 `sha256sum -c REPRODUCIBILITY/MANIFEST.sha256`（Windows 可用 Git Bash），确认全部 OK；MANIFEST 覆盖 `results/_cache/` 的原始数据缓存。
5. `git add . && git commit -m "Deposit v1.0.0 exploratory analysis package" && git tag -a v1.0.0 -m "Reproduction package for manuscript v0.2" && git push origin HEAD --tags`。
6. 实测 `https://github.com/yyx-4113/oxeiptosis-core-score-opioid-exposure/tree/v1.0.0` 可访问；把仓库 URL 与 tag 写入稿件 Data availability 段（已写入，无需再改）。
7. 若目标期刊要求永久 DOI，再在 Zenodo 关联仓库取得 DOI 并回填 CITATION.cff；当前版本不含占位 DOI。
8. 严禁在仓库创建与 URL 验证完成前投稿；不得写 "available on request"。
