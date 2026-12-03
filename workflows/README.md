# 分析流程与脚本快照

按质控与 PCA → 差异表达 → 功能富集归类，保留原日期与配套文件。

[返回仓库首页](../README.md)

这些文件是原工作环境的脚本快照，数据、metadata、注释数据库和完整分析目录未随本次整理补齐。脚本内容与各日期包内部结构保持原样；部分入口依赖原项目的 `data/`、`scripts/`、`enrichment_analysis/00_scripts` 等工作目录，不能假定在仓库根目录直接运行。运行前请按脚本头部及配套说明，在原分析环境核对路径和依赖。

## 内容索引

- [Part1-质量控制.md](01-qc-pca/11.05/Part1-%E8%B4%A8%E9%87%8F%E6%8E%A7%E5%88%B6.md)
- [Part1-质量控制与PCA.R](01-qc-pca/11.05/Part1-%E8%B4%A8%E9%87%8F%E6%8E%A7%E5%88%B6%E4%B8%8EPCA.R)
- [run_deseq2.R](02-differential-expression/11.08/run_deseq2.R)
- [原始表达矩阵数据清洗与DESeq代码-讲解.md](02-differential-expression/11.08/%E5%8E%9F%E5%A7%8B%E8%A1%A8%E8%BE%BE%E7%9F%A9%E9%98%B5%E6%95%B0%E6%8D%AE%E6%B8%85%E6%B4%97%E4%B8%8EDESeq%E4%BB%A3%E7%A0%81-%E8%AE%B2%E8%A7%A3.md)
- [download_databases.py](03-functional-enrichment/11.09%20KEGG%E4%B8%8EGO%E5%AF%8C%E9%9B%86%E5%88%86%E6%9E%90/download_databases.py)
- [make_report.py](03-functional-enrichment/11.09%20KEGG%E4%B8%8EGO%E5%AF%8C%E9%9B%86%E5%88%86%E6%9E%90/make_report.py)
- [plot_enrichment.R](03-functional-enrichment/11.09%20KEGG%E4%B8%8EGO%E5%AF%8C%E9%9B%86%E5%88%86%E6%9E%90/plot_enrichment.R)
- [run_enrichment.R](03-functional-enrichment/11.09%20KEGG%E4%B8%8EGO%E5%AF%8C%E9%9B%86%E5%88%86%E6%9E%90/run_enrichment.R)
- [run_pipeline.ps1](03-functional-enrichment/11.09%20KEGG%E4%B8%8EGO%E5%AF%8C%E9%9B%86%E5%88%86%E6%9E%90/run_pipeline.ps1)
