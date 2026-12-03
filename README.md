# Graduation-project

![项目横幅](assets/banner.svg)

SLE / cfRNA 毕业设计的学习、分析实践与工作记录。这里按用途整理已有资料，通用知识笔记另见 [learning-notes](https://github.com/l15998118745/learning-notes)（访问需具备相应权限）。

## 从这里开始

- 查看完整分析叙述：[11.24 去重后 QC、PCA 与差异分析报告](reports/analysis/11.24%20%E5%8E%BB%E9%87%8D%E5%90%8EQC_PCA_%E5%B7%AE%E5%BC%82%E5%88%86%E6%9E%90%E5%85%A8%E6%B5%81%E7%A8%8B%E6%8A%A5%E5%91%8A.md)。
- 了解项目背景：[课题记录与指导](project/README.md)。
- 查找配套代码：[分析流程与脚本快照](workflows/README.md)。
- 查看阶段汇报：[工作进展 11.13](reports/presentations/%E5%B7%A5%E4%BD%9C%E8%BF%9B%E5%B1%9511.13.pptx)。

## 目录导航

| 目录 | 用途 |
| --- | --- |
| [`notes/`：基础与方法笔记](notes/README.md) | Markdown、Linux / GTF、Docker / 集群 / VS Code、生物信息学入门及 PCA。 |
| [`exercises/`：练习与配套文件](exercises/README.md) | Linux Bash 作业与原有输出示例，按原日期成组保存。 |
| [`project/`：课题记录与指导](project/README.md) | SLE 项目启动记录、样本批次信息及导师建议。 |
| [`workflows/`：分析流程与脚本快照](workflows/README.md) | 按质控与 PCA → 差异表达 → 功能富集归类，保留原日期与配套文件。 |
| [`reports/`：分析报告与汇报](reports/README.md) | 11.24 全流程报告和 11.13 工作进展幻灯片。 |
| [`archive/`：历史归档](archive/README.md) | 原来标记“可能有误”的 baseline-only 脚本及其原有缓存文件。 |
| [`assets/`：展示资源](assets/README.md) | README 使用的横幅。 |

## 分析资料顺序

1. `project/records/`：项目启动、数据概况、批次信息与课题建议。
2. `workflows/01-qc-pca/`：11.05 质控、TPM 处理与 PCA。
3. `workflows/02-differential-expression/`：11.08 数据清洗及 DESeq2。
4. `workflows/03-functional-enrichment/`：11.09 GO / KEGG 富集、绘图与报告脚本。
5. `reports/`：阶段汇报及 11.24 全流程总结。

日期代表历史学习或分析阶段；较早脚本不能直接视作 11.24 报告的完整实现。标记“可能有误”的 11.10 baseline-only 版本见 [历史归档](archive/README.md)。

## 运行与资料边界

本仓库包含 R、Python、PowerShell 和 Bash 脚本快照，未包含完整输入数据、metadata、原分析工程及统一依赖清单。按对应笔记和脚本说明在原工作环境核对路径与依赖后使用。此次整理保留脚本正文、同组文件及历史缓存，不宣称分析已复现。原报告中的本地磁盘文件已改为注明“本仓库未收录”的路径说明。

## 后续维护

- 学习笔记放 `notes/`，练习及示例输出放 `exercises/`。
- 项目记录放 `project/records/`，完整分析报告与幻灯片放 `reports/`。
- 脚本与其使用说明成组放 `workflows/`，历史或待核验版本放 `archive/` 并写明状态。
- 大体积原始数据留在数据存储中，在文档记录位置和获取方法；本仓库不新增未经处理的凭据文件。
- 日期文件名保留历史线索，新增资料后同步更新所属目录索引。

[文件迁移对照与缺失资料清单](docs/整理说明.md)
