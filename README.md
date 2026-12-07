# bioinformatics

一个可复用的生物信息学分析脚本集合，覆盖从测序数据下载、质控、比对与定量，到差异表达、功能富集、可视化，以及分子对接与分子动力学模拟的常用流程。脚本按分析类型分目录组织，多数为可直接修改参数后运行的模板。

## 目录结构

| 目录 | 内容 |
| --- | --- |
| `scRNA_10xGenomics/` | 10x Genomics 单细胞 RNA 测序分析 |
| `RNAseq/` | 批量 RNA 测序分析 |
| `Whole Exome Sequencing/` | 全外显子测序（WES）分析 |
| `TCGA/` | TCGA 数据挖掘与预后建模 |
| `Spatial Transcriptomics/` | 空间转录组分析 |
| `Common analysis/` | 通用下游分析（富集、相关性） |
| `Alternative Splicing/` | 可变剪接分析 |
| `Pymol/` | 分子对接与分子动力学模拟 |
| `Download_tools/` | 数据下载工具配置 |

## 各模块说明

### scRNA_10xGenomics/

单细胞分析主流程与常用扩展分析：

- `0.cellranger.sh`：SRA 数据下载与 Cell Ranger 表达矩阵生成。
- `01.Reference/`：不同版本的 Seurat 分析流程参考脚本。
- `2.scRNA_basic.R`：基于已完成聚类注释的 Seurat 对象生成基础可视化图表。
- `3.scRNA_DEGs_group.R`、`3_2.scRNA_DEGs_buding.R`：组间差异表达分析。
- `1_2.celltype_anno_manual-SingleR.R`、`1.scRNA_analyse-V4_rcellmarker*.R`：细胞类型自动/手动注释。
- `4.CellChat_*.R`：细胞通讯分析（按人、小鼠及其他物种分版）。
- `5.monocle3_*.R`、`05.Pseudotime analysis/5.Slingshot.R`：拟时序分析。
- `6.sc_enrichment_analysis.R`：差异基因富集分析。
- `7`–`9.selectCell_*.R`：特定细胞筛选、重聚类与拟时序。
- `10.scTenifoldKnock.R`：基于单细胞的虚拟基因敲除分析。
- `11.DEG_GSEA_Rat.R`：大鼠数据的差异分析与 GSEA。
- `Drug_prediction/1.beyondcell.txt`：基于 Beyondcell 的药物敏感性分析。
- `DataDownload/`：数据下载与参考文件。

主要依赖：Seurat、ggplot2、dplyr、patchwork、cowplot、pheatmap、SingleR、CellChat、monocle3、Slingshot、clusterProfiler 等 R 包。

### RNAseq/

批量 RNA-seq 从原始数据到差异表达的流程：

- `01.datadownload.sh`、`02.fastq-dump.sh`：测序数据下载。
- `03.salmon_index.sh`：参考基因组索引构建。
- `04.RNAseq_GRCh38_PE.sh` / `04.RNAseq_GRCh38_SE.sh`：质控、接头去除、比对与定量（双端/单端）。
- `05.DEseq2_for_salmon.R`：基于 Salmon 定量结果的 DESeq2 差异分析。
- `Direct analysis of GEO expression data/`：直接对 GEO 表达矩阵进行 limma 差异分析（含不同芯片平台与分组方式的模板）。
- `sample_list.txt`：样本分组信息表示例。

脚本注释中标注的软件版本：multiqc 1.35、trim_galore 2.2.0、FastQC 0.12.1、HISAT2 2.2.3、samtools 1.24、featureCounts 2.0.6、Salmon 2.4.1。

### Whole Exome Sequencing/

全外显子测序的标准分析流程，脚本按编号顺序执行：数据下载、fastp 质控、BWA 比对、BQSR、体细胞突变检测、VCF 过滤与标准化、VEP 注释、VCF 转 MAF、CNVkit 拷贝数分析、肿瘤纯度与 MSI 评估，以及基于 maftools 的结果可视化。`tumor_normal_pairs.txt` 为肿瘤-正常配对样本表示例。

### TCGA/

- `1.TCGAbiolinks.R`：基于 TCGAbiolinks 的数据下载及诊断/预后模型分析。
- `2.TCGAbiolinks_Spearman.R`：基因表达的 Spearman 相关性分析。

### Spatial Transcriptomics/

- `1.SpaceRanger.sh`：Space Ranger 比对流程。
- `2.ST_basic.R`：基于 Seurat 的空间转录组基础分析。

### Common analysis/

通用下游分析脚本：

- `1.GO_KEGG.R`：基于 clusterProfiler 的 GO/KEGG 富集分析。
- `2.GSEA.R`：GSEA 分析。
- `3.Correlation_analysis_between_two_groups.R`：两组间的相关性分析。

### Alternative Splicing/

`shiba.txt`：Shiba 可变剪接分析工具的安装与使用说明。该方法可系统鉴定跨平台差异剪接事件，支持发现新事件，对无生物学重复或小样本量数据较为稳健。

### Pymol/

分子对接与分子动力学模拟相关资源：

- `Auto_dock-MD/`：对接 → MD 体系准备 → 平衡 → 生产模拟 → 分析 → 绘图的分步脚本，运行依赖 PyMOL、Open Babel、AutoDock Vina 与 GROMACS。
- `Step_dock-MD/`：分步执行的命令记录。
- `FEL_3D_Interactive*.html`：三维自由能景观（FEL）交互可视化页面。

## 使用说明

- 脚本按文件名中的数字编号顺序执行。
- 多数脚本中含有作者本地的绝对路径、线程数与文件名，运行前请根据自身数据与计算环境修改这些参数。
- 建议在各脚本标注的 conda/R 环境中运行，以避免依赖版本冲突。
- 本仓库以脚本模板为主，请结合实际数据自行核对输入与输出，不要直接照搬路径或参数。
