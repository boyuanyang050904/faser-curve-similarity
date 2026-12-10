# 项目说明：在 faser 曲线中引入 sequence similarity

> 这份文档按步骤说明整个项目做了什么、为什么这样做、得到了什么结果，供复习和准备讲解使用。
> 英文的正式结果报告见 `documents/results_report.md`。

---

## 0. 一句话概括

mi-faser 用一条曲线判断“一段 read 翻译出的肽段”和“一个参考蛋白”的比对是否意味着两者功能相同（EC 相同）：
比对的 **identity** 高于曲线就判为相同功能。本项目把 identity 换成基于 **BLOSUM62 的 similarity**（每个比对位置的平均 BLOSUM62 得分），用同样的方法拟合曲线，
比较两者的 precision、recall、F1 和 AUPRC。另外用 **% positives**（BLOSUM62 > 0 的位置比例）作为对照。

**最终设置**：MMseqs2 `easy-search -s 7.5 -e 1 --max-seqs 10000`，单次搜索（不迭代）。

**结论**：similarity 带来小幅但一致的提升，F1 从 0.648 升到 0.657，AUPRC 从 0.706 升到 0.713；% positives 反而比 identity 差（F1 0.640）。
在所有 E-value 设置下 similarity 都优于 identity。

---

## 1. 文件夹结构

```
mi-faser project/
├── raw data/              UniProt 原始下载（JSON）
├── processed data/        各步骤的中间数据和输出
│   └── evalue_sweep/      notebook 08 其他搜索设置的比对结果（缓存）
├── scripts/
│   ├── mifaser_utils.py   所有 notebook 共用的计算函数
│   └── figures.py         notebook 07、08 共用的作图函数
├── jupyter notebooks/     01–08，按顺序执行
├── results/               最终结果（E ≤ 1）的表格和图
│   └── evalue_sweep/      E-value 对比的表格和图
├── supplementary/         notebook 的 HTML 版本、Rost 论文截图、在线工具截图
└── documents/             论文、计划书、结果报告、本说明、Rost 幻灯片
```

| Notebook | 做什么 | 主要输出 |
|---|---|---|
| 01_rawdatafilter | 从 UniProt 筛选参考蛋白（target） | `targets.fasta`、`targets_meta.tsv` |
| 02_gene_sequences | 下载每个蛋白的基因序列（CDS + 两侧 249 nt） | `genes.fasta`、`genes_meta.tsv` |
| 03_simulate_reads | 模拟 reads，6-frame 翻译成肽段（query） | `reads.fasta`、`reads_meta.tsv`、`queries.fasta` |
| 04_alignment | MMseqs2 比对 query 和 target（E ≤ 1） | `alignments.parquet` |
| 05_label_metrics | 去 self-hit、打标签、计算 L / Id / Sim / PosPct | `labeled_alignments.parquet` |
| 06_curve_fitting | 拟合 identity、similarity、% positives 三条曲线 | `results/curve_params.json` |
| 07_evaluation | 评估（含 HSSP、mi-faser、E ≤ 1e-3 曲线对照）、作图 | `results/` 下的表格和 fig1–fig5 |
| 08_evalue_sweep | 用 E ≤ 1e-3、0.1、10 和 3 轮迭代重新比对、拟合、评估 | `results/evalue_sweep/` |

`processed data/coded_by.tsv` 和 `gene_cache.jsonl` 是第 02 步的下载缓存：有了它们，重跑不需要联网，结果也能完全复现。

---

## 2. 每一步具体做了什么

### 第 1 步：参考蛋白集（notebook 01）

**来源**：UniProt，条件是 SwissProt（人工审核）、细菌、protein existence = 1（有蛋白水平的证据）、有 EC 号，共下载 14,916 条。

**筛选规则**（和 mi-faser 论文一致）：

| 规则 | 去掉的条目数 |
|---|---|
| EC 号没有实验证据（证据代码 ECO:0000269） | 5,816 |
| 没有完整的 4 位 EC 号 | 2,676 |
| 有多于一个完整 EC 号 | 783 |
| 有与完整 EC 冲突的部分 EC（如 3.5.2.6 同时带 3.1.26.-） | 141 |
| 没有 EMBL 蛋白交叉引用（拿不到基因序列） | 103 |
| EC 是临时编号（如 1.3.1.n3） | 36 |
| **保留** | **5,361** |
| 去掉 100% 相同的序列（56 组，每组 EC 都相同，保留 accession 字母序第一个） | 56 |
| **最终非冗余参考集** | **5,305**（2,623 种 EC） |

EC 号从蛋白名称（包括 contains/includes 子名称）和 CATALYTIC ACTIVITY 注释两处读取，实验证据在其中任一处即可。

**与论文 2015 年数据的区别**：论文是 2,810 条（实验证据 + CSA 数据库），我们没有用 CSA，但 SwissProt 又积累了 11 年的实验注释，所以数量约是论文的 1.9 倍。

### 第 2 步：基因序列（notebook 02）

1. 每个蛋白最多取前 4 个 EMBL protein ID（例如 `EXB04249.1`），共 9,095 个 ID；
2. 查每个 ID 的 CDS 位置（例如 `complement(JEWH01000055.1:4077..4886)`）：先用 NCBI 批量查询（每次 200 个）；少数 NCBI 上取不到的 ID 改用 ENA 查询，最终 9,095 个 ID 全部有位置；
3. 按顺序试每个 ID：从 NCBI 下载 **CDS 两侧各加 249 nt** 的序列（代替 5′/3′ UTR），翻译后与 UniProt 序列比较（长度相同、一致率 ≥ 95%，第一个氨基酸不计，因为可能是替代起始密码子），**第一个通过的 ID 就用它**；
4. 结果：**5,200 / 5,305 个蛋白（98.0%）** 拿到了校验通过的基因，另外 105 个所有候选都翻译不一致，被排除。

**为什么是 249 nt**：read 最长 250 nt，侧翼取 249 nt 时，所有与 CDS 至少重叠 1 nt 的位置都能取到。
**为什么用 NCBI 下载序列**：ENA、GenBank、DDBJ 的数据完全同步（同属 INSDC），但 ENA 不支持从 WGS contig 截取一段区间，NCBI 支持。

### 第 3 步：模拟 reads 和肽段（notebook 03）

- 每个基因随机生成 **10 条 read**，长度在 50–250 nt 之间均匀随机，位置随机但必须与 CDS 至少重叠 1 nt，随机取正链或负链（随机种子 2026，可复现）；
- 共 **52,000 条 read**，平均 150 nt，76.8% 完全落在 CDS 内；
- 每条 read 做 **6-frame 翻译**（细菌密码子表 11），遇到终止密码子就切开，保留 ≥ 11 aa 的片段，每个片段是一条 query；
- 共 **448,791 条 query 肽段**，长度中位数 24 aa，最长 83 aa；
- 每条 query 继承它 parent 蛋白的 EC 号（论文规则：与 CDS 重叠 1 nt 即可继承）。

### 第 4 步：比对（notebook 04）

`mmseqs easy-search`（MMseqs2 版本 18-8cc5c），参数：

| 参数 | 值 | 理由 |
|---|---|---|
| `-s` | 7.5 | 最高灵敏度；肽段很短，需要更灵敏的预筛选 |
| `-e` | 1 | 肽段只有 11–83 aa，即使完全匹配也很难达到 E ≤ 1e-3。E-value 只决定“哪些比对交给曲线判断”，真正的判断由曲线做 |
| `--max-seqs` | 10000 | 大于 target 总数，不限制每条 query 的命中数 |
| 输出 | 包括比对后的两条序列（qaln、taln） | 用来自己计算 match、mismatch、gap 和 BLOSUM 得分 |

共得到 **277,122 条比对**，用时约 2 分钟。

**为什么不用论文的 E ≤ 1e-3**：最早的版本用的是 1e-3，结果 L < 20 的短比对只占 2.5%，拟合出的曲线几乎是平的（a = 0.11），
短比对基本在搜索阶段就被过滤掉了。改成 E ≤ 1 后，L = 11–19 的比对占 15.4%，正例比例 32.5%，仍然够用。
E ≤ 10 时 86% 是负例，主要多出来的是短的负例。各设置的对比在 notebook 08（见第 3 节）。

### 第 5 步：标签和指标（notebook 05）

- **去掉 self-hit**：query 比对到自己的 parent 蛋白，共 49,264 条，剩 **227,858 条**（来自 61,456 条 query、5,194 个 parent）；
- **标签**：parent 和 target 的 EC **4 位全部相同**为正例，否则为负例。正例 74,058（32.5%），负例 153,800；
- **指标**（gap 列一律不计）：
  - **L** = match + mismatch
  - **Id** = 100 × match / L
  - **Sim** = 100 × Σ B(q,t) / (5.8 × L)（**主要的 similarity**）
    - Σ B(q,t)：这 L 个位置上，query 和 target 两个氨基酸在 BLOSUM62 里对应的分数之和（好的替换加分，差的替换扣分）
    - 5.8：BLOSUM62 中 20 种氨基酸对角线值的平均（116 / 20），即一个典型匹配的得分。乘以 100/5.8 只是把数值换算成和 Id 相近的尺度，**不改变排序，也不改变结果**
    - 含义：平均每个位置的 BLOSUM62 得分。BLOSUM62 是对数几率，稀有氨基酸匹配（W–W 11 分）比常见的（A–A 4 分）提供更强的同源证据
  - **PosPct** = 100 × （BLOSUM62 > 0 的位置数）/ L（**对照**，即 BLAST 的 “% positives”）：只看替换分数的正负，不看大小
- 校验：自己算的 mismatch 与 MMseqs2 输出 100% 一致。

**为什么不计 gap**：read 可能有一部分落在功能区以外，因此产生的 gap 不代表比对更差（计划书中的理由）。

### 第 6 步：拟合曲线（notebook 06）

**曲线**：f(L) = b · L^(−a(1 + e^(−L/1000)))，score = X − f(L)，X 是 Id、Sim 或 PosPct。score > 0 判为正例，L < 11 一律判为负例。

**难点**：F1 是阶跃函数，曲线稍微移动时，只要没有点跨过曲线，F1 就不变，梯度几乎处处为 0。

**做法：soft-F1**
- 每条比对给一个概率 p = sigmoid(score / τ)；
- 软的 TP = Σ p·y，FP = Σ p·(1−y)，FN = Σ (1−p)·y，最大化 2TP / (2TP + FP + FN)；
- 用 PyTorch 的 Adam 优化（学习率 0.01，600 步），b 用 log b 表示以保证为正；
- **温度 τ 逐步降低**（4 → 2 → 1 → 0.5）：τ 大时，远离曲线的点也有梯度，先找对大方向；τ 小时，soft-F1 接近真实 F1，再精调。

**为什么要先做网格搜索**：“全判正”本身就有 F1 = 2p/(1+p)（这里是 0.491），是一个局部最优。从一般的初值（如 HSSP 的 a = 0.32、b = 480）出发，
梯度可能把曲线推到所有点下方，sigmoid 饱和、梯度消失，就卡在这里（本数据上 PosPct 从 HSSP 初值出发时出现；E ≤ 1e-3 的数据上 6 次中有 3 次）。
所以采用**两阶段**：先用 49 × 49 的粗网格找到初值，再用 PyTorch 细调。

**验证**：
- 换不同的 τ 序列和学习率，结果都一样；
- 与最优点附近的细网格比较，达到细网格最优值的 99.94%（Id）、99.97%（Sim）、99.97%（PosPct）；
- 三条曲线使用完全相同的数据、网格、优化器和参数。

### 第 7 步：评估（notebook 07）

- **主指标**：precision、recall、F1（计划要求，score > 0 为阈值）；
- **补充指标**：AUPRC（按 score 排序后 PR 曲线下的面积，不依赖阈值，随机排序的基线是正例比例 0.325）；precision ≥ 0.8 时能达到的最大 recall；
- **对照曲线**（同一批比对上评估）：HSSP（0.32, 480）、mi-faser 2018（0.302, 352.3）、在 E ≤ 1e-3 数据上拟合的曲线；
- **其他分析**：两条曲线判断不一致的比对、按长度分组、mi-faser 曲线 +20 截断、负例分析；
- **图**：
  - `fig1`：正例和负例在 L–Id、L–Sim、L–PosPct 平面上的分布，叠加拟合曲线；
  - `fig2`：PR 曲线；
  - `fig3`：按长度分组的 precision、recall、F1；
  - `fig4_rost_style_*`：仿 Rost 1999 的散点图（A 正例、B 负例）；
  - `fig5`：L 的分布和有命中的肽段长度。

### 第 8 步：E-value 对比（notebook 08）

在同样的 query 和 target 上，用 E ≤ 1e-3（原来的基线）、0.1、10，以及 E ≤ 1 / E ≤ 10 加 3 轮迭代重新比对，每个设置分别重新拟合三条曲线并评估。
比对结果缓存在 `processed data/evalue_sweep/`，删掉后会重新比对（约 30 分钟）。

---

## 3. 结果

**最终结果（E ≤ 1，同一批 227,858 条比对）**

| 曲线 | a | b | Precision | Recall | **F1** | AUPRC | P ≥ 0.8 时的 recall |
|---|---|---|---|---|---|---|---|
| Identity | 0.216 | 232.9 | 0.627 | 0.671 | **0.648** | 0.706 | 0.439 |
| **Similarity（平均 BLOSUM62）** | 0.255 | 272.5 | 0.624 | 0.694 | **0.657** | **0.713** | 0.428 |
| % positives（对照） | 0.146 | 191.3 | 0.591 | 0.697 | 0.640 | 0.698 | 0.396 |
| E ≤ 1e-3 上拟合的 Identity 曲线 | 0.114 | 108.2 | 0.530 | 0.727 | 0.613 | 0.679 | 0.423 |
| HSSP 参数 | 0.32 | 480 | 0.581 | 0.692 | 0.632 | 0.694 | 0.403 |
| mi-faser 2018 参数 | 0.302 | 352.3 | 0.462 | 0.866 | 0.603 | 0.704 | 0.432 |

- **Similarity 比 identity：F1 +0.009，AUPRC +0.007**；在 score > 0 处，提升来自 recall（+2.3 个百分点，多 1,738 个真阳性），precision 基本不变；
- **% positives 比 identity 还差**：只看替换是正是负、不看分数大小，负例得到的“加分”比正例多；
- **两条曲线判断不一致的比对**：只被 similarity 判为正的有 11,355 条，其中 37.1% 正确；只被 identity 判为正的有 8,194 条，30.2% 正确；
- **按长度**：L ≥ 20 的各区间 similarity 的 F1 都更高（L = 20–29 时最明显，+0.026），L = 11–19 时两者持平；
- **长度信息很重要**：只用 Id / Sim 排序、不考虑 L 时，AUPRC 只有 0.586 / 0.558；加上随 L 变化的曲线后是 0.706 / 0.713；
- **高 precision**：没有任何曲线能在有意义的 recall 下达到 precision 0.9。mi-faser 曲线 +20 截断在这批数据上 precision 0.799、recall 0.434；
  我们的 Id / Sim 曲线平移到相同 precision 时 recall 是 0.441 / 0.430。

**E-value 对比（notebook 08）**

| 设置 | 比对数 | 正例比例 | L < 20 | Id a | Id F1 | Sim a | Sim F1 | Sim − Id（F1） |
|---|---|---|---|---|---|---|---|---|
| E ≤ 1e-3（原来的基线） | 122,788 | 51.0% | 2.5% | 0.114 | 0.712 | 0.173 | 0.718 | +0.006 |
| E ≤ 0.1 | 163,029 | 43.5% | 5.8% | 0.147 | 0.671 | 0.194 | 0.678 | +0.007 |
| **E ≤ 1（最终）** | 227,858 | 32.5% | 16.0% | 0.216 | 0.648 | 0.255 | 0.657 | +0.009 |
| E ≤ 10 | 559,431 | 13.6% | 44.0% | 0.233 | 0.634 | 0.272 | 0.644 | +0.010 |
| E ≤ 1，3 轮迭代 | 349,077 | 24.6% | 14.0% | 0.225 | 0.601 | 0.266 | 0.611 | +0.011 |
| E ≤ 10，3 轮迭代 | 740,816 | 11.9% | 45.4% | 0.242 | 0.588 | 0.292 | 0.599 | +0.011 |

- **不同设置之间的 F1 不能直接比较**（数据集和正例比例都不同，“全判正”的 F1 从 0.676 降到 0.212）；
- E-value 放宽后，多出来的主要是短的负例，曲线变陡（Id 的 a 从 0.114 到 0.216），E ≤ 1 之后基本不再变化；
- **每个设置下 similarity 都优于 identity**，而且短比对越多，优势越大；
- 原来 E ≤ 1e-3 的结果（F1 0.712 / 0.718，AUPRC 0.766 / 0.772）在 notebook 08 中原样复现。

---

## 4. 讨论要点

1. **为什么 similarity 更好**：identity 把所有匹配都算 1、所有替换都算 0。BLOSUM62 的平均分保留了两层信息：稀有氨基酸匹配的证据更强，以及替换是“好”还是“差”、好多少。% positives 只保留了“正负”，效果反而不如 identity，说明分数的大小才是关键。
2. **为什么只好一点点**：EC 区分的是同源家族内部的功能差异（44% 的负例和 parent 的 EC 前三位相同），往往取决于少数关键残基（如活性位点）。整段比对的任何汇总统计量都看不到这一点，需要位点特异的信息（profile、HMM、催化位点注释）才可能有大的提升。
3. **搜索设置决定了曲线的形状**：E ≤ 1e-3 时短而弱的比对在搜索阶段就被去掉了，曲线很平；E ≤ 1 时曲线要自己区分短比对，变陡（a = 0.22 / 0.25），但仍比 HSSP（0.32）和 mi-faser（0.302）平，因为肽段比对只有 11–83 aa。
4. **标注噪声**：有 1,094 条负例的 identity 是 100%。它们的 read 中位数只有约 40% 落在 CDS 里，parent 和 target 往往是相邻基因。read 主要读到了 249 nt 侧翼里的相邻基因，却继承了 parent 的 EC。这是论文“重叠 1 nt 即继承”规则带来的，保留了这条规则，但它限制了 precision 的上限（任何曲线都到不了 0.9）。
5. **F1 的局限**：F1 依赖正例比例，而正例比例又取决于搜索设置；所以同时报告了 AUPRC 和固定 precision 下的 recall。
6. **论文更看重 precision**：mi-faser 用最大 F1 拟合 a、b，但实际使用时把 faser score 的截断设为 20，以换取约 90% 的 precision。在我们的数据上 +20 截断只有约 0.80 的 precision。

---

## 5. 与计划书、论文的差异（答辩时可能被问）

| 项目 | 论文 / 计划 | 本项目 | 理由 |
|---|---|---|---|
| 数据 | SwissProt 2015，EXP + CSA | UniProt 2026，只有 EXP | 计划中为简化不用 CSA |
| 比对工具 | PSI-BLAST，3 轮，E ≤ 1e-3 | MMseqs2，单次搜索，-s 7.5，E ≤ 1 | 计划指定 MMseqs2；短肽段在 E ≤ 1e-3 下几乎没有短比对（notebook 08） |
| UTR | 来自 ENA 的基因记录 | CDS 两侧各 249 nt | 细菌基因记录大多没有标注 UTR |
| 基因下载 | ENA | NCBI 为主、ENA 兜底 | ENA 不支持从 WGS contig 截取区间；数据同属 INSDC |
| 曲线拟合 | 网格搜索 | 网格初值 + PyTorch soft-F1 | 计划要求用梯度方法；直接用梯度可能掉进“全判正”的平凡解 |
| 交叉验证 | 40% 聚类、10 折 | 未做（全数据拟合和评估） | 计划未要求 |

---

## 6. 局限

- 没有交叉验证，参数在同一批比对上拟合和评估；
- 没有显著性检验，提升（F1 +0.009）较小，但在所有搜索设置下方向一致；
- 只评估了一个替换矩阵（BLOSUM62）和两种 similarity 定义；
- 曲线形式原本是为 identity 设计的；
- MMseqs2 代替 3 轮 PSI-BLAST、没有 CSA、UTR 用侧翼近似。

---

## 7. 如何重新运行

**需要的软件**：见 `requirements.txt`（pandas、numpy、matplotlib、scikit-learn、PyTorch、Biopython、Jupyter）和 MMseqs2（`mmseqs` 要在 PATH 里）。

**按顺序执行 notebook**：

```bash
cd "jupyter notebooks"
for nb in 01_rawdatafilter 02_gene_sequences 03_simulate_reads 04_alignment 05_label_metrics \
          06_curve_fitting 07_evaluation 08_evalue_sweep; do
    jupyter nbconvert --to notebook --execute --inplace "$nb.ipynb"
done
```

01–07 约 7 分钟（4 核）；08 读取缓存约 6 分钟，没有缓存时约 30 分钟。notebook 02 会读取 `processed data/` 里的下载缓存；如果删掉缓存，会重新联网下载，大约需要 1.5 小时。
