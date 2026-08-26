# Strain2bLong（`strain2blong` 整合 pipeline）

> 代码仓库。对应的论文/分析数据/模拟数据/结果在同级目录 `Strain2bLong-paper/` 中。

长读长宏基因组**株级 profiling** 整合流程。把三个已有 Rust 工具串成一条
"tag 提取 → 物种闸门 → 株级 deconvolution" 的两层 pipeline（对应提案文档
`Strain2bTGT_proposal.md` 的 **Phase 1 原型**；`sv` 子命令是 **Phase-3 的实验性原型**）。

本仓库只包含编排代码（Python 3.9+，仅用标准库），**不修改**三个 Rust 仓库。

## 架构（两层串联）

```
长 reads (fastq[.gz])
  │  meta2bmap extract -e all        # Layer-0：样品 tag 提取（16 酶 multi-enzyme = TGT 提取）
  ▼
Layer-1  meta2bmap profile vs 参考 panel .syldb
  │     → 检出的物种 + coverage-adjusted ANI + eff_cov
  │     → 物种闸门（先按物种聚合基因组行：ANI 取行 max、eff_cov 取行 max，
  │       再判 ANI ≥ min-ani 且 eff_cov ≥ min-eff-coverage；聚合明细落盘 run_report.json）
  │     → ANI 不足 → 标记 novel/unresolved；覆盖不足 → low_coverage；均不进 Layer-2
  ▼
Layer-2  strain2bscan multi-profile（只对通过闸门的物种的 cluster DB）
  │     → 株级（cluster 级）丰度
  ▼
统一输出：profile_species.tsv / profile_strains.tsv / run_report.json
```

外部工具（二进制路径在配置文件中指定，不硬编码、不假定存在）：

| 工具 | 角色 |
|---|---|
| [Meta2bMap](https://github.com/HuangShiLab/Meta2bMap)（原 meta2bseek） | Layer-0/1：Type-IIB tag 提取（`extract`）、物种级丰度 + coverage-adjusted ANI（`profile`） |
| [Strain2bScan](https://github.com/HuangShiLab/Strain2bScan) | Layer-2：种内聚类建库（`cluster`）、多物种株级定量（`multi-profile`） |
| [Syn2bANI](https://github.com/HuangShiLab/Syn2bANI) | TGT（tag+位置+链+cluster_id+uniqueness）概念来源；`sv` 原型是其 `struct` 思路的轻量 Python 复刻 |

## 安装

```bash
# 1) 分别构建三个 Rust 工具（cargo build --release），得到各自 target/release/ 下的二进制
# 2) 配置二进制路径
cp strain2blong/config.example.toml strain2blong/config.toml
#    编辑 [binaries] 段填入三个二进制的实际路径（或用 --config 指定别的配置文件）

# 3) 直接使用（无第三方依赖，Python ≥ 3.9）
cd /path/to/Strain2bLong
python3 -m strain2blong --help
```

## 快速开始

```bash
# 建库：参考 panel .syldb + 每物种 cluster DB + db_manifest.json
python3 -m strain2blong build \
  --genomes refs/ --out db/ \
  --species-map species_map.tsv \   # 可选：两列 TSV 基因组名→物种；缺省每个基因组自成物种
  --threads 8

# 两层 profiling
python3 -m strain2blong profile \
  --db db/ --reads sample.fq.gz --out out/ \
  --min-ani 95 --min-eff-coverage 0.1 \
  --mismatch 0 --min-species-markers 200

# 评估（MSA1002 / MSA1003 两种 truth 格式自动识别；--db 提供 ATCC→物种/cluster 映射）
python3 -m strain2blong evaluate \
  --pred out/profile_strains.tsv \
  --truth Ground_truth/MSA1003_ground_truth.txt \
  --db db/ --out eval.json

# [实验性 Phase-3 原型] SV 候选检测
python3 -m strain2blong sv --reads sample.fq --ref ref.fna --out sv.tsv

# PacBio CLR 高错误率样本：容错 Layer-1 + 容错 Layer-2（纯 Python 原型，
# 不调用 meta2bmap/strain2bscan；默认 ONT/HiFi 通路不受影响）
python3 -m strain2blong profile \
  --db db/ --reads sample.clr.fq.gz --out out/ \
  --layer1 clr --layer2 clr
```

`--layer1 clr`（V4）：容错位点 + 12bp 种子召回 + banded edit≤6 验证的容错
tag 匹配替代 meta2bmap 精确匹配，做物种级检测与 ANI 闸门。
`--layer2 clr`（V5）：复刻 strain2bscan multi-profile 的 unique-marker
support/depth 语义（Python 实现），匹配同样走 S3 容错，让 CLR reads 能贡献
per-cluster support；两者同用时共用同一次 reads 计数扫描。
缺省（不透出）= meta2bmap + strain2bscan，行为与 V1–V3 完全一致。

## 输出格式

### `profile_species.tsv`（Layer-1）

每个检出基因组一行，附物种级闸门结论：

`species  genome_id  ani  eff_cov  tax_abund_pct  seq_abund_pct  common_tags  total_tags  species_best_ani  species_best_eff_cov  gate_status  gate_reasons`

`gate_status` ∈ `pass` / `novel_or_unresolved`（ANI 不足）/ `low_coverage`（eff_cov 不足）/ `no_cluster_db`（基因组不在 manifest 中）。

### `profile_strains.tsv`（Layer-2）

strain2bscan multi-profile 原始列 + 闸门信息：

`species  cluster  abundance  coverage  support  depth  global_abundance  sample_fraction  n_markers  layer1_best_ani  layer1_best_eff_cov  gate_status`

丰度列口径（详见 Strain2bScan README）：`abundance` 种内归一（主指标）；
`global_abundance` 跨物种细胞丰度（**ATCC MSA truth 用这列比较**，evaluate 默认）；
`sample_fraction` 占全部 tag 观测的 DNA 份额。

### `run_report.json`

每步的命令、返回码、耗时；闸门参数；**逐物种的闸门决策**（通过/拦下及原因，
含每个基因组的 ANI/eff_cov 明细与物种级聚合明细 `aggregation`）；进入 Layer-2 的
物种列表；**逐物种的 Layer-2 结局**（`layer2.species_status`：`called` /
`resolved_no_call`（过闸但无 cluster 过内部阈值，附 markers/depth）/
`detected_not_resolvable` / `unknown`——解析自 multi-profile stdout，非稳定 API）。

Layer-2 的 multi-profile 过滤旋钮可经 `profile --l2-min-consistency /
--l2-trace-floor / --l2-trace-gap / --l2-min-abundance /
--l2-min-global-abundance / --l2-min-species-detect` 透出
（缺省不透出 = strain2bscan 自身默认；也可写在配置 `[strain2bscan]` 段）。
注意这些旋钮只作用于已出 cluster 调用的下游过滤，对 "no cluster above
threshold" 的内部硬闸无效。

### `eval.json`

`species_level` 与 `strain_level`（有 cluster 映射时）各一组：
precision/recall/F1（presence 阈值 `--present`）、Bray-Curtis、L1、L2、AUPR
（以预测丰度为打分、truth presence 为标签的 PR 曲线下面积）；
以及未能映射的 truth ID 列表。

truth 格式自动识别：

- **MSA1002**：首列 ATCC ID + `base_counts/tax_abd/seq_abd`，默认取 `tax_abd`
  （ATCC 混合标准是 taxonomic abundance，对应 `global_abundance`），可用
  `--truth-column seq_abd` 切换；
- **MSA1003**：两列 `genome ID <TAB> 相对丰度`。

ATCC ID → 物种/cluster 的映射来自 build 时写入 manifest 的基因组名（需含
ATCC 编号）和 strain2bscan 的 `.members.tsv`。

### `sv.tsv`（Phase-3 原型）

`read_id  ref  ref_start  ref_end  sv_type  n_support_anchors  read_pos1  read_pos2  delta_read  delta_ref`

`sv_type` ∈ `deletion_candidate` / `insertion_candidate` / `inversion_candidate`。
已知简化：仅 BcgI、精确匹配不容错、参考中多拷贝 tag 弃用、按相邻锚点对报告不做聚类。
参数：`--gap-factor`（间距拉长倍数，默认 2.0）、`--min-sv-len`（默认 50 bp）、
`--min-anchors`（每 read 最少锚点，默认 3）。

## 与提案文档的对应关系

| 提案阶段 | 本包对应 |
|---|---|
| Phase 0.1 TGT 格式 | 复用 meta2bmap `.syldb/.sylsp`（自描述、含酶集与 tag 长度）作为 TGT 载体，未新造格式 |
| Phase 1.1 参考 TGT 构建 | `strain2blong build`（extract + cluster + manifest） |
| Phase 1.2 样品 TGT 提取 | `profile` 的 Layer-0（`meta2bmap extract -e all`） |
| Phase 1.3/1.4 接口适配与一致性 | 两层编排 + `evaluate`（MSA1002/1003 truth） |
| Phase 2 gate 重标定 | `--min-ani/--min-eff-coverage/--min-shared-tags/--gscore-threshold/--min-species-markers` 全部可调，决策落盘 run_report.json |
| Phase 3.2 SV-aware | `strain2blong sv`（Python 原型，验证锚点间距/方向判定的可行性） |

## 测试

```bash
cd /path/to/Strain2bLong
python3 -m unittest discover -s strain2blong/tests -v   # 53 个单元测试
```

测试不依赖真实二进制：外部命令输出用 mock fixture（meta2bmap 表格、
multi-profile TSV、members TSV），SV 用合成序列，runner 用 `/bin/sh`。
# Strain2bLong
