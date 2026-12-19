# 单物种 ONT 的 Nextflow 运行与续跑

适用范围为私有源码、单机、单样本。一个样本可以包含多个 FASTQ 分片。默认用 Bonefish 做基因组比对，按染色体执行 ONT 组装和指派，最后生成带标签的 BAM、基因与转录本矩阵、RNA 聚类、QC、HTML 和 Excel。保留原有命令。混合物种、legacy 后端、批量样本调度及集群发行仍用原有方案。

## 准备一次

1. 按 [开发构建说明](../README_zh-CN.md) 激活 Flora 的 Python 3.11 环境并设置 libclang。确认 `python3`、`samtools`、`minimap2`、`gffread` 和 `gffcompare` 在 PATH 中。
2. 启动端安装 [Nextflow](https://docs.seqera.io/nextflow/install) 和兼容的 Java。验证用 Nextflow 25.10.4 和 Java 21。在该版本下，如果源码路径中有中文，严格解析器可能报 `Invalid include source`。可用默认解析器或把源码放在纯英文路径下。
3. 在仓库根目录编译所有 Rust 程序并安装固定版本的工具。仅有发行包中的单个 `flora` 程序无法运行此源码入口。

```bash
export PYTHON_BIN="$(command -v python3)"
cargo build --release --locked --bins
./target/release/flora setup-tools
nextflow -version
nextflow run main.nf --help
```

如果已有 Bonefish 0.5.0 和 StringTie 2.2.2，可通过 `FLORA_TOOLS_DIR` 指定工具根目录，或在运行命令中传 `--bonefish_bin` 和 `--stringtie_bin`。优先使用和旧流程一致的 StringTie same-start 构建。默认启用 indexed 查找。

## 启动及恢复

每个样本使用独立的启动目录、工作目录和结果目录。以下命令在仓库根目录开始执行。把输入路径及线程数换成实际值。参考目录包含 `genome.fa`、`genes.bed` 和 `genes.gtf`。

```bash
flora_src="$PWD"
run_dir=/data/runs/sample01
mkdir -p "$run_dir"
cd "$run_dir"

nextflow run "$flora_src/main.nf" \
    --fastq_dir /data/fastq/sample01 \
    --barcode_list_10bp "$flora_src/BC_1536.txt" \
    --ref_dir /data/reference \
    --sample_id sample01 --exp_cells 7500 \
    --threads 32 --glycine_threads 32 --cluster_threads 16 \
    --ont_jobs 1 --mode light --ont_mode chromosome --ont_writeback stream \
    --ont_temp_dir /scratch/flora/sample01 \
    --outdir "$run_dir/results" \
    -w "$run_dir/work" -with-trace -resume
```

首次运行可以带 `-resume`。中断后在原启动目录重复相同命令。若在同一目录运行过其他流程，可先用 `nextflow log` 确认会话，再把最后的参数改成 `-resume <session-id>`。检查 trace 中的 `CACHED`、`COMPLETED` 和 `FAILED`。发生异常时，打开 Nextflow 打印的任务目录查看 `.command.sh`、`.command.log` 和 `.exitcode`。

**必须保留启动目录下的 `.nextflow/` 和 `-w` 指定的工作区。** [缓存机制](https://docs.seqera.io/nextflow/cache-and-resume) 复用成功且输出仍在的任务。进行到一半的任务会重新执行。不能直接从旧版 Bash 已经写出的任意中间目录接续。

## 选择恢复粒度

| 选项 | 作用与代价 |
|---|---|
| `--mode light`（默认） | 条形码提取、细胞分配、剪切与基因组比对在同一任务里用 FIFO 连接，避免写出 cDNA。比对失败时这一组一起重做。 |
| `--mode checkpoint` | 缓存压缩 cDNA FASTQ，分开执行 ANALYZE 和 ALIGN。适合常调整比对器或比对中断的情况。指定 Bonefish 和 `--genome_mmi` 时自动选用，避免多分片索引重新读取管道。 |
| `--ont_mode chromosome`（默认） | 每条有注释且有映射的染色体独立执行。缓存已完成分片，汇总时按 GTF 原编号拼接转录组并检查分片、参数和文件摘要。 |
| `--ont_writeback stream`（染色体模式默认） | 在染色体任务中按原始比对顺序导出特征。汇总时顺序匹配并分桶检查重复 ID，省去重建每条染色体的特征索引。 |
| `--ont_writeback sqlite` | 保留旧的按 read ID 建索引及查表方式，供结果核对或回退。 |
| `--ont_mode stage` | 将全部染色体和 GN/TX 回填放在一个 ONT 任务内。中断后重做整个 ONT 阶段，适合空间紧张或基线对照。 |
| `--ont_inline_cb_ur` | 在回填时从 read 标签表查找 CB/UR，跳过单独的 CB/UR BAM，减少打标内存和工作区占用。临时盘需要容纳 SQLite 索引。 |

染色体任务使用原始编号，trace 中的 `ONT_CHROMOSOME (0)` 表示第一个注释序号，未必是 chr1。实际对应关系见 ONT_PREPARE 工作目录的 `plan/manifest.json`。无转录本的合法分片也有完成记录。汇总按原始 BAM 顺序写回，执行跨染色体重复 read ID 检查。临时 SQLite 不作为恢复文件。

整阶段模式使用 `sqlite`，不能与 `--ont_writeback stream` 组合。单独调用 Python 的 `chromosome` 和 `gather` 子命令时，二者均需指定 `--writeback stream` 才启用新路径。两种格式的 `features.tsv.gz` 同名，完成记录中的格式标记会阻止混用。

| 运行中发生的变化 | 恢复时预期行为 |
|---|---|
| 一条染色体失败，或某分片必需文件丢失 | 保留完整分片，重做失败或缺文件的分片和依赖它的后续任务。 |
| 汇总失败 | 复用所有完整分片，重做 ONT_GATHER 和下游。 |
| 仅切换 `--ont_writeback` | 复用比对和 ONT_PREPARE，重算分片、汇总和相关下游。 |
| UMI 聚类失败 | 复用 ONT 和上游。 |
| 仅报告失败 | 复用已完成的计算和 QC，重新生成报告。 |
| 修改 `--stringtie_opts` | 重新执行 ONT 及相关下游，复用已完成的基因组比对。 |
| 输入数据、参考或程序变更 | 由任务输入决定是否重新执行。外部程序、脚本和模板按任务记录内容摘要。重新编译内嵌资源的 Flora 程序也可能使上游失效。 |

## 回填顺序和临时盘

染色体任务在生成转录组比对输入时记录主比对顺序。用同一次 MAPQ 查询取回位置编号，按编号写入基因和转录本结果。没有重比对命中的 read 也保留占位行。汇总按 BAM 的染色体顺序打开对应的压缩表，每次只打开一个。未注释的 contig 或无转录本的分片按原规则输出未指派。预打标 BAM 可以跳过没有有效 CB/UR 的 read，但保留记录必须是原 BAM 的有序子集。对于有转录本的分片，无法匹配下一个 read 时任务会失败，以免写入错误标签。

两种模式都只对最终保留的已映射主比对判重。流式模式将完整 read ID 和输入序号写入 256 个临时桶，按桶逐个核对。哈希只决定分桶，重复判断比较完整 ID。超过 100 万条记录或 64 MiB 的单桶改用临时 SQLite，核对后即释放该桶文件。跨桶重复报错按第二次出现的先后顺序选择。通过全局检查后才会发布 BAM、索引和两张指派表，失败时不要复用未完成的临时文件。

按每个 ID 36 字节估计，1 亿条保留主比对的判重分桶约需 4.6 GB 临时盘，另计染色体索引、可能的超限桶数据库、输出和可选的 CB/UR 索引。64 MiB 是单桶文件的切换阈值，内存中的集合有额外开销。用 `--ont_temp_dir` 指向空间充足的本地盘。

要做对照，可保持样本、参考、CPU 和 `--ont_jobs` 一致，分别使用 `--ont_writeback stream` 和 `--ont_writeback sqlite`，为两次运行设置不同的 `--outdir` 和 trace 文件。比较染色体任务及汇总的总用时。日志 `logs/04_gene.log` 中的 `validate_primary_ids`、`batched_feature_lookup`、可选的 `batched_read_tag_lookup` 都包含在 `tagged_assignment_output` 内，不能重复相加。旧版的 `batched_feature_lookup` 包含判重时间。

## 输入、参数和资源

- `--fastq_dir` 非递归读取 `.fq.gz` 和 `.fastq.gz`。也可选 `--fastq FILE`，或在 Nextflow 参数 JSON 中给 `fastq` 传路径列表。各文件名须唯一。多文件交由 Glycine 自然排序、按序合并、汇总统计，随后在全样本范围内选择白名单并分配细胞。
- 已有全长 FASTQ 可改用 `--full_length_fastq FILE`。三种输入方式只选一种。输入未压缩时会先创建缓存的 gzip。此入口遵循跳过 Glycine 的 QC 口径，原始 reads 数按全长输入计算。若需要原始测序 reads 分母，使用原始 FASTQ 入口和 `-resume`，让 QC、Excel 和 HTML 继续使用 Glycine 统计。
- 参考及比对可设置 `--isoform_gtf`、`--genome_aligner minimap2`、`--genome_mmi`、`--gene_assign_mapq` 和 `--stringtie_opts='-c 2'`。请确保 MMI 与 FASTA 一致。参考 FASTA 应为未压缩文件。工作流使用任务私有索引。
- `--threads` 为上游任务的 CPU 预算。流式模式在条形码提取、比对和排序间分配线程。`--glycine_jobs` 默认为 10，共享 `--glycine_threads`。`--ont_jobs` 默认为 1，在染色体模式同时最多调度此数量的任务，每个任务分配 `floor(cluster_threads / ont_jobs)` 个 CPU。整阶段模式保留原有 ONT 内部调度。工具会有额外的 I/O 和辅助线程。并发越高，共享 BAM 读取、内存与临时盘压力越大。不同任务可同时执行，限制整机并发可在运行目录的 `nextflow.config` 设置 `executor.cpus`。
- 常用选项还有 `--min_len`、`--umi_len`、`--exp_cells`、`--pair_min`、`--min_q`、`--max_ed`、`--ref_interval`、`--cell_gene_max_reads`。全部参数及默认值见 [resolve.py](../nextflow/resolve.py)。双横线参数使用下划线，未知参数会在运行前报错。
- 默认缓存按文件路径、大小和修改时间识别数据。不要原地替换输入并保留旧时间戳，也不要修改 `work/` 中的文件。若确认缓存损坏，移开对应任务目录后再恢复，保留其他任务。若更改了参考、工具链或环境且无法判断哪些结果可复用，使用新会话。

## 磁盘与结果

`--ont_temp_dir` 用于上游的大型读表、排序暂存、ONT 临时文件和索引。保证可写，优先使用本地高速盘。正常退出后临时目录自动清理。系统强制终止可能留下临时文件。

`work/` 持久保存任务结果，包括压缩的 read 分配表、read 标签、比对 BAM 和各阶段 BAM、染色体分片。轻量模式仍会比原先完成即删除中间文件的 Bash 流程保留更多数据。先用一个代表性样本检查 `du -sh work results` 和运行期间的磁盘峰值，再扩大并发。

`results/` 中保存独立副本，下游直接使用工作区的声明输出。结果按任务陆续发布，同名结果会更新。以 Nextflow 成功退出为准，失败时目录可能仅有部分新结果。不要让多个样本共用一个输出目录。核对 HTML、Excel、矩阵与 BAM 后，再决定是否清理工作区，清理后会失去对应的续跑能力。

## 回归测试

在已编译、安装工具并激活依赖的仓库根目录运行。设置 `FLORA_BASELINE_BIN` 可指定独立的原版 0.1.5 程序。未设置时使用当前编译的原命令入口。

```bash
FLORA_TEST_NEXTFLOW=1 python3 -m unittest discover -s tests -p test_nextflow.py -v
python3 -m unittest discover -s tests -p 'test_nf_*.py' -v
python3 -m unittest discover -s tests -p 'test_ont_*.py' -v
```

端到端测试用两个 FASTQ、两条染色体、48 条合成 reads，验证阶段模式、两种回填方式、指定分片失败、汇总失败、UMI 和报告失败、重复续跑、删除分片文件、参数变更、独立比对和 inline 模式。核对细胞映射、解码 BAM 与标签、索引、基因和异构体计数、四套 MEX、转录组、QC、HTML 内容及 Excel 工作表。正式处理大样本前仍需在目标服务器对同一代表性数据做一次旧版和新版对照。
