# Flora 第四轮复扫整改与验证

本轮以任务 985 的报告和提交 `64b1da8` 为基准。报告记录 73.4 分、2 条高危和 28 条中危。报告列出的 30 处告警与该提交逐条核对相符。未取得上传 ZIP 原件，不能证明其余内容完全一致。以下编号按报告的规则分类，结果仅代表本地验证。是否达到高危清零和 80 分以上，须以同一平台、同一范围的复扫结果确认。

## 高危与路径穿越

| 规则和原位置 | 变更与复核依据 |
| --- | --- |
| 命令注入 1，`tests/test_ont_external.py:57` | Python 集成测试不再从环境变量选择并启动计数程序。仍会在配置 FLORA_TEST_BIN_DIR 时验证三个文件、目录链、所有者、权限和链接。真实 ONT 工具链继续运行，计数部分直接调用 Python 库。Rust 的三个 CLI 入口与新增集成测试共用同一处理函数，保留原参数解析、算法和默认值。 |
| OS 非法访问 1、路径穿越 1，`tests/compare_workflow_outputs.py:75` | 比较器在已打开的根目录中清点文件，按目录描述符逐级打开，禁止跟随中途替换的链接，并核对文件身份。链接按原文求摘要，只在树内解析。普通文件使用同一次读取的数据做校验和比较，按块比较原始字节。冻结 BAM 先流式校验并生成临时快照，再交给 pysam 解码。索引按树内文件打开，支持 BAI 和 CSI。 |
| 路径穿越 2，`scripts/generate_knee_plots.py:37` | ZIP 白名单只接受一个普通文件。先验证原始名称、路径分量、目录属性及文件类型，再按成员对象流式读取。拒绝越界名称、截断名称、链接和特殊文件。保留正常嵌套路径、纯文本及 gzip 支持。Excel 白名单也改用已检查的输入句柄。 |

**测试方式变化**　`tests/fixtures/ont_counting` 保存旧版合成 ONT 用例的 21 条带标签比对、转录本分配表和原 Rust 程序输出。Python 用例检查当次 ONT 结果与该样本的记录及转录本分配，并用本次结果计算矩阵。Rust 集成测试读取同一份样本、现场建立索引并核对三张完整表。Python 参考实现写出的 CSV 允许 CRLF 与 LF 的差异。Rust 输出与旧程序逐字节比较。测试数据仅来自固定种子的合成用例。

原先只运行 Python 测试并设置 FLORA_TEST_BIN_DIR 会执行指定目录里的程序。本版分开运行 Python 与 Rust 测试，环境变量只用于检查安装目录。对照任意已安装版本时，可直接使用下文的独立 CLI 验证方法。工作流比较器在 macOS 或 Linux 上使用 `/dev/fd` 指定已打开的索引，临时目录需能容纳单个冻结 BAM。运行过程中应保持比较目录稳定。

## URL 与第三方代码

| 原始编号 | 处理 |
| --- | --- |
| URL 2、4 | 报告的两个项目链接复用 Cargo 包的 repository 元数据。源码模式以 Python 3.11 的 tomllib 读取 Cargo.toml，嵌入版使用 Cargo 构建时提供的同一字段。验证协议、主机和仓库路径，输出 HTML 前转义。 |
| URL 9、24、25 | Excel 表格读写和测试共用 SpreadsheetML 命名空间，防止重复定义漂移。 |
| URL 1、7、21、22、23 | 保留 SVG 和 Excel 规范要求的标识符。 |
| URL 3、5、6、10、14、16、18、19、20 | 保留第三方来源、项目元数据和原始参考模板的跳转目标。 |
| URL 8、11 | 保留拒绝远程地址的反例，扩大到膝点图白名单入口。 |
| URL 12、13、15、17 | 保留安装器的固定下载位置、HTTPS 主机及重定向限制和归档摘要验证。 |
| Off-by-One 1 | Edlib 示例的 getopt 循环后检查剩余参数是否为两个，错误时提前返回。原报告定位未确认越界，保留上游源文件并建议人工复核。 |

在上轮标记 URL 的文件与新增共用定义所在文件中，包含 HTTP 或 HTTPS 字面量的源码行由 25 减至 21。此计数只反映去重情况，不能作为复扫告警数。未删除测试、厂商代码或配置，未修改扫描范围。

## 验证结果

- Rust 139 项通过。Python 主环境通过 255 项，因缺少 Scanpy 跳过 1 项，已在带 Scanpy 的独立环境补测通过，该模块共 10 项通过。
- 对照 16 个单物种及混合物种工作流，覆盖 Bonefish、minimap2、保留中间文件、流式输入、串行和并行 Glycine。842 个非日志输出中，617 个原始字节相同，包括 16 份 HTML。比较时按文件类型解压，逐项比较 Excel 内部文件，归一化工作目录、临时名称、PDF 时间和 BAM 程序头。并行轻量输出中的 4 份 FASTQ、2 份 BAM、1 份索引查询有记录顺序差异，保留重复记录后内容一致。串行结果未见顺序差异。
- 冻结清单覆盖 746 个输出和 106 个预期缺失项。新旧比较器对 42 个 BAM 的 1,385 行规范化 SAM 结果一致。5 万条合成条码的 3 种输入格式与 2 个方向均一致，样例膝点图 PNG 字节相同。
- 用编译后的三个独立 CLI 运行旧版 ONT 输入，三份输出字节相同。三个程序及 flora 的帮助文本与旧版完全相同。验证使用本机样本，未运行生产全量数据。

## 重复验证

项目环境和外部 ONT 工具准备好后，可以在仓库根目录运行以下命令。命令只在临时目录中写入测试结果，保留原始样本。

```bash
cargo build --locked
cargo test --locked
FLORA_TEST_BIN_DIR="$PWD/target/debug" python3 -m unittest discover -s tests -v
```

如需验证独立二进制，以下示例使用本次构建的固定路径。只应使用来源可信的构建产物。

```bash
set -eu
work="$(mktemp -d)"
sample=tests/fixtures/ont_counting
cp "$sample/tagged.bam" "$work/tagged.bam"
samtools index "$work/tagged.bam"
./target/debug/cluster_umis_allbam --cell_gene_max_reads 0 --output "$work/corrected.bam" "$work/tagged.bam"
./target/debug/cell_umi_gene_table --output "$work/table.tsv" --gene-expression-output "$work/gene_matrix.tsv" "$work/corrected.bam"
./target/debug/isoform_expression --output "$work/tx_matrix.tsv" "$work/corrected.bam" "$sample/tx.tsv"
for name in table.tsv gene_matrix.tsv tx_matrix.tsv
do
  cmp "$sample/$name" "$work/$name"
done
```
