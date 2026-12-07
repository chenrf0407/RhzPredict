# RhzPredict

RhzPredict 使用 XGBoost 模型，根据长雄野生稻（*Oryza longistaminata*）T2T 参考基因组坐标下的 SNP 基因型预测地下茎发生。

## 克隆与安装

需要 Python 3.10 或更高版本。从 GitHub 克隆仓库后，进入项目根目录并安装：

```bash
git clone https://github.com/chenrf0407/RhzPredict.git
cd RhzPredict
python -m pip install .
```

安装时会自动配置 NumPy 和 XGBoost 依赖。安装后检查命令：

```bash
rhzpredict --help
```

也可以只安装依赖，从项目根目录通过 Python 模块运行：

```bash
python -m pip install -r requirements.txt
python -m rhzpredict --help
```

## 使用

```bash
rhzpredict -i input.vcf.gz -o predictions.tsv
```

也可使用 Python 模块入口：

```bash
python -m rhzpredict -i input.vcf.gz -o predictions.tsv
```

Windows PowerShell 示例：

```powershell
python -m rhzpredict -i "D:\data\samples.vcf.gz" -o "D:\results\predictions.tsv"
```

Linux 示例：

```bash
rhzpredict -i samples.vcf.gz -o predictions.tsv
```

## 输入要求

- 支持未压缩 `.vcf` 和 gzip/bgzip 压缩的 `.vcf.gz`。
- 支持单样本和多样本 VCF，样本名必须唯一。
- 坐标必须与长雄野生稻 T2T 参考基因组一致；不执行其他参考基因组的坐标转换。
- 染色体 `1`–`12` 可写成 `1`、`01`、`chr1` 或 `Chr01`。
- 当前要求目标记录为双等位 SNP；多等位、重复目标位置、非 SNP 等位基因及无法解析的 GT 会报错。
- 当前按 VCF 中 ALT 等位基因数量编码：`0/0 = 0`，杂合 `= 1`，`1/1 = 2`。程序不会自动进行训练 A1/A2 方向翻转。
- 未覆盖位点、缺失 GT 或不完整 GT 使用训练矩阵中的缺失值 `-1`，不进行均值填充或额外 imputation。

## 输出

输出为制表符分隔的 TSV，每个 VCF 样本一行：

| 字段 | 含义 |
|---|---|
| `sample_id` | VCF 样本名 |
| `prob_rhizome_present` | 预测为 rhizome-present 的概率 |
| `predicted_label` | `rhizome-present` 或 `rhizome-absent` |
| `predicted_class` | 1 = rhizome-present，0 = rhizome-absent |
| `threshold` | 分类阈值，当前为 0.5 |
| `target_loci_detected` | VCF 中检测到的目标位点数 |
| `matched_sites` | 该样本具有有效 GT 的目标位点数 |
| `missing_sites` | 缺失或未覆盖的目标位点数 |
| `missing_rate` | 缺失位点数 / 模型特征总数 |
| `qc_status` | 目标位点完整性提示：`QC_PASS`、`QC_WARN` 或 `QC_FAIL` |

`QC_WARN` 表示缺失率超过 10%，`QC_FAIL` 表示缺失率超过 50% 或没有有效 GT。

## 测试

仓库自带 `tests/data/test.vcf.gz` 示例数据，包含 10 个样本和全部 4446 个目标位点。运行：

```bash
python -m unittest discover -s tests -v
```

测试覆盖 VCF 解析、位点匹配、模型预测和 TSV 输出。也可使用该示例直接运行：

```bash
rhzpredict -i tests/data/test.vcf.gz -o predictions.tsv
```

更多说明见 [tests/README.md](tests/README.md)。

## 引用与变更

- 软件引用信息见 [CITATION.cff](CITATION.cff)。
- 版本变更见 [CHANGELOG.md](CHANGELOG.md)。
