# outcome-audit（v0.4.1）

> **定位：初筛，不是鉴定。** 目标是把需要人工核验的论文排到前面（L2/L3），而不是查出每一个问题。
> 等级只表示人工核查的优先级，阈值尚未校准；任何发现都只说明“与文中声明的分析约定不相容”，
> 不能据此认定错误、不端或造假。当前测试结果见 `tests/cases/careful/SUMMARY.md` 与 `tests/cases/round2/SUMMARY.md`。

给 AI 初筛生物医学论文结局指标（生存结局、计数结局）用的 skill。AI 负责抽取、选择检验、解释和分级；所有数学判定由 `scripts/` 完成。只用 Python 标准库，Windows 上直接 `python` 即可运行。

## 目录

- `SKILL.md`：给 AI 的主指令（流程、SMP/SAP 优先、A/B/C 证据分层、暂定分级、措辞规则、模块状态）
- `schema/extraction.schema.json`：一篇论文的抽取格式
- `scripts/`
  - `hr_ci_check.py`：HR/CI 舍入感知检验（Wald 对称、信息量宽度界、LR 单侧界、Jensen 包络、多水平 CI、p 值一致性）
  - `risk_table_info_bound.py`：**新**，用 risk table 给 Cox 信息量的对偶上界（memo 第 8 节），仅适用于非分层 HR
  - `km_summary_check.py`：risk table、删失界、landmark 与中位数、Greenwood 下界（v0.4）
  - `count_outcome_check.py`：**v0.4 新增**，计数结局（急性加重、癫痫发作等）：均值与发生比例、精确方差上下界、中位数与零的比例、联合整数可行性、率 × 人年、Poisson 精度下界、欠离散（Tier 3，max-p）
  - `consistency_check.py`：百分比/计数、亚组求和、跨处引用
  - `baseline_table_check.py`：**新**，Table 1 算术检查 + 连续变量 Carlisle（精确 F、舍入感知）+ 分类变量"差异过大"尾
  - `rarity_tests.py`：亚组欠离散（max-p）、罕见计数
  - `design_check.py`：Schoenfeld、interim、**新** alpha spending 推出的信息比例、**新** SMP/SAP 计划 vs 实际
  - `run_audit.py`：一键运行 + 各维度 + 暂定分级 + 报告；`--variants` 对有歧义的读法取并集
  - `fetch_samples.py`：**新**，下载测试样本（对照 RCT、撤稿 RCT、Zenodo 已确认错误登记表）
  - `auto_extract.py`：**新**，从 JATS XML 用正则做抽取草稿（只用于校准）
  - `calibrate.py`：**新**，在整个样本库上跑审查，输出每项检验在各组中的基础发生率
- `references/`：分析约定对照表、审查清单（推导 / supplement + SMP / KM 外观）、roadmap
- `tests/`：用例、回归测试、两个模拟验证脚本

## 下载样本并校准（在你的电脑上运行）

```
cd outcome-audit
python scripts/fetch_samples.py --set control   --n 300 --email 你的邮箱
python scripts/fetch_samples.py --set retracted --n 200 --email 你的邮箱
python scripts/fetch_samples.py --set zenodo    --email 你的邮箱
python scripts/calibrate.py
```

样本存到 `Survival_Outcome/samples/`（含 `manifest.csv`），校准表存到 `Survival_Outcome/calibration/`。只下载开放获取全文；非开放获取的条目只保存元数据，需要手动获取。加 `--no-pdf` 只下 XML（自动检验只需要 XML）。

## 验证

- `python tests/run_tests.py`：全部回归测试（含计数结局的暴力枚举验证）
- `python tests/sim_validate_info_bound.py 400`：risk-table 信息上界在 400 次模拟中从未被违反
- `python tests/sim_validate_baseline.py 1500`：Table 1 检验在零假设下不会过度报警

## 判定方式（v0.4 起，借鉴 survival/count 方法手册）

- 判定只有三种：infeasible（不可能）、not_excluded（未排除）、cannot_determine（无法判断），不说"通过"。
- 每个 Tier A 结论注明前提：none（任何标准约定下都不可能，记 T1）、stated（依赖论文写明的约定，记 T1c）、inferred（依赖我们推断的约定，记 T1c-inferred，分级时低于 Tier 1）。
- 只允许放大可行集：舍入区间取闭区间；约定不明时对所有可能约定取并集；整数类检验用精确有理数运算；浮点结果离边界小于 1e-9 时记 cannot_determine。
- Tier B 用 max-p：在所有与印出数字一致的真实值中取最大的 p 值，保证检验水平。

## 分级

分级目前是暂定的（`calibrated: false`），表示人工复核的优先级，不代表造假概率。笔误类错误单独计数，单独出现时最多只到 Level 1。阈值要等 `calibrate.py` 在大量论文上跑出基础发生率后再定。
