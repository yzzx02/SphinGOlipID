# SphinGOlipID 桌面使用说明

运行 `sphingolipid-gui`，或在项目环境中运行 `python -m sphingolipid_toolkit.gui`。
桌面两种模式共用SphinGOlipID v1.0.0 鉴定引擎。非靶向模式使用 R/XCMS centWave。安装要求见 [README](../README.md)。

## 靶向列表模式（拟靶向 · 免 XCMS）

在 **Analysis Setup** 切换到靶向列表模式，选择 mzML、一个或多个 CSV/XLSX 或一个靶向表文件夹，再选择输出 XLSX。设置离子极性和靶标 RT 容差（默认 ±0.50 min）；表内边界优先。**Merge duplicate targets** 合并中心、边界、分子式和定量值相同的记录，保存原表文件、行号与碰撞能量。

含同极性 MS1 时，峰顶和积分面积来自窗口内实测 EIC。纯 MS2 文件可查看采集谱和匹配离子，左侧提示无 MS1；表中 Area 和 Abund 可用于定量，缺值留空。ECN 对无峰顶的靶向记录使用实测 MS2 采集 RT，导出记录 RT 来源。与工作簿一起保存相邻的碎片证据文件。

## 非靶向导入与鉴定

1. 在 **Analysis Setup** 中选择一个或多个包含质心化 MS1/MS2 数据的 `.mzML` 文件，再选择输出 `.xlsx`。XCMS 对每个文件独立提峰，无需目标表。
2. 选择正或负离子模式，核对鉴定和提峰参数。碎片容差可切换 ppm 或 Da，两种单位各自记住所填的值。**Restore Defaults** 同时还原模式、容差和 XCMS 选项。
3. 点击 **Run Analysis**。窗口底部显示当前阶段和耗时，结果页显示运行日志。运行期间锁定输入和鉴定参数。

| 参数 | 桌面默认值 |
| --- | --- |
| 离子模式 | 正模式 |
| MS1 容差及 centWave ROI 容差 | 10 ppm |
| MS2 碎片容差 | 20 ppm，切换至 Da 时初值为 0.3 Da |
| 最低 MS2 总分 | 50 / 100 |
| 每峰候选 Top-N | 1，保留引擎的同位次和碎片数排序规则 |
| 峰宽 | 5–60 秒 |
| 噪声、信噪比 | 1000、3 |

**Keep XCMS peak tables** 将原始 XCMS 峰表、运行信息和测量峰表保存到输出旁的 `<结果文件名>_xcms` 目录。旧绝对碎片强度、最少碎片数和 0–1 覆盖分数参数已经停用。

质子化 GM3 的 HG 池包括 Z₀、Z₁ 和 m/z 292.1027、274.0921。四条中匹配任意两个独立峰即可通过 HG 门控。辅助离子归入 Other，实测峰强度高于原谱基峰的 0.5% 时计分。GM2 和二价 GM3 按各加合物的核心碎片证据判定。报告链组成还需匹配相应长链碱基的脱水离子，强度至少为原谱基峰的 1%。

## 查看和导出

完成后自动打开 `annotations`。也可用 **Open Results** 导入 `.xlsx`，再通过工作表下拉框切换页。表头支持排序，搜索和分数筛选作用于当前整张工作表。每页最多显示 500 行，点击任意行可查看详情。

| 工作表 | 内容 |
| --- | --- |
| `annotations` | 每个局部峰选出的最佳采集谱与其候选 |
| `features` | XCMS 检出的所有局部峰、实测峰顶、峰面积和鉴定状态 |
| `spectrum_matches` | 每张通过鉴定的采集谱及候选 |
| `spectrum_audit` | MS2 与局部峰的关联状态，包括未检测到局部峰的情况 |
| `parameters` | 本次鉴定和提峰参数、引擎版本、库来源 |
| `input_files` | 输入路径、文件大小以及实际 R 和 XCMS 版本 |

表中的峰顶 RT 指实测 MS1 峰顶，MS2 RT 指采集碎片谱的时间。选中带实测峰和原始扫描记录的候选，点击 **Review Peak & Spectrum** 可打开 EIC 和 MS2。原始 mzML 已迁移时，界面会提示重新定位文件。

**MS1** 显示 m/z 提取窗口和 RT 积分区间，并在区间内给曲线下方填色。**MS2** 显示采集 RT、高亮匹配峰，并标注代表峰的实测 m/z。匹配离子表的 **Pool** 列显示碎片归属，例如 LCB-H2O 显示为 LCB。上方 **Pool scores** 显示各池的实际得分。

**Save Results As** 保留整份工作簿和引用的 `ms2-evidence-*.json.gz` 文件。筛选、排序及翻页只影响预览。失败的重跑保留已打开的上次结果，结果页会标明其来源。

## ECN 复核与样本峰面积导出

1. 在结果页打开 **ECN Review & Export**。可直接导出，也可先设置 RT 窗口（默认 ±0.20 min），再点击 **Run ECN**。在 **Series** 中选择拟合系列，查看实测 RT、拟合 RT、偏差和判定。
2. ECN 在每个样本、极性和加合物内使用 Top1 训练。双链系列固定亚类、LCB 和酰基羟基化状态，单链碱基系列固定亚类和羟基态。每个不饱和度至少需要三个不同碳数。IOLS 和 RANSAC 的候选曲线须满足 R² ≥ 0.99，并在拟合范围内随碳数递增。
   只有一至两个碳数时，IUP 使用同家族其他不饱和度的合格曲线，仅在其碳数范围内比较出峰次序。与参照曲线比较、检查双点系列的 RT 倒挂时，均允许最多 0.10 min 的偏差（含边界）。无覆盖曲线和未通过 IUP 的记录统一显示为 **Unmodeled**。**Exclude ECN/IUP failures** 排除明确超窗或未通过 IUP 的记录。**Verified only** 只导出 **ECN Verified** 或 **IUP Verified**。
3. 点击 **Export Annotation Table**。新 Excel 的 `identification_table` 每份样本有一列 XCMS 积分峰面积。`samples` 对应列名和样本路径，`area_sources` 追溯到原鉴定行和 XCMS 峰，`ecn_review` 和 `ecn_models` 记录复核和拟合。原始结果及引用的碎片证据也随表保存。

同一行的跨样本面积来自同名、同极性、同加合离子和同报告层级的实测峰，要求每份样本各一个匹配峰，峰顶 RT 跨度不超过 0.20 min，m/z 跨度符合原 MS1 容差。遇到同一样本的重复峰或超出容差时，分别列出各个实测峰。缺失峰面积留空，实测 0 仍显示为 0。

主表与 `ecn_review` 先列出 **ECN Verified** 和 **IUP Verified**，随后是 **Outside window**，最后是 **Unmodeled**，各段内保留原顺序。合并行的判定、拟合参数和偏差属于 `representative_sample`，各样本的独立判定见 `ecn_review`。ΔRT 为实测减预测，δRT 为该差值占预测 RT 的百分数。IUP 和其他未独立拟合的条目在 **Fit Type** 中显示 **Unmodeled**，方程、R²、预测 RT 和偏差留空。

多羟基脂肪酰链的历史后缀 `(dOH)` 和 `(tOH)` 在导出和分组时分别写为 `;O2` 和 `;O3`。例如 `Cer(t18:1/29:0)(dOH)` 归入 `Cer(t18:1/x:y;O2)` 系列。
