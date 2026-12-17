# 从 NHEFS 到 `nhefscausal`：把「戒烟与 10 年体重变化」做成一套可复用的因果推断 R 包

> 项目地址：`github.com/renguangxi202-glitch/nhefs-smoking-cessation-causal`  
> 包名：`nhefscausal` ｜ 文档：pkgdown 站点 ｜ 数据：NHEFS 公开队列（n = 1,629，分析队列 n = 1,566）

NHEFS 大概是流行病学与因果推断教学里被跑得最多的数据集之一：1971 年基线、1982 年随访，问「戒烟对 10 年体重变化的影响」。也正因为被跑得太多，它很容易变成一份「换个人再跑一遍 IPTW」的作业。

我不想把它写成作业。这个仓库现在是一个可安装的 R 包：同一份数据、同一个目标试验、同一套协变量，比较 **9 个估计量**（从 naive 到 TMLE、交叉拟合 DML），把诊断、bootstrap、IPCW、E-value、探索性亚组和**定量偏倚分析**放在同一条可复现流水线里；16 张结果表、6 张图、42 项输出完整性检查，加上 `testthat` 单元测试和 3 条 GitHub Actions 工作流。

这篇文章不讲「今天又跑了几个模型」，而是想把我做这套东西时反复确认的几个方法学问题写清楚：**这些估计量各自在估计什么、公式落到代码里容易错在哪、结果之间不一致时该怎么解释、以及为什么我把「偏倚分析」和「E-value」同时放进了主仓库。**

---

## 1. 目标试验模拟不是「加协变量跑回归」

先把问题写成目标试验：

| 组成部分 | 设定 |
|---|---|
| 目标人群 | 1971 年基线时 25–74 岁的 NHEFS 成年吸烟者 |
| 分析队列 | 1982 年体重可观测、基线混杂完整者 1,566 人（戒烟 403，继续吸烟 1,163） |
| 治疗策略 | 1971–1982 年间戒烟（`qsmk = 1`） vs. 继续吸烟（`qsmk = 0`） |
| 时间零点 / 随访 | 1971 基线，随访 10 年到 1982 |
| 结局 | 10 年体重变化（kg，`wt82_71`） |
| 估计目标 | ATE：所有人都戒烟 vs. 所有人都继续吸烟，10 年体重变化的平均差 |
| 关键假设 | 一致性、给定已测基线混杂的可交换性、正性/重叠、无信息测量误差 |

有一个限制必须在开头说清楚：`qsmk` 只记录了「1971 到 1982 年间是否戒烟」，没有戒烟日期、没有复吸信息。所以这不是「在某个精确时间点戒烟」的试验，而是「在这 10 年窗口内戒烟 vs. 继续吸烟」的对比。很多教程直接把它当作「戒烟 10 年的效应」来讲，这个口径我不太认同。

混杂集沿用 Hernán & Robins 的 NHEFS 设定：性别、种族、年龄（含二次项）、教育（5 类）、每日吸烟支数（含二次项）、吸烟年数（含二次项）、休闲运动（3 类）、日常活动（3 类）、1971 年体重（含二次项）。倾向性评分和主结局模型共 18 个模型自由度。

---

## 2. 九种估计量：它们不是九个「结果」，而是九个假设集合

主结果表（`outputs/tables/estimator_results.csv`）：

| 估计量 | 估计值（kg） | 95% CI | 备注 |
|---|---:|---:|---|
| Naive | 2.54 | 1.64–3.54 | 未校正均值差 |
| OLS | 3.46 | 2.57–4.46 | 常数效应线性模型 |
| IPTW-HT | 3.42 | 2.53–4.52 | Horvitz–Thompson 权重 |
| 稳定化 IPTW | 3.44 | 2.54–4.54 | 归一化稳定权重，均值 ≈ 1 |
| 截尾 IPTW | 3.46 | 2.61–4.52 | 1%/99% 截尾，32 人被截尾 |
| g-computation | 3.51 | 2.65–4.57 | 含治疗交互的结局模型 |
| **AIPW（主）** | **3.45** | **2.58–4.49** | 双稳健 |
| TMLE | 3.44 | 2.57–4.49 | 高斯线性波动；IF SE 0.487，IF CI 2.49–4.40 |
| 交叉拟合 DML | 3.22 | 1.97–4.47 | 随机森林 nuisance，影响函数 SE 0.638 |

先看结论：

1. **未校正的 2.54 kg 被混杂压低了。** 戒烟者基线更年长、男性和白人比例更高、每日吸烟更少但烟龄更长、基线体重略高；不校正这些差异，组间比较不是同一个因果对比。
2. **参数类估计量集中在 3.44–3.51 kg。** OLS、IPTW、g-computation、AIPW、TMLE 在同一个协变量集下互相印证；AIPW 与 TMLE 在三位小数上几乎重合（3.4451 vs. 3.4449）。
3. **随机森林 DML 略低（3.22 kg）且区间更宽。** 这不是「DML 推翻了结论」，而是非参数 nuisance 在小样本（n = 1,566，其中 403 个处理）下的方差代价。所有方法的 95% CI 都明显高于 0。

### 2.1 权重与双稳健：别把「归一化稳定 IPTW」当默认正确

仓库里我特意把 5 种加权/双重稳健估计量分开算：

- Horvitz–Thompson：$\frac{1}{n}\sum_i \left(A_iY_i/e_i - (1-A_i)Y_i/(1-e_i)\right)$，直接除以 $n$；
- 归一化稳定 IPTW：权重 $w_i = A_i\hat p/e_i + (1-A_i)(1-\hat p)/(1-e_i)$，再在组内除以权重和；
- 截尾 IPTW：对未稳定权重按 1%/99% 分位数截尾后重新归一化；
- AIPW：主效应结局模型 + logistic PS，用影响函数得分求均值。

稳定化权重有一个很实用的性质：权重均值接近 1，权重分布更不容易被极端 PS 拉爆；但注意，**归一化之后它和未归一化的 Hajek 估计量在点估计上是一样的**，稳定化主要改变的是权重本身的尺度和方差表现，不是「自动校正了混杂」。这是一个很容易被教程含糊带过的小细节。

### 2.2 TMLE：为什么它和 AIPW 几乎一样？

`tmle_effect()` 的实现是高斯线性波动，不是 SuperLearner TMLE：

1. logistic PS 给出 $e_i$；
2. 主效应线性模型给出 $\hat Q_1(X_i), \hat Q_0(X_i)$；
3. 巧变量 $H_i = A_i/e_i - (1-A_i)/(1-e_i)$；
4. 波动系数 $\epsilon = \sum_i H_i(Y_i - \hat Q_{A_i}(X_i)) / \sum_i H_i^2$；
5. 更新 $\hat Q_1^* = \hat Q_1 + \epsilon/e_i$，$\hat Q_0^* = \hat Q_0 - \epsilon/(1-e_i)$，ATE 为 $\frac1n\sum(\hat Q_1^*-\hat Q_0^*)$；
6. 用有效影响函数 $D_i = H_i(Y_i - \hat Q^*_{A_i}) + \hat Q_1^* - \hat Q_0^* - \hat\tau$ 计算 $\operatorname{sd}(D)/\sqrt n$。

结果：**3.4449 kg，影响函数 SE 0.4870，95% CI 2.490–4.399，$\epsilon = -0.00285$**。它几乎就是 AIPW 的 target 版本：当 baseline 结局模型是主效应线性、PS 是主效应 logistic 时，两者数值上非常接近并不奇怪。真正能体现 TMLE 优势的是 nuisance 用 SuperLearner 或更灵活模型时；这一点我在 METHODS 和局限性里写得很直白，没有把「TMLE」三个字当装饰。

主结果表里 TMLE 的区间用的是 1,000 次 bootstrap（2.574–4.492），`tmle_effect()` 另外给影响函数区间；两种推断都保留在包和文档里，不混在一起讲。

### 2.3 交叉拟合 DML：把函数形式假设换成方差

`dml_effect()` 的参数和实现：

- 5 折交叉拟合，折叠种子 `20261218`；
- PS 用 `ranger` 概率森林（500 棵树，`min.node.size = 5`，`num.threads = 1`）；
- 结局模型用 T-learner：在训练折的处理组和对照组分别拟合回归森林，再在测试折预测 $\hat m_1, \hat m_0$；
- 折外 PS 先截到 $[10^{-6}, 1-10^{-6}]$，再 winsorize 到 $[0.01, 0.99]$；实际折外 PS 范围 0.0168–0.7536，没有人被截掉；
- 正交得分 $\psi_i = \hat m_1-\hat m_0 + A_i(Y_i-\hat m_1)/\hat e_i - (1-A_i)(Y_i-\hat m_0)/(1-\hat e_i)$，$\hat\tau=\bar\psi$，SE 为 $\operatorname{sd}(\psi-\bar\psi)/\sqrt n$。

结果 **3.2188 kg（SE 0.6375，95% CI 1.969–4.468）**。这里我没有用 DML 的 DML2 交叉拟合多层结构，也没有用 causal forest；它是一个透明、可复现的 cross-fitted AIPW score + random forest nuisance。随机森林在 403 个处理样本上拟合结局面，方差变大是预期之内；DML 的卖点是放宽函数形式，而不是免费缩小置信区间。

---

## 3. 诊断不是排版：SMD、共同支持与 ESS 要一起看

| 诊断 | 数值 |
|---|---:|
| PS 范围 | 5.1%–77.7% |
| PS 模型 AUC | 0.663 |
| 加权前最大 \|SMD\| | 0.282 |
| 稳定 IPTW 后最大 \|SMD\| | 0.037 |
| 加权后 \|SMD\| < 0.10 的协变量 | 18 / 18 |
| 共同支持内参与者 | 99.4% |
| 未稳定权重范围（99 分位） | 1.05–16.70（7.41） |
| 稳定权重均值（范围） | 0.999（0.33–4.30） |
| 截尾人数 | 32（2.0%） |
| ESS（戒烟组 / 继续吸烟组） | 326 / 1,129 |
| 结局模型 R² | 0.147 |

`balance_table()` 对 18 个模型协变量（含二次项和哑变量）逐项计算加权前后 SMD，图 1 的 Love plot 可以直接看出加权后全部落在 0.10 阈值左侧。`weight_diagnostics()` 把 PS 重叠、AUC、权重分位数、截尾和 ESS 汇总成表；`propensity_scores.csv` 保留每个人 PS 和四套权重，方便别人复核。

这里有一个看表习惯：**别只看最大 |SMD| 是否 < 0.10，还要看 ESS 和权重上限。** 这里稳定权重把最大值从 16.70 压到 4.30，但戒烟组 ESS 从 403 降到约 326，说明有效信息确实变少了；主分析没有做 trimming，而是把截尾 IPTW 作为对照，并保留完整 PS 分布。

---

## 4. 敏感性分析：IPCW、E-value 与亚组

### 4.1 1982 年体重缺失：IPCW

全队列 1,629 人中有 63 人（3.9%）缺 1982 年体重。`ipcw_sensitivity()` 在全队列拟合观测指示的 logistic 模型（治疗 + 同一套 18 个协变量自由度），再把观测概率倒数乘到未稳定 IPTW 上。500 次全队列 bootstrap 中每次都重估删失模型和 PS 模型。

| 分析 | 估计（kg） | SE | 95% CI |
|---|---:|---:|---:|
| 完整病例稳定 IPTW | 3.44 | 0.499 | 2.54–4.54 |
| IPCW + IPTW | 3.40 | 0.507 | 2.46–4.38 |

删失模型里 `qsmk` 的 OR = 0.596（95% CI 0.339–1.048，p = 0.072），预测观测概率范围 0.548–0.998、均值 0.964。也就是说，戒烟者 1982 年体重被观测到的概率可能略低，但校正后估计只变了 −0.04 kg。仍然要说明假设：IPCW 的有效性依赖「给定治疗和已测基线混杂，缺失与未观测的体重变化无关」；如果失访与疾病/死亡强相关，这个假设本身值得怀疑。

### 4.2 未测量混杂：E-value

`evalue_sensitivity()` 调用 `EValue::evalues.OLS`（Chinn 2000 的连续结局近似换算；VanderWeele & Ding 2017），分别用保守 SD(Y) = 7.88 kg 和残差 SD = 7.32 kg：

| 基础 | E 值（点） | E 值（CI 界） |
|---|---:|---:|
| OLS，SD(Y) | 2.35 | 2.04 |
| OLS，残差 SD | 2.45 | 2.11 |
| AIPW 近似，SD(Y) | 2.34 | 2.00 |

E-value = 2.35 的意思是：一个未测混杂在已测协变量条件下，必须同时与戒烟和体重变化各有至少 2.35 倍风险比量级的关联，才可能完全解释掉点估计；要让 95% CI 跨过 0，也至少需要 2.04。**这不是「完全稳健」，也不是「一篇论文就能定论」**，而是中等敏感性。E-value 是风险比尺度上的近似，对连续结局只能作为敏感性参考，主表里我也把它标成 `approx`。

### 4.3 探索性亚组

| 亚组 | 水平 | n | AIPW（kg） | 95% CI |
|---|---|---:|---:|---:|
| 性别 | 男 | 762 | 3.36 | 2.12–4.59 |
| 性别 | 女 | 804 | 3.80 | 2.29–5.31 |
| 基线吸烟量 | < 20 支/天 | 561 | 2.64 | 1.36–3.91 |
| 基线吸烟量 | ≥ 20 支/天 | 1,005 | 3.91 | 2.55–5.27 |
| 基线年龄 | < 45 岁 | 818 | 3.09 | 1.69–4.49 |
| 基线年龄 | ≥ 45 岁 | 748 | 3.73 | 2.48–4.97 |

每个亚组内重估 PS 和结局模型，用 AIPW 影响函数给逐点 Wald 区间。区间重叠、没有多重校正，也没有正式交互检验；它们只能提示「效应可能随吸烟量和年龄变化」，不能当成确认的效应修饰结论。

---

## 5. 定量偏倚分析：把「未测混杂」写成可审查的假设

E-value 回答的是「多强才能完全解释掉」；定量偏倚分析（QBA）回答的是「在给定一组关于未测混杂的假设下，校正后的估计会落在哪里」。我在 `R/bias.R` 里实现了针对一个未测量二分类混杂 $U$ 的简单偏倚模型：

设未治疗组 $U$ 的患病率 $p_0 = P(U=1\mid A=0)$，治疗组为 $p_1 = P(U=1\mid A=1)$，$OR_{AU}$ 是 $U$ 与戒烟之间的比值比，$\delta_Y$ 是 $U$ 对 10 年体重变化的影响（kg）：

$$p_1 = \frac{OR_{AU}\cdot p_0/(1-p_0)}{1 + OR_{AU}\cdot p_0/(1-p_0)}, \qquad \text{bias} \approx \delta_Y (p_1-p_0).$$

校正估计为 $\hat\tau_{\text{adj}} = \hat\tau_{\text{AIPW}} - \text{bias}$，校正 CI 为原 bootstrap CI 两边同时平移。

**确定性网格**（$p_0 = 0.30$，$OR\in\{1.5,2,2.5,3\}$，$\delta_Y\in\{0.5,1,2\}$ kg，12 个情景）给出：

- 偏倚范围 0.046–0.525 kg，占 AIPW 估计的 1.3%–15.2%；
- 校正后 ATE 为 2.92–3.40 kg；
- 12 个情景的校正后 95% CI 仍然全部排除 0。

**概率偏倚分析**（2,000 次抽样，种子 `20261218`）：

- $p_0 \sim \text{Beta}$，均值 0.30、SD 0.08（对应 shape1 = 9.54，shape2 = 22.27）；
- $\log(OR) \sim N(\log 2, 0.25^2)$；
- $\delta_Y \sim \text{LogNormal}$（中位 1 kg，log-SD 0.5）；
- 观测 ATE $\sim N(\hat\tau_{\text{AIPW}}, \text{SE}_{\text{boot}}^2)$；
- 每次抽样：$\text{adjusted draw} = \text{observed draw} - \text{bias draw}$。

结果：

| 指标 | 数值 |
|---|---:|
| 平均偏倚 | 0.180 kg |
| 中位偏倚（95% 模拟区间） | 0.150 kg（0.031–0.490） |
| 校正后中位 ATE（95% 模拟区间） | 3.251 kg（2.271–4.208） |
| P(校正后 ≤ 0) | 0.000 |
| P(校正后 < 2 kg) | 0.006 |
| P(偏倚 ≥ 0.5 × 观测估计) | 0.000 |

图 6 左侧是校正后 ATE 的 2,000 次抽样分布，右侧是 12 个确定性情景的热图。它和 E-value 指向同一个判断：**常见的偏倚量级不足以把效应翻成负值，但一个很强的二元混杂（$OR=3$、$\delta_Y=2$ kg）能把估计从 3.45 kg 拉到 2.92 kg 左右。** 这个公式本身是近似（单一二分类混杂、无交互、加性偏倚），先验也是明示假设而不是从数据估出来的；把它放进主仓库，是为了让读者能改 priors 自己审查，而不是为了让结论看起来更稳。

---

## 6. 把方法做成包：`nhefscausal` 的结构

我不想让别人 clone 下来对着一排 `R/01_data.R` 改路径。所以整个仓库现在是一个 R 包：

```text
R/
  data.R          队列定义、因子重编码、样本流程、缺失汇总
  weights.R       PS 模型、四套 IPTW 权重、Kish ESS
  estimators.R    8 个快速估计量、TMLE、bootstrap、汇总表
  dml.R           交叉拟合随机森林 DML
  diagnostics.R   SMD 平衡、权重诊断、Table 1、模型拟合统计
  sensitivity.R   IPCW、E-value、亚组 AIPW
  bias.R          确定性网格 + 概率偏倚分析
  workflow.R      run_analysis() 一键写出 16 张表
analysis/
  run_all.R       全流程入口
  figures.R       fig1–fig6
  check_model.R   42 项输出完整性检查
tests/testthat/   数据、权重、估计量、DML、敏感性、偏倚、工作流测试
vignettes/        Getting started vignette
```

关键 API：

```r
library(nhefscausal)

dat <- analytic_cohort()          # 1,566 人，403 戒烟 / 1,163 继续
estimate_effects(dat)             # 9 个点估计
res <- summarise_effects(dat, n_boot = 1000)
res$estimates

tmle_effect(dat)                  # IF SE 0.487，CI 2.49–4.40
dml_effect(dat, n_folds = 5, n_trees = 500)
balance_table(dat)
weight_diagnostics(dat)
ipcw_sensitivity(nhefs, n_boot = 500)
evalue_sensitivity(dat)
subgroup_analysis(dat)
quantitative_bias_analysis(dat, n_sim = 2000)
```

安装与全流程：

```bash
R CMD INSTALL .
Rscript analysis/run_all.R      # 16 tables + 6 figures + 42 checks
Rscript analysis/check_model.R
```

包的依赖是 `stats`、`ranger`、`EValue`；绘图和 vignette 用 `ggplot2`、`dplyr`、`tidyr`、`patchwork`、`scales`、`knitr`、`rmarkdown`。`testthat` 套件覆盖数据快照、因子重编码、权重恒等式、TMLE/DML 原型数值、bootstrap 可复现性、敏感性输出、偏倚公式和 `run_analysis()` 写出全部 16 张表。CI 跑三条工作流：`R-CMD-check.yaml`、`reproduce.yml`、`pkgdown.yaml`。

我也把数据快照的整理写成了可重建脚本 `data-raw/export_nhefs.R`：`causaldata::nhefs` 里 `sex`、`race`、`education` 等是带数字标签的 factor，脚本统一转成 0/1 和 1–5 的整数编码后再保存成 `data/*.rda` 与 `inst/extdata/*.csv`；`prepare_nhefs()` 同时兼容两种输入并做幂等重编码。**数据清洗的坑不写清楚，后面所有复现都是假的。**

---

## 7. 这套东西的边界

1. **它仍然是观察性队列分析。** 可交换性只建立在已测 1971 基线变量上；1971–1982 年间饮食、运动、疾病、用药、怀孕等时变因素都没建模。
2. **治疗定义粗糙。** `qsmk` 没有戒烟时点、没有复吸；它估计的是「10 年窗口内戒烟 vs. 继续吸烟」。
3. **TMLE 是线性波动版，不是 SuperLearner TMLE。** 仓库里没有安装 `SuperLearner` / `tmle` 包，也没有把它们伪装成已经做了 ensemble；`tmle_effect()` 的文档和 README 都写明了这一点。
4. **DML 是 T-learner 随机森林。** 不是 causal forest，也不是有 Neyman 正交性的异质效应估计；它的 CI 更宽，这个结果本身就应该诚实展示。
5. **偏倚分析依赖建模假设。** Beta、对数正态先验都是可调的假设；模型没有处理多分类/连续未测混杂或交互。它和 E-value 是互补的，不是「双保险结论」。
6. **结果仅用于方法学展示。** 约 3.5 kg 的体重增加不应被用来劝人继续吸烟，也不能作为临床或政策建议。

---

## 8. 为什么我愿意把它当作一个「作品」

它不是在教程代码外面套个网页，也不是把「考研复试笔记」换个名字：从目标试验设定、18 个协变量自由度、9 个估计量、bootstrap 与影响函数、诊断、IPCW、E-value、QBA，到 R 包的 API、测试、vignette、pkgdown 和三套 CI，全部由数据、代码和可复现检查串在一起。每一个数字在 `outputs/tables/` 里都能找到出处，每一个公式在 `METHODS.md` 里都有定义，任何一步改参数都能重新跑出新的 16 张表和 6 张图。

如果你也在做流行病学 / 卫生统计 / 因果推断的代码作品，欢迎直接读源码、提 issue，或者把 `nhefscausal` 里的某个函数（比如 TMLE、DML 或 QBA）拿去改成你自己的场景。

— Antide  
2026-12-18

---

### 附：主要输出文件

- `outputs/tables/estimator_results.csv`：9 个估计量与 95% CI、`ci_method`
- `outputs/tables/bootstrap_estimates.csv`：1,000 次 bootstrap 抽样
- `outputs/tables/balance_table.csv`、`weight_diagnostics.csv`、`propensity_scores.csv`：平衡与权重诊断
- `outputs/tables/ipcw_sensitivity.csv`、`censoring_model_qsmk.csv`
- `outputs/tables/evalue_sensitivity.csv`
- `outputs/tables/subgroup_results.csv`
- `outputs/tables/bias_scenario_grid.csv`、`bias_probabilistic_summary.csv`、`bias_probabilistic_draws.csv`
- `outputs/figures/fig1_balance_love.png` – `fig6_bias_analysis.png`
- 方法学细节：`METHODS.md`；入门：`vignettes/nhefscausal.Rmd`