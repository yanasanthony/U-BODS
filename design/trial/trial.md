# 整体试验流程函数说明

## 1. 函数说明

### 1.1 `.trial_update()` 与 `.trial_comparison_fit()`

文件：`stage_behaviour.R`。两者是内部辅助函数。

```r
.trial_update(patients, prob, candidate_doses, dose_values,
  borrowing_args, p_T_star, p_E_star, c_T, c_E)
.trial_comparison_fit(fit, doses)
```

`.trial_update()` 汇总累计患者数据，调用 `dose_borrowing()` 并对当前候选剂量执行毒性及疗效监测。`borrowing_args` 是传给 `dose_borrowing()` 的命名列表，需包含 `s`、`tau_init`、`tau_bounds`；`counts` 和 `dose_values` 由函数另行传入。返回的 `counts` 与 `fit` 覆盖全部原始剂量；`posterior_summary` 给出各剂量 `p_T`、`p_E` 的后验均值；`borrowing_scales` 给出 `tau_E`、`tau_T`；`screening` 给出 `eligible`、两项后验筛除概率、`excluded_T`、`excluded_E`、`acceptable`；`acceptable_doses` 只含当前候选中通过监测者。`screening` 中非候选剂量仍有后验筛除概率，但 `acceptable=FALSE`。

`.trial_comparison_fit()` 仅提取指定剂量的后验概率矩阵及标识符，供现有剂量比较函数使用，不重新拟合模型。

### 1.2 `stage1_behaviour()`

```r
stage1_behaviour(patients, prob, dose_values, borrowing_args,
  p_T_star, p_E_star, c_T1, c_E1, delta, lambda_L, lambda_U,
  utility = c(p1 = 60, p2 = 100, p3 = 0, p4 = 40))
```

**用途：**两阶段设计的期中分析。`patients` 是第一阶段全部患者记录；`prob` 是 `calculate_outcome_probabilities()` 返回的全剂量概率表。`delta` 是归一化效用尺度上的容差；`lambda_L < lambda_U` 规定 Consider 区域；`utility` 按 `p1` 至 `p4` 命名，取值使用 0–100 尺度。`c_T1`、`c_E1` 是第一阶段筛除概率阈值。

先监测，再对通过监测的多个剂量调用 `dose_comprison_with_consider_region()`。该函数的边界决策确定 `retained_doses`：比较认定不足的低端剂量和不必要的高端剂量停止入组。若通过监测的剂量数为 0 或 1，不执行比较。最终保留 0 或 1 个剂量时 `stop=TRUE`；保留多个时 `stop=FALSE`。

**返回：**共同的 `counts`、`fit`、`posterior_summary`、`borrowing_scales`、`screening` 和 `acceptable_doses`，以及 `comparison`、`retained_doses`、`stop`、`reason`、`recommended_dose`。`comparison` 仅在通过监测的剂量超过一个时存在。`reason` 可能为 `no_acceptable_dose`、`one_acceptable_dose`、`one_dose_after_comparison` 或 `continue`。无推荐时 `recommended_dose=0`。

### 1.3 `stage2_behaviour()`

```r
stage2_behaviour(patients, prob, candidate_doses, dose_values,
  borrowing_args, p_T_star, p_E_star, c_T2, c_E2, delta, lambda,
  utility = c(p1 = 60, p2 = 100, p3 = 0, p4 = 40))
```

**用途：**两阶段设计的终局分析，也是单阶段设计唯一的决策分析。两阶段的 `candidate_doses` 为期中保留剂量；单阶段为全部原始剂量。`patients` 包含截至终局的所有患者，包括之前被停止入组剂量的患者。终局以 `c_T2`、`c_E2` 再次监测；若通过者多于一个，调用 `dose_comprision_without_consider_region()`，按单一阈值 `lambda` 推荐剂量。通过者为 0 个时推荐 `0`，为 1 个时直接推荐该剂量。

**返回：**与期中分析相同的后验及监测字段，并有 `comparison`、`retained_doses`、`stop=TRUE`、`reason` 和 `recommended_dose`。此处 `retained_doses` 是终局监测后通过的候选集；`reason` 为 `no_acceptable_dose` 或 `final_recommendation`。

### 1.4 `single_trial()`

文件：`single_trial.R`。

```r
single_trial(p_T, p_E, psi, dose, dose_values, scenario, n1, n2,
  p_T_star, p_E_star, c_T2, c_E2, delta, lambda, borrowing_args,
  design = "two_stage", c_T1 = NULL, c_E1 = NULL,
  lambda_L = NULL, lambda_U = NULL,
  utility = c(p1 = 60, p2 = 100, p3 = 0, p4 = 40),
  seed = NULL, keep_fits = FALSE)
```

| 参数 | 含义 |
|---|---|
| `p_T`, `p_E`, `psi` | 同一场景的真实边际毒性率、疗效率和共享效毒优势比；向量按 `dose` 排列 |
| `dose`, `dose_values`, `scenario` | 原始剂量标识、实际剂量值及场景名称 |
| `n1`, `n2` | 每剂量第一阶段人数，以及保留剂量第二阶段追加人数 |
| `p_T_star`, `p_E_star`, `c_T2`, `c_E2` | 临床界值及终局后验筛除阈值 |
| `delta`, `lambda`, `utility` | 效用容差、终局比较阈值及四类联合结局效用 |
| `borrowing_args` | `dose_borrowing()` 所需参数的命名列表，不含 `counts`、`dose_values` |
| `design` | `"two_stage"` 或 `"single_stage"` |
| `c_T1`, `c_E1`, `lambda_L`, `lambda_U` | 两阶段设计所需的期中筛除和比较阈值 |
| `seed`, `keep_fits` | 单次试验随机种子；是否在阶段结果中保留完整 BDLM 拟合对象 |

两阶段设计先在每个原始剂量入组 `n1` 人并执行期中分析。若期中停止，立即输出；否则仅在 `retained_doses` 中各追加 `n2` 人，再执行终局分析。单阶段设计在每个原始剂量一次入组 `n1+n2` 人，然后直接调用 `stage2_behaviour()`；没有期中分析或 Consider 区域。模拟按每剂量固定人数生成，未实现逐名患者的动态随机分配。

**返回：**`recommended_dose`、原始顺序的 `recommended_index`（无推荐均为 `0`）、`enrollment`、`total_n`、`stage2_doses`、`early_stop`、`stop_reason`，以及 `patients`、`counts`、`prob`、`stages`、场景、设计和种子。`stages$interim` 仅在两阶段存在；`stages$final` 仅在实际执行终局分析时存在。默认 `keep_fits=FALSE` 会移除阶段结果中的完整 `fit` 与比较对象的 `utility_draws`，但保留后验均值、借用尺度、筛除和边界比较摘要。若 `borrowing_args` 内的 MCMC 控制明确设置了种子，该设置不会由 `single_trial(seed=...)` 覆盖。

### 1.5 `multi_trial()` 与 `.trial_metric_summary()`

文件：`multi_trial.R`。

```r
multi_trial(nsim, trial_args, seed = NULL, keep_trials = FALSE,
  keep_fits = FALSE, delta_0 = NULL, delta_1 = NULL)
```

`trial_args` 是传给 `single_trial()` 的命名参数列表，但不含 `seed` 或 `keep_fits`；`nsim` 为重复次数。函数先生成不同的试验种子，再逐次调用 `single_trial()`。`keep_trials=TRUE` 保存完整单次试验结果；仅在同时指定 `keep_fits=TRUE` 时保存其中的完整后验拟合。`delta_0`、`delta_1` 是逐分界点原假设与备择假设的校准效用差，与试验决策使用的 `trial_args$delta` 不同。

模拟真值使用 $p_{Tj}<p_T^*$ 且 $p_{Ej}>p_E^*$ 定义真实可接受集合 $A_*$；真实效用为 $U_j=\sum_{z=1}^4u_zp_{zj}/100$。若 $A_*$ 非空，真实 OBD 是其中满足 $U_j\ge\max_{l\in A_*}U_l-\delta$ 的最低剂量；否则真实 OBD 为 `0`。这是本项目用于单场景汇总的口径。

| 返回元素 | 内容与统计口径 |
|---|---|
| `truth` | 真实 OBD、原始索引及逐剂量真实毒性率、疗效率、效用和可接受性 |
| `selection` | `0` 和每个原始剂量的推荐次数、概率及二项 Monte Carlo 标准误 |
| `selection_performance` | `correct_selection`、`above_obd`、`below_obd`、`no_recommendation` 的重复试验均值；无真实 OBD 时高、低误选率为 `NA`，正确选择指推荐 `0` |
| `enrollment_summary`, `overall` | 各剂量平均入组人数及标准差、平均总样本量、早停率和相应 Monte Carlo 标准误 |
| `allocation` | 每次试验中真实 OBD 入组人数占总人数的比例，以及高于 OBD 剂量人数占总人数的比例，再对试验取均值；无真实 OBD 时为 `NA` |
| `interim_performance` | `early_single_selection`：第一阶段选出单一剂量并提前停止的概率；`early_correct_selection`：第一阶段提前选中的剂量恰为真实 OBD 的概率 |
| `interim_elimination` | `lower_removed`、`upper_removed`：第一阶段**通过监测后又被比较排除**、分别低于和高于真实 OBD 的平均剂量数；不计监测直接排除者。`stage2_retained_n`：实际进入第二阶段的平均剂量数，早停试验记 0 |
| `stage2_entry` | 各原始剂量进入第二阶段的概率 |
| `posterior_estimates` | 各分析时点、各剂量的平均后验毒性率和疗效率，附真实值、纳入试验数及 Monte Carlo 标准误 |
| `borrowing_scales` | 各分析时点经验贝叶斯全局尺度 `tau_E`、`tau_T` 的重复试验均值、纳入数及 Monte Carlo 标准误 |
| `boundary_performance` | 原始剂量各分界点的经验越界率、假设状态，以及适用时的经验错误率或功效；见下节 |
| `replicates`, `enrollment` | 逐次试验决策记录与人数矩阵 |
| `posterior_replicates`, `scale_replicates` | 逐次试验、逐分析时点的后验均值和尺度记录 |
| `trials`, `seeds`, `trial_args`, `calibration_margins` | 可选完整试验记录、每次种子及输入参数 |

`posterior_estimates` 与 `borrowing_scales` 的 `analysis` 可为 `interim`、`final`、`terminal`。`terminal` 取每次试验最后实际完成的分析，覆盖全部重复；`final` 只包含实际进入终局分析的重复。两阶段期中早停者没有 `final`。单阶段的期中指标为 `NA`。`.trial_metric_summary(records, metrics, binary)` 是内部辅助函数，将逐次指标汇总为 `metric`、非缺失试验数 `n_trials`、均值 `estimate` 和 `mcse`；二元指标使用二项标准误。

#### 逐分界点的经验错误率与功效

令 $D_r\in\{0,1,\ldots,J\}$ 为第 $r$ 次试验的最终推荐**原始索引**，`0` 表示无推荐。对 $k=0,\ldots,J-1$，`boundary_performance$q` 为

$$
\widehat q_k=\frac{1}{R}\sum_{r=1}^{R}\mathbf1(D_r>k).
$$

对 $k=0$，若所有剂量真实不可接受，`alpha = q`；若至少一个真实可接受，`power = q`。对 $k\ge1$，低组为原始剂量 `1:k`，高组为 `(k+1):J`，两组效用最大值均从该组**全部原始剂量**计算，真实可接受性另行判断。低组有可接受剂量，且高组均不可接受，或高组与低组最大效用差不超过 `delta_0` 时，原假设成立，`alpha = q`。高组有可接受剂量，且低组均不可接受，或效用差至少为 `delta_1` 时，备择成立，`power = q`。未提供相应校准差、且两侧均有可接受剂量时，该假设状态及其 `alpha` 或 `power` 为 `NA`，但 `q` 仍报告。

这里的 `alpha` 和 `power` 只是**当前单一场景**的经验事件率。研究计划中正式的 $\alpha_k$ 需对原假设场景类取上确界，正式功效需对备择场景类取下确界；本函数不跨场景计算这些量。`boundary_performance` 的分界点按**原始剂量序列**定义，不等同于阶段决策中筛除后候选序列的临时分界点。

## 2. 调用关系

```mermaid
flowchart TD
    A[multi_trial] --> B[single_trial]
    B --> C[calculate_outcome_probabilities]
    B --> D[simulate_patient_outcomes]
    B --> E[stage1_behaviour: 两阶段期中]
    B --> F[stage2_behaviour: 终局或单阶段]
    E --> G[.trial_update]
    F --> G
    G --> H[summarize_outcome_counts]
    G --> I[dose_borrowing: 全部原始剂量]
    E --> L[.trial_comparison_fit: 当前可接受剂量]
    F --> L
    L --> J[dose_comprison_with_consider_region: 期中]
    L --> K[dose_comprision_without_consider_region: 终局]
    A --> M[.trial_metric_summary]
```

从项目根目录加载依赖及试验文件：

```r
source("data/patients_simulation.R")
source("design/borrowing/dose_borrowing.R")
source("design/borrowing/posterior_estimation.R")
source("design/borrowing/empirical_bayes.R")
source("design/comprison/dose_comprison.R")
source("design/trial/stage_behaviour.R")
source("design/trial/single_trial.R")
source("design/trial/multi_trial.R")
```

加载文件只定义函数；`single_trial()` 或 `multi_trial()` 调用时才会生成数据、拟合 Stan 模型并进行模拟。`multi_trial()` 每次重复均执行所需的经验贝叶斯估计和后验采样，计算成本取决于重复次数、阶段数及 MCMC 控制。失败的试验会将错误传给调用者，不会作为无推荐计入。
