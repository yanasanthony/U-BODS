# 剂量间信息借用：贝叶斯动态线性模型记忆

## 1. 借用对象与模型结构

考虑自然有序的剂量 $d_1<\cdots<d_J$。贝叶斯动态线性模型（BDLM）在相邻剂量之间借用两类信息：

1. 边际毒性概率 $p_{Tj}$ 的 logit；
2. 无毒条件下疗效概率 $p_{Ej}^0=P(Y_E=1\mid Y_T=0,d_j)$ 的 logit。

有毒条件下疗效概率 $p_{Ej}^1$ 通过剂量间共享的效毒优势比 $\psi$ 与 $p_{Ej}^0$ 连接。边际疗效率与联合结局概率均为派生量；BDLM 不直接对边际疗效率建立随机游走。

观测模型为联合结局的多项分布（可分解为二项似然），状态演化发生在有序剂量的 logit 参数上。原文未给出高斯观测方程或 Kalman 滤波算法，不能仅凭“动态线性模型”名称将其当作高斯共轭模型。

## 2. 联合终点、数据与条件分解

受试者 $(i,j)$ 的疗效和毒性分别记为 $Y_{E,ij},Y_{T,ij}\in\{0,1\}$；1 分别表示响应和发生毒性。联合结局顺序固定为先疗效、后毒性：

| 类别 $k$ | $(Y_E,Y_T)$ | 含义 | 概率 | 人数 |
|---|---|---|---|---|
| 1 | $(1,1)$ | 有毒有效 | $p_{1j}$ | $x_{1j}$ |
| 2 | $(1,0)$ | 无毒有效 | $p_{2j}$ | $x_{2j}$ |
| 3 | $(0,1)$ | 有毒无效 | $p_{3j}$ | $x_{3j}$ |
| 4 | $(0,0)$ | 无毒无效 | $p_{4j}$ | $x_{4j}$ |

剂量层面观测模型：

$$
(x_{1j},x_{2j},x_{3j},x_{4j})
\sim\operatorname{Multinomial}(n_j;p_{1j},p_{2j},p_{3j},p_{4j}),
\qquad n_j=\sum_{k=1}^4x_{kj}.
$$

定义 $p_{Tj}=P(Y_T=1\mid d_j)$，以及

$$
p_{Ej}^t=P(Y_E=1\mid Y_T=t,d_j),\qquad t\in\{0,1\}.
$$

联合概率和边际疗效率为：

$$
\begin{aligned}
p_{1j}&=p_{Tj}p_{Ej}^1,&
p_{2j}&=(1-p_{Tj})p_{Ej}^0,\\
p_{3j}&=p_{Tj}(1-p_{Ej}^1),&
p_{4j}&=(1-p_{Tj})(1-p_{Ej}^0),\\
p_{Ej}&=p_{1j}+p_{2j}
=p_{Tj}p_{Ej}^1+(1-p_{Tj})p_{Ej}^0.
\end{aligned}
$$

更新版 Appendix 7.1（PDF 第 17 页）的逆映射为：

$$
p_{Tj}=p_{1j}+p_{3j},\qquad
p_{Ej}^1=\frac{p_{1j}}{p_{Tj}},\qquad
p_{Ej}^0=\frac{p_{2j}}{1-p_{Tj}}.
$$

记 $x_{Tj}=x_{1j}+x_{3j}$，忽略与参数无关的多项系数，单剂量似然为：

$$
\begin{aligned}
L_j\propto{}&p_{Tj}^{x_{Tj}}(1-p_{Tj})^{n_j-x_{Tj}}\\
&\times(p_{Ej}^1)^{x_{1j}}(1-p_{Ej}^1)^{x_{3j}}\\
&\times(p_{Ej}^0)^{x_{2j}}(1-p_{Ej}^0)^{x_{4j}}.
\end{aligned}
$$

## 3. logit 参数与共享效毒关联

$$
\theta_{Tj}=\operatorname{logit}(p_{Tj}),\qquad
\theta_{Ej}=\operatorname{logit}(p_{Ej}^0).
$$

优势比定义为：

$$
\log\psi_j
=\operatorname{logit}(p_{Ej}^1)-\operatorname{logit}(p_{Ej}^0)
=\log\frac{p_{1j}p_{4j}}{p_{2j}p_{3j}}.
$$

分析模型令所有剂量共享 $\psi_j=\psi$，并指定：

$$
\log\psi\sim N(0,1).
$$

原文给出的 $\psi$ 约 95% 先验区间为 $[0.14,7.1]$。共享参数让全体剂量共同为效毒关联提供信息；不是每个剂量独立抽取一个关联参数。

参数转换为：

$$
\begin{aligned}
p_{Tj}&=\operatorname{logit}^{-1}(\theta_{Tj}),\\
p_{Ej}^0&=\operatorname{logit}^{-1}(\theta_{Ej}),\\
p_{Ej}^1&=\operatorname{logit}^{-1}(\theta_{Ej}+\log\psi).
\end{aligned}
$$

两个条件疗效率的 logit 沿剂量平行变化，故对 $\theta_{Ej}$ 的借用同时作用于两个条件疗效率。$p_{Ej}$ 始终表示边际疗效率，不能与 $p_{Ej}^0$ 混用。

## 4. 剂量距离与状态演化

相邻剂量距离为：

$$
h_j=\log_2(d_j/d_{j-1}),\qquad j=2,\ldots,J.
$$

相邻剂量相差两倍时 $h_j=1$。该定义使用实际剂量比；仅给出剂量编号不能确定 $h_j$。

### 4.1 疗效：无约束随机游走

$$
\theta_{E1}\sim N(\mu_E,\sigma_E^2),
$$

$$
\theta_{Ej}\mid\theta_{E,j-1},v_j
\sim N(\theta_{E,j-1},h_jv_j),\qquad
v_j\sim HC(0,\tau_E),\quad j=2,\ldots,J.
$$

$HC(0,\tau_E)$ 为尺度参数为 $\tau_E$ 的半柯西分布。$v_j$ 控制第 $j$ 个相邻段的局部借用，$\tau_E$ 控制全局疗效借用。状态增量没有方向约束，允许平台、U 型、倒 U 型及其他非单调形态。

### 4.2 毒性：非负增量随机游走

$$
\theta_{T1}\sim N(\mu_T,\sigma_T^2),
$$

$$
\theta_{Tj}-\theta_{T,j-1}\mid\omega_j
\sim HN(h_j\omega_j),\qquad
\omega_j\sim HC(0,\tau_T),\quad j=2,\ldots,J.
$$

$HN$ 表示半正态分布。非负增量直接保证：

$$
\theta_{Tj}\ge\theta_{T,j-1}
\quad\Longrightarrow\quad
p_{Tj}\ge p_{T,j-1}.
$$

单调约束施加于边际毒性率。$\omega_j$ 是局部毒性尺度，$\tau_T$ 是全局毒性尺度。

**参数化约定：** 按原文“方差参数”的表述，正态转移方差为 $h_jv_j$，对应软件标准差为 $\sqrt{h_jv_j}$。半正态采用绝对值正态的参数约定，以 $h_j\omega_j$ 为底层零均值正态的方差参数，对应底层正态标准差为 $\sqrt{h_j\omega_j}$；这不等于半正态随机变量本身的实际方差。不得自行将 $v_j,\omega_j$ 再平方。

## 5. 起始剂量先验

原文先介绍单剂量独立分析的 Dirichlet 先验：

$$
(p_{1j},p_{2j},p_{3j},p_{4j})
\sim\operatorname{Dirichlet}(s_1,s_2,s_3,s_4).
$$

建议 $\sum_{k=1}^4s_k=1$，作为相当于一名受试者的模糊先验，但未指定各 $s_k$ 的数值。

Appendix 7.1 的分解为：

$$
\begin{aligned}
p_T&\sim\operatorname{Beta}(s_1+s_3,s_2+s_4),\\
p_E^1&\sim\operatorname{Beta}(s_1,s_3),\\
p_E^0&\sim\operatorname{Beta}(s_2,s_4).
\end{aligned}
$$

BDLM 据此将起始正态先验的均值、方差匹配为相应 Beta 变量经 logit 变换后的矩。若 $B\sim\operatorname{Beta}(a,b)$，Appendix 7.3 给出：

$$
E[\operatorname{logit}(B)]=\operatorname{digamma}(a)-\operatorname{digamma}(b),
$$

$$
\operatorname{Var}[\operatorname{logit}(B)]
=\operatorname{trigamma}(a)+\operatorname{trigamma}(b).
$$

直接代入得到：

$$
\begin{aligned}
\mu_T&=\operatorname{digamma}(s_1+s_3)-\operatorname{digamma}(s_2+s_4),\\
\sigma_T^2&=\operatorname{trigamma}(s_1+s_3)+\operatorname{trigamma}(s_2+s_4),\\
\mu_E&=\operatorname{digamma}(s_2)-\operatorname{digamma}(s_4),\\
\sigma_E^2&=\operatorname{trigamma}(s_2)+\operatorname{trigamma}(s_4).
\end{aligned}
$$

上述四个显式表达式为直接推导。Dirichlet 分解用于说明和校准起始先验，不意味着另在 BDLM 的每个剂量上叠加独立 Dirichlet 先验。

## 6. 动态借用与经验贝叶斯估计

局部尺度 $v_j,\omega_j$ 小时，相邻剂量强烈收缩；局部尺度大时，允许相邻段突变。半柯西先验在零附近密度较高且右尾较重，兼顾相似段借用与局部差异保留。

全局尺度过小可能掩盖疗效峰或毒性跃升；过大则借用很弱。计划不固定 $\tau_E,\tau_T$，而在每次分析时通过第二类极大似然（经验贝叶斯）估计。

### 6.1 边际似然分解

更新版正文及附录已将经验贝叶斯期望的条件数据统一为全剂量数据 $D$；此处 $D$ 表示当前分析时所有剂量的可用数据。在原文毒性与疗效先验独立的设定下：

$$
m(\tau_E,\tau_T)=m_E(\tau_E)m_T(\tau_T).
$$

$$
\begin{aligned}
m_T(\tau_T)=\int&
\left[\prod_{j=1}^Jp_{Tj}^{x_{Tj}}(1-p_{Tj})^{n_j-x_{Tj}}\right]
p(\boldsymbol\theta_T\mid\boldsymbol\omega)
\prod_{j=2}^Jp(\omega_j\mid\tau_T)
\,d\boldsymbol\theta_T\,d\boldsymbol\omega.
\end{aligned}
$$

令 $\eta=\log\psi$，$\eta\sim N(0,1)$，可等价写出疗效边际似然：

$$
\begin{aligned}
m_E(\tau_E)=\int&
\left[\prod_{j=1}^J
(p_{Ej}^1)^{x_{1j}}(1-p_{Ej}^1)^{x_{3j}}
(p_{Ej}^0)^{x_{2j}}(1-p_{Ej}^0)^{x_{4j}}\right]\\
&\times p(\boldsymbol\theta_E\mid\boldsymbol v)
\prod_{j=2}^Jp(v_j\mid\tau_E)p(\eta)
\,d\boldsymbol\theta_E\,d\boldsymbol v\,d\eta.
\end{aligned}
$$

这里使用 $\eta$ 是对原文 $\psi$ 积分的等价重参数化。$\tau_T$ 由毒性数据估计；$\tau_E$ 由按毒性状态分层的疗效数据与共享关联共同估计。

### 6.2 估计方程

正文的全局尺度估计方程为：

$$
\sum_{j=2}^J E\left[
\frac{\widehat\tau_E^2}{\widehat\tau_E^2+v_j^2}
\;\middle|\;D,\widehat\tau_E\right]=\frac{J-1}{2},
$$

$$
\sum_{j=2}^J E\left[
\frac{\widehat\tau_T^2}{\widehat\tau_T^2+\omega_j^2}
\;\middle|\;D,\widehat\tau_T\right]=\frac{J-1}{2}.
$$

正文条件部分已统一使用全体数据 $D$ 与半柯西尺度估计值 $\widehat\tau_E,\widehat\tau_T$，分式内仍使用尺度的平方。

Appendix 7.2 以 $\tau_E$ 为例，记 $\tau=\tau_E$、$m(\tau)=m_E(\tau_E)$，毒性部分同理。由半柯西密度直接求导可得：

$$
p(v_j\mid\tau)=\frac{2\tau}{\pi(\tau^2+v_j^2)},\quad v_j>0,\ \tau>0,
$$

$$
\frac{\partial}{\partial\tau}\log p(v_j\mid\tau)
=\frac1\tau-\frac{2\tau}{\tau^2+v_j^2}.
$$

结合 Fisher 恒等式，得到疗效边际似然得分；最新 Appendix 7.2(i) 已与此形式一致：

$$
\frac{d}{d\tau}\log m_E(\tau)
=\frac{J-1}{\tau}
-\sum_{j=2}^JE\left[\frac{2\tau}{\tau^2+v_j^2}\;\middle|\;D,\tau\right].
$$

令得分为零并将等式两边乘以 $\tau/2$，即得本节的尺度估计方程。因此得分式减项的分子为 $2\tau$，估计方程分式的分子为 $\tau^2$。原文将 $\tau^2/(\tau^2+v_j^2)$ 解释为相对全局尺度的收缩程度，估计方程使各相邻段的平均值为 $1/2$。该量不应直接等同于已借用的样本量。

得分为零给出驻点条件；搜索范围、边界及最大值判定仍未规定。

### 6.3 附录迭代式与边际似然比

更新版 Appendix 7.2(ii)（PDF 第 18 页）已将迭代方程修正为：

$$
\frac{J-1}{2}
=\sum_{j=2}^J E\left[
\frac{\tau^2}{\tau^2+v_j^2}
\;\middle|\;D,\tau^{(r)}\right].
$$

该式分子为 $\tau^2$，现与正文估计方程及正确得分方程一致。原文将其关于 $\tau$ 的唯一正根定义为 $\tau^{(r+1)}$，并给出：

$$
m(\tau^{(r+1)})\ge m(\tau^{(r)}).
$$

迭代中，条件中的 $\tau^{(r)}$ 固定当前后验，分式中的 $\tau$ 为待求的下一尺度，唯一正根给出更新值；毒性部分以 $\omega_j$ 替换 $v_j$。迭代的具体期望计算、求根和停止规则仍需选定；边际似然非下降不等同于已证明收敛至全局最大值。

更新版 Appendix 7.2(iii) 的边际似然比已修正为：

$$
\frac{m(\tau)}{m(\tau')}
=E\left[
\prod_{j=2}^J
\frac{\tau(\tau'^2+v_j^2)}{\tau'(\tau^2+v_j^2)}
\;\middle|\;D,\tau'\right].
$$

该式与半柯西密度比一致，期望是在尺度 $\tau'$ 下的后验中计算；毒性部分用 $\omega_j$ 替换 $v_j$。

## 7. 给定经验贝叶斯尺度后的后验

固定 $\widehat\tau_E,\widehat\tau_T$ 后：

$$
\begin{aligned}
&p(\boldsymbol\theta_T,\boldsymbol\omega,
\boldsymbol\theta_E,\eta,\boldsymbol v\mid D,\widehat\tau_E,\widehat\tau_T)\\
&\quad=p(\boldsymbol\theta_T,\boldsymbol\omega\mid D,\widehat\tau_T)
p(\boldsymbol\theta_E,\eta,\boldsymbol v\mid D,\widehat\tau_E).
\end{aligned}
$$

两个后验核分别为：

$$
\begin{aligned}
p(\boldsymbol\theta_T,\boldsymbol\omega\mid D,\widehat\tau_T)
\propto{}&\prod_{j=1}^Jp_{Tj}^{x_{Tj}}(1-p_{Tj})^{n_j-x_{Tj}}\\
&\times p(\boldsymbol\theta_T\mid\boldsymbol\omega)
\prod_{j=2}^Jp(\omega_j\mid\widehat\tau_T),
\end{aligned}
$$

$$
\begin{aligned}
p(\boldsymbol\theta_E,\eta,\boldsymbol v\mid D,\widehat\tau_E)
\propto{}&\prod_{j=1}^J
(p_{Ej}^1)^{x_{1j}}(1-p_{Ej}^1)^{x_{3j}}
(p_{Ej}^0)^{x_{2j}}(1-p_{Ej}^0)^{x_{4j}}\\
&\times p(\boldsymbol\theta_E\mid\boldsymbol v)
\prod_{j=2}^Jp(v_j\mid\widehat\tau_E)p(\eta).
\end{aligned}
$$

计划提到采用 MCMC，但未给出上述后验的具体采样算法、软件或收敛标准。

正文后验核右侧的局部尺度先验已统一为 $p(\omega_j\mid\widehat\tau_T)$、$p(v_j\mid\widehat\tau_E)$，与左侧固定经验贝叶斯尺度估计值的条件一致。

## 8. 尚未指定的研究或数值选择

- $s_1,\ldots,s_4$ 的具体取值。
- 实际候选剂量值及剂量间距；不能由有序编号自动假设等距。
- 全局尺度的搜索范围、初值、优化算法和边界处理，尤其 $\tau_\ast\to0$ 的情况。
- 经验贝叶斯期望的数值计算方式，以及估计方程驻点与边际似然最大值的核验方式。
- 迭代停止容差与最大迭代次数。
- 后验采样算法、链数、迭代数、预热和收敛标准。
