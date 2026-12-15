# 剂量间比较：通用假设检验流程

## 1. 效用与目标剂量

将 $J$ 个有序剂量记为 $d_1<\cdots<d_J$。本节只描述这 $J$ 个剂量上的通用假设检验框架。

对剂量 $d_j$，$p_{tej}=\Pr(T=t,E=e\mid d_j)$，前两个下标依次表示毒性和疗效。四类结局的效用权重记为 $u_{11},u_{10},u_{01},u_{00}$，期望效用为

$$
U_j=\frac{1}{100}\left(u_{11}p_{11j}+u_{10}p_{10j}+u_{01}p_{01j}+u_{00}p_{00j}\right).
$$

PDF 示例为 $u_{11}=60$（有毒有效）、$u_{10}=0$（有毒无效）、$u_{01}=100$（无毒有效）、$u_{00}=40$（无毒无效）。原文固定 $u_{01}=100$、$u_{10}=0$，令两个中间效用之和为 $100$，并建议 $u_{11}>u_{00}$。（PDF 第 8 页）

令 $U^{\max}=\max_j U_j$。给定临床容差 $\delta>0$，目标剂量为效用距最大值不超过 $\delta$ 的**最低剂量**：

$$
d^*=\underset{d_j}{\arg\min}\{U_j\ge U^{\max}-\delta\}.
$$

（PDF 第 8–9 页）

## 2. 分界点、假设与后验比较量

$J$ 个有序剂量有 $J-1$ 个内部相邻分界点。对 $k=1,\ldots,J-1$，定义

$$
\mathcal D_k^L=\{d_1,\ldots,d_k\},\qquad
\mathcal D_k^U=\{d_{k+1},\ldots,d_J\},
$$

$$
U_k^L=\max_{d_j\in\mathcal D_k^L}U_j,\qquad
U_k^U=\max_{d_j\in\mathcal D_k^U}U_j.
$$

在每个分界点比较（PDF 第 9 页）：

$$
H_k^L:U_k^U-U_k^L\le\delta\quad\Longleftrightarrow\quad d^*\le d_k,
$$

$$
H_k^U:U_k^U-U_k^L>\delta\quad\Longleftrightarrow\quad d^*>d_k.
$$

$H_k^L$ 表示低剂量组已有足够高的效用；$H_k^U$ 表示目标剂量应位于高剂量组。后验比较量为

$$
\widehat\pi(k)
=\Pr(H_k^L\mid\mathcal D)
=\Pr(U_k^U-U_k^L\le\delta\mid\mathcal D)
=\Pr(d^*\le d_k\mid\mathcal D).
$$

由于 $\{d^*\le d_k\}$ 随 $k$ 嵌套扩大，$\widehat\pi(k)$ 单调不减。PDF 约定 $\widehat\pi(0)=0$、$\widehat\pi(J)=1$；这两个端点不是额外的内部检验点。（PDF 第 9 页）

## 3. 通用三向判定

给定 $0<\lambda_L<\lambda_U<1$，对每个内部比较点按下表判定（PDF 第 10 页）：

| 条件 | 判定 | 对剂量的含义 |
|---|---|---|
| $\widehat\pi(k)\le\lambda_L$ | 拒绝 $H_k^L$，优效方向 | $d^*>d_k$；低端 $d_1,\ldots,d_k$ 不足 |
| $\lambda_L<\widehat\pi(k)<\lambda_U$ | Consider | 暂不作方向性判断 |
| $\widehat\pi(k)\ge\lambda_U$ | 拒绝 $H_k^U$，非劣效方向 | $d^*\le d_k$；高端 $d_{k+1},\ldots,d_J$ 不必要 |

因后验比较量单调不减，优效、Consider、非劣效结论依次占据从低到高的分界点区域。若不设置 Consider 区域，PDF 允许将两阈值合并为单一阈值 $\lambda$。（PDF 第 9–10 页）

## 4. 不设 Consider 区域时的第二阶段检验

不设 Consider 区域时，使用单一阈值 $\lambda$。第一阶段确定保留区间 $d_{k_L},\ldots,d_{k_H}$ 后，第二阶段结束时以全部数据 $\mathcal D_2$ 重新计算相应分界点的后验概率 $F_2(k)$，并检验第一阶段尚未作出判断的分界点。PDF 第 11 页给出的规则为：

$$
F_2(k)\ge\lambda
\quad\Longrightarrow\quad
\text{拒绝 }H_k^S,\quad d^*=d_k;
$$

若所有待检验的分界点均满足

$$
F_2(k)<\lambda,
$$

则拒绝 $H_k^N$，并取保留区间的最高剂量 $d^*=d_{k_H}$。PDF 利用 $F_2(k)$ 关于 $k$ 单调不减的性质说明，推荐剂量以下支持更高剂量优效的结论，推荐剂量以上支持较低剂量非劣效的结论。（PDF 第 11 页）

该情形将两阶段检验中的阈值合并为单个 $\lambda$；第二阶段使用全部累积数据更新后验概率。PDF 未在此处给出 $\lambda$ 的具体取值。（PDF 第 10–11 页）

## 5. 单次比较的输入与输出

**输入：** 按剂量大小排序的 $J$ 个剂量、其联合结局概率的后验分布、效用权重、$\delta$、$\lambda_L$ 与 $\lambda_U$。

1. 对各剂量计算效用 $U_j$ 的后验分布。
2. 对每个内部 $k$ 计算 $U_k^L$、$U_k^U$，再计算 $\widehat\pi(k)$。
3. 按第 3 节判定各分界点，并依据第 6 节的索引约定得到候选剂量区间。
4. 输出各分界点的 $\widehat\pi(k)$、判定类别和候选区间。若 $J=1$，则没有内部比较点，区间仅含该剂量。

这是通用假设检验流程；给定当前后验分布后即可执行，不依赖试验阶段。PDF 未指定 $\widehat\pi(k)$ 的具体数值积分或 Monte Carlo 估计式。（PDF 第 9–11 页）

## 6. 分界点判定对应的剂量区间

PDF 第 11 页给出区间索引定义：

$$
k_L=\arg\min_k\{F_1(k)>\lambda_1\},\qquad
k_H=\arg\max_k\{F_1(k)<\lambda_2\}.
$$

分界点为 $k=1,\ldots,J-1$。原文规定无优效结论时 $k_L=1$、无非劣效结论时 $k_H=J$。低端不足剂量为 $d_1,\ldots,d_{k_L-1}$，高端不必要剂量为 $d_{k_H+1},\ldots,d_J$；保留区间为

$$
\{d_{k_L},\ldots,d_{k_H}\}.
$$

若 $k_L<k_H$，保留剂量进入第二阶段；若 $k_L=k_H$，只剩一个剂量并推荐该剂量。（PDF 第 11 页）
