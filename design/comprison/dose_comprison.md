# dose_comprison.R Function Reference

## 1. Function Descriptions

### 1.1 Shared input and utility conventions

Both public functions accept a posterior `fit` from `dose_borrowing()` or `dose_borrowing_fixed()`. `fit$dose` lists the **currently compared doses in increasing order**. Each of `fit$probability$p1` through `p4` is a posterior-draw-by-dose matrix; corresponding rows and columns must refer to the same draw and dose.

| Outcome | Joint event | Default utility |
|---|---|---:|
| `p1` | Toxicity and efficacy | 60 |
| `p2` | No toxicity and efficacy | 100 |
| `p3` | Toxicity and no efficacy | 0 |
| `p4` | No toxicity and no efficacy | 40 |

`utility` is a user-supplied named vector with entries `p1`, `p2`, `p3`, and `p4`; the table shows its default. The code divides the weighted sum by 100, so utilities expressed on the 0–100 scale yield dose utilities on the 0–1 scale. `delta` is the clinically acceptable difference on that resulting scale. For posterior draw $m$ and dose $j$,

$$
U_j^{(m)}=\frac{u_1p_{1j}^{(m)}+u_2p_{2j}^{(m)}+u_3p_{3j}^{(m)}+u_4p_{4j}^{(m)}}{100}.
$$

For each internal boundary $k=1,\ldots,J-1$, the lower group contains doses $1,\ldots,k$ and the upper group contains doses $k+1,\ldots,J$. The code estimates its posterior comparison probability from the $M$ matched draws:

$$
\widehat\pi(k)=\frac{1}{M}\sum_{m=1}^{M}
\mathbf{1}\!\left\{\max_{j>k}U_j^{(m)}-\max_{j\le k}U_j^{(m)}\le\delta\right\}.
$$

Every internal boundary appears in the returned `boundary` table. The mathematical endpoint conventions $\widehat\pi(0)=0$ and $\widehat\pi(J)=1$ are not additional comparison rows.

### 1.2 `.dose_comprison_posterior()`

```r
.dose_comprison_posterior(fit, delta, utility)
```

**Purpose:** Compute posterior utility draws and $\widehat\pi(k)$ for every internal boundary. This helper is called by both public functions.

**Return:** A list with `utility_draws`, an $M\times J$ matrix, and `pi`, a numeric vector ordered by boundary index $k=1,\ldots,J-1$. With one dose, `pi` is empty.

### 1.3 `dose_comprison_with_consider_region()`

```r
dose_comprison_with_consider_region(
  fit, delta, lambda_L, lambda_U,
  utility = c(p1 = 60, p2 = 100, p3 = 0, p4 = 40)
)
```

**Purpose:** Compare doses with a three-way decision at each internal boundary, using $\lambda_L<\lambda_U$.

| Condition | `decision` | Interpretation |
|---|---|---|
| $\widehat\pi(k)\le\lambda_L$ | `superiority` | The target lies above dose $k$ |
| $\lambda_L<\widehat\pi(k)<\lambda_U$ | `consider` | The boundary remains undecided |
| $\widehat\pi(k)\ge\lambda_U$ | `noninferiority` | The target is at or below dose $k$ |

The retained dose interval is indexed by

$$
k_L=1+\max\bigl(\{0\}\cup\{k:\widehat\pi(k)\le\lambda_L\}\bigr),\qquad
k_H=\min\bigl(\{J\}\cup\{k:\widehat\pi(k)\ge\lambda_U\}\bigr).
$$

**Return:** A list containing `dose`, `utility`, `delta`, `utility_draws`, `boundary`, `k_L`, `k_H`, and `retained_dose`. `boundary` has one row per internal boundary and columns `k`, `pi`, and `decision`. `retained_dose` is `fit$dose[k_L:k_H]`; indices refer to the currently compared dose set.

### 1.4 `dose_comprision_without_consider_region()`

```r
dose_comprision_without_consider_region(
  fit, delta, lambda,
  utility = c(p1 = 60, p2 = 100, p3 = 0, p4 = 40)
)
```

**Purpose:** Make a one-step, two-way comparison using a single threshold. Boundaries with $\widehat\pi(k)<\lambda$ receive `superiority`; those with $\widehat\pi(k)\ge\lambda$ receive `noninferiority`. Equality belongs to `noninferiority`.

The function sets $k_L=1+\max(\{0\}\cup\{k:\widehat\pi(k)<\lambda\})$ and $k_H=\min(\{J\}\cup\{k:\widehat\pi(k)\ge\lambda\})$. The nested boundary probabilities give $k_L=k_H$, so this comparison directly recommends that dose; it has no second-stage step.

**Return:** The same common fields as the function above, plus `recommended_index` and `recommended_dose`. `boundary` lists every internal boundary with its `k`, `pi`, and `decision`. The recommendation is `fit$dose[k_L]`.

With $J=1$, both functions return an empty `boundary` table and retain the only dose. The single-threshold function also recommends it.

## 2. Function Call Relationships

```mermaid
flowchart TD
    A[Borrowing-model posterior fit] --> B[dose_comprison_with_consider_region]
    A --> C[dose_comprision_without_consider_region]
    B --> D[.dose_comprison_posterior]
    C --> D
    D --> E[Posterior utility draws and pi for every internal boundary]
    B --> F[Three-way boundary decisions and retained dose interval]
    C --> G[Two-way boundary decisions and recommended dose]
```

This module uses an existing posterior fit. It does not generate patient outcomes or estimate the posterior distribution itself.
