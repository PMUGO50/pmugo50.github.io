---
title: 线性条件变量对相关性的后验修正
date: 2026-12-24 20:37:52
categories: 时间序列处理
mathjax: true
description: 在已知线性条件变量的情况下，对两个变量之间相关性的修正作用
---

# 线性回归

## 回归原则

将平稳随机过程作为向量，并将协方差作为内积 $\Braket{\cdot,\cdot}$ ，那么可以很自然地构造一个内积空间。不难验证协方差具有内积所应具有的所有性质

设观测到一个随机过程 $r_n$ ，以及若干其它过程 $x^{(k)}_n$ ，线性回归的目的是：用这些 $x^{(k)}_n$ 作为解释变量，以线性组合的形式构造对 $r_n$ 的最优预测。将构造的最优预测记为 $\hat{r}_n$ ，并将回归残差记为 $e_n$ ，那么
$$
r_n = \hat{r}_n + e_n \quad,\quad \hat{r}_n = \beta_0 + \sum_{k=1}^p \beta_k x^{(k)}_n
$$
毫无疑问所有 $x^{(k)}_n$ 张成一个 $p$ 维的线性子空间

所谓”最优预测“是指以内积衡量的误差距离 $\| r_n - \hat{r}_n \|^2$ 最短。现在记 $r_n$ 在该子空间上的正交投影是 $Pr_n$ ，它满足 $\Braket{Pr_n, (I-P)r_n} = 0$ ，$I$ 是单位算子；接下来，勾股定理表明 $\| r_n - \hat{r}_n \|^2 = \| r_n - Pr_n \|^2 + \| Pr_n - \hat{r}_n \|^2$ ，因而最优预测要求 $\hat{r}_n = Pr_n$ ，也即 $e_n = (I-P)r_n$ ，或者说
$$
\Braket{\hat{r}_n, e_n} = \mathrm{Cov}(\hat{r}_n, e_n) = 0
$$
将 $e_n$ 重新写为 $r_n - \hat{r}_n$ ，并将协方差展开就得到
$$
\sum_{k=1}^p \beta_k \left[ \mathrm{Cov}\left( x^{(k)}_n, r_n \right) - \sum_{k'=1}^p \beta_{k'} \mathrm{Cov}\left( x^{(k)}_n, x^{(k')}_n \right) \right] = 0
$$
由于 $\beta_k$ 不会全部为零——否则就无需做回归了——所以上式实际上是一个矩阵方程
$$
\mathrm{Cov}(\boldsymbol{x}_n, \boldsymbol{x}_n) \boldsymbol{\beta} = \mathrm{Cov}(\boldsymbol{x}_n, r_n)
$$
它的解就是线性回归系数 $\boldsymbol{\beta}$ ，至于 $\beta_0$ 则由期望来确定。一般认为**残差应当是零均值**的，因为如若不然，就总可以将均值分离到 $\beta_0$ 当中去，因此
$$
\beta_0 = \mathrm{E}(r_n) - \sum_{k=1}^p \beta_k \mathrm{E}\left(x^{(k)}_n\right)
$$

___

特别地，对于单解释变量的情况，即 $r_n = \beta_0 + \beta_1 x_n + e_n$ ，最优预测要求
$$
\beta_1 = \frac{\mathrm{Cov}(x_n, r_n)}{\mathrm{Var}(x_n)} \quad,\quad \beta_0 = \mathrm{E}(r_n) - \beta_1 \mathrm{E}\left(x_n\right)
$$
在实际中用样本矩作为总体矩的相合估计，那么上式成为一般常见的线性最小二乘回归
$$
\hat{\beta}_1 = \frac{\sum_{n=1}^N x_nr_n - \bar{x}\bar{r}}{\sum_{n=1}^N x_n^2- \bar{x}^2} \quad,\quad \hat{\beta}_0 = \bar{r} - \beta_1 \bar{x}
$$

___

## 回归后的剩余相关性

对于两个随机过程 $r_n, v_n$ ，由于它们都位于内积空间中，因此线性相关系数自然地被定义为内积的角度余弦值，即
$$
\rho = \frac{\Braket{r_n, v_n}}{\|r_n\|\|v_n\|} = \frac{\mathrm{Cov}(r_n, v_n)}{\mathrm{Var}(r_n)\mathrm{Var}(v_n)}
$$
在没有任何其它信息的情况下，这样衡量两个随机过程之间的线性相关性显然是很合适的。不过如果能够测量到其它的线性解释变量，并对 $r_n, v_n$ 分别进行回归，那么情况就有所不同。因为既然已知了新的信息，就没有道理不重新衡量这两个过程之间的相关性

在存在线性解释变量的情况下，$r_n, v_n$ 之间的线性相关性可以分为两部分：

1. 经由共同的线性解释变量关联带来的相关性
2. 回归残差之间的相关性

在已经求得回归系数的情况下，前者是可以用回归方程来表示的，因而重要的是后者，即残差之间的相关性。假设它们的最优回归方程分别是

$$
r_n = \beta_{r0} + \sum_{k=1}^p \beta_{rk} x^{(k)}_n + e_{rn} \quad,\quad v_n = \beta_{v0} + \sum_{k=1}^p \beta_{vk} x^{(k)}_n + e_{vn}
$$

那么称残差之间的相关系数为**偏相关系数**，即
$$
\tilde{\rho} = \frac{\Braket{e_{rn}, e_{vn}}}{\|e_{rn}\|\|e_{vn}\|} = \frac{\mathrm{Cov}(e_{rn}, e_{vn})}{\sqrt{ \mathrm{Var}(e_{rn})\mathrm{Var}(e_{vn})} }
$$


# 自回归滤波

## 偏自相关函数

如果在回归方程中 $x_n^{(k)} = r_{n-k}$ ，那么方程被称为自回归（AR）方程，它也可以被视为一个滤波器：
$$
r_n = \hat{r}_n + e_n \quad,\quad \hat{r}_n = \beta_0 + \sum_{k=1}^p \beta_k r_{n-k}
$$
在最优回归下 $e_n$ 与 $r_{n-1},\cdots,r_{n-p}$ 线性无关

>  在当前阶段，还并没有限定 $e_n$ 是白噪声，也完全允许 $e_n$ 和更远的 $r_{n-k}$ 有线性相关性

同样地，也可以做后向自回归滤波，只不过最大阶数有所限定，即
$$
r_{n-l} = \hat{r}_{n-l} + e'_{n-l} \quad,\quad \hat{r}_{n-l} = \beta'_0 + \sum_{k=1}^l \beta'_k r_{n-l+k}
$$

这样的话就可以看出，$r_n$ 和 $r_{n-l}$ 有共同的线性解释变量 $r_{n-1},\cdots,r_{n-l+1}$ ，因而如果将这两个量分别写为共同解释变量的最优回归，即
$$
r_n = \beta_0^{(l-1)} + \sum_{k=1}^{l-1} \beta_k^{(l-1)} r_{n-k} + e_n^{(l-1)} \quad,\quad r_{n-l} = \beta_0^{\prime(l-1)} + \sum_{k=1}^{l-1} \beta_k^{\prime(l-1)} r_{n-l+k} + e_{n-l}^{\prime(l-1)}
$$
它们之间的偏相关系数也被称为**偏自相关函数（PACF）** 
$$
\tilde{\rho}(l) = \frac{\Braket{ e_{n}^{(l-1)}, e_{n-l}^{\prime(l-1)} }}{ \left\| e_{n}^{(l-1)} \right\|\left\| e_{n-l}^{\prime(l-1)} \right\| } = \frac{\mathrm{Cov}\left( e_{n}^{(l-1)}, e_{n-l}^{\prime(l-1)} \right)}{\sqrt{ \mathrm{Var}\left( e_{n}^{(l-1)} \right)\mathrm{Var}\left( e_{n-l}^{\prime(l-1)} \right)} }
$$
这意味着可以将 $e_n^{(l-1)}$ 写为
$$
e_n^{(l-1)} = \tilde{\rho}(l)\sqrt{\frac{\mathrm{Var}\left( e_{n}^{(l-1)} \right)}{\mathrm{Var}\left( e_{n-l}^{\prime(l-1)} \right)}} e_{n-l}^{\prime(l-1)} + e_n^{(l)}
$$
这里 $e_n^{(l)}$ 是与 $e_{n-l}^{\prime(l-1)}$ 正交的误差向量

___

考虑 $r_n$ 广义平稳的情况，即期望 $\mu = \mathrm{E}(r_n)$ 和自协方差 $\Gamma(l) = \mathrm{Cov}(r_n, r_{n-l})$ 不依赖于具体的时刻 $n$ ，那么按照 $e_n^{(l-1)}$ 与所有 $r_{n-1},\cdots,r_{n-l+1}$ 的正交性， $r_n$ 的最优回归系数由如下矩阵方程解出
$$
\left[\begin{matrix}
\Gamma(0) & \cdots & \Gamma(l-2) \\ \vdots & \ddots & \vdots \\ \Gamma(l-2) & \cdots & \Gamma(0)
\end{matrix}\right]
\left[\begin{matrix}
\beta_1^{(l-1)} \\ \vdots\\ \beta_{l-1}^{(l-1)}
\end{matrix}\right]
= \left[\begin{matrix}
\Gamma(1) \\ \vdots\\ \Gamma(l-1)
\end{matrix}\right]
$$
这个方程被称为 **Yule-Walker 方程**。关于 $r_{n-l}$ 的回归系数求解方程完全一致，因而得到 $\beta_k^{\prime(l-1)} = \beta_k^{(l-1)}$ ；再求 $r_n, r_{n-l}$ 的方差，得到
$$
\mathrm{Var}(r_n) = \boldsymbol{\beta}^{(l-1)T} \boldsymbol{\Gamma}\boldsymbol{\beta}^{(l-1)} + \mathrm{Var}\left( e_{n}^{(l-1)} \right) \quad,\quad \mathrm{Var}(r_{n-l}) = \boldsymbol{\beta}^{\prime(l-1)T} \boldsymbol{\Gamma}\boldsymbol{\beta}^{\prime(l-1)} + \mathrm{Var}\left( e_{n-l}^{\prime(l-1)} \right)
$$
由于过程的平稳性，$\mathrm{Var}(r_n) =\mathrm{Var}(r_{n-l}) =\Gamma(0)$ ，所以这也要求 $\mathrm{Var}\left( e_{n}^{(l-1)} \right) = \mathrm{Var}\left( e_{n-l}^{\prime(l-1)} \right)$ 

___

于是对于广义平稳的 $r_n$ 就有 $e_n^{(l-1)} = \tilde{\rho}(l) e_{n-l}^{\prime(l-1)} + e_n^{(l)}$ ，将之代入 $r_n$ 中得到
$$
r_n = \left[\beta_0^{(l-1)} - \tilde{\rho}(l)\beta_0^{\prime(l-1)} \right] + \sum_{k=1}^{l-1} \left[ \beta_k^{(l-1)} - \tilde{\rho}(l)\beta_{l-k}^{\prime(l-1)} \right] r_{n-k} + \tilde{\rho}(l) r_{n-l} + e_n^{(l)}
$$
这是一个 $l$ 阶 AR 滤波器，它可以再写成
$$
r_n = \beta_0^{(l)} + \sum_{k=1}^{l} \beta_k^{(l)} r_{n-k} + e_n^{(l)}
$$
那么就会有

{% note primary %}

**广义平稳过程的偏自相关函数**：给定一个广义平稳的过程 $r_n$ ，对它求 $l$ 阶最优线性自回归，最后一个回归系数 $\beta^{(l)}_l$ 正是 $r_n$ 的偏自相关函数 $\tilde{\rho}(l)$ 

{% endnote %}

## 滤波器的定阶

对一个平稳的 $r_n$ ，如果在求 $p$ 阶最优自回归之后，余下的残差 $e_n^{(p)}$ 是一个白噪声，那么称 $r_n$ 是一个 **AR(p) 过程**。它可以被视为一个有偏白噪声 $e_n^{(p)} + \beta_0$ 经过该 $p$ 阶 AR 滤波器得到的随机过程，即
$$
r_n = \hat{r}_n + e_n^{(p)} \quad,\quad \hat{r}_n = \beta_0^{(p)} + \sum_{k=1}^p \beta_k^{(p)} r_{n-k}
$$
实际上，可以将 $r_{n-1}$ 与 $e_{n}^{(p)}$ 做内积，得到
$$
0=\Braket{e_{n}^{(p)}, r_{n-1}} = \sum_{k=1}^p \beta_k^{(p)} \Braket{e_{n}^{(p)}, r_{n-1-k}} + \Braket{e_{n}^{(p)}, e_{n-1}^{(p)}} = \beta_p^{(p)} \Braket{e_{n}^{(p)}, r_{n-1-p}}
$$
 这里利用了在最优自回归下 $e_n^{(p)}$ 与 $r_{n-1},\cdots,r_{n-p}$ 都线性无关，以及 $e_n^{(p)}$ 自身的白噪声特性。于是该式要求 $\Braket{e_{n}^{(p)}, r_{n-1-p}} = 0$ ，不断递推可以得到对于所有的 $k > 0$ 都有  $\Braket{e_{n}^{(p)}, r_{n-k}} = 0$ ，因此 $e_n^{(p)}$ 就不可能再表成有限个 $r_{n-k}$ 的非零线性组合， $e_n^{(p)}$ 也被称为**新息（innovation）** 

> 这可以被理解为：$e_n^{(p)}$ 不位于所有 $k>0$ 的 $r_{n-k}$ 张成的子空间内，$e_n^{(p)}$ 赋予了 $r_n$ 在全新维度上的分量

也就是说如果对 $r_n$ 求 $l > p$ 阶的最优自回归，将会有
$$
\beta_k^{(l)} = \begin{cases} \beta_k^{(p)} &, k\leq p \\ 0 &, k> p \end{cases}
$$
换句话说，对于一个 AR(p) 过程，**当 PACF 的阶数 $l > p$ 时就有 $\tilde{\rho}(l) = \beta_l^{(l)} = 0$** ；因而对于一个 AR 过程，通过获知它的 PACF ，就能够定出阶数 $p$ 

不过在实际中和其它矩一样，PACF 也是一个样本估计值。将 $l-1$ 阶自回归滤波的残差记为 $\hat{e}_n^{(l-1)}, \hat{e}_n^{\prime(l-1)}$ ，在过程平稳的情况下 PACF 的估计值就是
$$
\widehat{\tilde{\rho}(l)} = \frac{ \sum_{n} \hat{e}_{n}^{(l-1)}\hat{e}_{n-l}^{\prime(l-1)}/n }{\sum_{n} \hat{e}_{n}^{(l-1)\ 2}/n }
$$
对于一个 AR(p) 过程，当 $n \rightarrow \infty$ 时那些 $l > p$ 的 PACF 将渐近地趋向于独立的正态分布，即
$$
\left[\begin{matrix} \widehat{\tilde{\rho}(p+1)} \\ \vdots \\ \widehat{\tilde{\rho}(h)} \end{matrix}\right] \overset{\mathrm{d}}{\longrightarrow} N\left(0, \frac{1}{n}\boldsymbol{I}_{h-p} \right)
$$
有关这个结论，似乎从鞅中心极限定理出发可以给予严格的证明。另一种表述也可以见 <span style="color:#417FBE; font-style:italic">S. Ku and E. Seneta, "Quenouille-type Theorem on Autocorrelations," Ann. Inst. Statist. Math., vol. 48, pp. 621(1996).</span> 

不过总之这样可以构造一个 $\chi^2$ 统计量，用以检验 AR 过程的阶数

{% note warning %}

**Quenouille 检验**：对于一个随机过程 $r_n$ 记它的 PACF 估计值是 $\widehat{\tilde{\rho}(l)}$ ，做出原假设 $H_0:$ 随机过程 $r_n$ 是一个 AR(p) 过程，并构造如下 Quenouille 统计量
$$
\mathcal{Q} = \sum_{l=p+1}^h \widehat{\tilde{\rho}(l)}^2
$$
在原假设成立的情况下，Quenouille 统计量服从 $\chi^2(h-p)$ 分布；因而如果 $F_{\chi^2}(\mathcal{Q}) < 1 - \alpha$ ，就可以断言原假设有 $\alpha$ 的可能显著成立

{% endnote %}
