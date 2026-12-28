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
\mathrm{Var}(r_n) = \boldsymbol{\beta}^{(l-1)T} \boldsymbol{\Gamma}^{(l-1)}\boldsymbol{\beta}^{(l-1)} + \mathrm{Var}\left( e_{n}^{(l-1)} \right) \quad,\quad \mathrm{Var}(r_{n-l}) = \boldsymbol{\beta}^{\prime(l-1)T} \boldsymbol{\Gamma}^{(l-1)}\boldsymbol{\beta}^{\prime(l-1)} + \mathrm{Var}\left( e_{n-l}^{\prime(l-1)} \right)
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

## 渐近检验

在实际中，PACF 是通过样本值估计得到的，因而即使对于 AR(p) 过程，其 PACF 也一般不会在 $l > p$ 之后完全等于零

记 $y_n = r_n - \mu$ 是扣除均值之后的零期望 AR(p) 过程，样本 PACF $\widehat{\tilde{\rho}(l)} = \hat{\beta}^{(l)}_l$ 一般通过直接求解样本 Y-W 方程得到，即
$$
\left[\begin{matrix}
\hat{\Gamma}(0) & \cdots & \hat{\Gamma}(l-1) \\ \vdots & \ddots & \vdots \\ \hat{\Gamma}(l-1) & \cdots & \hat{\Gamma}(0)
\end{matrix}\right]
\left[\begin{matrix}
\hat{\beta}_1^{(l)} \\ \vdots\\ \hat{\beta}_{l}^{(l)}
\end{matrix}\right]
= \left[\begin{matrix}
\hat{\Gamma}(1) \\ \vdots\\ \hat{\Gamma}(l)
\end{matrix}\right] \quad,\mathrm{i.e.}\quad \hat{\boldsymbol{\Gamma}}^{(l)}\hat{\boldsymbol{\beta}}^{(l)} = \hat{\boldsymbol{\gamma}}^{(l)}
$$
将回归系数的样本估计值与真值相减，记 $\Delta \hat{\boldsymbol{\beta}}^{(l)} = \hat{\boldsymbol{\beta}}^{(l)} - \boldsymbol{\beta}^{(l)} $ ，那么将会有
$$
\hat{\boldsymbol{\Gamma}}^{(l)}\Delta \hat{\boldsymbol{\beta}}^{(l)} = \hat{\boldsymbol{\epsilon}}^{(l)} \quad,\quad \hat{\boldsymbol{\epsilon}}^{(l)} =
\frac{1}{n}\sum_n \left[\begin{matrix}
y_{n-1}\left( y_n - \sum_{k=1}^l \beta^{(l)}_k y_{n-k} \right) \\ \vdots\\ y_{n-l}\left( y_n - \sum_{k=1}^l \beta^{(l)}_k y_{n-k} \right)
\end{matrix}\right]
= \left[\begin{matrix}
\widehat{e_n^{(l)}y_{n-1}} \\ \vdots\\ \widehat{e_n^{(l)}y_{n-l}}
\end{matrix}\right]
$$
对于 AR(p) 过程，当  $l > p$ 时，始终有 $e_n^{(l)} = e_n^{(p)}$ ；因此可以将这个方程重新分块写为
$$
\left[\begin{matrix}
\hat{\boldsymbol{\Gamma}}^{(l-1)} & \hat{\boldsymbol{\gamma}}^{\prime(l-1)} \\ \hat{\boldsymbol{\gamma}}^{\prime(l-1)T} & \hat{\Gamma}(0)
\end{matrix}\right]
\left[\begin{matrix}
\Delta\hat{\boldsymbol{\beta}}^{\prime(l)} \\ \Delta\hat{\beta}_{l}^{(l)}
\end{matrix}\right]
= \left[\begin{matrix}
\hat{\boldsymbol{\epsilon}}^{(l-1)} \\ \widehat{e_n^{(p)}y_{n-l}}
\end{matrix}\right] \quad\Rightarrow\quad
\begin{cases}
\hat{\boldsymbol{\Gamma}}^{(l-1)} \Delta\hat{\boldsymbol{\beta}}^{\prime(l)} + \Delta\hat{\beta}_{l}^{(l)}\hat{\boldsymbol{\gamma}}^{\prime(l-1)} = \hat{\boldsymbol{\epsilon}}^{(l-1)} \\[6pt]
\hat{\boldsymbol{\gamma}}^{\prime(l-1)T} \Delta\hat{\boldsymbol{\beta}}^{\prime(l)} + \Delta\hat{\beta}_{l}^{(l)}\hat{\Gamma}(0) = \widehat{e_n^{(p)}y_{n-l}}
\end{cases}
$$
这里 $\hat{\boldsymbol{\gamma}}^{\prime(l-1)}$ 是 $\hat{\boldsymbol{\gamma}}^{(l-1)}$ 的倒序排列，。由第一式可以得到 $\Delta\hat{\boldsymbol{\beta}}^{\prime(l)} = \hat{\boldsymbol{\Gamma}}^{(l-1)\ -1}\hat{\boldsymbol{\epsilon}}^{(l-1)} - \Delta\hat{\beta}_{l}^{(l)}\hat{\boldsymbol{\Gamma}}^{(l-1)\ -1}\hat{\boldsymbol{\gamma}}^{\prime(l-1)}$ ，再代入第二式得到
$$
\Delta\hat{\beta}_{l}^{(l)} = \frac{ \widehat{e_n^{(p)}y_{n-l}} - \hat{\boldsymbol{\gamma}}^{\prime(l-1) T}\hat{\boldsymbol{\Gamma}}^{(l-1)\ -1}\hat{\boldsymbol{\epsilon}}^{(l-1)} }{ \hat{\Gamma}(0) - \hat{\boldsymbol{\gamma}}^{\prime(l-1) T}\hat{\boldsymbol{\Gamma}}^{(l-1)\ -1}\hat{\boldsymbol{\gamma}}^{\prime(l-1)} }
$$

___

关于表达式里的分子，由于 $\hat{\boldsymbol{\Gamma}}^{(l-1)}\hat{\boldsymbol{\beta}}^{(l-1)} = \hat{\boldsymbol{\gamma}}^{(l-1)}$ ，那么

- 首先 $\boldsymbol{\Gamma}^{(l-1)}$ 是对称的，因此 $\hat{\boldsymbol{\beta}}^{(l-1) T}\hat{\boldsymbol{\Gamma}}^{(l-1)} = \hat{\boldsymbol{\gamma}}^{(l-1) T}$ 
- 并且 $\boldsymbol{\Gamma}^{(l-1)}$ 也是 Toeplitz 矩阵，所以对 $\hat{\boldsymbol{\beta}}^{(l-1)}, \hat{\boldsymbol{\gamma}}^{(l-1)}$ 倒序之后方程依然成立

所以就有 $\hat{\boldsymbol{\beta}}^{\prime(l-1) T} = \hat{\boldsymbol{\gamma}}^{\prime(l-1) T} \hat{\boldsymbol{\Gamma}}^{(l-1)\ -1}$ ，因而代入就得到完整的分子是
$$
\widehat{e_n^{(p)}y_{n-l}} - \hat{\boldsymbol{\gamma}}^{\prime(l-1) T}\hat{\boldsymbol{\Gamma}}^{(l-1)\ -1}\hat{\boldsymbol{\epsilon}}^{(l-1)} = \frac{1}{n}\sum_{n} e_n^{(p)} \left( y_{n-l} - \sum_{k=1}^{l-1} \beta^{(l-1)}_k y_{n-l+k} \right) = \frac{1}{n} \sum_{n} e_n^{(p)} e_{n-l}^{\prime(l-1)}
$$
而式中的分母 $\hat{\Gamma}(0) - \hat{\boldsymbol{\gamma}}^{\prime(l-1) T}\hat{\boldsymbol{\Gamma}}^{(l-1)\ -1}\hat{\boldsymbol{\gamma}}^{\prime(l-1)}$ 随着 $n \rightarrow \infty$ 趋向于 $\mathrm{Var}\left(e_n^{(l-1)} \right)$ ，这是因为对于真值 $\Gamma(0)$ 有
$$
\Gamma(0) = \mathrm{Var}(r_n) = \boldsymbol{\beta}^{(l-1)T} \boldsymbol{\Gamma}^{(l-1)}\boldsymbol{\beta}^{(l-1)} + \mathrm{Var}\left( e_{n}^{(l-1)} \right) = \boldsymbol{\gamma}^{(l-1)T} \boldsymbol{\Gamma}^{(l-1)\ -1}\boldsymbol{\gamma}^{(l-1)} + \mathrm{Var}\left( e_{n}^{(l-1)} \right)
$$
这里 $\boldsymbol{\gamma}^{(l-1)T} \boldsymbol{\Gamma}^{(l-1)\ -1}\boldsymbol{\gamma}^{(l-1)} = \boldsymbol{\gamma}^{\prime(l-1)T} \boldsymbol{\Gamma}^{(l-1)\ -1}\boldsymbol{\gamma}^{\prime(l-1)}$ ，同样因为 $\boldsymbol{\Gamma}^{(l-1)}$ 是对称的 Toeplitz 矩阵

由于方差的样本估计与真值之间误差的方差具有 $n^{-1}$ 的量级，因而误差标准差在 $O_p(n^{-1/2})$ 量级上；而对于 AR(p) 过程，在 $l> p$ 的情况下始终有 $\mathrm{Var}\left( e_{n}^{(l-1)} \right) = \mathrm{Var}\left(e_n^{(p)} \right)$ ，记为 $\sigma_e^2$ 

___

现在 $\hat{\beta}_{l}^{(l)} = \beta_{l}^{(l)} + \Delta\hat{\beta}_{l}^{(l)}$ ，对于 $l > p$ 的情况真值 $\beta_{l}^{(l)} = 0$ ，所以将有
$$
\widehat{\tilde{\rho}(l)} = \hat{\beta}_{l}^{(l)} = \frac{1}{n\sigma_e^2} \sum_{n} e_n^{(p)} e_{n-l}^{\prime(l-1)} + O_p(n^{-1/2})
$$
对于 AR(p) 过程，当 $l> p$ 时后向自回归残差 $e_{n-l}^{\prime(l-1)} = e^{(p)}_{n-l+p}$ ，因此 $e_{n-l}^{\prime(l-1)}$ 和 $e_n^{(p)}$ 是线性无关的，不同的 $e_{n-l}^{\prime(l-1)}$ 之间也是线性无关的

记 $\mathcal{F}_{n-1}$ 是所有过去测量值 $\{ r_{n-1}, r_{n-2}, \cdots \}$ 的所有子集，在已知 $\mathcal{F}_{n-1}$ 的条件下，PACF 的条件期望是
$$
\mathrm{E}\left( \left. \hat{\beta}_{l}^{(l)} \right|\mathcal{F}_{n-1} \right) \overset{\mathrm{p}}{\longrightarrow} \frac{1}{n\sigma_e^2} \sum_{n} e_{n-l}^{\prime(l-1)} \mathrm{E}\left( \left. e_n^{(p)} \right|\mathcal{F}_{n-1} \right) = 0
$$
不同 $\beta_{l}^{(l)}$ 之间的条件协方差则是
$$
\begin{aligned}
\mathrm{Cov}\left( \left. \beta_{l}^{(l)}, \beta_{m}^{(m)} \right| \mathcal{F}_{n-1} \right) & \overset{\mathrm{p}}{\longrightarrow} \frac{1}{n^2\sigma_e^4} \sum_{n,n'} \mathrm{E}\left( \left. e_n^{(p)} e_{n'}^{(p)} \right| \mathcal{F}_{n-1} \right)\mathrm{E}\left( \left. e_{n-l}^{\prime(l-1)} e_{n'-m}^{\prime(m-1)} \right| \mathcal{F}_{n-1} \right) \\[8pt]
&= \frac{1}{n^2\sigma_e^2} \sum_{n} \mathrm{Var}\left( \left. e_{n-l}^{\prime(l-1)}\right| \mathcal{F}_{n-1} \right) \delta_{lm}
\end{aligned}
$$
考虑到 $e_{n-l}^{\prime(l-1)} = e^{(p)}_{n-l+p}$ ，那么 $\mathrm{Cov}\left( \left. \beta_{l}^{(l)}, \beta_{m}^{(m)} \right| \mathcal{F}_{n-1} \right) \overset{\mathrm{p}}{\longrightarrow} \delta_{lm}/n$ ；应用鞅中心极限定理即可得到

{% note primary %}

**Quenouille 定理**：对于一个广义平稳的 AR(p) 过程 $r_n$ ，记它的 PACF 样本估计值为 $\hat{\beta}_{l}^{(l)}$ ，那么 $l>p$ 的 PACF 渐近服从
$$
\left[\begin{matrix}
\hat{\beta}_{p+1}^{(p+1)} \\ \vdots\\ \hat{\beta}_{h}^{(h)} 
\end{matrix}\right]
\overset{\mathrm{d}}{\longrightarrow} N\left( 0, \frac{1}{n}\boldsymbol{I}_{h-p} \right)
$$
{% endnote %}

因而对于一个 AR(p) 过程，如下 **Quenouille 统计量**应当服从 $\chi^2$ 分布
$$
\mathcal{Q}_{p,h} = n\sum_{l=p+1}^{h} \left. \hat{\beta}_{l}^{(l)} \right.^2 \sim \chi^2(h-p)
$$
以上推导完全可以参见<span style="color:#417FBE; font-style:italic">S. Ku and E. Seneta, "Quenouille-type Theorem on Autocorrelations," Ann. Inst. Statist. Math., vol. 48, pp. 621(1996).</span> 总之现在可以构造一个假设检验

{% note warning %}

**Quenouille 检验**：

1. 做出原假设 $H_0: r_n$ 是一个 AR(p) 过程 
2. 计算 $\hat{\beta}_{p+1}^{(p+1)}, \cdots, \hat{\beta}_{h}^{(h)}$ ，并构造 Quenouillle 统计量 $\mathcal{Q}_{p,h}$ 
3. 如果 $F_{\chi^2}(\mathcal{T}) < 1-\alpha$ ，那么就可以断言：原假设有 $\alpha$ 的可能显著成立

{% endnote %}
