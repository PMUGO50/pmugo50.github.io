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

设观测到一个随机过程 $r_n$ ，以及若干其它过程 $x^{(k)}_n$ ，线性回归的目的是：用这些 $x^{(k)}_n$ 作为解释变量，以线性组合的形式构造对 $r_n$ 的最优预测。将构造的最优预测记为 $\hat{r}_n$ ，并将回归残差记为 $\epsilon_n$ ，那么
$$
r_n = \hat{r}_n + \epsilon_n \quad,\quad \hat{r}_n = \beta_0 + \sum_{k=1}^p \beta_k x^{(k)}_n
$$
毫无疑问所有 $x^{(k)}_n$ 张成一个 $p$ 维的线性子空间

所谓”最优预测“是指以内积衡量的误差距离 $\| r_n - \hat{r}_n \|^2$ 最短。现在记 $r_n$ 在该子空间上的正交投影是 $Pr_n$ ，它满足 $\Braket{Pr_n, (I-P)r_n} = 0$ ，$I$ 是单位算子；接下来，勾股定理表明 $\| r_n - \hat{r}_n \|^2 = \| r_n - Pr_n \|^2 + \| Pr_n - \hat{r}_n \|^2$ ，因而最优预测要求 $\hat{r}_n = Pr_n$ ，也即 $\epsilon_n = (I-P)r_n$ ，或者说
$$
\Braket{\hat{r}_n, \epsilon_n} = \mathrm{Cov}(\hat{r}_n, \epsilon_n) = 0
$$
将 $\epsilon_n$ 重新写为 $r_n - \hat{r}_n$ ，并将协方差展开就得到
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

特别地，对于单解释变量的情况，即 $r_n = \beta_0 + \beta_1 x_n + \epsilon_n$ ，最优预测要求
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
\rho = \frac{\Braket{r_n, v_n}}{\sqrt{ \Braket{r_n, r_n} \Braket{v_n, v_n} }} = \frac{\mathrm{Cov}(r_n, v_n)}{\mathrm{Var}(r_n)\mathrm{Var}(v_n)}
$$
在没有任何其它信息的情况下，这样衡量两个随机过程之间的线性相关性显然是很合适的。不过如果能够测量到其它的线性解释变量，并对 $r_n, v_n$ 分别进行回归，那么情况就有所不同。因为既然已知了新的信息，就没有道理不重新衡量这两个过程之间的相关性

在存在线性解释变量的情况下，$r_n, v_n$ 之间的线性相关性可以分为两部分：

1. 经由共同的线性解释变量关联带来的相关性
2. 回归残差之间的相关性

在已经求得回归系数的情况下，前者是可以用回归方程来表示的，因而重要的是后者，即残差之间的相关性。假设它们的最优回归方程分别是

$$
r_n = \beta_{r0} + \sum_{k=1}^p \beta_{rk} x^{(k)}_n + \epsilon_{rn} \quad,\quad v_n = \beta_{v0} + \sum_{k=1}^p \beta_{vk} x^{(k)}_n + \epsilon_{vn}
$$

那么称残差之间的相关系数为**偏相关系数**，即
$$
\tilde{\rho} = \frac{\Braket{\epsilon_{rn}, \epsilon_{vn}}}{\sqrt{ \Braket{\epsilon_{rn}, \epsilon_{rn}} \Braket{\epsilon_{vn}, \epsilon_{vn}} }} = \frac{\mathrm{Cov}(\epsilon_{rn}, \epsilon_{vn})}{\mathrm{Var}(\epsilon_{rn})\mathrm{Var}(\epsilon_{vn})}
$$


# 自回归滤波

## 偏自相关函数

如果在回归方程中 $x_n^{(k)} = r_{n-k}$ ，那么方程被称为自回归（AR）方程，它也可以被视为一个滤波器：
$$
r_n = \hat{r}_n + \epsilon_n \quad,\quad \hat{r}_n = \beta_0 + \sum_{k=1}^p \beta_k r_{n-k}
$$
在最优回归下 $\epsilon_n$ 与所有 $k>0$ 的 $r_{n-k}$ 线性无关。如此一来，可以将 $r_n$ 视为由 $\epsilon_n$ 经过该 $p$ 阶线性滤波器得到的随机过程，称其为 AR(p) 过程

同样地，也可以做后向自回归滤波，只不过最大阶数有所限定，即
$$
r_{n-l} = \hat{r}_{n-l} + \epsilon_{n-l} \quad,\quad \hat{r}_{n-l} = \beta'_0 + \sum_{k=1}^l \beta'_k r_{n-l+k}
$$


## 定阶的初筛
