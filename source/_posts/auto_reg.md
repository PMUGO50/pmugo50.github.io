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
毫无疑问所有 $x^{(k)}_n$ 构成一个 $p$ 维的线性子空间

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
\mathbf{Cov}(\boldsymbol{x}_n, \boldsymbol{x}_n) \boldsymbol{\beta} = \mathbf{Cov}(\boldsymbol{x}_n, r_n)
$$
它的解就是线性回归系数 $\boldsymbol{\beta}$ ；至于 $\beta_0$ 则由期望来确定
$$
\beta_0 = \mathrm{E}(r_n) - \sum_{k=1}^p \beta_k \mathrm{E}\left(x^{(k)}_n\right) - \mathrm{E}(\epsilon_n)
$$

## 回归后的剩余相关性



# 自回归滤波

## 偏自相关函数

## 定阶的初筛
