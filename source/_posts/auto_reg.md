---
title: 对自回归形式白化滤波的初步筛选
date: 2026-12-24 20:37:52
categories: 时间序列处理
mathjax: true
description: 利用自回归滤波器的特性初步筛选滤波器的阶数
---

# 模型的统计特性

## 平稳性

自回归（AR）滤波器在时域和 Z 域的典型形式分别是
$$
r_n = \sum_{k=1}^p a_k r_{n-k} + x_n \quad,\quad \frac{R(z)}{X(z)} = \frac{1}{1-\sum_{k=1}^p a_kz^{-k}} = \frac{z^p}{z^p - \sum_{k=1}^p a_kz^{p-k}}
$$
滤波器在原点处有一个 $p$ 阶零点，另外还有 $p$ 个极点，它们是分母多项式 $D(z) = z^p - \sum_{k=1}^p a_kz^{p-k}$ 的根

这种有理滤波器 BIBO 稳定的充要条件是**所有极点都位于单位圆内**。在这种情况下 $\left|\sum_{k=1}^p a_k e^{-jk\omega}\right| < 1$ ，因而可以在单位圆上将传递函数进行 Taylor 展开成无限冲激响应（IIR）的形式：
$$
\frac{R(e^{j\omega})}{X(e^{j\omega})} = 1 + \sum_{k=1}^{\infty} c_k e^{-jk\omega} \quad\Rightarrow\quad r_n = r_n + \sum_{k=1}^{\infty} c_k x_{n-k}
$$
对于所有的线性定常滤波器，BIBO 稳定的普遍性充要条件是**单位冲激响应绝对可和**，对应到上式也就是说：$1 + \sum_{k=1}^\infty |c_k|$ 是收敛的

之后总是考虑 BIBO 稳定的滤波器，并设 $x_n = a_0 + \epsilon_n$ ，这里 $a_0$ 是一个恒定偏置，$\epsilon_n$ 是一个广义平稳的白噪声。这里称 $r_n$ 是**由该 AR 滤波器生成的随机过程**，它的期望是
$$
\mathrm{E}(r_n) = a_0\left( 1 + \sum_{k=1}^\infty c_k \right) \leq a_0\left( 1 + \sum_{k=1}^\infty |c_k| \right)
$$
这个式子是收敛的，并且是个不随 $n$ 变化的值，因而 $r_n$ 的期望是平稳的

再看自协方差，在期望已经平稳的情况下，记 $\mathrm{Cov}(\epsilon_n, l) = \sigma^2\delta_{l0}$ ，那么 $r_n$ 的自协方差是
$$
\mathrm{Cov}(r_n, l) = \mathrm{E}\left\{ \left[ r_n - \mathrm{E}(r_n)\right] \cdot \left[ r_{n-l} - \mathrm{E}(r_{n-l})\right] \right\} = \left( c_l + c_{-l}+ \sum_{k=1}^\infty c_kc_{k-l} \right) \sigma^2
$$
同样地，它并不依赖于 $n$ ，并且括号内的卷积也是收敛的，因而 $r_n$ 的自协方差也是平稳的。所以

{% note primary %}

**AR 过程的广义平稳性**：一个由 BIBO 稳定的 AR 滤波器生成的随机过程 $r_n$ 是广义平稳的

{% endnote %}

系数集 $\{c_k\}$ 是 IIR 形式的单位冲激响应系数，但它的信息量与有限长的 $\{a_k\}$ 是一致的，所以一般将期望和自协方差直接用含系数集 $\{a_k\}$ 的形式表示。这样，利用平稳性不难得到
$$
\mu = \mathrm{E}(r_n) = \frac{a_0}{1-\sum_{k=1}^p a_k}
$$
记 $y_n = r_n -\mu$ ，可以验证这个过程服从完全一致的 AR 模型
$$
y_n = \sum_{k=1}^p a_k y_{n-k} + \epsilon_n
$$
因而 $r_n$ 和 $y_n$ 具有一致的自协方差，表示为
$$
\Gamma(l) = \mathrm{E}(y_ny_{n-l}) = \sum_{k,k'} a_{k}a_{k'} \mathrm{E}(y_{n-k}y_{n-l-k'})
$$


## 偏自相关函数

# 模型的初筛

## 定阶

## 参数估计
