---
title: 独立平稳增量下的矩估计
date: 2026-11-30 21:25:37
categories: 时间序列处理
mathjax: true
description: 独立平稳增量过程以及对这种过程下各阶矩的估计
---

# 独立平稳增量

## 累积生成函数

## Lévy 过程

在[随机游走与白化](/2026/10/16/random_walk)中，Wiener 过程在不同时段内的增量 $\Delta x$ 是互相独立的，并且只要时段长度 $\Delta t$ 相同，就始终服从同样的正态分布 $N(\mu\Delta t, \sigma^2\Delta t)$ ；将这一概念进行推广到正态分布之外的情况：

- 独立性：对于任意 $t_{i_1}<t_{i_2}\leq t_{k_1}<t_{k_2}$ 时刻的一个随机过程增量 $\Delta r_i = r(t_{i_2})-r(t_{i_1}), \Delta r_k = r(t_{k_2})-r(t_{k_1})$ 互相独立
- 平稳性：增量 $\Delta r$ 的概率分布只取决于时差 $\Delta t$ ，而不取决于具体的时刻

这样的过程（再附带上一些数学上严格化需要的条件）被称为 **Lévy 过程**

在实际中一般关心的是对于一个特定的 $\Delta t$（比如陀螺仪输出的一秒，或是证券市场中的一天、一周），增量 $\Delta x$ 所具有的统计特性。其中特别地，前四阶矩是最受关注的。为此，首先来看一个特定时刻 $t = \sum_{i=1}^n \Delta t_n$ 下的 CGF
$$
K(\omega, t) = \ln \varphi(\omega, t) = \ln \left[ \int_{\mathbb{R}^n} \exp\left(-j\omega \sum_{i=1}^n \Delta x_i\right) \prod_{i=1}^n p(\Delta x_i) \mathrm{d}\Delta x_i\right] = \sum_{i=1}^n \ln \int_{-\infty}^{+\infty} e^{-j\omega \Delta x_i} p(\Delta x_i) \mathrm{d}\Delta x_i = \sum_{i=1}^n K_i(\omega, \Delta t_i)
$$
这里 $K_i(\omega, \Delta t_i)$ 是增量 $\Delta x_i$ 的 CGF ，它依赖于 $\Delta t_i$ ；对 CGF 进行 Taylor 展开，其系数就是累积量 $c_k$ ，即
$$
K(\omega,t) = \sum_{k=1}^\infty \frac{c_k(t)}{k!}(-j\omega)^k \quad,\quad c_k(t) = \sum_{i=1}^n c_{k,i}(\Delta t_i)
$$
当间隔划分 $\Delta t_i$ 足够小时，$c_k(t)$ 趋向于一个积分。那么如果它能够收敛到非零值，就必须有 $c_{k,i}(\Delta t_i) \propto \Delta t_i$ ，此时 $c_k(t) = \int_0^t \theta_k(\tau) \mathrm{d}\tau$ ；但又因为存在平稳性的要求，所以 $\theta_k(\tau)$ 只能是一个不依赖于具体时刻的常数。如此一来

{% note primary %}

**Lévy 过程的累积量**：若 $x(t)$ 是一个Lévy 过程，并且它的第 $k$ 阶累积量 $c_k(t)$ 存在，那么 $c_k(t) = \theta_k t$ ，这里 $\theta_k$ 是一个常数

{% endnote %}

由于累积量直接正比于过程的持续时间，所以先估计累积量，再用累积量得到各阶矩是比较合理的做法

# 矩估计

## 均值与方差

在[学生氏统计量的渐近分布](/2026/10/28/geometric_sharpe)中给出了累积量和各阶矩的关系。现在记 $r_i(\Delta t_i) = \Delta r_i$ ，对于一段时间 $\Delta t_i$ 有
$$
\begin{aligned}
& \theta_1\Delta t_i = \mathrm{E}(r_i) \quad,\quad \theta_2\Delta t_i = \mathrm{E}(r_i^2) - \mathrm{E}(r_i)^2 \\[6pt]
& \theta_3\Delta t_i = \mathrm{E}(r_i^3) - 3\mathrm{E}(r_i^2)\mathrm{E}(r_i) +2\mathrm{E}(r_i)^3 \\[6pt]
& \theta_4\Delta t_i = \mathrm{E}(r_i^4) - 4\mathrm{E}(r_i^3)\mathrm{E}(r_i) - 3\mathrm{E}(r_i^2)^2 + 12\mathrm{E}(r_i^2)\mathrm{E}(r_i)^2 - 6\mathrm{E}(r_i)^4
\end{aligned}
$$
更好的记法是将它们全部写成中心矩的形式：
$$
\begin{aligned}
& \theta_1\Delta t_i = \mathrm{E}(r_i) \quad,\quad \theta_2\Delta t_i = \mathrm{E}[(r_i - \mathrm{E}(r_i))^2] \\[6pt]
& \theta_3\Delta t_i = \mathrm{E}[(r_i - \mathrm{E}(r_i))^3] \quad,\quad \theta_4\Delta t_i = \mathrm{E}[(r_i - \mathrm{E}(r_i))^4] - 3\mathrm{E}[(r_i - \mathrm{E}(r_i))^2]
\end{aligned}
$$
一阶累积量就是期望，它是容易处理的。和一般的独立同分布样本一样，构造
$$
\hat{\theta}_1 = \frac{1}{T} \sum_{i=1}^n r_i \quad,\quad T = \sum_{i=1}^n \Delta t_i
$$
这是 $\theta_1$ 的无偏估计，不难同时给出它的期望和方差
$$
\mathrm{E}(\hat{\theta}_1) = \frac{1}{T} \sum_{i=1}^n \mathrm{E}(r_i) = \theta_1 \quad,\quad \mathrm{Var}(\hat{\theta}_1) = \mathrm{E}[( \hat{\theta}_1 - \theta_1 )^2] = \frac{1}{T^2}\sum_{i=1}^n \mathrm{E}[(r_i - \theta_1\Delta t_i)^2] = \frac{\theta_2}{T}
$$
二阶累积量就是方差，它也是相对容易处理的。和一般的独立同分布样本类似，构造
$$
\hat{\theta}_2 = \frac{1}{n-1}\sum_{i=1}^n \frac{( r_i - \hat{\theta}_1\Delta t_i )^2}{\Delta t_i}
$$
这也是 $\theta_2$ 的无偏估计，为了验证这一点只需直接计算
$$
\begin{aligned}
\mathrm{E}(\hat{\theta}_2) &= \frac{1}{n-1}\sum_{i=1}^n \frac{1}{\Delta t_i} \mathrm{E}\left\{ \left[ ( r_i - \theta_1\Delta t_i ) - ( \hat{\theta}_1\Delta t_i - \theta_1\Delta t_i ) \right]^2 \right\} \\[12pt]
&= \frac{1}{n-1}\left\{ \sum_{i=1}^n \frac{1}{\Delta t_i}\mathrm{E}\left[ ( r_i - \theta_1\Delta t_i )^2 \right] - \frac{2}{T}\sum_{i=1}^n\mathrm{E}\left[ ( r_i - \theta_1\Delta t_i )^2 \right] + T\mathrm{E}[( \hat{\theta}_1 - \theta_1 )^2] \right\}
\end{aligned}
$$
代入 $\mathrm{E}[( \hat{\theta}_1 - \theta_1 )^2] = \theta_2/T$ 即可得到
$$
\mathrm{E}(\hat{\theta}_2) = \frac{1}{n-1}\left( n\theta_2 - 2\theta_2 + \theta_2 \right) = \theta_2
$$


## 偏度