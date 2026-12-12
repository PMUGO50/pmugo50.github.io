---
title: 独立平稳增量下的矩估计
date: 2026-10-16 21:25:37
categories: 时间序列处理
mathjax: true
description: 独立平稳增量过程以及对这种过程下各阶矩的估计
---

# 独立平稳增量

## 累积生成函数

累积生成函数（CGF）是随机变量的特征函数的对数，即
$$
K(\omega) = \ln \varphi(\omega) = \ln \mathrm{E}[e^{-j\omega x}] = \ln \mathcal{F}[p(x)]
$$
相比于特征函数，它的一个方便之处在于：对于独立的变量序列 $\{ x_i \}$ 具有可加性，这只需要令 $x = \sum_{i=1}^n x_i$ ，然后写出
$$
K(\omega) = \ln \int_{\mathbb{R}^n} \exp\left(-j\omega \sum_{i=1}^n x_i\right) \prod_{i=1}^n p(x_i) \mathrm{d}x_i = \ln \prod_{i=1}^n \left[ \int_{-\infty}^{+\infty}e^{-j\omega x_i}p(x_i) \mathrm{d}x_i \right] = \sum_{i=1}^n K_i(\omega) 
$$
而这里 $K_i(\omega)$ 是 $x_i$ 的 CGF 

CGF 的 Taylor 展开系数被称为**累积量** ，这里记为 $c_k$ ，即
$$
K(\omega) = \sum_{k=1}^\infty \frac{c_k}{k!}(-j\omega)^k
$$
自然 $c_k$ 也具有可加性。考虑比较常用的前四阶累积量，用组合数的方式可以得出它们分别是
$$
\begin{aligned}
& c_1 = \mathrm{E}(x) \quad,\quad c_2 = \mathrm{E}(x^2) - \mathrm{E}(x)^2 \\[6pt]
& c_3 = \mathrm{E}(x^3) - 3\mathrm{E}(x^2)\mathrm{E}(x) +2\mathrm{E}(x)^3 \\[6pt]
& c_4 = \mathrm{E}(x^4) - 4\mathrm{E}(x^3)\mathrm{E}(x) - 3\mathrm{E}(x^2)^2 + 12\mathrm{E}(x^2)\mathrm{E}(x)^2 - 6\mathrm{E}(x)^4
\end{aligned}
$$
另一种记法是将它们全部写成中心矩的形式：
$$
\begin{aligned}
& c_1 = \mathrm{E}(x) \quad,\quad c_2 = \mathrm{E}[(x - \mathrm{E}(x))^2] \\[6pt]
& c_3 = \mathrm{E}[(x - \mathrm{E}(x))^3] \quad,\quad c_4 = \mathrm{E}[(x - \mathrm{E}(x))^4] - 3\mathrm{E}[(x - \mathrm{E}(x))^2]^2
\end{aligned}
$$

## Lévy 过程

在[随机游走与白化](/2026/10/16/random_walk)中，Wiener 过程在不同时段内的增量 $\Delta x$ 是互相独立的，并且只要时段长度 $\Delta t$ 相同，就始终服从同样的正态分布 $N(\mu\Delta t, \sigma^2\Delta t)$ ；将这一概念进行推广到正态分布之外的情况：

- 独立性：对于任意 $t_{i_1}<t_{i_2}\leq t_{k_1}<t_{k_2}$ 时刻的一个随机过程增量 $\Delta r_i = r(t_{i_2})-r(t_{i_1}), \Delta r_k = r(t_{k_2})-r(t_{k_1})$ 互相独立
- 平稳性：增量 $\Delta r$ 的概率分布只取决于时差 $\Delta t$ ，而不取决于具体的时刻

这样的过程（再附带上一些数学上严格化需要的条件）被称为 **Lévy 过程** 

在实际中一般关心的是对于一个特定的 $\Delta t$（比如陀螺仪输出的一秒，或是证券市场中的一天、一周），增量 $\Delta x$ 所具有的统计特性。其中特别地，前四阶矩是最受关注的。为此，首先来看一个特定时刻 $t = \sum_{i=1}^n \Delta t_n$ 下的 CGF
$$
K(\omega, t) = \ln \varphi(\omega, t) = \ln \left[ \int_{\mathbb{R}^n} \exp\left(-j\omega \sum_{i=1}^n \Delta x_i\right) \prod_{i=1}^n p(\Delta x_i) \mathrm{d}\Delta x_i\right] = \sum_{i=1}^n \ln \int_{-\infty}^{+\infty} e^{-j\omega \Delta x_i} p(\Delta x_i) \mathrm{d}\Delta x_i = \sum_{i=1}^n K_i(\omega, \Delta t_i)
$$
这里 $K_i(\omega, \Delta t_i)$ 是增量 $\Delta x_i$ 的 CGF ，它依赖于 $\Delta t_i$ ；而累积量 $c_k$ 则是
$$
K(\omega,t) = \sum_{k=1}^\infty \frac{c_k(t)}{k!}(-j\omega)^k \quad,\quad c_k(t) = \sum_{i=1}^n c_{k,i}(\Delta t_i)
$$
当间隔划分 $\Delta t_i$ 足够小时，$c_k(t)$ 趋向于一个积分。那么如果它能够收敛到非零值，就必须有 $c_{k,i}(\Delta t_i) \propto \Delta t_i$ ，此时 $c_k(t) = \int_0^t \theta_k(\tau) \mathrm{d}\tau$ ；但又因为存在平稳性的要求，所以 $\theta_k(\tau)$ 只能是一个不依赖于具体时刻的常数。如此一来

{% note primary %}

**Lévy 过程的累积量**：若 $x(t)$ 是一个 Lévy 过程，并且它的第 $k$ 阶累积量 $c_k(t)$ 存在，那么 $c_k(t) = \theta_k t$ ，这里 $\theta_k$ 是一个常数

{% endnote %}

由于累积量直接正比于过程的持续时间，所以先估计累积量，再用累积量得到各阶矩是比较合理的做法

# 矩的无偏估计

## 样本均值

在 Lévy 过程的假设下，记 $r_i(\Delta t_i) = \Delta x_i$ ，以及 $y_i = r_i - \mathrm{E}(r_i)$ ，并将前四阶累积量全部写成中心矩的形式，就有
$$
\begin{aligned}
& \theta_1\Delta t_i = \mathrm{E}(r_i) \\[6pt]
& \theta_2\Delta t_i = \mathrm{E}[(r_i - \mathrm{E}(r_i))^2] = \mathrm{E}(y_i^2) \\[6pt]
& \theta_3\Delta t_i = \mathrm{E}[(r_i - \mathrm{E}(r_i))^3] = \mathrm{E}(y_i^3) \\[6pt]
& \theta_4\Delta t_i = \mathrm{E}[(r_i - \mathrm{E}(r_i))^4] - 3\mathrm{E}[(r_i - \mathrm{E}(r_i))^2]^2 = \mathrm{E}(y_i^4) - 3\mathrm{E}(y_i^2)^2
\end{aligned}
$$
那么首先计算一阶累积量的无偏估计 $\hat{\theta}_1$ ，由于一阶累积量就是期望，所以直接构造样本均值
$$
\hat{\theta}_1 = \frac{1}{T} \sum_{i=1}^n r_i \quad,\quad T = \sum_{i=1}^n \Delta t_i
$$
不难得出 $\hat{\theta}_1$ 是 $\theta_1$ 的无偏估计，因为它的期望正好是
$$
\mathrm{E}(\hat{\theta}_1) = \frac{1}{T} \sum_{i=1}^n \mathrm{E}(r_i) = \theta_1
$$

## 记号约定

对于更高阶的累积量，由于实际中 $\theta_1\Delta t_i = \mathrm{E}(r_i)$ 是未知的，所以一般由高阶样本矩进行估计，即

$$
m_k = \frac{1}{n}\sum_{i=1}^n (r_i - \hat{\theta}_1\Delta t_i)^k = \frac{1}{n}\sum_{i=1}^n (y_i - \bar{y}_i)^k
$$
这里 $\bar{y}_i = \hat{\theta}_1\Delta t_i - \theta_1\Delta t_i$ ，也即
$$
\bar{y}_i = \hat{\theta}_1\Delta t_i - \mathrm{E}(r_i) = \frac{1}{T}\sum_{k=1}^n [r_k - \mathrm{E}(r_k)]\Delta t_i = \left(\frac{1}{T} \sum_{k=1}^n y_k \right)\Delta t_i
$$

同时定义时间间隔在不同幂次下的和 $T_k$ 为
$$
T_k = \sum_{i=1}^n (\Delta t_i)^k
$$
这里可以来估计一下各阶 $T_k$ 的量级。一般来说 $\Delta t_i/T = O(1/n)$ ，那么 $T_k = O(T^k/n^{k-1})$ 

## 样本方差

接下来是二阶累积量，它也就是方差。为了构造无偏估计量，只需要求 $m_2$ 的期望
$$
\mathrm{E}(m_2) = \frac{1}{n}\sum_{i=1}^n \mathrm{E} \left[ ( y_i - \bar{y}_i)^2 \right] = \frac{1}{n}\sum_{i=1}^n \left[ \mathrm{E}(y_i^2) - 2\mathrm{E}(y_i\bar{y}_i) + \mathrm{E}(\bar{y}_i^2) \right]
$$
这里 $\mathrm{E}(y_i^2) = \theta_2\Delta t_i$ ；利用 $y_i$ 之间的独立性，还可以得到 $\mathrm{E}(y_i\bar{y}_i) = \theta_2 (\Delta t_i)^2/T$ 以及 $\mathrm{E}(\bar{y}_i^2) = \theta_2(\Delta t_i)^2/T$ ，所以
$$
\mathrm{E}(m_2) = \frac{1}{n} \left[ T - \frac{1}{T}\sum_{i=1}^n (\Delta t_i)^2 \right]\theta_2
$$
因此二阶累积量的无偏估计为
$$
\hat{\theta}_2 = \frac{n}{T-T_2/T}m_2
$$

## 三阶累积量

和二阶累积量一样，为了构造三阶累积量的无偏估计，只需要求 $m_3$ 的期望
$$
\mathrm{E}(m_3) = \frac{1}{n}\sum_{i=1}^n \mathrm{E} \left[ ( y_i - \bar{y}_i)^3 \right] = \frac{1}{n} \sum_{i=1}^n \left[ \mathrm{E}(y_i^3) -3\mathrm{E}(y_i^2\bar{y}_i) +3\mathrm{E}(y_i\bar{y}_i^2) -\mathrm{E}(\bar{y}_i^3) \right]
$$
这里自然有 $\mathrm{E}(y_i^3) = \theta_3\Delta t_i$ ，而对于剩下三项，利用独立性分别有
$$
\begin{aligned}
& \mathrm{E}(y_i^2\bar{y}_i) = \frac{1}{T} \sum_{k=1}^n \mathrm{E}(y_i^2 y_k)\Delta t_i = \frac{1}{T}\mathrm{E}(y_i^3)\Delta t_i = \theta_3\frac{(\Delta t_i)^2}{T} \\[8pt]
& \mathrm{E}(y_i\bar{y}_i^2) = \frac{1}{T^2} \sum_{k,k'=1}^n \mathrm{E}(y_i y_k y_{k'})(\Delta t_i)^2 = \frac{1}{T^2}\mathrm{E}(y_i^3)(\Delta t_i)^2 = \theta_3\frac{(\Delta t_i)^3}{T^2} \\[8pt]
& \mathrm{E}(\bar{y}_i^3) = \frac{1}{T^3} \sum_{i,k,k'=1}^n \mathrm{E}(y_i y_k y_{k'})(\Delta t_i)^3 = \frac{1}{T^3} \sum_{k=1}^n \mathrm{E}(y_k^3)(\Delta t_i)^3 = \theta_3\frac{(\Delta t_i)^3}{T^2}
\end{aligned}
$$
代入得到
$$
\mathrm{E}(m_3) = \frac{1}{n}\left[ T - \frac{3}{T}\sum_{i=1}^n (\Delta t_i)^2 + \frac{2}{T^2}\sum_{i=1}^n (\Delta t_i)^3 \right]\theta_3
$$
那么无偏估计就是
$$
\hat{\theta}_3 = \frac{n}{T - 3T_2/T + 2T_3/T^2}m_3 = \frac{1}{T - 3T_2/T + 2T_3/T^2}\sum_{i=1}^n ( r_i - \hat{\theta}_1\Delta t_i )^3
$$

对于样本量 $n$ 较大的情况，$T_2/T = O(T/n)$ ，而 $T_3/T^2 = O(T/n^2)$ ；高阶的 $T_3$ 带来的修正很小，但是却会耗费计算资源，因此在能够容忍 $O(T/n^2)$ 量级的偏差情况下，可以将上式写为
$$
\hat{\theta}_3 = \frac{n}{T - 3T_2/T}m_3 + O(T/n^2)
$$
并将没有用 $O$ 记号，而是显式表示的部分作为近似的无偏估计量

## 四阶累积量

和前三阶都不同，四阶中心矩表示为 $\theta_4 \Delta t_i = \mathrm{E}(y_i^4) - 3\theta_2^2 (\Delta t_i)^2$ ，这里有非线性项。不过为了得到无偏估计，仍然可以从 $m_4$ 出发，来求它的期望

$$
\mathrm{E}(m_4) = \frac{1}{n}\sum_{i=1}^n \left[ \mathrm{E}(y_i^4) -4\mathrm{E}(y_i^3\bar{y}_i) +6\mathrm{E}(y_i^2\bar{y}_i^2) -4\mathrm{E}(y_i\bar{y}_i^3) +\mathrm{E}(\bar{y}_i^4) \right]
$$
同样利用独立性，得到结果是
$$
\begin{aligned}
\mathrm{E}(m_4) &= \frac{1}{n}\sum_{i=1}^n \left(1 - 4\frac{\Delta t_i}{T} + 6\frac{(\Delta t_i)^2}{T^2} -4\frac{(\Delta t_i)^3}{T^3} + \frac{(\Delta t_i)^4}{T^4}\right)\mathrm{E}(y_i^4) \\[12pt]
&+ \frac{1}{n}\sum_{i=1}^n \left[6\frac{(\Delta t_i)^2}{T^2} -12\frac{(\Delta t_i)^3}{T^3} \right]\mathrm{E}(y_i^2)\sum_{k\neq i} \mathrm{E}(y_k^2) + \frac{1}{n}\sum_{i=1}^n 3\frac{(\Delta t_i)^4}{T^4} \sum_{k=1}^n \sum_{k'\neq k} \mathrm{E}(y_k^2)\mathrm{E}(y_{k'}^2)
\end{aligned}
$$
代入 $\mathrm{E}(y_i^4) = \theta_4 \Delta t_i + 3\theta_2^2 (\Delta t_i)^2$ ，以及 $\mathrm{E}(y_i^2) = \theta_2\Delta t_i$ ，并考虑到 $\sum_{k\neq i} \Delta t_k = T- \Delta t_i$ ，那么上式成为
$$
\begin{aligned}
\mathrm{E}(m_4) &= \frac{1}{n}\sum_{i=1}^n \left(1 - 4\frac{\Delta t_i}{T} + 6\frac{(\Delta t_i)^2}{T^2} -4\frac{(\Delta t_i)^3}{T^3} + \frac{(\Delta t_i)^4}{T^4}\right)\left[\theta_4 \Delta t_i + 3\theta_2^2 (\Delta t_i)^2 \right] \\[12pt]
&+ \frac{1}{n}\sum_{i=1}^n \left[6\frac{(\Delta t_i)^2}{T^2} -12\frac{(\Delta t_i)^3}{T^3} \right]\theta_2^2\Delta t_i(T-\Delta t_i) + \frac{1}{n}\sum_{i=1}^n 3\frac{(\Delta t_i)^4}{T^4} \sum_{k=1}^n \theta_2^2\Delta t_k(T-\Delta t_k)
\end{aligned}
$$
上式可以化简写为
$$
\mathrm{E}(m_4) = \frac{1}{n}\left\{ \left( T - 4\frac{T_2}{T} + 6\frac{T_3}{T^2} - 4\frac{T_4}{T^3} + \frac{T_5}{T^4} \right)\theta_4 + 3\left[ T_2 - 2\frac{T_3}{T} + \frac{T_4}{T^2} + \left( \frac{T_6}{T^4} - \frac{T_4T_2}{T^4} \right) \right]\theta_2^2 \right\}
$$
由于式中含有 $\theta_2^2$ ，所以还需要一个估计量。当然这里采用 $m_2^2$ ，它的期望是
$$
\begin{aligned}
\mathrm{E}(m_2^2) &= \frac{1}{n^2}\sum_{i,k=1}^n \mathrm{E} \left[ ( y_i - \bar{y}_i)^2( y_k - \bar{y}_k)^2 \right]
\end{aligned}
$$
当 $i = k$ 时，它就是 $\mathrm{E}(m_4)/n$ ，所以考虑 $i \neq k$ 的情况，也就是说
$$
\mathrm{E}(m_2^2) - \frac{1}{n}\mathrm{E}(m_4) = \frac{2}{n^2}\sum_{i=1}^n\sum_{k\neq i} \mathrm{E}\left[ (y_i^2 y_k^2) - 2(y_i\bar{y}_iy_k^2) + 2(\bar{y}_i^2 y_k^2) + 4(y_i\bar{y}_i\bar{y}_ky_k)  - 2(\bar{y}_i^2\bar{y}_ky_k) + (\bar{y}_i^2 \bar{y}_k^2) \right]
$$
这里系数 $2$ 是利用了指标 $i,k$ 在求和中完全等价的特性。再利用独立性，可以得出 $\mathrm{E}(y_i^2y_k^2) = \theta_2^2\Delta t_i \Delta t_k$ ，以及
$$
\begin{aligned}
& \mathrm{E}(y_i\bar{y}_iy_k^2) = \frac{\Delta t_i}{T}\mathrm{E}(y_i^2y_k^2) = \frac{1}{T}\theta_2^2(\Delta t_i)^2 \Delta t_k \\[8pt]
& \mathrm{E}(\bar{y}_i^2 y_k^2) = \left(\frac{\Delta t_i}{T}\right)^2\mathrm{E}(y_i^2y_k^2) = \frac{1}{T^2}\theta_2^2(\Delta t_i)^3 \Delta t_k \\[8pt]
& \mathrm{E}(y_i\bar{y}_i\bar{y}_ky_k) = C_2^1 \frac{\Delta t_i\Delta t_k}{T^2}\mathrm{E}(y_i^2y_k^2) = \frac{2}{T^2}\theta_2^2(\Delta t_i)^2 (\Delta t_k)^2 \\[8pt]
& \mathrm{E}(\bar{y}_i^2\bar{y}_ky_k) = C_3^1 \frac{(\Delta t_i)^2\Delta t_k}{T^3}\sum_{i'=1}^n \mathrm{E}(y_{i'}^2y_k^2) = \frac{3}{T^3}[\theta_4\Delta t_k + \theta_2^2 \Delta t_k(T+2\Delta t_k)](\Delta t_i)^2\Delta t_k \\[8pt]
& \mathrm{E}(\bar{y}_i^2 \bar{y}_k^2) = C_4^2 \frac{(\Delta t_i)^2(\Delta t_k)^2}{T^4}\sum_{i',k'=1}^n \mathrm{E}(y_{i'}^2y_{k'}^2) = \frac{6}{T^4}[\theta_4 T + \theta_2^2 (2T^2+T_2)](\Delta t_i)^2(\Delta t_k)^2
\end{aligned}
$$
代入，就得到
$$
\mathrm{E}(m_2^2) - \frac{1}{n}\mathrm{E}(m_4) = \frac{2}{n^2} \left( T^2 - 3T_2 + 4\frac{T_3}{T} - 2\frac{8T_4-7T_2^2}{T^2} + 12\frac{T_5-T_2T_3}{T^3} + 6\frac{T_2(T_4-T_2^2)}{T^4} \right)\theta_2^2
$$
这样，由上式可以得到 $\theta_2^2$ 的无偏估计，再代入 $\mathrm{E}(m_4)$ 中即可得到四阶累积量 $\theta_4$ 的无偏估计

不过对于 $n$ 较大的情况，和三阶累积量一样，可以省去表达式中的高阶 $T_k$ ，只保留到 $O(T/n)$ 以及 $O(T^2/n^2)$ ，这样就留下
$$
\begin{aligned}
& \mathrm{E}(m_4) = \frac{1}{n}\left[ \left( T - 4\frac{T_2}{T} + O(T/n^2) \right)\theta_4 + 3\left( T_2 - 2\frac{T_3}{T} + O(T^2/n^2) \right)\theta_2^2 \right] \\[8pt]
& \mathrm{E}(m_2^2) - \frac{1}{n}\mathrm{E}(m_4) = \frac{2}{n^2}\left( T^2 - 3T_2 + 4\frac{T_3}{T} + O(T^2/n^2) \right)\theta_2^2
\end{aligned}
$$
如此一来，$\theta_2^2$ 和 $\theta_4$ 的无偏估计分别可以写为
$$
\begin{aligned}
& \widehat{\theta_2^2} = \frac{n}{2(T^2 - 3T_2 + 4T_3/T)} \left( nm_2^2 - m_4\right) + O(T^2/n^2) \\[8pt]
& \hat{\theta}_4 = \frac{n}{T-4T_2/T} \left[ \left( 1 - \frac{3T_2/2 - T_3/T}{T^2 - 3T_2 + 4T_3/T} \right) m_4 - \frac{3T_2/2 - T_3/T}{T^2 - 3T_2 + 4T_3/T} n m_2 \right] + O\left( \max\{T/n, T^2/n^2\} \right)
\end{aligned}
$$

## 单位时间中心矩的估计

对于给定的一段时间 $\Delta t$ ，前三阶中心矩都是累积量本身，四阶累积量实际上正好是超额峰度的组成部分

- 期望、方差的估计值正是 $\bar{r} = \hat{\theta}_1\Delta t$ ，$s^2 = \hat{\theta}_2\Delta t$ ，
- 偏度的估计值是 $\hat{\kappa}_3 = (\hat{\theta}_3 / \hat{\theta}_2^{3/2})(\Delta t_i)^{-1/2}$ 
- 超额峰度的估计值是 $\hat{\kappa}_{4,\mathrm{Ex}} = (\hat{\theta}_4/\widehat{\theta_2^2})(\Delta t_i)^{-1}$ 

