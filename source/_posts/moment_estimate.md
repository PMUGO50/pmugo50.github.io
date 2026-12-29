---
title: 独立平稳增量假设下的矩估计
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
\begin{aligned}
K(\omega, t) &= \ln \varphi(\omega, t) = \ln \left[ \int_{\mathbb{R}^n} \exp\left(-j\omega \sum_{i=1}^n \Delta x_i\right) \prod_{i=1}^n p(\Delta x_i) \mathrm{d}\Delta x_i\right] \\[8pt]
&= \sum_{i=1}^n \ln \int_{-\infty}^{+\infty} e^{-j\omega \Delta x_i} p(\Delta x_i) \mathrm{d}\Delta x_i = \sum_{i=1}^n K_i(\omega, \Delta t_i)
\end{aligned}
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

# 矩估计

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

当然它也是相合的

## 记号约定

对于更高阶的累积量，由于实际中 $\theta_1\Delta t_i = \mathrm{E}(r_i)$ 是未知的，所以一般由高阶样本矩进行估计，即

$$
m_k = \frac{1}{n}\sum_{i=1}^n \left(\frac{r_i - \hat{\theta}_1\Delta t_i}{\Delta t_i}\right)^k = \frac{1}{n}\sum_{i=1}^n \frac{1}{\Delta t_i}(y_i - \bar{y}_i)^k
$$
这里 $\bar{y}_i = \hat{\theta}_1\Delta t_i - \theta_1\Delta t_i$ ，也即
$$
\bar{y}_i = \hat{\theta}_1\Delta t_i - \mathrm{E}(r_i) = \frac{1}{T}\sum_{k=1}^n [r_k - \mathrm{E}(r_k)]\Delta t_i = \left(\frac{1}{T} \sum_{k=1}^n y_k \right)\Delta t_i
$$

同时定义一个无量纲量
$$
\eta_k = \frac{1}{T^k}\sum_{i=1}^n (\Delta t_i)^k
$$
这里可以来估计一下各阶 $\eta_k$ 的量级。一般来说 $\Delta t_i/T = O(1/n)$ ，那么 $\eta_k = O(n^{-k})$ 

## 样本方差

接下来是二阶累积量，它也就是方差。为了构造无偏估计量，只需要求 $m_2$ 的期望
$$
\mathrm{E}(m_2) = \frac{1}{n}\sum_{i=1}^n \mathrm{E} \frac{1}{\Delta t_i}\left[ ( y_i - \bar{y}_i)^2 \right] = \frac{1}{n}\sum_{i=1}^n \frac{1}{\Delta t_i}\left[ \mathrm{E}(y_i^2) - 2\mathrm{E}(y_i\bar{y}_i) + \mathrm{E}(\bar{y}_i^2) \right]
$$
这里 $\mathrm{E}(y_i^2) = \theta_2\Delta t_i$ ；利用 $y_i$ 之间的独立性，还可以得到 $\mathrm{E}(y_i\bar{y}_i) = \theta_2 (\Delta t_i)^2/T$ 以及 $\mathrm{E}(\bar{y}_i^2) = \theta_2(\Delta t_i)^2/T$ ，所以
$$
\mathrm{E}(m_2) = \frac{1}{n} \left( n - 1 \right)\theta_2
$$
因此二阶累积量的无偏估计也具有简单的形式，并且也同样是相合估计
$$
\hat{\theta}_2 = \frac{n}{n-1}m_2
$$

{% note primary %}

**Lévy 过程下的样本均值与方差**：记 $\{r_i(\Delta t_i)\}$ 是一个 Lévy 过程，那么对于给定的时间间隔 $\Delta t$ ，期望和方差的无偏相合估计量分别是
$$
\bar{r} = \left(\frac{1}{T} \sum_{i=1}^n r_i\right)\Delta t \quad,\quad s^2 = \left(\frac{n}{n-1}m_2\right)\Delta t
$$
这里 $T = \sum_{i=1}^n \Delta t_i$ 是采样总时长，$m_2 = (1/n)\sum_{i=1}^n (r_i - \bar{r}\Delta t_i)^2/\Delta t_i$ 是二阶样本矩

{% endnote %}

## 三阶累积量

三阶累积量正是三阶中心矩。和二阶累积量一样，为了构造三阶累积量的无偏估计，只需要求 $m_3$ 的期望
$$
\mathrm{E}(m_3) = \frac{1}{n}\sum_{i=1}^n \frac{1}{\Delta t_i}\mathrm{E} \left[ ( y_i - \bar{y}_i)^3 \right] = \frac{1}{n} \sum_{i=1}^n \frac{1}{\Delta t_i}\left[ \mathrm{E}(y_i^3) -3\mathrm{E}(y_i^2\bar{y}_i) +3\mathrm{E}(y_i\bar{y}_i^2) -\mathrm{E}(\bar{y}_i^3) \right]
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
\mathrm{E}(m_3) = \frac{1}{n}\left[ n - 3 + \frac{2}{T^2}\sum_{i=1}^n (\Delta t_i)^2 \right]\theta_3
$$
那么三阶累积量的无偏估计是
$$
\hat{\theta}_3 = \frac{n}{n-3+2\eta_2}m_3 \approx \frac{n}{n-3}m_3
$$

对于样本量 $n$ 较大的情况，$\eta_2 = O(n^{-2})$ ，因而上式中约等号带来的偏差量级在 $O(n^{-2})$ 

## 四阶累积量

四阶累积量并不等于四阶中心矩，然而可以看出，它正是超额峰度定义的分子部分。仍然可以从 $m_4$ 出发，来求它的期望

$$
\mathrm{E}(m_4) = \frac{1}{n}\sum_{i=1}^n \frac{1}{\Delta t_i}\left[ \mathrm{E}(y_i^4) -4\mathrm{E}(y_i^3\bar{y}_i) +6\mathrm{E}(y_i^2\bar{y}_i^2) -4\mathrm{E}(y_i\bar{y}_i^3) +\mathrm{E}(\bar{y}_i^4) \right]
$$
同样利用独立性，得到结果是
$$
\begin{aligned}
\mathrm{E}(m_4) &= \frac{1}{n}\sum_{i=1}^n \frac{1}{\Delta t_i}\left(1 - 4\frac{\Delta t_i}{T} + 6\frac{(\Delta t_i)^2}{T^2} -4\frac{(\Delta t_i)^3}{T^3} + \frac{(\Delta t_i)^4}{T^4}\right)\mathrm{E}(y_i^4) \\[8pt]
&+ \frac{1}{n}\sum_{i=1}^n \frac{1}{\Delta t_i}\left[6\frac{(\Delta t_i)^2}{T^2} -12\frac{(\Delta t_i)^3}{T^3} \right]\mathrm{E}(y_i^2)\sum_{k\neq i} \mathrm{E}(y_k^2) \\[8pt]
&+ \frac{1}{n}\sum_{i=1}^n 3\frac{1}{\Delta t_i}\frac{(\Delta t_i)^4}{T^4} \sum_{k=1}^n \sum_{k'\neq k} \mathrm{E}(y_k^2)\mathrm{E}(y_{k'}^2)
\end{aligned}
$$
代入 $\mathrm{E}(y_i^4) = \theta_4 \Delta t_i + 3\theta_2^2 (\Delta t_i)^2$ ，以及 $\mathrm{E}(y_i^2) = \theta_2\Delta t_i$ ，并考虑到 $\sum_{k\neq i} \Delta t_k = T- \Delta t_i$ ，那么上式成为
$$
\begin{aligned}
\mathrm{E}(m_4) &= \frac{1}{n}\sum_{i=1}^n \left(1 - 4\frac{\Delta t_i}{T} + 6\frac{(\Delta t_i)^2}{T^2} -4\frac{(\Delta t_i)^3}{T^3} + \frac{(\Delta t_i)^4}{T^4}\right)\left(\theta_4  + 3\theta_2^2 \Delta t_i \right) \\[12pt]
&+ \frac{6}{n}\sum_{i=1}^n \left[\frac{(\Delta t_i)^2}{T^2} -2\frac{(\Delta t_i)^3}{T^3} \right]\theta_2^2(T-\Delta t_i) + \frac{3}{n}\sum_{i=1}^n \frac{(\Delta t_i)^3}{T^4} \sum_{k=1}^n \theta_2^2\Delta t_k(T-\Delta t_k)
\end{aligned}
$$
上式可以化简写为
$$
\mathrm{E}(m_4) = \frac{1}{n}\left\{ \left( n - 4 + 6\eta_2 - 4\eta_3 + \eta_4 \right)\theta_4 + 3T\left[ 1 - 2\eta_2 + \eta_3 + \left( \eta_5 - \eta_2\eta_3 \right) \right]\theta_2^2 \right\}
$$
由于式中含有 $\theta_2^2$ ，所以如果要获得严格的无偏估计，就还需要一个估计量，这个估计量可以选为 $m_2^2$ ，然后通过解一个二元方程组得到无偏估计量

然而，严格的无偏估计是不必要的，因为通过“四阶累积量和样本方差的估计值”来计算超额峰度的过程是非线性的，因而即使获得了无偏估计，按照[样本矩函数的渐近分布](/2026/11/20/delta_method) 中的二阶 Delta 方法，超额峰度也一样不一定是无偏的。所以不妨直接给出
$$
\hat{\theta}_4 \approx \frac{n}{n-4}\left( m_4 - 3\frac{T}{n} m_2^2\right)
$$
所以最后约定

{% note warning %}

**Lévy 过程下的偏度与峰度**：记 $\{r_i(\Delta t_i)\}$ 是一个 Lévy 过程，那么对于给定的时间间隔 $\Delta t$ ，偏度和超额峰度的估计量分别是
$$
\hat{\kappa}_3 = \frac{1}{s^3}\left(\frac{n}{n-3}m_3\right)\Delta t \quad,\quad \hat{\kappa}_{4,\mathrm{Ex}} = \frac{1}{s^4}\left[ \frac{n}{n-4}\left( m_4 - 3\frac{T}{n} m_2^2\right) \right]\Delta t
$$
这里 $m_k = (1/n)\sum_{i=1}^n (r_i - \bar{r}\Delta t_i)^k/\Delta t_i$ 是 $k$ 阶样本矩，$\bar{r},s^2$ 分别是样本均值和方差

{% endnote %}

从上面的算式中不难看出，由于 $s \propto \sqrt{\Delta t}$ ，因而 $\hat{\kappa}_3 \propto (\Delta t)^{-1/2}$ ，而 $\hat{\kappa}_{4,\mathrm{Ex}} \propto (\Delta t)^{-1}$ 

也就是说在 Lévy 过程假设下，随着给定间隔 $\Delta t$ 的增加，偏度特性和超额峰度特性都会被逐渐抹平，这从 CLT 的角度不难理解。反之，随着 $\Delta t$ 的减小，概率分布却将会有明显偏态和厚尾特征

