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

# 矩估计

## 样本均值

在 Lévy 过程的假设下，记 $r_i(\Delta t_i) = \Delta x_i$ ，并将前四阶累积量全部写成中心矩的形式，有
$$
\begin{aligned}
& \theta_1\Delta t_i = \mathrm{E}(r_i) \quad,\quad \theta_2\Delta t_i = \mathrm{E}[(r_i - \mathrm{E}(r_i))^2] \\[6pt]
& \theta_3\Delta t_i = \mathrm{E}[(r_i - \mathrm{E}(r_i))^3] \quad,\quad \theta_4\Delta t_i = \mathrm{E}[(r_i - \mathrm{E}(r_i))^4] - 3\mathrm{E}[(r_i - \mathrm{E}(r_i))^2]^2
\end{aligned}
$$
首先，一阶累积量就是期望，也是最容易处理的。和一般的独立同分布样本一样，构造
$$
\hat{\theta}_1 = \frac{1}{T} \sum_{i=1}^n r_i \quad,\quad T = \sum_{i=1}^n \Delta t_i
$$
这是 $\theta_1$ 的无偏估计，不难同时给出它的期望和方差
$$
\mathrm{E}(\hat{\theta}_1) = \frac{1}{T} \sum_{i=1}^n \mathrm{E}(r_i) = \theta_1 \quad,\quad \mathrm{Var}(\hat{\theta}_1) = \mathrm{E}[( \hat{\theta}_1 - \theta_1 )^2] = \frac{1}{T^2}\sum_{i=1}^n \mathrm{E}[(r_i - \theta_1\Delta t_i)^2] = \frac{\theta_2}{T}
$$

___

更高阶的中心矩估计可以由样本矩来完成，这里记
$$
y_i = r_i - \theta_1\Delta t_i \quad,\quad \bar{y}_i = \hat{\theta}_1\Delta t_i - \theta_1\Delta t_i = \left[\frac{1}{T} \sum_{k=1}^n (r_k - \theta_1\Delta t_k)\right]\Delta t_i = \left(\frac{1}{T} \sum_{k=1}^n y_k\right)\Delta t_i
$$
由于 $\theta_1\Delta t_i = \mathrm{E}(r_i)$ ，所以实际上也就有 $y_i = r_i - \mathrm{E}(r_i)$ ；此时第 $k$ 阶样本中心矩可以写为
$$
b_k = \frac{1}{n} \sum_{i=1}^n \frac{( r_i - \hat{\theta}_1\Delta t_i )^k}{\Delta t_i} = \frac{1}{n}\sum_{i=1}^n \frac{( y_i - \bar{y}_i)^k}{\Delta t_i}
$$

___

## 样本方差

特别地，二阶中心矩就是方差，同时也是二阶累积量。构造估计量为
$$
\hat{\theta}_2 = \frac{n}{n-1}b_2 = \frac{1}{n-1}\sum_{i=1}^n \frac{( r_i - \hat{\theta}_1\Delta t_i )^k}{\Delta t_i}
$$
为了验证无偏性，只需要求 $b_2$ 的期望
$$
\mathrm{E}(b_2) = \frac{1}{n}\sum_{i=1}^n \frac{1}{\Delta t_i} \mathrm{E} \left[ ( y_i - \bar{y}_i)^2 \right] = \frac{1}{n}\sum_{i=1}^n \frac{1}{\Delta t_i}\left[ \mathrm{E}(y_i^2) - 2\mathrm{E}(y_i\bar{y}_i) + \mathrm{E}(\bar{y}_i^2) \right]
$$
这里有

- $\mathrm{E}(y_i) = \mathrm{E}(\bar{y}_i) = 0$ ，$\mathrm{E}(y_i^2) = \theta_2\Delta t_i$ 
- 从上面关于 $\hat{\theta}_1$ 的方差可以得到 $\mathrm{E}(\bar{y}_i^2) = \theta_2(\Delta t_i)^2/T$ 
- 利用 $y_i$ 之间的独立性可以得到 $\mathrm{E}(y_i\bar{y}_i) = \mathrm{E}(y_i^2)\Delta t_i/T$ 

所以将这些结果代入就有

$$
\mathrm{E}(b_2) = \frac{1}{n} \sum_{i=1}^n \left( \theta_2 - 2\theta_2\frac{\Delta t_i}{T} + \theta_2\frac{\Delta t_i}{T} \right) = \frac{n-1}{n}\theta_2
$$

这样就有 $\mathrm{E}(\hat{\theta}_2) = \theta_2$ ，也就验证了估计的无偏性

## 三阶中心矩

三阶中心矩也完全等于三阶累积量，所以它的无偏估计自然应当具有如下形式
$$
\hat{\theta}_3 = W_3b_3 = \frac{W_3}{n}\sum_{i=1}^n \frac{( r_i - \hat{\theta}_1\Delta t_i )^3}{\Delta t_i}
$$
要做的只是确定系数 $W_3$ ；为此和二阶矩的做法一样，求 $b_3$ 的期望即可
$$
\mathrm{E}(b_3) = \frac{1}{n} \sum_{i=1}^n \frac{1}{\Delta t_i} \left[ \mathrm{E}(y_i^3) -3\mathrm{E}(y_i^2\bar{y}_i) +3\mathrm{E}(y_i\bar{y}_i^2) -\mathrm{E}(\bar{y}_i^3) \right]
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
\mathrm{E}(b_3) = \frac{1}{n}\left[ n - 3 + 2\sum_{i=1}^n \left(\frac{\Delta t_i}{T}\right)^2 \right]\theta_3 = \left[ 1 - \frac{3}{n} + \frac{2}{n}\sum_{i=1}^n \left(\frac{\Delta t_i}{T}\right)^2 \right]\theta_3
$$
那么为了满足 $\mathrm{E}(\hat{\theta}_3) = \theta_3$ ，就得到 $W_3$ 的表达式，也就得到严格的无偏估计
$$
\hat{\theta}_3 = \frac{n}{n - 3 + 2\sum_{i=1}^n (\Delta t_i/T)^2}b_3 = \frac{1}{n - 3 + 2\sum_{i=1}^n (\Delta t_i/T)^2}\sum_{i=1}^n \frac{( r_i - \hat{\theta}_1\Delta t_i )^3}{\Delta t_i}
$$

___

不过由于 $\Delta t_i$ 的量级在 $T/n$ ，所以 $\sum_{i=1}^n (\Delta t_i/T)^2$ 的量级在 $1/n$ ；因此如果实际操作中 $n$ 比较大的话，那么就有 $\mathrm{E}(b_3) = [1 - 3/n + o(n^{-1})]\theta_3$ ，如此一来，忽略高阶小量之后，可以将下式作为相合并且近似无偏的估计量
$$
\hat{\theta}_3' = \frac{n}{n-3} b_3 = \frac{1}{n - 3}\sum_{i=1}^n \frac{( r_i - \hat{\theta}_1\Delta t_i )^3}{\Delta t_i}
$$
此时偏差 $\mathrm{E}(\hat{\theta}_3') - \theta_3$ 被控制到 $o(n^{-1})$ ，即最多 $1/n^2$ 的量级

___

## 四阶中心矩

和前三阶都不同，四阶中心矩表示为 $\mathrm{E}[(r_i - \mathrm{E}(r_i))^4] = \theta_4 \Delta t_i + 3\theta_2^2 (\Delta t_i)^2$ ，这里有非线性项，意味着对于方差较大的 Lévy 过程，四阶中心矩随时间间隔的增加会呈现比线性速度更快的增长

不过为了估计四阶中心矩，仍然可以从 $b_4$ 出发，来求它的期望
$$
\mathrm{E}(b_4) = \frac{1}{n}\sum_{i=1}^n \frac{1}{\Delta t_i} \left[ \mathrm{E}(y_i^4) -4\mathrm{E}(y_i^3\bar{y}_i) +6\mathrm{E}(y_i^2\bar{y}_i^2) -4\mathrm{E}(y_i\bar{y}_i^3) +\mathrm{E}(\bar{y}_i^4) \right]
$$
同样利用独立性，得到结果是
$$
\begin{aligned}
\mathrm{E}(b_4) &= \frac{1}{n}\sum_{i=1}^n \left(\frac{1}{\Delta t_i} - \frac{4}{T} + 6\frac{\Delta t_i}{T^2} -4\frac{(\Delta t_i)^2}{T^3} + \frac{(\Delta t_i)^3}{T^4}\right)\mathrm{E}(y_i^4) \\[12pt]
&+ \frac{1}{n}\sum_{i=1}^n \left(6\frac{\Delta t_i}{T^2} -12\frac{(\Delta t_i)^2}{T^3} \right)\mathrm{E}(y_i^2)\sum_{k\neq i} \mathrm{E}(y_k^2) + \frac{1}{n}\sum_{i=1}^n \frac{3(\Delta t_i)^3}{T^4} \sum_{k=1}^n \sum_{k'\neq k} \mathrm{E}(y_k^2)\mathrm{E}(y_{k'}^2)
\end{aligned}
$$
代入 $\mathrm{E}(y_i^4) = \theta_4 \Delta t_i + 3\theta_2^2 (\Delta t_i)^2$ ，以及 $\mathrm{E}(y_i^2) = \theta_2\Delta t_i$ ，并考虑到 $\sum_{k\neq i} \Delta t_k = T- \Delta t_i$ ，那么上式成为
$$
\begin{aligned}
\mathrm{E}(b_4) &= \frac{1}{n}\sum_{i=1}^n \left(\frac{1}{\Delta t_i} - \frac{4}{T} + 6\frac{\Delta t_i}{T^2} -4\frac{(\Delta t_i)^2}{T^3} + \frac{(\Delta t_i)^3}{T^4}\right)\left[\theta_4 \Delta t_i + 3\theta_2^2 (\Delta t_i)^2 \right] \\[12pt]
&+ \frac{1}{n}\sum_{i=1}^n \left(6\frac{\Delta t_i}{T^2} -12\frac{(\Delta t_i)^2}{T^3} \right)\theta_2^2\Delta t_i(T-\Delta t_i) + \frac{1}{n}\sum_{i=1}^n \frac{3(\Delta t_i)^3}{T^4} \sum_{k=1}^n \theta_2^2\Delta t_k(T-\Delta t_k)
\end{aligned}
$$
自然，上式可以继续合并下去。不过从实用的角度出发，和对三阶矩的估计一样，可以将偏差控制到 $o(n^{-1})$ ，并对上式进行近似简化。为此，只需找出式中的 $o(n^{-1})$ 小量即可，它们普遍具有这样的形式：
$$
\frac{\theta_4}{n}\sum_{i=1}^n \left( \frac{\Delta t_i}{T} \right)^m \quad\mathrm{or}\quad \frac{\theta_2T}{n}\sum_{i=1}^n \left( \frac{\Delta t_i}{T} \right)^m \quad,\quad m \geq 2
$$
如此一来，省去这些项后，就得到
$$
\mathrm{E}(b_4) = \left[1 - \frac{4}{n} + o(n^{-1}) \right]\theta_4 + 3T\left[ \frac{1}{n} + o(n^{-1}) \right]\theta_2^2
$$
由于它仍然依赖 $\theta_2^2$ ，所以需要继续计算 $\mathrm{E}(\hat{\theta}_2^2)$ ，它是
$$
\begin{aligned}
\mathrm{E}(\hat{\theta}_2^2) &= \frac{1}{n^2}\sum_{i,k=1}^n \frac{1}{\Delta t_i\Delta t_k} \mathrm{E} \left[ ( y_i - \bar{y}_i)^2( y_k - \bar{y}_k)^2 \right] \\[12pt]
&= \frac{1}{n^2}\sum_{i,k=1}^n \frac{1}{\Delta t_i\Delta t_k} \mathrm{E}\left[ (y_i^2 y_k^2) - 4(y_i\bar{y}_iy_k^2) + 2(\bar{y}_i^2 y_k^2) + 4(y_i\bar{y}_i\bar{y}_ky_k)  - 4(\bar{y}_i^2\bar{y}_ky_k) + (\bar{y}_i^2 \bar{y}_k^2) \right]
\end{aligned}
$$
这里利用了指标 $i,k$ 在求和中完全等价的特性。再利用独立性，可以分别得出
$$
\begin{aligned}
& \mathrm{E}(y_i\bar{y}_iy_k^2) = \frac{\Delta t_i}{T}\mathrm{E}(y_i^2y_k^2) \quad,\quad \mathrm{E}(\bar{y}_i^2 y_k^2) = \left(\frac{\Delta t_i}{T}\right)^2\mathrm{E}(y_i^2y_k^2) \\[8pt]
& \mathrm{E}(y_i\bar{y}_i\bar{y}_ky_k) = C_2^1 \frac{\Delta t_i\Delta t_k}{T^2}\mathrm{E}(y_i^2y_k^2) = 2\frac{\Delta t_i\Delta t_k}{T^2}\mathrm{E}(y_i^2y_k^2) \\[8pt]
& \mathrm{E}(\bar{y}_i^2\bar{y}_ky_k) = C_3^1 \frac{(\Delta t_i)^2\Delta t_k}{T^3}\sum_{i'=1}^n \mathrm{E}(y_{i'}^2y_k^2) = 3\frac{(\Delta t_i)^2\Delta t_k}{T^3}\sum_{i'=1}^n \mathrm{E}(y_{i'}^2y_k^2) \\[8pt]
& \mathrm{E}(\bar{y}_i^2 \bar{y}_k^2) = C_4^2 \frac{(\Delta t_i)^2(\Delta t_k)^2}{T^4}\sum_{i',k'=1}^n \mathrm{E}(y_{i'}^2y_{k'}^2) = 6\frac{(\Delta t_i)^2(\Delta t_k)^2}{T^4}\sum_{i',k'=1}^n \mathrm{E}(y_{i'}^2y_{k'}^2)
\end{aligned}
$$
