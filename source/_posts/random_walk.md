---
title: 随机游走与白化滤波
date: 2026-10-16 14:36:07
categories: 时间序列处理
mathjax: true
description: 随机游走以及对强自相关信号的白化
---

# 随机游走

## Wiener 过程

独立的标准白噪声序列的求和被称为**随机游走**，即

$$
w_N = \sum_{i=1}^{N} z_{i} \quad,\quad z_i \sim N(0,\sigma_i) \quad,\quad \mathrm{E}(z_i z_{i'}) = \sigma_i\delta_{ii'}
$$

只需要按照一些常数加权，这就成为许多常见现象的模型。比如说认为 $z_i$ 是速度，那么这就是粒子的 Brown 运动

$$
w(t) = \sum_{i=1}^{N(t)} z_{i} \Delta t_i \quad,\quad t = \sum_{i=1}^{N(t)} \Delta t_i
$$

$w(t)$ 是 $t$ 时刻粒子所处的位置。再比如认为 $z_i$ 是角速度，那么就有了无零漂的陀螺仪输出模型。对于随机游走，它的期望和方差分别是

$$
\mathrm{E}[w(t)] = \sum_{i=1}^{N(t)} \mathrm{E}(z_{i}) \Delta t_i = 0 \quad,\quad \mathrm{Var}[w(t)] = \sum_{i=1}^{N(t)} \mathrm{E}(z_{i}^2) \Delta t_i^2 = \sum_{i=1}^{N(t)} \sigma_i^2\Delta t_i^2
$$

在 $t$ 不变的情况下令 $N(t) \rightarrow \infty$ ，$w(t)$ 成为一个 Riemann 积分。它的期望自然是零，方差则是

$$
\mathrm{Var}[w(t)] = \lim_{N(t) \rightarrow \infty}\sum_{i=1}^{N(t)} \sigma_i^2\Delta t_i^2
$$

如果 $\sigma_i$ 的构造能够使得方差收敛且不为零，那么就称 $x(t)$ 是一个 **Wiener 过程**。这个条件要求对于足够多的 $i$ 有 $\sigma_i^2\Delta t_i^2 \propto 1/N(t) \propto \Delta t_i$，所以 $\sigma_i \propto 1/\sqrt{\Delta t_i}$. 当这个比例系数始终为1时，称 $w(t)$ 是标准的 Wiener 过程，即

$$
w(t) = \int_0^t u(\tau) \mathrm{d}\tau \quad,\quad \mathrm{d}w = z \mathrm{d}t \sim N \left(0, \sqrt{\mathrm{d}t} \right)
$$

这时可以得出标准Wiener过程的方差是

$$
\mathrm{Var}[w(t)] = \lim_{N(t) \rightarrow \infty}\sum_{i=1}^{N(t)} \Delta t_i = t
$$

标准Wiener过程与一个常义的微分之和被称为**广义 Wiener 过程**，即

{% note primary %}
$$
\mathrm{d}x = \mu\mathrm{d}t + \sigma\mathrm{d}w \quad,\quad \mathrm{d}w \sim N \left(0, \sqrt{\mathrm{d}t} \right)
$$
{% endnote %}

$\mu, \sigma$ 都是 $t$ 的函数。广义 Wiener 过程是在无零漂的随机游走中引入了一个缓慢的漂移项

## Itô 引理

对于广义 Wiener 过程的函数$f(x, t)$，对于微小的变动 $\Delta t$ ，差分可以展开写为

$$
\Delta f = \frac{\partial f}{\partial x} \Delta x + \frac{\partial f}{\partial t} \Delta t + \frac{1}{2}\frac{\partial^2 f}{\partial x^2} (\Delta x)^2 + \frac{\partial^2 f}{\partial x\partial t} \Delta x\Delta t + \frac{1}{2}\frac{\partial^2 f}{\partial t^2} (\Delta t)^2 + o \left( (\Delta t)^2 \right)
$$

这里自然 $\Delta x = \mu\Delta t + \sigma\Delta w + o(\Delta t)$，$\Delta w \sim N(0, \sqrt{\Delta t})$，不妨用一个标准正态变量 $u$ 将其写为 $\Delta w = u\sqrt{\Delta t}$ ，如此一来将上式保留到一次项就有

$$
\Delta f = \frac{\partial f}{\partial x} (\mu'\Delta t + \sigma u\sqrt{\Delta t}) + \frac{\partial f}{\partial t} \Delta t + \frac{1}{2}\frac{\partial^2 f}{\partial x^2} \sigma^2u^2\Delta t + o \left( \Delta t \right)
$$

令 $\Delta t \rightarrow 0$ ，得到极限形式的微分，并代回 $\Delta w = u\sqrt{\Delta t}$ 就有

$$
\mathrm{d}f = \left( \mu \frac{\partial f}{\partial x} + \frac{\sigma^2}{2} u^2\frac{\partial^2 f}{\partial x^2} + \frac{\partial f}{\partial t}\right) \mathrm{d}t + \sigma\frac{\partial f}{\partial x} \mathrm{d}w
$$

也即

$$
f(x, t) = \int_0^t \left( \mu \frac{\partial f}{\partial x} + \frac{\sigma^2}{2} u^2\frac{\partial^2 f}{\partial x^2} + \frac{\partial f}{\partial t}\right) \mathrm{d}\tau + \int_0^t \sigma\frac{\partial f}{\partial x} \mathrm{d}w(\tau)
$$

对于含 $u^2$ 的这一项，它也是一个随机变量。由于 $u^2$ 是标准正态变量的平方，因而服从 $\chi^2(1)$ 分布，它的期望是 $1$ ，所以这个积分项的期望就是

$$
\mathrm{E}\left( \int_0^t \frac{\sigma^2}{2} u^2\frac{\partial^2 f}{\partial x^2} \mathrm{d}\tau \right) = \int_0^t \frac{\sigma^2}{2} \frac{\partial^2 f}{\partial x^2} \mathrm{d}\tau
$$

代入不同 $t$ 的 $u(t)$ 之间的独立性，二阶矩则是

$$
\begin{aligned}
\mathrm{E}\left[\left( \int_0^t \frac{\sigma^2}{2} u^2\frac{\partial^2 f}{\partial x^2} \mathrm{d}\tau \right)^2\right] &= \int_0^t\int_0^t \frac{\sigma(\tau)^2\sigma(\tau')^2}{4} \mathrm{E}\left[u(\tau)^2u(\tau')^2\right]\frac{\partial^2 f}{\partial x^2}(\tau) \frac{\partial^2 f}{\partial x^2}(\tau') \mathrm{d}\tau\mathrm{d}\tau' \\[12pt]
&= \int_0^t\int_0^t \frac{\sigma(\tau)^2\sigma(\tau')^2}{4} \mathrm{E}[u(\tau)^2]\mathrm{E}[u(\tau')^2]\frac{\partial^2 f}{\partial x^2}(\tau) \frac{\partial^2 f}{\partial x^2}(\tau') \mathrm{d}\tau\mathrm{d}\tau' \\[12pt]
&= \left( \int_0^t \frac{\sigma^2}{2} \frac{\partial^2 f}{\partial x^2} \mathrm{d}\tau \right)^2
\end{aligned}
$$

固然 $\tau=\tau'$ 时 $\mathrm{E}\left[u(\tau)^2u(\tau')^2\right] = \mathrm{E}\left[u(\tau)^4\right]$ ，但是这一条线在整个面积分中是没有贡献的。所以可以得到积分式的方差是

$$
\mathrm{Var}\left( \int_0^t \frac{\sigma^2}{2} u^2\frac{\partial^2 f}{\partial x^2} \mathrm{d}\tau \right) = \mathrm{E}\left[\left( \int_0^t \frac{\sigma^2}{2} u^2\frac{\partial^2 f}{\partial x^2} \mathrm{d}\tau \right)^2\right] - \mathrm{E}\left( \int_0^t \frac{\sigma^2}{2} u^2\frac{\partial^2 f}{\partial x^2} \mathrm{d}\tau \right)^2 = 0
$$

也就是说在宏观的时间尺度上看来，这一积分项总是取到它的期望，实际上是个定值。将其再代回就得到

$$
f(x, t) = \int_0^t \left( \mu \frac{\partial f}{\partial x} + \frac{\sigma^2}{2} \frac{\partial^2 f}{\partial x^2} + \frac{\partial f}{\partial t}\right) \mathrm{d}\tau + \int_0^t \sigma\frac{\partial f}{\partial x} \mathrm{d}w(\tau))
$$

求回微分就是

{% note primary %}

**Itô 引理**：对于一个广义Wiener过程 $\mathrm{d}x = \mu\mathrm{d}t + \sigma\mathrm{d}w$ ，这里 $\mathrm{d}w \sim N(0, \sqrt{\mathrm{d}t})$ ，函数 $f(x(t),t)$ 的全微分是
$$
\mathrm{d}f = \left( \mu \frac{\partial f}{\partial x} + \frac{\sigma^2}{2} \frac{\partial^2 f}{\partial x^2} + \frac{\partial f}{\partial t}\right) \mathrm{d}t + \sigma\frac{\partial f}{\partial x} \mathrm{d}w
$$
{% endnote %}



## 几何Brown运动

令 $\mathrm{d}x = \mu x\mathrm{d}t + \sigma x \mathrm{d}w$ ，此时的广义 Wiener 过程被称为**几何 Brown 运动**，现在让 $f(x,t) = \ln x$ ，代入 Itô引理显然有

$$
\mathrm{d}f = \left( \mu - \frac{\sigma^2}{2} \right) \mathrm{d}t + \sigma \mathrm{d}w
$$

假定 $\mu, \sigma$ 在所关注的时间段内都是常数，积分得到

$$
\ln x(t) = \left( \mu - \frac{\sigma^2}{2} \right) t + \sigma w(t)
$$

由于 $w(t)$ 是标准 Wiener 过程，所以这意味着

$$
\ln x(t) \sim N\left( \left( \mu - \frac{\sigma^2}{2} \right)t,\ \sigma^2 t \right)
$$

证券的价格 $P(t)$ 是典型的几何 Brown 运动，证券的对数收益率定义为

$$
r(\Delta t) = \ln P(t) - \ln P(t - \Delta t) = \int_{t-\Delta t}^t \left( \mu - \frac{\sigma^2}{2} \right) \mathrm{d}\tau + \int_{t-\Delta t}^t \sigma \mathrm{d}w(\tau)
$$

完全一样地，就有

{% note primary %}

**对数收益率的分布**：如果价格的变动是一个几何 Brown 运动，那么它的对数收益率服从如下正态分布
$$
r(\Delta t) = \left( \mu - \frac{\sigma^2}{2} \right) \Delta t + \sigma \Delta w \sim N\left( \left( \mu - \frac{\sigma^2}{2} \right) \Delta t,\ \sigma^2\Delta t \right)
$$
{% endnote %}

并且不同时间段内的 $r(\Delta t)$ 是相互独立的。在之后的一节，为方便将记 $\mu' = \mu - \sigma^2/2$ 

# 强相关信号的白化

来计算随机游走的自相关系数 $\gamma(l)$ 
$$
\gamma(l) = \frac{1}{\mathrm{Var}(w_n)} \mathrm{E}\left[\left(\sum_{i=1}^n z_i\Delta t_i\right)\left(\sum_{i=1}^{n-l} z_i\Delta t_i\right)\right] = \frac{\sum_{i=1}^{n-l} \sigma_i^2(\Delta t_i)^2}{\sum_{i=1}^n \sigma_i^2(\Delta t_i)^2}
$$
当随机游走已经发生很长时间后，$n \rightarrow \infty$ ，于是 $\forall l, \gamma(l) \rightarrow 1$ ，这意味着随机游走具有很强的时间相关性。或者根据 Wiener-Khinchin 定理，这意味着随机游走的功率谱密度高度集中于直流附近，有非常强的低频分量

对类似的这种时间强相关信号进行去相关的过程被称为**白化**，它的目的是构造出一个线性系统，使得时间强相关信号经过该系统处理之后成为（或至少接近）白噪声。也就是具有尖锐的自相关函数和平坦的功率谱密度

实际上，对于一个 PSD 的对数始终存在的信号，可以对其进行 Fourier 展开
$$
\ln S(\omega) = \sum_{n=-\infty}^{+\infty} v_n e^{-j\omega n} = v_0 + \sum_{n=-\infty}^{-1} v_n e^{-j\omega n} + \sum_{n=1}^{+\infty} v_n e^{-j\omega n}
$$

由于 PSD 是功率谱，所以始终是非负实值，这天然保证了对数的存在性。一般可能导致其对数不存在的一个情况是：信号有一个直流分量，或被调制，导致在直流处或者调制频率处出现一个 Dirac 函数。这只要在求 PSD 前先扣除直流分量即可解决

如此一来 $\ln S(\omega)$ 也是实数，按照 Fourier 变换的性质有 $v_{-n} = v_{n}^\ast$ ，所以
$$
S(\omega) = e^{v_0} \exp\left[ \sum_{n=1}^{+\infty} v_n e^{-j\omega n} \right] \exp\left[ \sum_{n=1}^{+\infty} v_n^\ast e^{j\omega n} \right]
$$
$e^{v_0}$ 作为一个常数，代表了一个平坦的 PSD ，也就是白噪声的情况。所以若是记 $H(\omega) = \exp\left[ \sum_{n=1}^{+\infty} v_n e^{-j\omega n} \right]$ ，那么上式就意味着

{% note primary %}

**Wold 表示**：对于一个 PSD 的对数 $\ln S(\omega)$ 存在，且可以被 Fourier 展开的随机信号，总存在一个线性系统能够将该信号白化，它的传递函数是
$$
H^{-1}(\omega) = \exp\left[ -\sum_{n=1}^{+\infty} v_n e^{-j\omega n} \right] \quad,\quad v_n = \frac{1}{2\pi} \int_{-\pi}^\pi \ln S(\omega) e^{j\omega n} \mathrm{d}\omega
$$

{% endnote %}

时间强相关信号的 PSD 具有低频强、高频弱的特点，对其进行白化的滤波器需要将 PSD 抹平，因而往往具有高通的特点。比如随机游走的白化滤波器显然就是一阶差分
$$
\epsilon_n = w_n - w_{n-1} \quad\Rightarrow\quad H^{-1}(\omega) = \frac{W(\omega)}{E(\omega)} = 1-e^{-j\omega}
$$
它在两个端点处的幅频响应分别是 $|H^{-1}(0)|^2 = 0$ 以及 $|H^{-1}(\pi)|^2 = 2$ 

对于其它时间强相关的信号，自然也可以通过摆放零极点设计 ARMA 滤波器来对其进行白化。如此一来，一般形式的白化系统可以写为
$$
w_n = \sum_{k=1}^p a_p w_{n-p} + \sum_{k=1}^q b_q \epsilon_{n-q} + \epsilon_n
$$
这里 $\epsilon_n$ 是对 $w_n$ 白化后得到的白噪声。将上式记为 $w_n = \hat{w}_n + \epsilon_n$ ，于是 $\hat{w}_n$ 是一个利用此前的信息对 $w_n$ 进行的预测，而 $\epsilon_n$ 是一个白噪声，这意味着它已经无法用 $\epsilon_{n-1}$ 来预测。因此白化的意义就在于将能够用于预测的信息剥离出来，并描述为一个系统以备应用，最终剩下的就是完全无法预测的白噪声
