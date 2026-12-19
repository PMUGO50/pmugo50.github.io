---
title: 受确定性调制的随机过程平稳性
date: 2026-12-18 23:37:10
categories: 时间序列处理
mathjax: true
description: 经历LTI系统和确定性调制之后的随机过程的平稳性特点
---

# 调制

对于一个给定系统的输出，总的噪声可能来源于两方面：信源自身的噪声，以及信道（传输系统）的噪声。对于后者，只要它的 PSD 不是完全平坦，那么就可以找到 PSD 最小的那个频率，并将信源发出的信号调制到这个频率的载波上，最后在信池处进行锁定放大，这样就对传输系统的噪声构成了抑制作用

在实际中，传输系统噪声的 PSD 往往在总体上具有 $1/f$ 或者 $1/f^2$ 的形状，是典型的红噪声。因此通过施加调制将信号搬移到高频区域，可以规避此类噪声的影响。于是剩下的就是信源的噪声 $a(t)$ ，这是一个随机过程

假定系统是线性定常（LTI）的，噪声经过调制以及系统之后，到达信池时写为 $v(t)$ ；并以幅度调制为例，记周期性的调制信号是 $m(t)$ ，它的基频是 $\omega_m$ ，那么就有
$$
v(t) = \int_{-\infty}^{+\infty} a(\xi)m(\xi) h(t-\xi) \mathrm{d}\xi \quad,\quad m(t) = \sum_{k=-\infty}^{+\infty} M_k e^{jk\omega_m t}
$$
这里 $h$ 是 LTI 系统的核函数，以下始终假设

- 信源发出的 $a(t)$ ，系统的核函数 $h(t)$ ，载波信号 $m(t)$ 都取实值
- $a(t)$ 是广义平稳的，即期望 $\mathrm{E}[a(t)] = \mu$ 和自协方差 $\mathrm{E}\{[a(t)-\mu][a(t-\tau)-\mu]\} = C(\tau)$ 都不依赖于具体的时刻

# 循环平稳性

## 期望

这样，$v(t)$ 的期望是
$$
\mathrm{E}[v(t)] = \int_{-\infty}^{+\infty} \mathrm{E}[a(\xi)]m(\xi) h(t-\xi) \mathrm{d}\xi = \mu \sum_{k=-\infty}^{+\infty} \int_{-\infty}^{+\infty} M_k h(t-\xi) e^{jk\omega_m\xi} \mathrm{d}\xi
$$

令 $\xi \leftarrow t-\xi$ ，并代入上式即可得到
$$
\begin{aligned}
\mathrm{E}[v(t)] = \mu \sum_{k=-\infty}^{+\infty} M_ke^{jk\omega_m t}\left[\int_{-\infty}^{+\infty} h(\xi) e^{-jk\omega_m\xi} \mathrm{d}\xi\right] = \mu \sum_{k=-\infty}^{+\infty} M_kH(k\omega_m)e^{jk\omega_m t}
\end{aligned}
$$

频域传递函数 $H(\omega)$ 是 $h(t)$ 的 Fourier 变换，上式显然是一个以 $2\pi/\omega_m$ 为周期变化的量。这意味着它满足 $\mathrm{E}[v(t)] = \mathrm{E}[v(t + 2\pi/\omega_m)]$ 

对于像这样存在一个常数周期 $T$ 使得 $\mathrm{E}[v(t)] = \mathrm{E}[v(t + T)]$ 的随机过程，称该过程的**期望是循环平稳的** ，$T$ 被称为**循环周期** 

## 自协方差

接下来，$v(t)$ 的自协方差是
$$
\Gamma(\tau) = \mathrm{E}\left\{ \left[v(t) - \mathrm{E}(v(t))\right] \cdot \left[v(t-\tau) - \mathrm{E}(v(t-\tau))\right] \right\} = \mathrm{E}[v(t)v(t-\tau)] - \mathrm{E}[v(t)]\mathrm{E}[v(t-\tau)]
$$
将其中的 $\mathrm{E}[v(t)v(t-\tau)]$ 展开写为
$$
\begin{aligned}
\mathrm{E}[v(t)v(t-\tau)] &= \int_{-\infty}^{+\infty}\int_{-\infty}^{+\infty} \mathrm{E}[a(\xi)a(\xi')]m(\xi)m(\xi') h(t-\xi)h(t-\tau-\xi') \mathrm{d}\xi\mathrm{d}\xi' \\[8pt]
&= \sum_{k,k'=-\infty}^{+\infty} \int_{-\infty}^{+\infty}\int_{-\infty}^{+\infty} [C(\xi' - \xi) + \mu^2] M_kM_{k'} h(t-\xi)h(t-\tau-\xi') e^{j\omega_m(k\xi+k'\xi')} \mathrm{d}\xi\mathrm{d}\xi'
\end{aligned}
$$
同样地，令 $\xi \leftarrow t -\xi$ ，$\xi' \leftarrow t-\xi'$ ，这之后再令 $\eta = \xi-\xi'$ ，那么
$$
\mathrm{E}[v(t)v(t-\tau)] = \sum_{k,k'=-\infty}^{+\infty} M_kM_{k'} e^{j(k+k')\omega_m t} \int_{-\infty}^{+\infty}\int_{-\infty}^{+\infty} [C(\eta) + \mu^2] h(\xi)h(\xi-\eta-\tau) e^{-j\omega_m[(k+k')\xi-k'\eta]} \mathrm{d}\xi\mathrm{d}\eta
$$
其中
$$
\mu^2 \int_{-\infty}^{+\infty}\int_{-\infty}^{+\infty} h(\xi)h(\xi-\eta-\tau) e^{-j\omega_m[(k+k')\xi-k'\eta]} \mathrm{d}\xi\mathrm{d}\eta = \mu^2 H(k\omega_m)H(k'\omega_m) e^{-jk'\omega_m\tau}
$$
因此这一项对 $k,k'$ 求和完之后完全与 $\mathrm{E}[v(t)]\mathrm{E}[v(t-\tau)]$ 相等，最终
$$
\Gamma(\tau) = \sum_{k,k'=-\infty}^{+\infty} M_kM_{k'} e^{j(k+k')\omega_m t} \int_{-\infty}^{+\infty} C(\eta) \left[\int_{-\infty}^{+\infty} h(\xi)h(\xi-\eta-\tau) e^{-j(k+k')\omega_m\xi} \mathrm{d}\xi \right] e^{jk'\omega_m\eta}\mathrm{d}\eta
$$
记 $k+k' = n$ ，那么
$$
\Gamma(\tau) = \sum_{n=-\infty}^{+\infty} \left\{ \sum_{k=-\infty}^{+\infty} M_kM_{k-n}  \int_{-\infty}^{+\infty} C(\eta) \left[\int_{-\infty}^{+\infty} h(\xi)h(\xi-\eta-\tau) e^{-jn\omega_m\xi} \mathrm{d}\xi \right] e^{j(k-n)\omega_m\eta}\mathrm{d}\eta \right\} e^{jn\omega_m t}
$$
该式也是一个以 $2\pi/\omega_m$ 为周期变化的量，意味着它也同样满足 $\Gamma(\tau) = \Gamma(\tau + \pi/\omega_m)$ 

同样地，对于像这样存在循环周期 $T$ 使得 $\Gamma(\tau) = \Gamma(\tau + T)$ 的随机过程，称该过程的**自协方差是循环平稳的**。对于期望和自协方差都存在且循环平稳的过程，称其是一个**广义循环平稳过程** 

## 循环统计量

正如上面所表现的，一般的循环平稳过程的期望和自协方差总可以写为三角级数的形式
$$
\mu(t) = \sum_{k=-\infty}^{+\infty} \mu_k e^{jk\omega_m t} \quad,\quad \Gamma(\tau, t) = \sum_{k=-\infty}^{+\infty} \Gamma_k(\tau) e^{jk\omega_m t}
$$
这里 $\mu_k, \Gamma_k(\tau)$ 分别被称为**循环期望**和**循环自协方差** 

与此同时，自协方差的 Fourier 变换，与一般的广义平稳过程一样，被称为功率谱密度，即
$$
S(\omega, t) = \int_{-\infty}^{+\infty} \Gamma(\tau, t) e^{-j\omega\tau}\mathrm{d}\tau
$$
它也可以写为
$$
S(\omega, t) = \sum_{k=-\infty}^{+\infty} S_k(\omega) e^{jk\omega_m t} \quad,\quad S_k(\omega) = \int_{-\infty}^{+\infty} \Gamma_k(\tau) e^{-j\omega\tau}\mathrm{d}\tau
$$
这里 $S_k(\omega)$ 则被称为**循环功率谱密度** 

# 锁定放大
