---
title: 受确定性调制的随机过程平稳性
date: 2026-12-18 23:37:10
categories: 时间序列处理
mathjax: true
description: 经历LTI系统和确定性调制之后的随机过程的平稳性特点
---

# 调制

基于各式各样的原因，在许多系统中都会对信源发出的信号施加调制。尤其是对低频信号，会将其通过调制搬移到高频再传输。不过信源除了发出有效的低频信号，很多时候也会难以避免地携带噪声。将信源发出的噪声记为 $a(t)$ ，这是一个随机过程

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
\mathrm{E}[v(t)v(t-\tau)] &= \iint_{\mathbb{R}^2} \mathrm{E}[a(\xi)a(\xi')]m(\xi)m(\xi') h(t-\xi)h(t-\tau-\xi') \mathrm{d}\xi\mathrm{d}\xi' \\[8pt]
&= \sum_{k,k'=-\infty}^{+\infty} \iint_{\mathbb{R}^2} [C(\xi' - \xi) + \mu^2] M_kM_{k'} h(t-\xi)h(t-\tau-\xi') e^{j\omega_m(k\xi+k'\xi')} \mathrm{d}\xi\mathrm{d}\xi'
\end{aligned}
$$
同样地，令 $\xi \leftarrow t -\xi$ ，$\xi' \leftarrow t-\xi'$ ，这之后再令 $\eta = \xi-\xi'$ ，那么
$$
\mathrm{E}[v(t)v(t-\tau)] = \sum_{k,k'=-\infty}^{+\infty} M_kM_{k'} e^{j(k+k')\omega_m t} \iint_{\mathbb{R}^2} [C(\eta) + \mu^2] h(\xi)h(\xi-\eta-\tau) e^{-j\omega_m[(k+k')\xi-k'\eta]} \mathrm{d}\xi\mathrm{d}\eta
$$
其中
$$
\mu^2 \iint_{\mathbb{R}^2} h(\xi)h(\xi-\eta-\tau) e^{-j\omega_m[(k+k')\xi-k'\eta]} \mathrm{d}\xi\mathrm{d}\eta = \mu^2 H(k\omega_m)H(k'\omega_m) e^{-jk'\omega_m\tau}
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

正如上面所表现的，一般的广义循环平稳过程的期望和自协方差总可以写为三角级数的形式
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

## 解调后的期望

锁定放大的过程表述为
$$
d(t) = [\sin(\omega_m t + \varphi)v(t)] \ast f(t) = \int_{-\infty}^{+\infty} \sin(\omega_m \xi + \varphi)v(\xi) f(t-\xi) \mathrm{d}\xi
$$
这里 $\varphi$ 是正弦本振信号的解调相位，函数 $f$ 是低通滤波器的核函数。式中的 $\sin(\omega_m t + \varphi)v(t)$ 仍然是一个以 $2\pi/\omega_m$ 为循环周期的广义循环平稳过程；而锁定放大的滤波带宽都是远小于 $\omega_m$ 的，所以 $d(t)$ 基本可以被视为一个一般的广义平稳过程

来看它的期望
$$
\begin{aligned}
\mathrm{E}[d(t)] &= \int_{-\infty}^{+\infty} \sin(\omega_m \xi + \varphi)\mathrm{E}[v(\xi)] f(t-\xi) \mathrm{d}\xi \\[8pt]
&= \frac{1}{2j}\sum_{k=-\infty}^{+\infty} \mu_k \int_{-\infty}^{+\infty} \left[e^{j[(k+1)\omega_m \xi + \varphi]} - e^{j[(k-1)\omega_m \xi - \varphi]} \right] f(t-\xi) \mathrm{d}\xi
\end{aligned}
$$
几乎完全一样地，只需要 $\xi \leftarrow t-\xi$ ，上式成为
$$
\mathrm{E}[d(t)] = \frac{1}{2j}\sum_{k=-\infty}^{+\infty} \mu_k \int_{-\infty}^{+\infty} \left[e^{j[(k+1)\omega_m (t-\xi) + \varphi]} - e^{j[(k-1)\omega_m (t-\xi) - \varphi]} \right] f(\xi) \mathrm{d}\xi
$$
对 $\xi$ 的积分实际上给出核函数 $f$ 的 Fourier 变换，即频域传递函数 $F$ 。由于锁定放大的滤波带宽远小于 $\omega_m$ ，因此分别只保留 $k+1=0$ 和 $k-1=0$ 的分量即可，这样一来就有

{% note primary %}

**循环平稳过程锁定放大之后的期望**：记 $v(t)$ 是一个广义循环平稳过程，循环基频为 $\omega_m$ ，各阶循环期望为 $\mu_k$ ；采用基频进行锁定放大后的结果记为 $d(t)$ ，那么
$$
\mathrm{E}[d(t)] = F(0)\mathrm{Im}(e^{-j\varphi}\mu_1)
$$
这里 $F$ 是锁定放大过程中低通滤波的频域传递函数，$\varphi$ 是正弦本振的解调相位

{% endnote %}

这里式中利用了实信号 Fourier 系数的特性 $\mu_{-k} = \mu_k^\ast$ 

## 解调后的自协方差

锁定放大后的自协方差 $\mathrm{Cov}(d,\tau) =\mathrm{E}[d(t)d(t-\tau)] - \mathrm{E}[d(t)]^2$ ，来计算
$$
\begin{aligned}
\mathrm{E}[d(t)d(t-\tau)] &= \iint_{\mathbb{R}^2} \sin(\omega_m \xi + \varphi)\sin(\omega_m \xi' + \varphi)\mathrm{E}[v(\xi)v(\xi')] f(t-\xi)f(t-\tau-\xi') \mathrm{d}\xi\mathrm{d}\xi' \\[8pt]
&= -\frac{1}{4}\iint_{\mathbb{R}^2} \left[e^{j[\omega_m (\xi+\xi')+2\varphi]} + e^{-j[\omega_m (\xi+\xi')+2\varphi]} - e^{j\omega_m (\xi-\xi')} - e^{-j\omega_m (\xi-\xi')} \right] \\[8pt]
&\quad\quad\quad \cdot \left[ \Gamma(\xi-\xi', \xi) + \mu(\xi)\mu(\xi') \right]f(t-\xi)f(t-\tau-\xi') \mathrm{d}\xi\mathrm{d}\xi'
\end{aligned}
$$
含有 $\mu(\xi)\mu(\xi')$ 这一项在计算完后就等于 $\mathrm{E}[d(t)]^2$ ，因而二者相减结果为零。于是对上式，令 $\xi \leftarrow t -\xi$ ，$\xi' \leftarrow t-\xi'$ ，之后再令 $\eta = \xi-\xi'$ ，就有
$$
\begin{aligned}
\mathrm{Cov}(d,\tau) = -\frac{1}{4}\iint_{\mathbb{R}^2} & \left[e^{j[2\omega_m (t-\xi)+\omega_m\eta+2\varphi]} + e^{-j[2\omega_m (t-\xi)+\omega_m\eta+2\varphi]} - e^{j\omega_m \eta} - e^{-j\omega_m \eta} \right] \\[8pt]
&\Gamma(\eta, t-\xi)f(\xi)f(\xi-\eta-\tau) \mathrm{d}\xi\mathrm{d}\eta
\end{aligned}
$$
将 $\Gamma(\eta, t-\xi)$ 做 Fourier 展开，上式可以写为两部分
$$
\begin{aligned}
\mathrm{Cov}(d,\tau) = & -\frac{1}{4} \sum_{k=-\infty}^{+\infty} \iint_{\mathbb{R}^2} \left[e^{j[(k+2)\omega_m (t-\xi)+\omega_m\eta+2\varphi]} + e^{j[(k-2)\omega_m (t-\xi)-\omega_m\eta-2\varphi]} \right] \Gamma_k(\eta)f(\xi)f(\xi-\eta-\tau) \mathrm{d}\xi\mathrm{d}\eta \\[8pt]
& +\frac{1}{4} \sum_{k=-\infty}^{+\infty} \iint_{\mathbb{R}^2}\left[ e^{j[k\omega_m (t-\xi)+\omega_m\eta]} + e^{j[k\omega_m (t-\xi)-\omega_m\eta]} \right] \Gamma_k(\eta)f(\xi)f(\xi-\eta-\tau) \mathrm{d}\xi\mathrm{d}\eta
\end{aligned}
$$

___

关于 $\xi$ 的积分是 $f$ 与自身卷积的 Fourier 变换，因而在频域就是 $F$ 与自身的乘积。不如来反演一遍：
$$
\int_{-\infty}^{+\infty} f(\xi)f(\xi-\eta-\tau) e^{-jk\omega_m\xi} \mathrm{d}\xi = \frac{1}{4\pi^2}\iiint_{\mathbb{R}^3} F(\omega)F(\omega') e^{j(\omega + \omega' - k\omega_m)\xi} e^{-j\omega'(\eta+\tau)} \mathrm{d}\xi\mathrm{d}\omega\mathrm{d}\omega'
$$
该式的结果显然是
$$
\frac{1}{2\pi}\int_{-\infty}^{+\infty} F(\omega)F(-\omega+k\omega_m) e^{j(\omega - k\omega_m)(\eta+\tau)} \mathrm{d}\omega \approx \frac{1}{2\pi}\left[\int_{-\infty}^{+\infty} |F(\omega)|^2 e^{j\omega(\eta+\tau)} \mathrm{d}\omega\right]\delta_{k0}
$$
这里利用了滤波器带宽远小于 $\omega_m$ 的设定，以及实信号 Fourier 变换的特性 $F(-\omega) = F^\ast(\omega)$ 

___

这样一来，$\mathrm{Cov}(d,\tau)$ 又可以写为
$$
\begin{aligned}
\mathrm{Cov}(d,\tau) = & -\frac{1}{8\pi} \int_{-\infty}^{+\infty} \left[ e^{j2\varphi}\int_{-\infty}^{+\infty} \Gamma_{-2}(\eta)e^{j(\omega+\omega_m)\eta} \mathrm{d}\eta + e^{-j2\varphi}\int_{-\infty}^{+\infty} \Gamma_2(\eta)e^{j(\omega-\omega_m)\eta} \mathrm{d}\eta \right] |F(\omega)|^2 e^{j\omega\tau}\mathrm{d}\omega \\[8pt]
& +\frac{1}{8\pi} \int_{-\infty}^{+\infty} \left[\int_{-\infty}^{+\infty} \Gamma_0(\eta) \left( e^{j(\omega + \omega_m)\eta} + e^{j(\omega-\omega_m)\eta} \right) \mathrm{d}\eta\right] |F(\omega)|^2 e^{j\omega\tau}\mathrm{d}\omega
\end{aligned}
$$
由于自协方差也是实数，所以 $\Gamma_{-2}(\eta) = \Gamma_2^\ast(\eta)$ ，因而上式可以继续写为
$$
\mathrm{Cov}(d,\tau) = \frac{1}{8\pi} \int_{-\infty}^{+\infty} \left[ S_0(\omega_m-\omega) + S_0(-\omega_m-\omega)  - e^{-j2\varphi}S_2(\omega_m - \omega) - e^{j2\varphi}S_2(-\omega_m - \omega)\right] |F(\omega)|^2 e^{j\omega\tau}\mathrm{d}\omega
$$
对于 $S_0(-\omega_m - \omega)$ 这一项，首先令 $\omega \leftarrow -\omega$ ，然后利用 $S_0(-\omega_m + \omega) = S_0^\ast(\omega_m - \omega)$ ；对于 $S_2(-\omega_m-\omega)$ 完全同理。这样上式最终成为

{% note primary %}

**循环平稳过程锁定放大之后的自协方差**：记 $v(t)$ 是一个广义循环平稳过程，循环基频为 $\omega_m$ ，各阶循环自协方差为 $\Gamma_k(\tau)$ ；采用基频进行锁定放大后的结果记为 $d(t)$ ，那么它的自协方差
$$
\mathrm{Cov}(d,\tau) = \frac{1}{2} \mathrm{Re} \left\{ \frac{1}{2\pi} \int_{-\infty}^{+\infty} \left[ S_0(\omega_m-\omega) - e^{-j2\varphi}S_2(\omega_m - \omega)\right] |F(\omega)|^2 e^{j\omega\tau}\mathrm{d}\omega \right\}
$$
这里 $F$ 是锁定放大过程中低通滤波的频域传递函数，$\varphi$ 是正弦本振的解调相位

{% endnote %}

如果低通滤波器的带宽够窄、降速够快（在数字系统中几百阶的速降滤波器很容易实现），而且 $S_0, S_2$ 在这个带宽内都是近似平坦的，那么上式可以简化为
$$
\mathrm{Cov}(d,\tau) = \frac{1}{2} \mathrm{Re} \left[ S_0(\omega_m) - e^{-j2\varphi}S_2(\omega_m)\right] \cdot \left[ \frac{1}{2\pi} \int_{-\infty}^{+\infty}  |F(\omega)|^2 e^{j\omega\tau}\mathrm{d}\omega \right]
$$
这里可以将后半部分提出实部算子之外是因为 $|F(\omega)|^2 = F(\omega)F^\ast(\omega) = F(\omega)F(-\omega)$ ，它显然是一个偶函数；而偶函数的 Fourier 变换必然是实数，无需再额外取实部



