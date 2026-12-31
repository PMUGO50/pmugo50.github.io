---
title: 利用有限样本进行谱估计
date: 2027-01-09 22:15:02
categories: 时间序列处理
mathjax: true
description: 对于获得的有限样本，通过加窗改善谱估计的有效性
---

# 简单的谱估计

## 采样过程中的频谱交叠

对一个连续信号 $x(t)$ ，它的 Fourier 变换是 $X_c(\omega) = \int_{-\infty}^{+\infty} x(t) e^{-j\omega t} \mathrm{d}t$ ；现在以 $T_s$ 的时间进行零阶采样，得到 $x_n = x(nT_s)$ ，并以一个 Riemann 和来代替 $X_c(\omega)$ 的积分表示：
$$
X(\omega) = T_s \sum_{n=-\infty}^{+\infty} x_n e^{-j\omega nT_s}
$$
随着 $T_s \rightarrow 0$ 上式收敛到 $X_c(\omega)$ 

> 对现实中可测物理量的采样总会有个时间起点，而 $t<0$ 的部分是没有定义的。一个处理方法是进行偶延拓，即令 $x(-t) = x(t)$ ，因而 $x_{-n} = x_n$ 
>
> 这样做的好处在于：由于 Fourier 变换具有实部-偶部对应特性，对一个实值序列进行偶延拓之后，它的 Fourier 变换也将是实值且偶对称的。之后将始终默认 $x_{-n} = x_n$ 

然而实际的 $T_s$ 总是非零的，即采样频率 $\omega_s = 2\pi/T_s$ 不可能是无限大的。为了观察这种有限采样频率的影响，可以将 $X(\omega)$ 重新写为
$$
X(\omega) = T_s \sum_{n=-\infty}^{+\infty} \int_{-\infty}^{+\infty} x_n \delta(t-nT_s) e^{-j\omega t} \mathrm{d}t = T_s \int_{-\infty}^{+\infty} x(t) \left[\sum_{n=-\infty}^{+\infty}\delta(t-nT_s)\right] e^{-j\omega t} \mathrm{d}t
$$
直接采用定义式就可以得出这里 $\sum_{n=-\infty}^{+\infty} \delta(t-nT_s)$ 的 Fourier 变换是 $\sum_{n=-\infty}^{+\infty} e^{j\omega nT_s} = (2\pi/T_s)\sum_{n=-\infty}^{+\infty} \delta(\omega - 2n\pi/T_s)$ ，于是利用 Fourier 变换的乘积-卷积性质，得到
$$
X(\omega) = \frac{T_s}{2\pi} \left[ X_c(\omega) \ast \frac{2\pi}{T_s}\sum_{n=-\infty}^{+\infty} \delta\left(\omega - n\frac{2\pi}{T_s}\right) \right] = \sum_{n=-\infty}^{+\infty} X_c\left(\omega - n\omega_s\right)
$$
那么在给定的 $\omega$ 处，$X(\omega)$ 是一系列 $X_c(\omega)$ 分别平移 $n\omega_s$ 之后的叠加。如果说原本 $X_c(\omega)$ 就在 $|\omega|\geq\omega_s/2$ 时为零，那么
$$
X(\omega) = \begin{cases} X_c(\omega) &,|\omega| < \omega_s/2 \\[6pt] X(\omega+\omega_s) &,\mathrm{else}\end{cases}
$$
在这种情况下原本 $X_c(\omega)$ 的所有信息都被保留下来了，只不过进行了周期延拓，因而只要用一个低通滤波器作用在 $x_n$ 上就可以恢复 $x(t)$ ；反之 $X(\omega)$ 就将被一系列的 $X_c(\omega - n\omega_s)$ 干扰，导致无法通过 $x_n$ 来恢复 $x(t)$ 

尤其是，如果 $x(t)$ 是一个宽带的零期望噪声信号，假设噪声平稳，此时不同频率之间的 $X_c(\omega)$ 不相关，就有
$$
\mathrm{Var}[X(\omega)] = \mathrm{E}[|X(\omega)|^2] = \sum_{n=-\infty}^{+\infty} \mathrm{E}[|X_c\left(\omega - n\omega_s\right)|^2]
$$
这会导致采样后噪声的方差被这种“混叠现象”增强。通过在**采样前**施加一个单边带宽小于 $\omega_s/2$ 的频窗进行低通滤波，可以抑制 $|n|>0$ 时的 $X_c(\omega - n\omega_s)$ ；尽管上式中的求和是从 $-\infty$ 到 $+\infty$ ，但只要滤波器幅频响应在远处具有 $o[(n\omega_s)^{-1}]$ 的衰减速度，最终的求和就是收敛的

## 有限样本下直接估计的误差

然而实际中，$X(\omega)$ 也是不可获得的，这是因为采样序标 $n$ 总是有限的，不可能从 $-\infty$ 到 $+\infty$ ；假定能实际获得到的 $n$ 是从 $0$ 到 $N-1$ ，那么利用偶对称性，可用的估计值是

$$
\hat{X}(\omega) = T_s \left[ x_0 + \sum_{n=1}^{N-1} x_n \left(e^{-j\omega nT_s} + e^{j\omega nT_s}\right) \right]
$$
随着 $N \rightarrow \infty$ 上式也将收敛到 $X(\omega)$ ；所以只要同时 $\omega_s$ 足够高且 $N$ 足够大，那么 $\hat{X}(\omega)$ 就能构成对 $X_c(\omega)$ 的有效估计。不过实际中这两个条件也许并不总能很好地满足，前者的影响就是频谱的交叠，后者的影响则可以做如下考虑

将上式重新写为
$$
\hat{X}(\omega) = T_s \sum_{n=-\infty}^{\infty} d_{N,n}x_n e^{-j\omega nT_s} \quad,\quad d_{N,n} = \begin{cases} 1 &,|n| \leq N-1 \\[6pt] 0 &,|n|>N-1 \end{cases}
$$
这样 $d_{N,n}$ 往往也被称为一个**矩形窗**，它的 Fourier 变换是
$$
D_N(\omega) = \sum_{n=-(N-1)}^{N-1} e^{-j\omega nT_s} = \frac{e^{j\omega NT_s} - e^{-j\omega (N-1)T_s}}{1 - e^{-j\omega T_s}} = \frac{\sin \left[(N+1/2)\omega T_s\right]}{\sin(\omega T_s/2)}
$$
___

矩形窗的 Fourier 变换 $D_N$ 被称为 **Dirichlet 核** ，它的周期为 $\omega_s$ ；随着 $N$ 增大它成为一个密度集中在 $k\omega_s$ 附近的函数。以零附近为例，当 $N$ 较大时：

- 主极值 $D_N(0) = 2N+1$ 
- 主极值周围的第一个零点位于 $|\omega| = \omega_s/(2N+1)$ ，因而主瓣宽度为 $\omega_s/(N+1/2)$ 
- 除主瓣之外还有旁瓣，第一个次极值接近 $D_N(3\omega_s/(2N+1)) \approx -(2N+1)/3\pi$ ，第二个次极值接近 $D_N(5\omega_s/(2N+1)) \approx (2N+1)/5\pi$ . . .
- 所有旁瓣的两个零点之间的宽度是 $\omega_s/(2N+1)$ 

___

现在利用 Fourier 变换的乘积-卷积性质得到
$$
\hat{X}(\omega) = \frac{T_s}{2\pi} \left[ X(\omega) \ast D_N(\omega) \right] = \frac{T_s}{2\pi} \int_0^{\omega_s} X(\nu) D_N(\omega - \nu) \mathrm{d}\nu
$$

利用 Dirichlet 核的性质，该式也可以继续近似写为 Riemann 和的形式。如果记 $\Delta \nu = \omega_s / (2N+1)$ ，那么这只需要将 $\mathrm{d}\nu$ 用 $\Delta \nu/2$ 来代替即可
$$
\begin{aligned}
\hat{X}(\omega) &\approx \frac{T_s}{2\pi} \left\{ X(\omega) D_N(0) \Delta \nu + \left[ X\left(\omega - 3\Delta\nu \right) D_N\left( 3\Delta\nu \right) + X\left(\omega + 3\Delta\nu \right) D_N\left( -3\Delta\nu \right) \right]\frac{\Delta \nu}{2} + \cdots \right\} \\[8pt]
&= X(\omega) - \frac{1}{6\pi}\left[ X\left(\omega - 3\Delta\nu \right) + X\left(\omega + 3\Delta\nu \right) \right] + \frac{1}{10\pi}\left[ X\left(\omega - 5\Delta\nu \right) + X\left(\omega + 5\Delta\nu \right) \right] + \cdots
\end{aligned}
$$
因而有限样本估计带来的问题就是使得 $\omega$ 附近一些边带内的频谱发生交叠，从而使得 $\hat{X}(\omega)$ 对 $X(\omega)$ 的逼近存在比较明显的误差。尽管随着 $N$ 增大，$\Delta \nu$ 不断减小，这种误差也将随之减小，因为此时旁瓣和主瓣的距离将很近，$\hat{X}(\omega) \approx X(\omega)[1 + (-1/3 + 1/5 + \cdots)/2\pi]$ ，这个求和在量级上与交错调和级数一致，因而是收敛的

# 随机信号的谱估计

## 直接方法

## 间接方法
