---
title: 利用有限样本进行频谱估计
date: 2027-01-09 22:15:02
categories: 时间序列处理
mathjax: true
description: 对于获得的有限样本，通过加窗改善谱估计的有效性
---

# 有限样本的频谱估计

## 确定性序列

假设对一个连续信号 $x(t)$ 执行零阶采样得到 $x_n = x(nT_s)$ ，$T_s$ 是采样时间间隔。现在 $x$ 的**频谱密度**的估计值是一个 Riemann 和
$$
X(\omega) = T_s \sum_{n=-\infty}^{+\infty} x_n e^{-jn\omega T_s} \longrightarrow \int_{-\infty}^{+\infty} x(t) e^{-j\omega t} \mathrm{d}t
$$
如果在 $T_s \rightarrow 0$ 时上述 Riemann 和收敛，那么即成为 Riemann 积分。因为 $e^{-jn\omega T_s} = e^{-jn(\omega T_s + 2\pi)}$ ，所以 $X(\omega)$ 是个以 $\omega_s = 2\pi/T_s$ 为周期的周期函数。当 $T_s$ 趋向于零时，$X(\omega)$ 当然能够逼近原信号的频谱密度，尽管这无法实现。不过即使抛开 $T_s$ 有限的事实，现实计算中还存在两个制约：

1. 采样序标 $n$ 是有限的，不可能从 $-\infty$ 到 $+\infty$ 
2. 频率 $\omega$ 的取值数量也是有限的，不可能完全连续

假定能实际获得到的 $n$ 是从 $0$ 到 $N-1$ ，那么实际可用的频谱估计将 $[0,\omega_s)$ 也划为 $N$ 个等长的区间，记 $\omega_{N,k} = (k/N)\omega_s$ ，那么估计值是 
$$
\hat{X}(\omega_{N,k}) = \frac{2\pi}{\omega_s} \sum_{n=0}^{N-1} x_n e^{-j2\pi (kn/N)}
$$
完整的 $X(\omega)$ 的 Fourier 反演是 $x_n = (1/2\pi)\int_0^{\omega_s} X(\omega) e^{j2\pi(\omega/\omega_s)n} \mathrm{d}\omega$ ，那么以上估计值的 Fourier 反演可以写成这个积分对应的 Riemann 和形式，这只需要做近似 $\mathrm{d}\omega \leftarrow \omega_s/N$ ，就有
$$
\hat{x}_n = \frac{1}{2\pi} \sum_{k=0}^{N-1} \frac{\omega_s}{N}\hat{X}(\omega_{N,k}) e^{j2\pi(kn/N)} = \frac{1}{N} \sum_{n'=0}^{N-1} x_{n'} \sum_{k=0}^{N-1} e^{j2\pi(k/N)(n-n')} = \frac{1}{N} \sum_{n'=0}^{N-1} x_{n'} \frac{\sin\left[(n-n')\pi\right]}{\sin\left[(n-n')\pi/N\right]} e^{j\pi(n-n')(1-1/N)}
$$

只有 $n-n'$ 是 $N$ 的整数倍时，$x_{n'}$ 后面的因子才为 1 ，其余情况都为 0 ，所以
$$
\hat{x}_n = 
$$


## 随机序列
