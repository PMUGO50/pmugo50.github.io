---
title: 对自回归形式白化滤波的初步筛选
date: 2026-12-24 20:37:52
categories: 时间序列处理
mathjax: true
description: 利用自回归滤波器的特性初步筛选滤波器的阶数
---

# 统计特性

## 广义平稳性

在[随机游走与白化](/2026/10/16/random_walk)中，Wold 表示允许任何形态的随机过程都可以通过白噪声经过一个滤波器之后生成。记一个平稳白噪声序列是 $\epsilon_n$ ，一个固定偏置是 $a_0$ ，滤波器的核函数是 $h_n$ ，那么生成的随机过程表示为
$$
r_n = (\epsilon_n + a_0) \ast h_n = a_0 \sum_{k=-\infty}^{+\infty} h_k + \sum_{k=-\infty}^{+\infty} h_k \epsilon_{n-k}
$$
序列 $r_n$ 的期望是
$$
\mu = \mathrm{E}(r_n) = a_0 \sum_{k=-\infty}^{+\infty} h_k
$$
那么只要 $\sum_{k=-\infty}^{+\infty} h_k$ 是收敛的，$r_n$ 的期望就是存在且平稳的。在期望平稳的前提下，序列 $r_n$ 的自协方差则是

$$
\Gamma(l) = \mathrm{E}[(r_n-\mu) (r_{n-l}-\mu)] = \sigma_e^2\sum_{k=-\infty}^{+\infty} h_k h_{k-l}
$$
这里 $\sigma_e^2$ 是白噪声序列的方差，那么只要 $\sum_{k=-\infty}^{+\infty} h_k h_{k-l}$ 收敛，$r_n$ 的自协方差也就是存在且平稳的

设定这个滤波器是一个 $p$ 阶自回归（AR）滤波器，此时 $r_n$ 被称为 **AR(p) 过程**； $p$ 阶 AR 滤波器的输入输出关系和 Z 域传递函数表示为
$$
r_n = a_0 + \sum_{k=1}^p a_k r_{n-k} + \epsilon_n \quad,\quad H(z) = \frac{1}{1-\sum_{k=1}^p a_kz^{-k}} = \frac{z^p}{z^p-\sum_{k=1}^p a_kz^{p-k}}
$$
对于这样的因果有理滤波器，只要所有极点——即分母多项式 $D(z) = z_p - \sum_{k=1}^p a_kz^{p-k}$ 的所有根——都在复平面的单位圆内，核函数序列 $h_n$ 就是绝对可和的，因而也是平方可和的。所以就有
$$
\left|\sum_{k=-\infty}^{+\infty} h_k\right| \leq \sum_{k=-\infty}^{+\infty} |h_k| < \infty \quad,\quad \left|\sum_{k=-\infty}^{+\infty} h_k h_{k-l}\right| \leq \sqrt{\left( \sum_{k=-\infty}^{+\infty} |h_k|^2\right)\left( \sum_{k=-\infty}^{+\infty} |h_{k-l}|^2 \right)} = \sum_{k=-\infty}^{+\infty} |h_k|^2 <\infty
$$
也就是说此时期望和自协方差都是平稳的，因此有

{% note primary %}

**AR 过程的广义平稳性**：对于一个 AR 过程 $r_n$ ，如果对应滤波器的极点全部在复平面的单位圆内，那么这个过程是广义平稳的

{% endnote %}

在满足广义平稳性的条件下，不难算出 AR(p) 过程的期望是
$$
\mu = \frac{a_0}{1-\sum_{k=1}^p a_k}
$$
至于自协方差，由 Z 变换的卷积-乘积对应关系，可以得出 $\mathcal{Z}[\Gamma(l)] = \sigma_e^2 H(z)H(z^{-1})$ ；如果记第 $k$ 个极点为 $z_k$ ，它的重数是 $i_k$ ，也就是说 $\sum_k i_k = p$ ，那么传递函数可以写为 $H(z) = 1/\prod_k (1-z_kz^{-1})^{i_k}$ ，进行有理式的分解之后将会有
$$
\mathcal{Z}[\Gamma(l)] = \sigma_e^2 \sum_{k,k'} \frac{c_kc_{k'}}{(1-z_kz^{-1})^{i_k}(1-z_{k'}z)^{i_{k'}}}
$$
对于每个序对 $(k,k')$ 所代表的项，都是一个右边信号的 Z 变换 $\mathcal{Z}[h^{(k)}] = c_k/(1-z_kz^{-1})^{i_k}$ 和一个左边信号的 Z 变换 $\mathcal{Z}[h^{(k')}] = c_{k'}/(1-z_{k'}z)^{i_{k'}}$ 的乘积，因而再次利用卷积-乘积对应关系，可以得出 $\Gamma(l)$ 一定具有如下形式
$$
\Gamma(l) = \sigma_e^2 \sum_{k, k'} c_kc_{k'} \left[ P_k^{(i_k-1)}(l) z_k^l u(l) \ast P_{k'}^{(i_{k'}-1)}(-l) z_{k'}^{-l} u(-l) \right]
$$
这里 $P_k^{(i_k-1)}$ 是一个 $l$ 的 $i_k - 1$ 次多项式，$u$ 是单位阶跃函数。总之，随着 $l$ 增加，$\Gamma(l)$ 按照指数速度递减

___

作为一个特例，考虑 AR(1) 过程，即 $r_n = a_0 + a_1r_{n-1} + \epsilon_n$ ，分别有

- 平稳条件：$|a_1| < 1$ 

- 期望：$\mu = a_0/(1-a_1)$ 
- 自协方差：$\Gamma(l) = \sigma_e^2 a_1^{|l|}/(1-a_1^2)$ 

___

## 偏自相关函数

一般来说，两个序列 $r_n, v_n$ 之间的相关系数定义是
$$
\rho = \frac{\mathrm{Cov}(r_n, v_n) }{\sqrt{\mathrm{Var}(r_n) \mathrm{Var}(v_n)}} = \frac{\mathrm{E}\{ [r_n - \mathrm{E}(r_n)][v_n - \mathrm{E}(v_n)] \} }{\sqrt{\mathrm{Var}(r_n) \mathrm{Var}(v_n)}}
$$
特别地，当 $v_n = r_{n-l}$ 时，上式成为 $r_n$ 的自相关函数 $\rho(l)$ ；在此基础上，如果还将 $\mathrm{E}(r_n)$ 和 $\mathrm{E}(r_{n-l})$ 用条件期望 $\mathrm{E}(r_n|r_{n-1},\cdots,r_{n-l+1})$ 和 $\mathrm{E}(r_{n-l}|r_{n-1},\cdots,r_{n-l+1})$ 代替，那就被称为 $r_n$ 的偏自相关函数（PACF），这里记为
$$
\tilde{\rho}(l) = \frac{\mathrm{E}\{ [r_n - \mathrm{E}(r_n|r_{n-1},\cdots,r_{n-l+1})][r_{n-l} - \mathrm{E}(r_{n-l}|r_{n-1},\cdots,r_{n-l+1})] \} }{\sqrt{\mathrm{Var}(r_n|r_{n-1},\cdots,r_{n-l+1})\mathrm{Var}(r_{n-l}|r_{n-1},\cdots,r_{n-l+1})}}
$$
相比于自相关函数 $\rho(l)$ ，PACF 是在已知 $r_{n-1},\cdots,r_{n-l+1}$ 的情况下得到的结果，因此压缩了概率空间，排除了 $r_{n-l}$ 通过 $r_{n-1},\cdots,r_{n-l+1}$ 这些中间变量向 $r_n$ 传递的影响

按照 AR(p) 滤波器的定义，不难求得
$$
\mathrm{E}(r_n|r_{n-1},\cdots,r_{n-l+1}) = \begin{cases}
a_0 + \sum_{k=1}^{l-1} a_k r_{n-k} + \sum_{k=l}^{p} a_k \mathrm{E}(r_{n-k}) &,\quad l \leq p \\[6pt]
a_0 + \sum_{k=1}^p a_k r_{n-k} &,\quad l > p
\end{cases}
$$


# 模型的初筛

## 定阶

## 参数估计
