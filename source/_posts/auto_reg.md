---
title: 对自回归形式白化滤波的初步筛选
date: 2026-12-24 20:37:52
categories: 时间序列处理
mathjax: true
description: 利用自回归滤波器的特性初步筛选滤波器的阶数
---

# 模型的统计特性

## 平稳性

在[随机游走与白化](/2026/10/16/random_walk)中，Wold 表示允许任何形态的随机过程都可以通过白噪声经过一个滤波器之后生成。记一个平稳白噪声序列是 $\epsilon_n$ ，一个固定偏置是 $a_0$ ，滤波器的核函数是 $h_n$ ，那么生成的随机过程表示为
$$
r_n = (\epsilon_n + a_0) \ast h_n = a_0 \sum_{k=-\infty}^{+\infty} h_k + \sum_{k=-\infty}^{+\infty} h_k \epsilon_{n-k}
$$
序列 $r_n$ 的期望是
$$
\mu = \mathrm{E}(r_n) = a_0 \sum_{k=-\infty}^{+\infty} h_k
$$
那么只要核函数序列 $h_n$ 是可和的，也就是对其求和是收敛的，那么 $r_n$ 的期望就是存在且平稳的。并且这个求和正是核函数的 Z 变换 $H(z)$ 在 $z=1$ 时的取值，即 $\mu = a_0H(1)$ 

在期望平稳的前提下，序列 $r_n$ 的自协方差则是
$$
\Gamma(l) = \mathrm{E}[(r_n-\mu) (r_{n-l}-\mu)] = \sigma_e^2\sum_{k=-\infty}^{+\infty} h_k h_{k-l}
$$
这里 $\sigma_e^2$ 是白噪声序列的方差，那么只要式中这个 $h_n$ 的卷积收敛，$r_n$ 的自协方差也就是存在且平稳的

设定这个滤波器是一个 $p$ 阶自回归（AR）滤波器，此时 $r_n$ 被称为 AR(p) 过程； $p$ 阶 AR 滤波器的输入输出关系和 Z 域传递函数表示为
$$
r_n = a_0 + \sum_{k=1}^p a_k r_{n-k} + \epsilon_n \quad,\quad H(z) = \frac{1}{1-\sum_{k=1}^p a_kz^{-k}} = \frac{z^p}{z^p-\sum_{k=1}^p a_kz^{p-k}}
$$
对于这样的因果有理滤波器，只要所有极点——即分母多项式 $D(z) = z_p - \sum_{k=1}^p a_kz^{p-k}$ 的所有根——都在复平面的单位圆内，那么核函数序列 $h_n$ 就是绝对可和的，因而也是平方可和的。所以就有
$$
\left|\sum_{k=-\infty}^{+\infty} h_k\right| \leq \sum_{k=-\infty}^{+\infty} |h_k| < \infty \quad,\quad \left|\sum_{k=-\infty}^{+\infty} h_k h_{k-l}\right| \leq \sqrt{\left( \sum_{k=-\infty}^{+\infty} |h_k|^2\right)\left( \sum_{k=-\infty}^{+\infty} |h_{k-l}|^2 \right)} = \sum_{k=-\infty}^{+\infty} |h_k|^2 <\infty
$$
因此期望和自协方差都是存在且平稳的，$r_n$ 是一个广义平稳过程。并且不难算出期望是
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
这里 $P_k^{(i_k-1)}$ 是一个 $i_k - 1$ 阶多项式，$u$ 是单位阶跃函数。总之，随着 $l$ 增加，$\Gamma(l)$ 按照指数速度递减。自协方差与方差的比值就是自相关函数，记为 $\rho(l) = \Gamma(l)/\Gamma(0)$ ，它的零位值等于 1 ，此后的变化规律与自协方差自然相同

___

作为一个特例，考虑 AR(1) 过程，即 $r_n = a_0 + a_1r_{n-1} + \epsilon_n$ ，分别有

- 期望：$\mu = a_0/(1-a_1)$ 
- 自协方差：$\Gamma(l) = \sigma_e^2 a_1^{|l|}/(1-a_1^2)$ ；因而自相关函数 $\rho(l) = a_1^{|l|}$ 

___

## 偏自相关函数



# 模型的初筛

## 定阶

## 参数估计
