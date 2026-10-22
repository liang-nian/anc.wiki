# ANC

这个工程用来学习实际工程里已经比较成熟的主动降噪算法。范围是前馈里常见的一条线：维纳滤波、LMS、FxLMS，以及窄带、频域和分块频域几种 FxLMS，另外还有把最优权值当成状态来估计的卡尔曼滤波。维纳滤波很少直接当量产核心，放在最前面，是给后面可以在线更新的算法一个出发点。

每篇都按同一条路写下来：公式推导、对应代码、手算实例、仿真，再加一些补充。推导按自己的理解做了简化。代码、仿真图和数值在 [anc](https://github.com/liang-nian/anc) 仓库里，和这里的笔记对得上。图中的标题和坐标轴是中文，英文页面在正文里给出对应说法。

This project is for learning active-noise-control algorithms that are already mature in real engineering work. The scope is the usual feedforward line: the Wiener filter, LMS, FxLMS, and the narrowband, frequency-domain, and partitioned frequency-domain forms of FxLMS, plus a Kalman filter that estimates the optimal weights as its state. The Wiener filter is rarely the production core; it comes first because the online algorithms start from it.

Each page follows the same path: a derivation, the code that implements it, a worked numerical example, a simulation, and a few extra notes. The derivations are simplified. The code, figures, and numbers live in the [anc](https://github.com/liang-nian/anc) repository and match these notes. Titles and axis labels on the figures are Chinese; the English pages name each panel in the text.

## 中文

按这个顺序读：

1. [维纳滤波](维纳滤波) — 均方误差意义下的最优 FIR
2. [LMS](LMS) — 用瞬时梯度在线逼近维纳解
3. [FxLMS](FxLMS) — 把次级路径放进更新，用于宽带降噪
4. [窄带 FxLMS](窄带-FxLMS) — 用转速合成的正弦和余弦抵消阶次
5. [频域 FxLMS](频域-FxLMS) — 用 OLS 在频域做卷积和相关，按频点给步长
6. [分块频域 FxLMS](分块频域-FxLMS) — 把长滤波器切成短块，缩短频域算法的时延
7. [卡尔曼滤波](卡尔曼滤波) — 把最优权值当成状态，用协方差递推来估计

## English

Suggested reading order:

1. [Wiener Filter](Wiener-Filter) — the FIR that is optimal in the mean-square sense
2. [LMS](LMS-Algorithm) — approach the Wiener solution online with an instantaneous gradient
3. [Filtered-x LMS](Filtered-x-LMS) — put the secondary path into the update; used for broadband control
4. [Narrowband FxLMS](Narrowband-FxLMS) — cancel orders with sine and cosine references synthesized from rotational speed
5. [Frequency-Domain FxLMS](Frequency-Domain-FxLMS) — OLS convolution and correlation in the frequency domain, with a per-bin step size
6. [Partitioned Frequency-Domain FxLMS](Partitioned-Frequency-Domain-FxLMS) — cut a long filter into short partitions so the frequency-domain block, and its latency, stay short
7. [Kalman-Filter ANC](Kalman-Filter-ANC) — treat the optimal weights as the state and estimate them with a covariance recursion
