# Partitioned Frequency-Domain FxLMS

[中文](分块频域-FxLMS) · [Home](Home)

Previous: [Frequency-Domain FxLMS](Frequency-Domain-FxLMS) · Next: [Kalman-Filter ANC](Kalman-Filter-ANC)

## Contents

- [1. Signal model](#model)
- [2. Worked example](#example)
- [3. Simulation](#simulation)
  - [3.1 Code and the formulas it implements](#simulation-api)
  - [3.2 Simulation setup](#simulation-design)
  - [3.3 Simulation results](#simulation-results)
- [4. Notes](#notes)
  - [4.1 What changes when the filter is partitioned](#note-1)
  - [4.2 Why a leakage factor is worth having](#note-2)
  - [4.3 The peak bias of LMS-type ANC](#note-3)

In [frequency-domain FxLMS](Frequency-Domain-FxLMS), one DFT has to cover the whole secondary path and the whole control filter. When the path or the filter gets longer, the frame gets longer, and the latency grows with it. A simulation does not show much of that difference. On a real physical system, the extra latency costs a great deal of performance. Using frequency-domain FxLMS for ANC therefore means finding a way to cut the latency, which means cutting the block length. The model on this page is the same as before: the error sensor and the reference sensor each collect one block, the algorithm produces one block of loudspeaker output, and that block reaches the error sensor through the secondary path. The reference for this page is N. K. Rout, D. P. Das, and G. Panda, *Computationally efficient algorithm for high sampling-frequency operation of active noise control*, *Mechanical Systems and Signal Processing*, 2015, 56–57: 302–319.

The derivations below follow my own simplified reading. They may not be fully rigorous.

<a id="model"></a>
## 1. Signal model

Cutting the latency of a frequency-domain algorithm means shortening the block. That would also shorten the filter, and the filter length cannot be given up. In the time domain the length has to cover the delay, the reverberation, and the frequency response, so it is a hard requirement. Suppose the response does not start until a delay of 128 samples. A filter of length 64 cannot produce a useful solution, and in most cases the reverberation still has to be covered as well. The block length of the frequency-domain algorithm has to come down without shortening the effective filter. That is the method used by N. K. Rout and coauthors: partitioned frequency-domain FxLMS.

The core of the partitioned frequency-domain algorithm is splitting the convolution. Everything else matches the frequency-domain algorithm. Each sample of a convolution is an inner product, and an inner product can be split into pieces and added back up. The convolution therefore becomes a sum of parallel partitioned convolutions.

Write the control-filter length as $M_w$. The output at time $n$ is the inner product of the coefficient vector and the reversed signal

$$
\begin{aligned}
y(n)&=\sum_{m=0}^{M_w-1}w[m]\,x(n-m)=\mathbf{w}^{\mathsf T}\mathbf{x}(n)\\
\mathbf{x}(n)&=\begin{bmatrix}x(n)&x(n-1)&\cdots&x(n-M_w+1)\end{bmatrix}^{\mathsf T}
\end{aligned}
$$

Turn the whole inner product into a sum of shorter ones. Take $M_w=B_w M$, and cut both $\mathbf{w}$ and $\mathbf{x}(n)$ into pieces of length $M$. Partition $c$ is

$$
\begin{aligned}
\mathbf{w}_c&=\begin{bmatrix}w[cM]&\cdots&w[(c+1)M-1]\end{bmatrix}^{\mathsf T}\\
\mathbf{x}_c(n)&=\begin{bmatrix}x(n-cM)&\cdots&x(n-(c+1)M+1)\end{bmatrix}^{\mathsf T}
\end{aligned}
$$

$$
y(n)=\mathbf{w}^{\mathsf T}\mathbf{x}(n)=\sum_{c=0}^{B_w-1}\mathbf{w}_c^{\mathsf T}\mathbf{x}_c(n)
$$

The inner product of partition $c$ uses only $\mathbf{w}_c$. The input of that filter partition is delayed by $cM$ samples relative to partition 0. The partitions do not depend on each other, so they can be computed in parallel and then added. The whole filter becomes a parallel partitioned filter

$$
\begin{aligned}
y_c(n)&=\mathbf{w}_c^{\mathsf T}\mathbf{x}_0(n)\\
y(n)&=\sum_{c=0}^{B_w-1}y_c(n-cM)
\end{aligned}
$$

![A full inner product, split, is the same as parallel partitioned filtering](images/pffxlms_td_eq.png)

Titles and labels in the figure are Chinese. The three panels are: the full inner product; the same products cut into two partitions and added; and every sample cut the same way, with partition 1 reading a reference $M$ samples earlier and its output shifted right by $M$ before the sum.

After the split, each filter partition needs $M$ input samples before it can be moved to an overlap-save calculation in the frequency domain. From the partitioned inner product it is clear that the input block of a delayed partition is just a past input block, so $M$ new samples are enough to update every filter partition. That is the time-domain model of partitioned frequency-domain FxLMS

![Single-channel feedforward partitioned FxLMS in the time domain](images/pffxlms_td_flow.png)

Titles and labels in the figure are Chinese. The upper path is the control filter: the current block and the blocks delayed by $z^{-M}$ go through partitions $w_0, w_1, \ldots$ and sum to the loudspeaker signal $y$, which passes through the secondary path. The lower path filters the same delayed references with the secondary-path partitions and sums them to the filtered reference $x'$, which updates the coefficients from the error $e$.

From here the rest follows the [frequency-domain FxLMS](Frequency-Domain-FxLMS) derivation: move each convolution and each correlation to an overlap-save calculation. Compared with the unpartitioned frequency-domain algorithm, this one adds a dimension, the number of filter partitions. The derivation is not repeated here.

With multiple channels there are $P$ references, $L$ loudspeakers, and $Q$ errors. The first two subscripts of $H_{lp,c}(k)$ are the loudspeaker and the reference, and the third is the partition.

Frame 0 of reference $p$ has $\mathbf{x}_{p,\mathrm{old}}$ in the first half and $\mathbf{x}_{p,\mathrm{blk}}$ in the second half. The secondary path $s_{ql}$ is cut into the same partitions. Partition $b$ has its $M$ taps in the first half and zeros in the second half. Each triple $(q,l,p)$ keeps a filtered-reference delay line of length $B_w$

$$
\begin{aligned}
X_{s,qlp}(k)&=\sum_{b=0}^{B_s-1}S_{ql,b}(k)\,X_{p,b}(k)\\
x'_{qlp,\mathrm{circ}}&=\mathrm{IDFT}(X_{s,qlp})\\
x'_{qlp,\mathrm{blk}}[i]&=x'_{qlp,\mathrm{circ}}[M+i]\\
x'_{qlp,\mathrm{frame},0}[t]
&=
\begin{cases}
x'_{qlp,\mathrm{old}}[t] & 0\le t<M\\
x'_{qlp,\mathrm{blk}}[t-M] & M\le t<N
\end{cases}
\end{aligned}
$$

Error $q$ is still zero in the first half, with $\mathbf{e}_{q,\mathrm{blk}}$ in the second half. Each partition of the control filter sums the correlations from every error channel, keeps the first half, sets the second half to 0, and transforms back

$$
\begin{aligned}
G_{lp,c}(k)
&=\sum_{q=0}^{Q-1}E_q(k)\,X_{qlp,c}^{\prime *}(k)\\
H_{lp,c}(k)&\leftarrow H_{lp,c}(k)+\mu\,G_{\mathrm{c},lp,c}(k)
\end{aligned}
$$

$G_{\mathrm{c},lp,c}(k)$ is the DFT of this partition's gradient after it has been returned to the time domain and the second half has been set to 0.

The output of loudspeaker $l$ sums every reference and every partition, and the inverse transform keeps the second half

$$
\begin{aligned}
Y_l(k)&=\sum_{p=0}^{P-1}\sum_{c=0}^{B_w-1}H_{lp,c}(k)\,X_{p,c}(k)\\
y_{l,\mathrm{circ}}&=\mathrm{IDFT}(Y_l)\\
y_{l,\mathrm{blk}}[i]&=y_{l,\mathrm{circ}}[M+i],\qquad i=0,\ldots,M-1
\end{aligned}
$$

<a id="example"></a>
## 2. Worked example

Take one reference, one loudspeaker, and one error. The block length is $M=2$, and the DFT length of each partition is $N=4$. The secondary path and the control filter are both 4 points, each split into two partitions, and $\mu=1/2$

$$
\begin{aligned}
\mathbf{s}_0&=[1,\;0]^{\mathsf T}\\
\mathbf{s}_1&=[1,\;0]^{\mathsf T}
\end{aligned}
$$

The coefficients start at 0. Before this block arrives, the reference delay line already holds one block $[1,\;0]$, and anything earlier is 0. The previous reference block has passed through secondary-path partition 0, leaving $[1,\;0]$ on the filtered-reference delay line. This reference block is $[0,\;1]$, and the target is $[1,\;1]$. The coefficients are still 0 and the loudspeaker signal already played is 0, so this error block is $[1,\;1]$.

Add the two secondary-path partitions in the time domain first. The previous block sits at $n=0,1$ and this block sits at $n=2,3$, so $x(0)=1$, $x(1)=0$, $x(2)=0$, $x(3)=1$

$$
\begin{aligned}
x'(2)&=1\cdot x(2)+1\cdot x(0)=1\\
x'(3)&=1\cdot x(3)+1\cdot x(1)=1
\end{aligned}
$$

The nonzero tap of partition 0 multiplies the current sample. The nonzero tap of partition 1 multiplies the reference from $M=2$ samples earlier. The two partitions add to $\mathbf{x}'_{\mathrm{blk}}=[1,\;1]$.

Compute it again with frequency-domain overlap-save. For partition 0, the first block of the reference frame is the previous reference $[1,\;0]$ and the second block is this reference $[0,\;1]$. For partition 1, the first block is the still earlier $[0,\;0]$ and the second block is the previous reference $[1,\;0]$. Both secondary-path partitions sit in the first block, and the second block is zero

$$
\begin{aligned}
x_{\mathrm{frame},0}&=[1,\;0,\;0,\;1]\\
x_{\mathrm{frame},1}&=[0,\;0,\;1,\;0]\\
s_{\mathrm{frame},0}&=[1,\;0,\;0,\;0]\\
s_{\mathrm{frame},1}&=[1,\;0,\;0,\;0]
\end{aligned}
$$

Among the four DFTs, the two secondary-path partitions have the same spectrum

$$
\begin{aligned}
X_0&=[2,\;1+j,\;0,\;1-j]\\
X_1&=[1,\;-1,\;1,\;-1]\\
S_0=S_1&=[1,\;1,\;1,\;1]
\end{aligned}
$$

Add the two partitions in the frequency domain and transform back

$$
\begin{aligned}
X_s&=S_0X_0+S_1X_1=[3,\;j,\;1,\;-j]\\
x'_{\mathrm{circ}}&=[1,\;0,\;1,\;1]
\end{aligned}
$$

Discard the first block $[1,\;0]$. Keep the second block

$$
\mathbf{x}'_{\mathrm{blk}}=[1,\;1]
$$

This is the same pair as the time-domain result. The inverse transform of partition 0 alone has second block $[0,\;1]$. Partition 1 alone has second block $[1,\;0]$. Only the sum of those two second blocks is $[1,\;1]$.

Frame 0 of the filtered reference puts the previous filtered reference $[1,\;0]$ in the first block and the block just kept, $[1,\;1]$, in the second. Frame 1 is zero in the first block and still $[1,\;0]$ in the second. The error frame is zero in the first block and $[1,\;1]$ in the second

$$
\begin{aligned}
x'_{\mathrm{frame},0}&=[1,\;0,\;1,\;1]\\
x'_{\mathrm{frame},1}&=[0,\;0,\;1,\;0]\\
e_{\mathrm{frame}}&=[0,\;0,\;1,\;1]
\end{aligned}
$$

Partition 0 does the correlation. The spectrum, the conjugate product, and the inverse transform are

$$
\begin{aligned}
X'_0&=[3,\;j,\;1,\;-j]\\
E&=[2,\;-1+j,\;0,\;-1-j]\\
G_0&=[6,\;1+j,\;0,\;1-j]\\
g_{\mathrm{circ},0}&=[2,\;1,\;1,\;2]
\end{aligned}
$$

Keep the first block $[2,\;1]$ and set the second block to 0. It matches a direct correlation: the inner product of this error block $[1,\;1]$ and this filtered-reference block $[1,\;1]$ is $1+1=2$, and the product shifted by one sample is $1\cdot 0+1\cdot 1=1$.

Partition 1 correlates against the previous filtered reference

$$
\begin{aligned}
X'_1&=[1,\;-1,\;1,\;-1]\\
G_1&=[2,\;1-j,\;0,\;1+j]\\
g_{\mathrm{circ},1}&=[1,\;1,\;0,\;0]
\end{aligned}
$$

Keep the first block $[1,\;1]$. It is the correlation of this error block with $[1,\;0]$: $1\cdot 1+1\cdot 0=1$, and the shifted product is also $1$. Add each result to its partition with $\mu=1/2$

$$
\begin{aligned}
\mathbf{w}_0
&=\begin{bmatrix}0 \cr 0\end{bmatrix}+\frac{1}{2}\begin{bmatrix}2 \cr 1\end{bmatrix}
=\begin{bmatrix}1 \cr 1/2\end{bmatrix}\\
\mathbf{w}_1
&=\begin{bmatrix}0 \cr 0\end{bmatrix}+\frac{1}{2}\begin{bmatrix}1 \cr 1\end{bmatrix}
=\begin{bmatrix}1/2 \cr 1/2\end{bmatrix}
\end{aligned}
$$

The updated partitions are then multiplied by the reference delay line to produce this loudspeaker block. The two coefficient frames are $[1,\;1/2,\;0,\;0]$ and $[1/2,\;1/2,\;0,\;0]$

$$
\begin{aligned}
W_0&=\left[\frac{3}{2},\;1-\frac{1}{2}j,\;\frac{1}{2},\;1+\frac{1}{2}j\right]\\
W_1&=\left[1,\;\frac{1}{2}-\frac{1}{2}j,\;0,\;\frac{1}{2}+\frac{1}{2}j\right]\\
Y&=W_0X_0+W_1X_1=[4,\;1+j,\;0,\;1-j]\\
y_{\mathrm{circ}}&=\left[\frac{3}{2},\;\frac{1}{2},\;\frac{1}{2},\;\frac{3}{2}\right]
\end{aligned}
$$

Discard the first block. Keep the second block

$$
\mathbf{y}_{\mathrm{blk}}=\left[\frac{1}{2},\;\frac{3}{2}\right]
$$

In the time domain, concatenate the two partitions into $\mathbf{w}=[1,\;1/2,\;1/2,\;1/2]^{\mathsf T}$ and take the inner product with $x(0)$ through $x(3)$. At $n=2,3$ the results are again $\frac{1}{2}$ and $\frac{3}{2}$.

<a id="simulation"></a>
## 3. Simulation

Repository: https://github.com/liang-nian/anc.git

<a id="simulation-api"></a>
### 3.1 Code and the formulas it implements

`PffxlmsCreate` builds the state from the number of references $P$, loudspeakers $L$, errors $Q$, the block length $M$, the secondary-path length $M_s$, the control-filter length $M_w$, and the step size $\mu$, and it copies in the secondary-path model. The block length has to be a power of two, because the transform written here only supports power-of-two lengths. $M_w$ has to be an integer multiple of $M$, and the number of partitions is $B_w=M_w/M$. The number of secondary-path partitions is $B_s=\lceil M_s/M\rceil$, and a last partition shorter than $M$ is zero-padded. The DFT length of every partition is $N=2M$. The reference delay line holds $B_x=\max(B_s,B_w)$ frames. Partition 0 is the newest frame, and it is also the first $M$ taps of the filter.

References passed into the library are stored at $pM+i$, errors at $qM+i$, and loudspeakers at $lM+i$. $i=0$ is the oldest sample in the block. The secondary-path model is stored at $(qL+l)M_s+j$, and $j=0$ is the current tap. The taps copied by `PffxlmsCopyWeights` are stored at $(lP+p)M_w+m$, $m=0$ is the current tap, and partition $c$ occupies $m=cM,\ldots,(c+1)M-1$.

`PffxlmsCore` processes one block. The order is prefilter, update, output.

`PffxlmsPrefilter` appends this reference block to a history of length $N$. It first shifts the reference-spectrum delay line toward the older frames, then puts the DFT of the current frame into frame 0. For each triple $(q,l,p)$ it computes $\sum_b S_{ql,b}(k)X_{p,b}(k)$, keeps the last $M$ samples of the inverse transform, and appends them to an $N$-point filtered-reference history. The same spectrum is pushed into a delay line of length $B_w$.

`PffxlmsUpdate` correlates the spectrum of this error block with every partition of the filtered reference. The error channels are summed first. Each partition is inverse-transformed on its own, samples with $m\ge M$ are set to 0, the block is transformed back, multiplied by $\mu$, and added to $H_{lp,c}(k)$.

`PffxlmsOutput` multiplies the updated partition coefficients by the matching frames on the reference delay line, sums them, and after the inverse transform keeps the last $M$ samples as this loudspeaker block.

The simulation script first measures this block's error outside the library, from the loudspeaker history already played, then calls `PffxlmsCore`. The first $M$ samples of the secondary path are 0, so this block's error is determined by samples that have already been played. When the loudspeaker history is 0, the error is the target signal itself. `PffxlmsCopyWeights` inverse-transforms each $H_{lp,c}(k)$ and concatenates the real parts in partition order into $M_w$ taps. `PffxlmsDestroy` frees the state.

<a id="simulation-design"></a>
### 3.2 Simulation setup

The sample rate is $f_s=2000\,\mathrm{Hz}$, $N_{\mathrm{sim}}=32000$, and the random seed is 7. There are $P=2$ references, $L=2$ loudspeakers, and $Q=2$ errors. The block length is $M=8$, and the DFT length of each partition is 16. The secondary-path length is $M_s=16$, split into 2 partitions. The control-filter length is $M_w=16$, also 2 partitions. The step size is $\mu=0.0015$.

The two references use the same orders as the [FxLMS](Filtered-x-LMS) simulation, with the same amplitudes and phases, plus white noise of standard deviation 0.35 on each. The two clean target signals are independent, with standard deviation 0.25.

The first 8 samples of each secondary path are 0, and the last 8 samples are the response of that section. The model used to filter the reference is exactly this true path

$$
\begin{aligned}
\mathbf{s}_{00}&=[0,\,0,\,0,\,0,\,0,\,0,\,0,\,0,\,0.90,\,0.20,\,0.08,\,-0.04,\,0.02,\,-0.01,\,0,\,0]^{\mathsf T}\\
\mathbf{s}_{01}&=[0,\,0,\,0,\,0,\,0,\,0,\,0,\,0,\,0.15,\,0.05,\,0.02,\,-0.01,\,0,\,0,\,0,\,0]^{\mathsf T}\\
\mathbf{s}_{10}&=[0,\,0,\,0,\,0,\,0,\,0,\,0,\,0,\,0.12,\,-0.04,\,0.02,\,-0.01,\,0,\,0,\,0,\,0]^{\mathsf T}\\
\mathbf{s}_{11}&=[0,\,0,\,0,\,0,\,0,\,0,\,0,\,0,\,0.85,\,0.15,\,0.06,\,-0.03,\,0.01,\,0,\,0,\,0]^{\mathsf T}
\end{aligned}
$$

The primary path is the convolution of this set of 16-point coefficients with the secondary path, and that set is the learning target

$$
\begin{aligned}
\mathbf{h}_{qp}&=\sum_{l=0}^{1}\mathbf{s}_{ql}*\mathbf{b}_{lp}\\
\mathbf{b}_{00}&=[0.90,\,-0.55,\,0.35,\,-0.20,\,0.12,\,-0.06,\,0.03,\,-0.01,\,0.02,\,-0.01,\,0.005,\,0,\,0,\,0,\,0,\,0]^{\mathsf T}\\
\mathbf{b}_{01}&=[0.40,\,0.22,\,-0.12,\,0.06,\,-0.03,\,0.01,\,0,\,0,\,0.02,\,-0.01,\,0,\,0,\,0,\,0,\,0,\,0]^{\mathsf T}\\
\mathbf{b}_{10}&=[0.25,\,-0.18,\,0.10,\,-0.05,\,0.02,\,0,\,0,\,0,\,0.01,\,-0.005,\,0,\,0,\,0,\,0,\,0,\,0]^{\mathsf T}\\
\mathbf{b}_{11}&=[0.80,\,-0.30,\,0.16,\,-0.08,\,0.04,\,-0.02,\,0.01,\,0,\,0.02,\,-0.01,\,0.005,\,0,\,0,\,0,\,0,\,0]^{\mathsf T}
\end{aligned}
$$

After the second half of each partition's DFT is set to 0, the update of that partition is equivalent to a linear correlation of length $M$. The two partitions concatenated are 16 taps, and they can line up with $\mathbf{b}_{lp}$. The coefficients start at 0.

<a id="simulation-results"></a>
### 3.3 Simulation results

![Multichannel partitioned frequency-domain FxLMS](images/07_pffxlms.png)

Titles and axis labels in the figure are Chinese. The panel titles below are the English equivalents.

Waveforms are the last $150\,\mathrm{ms}$. The power curves are the error power over the whole $16\,\mathrm{s}$, after a $0.2\,\mathrm{s}$ moving average. Spectra use the last $4\,\mathrm{s}$. Error NMSE uses the last $2\,\mathrm{s}$. Coefficients are the values after the whole run, compared with $\mathbf{b}_{lp}$.

**Two reference signals.** The black trace is channel 0, roughly from $-2.9$ to $2.5$. The blue trace is channel 1, roughly from $-1.8$ to $2.0$. The order undulation is still there, with each channel's white noise on top.

**Two clean target signals.** Both are white noise of standard deviation 0.25. This segment runs roughly from $-0.7$ to $0.7$.

**Two target signals.** Channel 0 runs roughly from $-2.6$ to $3.1$, and channel 1 from $-1.7$ to $1.8$. Each contains the references after their primary paths, plus the clean target signal.

**The two error powers settle onto the clean target signals.** The red trace falls from about $-3.6\,\mathrm{dB}$, and the yellow trace from about $-6.2\,\mathrm{dB}$, toward the teal dashed line at $-12\,\mathrm{dB}$. The dashed line is the average power of the two clean target signals. At the start the coefficients are still 0 and this block has not been updated, so the error power is above that line.

**After convergence, the channel-0 error lies on the clean target signal.** The purple trace is still the channel-0 target. The red trace is $e_0$, the teal dashed trace is $u_0$, and the two overlap roughly from $-0.8$ to $0.8$. Over the last $2\,\mathrm{s}$, the NMSE of $e_0$ against $u_0$ is $3.71\times 10^{-2}$. The NMSE of channel 1 over the same interval is $2.44\times 10^{-2}$.

**Once the orders on channel 0 are cancelled, the remaining spectrum is the clean target signal.** The purple trace has four peaks at 40, 80, 120, and 160 Hz, about 44, 40, 36, and 32 dB. The broadband floor between the peaks is about 15 dB. The red trace and the teal dashed trace lie on a flat line near 11 dB, and the four peaks are gone.

**The four control filters converge to b.** Dots are $\mathbf{b}_{lp}$, crosses are the control coefficients after $16\,\mathrm{s}$, and each filter uses one color. The four groups from left to right are $(l,p)=(0,0)$, $(0,1)$, $(1,0)$, $(1,1)$. Each group has 16 taps: the first 8 are partition 0, the last 8 are partition 1. The crosses land on the dots. The coefficient NMSE against $\mathbf{b}_{lp}$ is $3.09\times 10^{-3}$.

**Converged coefficients minus b.** The same colors show the converged coefficients minus $\mathbf{b}_{lp}$. The largest difference is about $0.030$, on loudspeaker 0, reference 1, tap $m=1$.

<a id="notes"></a>
## 4. Notes

<a id="note-1"></a>
### 4.1 What changes when the filter is partitioned

The core is the same algorithm as [frequency-domain FxLMS](Frequency-Domain-FxLMS), so the basic properties stay the same. The difference is the partitioning. Treating the partitions in the frequency domain is a very coarse approximation of an STFT, so each partition also carries the time-domain character of that slice of the filter, and that can be used in a real system.

In the time domain, the impulse response of a reasonable system decays, so the filter being learned is a decaying signal. The head of the filter should use a larger step size and smaller leakage, because those coefficients have to converge to larger values. The tail should use a smaller step size and larger leakage, because those coefficients converge to smaller values.

In the frequency domain there is a disadvantage. Fewer DFT points means a much coarser frequency resolution, so the control is less fine. For most cases it is still enough. ANC also has trouble controlling high-frequency noise, so the high-frequency step size can be reduced on purpose.

<a id="note-2"></a>
### 4.2 Why a leakage factor is worth having

The chapters so far implement the algorithm itself and do not include a leakage factor. I still recommend adding one. LMS is still gradient descent. A sudden abnormal excitation drives a fast instantaneous step, and the adaptive coefficients become abnormal, usually large. When the excitation disappears, the gradient update slows down, and the coefficients fall back very slowly. The artifact stays for a while, often as a buzz that lasts. The derivation is in every textbook, so it is not repeated here. It is an $\ell_2$ penalty on the filter inside the cost, also called regularization. Write the leakage of partition $c$ as $\gamma_c$. With leakage, the update is

$$
H_{lp,c}(k)\leftarrow(1-\gamma_c)\,H_{lp,c}(k)+\mu\,G_{\mathrm{c},lp,c}(k)
$$

When the excitation gets smaller, the update term $G_{\mathrm{c},lp,c}(k)$ shrinks, leakage takes over, and the coefficients fall back quickly. That improves how the algorithm behaves.

<a id="note-3"></a>
### 4.3 The peak bias of LMS-type ANC

In the frequency domain or the time domain, any LMS algorithm has one basic property: it converges strongly toward the spectral peaks, and cancellation away from those peaks gets worse. Broadband cancellation in a real sense therefore has to remove the unrelated peak bands on purpose. That is why the LMS algorithm in WebRTC AEC detects spectral peaks and excludes them.

In ANC the same fact has a more practical consequence. Cancellation is usually judged on a hearing scale, in dBA, and dBA strongly suppresses low frequencies. A dBA plot alone can hide that the low frequencies are already degrading the broadband cancellation. The ANC algorithm itself runs in unweighted dB, and it sees the peak energy of each band in dB. In an ordinary physical system the low-frequency energy is very large, while the ear barely hears low-frequency noise. The cancellation number can then be high, while the dBA plot shows that reduction piled into a low-frequency band that carries almost no level on that scale, and the middle and high frequencies are barely reduced. The ear is insensitive to those low frequencies, so the number is high, the sound is poor, and the cancellation is almost impossible to hear. The target band and the amount of low-frequency energy have to be looked at together, and that low-frequency band has to be filtered out before it enters the algorithm.

---

Previous: [Frequency-Domain FxLMS](Frequency-Domain-FxLMS) · Next: [Kalman-Filter ANC](Kalman-Filter-ANC) · [中文](分块频域-FxLMS) · [Home](Home)
