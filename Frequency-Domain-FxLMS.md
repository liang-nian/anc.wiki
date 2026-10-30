# Frequency-Domain FxLMS

[中文](频域-FxLMS) · [Home](Home)

Previous: [Narrowband FxLMS](Narrowband-FxLMS) · Next: [Partitioned Frequency-Domain FxLMS](Partitioned-Frequency-Domain-FxLMS)

## Contents

- [1. Signal model](#model)
- [2. Worked example](#example)
- [3. Simulation](#simulation)
  - [3.1 Code and the formulas it implements](#simulation-api)
  - [3.2 Simulation setup](#simulation-design)
  - [3.3 Simulation results](#simulation-results)
- [4. Notes](#notes)
  - [4.1 Overlap-save convolution and correlation](#note-1)
  - [4.2 Lengths of the secondary path and the adaptive filter](#note-2)
  - [4.3 The three core formulas are independent](#note-3)
  - [4.4 The latency penalty](#note-4)

A time-domain algorithm is already good enough in many cases, but it cannot control a chosen band precisely. Narrowband algorithms are set aside here; a narrowband algorithm can control individual frequencies. When the job is broadband cancellation and a particular band still has to be shaped, a frequency-domain FxLMS algorithm is needed. The model on this page is: the error sensor and the reference sensor each collect one block, the algorithm turns that block into one block of loudspeaker output, and the block propagates through the secondary path and cancels at the error sensor.

The derivations below follow my own simplified reading. They may not be fully rigorous.

<a id="model"></a>
## 1. Signal model

The time-domain core (see [Filtered-x LMS](Filtered-x-LMS)) is three pieces: prefiltering the reference, updating the filter, and computing the output. All three are correlations or convolutions, and all three can be moved to the frequency domain with overlap-save (OLS). That is the basis of the frequency-domain algorithm.

Take a single channel, with one special assumption: the control filter and the secondary path both have length $M$, and each call consumes $M$ new reference samples and $M$ error samples.

Write the reference block and the error block just received as $\mathbf{x}_{\mathrm{blk}}$ and $\mathbf{e}_{\mathrm{blk}}$. Write the reference and the filtered reference left by the previous block as $\mathbf{x}_{\mathrm{old}}$ and $\mathbf{x}'_{\mathrm{old}}$. Write a block of zeros as $\mathbf{0}$. Every one of these blocks has length $M$. The frequency-domain frame length is $N=2M$. The first block occupies $0\le t<M$, and the second occupies $M\le t<N$.

The filtered reference is the reference through the secondary path

$$
x'(n)=\mathbf{s}(n)*x(n)
$$

This is a convolution, solved in the frequency domain by OLS. First concatenate the two blocks OLS needs. In the reference frame the first block is $\mathbf{x}_{\mathrm{old}}$ and the second is $\mathbf{x}_{\mathrm{blk}}$. The secondary path is placed at the start of the first block, and the second block is entirely zeros

$$
\begin{aligned}
x_{\mathrm{frame}}[t]
&=
\begin{cases}
x_{\mathrm{old}}[t] & 0\le t<M\\
x_{\mathrm{blk}}[t-M] & M\le t<N
\end{cases}\\
s_{\mathrm{frame}}[t]
&=
\begin{cases}
s[t] & 0\le t<M\\
0 & M\le t<N
\end{cases}
\end{aligned}
$$

Take the DFT of both sides and multiply in the frequency domain

$$
X_s(k)=S(k)\,X_{\mathrm{frame}}(k)
$$

Transform back, discard the first half, which is the time-aliased block, and keep the second half. Call it $\mathbf{x}'_{\mathrm{blk}}$

$$
\begin{aligned}
x'_{\mathrm{circ}}&=\mathrm{IDFT}(X_s)\\
x'_{\mathrm{blk}}[i]&=x'_{\mathrm{circ}}[M+i],\qquad i=0,\ldots,M-1
\end{aligned}
$$

The filtered reference goes into LMS for the update. The update term is a correlation, again computed in the frequency domain by OLS. Concatenate the two required blocks the same way: the first half is the saved $\mathbf{x}'_{\mathrm{old}}$, the second half is the $\mathbf{x}'_{\mathrm{blk}}$ just computed, and the DFT of that frame is $X'(k)$

$$
x'_{\mathrm{frame}}[t]=
\begin{cases}
x'_{\mathrm{old}}[t] & 0\le t<M\\
x'_{\mathrm{blk}}[t-M] & M\le t<N
\end{cases}
$$

The zero block on the error frame is not placed like the zero block on a convolution filter. Correlation and convolution are conjugates of each other, so the error frame puts the zero block in the first half and $\mathbf{e}_{\mathrm{blk}}$ in the second half

$$
e_{\mathrm{frame}}[t]=
\begin{cases}
0 & 0\le t<M\\
e_{\mathrm{blk}}[t-M] & M\le t<N
\end{cases}
$$

Multiply in the frequency domain and transform back. Keep the first half, which is $g[m]$, and set the second half to 0

$$
\begin{aligned}
G(k)&=E(k)\,X^{\prime *}(k)\\
g_{\mathrm{circ}}&=\mathrm{IDFT}(G)\\
g_{\mathrm{frame}}[t]
&=
\begin{cases}
g_{\mathrm{circ}}[t] & 0\le t<M\\
0 & M\le t<N
\end{cases}\\
\end{aligned}
$$

That is the update term in the time domain. From the OLS convolution formula, the second half of the filter is zero, so the time-domain frame of the adaptive filter inside the frequency-domain calculation is

$$
h_{\mathrm{frame}}[t]=
\begin{cases}
w_t & 0\le t<M\\
0 & M\le t<N
\end{cases}\\
$$

The update in the time domain is then the correct one, and adding or subtracting on the zero-padded half is 0, so it creates no time-aliased term. The update is still done in the frequency domain, and the filter itself is kept there. The update is

$$
H(k) =  H(k)+\mu\,G_c(k)
$$

$G_c(k)$ is the DFT of $g_{\mathrm{frame}}$, and $H(k)$ is the DFT of $h_{\mathrm{frame}}$. The step size here can be set per bin. That is the most basic way to shape a chosen band.

The last step is the output. The loudspeaker signal is the convolution of the control filter and the reference

$$
y(n)=\mathbf{w}(n)*x(n)
$$

It matches the reference-filtering calculation: the first half is $\mathbf{x}_{\mathrm{old}}$ and the second half is $\mathbf{x}_{\mathrm{blk}}$, so the intermediate frame from the reference filtering is reused. The coefficients are the $H(k)$ just updated. Multiply in the frequency domain, transform back, and keep the second half. That block is the loudspeaker signal $\mathbf{y}_{\mathrm{blk}}$

$$
\begin{aligned}
Y(k)&=H(k)\,X_{\mathrm{frame}}(k)\\
y_{\mathrm{circ}}&=\mathrm{IDFT}(Y)\\
y_{\mathrm{blk}}[i]&=y_{\mathrm{circ}}[M+i],\qquad i=0,\ldots,M-1
\end{aligned}
$$

With multiple channels there are $P$ references, $L$ loudspeakers, and $Q$ errors. The first subscript of $H_{lp}(k)$ is the loudspeaker, the second is the reference.

Prefilter the references first. The frame of reference $p$ has $\mathbf{x}_{p,\mathrm{old}}$ in the first half and $\mathbf{x}_{p,\mathrm{blk}}$ in the second half. The secondary path has $\mathbf{s}_{ql}$ in the first half and zeros in the second half

$$
\begin{aligned}
x_{p,\mathrm{frame}}[t]
&=
\begin{cases}
x_{p,\mathrm{old}}[t] & 0\le t<M\\
x_{p,\mathrm{blk}}[t-M] & M\le t<N
\end{cases}\\
s_{ql,\mathrm{frame}}[t]
&=
\begin{cases}
s_{ql}[t] & 0\le t<M\\
0 & M\le t<N
\end{cases}
\end{aligned}
$$

Multiply in the frequency domain, transform back, discard the first half, and keep the second half to get $\mathbf{x}'_{qlp,\mathrm{blk}}$. Append it to the filtered-reference frame. The first half is the previous frame's result $\mathbf{x}'_{qlp,\mathrm{old}}$, the second half is the block just computed, and the DFT is $X'_{qlp}(k)$. The update uses this spectrum

$$
\begin{aligned}
X_{s,qlp}(k)&=S_{ql}(k)\,X_{p,\mathrm{frame}}(k)\\
x'_{qlp,\mathrm{circ}}&=\mathrm{IDFT}(X_{s,qlp})\\
x'_{qlp,\mathrm{blk}}[i]&=x'_{qlp,\mathrm{circ}}[M+i]\\
x'_{qlp,\mathrm{frame}}[t]
&=
\begin{cases}
x'_{qlp,\mathrm{old}}[t] & 0\le t<M\\
x'_{qlp,\mathrm{blk}}[t-M] & M\le t<N
\end{cases}
\end{aligned}
$$

Then the update. The zero block of error $q$ is in the first half, and $\mathbf{e}_{q,\mathrm{blk}}$ is in the second half

$$
e_{q,\mathrm{frame}}[t]=
\begin{cases}
0 & 0\le t<M\\
e_{q,\mathrm{blk}}[t-M] & M\le t<N
\end{cases}
$$

One control filter sums the correlations from every error channel and transforms back. Keep the first half, replace the second half by a zero block, transform again, multiply by $\mu$, and add the result to $H_{lp}(k)$. The time-domain frame of $H_{lp}(k)$ is still $\mathbf{w}_{lp}$ in the first half and $\mathbf{0}$ in the second half

$$
\begin{aligned}
G_{lp}(k)
&=\sum_{q=0}^{Q-1}E_q(k)\,X_{qlp}^{\prime *}(k)\\
g_{lp,\mathrm{circ}}&=\mathrm{IDFT}(G_{lp})\\
g_{lp,\mathrm{frame}}[t]
&=
\begin{cases}
g_{lp,\mathrm{circ}}[t] & 0\le t<M\\
0 & M\le t<N
\end{cases}\\
H_{lp}(k)&\leftarrow H_{lp}(k)+\mu\,G_{c,lp}(k)
\end{aligned}
$$

Finally the output. Reference $p$ reuses the prefilter frame: the first half is the previous reference, the second half is the current reference. The updated $H_{lp}(k)$ adds every reference onto loudspeaker $l$. Transform back, discard the first half, and keep the second half

$$
\begin{aligned}
Y_l(k)&=\sum_{p=0}^{P-1}H_{lp}(k)\,X_{p,\mathrm{frame}}(k)\\
y_{l,\mathrm{circ}}&=\mathrm{IDFT}(Y_l)\\
y_{l,\mathrm{blk}}[i]&=y_{l,\mathrm{circ}}[M+i],\qquad i=0,\ldots,M-1
\end{aligned}
$$

$\mathbf{y}_{l,\mathrm{blk}}$ is the current output block of loudspeaker $l$.

<a id="example"></a>
## 2. Worked example

Take one reference, one loudspeaker, and one error. The block length is $M=2$, the DFT length is $N=4$, the secondary path has length $M_s=2$, and $\mu=1/2$. First compute the filtered reference in the time domain

$$
\begin{aligned}
\mathbf{s}&=[1,\;1/2]^{\mathsf T}\\
x(n)&: 1,\;1\\
d(n)&: 1,\;1
\end{aligned}
\qquad n=0,1
$$

The coefficients start at $\mathbf{w}=[0,\,0]^{\mathsf T}$, and the whole block uses this set. History that has not arrived yet is filled with 0.

At $n=0$ the reference taps are $[1,\,0]^{\mathsf T}$, and the loudspeaker history is 0:

$$
\begin{aligned}
y(0)&=0\\
y'(0)&=1\cdot 0+\frac{1}{2}\cdot 0=0\\
e(0)&=1-0=1\\
x'(0)&=1\cdot 1+\frac{1}{2}\cdot 0=1
\end{aligned}
$$

At $n=1$ the coefficients are still 0, and the reference taps are $[1,\,1]^{\mathsf T}$:

$$
\begin{aligned}
y(1)&=0\\
y'(1)&=0\\
e(1)&=1\\
x'(1)&=1\cdot 1+\frac{1}{2}\cdot 1=\frac{3}{2}
\end{aligned}
$$

The values $x'(0)=1$ and $x'(1)=3/2$ above are the time-domain convolution of the secondary path with the reference. Compute the same reference block again with frequency-domain OLS. History is zero, so the first block of the reference frame is $[0,\,0]$ and the second block is this reference $[1,\,1]$. The secondary path sits in the first block, and the second block is zero

$$
\begin{aligned}
x_{\mathrm{frame}}&=[0,\;0,\;1,\;1]\\
s_{\mathrm{frame}}&=[1,\;1/2,\;0,\;0]
\end{aligned}
$$

The two DFTs are

$$
\begin{aligned}
X_{\mathrm{frame}}&=\left[2,\;-1+j,\;0,\;-1-j\right]\\
S&=\left[\frac{3}{2},\;1-\frac{1}{2}j,\;\frac{1}{2},\;1+\frac{1}{2}j\right]
\end{aligned}
$$

Multiply in the frequency domain and transform back

$$
\begin{aligned}
X_s&=\left[3,\;-\frac{1}{2}+\frac{3}{2}j,\;0,\;-\frac{1}{2}-\frac{3}{2}j\right]\\
x'_{\mathrm{circ}}&=\left[\frac{1}{2},\;0,\;1,\;\frac{3}{2}\right]
\end{aligned}
$$

Discard the first block $\left[\frac{1}{2},\,0\right]$. Keep the second block

$$
\mathbf{x}'_{\mathrm{blk}}=\left[1,\;\frac{3}{2}\right]
$$

This is the same pair as the time-domain convolution, $x'(0)=1$ and $x'(1)=3/2$.

Build another frame from the filtered reference. The first block is zero and the second block is the $\mathbf{x}'_{\mathrm{blk}}$ just kept. The error frame is zero in the first block and this error block $[1,\,1]$ in the second

$$
\begin{aligned}
x'_{\mathrm{frame}}&=[0,\;0,\;1,\;3/2]\\
e_{\mathrm{frame}}&=[0,\;0,\;1,\;1]
\end{aligned}
$$

The two DFTs, the product spectrum, and the inverse transform are

$$
\begin{aligned}
X'&=\left[\frac{5}{2},\;-1+\frac{3}{2}j,\;-\frac{1}{2},\;-1-\frac{3}{2}j\right]\\
E&=\left[2,\;-1+j,\;0,\;-1-j\right]\\
G&=\left[5,\;\frac{5}{2}+\frac{1}{2}j,\;0,\;\frac{5}{2}-\frac{1}{2}j\right]\\
g_{\mathrm{circ}}&=\left[\frac{5}{2},\;1,\;0,\;\frac{3}{2}\right]
\end{aligned}
$$

Keep the first block $\left[\frac{5}{2},\,1\right]$. It matches a direct correlation: $e(0)x'(0)+e(1)x'(1)=1+\frac{3}{2}=\frac{5}{2}$, and $e(0)x'(-1)+e(1)x'(0)=1$. Set the second block to 0. Add it to the coefficients with $\mu=1/2$

$$
\mathbf{w}
=\begin{bmatrix}0 \cr 0\end{bmatrix}
+\frac{1}{2}\begin{bmatrix}5/2 \cr 1\end{bmatrix}
=\begin{bmatrix}5/4 \cr 1/2\end{bmatrix}
$$

<a id="simulation"></a>
## 3. Simulation

Repository: https://github.com/liang-nian/anc.git

<a id="simulation-api"></a>
### 3.1 Code and the formulas it implements

`FdfxlmsCreate` builds the state from the number of references $P$, loudspeakers $L$, errors $Q$, the block length $M$, the secondary-path length $M_s$, and the step size $\mu$, and it copies in the secondary-path model. The block length has to be a power of two, because the transform written here only supports power-of-two lengths. The DFT length for the control filter, the correlation, and the loudspeaker output is $N=2M$. The DFT length $N_s$ for the secondary-path filtering is the power of two that is at least $M+M_s-1$; if that length is shorter than $N$, it is raised to $N$. The secondary path is zero-padded and transformed. The coefficient spectra, the reference frames, and the $N$-point filtered-reference history all start at 0.

References passed into the library are stored at $pM+i$, errors at $qM+i$, and loudspeakers at $lM+i$. $i=0$ is the oldest sample in the block. The secondary-path model is stored at $(qL+l)M_s+j$, and $j=0$ is the current tap. The taps copied by `FdfxlmsCopyWeights` are stored at $(lP+p)M+m$, and $m=0$ is the current tap.

`FdfxlmsCore` processes one block. The order is prefilter, update, output.

`FdfxlmsPrefilter` appends this reference block to a history of length $N_s$, takes the DFT, multiplies by $S_{ql}(k)$, and after the inverse transform keeps the last $M$ samples. Those samples are appended to a filtered-reference history of length $N$.

`FdfxlmsUpdate` correlates this error block with the filtered reference just appended, as in section 1. The spectra of the error channels are summed first. After the inverse transform, samples with $m\ge M$ are set to 0, the block is transformed back, multiplied by $\mu$, and added to $H_{lp}(k)$

$$
H_{lp}(k)\leftarrow H_{lp}(k)+\mu\,G_{c,lp}(k)
$$

`FdfxlmsOutput` takes the DFT of the last $N$ samples of the reference history, multiplies by the updated $H_{lp}(k)$, and after the inverse transform keeps the last $M$ samples as this loudspeaker block.

The simulation script first measures this block's error outside the library, from the loudspeaker history already played, then calls `FdfxlmsCore`. The first $M$ samples of the secondary path are 0, so this block's error is determined by samples that have already been played. When the loudspeaker history is 0, the error is the target signal itself. `FdfxlmsCopyWeights` inverse-transforms $H_{lp}(k)$ and copies the first $M$ real parts. `FdfxlmsDestroy` frees the state.

<a id="simulation-design"></a>
### 3.2 Simulation setup

The sample rate is $f_s=2000\,\mathrm{Hz}$, $N_{\mathrm{sim}}=16000$, and the random seed is 7. There are $P=2$ references, $L=2$ loudspeakers, and $Q=2$ errors. The block length is $M=8$, the control-filter DFT length is 16, and the secondary-path DFT length is 32. The secondary-path length is $M_s=10$, and the step size is $\mu=0.003$.

The two references use the same orders as the [FxLMS](Filtered-x-LMS) simulation, with the same amplitudes and phases, plus white noise of standard deviation 0.35 on each. The two clean target signals are independent, with standard deviation 0.25.

The first 8 samples of each secondary path are 0, and the last two samples are the original response. The model used to filter the reference is exactly this true path

$$
\begin{aligned}
\mathbf{s}_{00}&=[0,\,0,\,0,\,0,\,0,\,0,\,0,\,0,\,0.90,\,0.20]^{\mathsf T}\\
\mathbf{s}_{01}&=[0,\,0,\,0,\,0,\,0,\,0,\,0,\,0,\,0.15,\,0.05]^{\mathsf T}\\
\mathbf{s}_{10}&=[0,\,0,\,0,\,0,\,0,\,0,\,0,\,0,\,0.12,\,-0.04]^{\mathsf T}\\
\mathbf{s}_{11}&=[0,\,0,\,0,\,0,\,0,\,0,\,0,\,0,\,0.85,\,0.15]^{\mathsf T}
\end{aligned}
$$

The primary path is still the convolution of this 8-tap set with the secondary path, and that set is the learning target

$$
\begin{aligned}
\mathbf{h}_{qp}&=\sum_{l=0}^{1}\mathbf{s}_{ql}*\mathbf{b}_{lp}\\
\mathbf{b}_{00}&=[0.90,\,-0.55,\,0.35,\,-0.20,\,0.12,\,-0.06,\,0.03,\,-0.01]^{\mathsf T}\\
\mathbf{b}_{01}&=[0.40,\,0.22,\,-0.12,\,0.06,\,-0.03,\,0.01,\,0,\,0]^{\mathsf T}\\
\mathbf{b}_{10}&=[0.25,\,-0.18,\,0.10,\,-0.05,\,0.02,\,0,\,0,\,0]^{\mathsf T}\\
\mathbf{b}_{11}&=[0.80,\,-0.30,\,0.16,\,-0.08,\,0.04,\,-0.02,\,0.01,\,0]^{\mathsf T}
\end{aligned}
$$

After the second half of the DFT is set to 0, the update is equivalent to an 8-point linear correlation, so these 8 taps can line up with $\mathbf{b}_{lp}$. The coefficients start at 0.

<a id="simulation-results"></a>
### 3.3 Simulation results

![Multichannel frequency-domain FxLMS](images/06_fdfxlms.png)

Titles and axis labels in the figure are Chinese. The panel titles below are the English equivalents.

Waveforms are the last $150\,\mathrm{ms}$. The power curves are the error power over the whole $8\,\mathrm{s}$, after a $0.2\,\mathrm{s}$ moving average. Spectra use the last $4\,\mathrm{s}$. Error NMSE uses the last $2\,\mathrm{s}$. Coefficients are the values after the whole run, compared with $\mathbf{b}_{lp}$.

**Two reference signals.** The black trace is channel 0, roughly from $-2.4$ to $3$. The blue trace is channel 1, roughly from $-1.7$ to $2.3$. The order undulation is still there, with each channel's white noise on top.

**Two clean target signals.** Both are white noise of standard deviation 0.25. This segment runs roughly from $-0.9$ to $0.7$.

**Two target signals.** Channel 0 runs roughly from $-2.7$ to $3.3$, and channel 1 from $-1.7$ to $2.2$. Each contains the references after their primary paths, plus the clean target signal.

**The two error powers settle onto the clean target signals.** The red trace falls from about $-4.9\,\mathrm{dB}$, and the yellow trace from about $-7.5\,\mathrm{dB}$, toward the teal dashed line at $-12\,\mathrm{dB}$. The dashed line is the average power of the two clean target signals. At the start the coefficients are still 0 and this block has not been updated, so the error power is above that line.

**After convergence, the channel-0 error lies on the clean target signal.** The purple trace is still the channel-0 target. The red trace is $e_0$, the teal dashed trace is $u_0$, and the two overlap roughly from $-0.9$ to $0.7$. Over the last $2\,\mathrm{s}$, the NMSE of $e_0$ against $u_0$ is $3.61\times 10^{-2}$. The NMSE of channel 1 over the same interval is $2.72\times 10^{-2}$.

**Once the orders on channel 0 are cancelled, the remaining spectrum is the clean target signal.** The purple trace has four peaks at 40, 80, 120, and 160 Hz, about 43, 39, 35, and 32 dB. The broadband floor between the peaks is about 15 dB. The red trace and the teal dashed trace lie on a flat line near 11 dB, and the four peaks are gone.

**The four control filters converge to b.** Dots are $\mathbf{b}_{lp}$, crosses are the control coefficients after $8\,\mathrm{s}$, and each filter uses one color. The four groups from left to right are $(l,p)=(0,0)$, $(0,1)$, $(1,0)$, $(1,1)$. The crosses land on the dots. The coefficient NMSE against $\mathbf{b}_{lp}$ is $4.87\times 10^{-3}$.

**Converged coefficients minus b.** The same colors show the converged coefficients minus $\mathbf{b}_{lp}$. The largest difference on one sample is about $0.047$, on loudspeaker 1, reference 1, tap $m=1$.

<a id="notes"></a>
## 4. Notes

<a id="note-1"></a>
### 4.1 Overlap-save convolution and correlation

A standard result when learning convolution is that convolution in time is a product in frequency. That identity is for linear convolution. A computer can only operate on a discrete domain. Once the frequency domain is discrete, the time domain becomes periodic, the time signal aliases onto itself, and the result is a circular convolution. On a discrete domain, a frequency-domain convolution therefore uses overlap-add (OLA) or overlap-save (OLS) to recover the linear convolution. The two are the same idea. Both extend each period of the periodic time signal so the aliasing is avoided. They only differ in how the extension is handled. OLS is the usual choice, because it uses less memory and less compute.

The filter length is $M$ and the DFT length is $N=2M$. Given coefficients $\mathbf{w}$ and an input $x(n)$, each step uses $M$ new samples to produce the corresponding $M$ convolution results. The input frame is the $M$ old samples saved from the previous block, followed by these $M$ new samples. $t=0$ is the oldest sample

$$
x_{\mathrm{blk}}[t]=x(n-N+1+t),\qquad t=0,\ldots,N-1
$$

Pad the coefficients with $M$ zeros to make $N$ samples

$$
h[m]=
\begin{cases}
w_m & 0\le m<M\\
0 & M\le m<N
\end{cases}
$$

Take the DFT of both sides, multiply in the frequency domain, and transform back

$$
\begin{aligned}
Y(k)&=H(k)\,X_{\mathrm{blk}}(k)\\
y_{\mathrm{circ}}&=\mathrm{IDFT}(Y)
\end{aligned}
$$

$y_{\mathrm{circ}}$ has length $N$. The first $M$ samples are the time-aliased part of this frame, and they are discarded. The last $M$ samples are kept and aligned in time with the $M$ new samples

$$
y(n-M+1+i)=y_{\mathrm{circ}}[M+i],\qquad i=0,\ldots,M-1
$$

On the next block, keep the last $M$ samples of this frame as the old samples, and append $M$ new inputs after them.

A correlation is given this block's error $e$ and filtered reference $x'$. Correlation and convolution are related by a time reversal and a frequency-domain conjugate, so the OLS calculation differs slightly. The filtered-reference frame is built like the input frame above: $M$ old samples followed by $M$ new samples

$$
x'_{\mathrm{blk}}[t]=x'(n-N+1+t),\qquad t=0,\ldots,N-1
$$

When the error is padded to $N$ samples, the first $M$ samples are 0 and the last $M$ samples are this block's error

$$
e_{\mathrm{blk}}[t]=
\begin{cases}
0 & 0\le t<M\\
e(n-N+1+t) & M\le t<N
\end{cases}
$$

Take the DFT, multiply, and transform back

$$
\begin{aligned}
G(k)&=E(k)\,X_{\mathrm{blk}}^{\prime *}(k)\\
g_{\mathrm{circ}}&=\mathrm{IDFT}(G)
\end{aligned}
$$

$g_{\mathrm{circ}}$ has length $N$. The last $M$ samples are the lag that wrapped around, and they are discarded. The first $M$ samples are kept

$$
g(m)=g_{\mathrm{circ}}(m),\qquad m=0,\ldots,M-1
$$

$g(m)$ is $\sum_{i=0}^{M-1}e(n-M+1+i)\,x'(n-M+1+i-m)$ on this block. The next filtered-reference block likewise keeps the last $M$ samples as the old samples.

The worked example above shows the time-domain and frequency-domain calculations side by side.

<a id="note-2"></a>
### 4.2 Lengths of the secondary path and the adaptive filter

The derivation above sets the secondary path and the filter to the same length. That is a common engineering choice, mostly so that data can be reused. If the lengths differ, the same rule still applies.

Section 4.1 already says that the forms may differ, but the zero block exists to stay out of the time-aliased region. The zero block therefore has a minimum length and no maximum length. If the secondary path and the filter have different lengths, compute against the longer of the two. Different zero-block layouts are also fine, as in the code for this page, as long as the basic length requirement is met.

<a id="note-3"></a>
### 4.3 The three core formulas are independent

The frequency-domain derivation also shows that reference filtering, the filter update, and the output calculation are independent. They do not depend strongly on each other, so an optimization can be applied to any one of them, and a real implementation grows many variants. The one thing that has to stay correct is the phase difference of the two signals inside the correlation.

<a id="note-4"></a>
### 4.4 The latency penalty

The largest defect of a frequency-domain algorithm is latency. Avoiding time aliasing takes enough samples for the frequency-domain convolution and correlation, so every update has to wait while a block is collected. The latency of the output and of the update is much larger than in a time-domain algorithm. A simulation does not show much of that difference. On a real physical system, the latency costs a great deal of performance.

---

Previous: [Narrowband FxLMS](Narrowband-FxLMS) · Next: [Partitioned Frequency-Domain FxLMS](Partitioned-Frequency-Domain-FxLMS) · [中文](频域-FxLMS) · [Home](Home)
