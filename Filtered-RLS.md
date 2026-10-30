# Filtered RLS

[中文](滤波-RLS) · [Home](Home)

Previous: [RLS](RLS-Algorithm) · Next: [Fast-Array RLS](Fast-Array-RLS)

## Contents

- [1. Signal model](#model)
- [2. Worked example](#example)
- [3. Simulation](#simulation)
  - [3.1 Code and the formulas it implements](#simulation-api)
  - [3.2 Simulation setup](#simulation-design)
  - [3.3 Simulation results](#simulation-results)
- [4. Notes](#notes)
  - [4.1 Forgetting factor $\lambda$, $0<\lambda\le 1$](#note-1)
  - [4.2 Initial value $\delta$](#note-2)
  - [4.3 Denominator constant](#note-3)

The secondary path still has to be modeled. The derivation here starts from the multichannel case. The reference is again Simon Haykin, *Adaptive Filter Theory*, Prentice Hall. It begins from the multichannel references and error microphones, puts the secondary path into the loss, and solves for the loudspeaker outputs. A direct multichannel derivation looks heavier, but it is the same idea as [FxLMS](Filtered-x-LMS): the update that comes out is the formula after the reference has been prefiltered.

The derivations below follow my own simplified reading. They may not be fully rigorous.

<a id="model"></a>
## 1. Signal model

**Symbols**

![Symbols](images/frls_sym.png)

The figure is a Chinese glossary of the symbols used below. The inputs are $P$ references $x_p(n)$ and $Q$ error microphones $e_q(n)$. The outputs are $L$ loudspeakers $y_l(n)$.

Delay line of reference $p$, with the newest sample at index $0$

$$
\mathbf{x}_p(n)
=\begin{bmatrix}x_p(n)&x_p(n-1)&\cdots&x_p(n-M+1)\end{bmatrix}^{\mathsf T}
$$

The $P$ references are concatenated in order $0,\ldots,P-1$. An unused reference is filled with $0$. The length is $PM$

$$
\mathbf{x}(n)
=\begin{bmatrix}\mathbf{x}_0(n) \cr \vdots \cr \mathbf{x}_{P-1}(n)\end{bmatrix}
$$

The weights of loudspeaker $l$ use the same indexing. The element in segment $p$, position $m$ inside the segment, is the coefficient of loudspeaker $l$ on reference $p$ at lag $m$. All loudspeakers are then concatenated for $l=0,\ldots,L-1$. The length is $LPM$

$$
\mathbf{w}_l
=\begin{bmatrix}\mathbf{w}_{l0} \cr \vdots \cr \mathbf{w}_{l,P-1}\end{bmatrix},\qquad
\mathbf{W}
=\begin{bmatrix}\mathbf{w}_0 \cr \vdots \cr \mathbf{w}_{L-1}\end{bmatrix}
$$

The loss is differentiated in the weights, so the secondary path is folded into the reference. The tap of path $\mathbf{s}_{ql}$, reference $p$, and control lag $m$ is

$$
(\mathbf{x}'_{ql,p}(n))_{m}
=\sum_{k=0}^{M_s-1}s_{ql,k}\,x_p(n-m-k)
$$

Concatenate by reference index, in the same order as $\mathbf{x}$. The length is $PM$

$$
\mathbf{x}'_{ql}(n)
=\begin{bmatrix}\mathbf{x}'_{ql,0}(n) \cr \vdots \cr \mathbf{x}'_{ql,P-1}(n)\end{bmatrix}
$$

On microphone $q$, each loudspeaker has one such filtered reference. Concatenate them by loudspeaker index, aligned with the $\mathbf{w}_l$ inside $\mathbf{W}$. The length is $LPM$

$$
\boldsymbol{\xi}_q(n)
=\begin{bmatrix}\mathbf{x}'_{q0}(n) \cr \vdots \cr \mathbf{x}'_{q,L-1}(n)\end{bmatrix}
$$

The linear prediction of every loudspeaker at microphone $q$ is then $\mathbf{W}^{\mathsf T}\boldsymbol{\xi}_q$. The samples already played are $y_l(n-k)=\mathbf{w}_l^{\mathsf T}\mathbf{x}(n-k)$. Exchange the sums

$$
\hat{y}_q
=\sum_{l=0}^{L-1}\mathbf{w}_l^{\mathsf T}\mathbf{x}'_{ql}
=\mathbf{W}^{\mathsf T}\boldsymbol{\xi}_q
$$

The error is therefore

$$
e_q
=d_q-\hat{y}_q
=d_q-\mathbf{W}^{\mathsf T}\boldsymbol{\xi}_q
$$

That is the error inside the loss. Up to time $n$, every microphone goes into the exponentially weighted RLS loss. $\mathbf{W}_{-1}=\mathbf{0}$, and the prior precision is $\delta^{-1}\mathbf{I}$

$$
\begin{aligned}
J_n(\mathbf{W})
&=\sum_{i=0}^{n}\lambda^{n-i}\sum_{q=0}^{Q-1}e_q(i)^{2}\\
&\quad+\lambda^{n+1}\mathbf{W}^{\mathsf T}(\delta^{-1}\mathbf{I})\mathbf{W}\\
&=\sum_{i=0}^{n}\lambda^{n-i}\sum_{q=0}^{Q-1}
\bigl(d_q(i)-\mathbf{W}^{\mathsf T}\boldsymbol{\xi}_q(i)\bigr)^{2}\\
&\quad+\lambda^{n+1}\mathbf{W}^{\mathsf T}(\delta^{-1}\mathbf{I})\mathbf{W}
\end{aligned}
$$

Differentiate in $\mathbf{W}$ and set the gradient to zero. The normal equation is $\mathbf{R}_n\mathbf{W}_n=\mathbf{p}_n$

$$
\begin{aligned}
\mathbf{R}_n
&=\lambda^{n+1}\delta^{-1}\mathbf{I}
+\sum_{i=0}^{n}\lambda^{n-i}\sum_{q=0}^{Q-1}
\boldsymbol{\xi}_q(i)\boldsymbol{\xi}_q^{\mathsf T}(i)\\
\mathbf{p}_n
&=\sum_{i=0}^{n}\lambda^{n-i}\sum_{q=0}^{Q-1}
\hat{d}_q(i)\,\boldsymbol{\xi}_q(i)
\end{aligned}
$$

$\mathbf{R}_n$ is $LPM\times LPM$. Cut it into an $L\times L$ grid of blocks, each $PM\times PM$. Row $(pM+m)$, column $(rM+k)$ of block $(l,l')$ is the weighted correlation, over every microphone, of loudspeaker $l$, reference $p$, lag $m$, against loudspeaker $l'$, reference $r$, lag $k$. The right-hand side $\mathbf{p}_n$ is cut by loudspeaker the same way. $\mathbf{p}_l$ has length $PM$, in the same order as $\mathbf{w}_l$. Written sample by sample, forgetting multiplies once per sample, and all $Q$ microphones at that sample are added in

$$
\begin{aligned}
\mathbf{R}_{ll'}
&\leftarrow\lambda\mathbf{R}_{ll'}
+\sum_{q=0}^{Q-1}\mathbf{x}'_{ql}(\mathbf{x}'_{ql'})^{\mathsf T}\\
\mathbf{p}_l
&\leftarrow\lambda\mathbf{p}_l
+\sum_{q=0}^{Q-1}\hat{d}_q\,\mathbf{x}'_{ql}
\end{aligned}
$$

The initial value is $\mathbf{R}_{ll}=\delta^{-1}\mathbf{I}$, and the off-diagonal blocks are $\mathbf{0}$. The $\hat{d}_q$ here is the $d$ that RLS writes into the cross-correlation. It is the target the regressor is fitting, built from the error microphone and the internal model. The solution is

$$
\sum_{l'=0}^{L-1}\mathbf{R}_{ll'}\,\mathbf{w}_{l'}=\mathbf{p}_l
$$

The $\mathbf{w}_l$ just solved is used at once for the output at this sample. The product uses the raw reference

$$
y_l=\mathbf{w}_l^{\mathsf T}\mathbf{x}
$$

That gives the iteration. Column $q$ of $\boldsymbol{\Xi}$ is $\boldsymbol{\xi}_q$, and entry $q$ of $\mathbf{e}$ is $e_q$

$$
\begin{aligned}
e_q
&=d_q-\mathbf{W}^{\mathsf T}\boldsymbol{\xi}_q\\
\mathbf{K}
&=\mathbf{P}\,\boldsymbol{\Xi}
\bigl(\lambda\mathbf{I}+\boldsymbol{\Xi}^{\mathsf T}\mathbf{P}\boldsymbol{\Xi}\bigr)^{-1}\\
\mathbf{W}
&\leftarrow\mathbf{W}+\mathbf{K}\,\mathbf{e}\\
\mathbf{P}
&\leftarrow\lambda^{-1}\bigl(
\mathbf{P}-\mathbf{K}\,\boldsymbol{\Xi}^{\mathsf T}\mathbf{P}
\bigr)\\
y_l
&=\mathbf{w}_l^{\mathsf T}\mathbf{x}
\end{aligned}
$$

<a id="example"></a>
## 2. Worked example

Take $P=1$, $L=2$, $Q=2$, $M=1$, $M_s=2$, $\lambda=1$, $\delta=1$. The four secondary paths are

$$
\begin{aligned}
\mathbf{s}_{00}&=\begin{bmatrix}0 \cr 1\end{bmatrix},&
\mathbf{s}_{01}&=\begin{bmatrix}0 \cr 1\end{bmatrix},&
\mathbf{s}_{10}&=\begin{bmatrix}0 \cr 0\end{bmatrix},&
\mathbf{s}_{11}&=\begin{bmatrix}0 \cr 1\end{bmatrix}
\end{aligned}
$$

Weights start at $0$, and the whole $\mathbf{P}$ starts at $\mathbf{I}$. The taps of the two loudspeakers are stacked into $\mathbf{W}$, and the two errors are stacked into $\mathbf{e}$. The inputs are this one reference and the two error microphones. The $\mathbf{e}$ written into the gain is the measured error. The output is the loudspeaker signal formed, after the update, by dotting the raw reference.

At sample 0 the reference is $1$ and the error is $[1,1]^{\mathsf T}$. Tap 0 of every $\mathbf{s}_{ql}$ is $0$, the reference delay line is empty, all four filtered references are $0$, and $\boldsymbol{\Xi}=\mathbf{0}$. The gain is $0$, and both loudspeaker weights stay at $0$. Dotting the raw reference, the outputs are also $0$

$$
y_0=0,\qquad y_1=0
$$

At sample 1 the reference is still $1$ and the error is still $[1,1]^{\mathsf T}$. The previous reference was $1$, so the filtered result is $s_{ql,1}$

$$
\begin{aligned}
\mathbf{e}&=\begin{bmatrix}1 \cr 1\end{bmatrix}\\
\boldsymbol{\xi}_0&=\begin{bmatrix}1 \cr 1\end{bmatrix},\qquad
\boldsymbol{\xi}_1=\begin{bmatrix}0 \cr 1\end{bmatrix},\qquad
\boldsymbol{\Xi}=\begin{bmatrix}1&0 \cr 1&1\end{bmatrix}
\end{aligned}
$$

$$
\boldsymbol{\Xi}^{\mathsf T}\mathbf{P}\boldsymbol{\Xi}
=\begin{bmatrix}2&1 \cr 1&1\end{bmatrix},\qquad
\lambda\mathbf{I}+\boldsymbol{\Xi}^{\mathsf T}\mathbf{P}\boldsymbol{\Xi}
=\begin{bmatrix}3&1 \cr 1&2\end{bmatrix}
$$

$$
\mathbf{K}
=\boldsymbol{\Xi}
\begin{bmatrix}3&1 \cr 1&2\end{bmatrix}^{-1}
=\frac{1}{5}\begin{bmatrix}2&-1 \cr 1&2\end{bmatrix}
$$

Both errors are written into both loudspeakers

$$
\begin{aligned}
w_0
&\leftarrow\frac{2}{5}e_0-\frac{1}{5}e_1
=\frac{1}{5}\\
w_1
&\leftarrow\frac{1}{5}e_0+\frac{2}{5}e_1
=\frac{3}{5}
\end{aligned}
$$

$\mathbf{s}_{10}=\mathbf{0}$, so the filtered reference at microphone 1 does not contain loudspeaker 0. $e_1$ still reaches $w_0$ through the inverse of this $2\times 2$. The cross terms of $\mathbf{P}$ are filled in as well

$$
\mathbf{P}
\leftarrow\mathbf{P}-\mathbf{K}\,\boldsymbol{\Xi}^{\mathsf T}\mathbf{P}
=\begin{bmatrix}3/5&-1/5 \cr -1/5&2/5\end{bmatrix}
$$

Dot the updated weights with the current reference $1$

$$
y_0=\frac{1}{5},\qquad y_1=\frac{3}{5}
$$

<a id="simulation"></a>
## 3. Simulation

Repository: https://github.com/liang-nian/anc.git

<a id="simulation-api"></a>
### 3.1 Code and the formulas it implements

`FrlsCreate` builds the state from the number of references $P$, loudspeakers $L$, and errors $Q$, the control length $M$, the secondary-path length $M_s$, the forgetting factor $\lambda$, a positive constant passed in separately for the denominator, and the initial weight variance $\delta$. Secondary paths are copied in by microphone and loudspeaker, $QL$ of them. Each microphone, loudspeaker, and reference keeps a filtered-reference delay line. $\mathbf{P}$ is one block of size $LPM\times LPM$, started at $\delta\mathbf{I}$. The filtered-reference coefficients are $s_{ql,k}\lambda^{-k/2}$. Weights are stored at index $(lP+p)M+k$, and $k=0$ is the current tap.

`FrlsCore` is called once per sample. Inside, the steps follow the iteration of section 1.

Advance each reference, filter it by every $\mathbf{s}_{ql}$, and assemble $\boldsymbol{\Xi}$. Column $q$ is $\boldsymbol{\xi}_q$, ordered inside by loudspeaker, reference, and lag so that it lines up with $\mathbf{W}$

$$
(\mathbf{x}'_{ql,p})_{m}
=\sum_{k=0}^{M_s-1}s_{ql,k}\lambda^{-k/2}\,x_p(n-m-k)
$$

The $\mathbf{e}$ written into the gain is the vector that was passed in. The denominator constant is the positive number passed in separately. The simulation uses $1$, which corresponds to $\lambda$ in the formula. The gain, the weights, and the covariance are

$$
\begin{aligned}
\mathbf{K}
&=\mathbf{P}\,\boldsymbol{\Xi}
\bigl(\mathrm{meas}\,\mathbf{I}+\boldsymbol{\Xi}^{\mathsf T}\mathbf{P}\boldsymbol{\Xi}\bigr)^{-1}\\
\mathbf{W}
&\leftarrow\lambda^{-1/2}\mathbf{W}+\lambda^{-1/2}\mathbf{K}\,\mathbf{e}\\
\mathbf{P}
&\leftarrow\lambda^{-1}\bigl(\mathbf{P}-\mathbf{K}\,\boldsymbol{\Xi}^{\mathsf T}\mathbf{P}\bigr)
\end{aligned}
$$

The code first forms $\mathbf{P}\boldsymbol{\Xi}$, then builds the denominator matrix and inverts it to get $\mathbf{K}$. The weights are first multiplied by $\lambda^{-1/2}$, then $\lambda^{-1/2}\mathbf{K}\mathbf{e}$ is added. At $\lambda=1$ both factors are $1$, and this matches $\mathbf{W}\leftarrow\mathbf{W}+\mathbf{K}\mathbf{e}$ in section 1.

Finally, dot the updated weights with the raw reference

$$
y_l=\mathbf{w}_l^{\mathsf T}\mathbf{x}
$$

`FrlsCopyWeights` orders the coefficients as loudspeaker, reference, tap. Tap index 0 is the current sample.

<a id="simulation-design"></a>
### 3.2 Simulation setup

The sample rate is $f_s=2000\,\mathrm{Hz}$, $N_{\mathrm{sim}}=16000$, and the random seed is 7. $P=2$, $L=2$, $Q=2$, $M=8$, $M_s=3$. $\lambda=1$, $\delta=1$. The constant in the gain denominator is $1$, the same as $\lambda$.

Both references are the four orders at 40, 80, 120, and 160 Hz. Channel 0 has amplitudes 1, 0.7, 0.45, 0.25. Channel 1 has amplitudes 0.75, 0.55, 0.30, 0.20, with the phase offset by 0.6. Each channel also gets white noise of standard deviation 0.35. The two clean target signals are independent, both with standard deviation 0.25. The four secondary paths match the [FxLMS](Filtered-x-LMS) chapter. Tap 0 is 0, and the loudspeakers cross-couple

$$
\begin{aligned}
\mathbf{s}_{00}&=\begin{bmatrix}0&0.90&0.20\end{bmatrix}^{\mathsf T}\\
\mathbf{s}_{01}&=\begin{bmatrix}0&0.15&0.05\end{bmatrix}^{\mathsf T}\\
\mathbf{s}_{10}&=\begin{bmatrix}0&0.12&-0.04\end{bmatrix}^{\mathsf T}\\
\mathbf{s}_{11}&=\begin{bmatrix}0&0.85&0.15\end{bmatrix}^{\mathsf T}
\end{aligned}
$$

The loudspeaker playing now does not affect the error sample being read now. The coefficients each loudspeaker should converge to also match the [FxLMS](Filtered-x-LMS) chapter

$$
\begin{aligned}
\mathbf{b}_{00}&=\begin{bmatrix}0.9&-0.55&0.35&-0.2&0.12&-0.06&0.03&-0.01\end{bmatrix}^{\mathsf T}\\
\mathbf{b}_{01}&=\begin{bmatrix}0.4&0.22&-0.12&0.06&-0.03&0.01&0&0\end{bmatrix}^{\mathsf T}\\
\mathbf{b}_{10}&=\begin{bmatrix}0.25&-0.18&0.10&-0.05&0.02&0&0&0\end{bmatrix}^{\mathsf T}\\
\mathbf{b}_{11}&=\begin{bmatrix}0.8&-0.30&0.16&-0.08&0.04&-0.02&0.01&0\end{bmatrix}^{\mathsf T}
\end{aligned}
$$

The primary path is the convolution of $\mathbf{s}$ with the matching $\mathbf{b}_{lp}$. The target signal is the reference passed through the primary path, plus the clean target signal.

<a id="simulation-results"></a>
### 3.3 Simulation results

![10 Filtered RLS](images/10_frls.png)

Waveforms are the last $150\,\mathrm{ms}$ of the record. Power curves are the error power over the whole $8\,\mathrm{s}$, after a $0.2\,\mathrm{s}$ moving average. Spectra use the last $4\,\mathrm{s}$. Error NMSE uses the last $2\,\mathrm{s}$. Coefficients are the values at the end of the run, compared with $\mathbf{b}$.

**Two reference signals.** The black trace is channel 0, about $-2.4$ to $3$. The blue trace is channel 1, about $-1.7$ to $2.4$. The order fluctuation is still there, with each channel's white noise on top.

**Two clean target signals.** Both are white noise of standard deviation 0.25. This stretch is about $-0.9$ to $0.7$.

**Two target signals.** Channel 0 is about $-3.4$ to $3.6$, and channel 1 is about $-2.2$ to $2.2$. Each is the reference after the primary path, plus the clean target signal. The primary path has already passed through the secondary path, and the two cross paths are included.

**Two error-power curves move toward the clean target.** The red and yellow traces quickly sit on the teal dashed line near $-12.1\,\mathrm{dB}$, then jitter around it. The dashed line is the average power of the two clean target signals.

**After convergence, the error on channel 0 sits on the clean target.** The purple trace is the target signal of channel 0. The red trace is the residual after cancellation, and the teal dashed trace is the clean target signal. The two overlap around $-0.9$ to $0.7$. Over the last $2\,\mathrm{s}$, the NMSE of channel 0 is $1.10\times 10^{-3}$, and channel 1 is $1.68\times 10^{-3}$.

**After the orders on channel 0 are cancelled, the spectrum that remains is the clean target.** The purple trace has four peaks at 40, 80, 120, and 160 Hz. The red trace and the teal dashed trace lie on one flat line, and the four peaks are gone.

**Four control filters converge to b.** Dots are $\mathbf{b}$ and crosses are the estimates. All four FIRs land on the dots. The coefficient NMSE is $5.74\times 10^{-4}$.

**Converged coefficients minus b.** Every tap stays inside $\pm 0.017$.

<a id="notes"></a>
## 4. Notes

<a id="note-1"></a>
### 4.1 Forgetting factor $\lambda$, $0<\lambda\le 1$

At $\lambda=1$ every sample weighs $1$, the same as least squares over the whole record. At $\lambda=0.99$, a sample $100$ steps back weighs $0.99^{100}\approx 0.37$. At $0.999$, a sample $1000$ steps back also weighs about $0.37$. The effective memory is about $1/(1-\lambda)$ samples, which is the usual formula for an exponential moving average. When the path is stationary, leave $\lambda$ at $1$ or pressed against $1$. When the path is changing, turn it down: tracking gets faster and the error floor rises. The update of $\mathbf{P}$ multiplies by $\lambda^{-1}$ at every step. When $\lambda$ is clearly below $1$, the scale of $\mathbf{P}$ rises, the gain stays larger, and the steady-state jitter grows.

In the code, $\lambda$ is also applied in two other places. The weights are multiplied by $\lambda^{-1/2}$ before the gain term is added, and tap $k$ of the secondary path used for the filtered reference is $s_{ql,k}\lambda^{-k/2}$. At $\lambda=1$ both factors are $1$, the filtered reference uses this set of $\mathbf{s}_{ql}$, and the gain matches the iteration. When $\lambda<1$, older secondary-path taps are lifted, so they line up with the older samples that the exponential window has pushed down.

<a id="note-2"></a>
### 4.2 Initial value $\delta$

$\mathbf{P}$ starts at $\delta\mathbf{I}$, and the prior precision in the loss is $\delta^{-1}$. On the first step $\mathbf{P}$ is still $\delta\mathbf{I}$. With the denominator constant set to $1$, the gain is

$$
\mathbf{K}
=\delta\,\boldsymbol{\Xi}
\bigl(\mathbf{I}+\delta\,\boldsymbol{\Xi}^{\mathsf T}\boldsymbol{\Xi}\bigr)^{-1}
$$

It is $LPM\times Q$, and each column belongs to one error microphone. In the example $\delta=1$ and both errors are $1$, which gives $w_0=1/5$ and $w_1=3/5$. Both errors enter both loudspeakers. When $\delta$ is large, $\mathbf{K}$ approaches $\boldsymbol{\Xi}(\boldsymbol{\Xi}^{\mathsf T}\boldsymbol{\Xi})^{-1}$, and the first step is more aggressive. When $\delta$ is small, $\mathbf{K}$ shrinks with $\delta$, and the weights barely move for many samples at the start. If the reference already has energy while the coefficients are still stuck at $0$, increase $\delta$. If the first few steps overshoot $\mathbf{b}$ and the error grows before it comes back, decrease $\delta$. Taps in the null space are also pulled toward $0$ by $\delta$. A larger $\delta$ loosens that constraint.

<a id="note-3"></a>
### 4.3 Denominator constant

The denominator in section 1 is $\lambda\mathbf{I}+\boldsymbol{\Xi}^{\mathsf T}\mathbf{P}\boldsymbol{\Xi}$. The code puts a separately passed positive number in the place of $\lambda$. A larger value makes the gain smaller for the same $\mathbf{P}$ and the same filtered reference, so the update is slower. A smaller value makes the gain larger, so the start is more aggressive. The simulation sets it to $1$, the same as $\lambda$. While tuning, first set it equal to $\lambda$. If the path is roughly right and the gain is still too aggressive, increase it a little to hold the gain down.

---

Previous: [RLS](RLS-Algorithm) · Next: [Fast-Array RLS](Fast-Array-RLS) · [中文](滤波-RLS) · [Home](Home)
