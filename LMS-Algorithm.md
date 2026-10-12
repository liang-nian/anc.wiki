# LMS

[中文](LMS) · [Home](Home)

Previous: [Wiener Filter](Wiener-Filter) · Next: [Filtered-x LMS](Filtered-x-LMS)

## Contents

- [1. Signal model](#model)
- [2. Worked example](#example)
- [3. Simulation](#simulation)
  - [3.1 Code and the formulas it implements](#simulation-api)
  - [3.2 Simulation setup](#simulation-design)
  - [3.3 Simulation results](#simulation-results)
- [4. Notes](#notes)
  - [4.1 Eigenvalues and the step size](#note-1)
  - [4.2 The instantaneous gradient is an unbiased estimate of the true gradient](#note-2)
  - [4.3 The path from the loudspeaker to the cancellation point](#note-3)

The [Wiener filter](Wiener-Filter) notes already say that production ANC needs a core algorithm that is cheap to run and can update online. Look at the same problem from the other direction. The Wiener filter sets the gradient to zero and writes down the optimum of this convex problem in one step. If we stop solving for that optimum directly, and instead walk downhill by gradient descent, approaching it in real time, the result is the LMS algorithm.

The derivations below follow my own simplified reading. They may not be fully rigorous.

<a id="model"></a>
## 1. Signal model

In the Wiener filter, the gradient of the mean-square error with respect to the coefficients is

$$
\frac{\partial J}{\partial\mathbf{w}}=-2\mathbf{p}+2\mathbf{R}\mathbf{w}
$$

Walk downhill along that gradient. Write the step size as $\mu/2$, and the factor 2 in the gradient cancels, leaving only $\mu$ in the update:

$$
\begin{aligned}
\mathbf{w}(n+1)
&=\mathbf{w}(n)-\frac{\mu}{2}\frac{\partial J}{\partial\mathbf{w}}\\
&=\mathbf{w}(n)+\mu\bigl(\mathbf{p}-\mathbf{R}\mathbf{w}(n)\bigr)
\end{aligned}
$$

$\mathbf{p}$ and $\mathbf{R}$ are still expectations, so at first glance the amount of arithmetic has not gone down. With the coefficients held fixed, though, they pass through the expectation, and the instantaneous gradient becomes an unbiased estimate of the true gradient. The gradient can then be replaced by a calculation on the current samples:

$$
\hat{\mathbf{p}}(n)=d(n)\mathbf{x}(n),\qquad
\hat{\mathbf{R}}(n)=\mathbf{x}(n)\mathbf{x}^{\mathsf T}(n)
$$

Note that $\mathbf{x}(n)$ is a vector and $d(n)$ is a scalar. Substitute the estimates into the descent direction and the two terms collapse to the product of the error and the reference:

$$
\begin{aligned}
\hat{\mathbf{p}}(n)-\hat{\mathbf{R}}(n)\mathbf{w}(n)
&=\bigl(d(n)-\mathbf{w}^{\mathsf T}(n)\mathbf{x}(n)\bigr)\mathbf{x}(n)\\
&=e(n)\mathbf{x}(n)
\end{aligned}
$$

The LMS update is therefore

$$
\mathbf{w}(n+1)=\mathbf{w}(n)+\mu\, e(n)\mathbf{x}(n)
$$

There is a rougher way to see the same thing from signal processing. The Wiener filter computes from correlations of the sequence. LMS uses only one instant, which looks unrelated to correlation. As time goes on, though, the gradient updates accumulate, so the algorithm is still computing a correlation. Sum from $\mathbf{w}(0)$ out to time $n$:

$$
\begin{aligned}
\mathbf{w}(n)
&=\mathbf{w}(0)+\mu\sum_{t=0}^{n-1}e(t)\mathbf{x}(t)\\
\sum_{t=0}^{n-1}e(t)\mathbf{x}(t)
&=\sum_{t=0}^{n-1}d(t)\mathbf{x}(t)
-\sum_{t=0}^{n-1}\mathbf{x}(t)\mathbf{x}^{\mathsf T}(t)\mathbf{w}(t)
\end{aligned}
$$

The first term on the right is the accumulated cross-correlation of $d$ and $\mathbf{x}$. The second is the accumulated autocorrelation of $\mathbf{x}$, multiplied by the coefficients of that moment. If the coefficients stay constant over the interval, $\mathbf{w}(t)$ factors out and the second term is $\bigl(\sum_{t=0}^{n-1}\mathbf{x}(t)\mathbf{x}^{\mathsf T}(t)\bigr)\mathbf{w}$, which lines up with the Wiener filter.

With multiple channels there are $P$ references and $Q$ errors. Each pair $(q,p)$ has its own length-$M$ FIR. The taps of reference $p$ are

$$
\mathbf{x}_p(n)
=\begin{bmatrix}x_p(n)&x_p(n-1)&\cdots&x_p(n-M+1)\end{bmatrix}^{\mathsf T}
$$

Channel $q$ sums the filtered references, and the error updates only the coefficients that feed into itself:

$$
\begin{aligned}
y_q(n)
&=\sum_{p=0}^{P-1}\mathbf{w}_{qp}^{\mathsf T}(n)\mathbf{x}_p(n)\\
e_q(n)
&=d_q(n)-y_q(n)\\
\mathbf{w}_{qp}(n+1)
&=\mathbf{w}_{qp}(n)+\mu\, e_q(n)\mathbf{x}_p(n)
\end{aligned}
$$

<a id="example"></a>
## 2. Worked example

Take $P=2$ references, $Q=1$ error, length $M=2$, and step size $\mu=1/2$. The two-point sequences are

$$
\begin{aligned}
x_0(n)&: 1,\;1\\
x_1(n)&: 1,\;-1\\
d(n)&: 1,\;1
\end{aligned}
\qquad n=0,1
$$

The two coefficient vectors are $\mathbf{w}_{00}$ and $\mathbf{w}_{01}$. The first subscript is the error channel, the second is the reference channel.

At $n=0$, the four products are the current tap and the history tap of each reference. Missing history is filled with 0:

$$
\begin{aligned}
y(0)
&=0\cdot 1+0\cdot 0+0\cdot 1+0\cdot 0=0\\
e(0)
&=1-0=1\\
\mathbf{w}_{00}(1)
&=\begin{bmatrix}0 \cr 0\end{bmatrix}+\frac{1}{2}\cdot 1\cdot\begin{bmatrix}1 \cr 0\end{bmatrix}
=\begin{bmatrix}1/2 \cr 0\end{bmatrix}\\
\mathbf{w}_{01}(1)
&=\begin{bmatrix}0 \cr 0\end{bmatrix}+\frac{1}{2}\cdot 1\cdot\begin{bmatrix}1 \cr 0\end{bmatrix}
=\begin{bmatrix}1/2 \cr 0\end{bmatrix}
\end{aligned}
$$

At $n=1$ the reference taps are $\mathbf{x}_0(1)=[1,\,1]^{\mathsf T}$ and $\mathbf{x}_1(1)=[-1,\,1]^{\mathsf T}$:

$$
\begin{aligned}
y(1)
&=\frac{1}{2}\cdot 1+0\cdot 1+\frac{1}{2}\cdot(-1)+0\cdot 1=0\\
e(1)
&=1-0=1\\
\mathbf{w}_{00}(2)
&=\begin{bmatrix}1/2 \cr 0\end{bmatrix}+\frac{1}{2}\cdot 1\cdot\begin{bmatrix}1 \cr 1\end{bmatrix}
=\begin{bmatrix}1 \cr 1/2\end{bmatrix}\\
\mathbf{w}_{01}(2)
&=\begin{bmatrix}1/2 \cr 0\end{bmatrix}+\frac{1}{2}\cdot 1\cdot\begin{bmatrix}-1 \cr 1\end{bmatrix}
=\begin{bmatrix}0 \cr 1/2\end{bmatrix}
\end{aligned}
$$

<a id="simulation"></a>
## 3. Simulation

Repository: https://github.com/liang-nian/anc.git

<a id="simulation-api"></a>
### 3.1 Code and the formulas it implements

`LmsCreate` builds the state from $P$, $Q$, $M$, and the step size $\mu$. The coefficients and the delay line of every reference are set to 0. Coefficients are stored at index $(qP+p)M+k$, and $k=0$ is the current tap.

`LmsStep` consumes one sample: one value from each reference, one desired value from each channel, and it returns every error. The new samples are pushed into the delay lines first. The output is then computed with the coefficients from before the update:

$$
y_q=\sum_{p=0}^{P-1}\sum_{k=0}^{M-1}w_{qp,k}\, x_p(n-k),\qquad
e_q=d_q-y_q
$$

and the coefficients are updated by

$$
w_{qp,k}\leftarrow w_{qp,k}+\mu\, e_q\, x_p(n-k)
$$

Every $e_q$ is finished before any coefficient changes. The script calls `LmsStep` once per sample, in time order.

`LmsCopyWeights` copies the current coefficients out, for comparison with the prescribed primary paths. `LmsDestroy` frees the state.

<a id="simulation-design"></a>
### 3.2 Simulation setup

The sample rate is $f_s=2000\,\mathrm{Hz}$, $N=16000$, and the random seed is 7. There are $P=2$ references and $Q=2$ errors. Each FIR has length $M=8$, and the step size is $\mu=0.002$.

The two references use the same orders, with different amplitudes and phases, and each has its own white noise of standard deviation 0.35:

$$
\begin{aligned}
s_0(n)=&\sin(2\pi\cdot 40\, n/f_s)+0.7\sin(2\pi\cdot 80\, n/f_s)\\
&+0.45\sin(2\pi\cdot 120\, n/f_s)+0.25\sin(2\pi\cdot 160\, n/f_s)\\
s_1(n)=&0.75\sin(2\pi\cdot 40\, n/f_s+0.6)+0.55\sin(2\pi\cdot 80\, n/f_s+0.6)\\
&+0.30\sin(2\pi\cdot 120\, n/f_s+0.6)+0.20\sin(2\pi\cdot 160\, n/f_s+0.6)\\
x_p(n)=&s_p(n)+0.35\,g_p(n)
\end{aligned}
$$

$g_p(n)$ are independent unit-variance Gaussian white noises. The phase $0.6$ is in radians.

The four primary paths are prescribed 8-tap FIRs:

$$
\begin{aligned}
\mathbf{h}_{00}&=[0.90,\,-0.55,\,0.35,\,-0.20,\,0.12,\,-0.06,\,0.03,\,-0.01]^{\mathsf T}\\
\mathbf{h}_{01}&=[0.40,\,0.22,\,-0.12,\,0.06,\,-0.03,\,0.01,\,0,\,0]^{\mathsf T}\\
\mathbf{h}_{10}&=[0.25,\,-0.18,\,0.10,\,-0.05,\,0.02,\,0,\,0,\,0]^{\mathsf T}\\
\mathbf{h}_{11}&=[0.80,\,-0.30,\,0.16,\,-0.08,\,0.04,\,-0.02,\,0.01,\,0]^{\mathsf T}
\end{aligned}
$$

The clean target signal $u_q(n)$ is the part at the target that did not propagate from the reference. The two channels are independent, with standard deviation 0.25, and they are unrelated to the references:

$$
d_q(n)=\sum_{p=0}^{1}\mathbf{h}_{qp}(n)*x_p(n)+u_q(n)
$$

The coefficients start at 0 and are updated while filtering. After convergence,

$$
e_q(n)\approx u_q(n)
$$

The step size stays at $0.002$, so the coefficients still jitter around the primary paths and the error sits a bit above $u_q$.

<a id="simulation-results"></a>
### 3.3 Simulation results

![Multichannel LMS](images/02_lms.png)

Titles and axis labels in the figure are Chinese. The panel titles below are the English equivalents.

Waveforms are the last $150\,\mathrm{ms}$ of the record. The power curves are the error power over the whole $8\,\mathrm{s}$, after a $0.2\,\mathrm{s}$ moving average. The spectra use the last $4\,\mathrm{s}$. NMSE uses the last $2\,\mathrm{s}$.

**Two reference signals.** The black trace is channel 0, roughly from $-2.4$ to $3$. The blue trace is channel 1, roughly from $-1.7$ to $2.4$. The order undulation is still there, with each channel's white noise on top.

**Two clean target signals.** Both are white noise of standard deviation 0.25. This segment runs roughly from $-0.9$ to $0.7$.

**Two target signals.** Channel 0 runs roughly from $-3.4$ to $3$, and channel 1 from $-1.8$ to $1.7$. Each contains the references after their primary paths, plus the clean target signal.

**The two error powers settle onto the clean target signals.** The red trace falls from about $-5\,\mathrm{dB}$, and the yellow trace from about $-7\,\mathrm{dB}$. After about two seconds they sit on the teal dashed line at $-12\,\mathrm{dB}$, then jitter slightly around it. The dashed line is the average power of the two clean target signals. At the start the coefficients are still 0 and the primary paths have not been built, so the error power is above that line.

**After convergence, the channel-0 error lies on the clean target signal.** The purple trace is still the channel-0 target. The red trace is $e_0$, the teal dashed trace is $u_0$, and the two overlap roughly from $-0.9$ to $0.7$. Over the last $2\,\mathrm{s}$, the NMSE of $e_0$ against $u_0$ is $1.79\times 10^{-2}$. The NMSE of channel 1 over the same interval is $1.53\times 10^{-2}$. The NMSE of the four FIRs against the prescribed primary paths is $1.10\times 10^{-3}$.

**Once the orders on channel 0 are cancelled, the remaining spectrum is the clean target signal.** The purple trace has four peaks at 40, 80, 120, and 160 Hz, about 41, 38, 34, and 30 dB, with the highest near 41 dB. The broadband floor between the peaks is about 14 dB, and it contains the reference white noise after the primary paths. The red trace and the teal dashed trace lie on a flat line near 11 dB, and the four peaks are gone.

<a id="notes"></a>
## 4. Notes

<a id="note-1"></a>
### 4.1 Eigenvalues and the step size

The effect of the eigenvalues on LMS convergence is a central property. For the algorithm to converge, the step size has to lie in

$$
0<\mu<\frac{2}{\lambda_{\max}}
$$

$\lambda_{\max}$ is the largest eigenvalue of the reference-tap autocorrelation $\mathbf{R}$. Write the expected update as

$$
\mathbf{w}(n+1)=\mathbf{w}(n)+\mu\bigl(\mathbf{p}-\mathbf{R}\mathbf{w}(n)\bigr)
$$

The Wiener solution satisfies $\mathbf{R}\mathbf{w}_\star=\mathbf{p}$. Set $\mathbf{v}(n)=\mathbf{w}(n)-\mathbf{w}_\star$ and substitute:

$$
\begin{aligned}
\mathbf{v}(n+1)
&=\mathbf{v}(n)+\mu\bigl(\mathbf{p}-\mathbf{R}(\mathbf{v}(n)+\mathbf{w}_\star)\bigr)\\
&=\mathbf{v}(n)-\mu\mathbf{R}\mathbf{v}(n)\\
&=(\mathbf{I}-\mu\mathbf{R})\mathbf{v}(n)
\end{aligned}
$$

As in the Wiener-filter chapter, $\mathbf{R}$ is symmetric positive definite, so $\mathbf{R}=\mathbf{Q}\boldsymbol{\Lambda}\mathbf{Q}^{\mathsf T}$ from its eigenvectors and eigenvalues. The same change of coordinates as in the Wiener filter, $\hat{\mathbf{v}}=\mathbf{Q}^{\mathsf T}\mathbf{v}$, removes the coupled multivariate recurrence. $\mathbf{Q}$ is orthogonal, so lengths are unchanged. Multiply on the left by $\mathbf{Q}^{\mathsf T}$:

$$
\hat{\mathbf{v}}(n+1)=(\mathbf{I}-\mu\boldsymbol{\Lambda})\hat{\mathbf{v}}(n)
$$

$\boldsymbol{\Lambda}$ is diagonal, and direction $i$ recurs on its own:

$$
\hat{v}_i(n+1)=(1-\mu\lambda_i)\,\hat{v}_i(n)
$$

For the error to converge, the absolute value of the multiplier must be less than 1:

$$
|1-\mu\lambda_i|<1
$$

When $\lambda_i>0$, this is $0<\mu\lambda_i<2$. Every eigenvalue has to satisfy it, so $0<\mu<2/\lambda_{\max}$. The $\lambda_{\min}$ term is then multiplied by $1-\mu\lambda_{\min}$ at every iteration, and it converges the slowest. The closer the largest and smallest eigenvalues are, the more evenly the directions converge under one shared step size. That fact is the theoretical basis for some of the optimizations used in production.

A two-dimensional example. Take the autocorrelation

$$
\mathbf{R}=\begin{bmatrix}4&2 \cr 2&4\end{bmatrix}
$$

The eigenvalues are

$$
\begin{aligned}
\mathbf{R}\begin{bmatrix}1 \cr 1\end{bmatrix}
&=\begin{bmatrix}6 \cr 6\end{bmatrix}
=6\begin{bmatrix}1 \cr 1\end{bmatrix}\\
\mathbf{R}\begin{bmatrix}1 \cr -1\end{bmatrix}
&=\begin{bmatrix}2 \cr -2\end{bmatrix}
=2\begin{bmatrix}1 \cr -1\end{bmatrix}
\end{aligned}
$$

so $\lambda_{\max}=6$, $\lambda_{\min}=2$, and the step size must satisfy $0<\mu<2/6=1/3$.

First take a legal step size, $\mu=1/6$. If the error lies along $\lambda=6$, with $\mathbf{v}=[1,\,1]^{\mathsf T}$:

$$
\mathbf{v}(1)
=\begin{bmatrix}1 \cr 1\end{bmatrix}-\frac{1}{6}\begin{bmatrix}6 \cr 6\end{bmatrix}
=\begin{bmatrix}0 \cr 0\end{bmatrix}
$$

The multiplier is $1-\mu\lambda_{\max}=1-1=0$, so this direction reaches 0 in one iteration. If the error lies along $\lambda=2$, with $\mathbf{v}=[1,\,-1]^{\mathsf T}$:

$$
\mathbf{v}(1)
=\begin{bmatrix}1 \cr -1\end{bmatrix}-\frac{1}{6}\begin{bmatrix}2 \cr -2\end{bmatrix}
=\begin{bmatrix}2/3 \cr -2/3\end{bmatrix}
$$

The multiplier is $1-(1/6)\cdot 2=2/3$, so only one third is removed.

Now take a step size past the limit, $\mu=1>1/3$:

$$
\mathbf{v}(1)
=\begin{bmatrix}1 \cr 1\end{bmatrix}-1\cdot\begin{bmatrix}6 \cr 6\end{bmatrix}
=\begin{bmatrix}-5 \cr -5\end{bmatrix}
$$

The multiplier is $1-6=-5$. Its absolute value is greater than 1, the error is amplified, and the iteration cannot converge.

<a id="note-2"></a>
### 4.2 The instantaneous gradient is an unbiased estimate of the true gradient

The true gradient is

$$
\frac{\partial J}{\partial\mathbf{w}}=-2\mathbf{p}+2\mathbf{R}\mathbf{w}=-2(\mathbf{p}-\mathbf{R}\mathbf{w})
$$

LMS replaces the expectations by the current sample, $\hat{\mathbf{p}}(n)=d(n)\mathbf{x}(n)$ and $\hat{\mathbf{R}}(n)=\mathbf{x}(n)\mathbf{x}^{\mathsf T}(n)$. That gives

$$
e(n)\mathbf{x}(n)
=\bigl(d(n)-\mathbf{w}^{\mathsf T}\mathbf{x}(n)\bigr)\mathbf{x}(n)
=d(n)\mathbf{x}(n)-\mathbf{x}(n)\mathbf{x}^{\mathsf T}(n)\mathbf{w}
$$

The corresponding instantaneous gradient is $-2e(n)\mathbf{x}(n)$. If the optimal coefficients are a fixed deterministic value, they come out of the expectation:

$$
\begin{aligned}
E[e(n)\mathbf{x}(n)]
&=E[d(n)\mathbf{x}(n)]-E[\mathbf{x}(n)\mathbf{x}^{\mathsf T}(n)]\mathbf{w}\\
&=\mathbf{p}-\mathbf{R}\mathbf{w}
\end{aligned}
$$

and therefore

$$
E[-2e(n)\mathbf{x}(n)]=-2(\mathbf{p}-\mathbf{R}\mathbf{w})=\frac{\partial J}{\partial\mathbf{w}}
$$

The expectation of the instantaneous gradient equals the true gradient, so it is an unbiased estimate of it.

The derivation assumes the optimal coefficients are fixed and completely independent of the reference, the error, and the other signals. Once the filter is running, the coefficients are computed from past samples, and those samples are still sitting in the delay line. The current taps and the coefficients are not independent, and that brings in an extra error.

<a id="note-3"></a>
### 4.3 The path from the loudspeaker to the cancellation point

The derivation so far comes from the Wiener filter and treats the filtered signal itself as the cancelling signal. That is valid for a transfer-function measurement, or for AEC, because neither of those has to play sound. A real ANC system plays the cancelling sound through a loudspeaker, so the path from the loudspeaker to the cancellation point has to be put into the model. That is what [Filtered-x LMS](Filtered-x-LMS) does.

---

Previous: [Wiener Filter](Wiener-Filter) · Next: [Filtered-x LMS](Filtered-x-LMS) · [中文](LMS) · [Home](Home)
