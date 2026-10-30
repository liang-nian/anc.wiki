# RLS

[中文](RLS) · [Home](Home)

Previous: [Partitioned Frequency-Domain FxLMS](Partitioned-Frequency-Domain-FxLMS) · Next: [Filtered RLS](Filtered-RLS)

## Contents

- [1. Signal model](#model)
- [2. Worked example](#example)
- [3. Simulation](#simulation)
  - [3.1 Code and the formulas it implements](#simulation-api)
  - [3.2 Simulation setup](#simulation-design)
  - [3.3 Simulation results](#simulation-results)
- [4. Notes](#notes)

Dropping the dimension, as [LMS](LMS-Algorithm) does, saves compute and memory, but the statistics the Wiener filter uses are also reduced to first order. Convergence slows down and the residual grows. The natural next step is to keep the second-order statistics. The simplest way is to use the Wiener filter itself, but the Wiener solution is a poor fit for online work, and that is where RLS comes from. The reference is Simon Haykin, *Adaptive Filter Theory*, Prentice Hall.

The derivations below follow my own simplified reading. They may not be fully rigorous.

<a id="model"></a>
## 1. Signal model

**Symbols**

![Symbols](images/rls_sym.png)

The figure is a Chinese glossary. $\lambda$ is the forgetting factor. $d$, $e$, and $y$ are the signal fitted by the loss, the a priori error, and the output after the update. $\mathbf{x}$ and $\mathbf{w}$ are the reference taps and the weights. $\mathbf{R}_n$ and $\mathbf{p}_n$ are the exponentially weighted autocorrelation and cross-correlation. $\mathbf{P}_n$ is $\mathbf{R}_n^{-1}$, started at $\delta\mathbf{I}$. $\mathbf{k}$ is the gain. In the multichannel case, $\mathbf{x}_p$ and $\mathbf{w}_l$ are the delay line of reference $p$ and the weights of loudspeaker $l$, and $\mathbf{P}_l$ and $\mathbf{k}_l$ belong to that loudspeaker. $P$, $L$, and $M$ are the number of references, the number of loudspeakers, and the length of one channel.

An online update first has to solve for the coefficients recursively in time. The blunt way is to resolve the Wiener filter at every new sample. That is what the Wiener-filter simulation actually does, and it has no practical value: the cost is too high. The matrix products here are inner-product sums, and the sum does not have to run over the whole history. A recent sum is enough, which is the classical exponential weighted average. The recursion used below is an exponentially weighted sum.

Start from the mean-square error of the [Wiener filter](Wiener-Filter)

$$
J(\mathbf{w})=E\!\left[\bigl(d(n)-\mathbf{w}^{\mathsf T}\mathbf{x}(n)\bigr)^{2}\right]
$$

When the signals are wide-sense stationary and ergodic, the expectation becomes a time average over one record, divided by the number of samples $K$. The factor $1/K$ does not depend on $\mathbf{w}$. After differentiation it is only a positive constant on the gradient, so the $\mathbf{w}$ that sets the gradient to zero is unchanged, and it can be dropped. After the taps are full, every sample has equal weight, and the same $\mathbf{w}$ is replayed over the whole record:

$$
J_{N}(\mathbf{w})
=\sum_{i=M-1}^{N-1}\bigl(d(i)-\mathbf{w}^{\mathsf T}\mathbf{x}(i)\bigr)^{2}
$$

Online, the record stops at the current sample, so the upper limit becomes $n$. The lower limit is the start of the record, $i=0$, and the samples already sitting in the delay line cover the taps that are not yet full. Equal weights become exponential weights: sample $i$ is multiplied by $\lambda^{n-i}$, with $0<\lambda\le 1$, so older errors weigh less. At $\lambda=1$ every term weighs $1$, and the minimum matches the finite-record loss above.

While the sample count is still small and $\mathbf{R}$ may be singular, add a prior. It is an approximate regularizer. $\mathbf{w}_{-1}=\mathbf{0}$ and $\mathbf{P}_{-1}^{-1}=\delta^{-1}\mathbf{I}$. The prior and the data are both multiplied by $\lambda$ at every sample, so at time $n$ the prior carries $\lambda^{n+1}$. Then

$$
\begin{aligned}
J_n(\mathbf{w})
&=\sum_{i=0}^{n}\lambda^{n-i}\bigl(d(i)-\mathbf{w}^{\mathsf T}\mathbf{x}(i)\bigr)^{2}\\
&\quad+\lambda^{n+1}(\mathbf{w}-\mathbf{w}_{-1})^{\mathsf T}\mathbf{P}_{-1}^{-1}(\mathbf{w}-\mathbf{w}_{-1})\\
&=\sum_{i=0}^{n}\lambda^{n-i}\bigl(d(i)-\mathbf{w}^{\mathsf T}\mathbf{x}(i)\bigr)^{2}\\
&\quad+\lambda^{n+1}\delta^{-1}\mathbf{w}^{\mathsf T}\mathbf{w}
\end{aligned}
$$

A smaller $\delta$ puts more weight on the regularizer, and the prior holds $\mathbf{w}$ down harder. Differentiate this loss in $\mathbf{w}$ again and set the gradient to zero

$$
\mathbf{R}_n\mathbf{w}_n=\mathbf{p}_n
$$

where

$$
\begin{aligned}
\mathbf{R}_n
&=\lambda^{n+1}\delta^{-1}\mathbf{I}
+\sum_{i=0}^{n}\lambda^{n-i}\mathbf{x}(i)\mathbf{x}^{\mathsf T}(i)\\
\mathbf{p}_n
&=\sum_{i=0}^{n}\lambda^{n-i}\mathbf{x}(i)\,d(i)
\end{aligned}
$$

This is the normal equation of the Wiener filter, except that $\mathbf{R}_n$ and $\mathbf{p}_n$ are updated by an exponentially weighted sum

$$
\mathbf{R}_n=\lambda\mathbf{R}_{n-1}+\mathbf{x}(n)\mathbf{x}^{\mathsf T}(n),\qquad
\mathbf{p}_n=\lambda\mathbf{p}_{n-1}+\mathbf{x}(n)\,d(n)
$$

Inverting $\mathbf{R}_n$ at every sample is still $O(M^3)$. Derive the recursion for the inverse directly. Write the covariance $\mathbf{P}_n=\mathbf{R}_n^{-1}$. It is the inverse of the autocorrelation. The name covariance is deliberate: the matching quantity in the Kalman-filter model is called a covariance. The matrix inversion lemma replaces "invert $\mathbf{R}_n$" by "correct the previous $\mathbf{P}_{n-1}$ once".

The autocorrelation at this sample is the old autocorrelation times $\lambda$, plus one outer product

$$
\mathbf{R}_n=\lambda\mathbf{R}_{n-1}+\mathbf{x}(n)\mathbf{x}^{\mathsf T}(n)
$$

The matrix inversion lemma: when $\mathbf{A}$ is invertible and $\mathbf{u}$ is a column of the same length,

$$
\bigl(\mathbf{A}+\mathbf{u}\mathbf{u}^{\mathsf T}\bigr)^{-1}
=\mathbf{A}^{-1}
-\frac{\mathbf{A}^{-1}\mathbf{u}\,\mathbf{u}^{\mathsf T}\mathbf{A}^{-1}}
{1+\mathbf{u}^{\mathsf T}\mathbf{A}^{-1}\mathbf{u}}
$$

Take $\mathbf{A}=\lambda\mathbf{R}_{n-1}$ and $\mathbf{u}=\mathbf{x}(n)$. From $\mathbf{P}_{n-1}=\mathbf{R}_{n-1}^{-1}$ it follows that $\mathbf{A}^{-1}=\lambda^{-1}\mathbf{P}_{n-1}$. Substitute

$$
\mathbf{P}_n
=\lambda^{-1}\mathbf{P}_{n-1}
-\frac{\lambda^{-2}\mathbf{P}_{n-1}\mathbf{x}\,\mathbf{x}^{\mathsf T}\mathbf{P}_{n-1}}
{1+\lambda^{-1}\mathbf{x}^{\mathsf T}\mathbf{P}_{n-1}\mathbf{x}}
$$

Clear the denominator. $1+\lambda^{-1}\mathbf{x}^{\mathsf T}\mathbf{P}_{n-1}\mathbf{x}=(\lambda+\mathbf{x}^{\mathsf T}\mathbf{P}_{n-1}\mathbf{x})/\lambda$, and the $\lambda^{-2}$ in the numerator combines with this $\lambda$ into $\lambda^{-1}$

$$
\mathbf{P}_n
=\lambda^{-1}\mathbf{P}_{n-1}
-\lambda^{-1}
\frac{\mathbf{P}_{n-1}\mathbf{x}\,\mathbf{x}^{\mathsf T}\mathbf{P}_{n-1}}
{\lambda+\mathbf{x}^{\mathsf T}\mathbf{P}_{n-1}\mathbf{x}}
$$

Define the gain as the previous covariance applied to the current regressor, normalized by that denominator

$$
\mathbf{k}(n)
=\frac{\mathbf{P}_{n-1}\mathbf{x}(n)}
{\lambda+\mathbf{x}^{\mathsf T}(n)\mathbf{P}_{n-1}\mathbf{x}(n)}
$$

The recursion for the covariance, which is the inverse, no longer contains $\mathbf{R}_n$

$$
\mathbf{P}_n
=\lambda^{-1}\Bigl(
\mathbf{P}_{n-1}
-\mathbf{k}(n)\,\mathbf{x}^{\mathsf T}(n)\mathbf{P}_{n-1}
\Bigr)
$$

The weights no longer have to solve $\mathbf{R}_n\mathbf{w}_n=\mathbf{p}_n$. They update recursively. This update is worth keeping in view: the [Kalman filter](Kalman-Filter-ANC) later reaches a closely related formula from a different model. The starting points differ, but the two are tightly connected. From $\mathbf{p}_{n-1}=\mathbf{R}_{n-1}\mathbf{w}_{n-1}$ and $\mathbf{p}_n=\lambda\mathbf{p}_{n-1}+\mathbf{x}\,d$

$$
\begin{aligned}
\mathbf{w}_n
&=\mathbf{P}_n\mathbf{p}_n
=\mathbf{P}_n\bigl(\lambda\mathbf{R}_{n-1}\mathbf{w}_{n-1}+\mathbf{x}\,d\bigr)\\
&=\mathbf{P}_n\bigl((\mathbf{R}_n-\mathbf{x}\mathbf{x}^{\mathsf T})\mathbf{w}_{n-1}+\mathbf{x}\,d\bigr)\\
&=\mathbf{w}_{n-1}
+\mathbf{P}_n\mathbf{x}\,\bigl(d-\mathbf{w}_{n-1}^{\mathsf T}\mathbf{x}\bigr)
\end{aligned}
$$

The factor $\mathbf{P}_n\mathbf{x}$ on the right is $\mathbf{k}(n)$. Multiply the expression for $\mathbf{P}_n$ by $\mathbf{x}$

$$
\begin{aligned}
\mathbf{P}_n\mathbf{x}
&=\lambda^{-1}\mathbf{P}_{n-1}\mathbf{x}
-\lambda^{-1}
\frac{\mathbf{P}_{n-1}\mathbf{x}\,(\mathbf{x}^{\mathsf T}\mathbf{P}_{n-1}\mathbf{x})}
{\lambda+\mathbf{x}^{\mathsf T}\mathbf{P}_{n-1}\mathbf{x}}\\
&=\lambda^{-1}\mathbf{P}_{n-1}\mathbf{x}
\left(
1-\frac{\mathbf{x}^{\mathsf T}\mathbf{P}_{n-1}\mathbf{x}}
{\lambda+\mathbf{x}^{\mathsf T}\mathbf{P}_{n-1}\mathbf{x}}
\right)\\
&=\frac{\mathbf{P}_{n-1}\mathbf{x}}
{\lambda+\mathbf{x}^{\mathsf T}\mathbf{P}_{n-1}\mathbf{x}}
=\mathbf{k}(n)
\end{aligned}
$$

The prediction error uses the weights from before the update, $e(n)=d(n)-\mathbf{w}_{n-1}^{\mathsf T}\mathbf{x}(n)$. After the weights move, the output at this sample dots the new weights with the reference

$$
\begin{aligned}
\mathbf{w}_n&=\mathbf{w}_{n-1}+\mathbf{k}(n)\,e(n)\\
y(n)&=\mathbf{w}_n^{\mathsf T}\mathbf{x}(n)
\end{aligned}
$$

With several channels, each loudspeaker has its own $\mathbf{w}$. The quantities are concatenated across reference channels, and inside each segment they are ordered by lag, with the newest sample at the head of the segment.

Delay line of reference $p$

$$
\mathbf{x}_p(n)
=\begin{bmatrix}x_p(n)&x_p(n-1)&\cdots&x_p(n-M+1)\end{bmatrix}^{\mathsf T}
$$

The $P$ references are concatenated in order $0,\ldots,P-1$. An unused reference is filled with $0$. The length is $PM$

$$
\mathbf{x}(n)
=\begin{bmatrix}\mathbf{x}_0(n) \cr \vdots \cr \mathbf{x}_{P-1}(n)\end{bmatrix}
$$

The weights of loudspeaker $l$ use the same indexing. The element in segment $p$, position $m$ inside the segment, is the coefficient of loudspeaker $l$ on reference $p$ at lag $m$, aligned with segment $p$ of $\mathbf{x}$

$$
\mathbf{w}_l
=\begin{bmatrix}\mathbf{w}_{l0} \cr \vdots \cr \mathbf{w}_{l,P-1}\end{bmatrix}
$$

$\mathbf{P}_l=\mathbf{R}_l^{-1}$ for loudspeaker $l$ is $PM\times PM$. It is the inverse of that loudspeaker's autocorrelation. Row $(pM+m)$, column $(rM+k)$ is reference $p$ at lag $m$ against reference $r$ at lag $k$. $\mathbf{P}_l(0)=\delta\mathbf{I}$.

Every loudspeaker shares this one $\mathbf{x}$. The simulation is set up as if the error were measured directly, so the code forms the error from $\mathbf{w}_l$ before the update, and produces the output after the update.

$$
\begin{aligned}
e_l&=d_l-\mathbf{w}_l^{\mathsf T}\mathbf{x}\\
\mathbf{k}_l
&=\frac{\mathbf{P}_l\mathbf{x}}{\lambda+\mathbf{x}^{\mathsf T}\mathbf{P}_l\mathbf{x}}\\
\mathbf{w}_l
&\leftarrow\mathbf{w}_l+\mathbf{k}_l\,e_l\\
\mathbf{P}_l
&\leftarrow\lambda^{-1}\bigl(\mathbf{P}_l-\mathbf{k}_l\mathbf{x}^{\mathsf T}\mathbf{P}_l\bigr)\\
y_l&=\mathbf{w}_l^{\mathsf T}\mathbf{x}
\end{aligned}
$$

This section introduces RLS and does not model a secondary path, so the number of errors equals the number of loudspeakers. The multichannel loss is a sum of the channel losses. In matrix form that is concatenation, so the reference and the other vectors are concatenated directly.

$$
\begin{aligned}
J_n
&=\sum_{l=0}^{L-1}J_{n,l}(\mathbf{w}_l)\\
J_{n,l}(\mathbf{w}_l)
&=\sum_{i=0}^{n}\lambda^{n-i}\bigl(d_l(i)-\mathbf{w}_l^{\mathsf T}\mathbf{x}(i)\bigr)^{2}\\
&\quad+\lambda^{n+1}(\mathbf{w}_l-\mathbf{w}_{l,-1})^{\mathsf T}
\mathbf{P}_{l,-1}^{-1}(\mathbf{w}_l-\mathbf{w}_{l,-1})\\
&=\sum_{i=0}^{n}\lambda^{n-i}\bigl(d_l(i)-\mathbf{w}_l^{\mathsf T}\mathbf{x}(i)\bigr)^{2}\\
&\quad+\lambda^{n+1}\delta^{-1}\mathbf{w}_l^{\mathsf T}\mathbf{w}_l
\end{aligned}
$$

The second line again substitutes $\mathbf{w}_{l,-1}=\mathbf{0}$ and $\mathbf{P}_{l,-1}^{-1}=\delta^{-1}\mathbf{I}$. Term $l$ contains only $\mathbf{w}_l$. Differentiating it and setting the gradient to zero gives that channel's own normal equation $\mathbf{R}_l\mathbf{w}_l=\mathbf{p}_l$.

<a id="example"></a>
## 2. Worked example

Take $P=2$, $L=2$, $M=1$, $\lambda=1$, $\delta=1$. Both weight vectors start at $0$, and both $\mathbf{P}$ start at $\mathbf{I}$. The inputs are the references and the measured $d$ of each channel. The a priori error uses the weights from before the update. After the update, the output is the dot product with the reference.

At sample 0 the reference is $[1,0]^{\mathsf T}$ and the measured vector is $[1,0]^{\mathsf T}$. The tap length is 1, so the regressor is $\mathbf{x}=[1,0]^{\mathsf T}$. Both weight vectors are $0$ before the update, both dot products are $0$, and

$$
e_0=1-0=1,\qquad e_1=0-0=0
$$

$$
\mathbf{P}\mathbf{x}=\begin{bmatrix}1 \cr 0\end{bmatrix},\qquad
\lambda+\mathbf{x}^{\mathsf T}\mathbf{P}\mathbf{x}=2,\qquad
\mathbf{k}=\begin{bmatrix}1/2 \cr 0\end{bmatrix}
$$

Channel 0 adds $\mathbf{k}\,e_0$. Channel 1 has $e_1=0$, so its weights stay put. $\mathbf{P}$ does not look at the error, and the two channels match

$$
\mathbf{w}_0=\begin{bmatrix}1/2 \cr 0\end{bmatrix},\qquad
\mathbf{w}_1=\begin{bmatrix}0 \cr 0\end{bmatrix},\qquad
\mathbf{P}=\begin{bmatrix}1/2&0 \cr 0&1\end{bmatrix}
$$

Dot the updated weights with this reference

$$
y_0=\begin{bmatrix}1/2&0\end{bmatrix}\begin{bmatrix}1 \cr 0\end{bmatrix}=\frac{1}{2},\qquad
y_1=0
$$

At sample 1 the reference is $[0,1]^{\mathsf T}$ and the measured vector is still $[1,0]^{\mathsf T}$. The regressor is $\mathbf{x}=[0,1]^{\mathsf T}$. Channel 0's weights from before the update still dot it to $0$, so the a priori error is still $1$. Channel 1 is still $0$

$$
\mathbf{P}\mathbf{x}=\begin{bmatrix}0 \cr 1\end{bmatrix},\qquad
\lambda+\mathbf{x}^{\mathsf T}\mathbf{P}\mathbf{x}=2,\qquad
\mathbf{k}=\begin{bmatrix}0 \cr 1/2\end{bmatrix}
$$

$$
\mathbf{w}_0=\begin{bmatrix}1/2 \cr 0\end{bmatrix}+\begin{bmatrix}0 \cr 1/2\end{bmatrix}
=\begin{bmatrix}1/2 \cr 1/2\end{bmatrix},\qquad
\mathbf{w}_1=\begin{bmatrix}0 \cr 0\end{bmatrix}
$$

$$
y_0=\begin{bmatrix}1/2&1/2\end{bmatrix}\begin{bmatrix}0 \cr 1\end{bmatrix}=\frac{1}{2},\qquad
y_1=0
$$

Each reference has written one tap of channel 0. Channel 1 measured $0$, so its a priori error is $0$, and neither its coefficients nor its output move.

<a id="simulation"></a>
## 3. Simulation

Repository: https://github.com/liang-nian/anc.git

<a id="simulation-api"></a>
### 3.1 Code and the formulas it implements

`RlsCreate` builds the state from the number of references $P$, the number of loudspeakers $L$, the tap length $M$, the forgetting factor $\lambda$, and the initial scale $\delta$. Here a loudspeaker is an error channel. There is no secondary path. Each channel has a weight vector of length $PM$ and its own $\mathbf{P}_l$ of size $PM\times PM$, started at $\delta\mathbf{I}$. Weights are stored at index $(lP+p)M+k$, and $k=0$ is the current tap.

`RlsCore` is called once per sample. Inside, four steps run in order: advance the references, form the output and the a priori error from the weights before the update, compute the gain and change the weights, then change $\mathbf{P}$.

Push each reference into its delay line and concatenate them into the $\mathbf{x}$ of section 1

$$
\mathbf{x}
=\begin{bmatrix}\mathbf{x}_0 \cr \vdots \cr \mathbf{x}_{P-1}\end{bmatrix},\qquad
\mathbf{x}_p
=\begin{bmatrix}x_p(n)&\cdots&x_p(n-M+1)\end{bmatrix}^{\mathsf T}
$$

Each error channel dots its own $\mathbf{w}_l$, from before the update, with $\mathbf{x}$. That product is the returned $y_l$, and it is subtracted from the target to form the a priori error

$$
y_l=\mathbf{w}_l^{\mathsf T}\mathbf{x},\qquad
e_l=d_l-y_l
$$

The value returned here is the dot product from before the update. The second product in section 1, $y_l=\mathbf{w}_l^{\mathsf T}\mathbf{x}$ after the update, is not returned separately.

The gain and the weights follow section 1

$$
\mathbf{k}_l
=\frac{\mathbf{P}_l\mathbf{x}}{\lambda+\mathbf{x}^{\mathsf T}\mathbf{P}_l\mathbf{x}},\qquad
\mathbf{w}_l
\leftarrow\mathbf{w}_l+\mathbf{k}_l\,e_l
$$

The code first forms $\mathbf{P}_l\mathbf{x}$, divides by the denominator to get $\mathbf{k}_l$, and adds that to $\mathbf{w}_l$ immediately.

The covariance follows the same section

$$
\mathbf{P}_l
\leftarrow\lambda^{-1}\bigl(\mathbf{P}_l-\mathbf{k}_l\mathbf{x}^{\mathsf T}\mathbf{P}_l\bigr)
$$

The implementation is written as $\lambda^{-1}\bigl(\mathbf{P}_l-(\mathbf{P}_l\mathbf{x})(\mathbf{P}_l\mathbf{x})^{\mathsf T}/(\lambda+\mathbf{x}^{\mathsf T}\mathbf{P}_l\mathbf{x})\bigr)$, which is the same formula. The channels do not mix their $\mathbf{w}_l$ or $\mathbf{P}_l$.

`RlsCopyWeights` copies the coefficients in the order error, reference, tap. Tap index 0 is the current sample.

<a id="simulation-design"></a>
### 3.2 Simulation setup

The sample rate is $f_s=2000\,\mathrm{Hz}$, $N_{\mathrm{sim}}=16000$, and the random seed is 7. $P=2$, $L=2$, $M=8$. $\lambda=1$, $\delta=1$.

Both references are the four orders at 40, 80, 120, and 160 Hz. Channel 0 has amplitudes 1, 0.7, 0.45, 0.25. Channel 1 has amplitudes 0.75, 0.55, 0.30, 0.20, with the phase offset by 0.6. Each channel also gets white noise of standard deviation 0.35. The two clean target signals are independent, both with standard deviation 0.25.

There is no secondary path. The primary paths are the coefficients the filters should converge to. The four FIRs are

$$
\begin{aligned}
\mathbf{b}_{00}&=\begin{bmatrix}0.9&-0.55&0.35&-0.2&0.12&-0.06&0.03&-0.01\end{bmatrix}^{\mathsf T}\\
\mathbf{b}_{01}&=\begin{bmatrix}0.4&0.22&-0.12&0.06&-0.03&0.01&0&0\end{bmatrix}^{\mathsf T}\\
\mathbf{b}_{10}&=\begin{bmatrix}0.25&-0.18&0.10&-0.05&0.02&0&0&0\end{bmatrix}^{\mathsf T}\\
\mathbf{b}_{11}&=\begin{bmatrix}0.8&-0.30&0.16&-0.08&0.04&-0.02&0.01&0\end{bmatrix}^{\mathsf T}
\end{aligned}
$$

The target signal is the references passed through the matching primary paths and added, plus the clean target signal.

<a id="simulation-results"></a>
### 3.3 Simulation results

![09 Multichannel RLS](images/09_rls.png)

Waveforms are the last $150\,\mathrm{ms}$ of the record. Power curves are the error power over the whole $8\,\mathrm{s}$, after a $0.2\,\mathrm{s}$ moving average. Spectra use the last $4\,\mathrm{s}$. Error NMSE uses the last $2\,\mathrm{s}$. Coefficients are the values at the end of the run, compared with the primary paths.

**Two reference signals.** The black trace is channel 0, about $-2.4$ to $3$. The blue trace is channel 1, about $-1.7$ to $2.4$. The order fluctuation is still there, with each channel's white noise on top.

**Two clean target signals.** Both are white noise of standard deviation 0.25. This stretch is about $-0.9$ to $0.7$.

**Two target signals.** Channel 0 is about $-3.4$ to $3$, and channel 1 is about $-1.8$ to $1.7$. Each is the two references after their own primary paths, plus the clean target signal.

**Two error-power curves move toward the clean target.** The red and yellow traces quickly sit on the teal dashed line near $-12.1\,\mathrm{dB}$, then jitter around it. The dashed line is the average power of the two clean target signals.

**After convergence, the error on channel 0 sits on the clean target.** The purple trace is still the target signal of channel 0. The red trace is the residual after cancellation, and the teal dashed trace is the clean target signal. The two overlap around $-0.9$ to $0.7$. Over the last $2\,\mathrm{s}$, the NMSE of channel 0 against the clean target signal is $1.20\times 10^{-3}$, and channel 1 is $1.59\times 10^{-3}$.

**After the orders on channel 0 are cancelled, the spectrum that remains is the clean target.** The purple trace has four peaks at 40, 80, 120, and 160 Hz. The red trace and the teal dashed trace lie on one flat line, and the four peaks are gone.

**Four filters converge to the primary paths.** Dots are the primary paths and crosses are the estimates. All four FIRs land on the dots. The coefficient NMSE is $4.37\times 10^{-4}$.

**Converged coefficients minus the primary paths.** Every tap stays inside $\pm 0.01$.

<a id="notes"></a>
## 4. Notes

The earlier discussion of the Wiener solution mentioned that the constraints are easy to see from the equations, but the derivation itself was still done with matrices. This note switches to the equations and works a small example.

The Wiener–Hopf equation is a linear system. Expand it in the simplest two dimensions. Write the entries of $\mathbf{R}$ as $r_{00}$, $r_{01}$, and so on, the entries of $\mathbf{w}$ as $w_0$, $w_1$, and the entries of $\mathbf{p}$ as $p_0$, $p_1$

$$
\begin{bmatrix}
r_{00}&r_{01} \cr 
r_{10}&r_{11}
\end{bmatrix}
\begin{bmatrix}w_0 \cr w_1\end{bmatrix}
=
\begin{bmatrix}p_0 \cr p_1\end{bmatrix}
$$

$$
\begin{cases}
r_{00}w_0+r_{01}w_1=p_0\\
r_{10}w_0+r_{11}w_1=p_1
\end{cases}
$$

This autocorrelation is full rank, and that makes the picture clear: a linear system has one valid solution only when the coefficients of the variables allow it. The Wiener–Hopf discussion already said that a poorly conditioned autocorrelation cannot produce the optimal solution. The simplest ill conditioning is rank deficiency, a row of variable coefficients that is all zero

$$
\begin{bmatrix}
r_{00}&0 \cr 
0&0
\end{bmatrix}
\begin{bmatrix}w_0 \cr w_1\end{bmatrix}
=
\begin{bmatrix}p_0 \cr 0\end{bmatrix}
$$

$$
\begin{cases}
r_{00}w_0=p_0\\
0=0
\end{cases}
$$

Every coefficient on the second row is 0. Symmetry also pulls $r_{01}$ and $r_{11}$ to 0, and a solution then requires $p_1=0$ as well. $w_0=p_0/r_{00}$, while $w_1$ may take any value. "Any value" means there is no unique solution. In the optimization model that is the same as having no solution. The cost surface shows it. The surface is

$$
J=\mathbf{w}^{\mathsf T}\mathbf{R}\mathbf{w}-2\mathbf{p}^{\mathsf T}\mathbf{w}
$$

The gradient is $2(\mathbf{R}\mathbf{w}-\mathbf{p})$, and setting it to 0 is the system above. The full-rank case takes $r_{00}=2$, $r_{01}=r_{10}=1$, $r_{11}=2$, $p_0=p_1=1$, and the unique solution is $w_0=w_1=1/3$. The rank-deficient case takes $r_{00}=2$, every other correlation 0, $p_0=1$, $p_1=0$, so $w_0=1/2$ and $w_1$ is free.

![Full-rank and rank-deficient gradient surfaces](images/rls_wh_surf.png)

**Full rank.** The bowl has one bottom. The red point is the single solution where the gradient is 0.

**Rank deficient.** Along $w_1$ there is a trough, and the bottom of the trough is at $w_0=1/2$. Every point on the trough has gradient 0, so the optimum is not locked down.

What does that mean? If the matrix is ill conditioned, some filter coefficients can in theory drift without bound, even to infinity, and still not produce a meaningful solution. The autocorrelation decides whether a solution exists. The cross-correlation decides the value of that solution. As long as the autocorrelation is not ill conditioned, the equation has a solution for any cross-correlation. If the cross-correlation is computed from unrelated noise, the coefficients the adaptive filter converges to lose their meaning.

---

Previous: [Partitioned Frequency-Domain FxLMS](Partitioned-Frequency-Domain-FxLMS) · Next: [Filtered RLS](Filtered-RLS) · [中文](RLS) · [Home](Home)
