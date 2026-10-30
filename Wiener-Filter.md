# Wiener Filter

[中文](维纳滤波) · [Home](Home)

Next: [LMS](LMS-Algorithm)

## Contents

- [1. Signal model](#model)
- [2. Worked example](#example)
- [3. Simulation](#simulation)
  - [3.1 Code and the formulas it implements](#simulation-api)
  - [3.2 Simulation setup](#simulation-design)
  - [3.3 Simulation results](#simulation-results)
- [4. Notes](#notes)
  - [4.1 Pitfall when synthesizing harmonics](#note-1)
  - [4.2 Eigenvalues and the condition number](#note-2)
  - [4.3 Why production ANC does not use this as the core](#note-3)

Active noise control is already a mature technology in headphones, and lately it is getting attention again in vehicles. Mainstream feedforward cancellation learns the linear path from the reference point to the target point, which is an FIR filter. Pass the reference through that FIR to map the noise at the target, play the inverted waveform from the loudspeaker, and cancel the sound pressure there. The FIR coefficients that are optimal in the mean-square sense are the Wiener solution.

The derivations below follow my own simplified reading. They may not be fully rigorous.

<a id="model"></a>
## 1. Signal model

$x(n)$ is the signal at the reference point, and $d(n)$ is the primary noise at the target. The reference component at the target may use the current sample and the previous $M-1$ samples:

$$
\hat{d}(n)=\sum_{k=0}^{M-1} w_k\, x(n-k)=\mathbf{w}^{\mathsf T}\mathbf{x}(n)
$$

$$
\mathbf{w}=\begin{bmatrix}w_0&w_1&\cdots&w_{M-1}\end{bmatrix}^{\mathsf T},\qquad
\mathbf{x}(n)=\begin{bmatrix}x(n)&x(n-1)&\cdots&x(n-M+1)\end{bmatrix}^{\mathsf T}
$$

The prediction error is

$$
e(n)=d(n)-\hat{d}(n)
$$

The cost is the mean-square error:

$$
J(\mathbf{w})=E\!\left[e^2(n)\right]=E\!\left[\bigl(d(n)-\mathbf{w}^{\mathsf T}\mathbf{x}(n)\bigr)^2\right]
$$

Expand the square with the expectation:

$$
\begin{aligned}
J(\mathbf{w})
&=E[d^2(n)]-2\mathbf{w}^{\mathsf T}E[\mathbf{x}(n)d(n)]+\mathbf{w}^{\mathsf T}E[\mathbf{x}(n)\mathbf{x}^{\mathsf T}(n)]\mathbf{w}\\
&=\sigma_d^2-2\mathbf{w}^{\mathsf T}\mathbf{p}+\mathbf{w}^{\mathsf T}\mathbf{R}\mathbf{w}
\end{aligned}
$$

where

$$
\sigma_d^2=E[d^2(n)]
$$

$$
\mathbf{R}=E[\mathbf{x}(n)\mathbf{x}^{\mathsf T}(n)],\qquad
R_{ij}=r_{xx}(i-j)=E[x(n-i)x(n-j)]
$$

$$
\mathbf{p}=E[\mathbf{x}(n)d(n)],\qquad
p_i=r_{dx}(i)=E[d(n)x(n-i)]
$$

$\mathbf{R}$ is a symmetric Toeplitz matrix. As long as the reference taps are not linearly dependent, $\mathbf{R}$ is positive definite and the quadratic has a unique minimum.

Two matrix-derivative identities:

$$
\frac{\partial}{\partial\mathbf{w}}(\mathbf{w}^{\mathsf T}\mathbf{a})=\mathbf{a}
$$

$$
\frac{\partial}{\partial\mathbf{w}}(\mathbf{w}^{\mathsf T}\mathbf{A}\mathbf{w})=(\mathbf{A}+\mathbf{A}^{\mathsf T})\mathbf{w}
$$

When $\mathbf{A}$ is symmetric, the right-hand side of the second identity is $2\mathbf{A}\mathbf{w}$. $\sigma_d^2$ does not depend on $\mathbf{w}$, so its derivative is zero, and $\mathbf{R}$ is symmetric. Therefore

$$
\begin{aligned}
\frac{\partial J}{\partial\mathbf{w}}
&=-2\frac{\partial}{\partial\mathbf{w}}(\mathbf{w}^{\mathsf T}\mathbf{p})+\frac{\partial}{\partial\mathbf{w}}(\mathbf{w}^{\mathsf T}\mathbf{R}\mathbf{w})\\
&=-2\mathbf{p}+2\mathbf{R}\mathbf{w}
\end{aligned}
$$

Set the gradient to zero and the Wiener–Hopf equation appears:

$$
\mathbf{R}\mathbf{w}_\star=\mathbf{p}\qquad\text{that is}\qquad\mathbf{w}_\star=\mathbf{R}^{-1}\mathbf{p}
$$

Substitute $\mathbf{w}_\star$ back into the cost. From $\mathbf{R}\mathbf{w}_\star=\mathbf{p}$ it follows that $\mathbf{w}_\star^{\mathsf T}\mathbf{R}\mathbf{w}_\star=\mathbf{w}_\star^{\mathsf T}\mathbf{p}$, so

$$
\begin{aligned}
J_{\min}
&=J(\mathbf{w}_\star)\\
&=\sigma_d^2-2\mathbf{w}_\star^{\mathsf T}\mathbf{p}+\mathbf{w}_\star^{\mathsf T}\mathbf{R}\mathbf{w}_\star\\
&=\sigma_d^2-\mathbf{w}_\star^{\mathsf T}\mathbf{p}\\
&=\sigma_d^2-\mathbf{p}^{\mathsf T}\mathbf{R}^{-1}\mathbf{p}
\end{aligned}
$$

Up to here the expressions use statistics, and they still have to be turned into calculations on a signal sequence. $E[x(n)]$ is the ensemble average of time $n$ over every possible realization. Computing it means averaging many independent observations of that same instant. We are not Doctor Strange; we cannot watch infinitely many parallel timelines. At this instant we only observe the signal once, which is not enough to form that average.

If the signal is wide-sense stationary and ergodic, the expectation does not change with $n$. The mean ergodic theorem then replaces the ensemble average by a time average along this one record:

$$
E[x]=\lim_{N\to\infty}\frac{1}{N}\sum_{n=0}^{N-1}x(n)
$$

What $\mathbf{R}$ and $\mathbf{p}$ average are the products $d^2(n)$, $x(n)x(n-k)$, and $d(n)x(n-k)$. Correlation ergodicity applies the mean ergodic theorem to those product processes:

$$
\begin{aligned}
\sigma_d^2
&=\lim_{N\to\infty}\frac{1}{N}\sum_{n=0}^{N-1}d^2(n)\\
r_{xx}(k)
&=\lim_{N\to\infty}\frac{1}{N}\sum_{n=k}^{N-1}x(n)x(n-k)\\
r_{dx}(k)
&=\lim_{N\to\infty}\frac{1}{N}\sum_{n=k}^{N-1}d(n)x(n-k)
\end{aligned}
$$

The sum starts at $n=k$ so that $x(n-k)$ still lies inside the record. As $N\to\infty$, the $k$ samples that are left out do not affect the leading $1/N$. Therefore

$$
R_{ij}=r_{xx}(i-j),\qquad p_i=r_{dx}(i)
$$

both become quantities that can be computed on the same sequence. For a finite record, replace the limit by a finite average and the statistical formulas land on the time series. The instants that enter the average run from $n=M-1$ to $n=N-1$. Every row then uses a full set of $M$ samples that already exist, and the zeros that would pad the start of the sequence stay out. The number of samples is

$$
L=N-M+1
$$

Stack the desired samples and the reference vectors at those instants into matrices:

$$
\mathbf{d}=\begin{bmatrix}d(M-1) \cr d(M) \cr \vdots \cr d(N-1)\end{bmatrix},\qquad
\mathbf{X}=\begin{bmatrix}
\mathbf{x}^{\mathsf T}(M-1) \cr 
\mathbf{x}^{\mathsf T}(M) \cr 
\vdots \cr 
\mathbf{x}^{\mathsf T}(N-1)
\end{bmatrix}
$$

$\mathbf{X}$ is $L\times M$ and $\mathbf{d}$ is $L\times 1$. The finite-length cost is

$$
J_N(\mathbf{w})=\frac{1}{L}\|\mathbf{d}-\mathbf{X}\mathbf{w}\|^2
=\frac{1}{L}(\mathbf{d}-\mathbf{X}\mathbf{w})^{\mathsf T}(\mathbf{d}-\mathbf{X}\mathbf{w})
$$

Expanded, it is the same quadratic as the statistical one, with expectations replaced by sample averages:

$$
J_N(\mathbf{w})=\widehat{\sigma}_d^2-2\mathbf{w}^{\mathsf T}\hat{\mathbf{p}}+\mathbf{w}^{\mathsf T}\hat{\mathbf{R}}\mathbf{w}
$$

$$
\hat{\mathbf{R}}=\frac{1}{L}\mathbf{X}^{\mathsf T}\mathbf{X},\qquad
\hat{\mathbf{p}}=\frac{1}{L}\mathbf{X}^{\mathsf T}\mathbf{d},\qquad
\widehat{\sigma}_d^2=\frac{1}{L}\mathbf{d}^{\mathsf T}\mathbf{d}
$$

Differentiate with respect to $\mathbf{w}$ and set the gradient to zero. It is still the Wiener–Hopf equation

$$
\hat{\mathbf{R}}\mathbf{w}_\star=\hat{\mathbf{p}}\qquad\text{that is}\qquad\mathbf{w}_\star=\hat{\mathbf{R}}^{-1}\hat{\mathbf{p}}
$$

Substitute back into the cost:

$$
J_{\min}=\widehat{\sigma}_d^2-\hat{\mathbf{p}}^{\mathsf T}\hat{\mathbf{R}}^{-1}\hat{\mathbf{p}}
$$

<a id="example"></a>
## 2. Worked example

Take a length-2 filter

$$
\hat{d}(n)=w_0 x(n)+w_1 x(n-1)
$$

The reference and the target are the 4-point sequences

$$
\begin{aligned}
x(n)&: 1,\;1,\;1,\;-1\\
d(n)&: 0,\;1,\;0,\;0
\end{aligned}
\qquad n=0,1,2,3
$$

Use $L=3$ samples for the correlations. Do not pad with zeros. Start from a full tap vector at $n=1$ and stop at $n=3$. The filter length is $M=2$, which fixes the size of the autocorrelation matrix:

$$
\begin{aligned}
E[x^2(n)]
&=\frac{x(1)^2+x(2)^2+x(3)^2}{3}
=\frac{1^2+1^2+(-1)^2}{3}
=\frac{1+1+1}{3}=1\\
E[x^2(n-1)]
&=\frac{1+1+1}{3}=1\\
E[x(n)x(n-1)]
&=\frac{1+1+(-1)}{3}=\frac{1}{3}\\
E[d(n)x(n)]
&=\frac{d(1)x(1)+d(2)x(2)+d(3)x(3)}{3}
=\frac{1\cdot 1+0\cdot 1+0\cdot(-1)}{3}
=\frac{1}{3}\\
E[d(n)x(n-1)]
&=\frac{1+0+0}{3}=\frac{1}{3}\\
\sigma_d^2
&=\frac{d(1)^2+d(2)^2+d(3)^2}{3}
=\frac{1^2+0^2+0^2}{3}
=\frac{1}{3}
\end{aligned}
$$

So

$$
\mathbf{R}=\begin{bmatrix}1&1/3 \cr 1/3&1\end{bmatrix},\qquad
\mathbf{p}=\begin{bmatrix}1/3 \cr 1/3\end{bmatrix}
$$

Apply the Wiener–Hopf equation above, $\mathbf{w}_\star=\mathbf{R}^{-1}\mathbf{p}$. Invert first. $\det\mathbf{R}=8/9$,

$$
\mathbf{R}^{-1}=\frac{9}{8}\begin{bmatrix}1&-1/3 \cr -1/3&1\end{bmatrix}
=\begin{bmatrix}9/8&-3/8 \cr -3/8&9/8\end{bmatrix}
$$

$$
\mathbf{w}_\star=\mathbf{R}^{-1}\mathbf{p}
=\begin{bmatrix}9/8&-3/8 \cr -3/8&9/8\end{bmatrix}
\begin{bmatrix}1/3 \cr 1/3\end{bmatrix}
=\begin{bmatrix}1/4 \cr 1/4\end{bmatrix}
$$

The minimum mean-square error uses the substituted expression:

$$
\begin{aligned}
J_{\min}
&=\sigma_d^2-\mathbf{p}^{\mathsf T}\mathbf{R}^{-1}\mathbf{p}\\
&=\frac{1}{3}-\begin{bmatrix}1/3&1/3\end{bmatrix}\begin{bmatrix}1/4 \cr 1/4\end{bmatrix}\\
&=\frac{1}{3}-\frac{1}{6}=\frac{1}{6}
\end{aligned}
$$

<a id="simulation"></a>
## 3. Simulation

Repository: https://github.com/liang-nian/anc.git

<a id="simulation-api"></a>
### 3.1 Code and the formulas it implements

`WienerFirDesign` solves the sequence form of the Wiener–Hopf equation

$$
\hat{R}_{ij}=\frac{1}{L}\sum_{t=M-1}^{N-1}x(t-i)x(t-j),\qquad
\hat{p}_i=\frac{1}{L}\sum_{t=M-1}^{N-1}d(t)\,x(t-i)
$$

where $L=N-M+1$ and the sum starts at `start = M - 1`.

$$
\hat{\mathbf{R}}=\frac{1}{L}\mathbf{X}^{\mathsf T}\mathbf{X},\qquad
\hat{\mathbf{p}}=\frac{1}{L}\mathbf{X}^{\mathsf T}\mathbf{d}
$$

$\hat{\mathbf{R}}$ is symmetric. Only the lower triangle is computed, then copied to the upper triangle.

`CholeskySolve` solves $\hat{\mathbf{R}}\mathbf{w}_\star=\hat{\mathbf{p}}$ without forming $\hat{\mathbf{R}}^{-1}$ explicitly. Factor $\hat{\mathbf{R}}$ into $\mathbf{L}\mathbf{L}^{\mathsf T}$, forward-substitute $\mathbf{L}\mathbf{y}=\hat{\mathbf{p}}$, then back-substitute $\mathbf{L}^{\mathsf T}\mathbf{w}=\mathbf{y}$.

`WienerFirApply` runs the filter:

$$
\hat{d}(n)=\mathbf{w}^{\mathsf T}\mathbf{x}(n)=\sum_{k=0}^{M-1}w_k\, x(n-k)
$$

<a id="simulation-design"></a>
### 3.2 Simulation setup

The sample rate is $f_s=2000\,\mathrm{Hz}$, $N=16000$, the random seed is 7, and the length is $M=12$.

The reference is four orders plus white noise with standard deviation 0.35:

$$
\begin{aligned}
s(n)=&\sin(2\pi\cdot 40\, n/f_s)+0.7\sin(2\pi\cdot 80\, n/f_s)\\
&+0.45\sin(2\pi\cdot 120\, n/f_s)+0.25\sin(2\pi\cdot 160\, n/f_s)\\
x(n)=&s(n)+0.35\,g(n)
\end{aligned}
$$

$g(n)$ is unit-variance Gaussian white noise.

The primary path is a prescribed 12-tap FIR:

$$
\mathbf{h}=[0.90,\,-0.55,\,0.35,\,-0.20,\,0.12,\,-0.08,\,0.05,\,-0.03,\,0.02,\,-0.01,\,0.005,\,-0.002]^{\mathsf T}
$$

The filter output is sent to the target, and what is played is the predicted antiphase signal. The clean target signal $u(n)$ is the part at the target that did not propagate from the reference. Its standard deviation is 0.25, and it is unrelated to the reference:

$$
d(n)=\mathbf{h}(n)*x(n)+u(n)
$$

After a perfect cancellation,

$$
e(n)=d(n)-\hat{d}(n)=u(n)
$$

<a id="simulation-results"></a>
### 3.3 Simulation results

![Reference, target, and cancellation](images/01_signals.png)

Titles and axis labels in the figure are Chinese. The panel titles below are the English equivalents.

**Reference signal.** The black trace is $x=s+0.35\,g$, with amplitude about $\pm 2$. The slow undulation of the orders is still there, with white noise on top.

**Clean target signal.** The teal trace is $u$, the original noise at the target, with none of the component that propagated from the reference. It is white noise of standard deviation 0.25, with amplitude about $\pm 0.6$.

**Target signal.** The purple trace is $d=\mathbf{h}(n)*x(n)+u$. It includes the component that propagated from the reference, and the amplitude reaches about $\pm 1.5$.

**After cancellation, the error lies on the clean target signal.** The purple trace is still the target $d$. The red trace is $e=d-\hat{d}$, the teal dashed trace is $u$, and the two lie on top of each other inside about $\pm 0.6$. The NMSE of $e$ against $u$ is $7.38\times 10^{-4}$.

**Once the orders are cancelled, the remaining spectrum is the clean target signal.** The purple trace has four peaks at 40, 80, 120, and 160 Hz. The highest is about 37 dB. The broadband floor between the peaks is about 13 dB, and it contains the reference white noise after the primary path. The red trace and the teal dashed trace lie on a flat line near 11 dB, and the four peaks are gone. That line near 11 dB is the spectrum of $u$.

<a id="notes"></a>
## 4. Notes

<a id="note-1"></a>
### 4.1 Pitfall when synthesizing harmonics

In a simulation it is almost automatic to synthesize the signal from a few harmonics. When the sample rate is very high, the sample values bunch together, and the harmonic values can even tend toward zero. That makes the matrix inverse ill-conditioned. The simulation above therefore adds some white noise, the same way a beamforming simulation would.

<a id="note-2"></a>
### 4.2 Eigenvalues and the condition number

A very important property of the Wiener filter is the way eigenvalues and the condition number affect the stability of the result. References mention this often, but it stays abstract, because what they give is already the summary in matrix language. Go back to the Wiener–Hopf equation and treat it as a linear system. It then becomes clear why eigenvalues and the condition number have that effect.

The equation is

$$
\mathbf{R}\mathbf{w}=\mathbf{p}
$$

$\mathbf{R}$ is symmetric positive definite. Each eigenvalue $\lambda_i>0$ has an eigenvector $\mathbf{q}_i$ with

$$
\mathbf{R}\mathbf{q}_i=\lambda_i\mathbf{q}_i
$$

Since $\mathbf{R}$ is symmetric positive definite, scale the eigenvectors to unit length. Along $\mathbf{q}_i$, $\mathbf{R}$ only multiplies the vector by $\lambda_i$ and does not rotate it. $\mathbf{q}_i^{\mathsf T}\mathbf{q}_j=1$ when $i=j$, and 0 otherwise. Stack them as columns

$$
\mathbf{Q}=\begin{bmatrix}\mathbf{q}_1&\mathbf{q}_2&\cdots\end{bmatrix}
$$

and $\mathbf{Q}^{\mathsf T}\mathbf{Q}=\mathbf{I}$, so $\mathbf{Q}^{-1}=\mathbf{Q}^{\mathsf T}$. The relation $\mathbf{R}\mathbf{q}_i=\lambda_i\mathbf{q}_i$ in matrix form is $\mathbf{R}\mathbf{Q}=\mathbf{Q}\boldsymbol{\Lambda}$, where the diagonal entries of $\boldsymbol{\Lambda}$ are $\lambda_i$. Multiply on the right by $\mathbf{Q}^{\mathsf T}$:

$$
\mathbf{R}=\mathbf{R}\mathbf{Q}\mathbf{Q}^{\mathsf T}=\mathbf{Q}\boldsymbol{\Lambda}\mathbf{Q}^{\mathsf T}
$$

Substitute back into the original equation:

$$
\mathbf{Q}\boldsymbol{\Lambda}\mathbf{Q}^{\mathsf T}\mathbf{w}=\mathbf{p}
$$

Multiply on the left by $\mathbf{Q}^{\mathsf T}$ and use $\mathbf{Q}^{\mathsf T}\mathbf{Q}=\mathbf{I}$:

$$
\boldsymbol{\Lambda}\mathbf{Q}^{\mathsf T}\mathbf{w}=\mathbf{Q}^{\mathsf T}\mathbf{p}
$$

Write

$$
\hat{\mathbf{w}}=\mathbf{Q}^{\mathsf T}\mathbf{w},\qquad
\hat{\mathbf{p}}=\mathbf{Q}^{\mathsf T}\mathbf{p}
$$

$\hat{w}_i=\mathbf{q}_i^{\mathsf T}\mathbf{w}$. This is the linear projection of $\mathbf{w}$ onto the coordinate system built from the eigenvectors. A linear projection keeps most of the basic properties, so the rest of the argument can stay in that projected space. $\boldsymbol{\Lambda}$ is diagonal, and row $i$ has only one term:

$$
\lambda_i\hat{w}_i=\hat{p}_i\qquad\text{that is}\qquad\hat{w}_i=\frac{\hat{p}_i}{\lambda_i}
$$

One basic conclusion follows. Treat $\hat{p}_i$ as the input and the eigenvalues, which are the system properties, as known constants. The smaller an eigenvalue is, the larger the coefficient error caused by an input error. The two spaces are related by a linear transform and scale in proportion, so the same conclusion holds in the original space.

The condition number is the ratio of the largest eigenvalue to the smallest:

$$
\kappa(\mathbf{R})=\frac{\lambda_{\max}}{\lambda_{\min}}
$$

If only the right-hand side is perturbed, the original equation and the perturbed equation are

$$
\mathbf{R}\mathbf{w}=\mathbf{p},\qquad
\mathbf{R}(\mathbf{w}+\delta\mathbf{w})=\mathbf{p}+\delta\mathbf{p}
$$

Subtract them and $\mathbf{R}\,\delta\mathbf{w}=\delta\mathbf{p}$, so

$$
\delta\mathbf{w}=\mathbf{R}^{-1}\delta\mathbf{p}
$$

Take a vector $\mathbf{v}$ and its projection onto the eigenvector coordinates, $\hat{\mathbf{v}}=\mathbf{Q}^{\mathsf T}\mathbf{v}$. $\mathbf{Q}$ is orthogonal, so lengths are preserved, $\|\hat{\mathbf{v}}\|=\|\mathbf{v}\|$, and $\|\mathbf{R}\mathbf{v}\|=\|\boldsymbol{\Lambda}\hat{\mathbf{v}}\|$. A diagonal matrix multiplies entry by entry:

$$
\|\boldsymbol{\Lambda}\hat{\mathbf{v}}\|^2
=\sum_i(\lambda_i\hat{v}_i)^2
\le\lambda_{\max}^2\sum_i\hat{v}_i^2
=\lambda_{\max}^2\|\mathbf{v}\|^2
$$

so $\|\mathbf{R}\mathbf{v}\|\le\lambda_{\max}\|\mathbf{v}\|$. The eigenvalues of $\mathbf{R}^{-1}$ are $1/\lambda_i$, and the largest is $1/\lambda_{\min}$. The same argument gives

$$
\|\mathbf{R}^{-1}\mathbf{v}\|\le\frac{1}{\lambda_{\min}}\|\mathbf{v}\|
$$

Apply that to $\delta\mathbf{w}$ and $\mathbf{p}$:

$$
\|\delta\mathbf{w}\|
=\|\mathbf{R}^{-1}\delta\mathbf{p}\|
\le\frac{\|\delta\mathbf{p}\|}{\lambda_{\min}}
$$

$$
\|\mathbf{p}\|
=\|\mathbf{R}\mathbf{w}\|
\le\lambda_{\max}\|\mathbf{w}\|
$$

Both sides of the second inequality are positive. Take reciprocals:

$$
\frac{1}{\lambda_{\max}\|\mathbf{w}\|}\le\frac{1}{\|\mathbf{p}\|}
$$

Multiply both sides by the positive number $\lambda_{\max}$:

$$
\frac{1}{\|\mathbf{w}\|}\le\frac{\lambda_{\max}}{\|\mathbf{p}\|}
$$

The relative error in the original space follows:

$$
\begin{aligned}
\frac{\|\delta\mathbf{w}\|}{\|\mathbf{w}\|}
&\le\frac{\|\delta\mathbf{p}\|}{\lambda_{\min}\|\mathbf{w}\|}\\
&\le\frac{\|\delta\mathbf{p}\|}{\lambda_{\min}}\cdot\frac{\lambda_{\max}}{\|\mathbf{p}\|}\\
&=\kappa(\mathbf{R})\frac{\|\delta\mathbf{p}\|}{\|\mathbf{p}\|}
\end{aligned}
$$

The relative size of the error is strongly tied to the condition number.

Here is an extreme two-dimensional system. The condition number is huge, and the coefficients of the two equations differ only by $\frac{1}{1000}$:

$$
\begin{aligned}
\left(10000+\frac{1}{2000}\right)w_0+\left(10000-\frac{1}{2000}\right)w_1&=20000\\
\left(10000-\frac{1}{2000}\right)w_0+\left(10000+\frac{1}{2000}\right)w_1&=20000
\end{aligned}
$$

In matrix form,

$$
\mathbf{R}=\begin{bmatrix}10000+\frac{1}{2000}&10000-\frac{1}{2000} \cr 10000-\frac{1}{2000}&10000+\frac{1}{2000}\end{bmatrix},\qquad
\mathbf{p}=\begin{bmatrix}20000 \cr 20000\end{bmatrix},\qquad
\mathbf{w}=\begin{bmatrix}1 \cr 1\end{bmatrix}
$$

The eigenvalues are

$$
\begin{aligned}
\mathbf{R}\begin{bmatrix}1 \cr 1\end{bmatrix}
&=20000\begin{bmatrix}1 \cr 1\end{bmatrix}\\
\mathbf{R}\begin{bmatrix}1 \cr -1\end{bmatrix}
&=\frac{1}{1000}\begin{bmatrix}1 \cr -1\end{bmatrix}
\end{aligned}
$$

$\lambda_{\max}=20000$, $\lambda_{\min}=1/1000$, and $\kappa(\mathbf{R})=20000/(1/1000)=2\times 10^{7}$.

Now put an error $\delta\mathbf{p}=[1,\,-1]^{\mathsf T}$ on the right-hand side, so the two entries become $20001$ and $19999$. In the 2-norm, $\|\mathbf{p}\|=20000\sqrt{2}$ and $\|\delta\mathbf{p}\|=\sqrt{2}$, so the relative perturbation is $1/20000$, which is $0.005\%$. The new system is

$$
\begin{aligned}
\left(10000+\frac{1}{2000}\right)w_0+\left(10000-\frac{1}{2000}\right)w_1&=20001\\
\left(10000-\frac{1}{2000}\right)w_0+\left(10000+\frac{1}{2000}\right)w_1&=19999
\end{aligned}
$$

Add the two equations, then subtract them:

$$
\begin{aligned}
20000w_0+20000w_1&=20001+19999\\
w_0+w_1&=2\\
\frac{1}{1000}w_0-\frac{1}{1000}w_1&=20001-19999\\
w_0-w_1&=2000
\end{aligned}
$$

The solution is $w_0=1001$, $w_1=-999$, so $\delta\mathbf{w}=[1000,\,-1000]^{\mathsf T}$. $\|\delta\mathbf{w}\|/\|\mathbf{w}\|=1000$, which is exactly $2\times 10^{7}\times(1/20000)$. A relative perturbation of $0.005\%$ on the right-hand side, multiplied by the condition number, moves the solution from $[1,\,1]^{\mathsf T}$ to $[1001,\,-999]^{\mathsf T}$.

<a id="note-3"></a>
### 4.3 Why production ANC does not use this as the core

When the statistics are accurate, the Wiener filter gives the optimal solution directly. A real ANC system almost never chooses it as the core algorithm. Headphones and vehicles both keep latency very tight, and the core algorithm cannot spend much compute. Forming the autocorrelation entries of a Wiener filter is already a lot of inner products, and a matrix solve still follows. The noise path also cannot be computed offline in advance, because the path is not linear and time-invariant. In automotive active noise control, for example, the noise path includes vibration absorbers, the suspension, and similar parts, and the response changes with the operating condition. The core algorithm of ANC therefore has to adapt online.

---

Next: [LMS](LMS-Algorithm) · [中文](维纳滤波) · [Home](Home)
