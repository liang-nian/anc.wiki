# Kalman-filter active noise control

[中文](卡尔曼滤波) · [Home](Home)

Previous: [Fast-Array RLS](Fast-Array-RLS) · Next: [Fast-Array Kalman](Fast-Array-Kalman)

## Contents

- [1. The Kalman filter](#kalman)
- [2. Signal model](#model)
- [3. Worked example](#example)
- [4. Simulation](#simulation)
  - [4.1 Code and the formulas it implements](#simulation-api)
  - [4.2 Simulation setup](#simulation-design)
  - [4.3 Simulation results](#simulation-results)
- [5. Notes](#notes)
  - [5.1 Forgetting factor $\lambda$, $0<\lambda\le 1$](#note-1)
  - [5.2 Initial value $\delta$](#note-2)
  - [5.3 Measurement-noise variance $R$](#note-3)
  - [5.4 Relation to RLS](#note-4)

[LMS](LMS-Algorithm) and [RLS](RLS-Algorithm) are common ANC solutions, but other algorithms can be used the same way, including lattice filters and the Kalman filter. Treat the coefficients of the optimal control filter as the state to be estimated, and estimate them with a Kalman filter. This chapter follows the covariance recursion in R. Fraanje, A. H. Sayed, M. Verhaegen, and N. J. Doelman, *A fast-array Kalman filter solution to active noise control*, *International Journal of Adaptive Control and Signal Processing*, 2005, 19(2–3): 125–152. The plant is still feedforward: a reference sensor picks up the reference, the algorithm drives the loudspeakers, the loudspeakers pass through the secondary path to the error sensor, and that signal is subtracted from the target.

The derivations below follow my own simplified reading. They may not be fully rigorous.

<a id="kalman"></a>
## 1. The Kalman filter

**Symbols**

![Symbols](images/kfanc_sym.png)

The figure is a Chinese glossary of the symbols used below.

The Kalman filter does not look at the problem the way the [Wiener filter](Wiener-Filter) does. It starts from a system. A system has an input, a state, and an output. The input changes the state, and the output comes from observing the state together with a feedthrough of the input. That modeling choice has many forms and is used in a wide range of fields. Only the form used for ANC below is written out here.

The state $\mathbf{x}(n)$ is $N\times 1$. The state equation records how the state is updated. It steps forward linearly, with process noise $\mathbf{w}(n)$

$$
\mathbf{x}(n+1)=\mathbf{A}(n)\mathbf{x}(n)+\mathbf{B}(n)\mathbf{u}(n)+\mathbf{w}(n)
$$

$\mathbf{A}(n)$ is the $N\times N$ state-transition matrix. $\mathbf{u}(n)$ is a known input, of size $m\times 1$. $\mathbf{B}(n)$ is $N\times m$ and maps that known input into the state. $\mathbf{w}(n)$ is $N\times 1$, white, with mean $0$. Its covariance $\mathbf{Q}(n)$ is $N\times N$

$$
\mathrm{E}[\mathbf{w}(n)]=\mathbf{0},\qquad
\mathrm{E}[\mathbf{w}(n)\mathbf{w}^{\mathsf T}(n)]=\mathbf{Q}(n)
$$

The observation in this chapter is a scalar $z(n)$. The observation vector $\mathbf{c}(n)$ is $N\times 1$. The known input can also enter the observation without passing through the state. That term is the feedthrough, with coefficient $\mathbf{d}(n)$ of size $m\times 1$. The measurement noise $v(n)$ is a scalar, with variance $R>0$

$$
z(n)=\mathbf{c}^{\mathsf T}(n)\mathbf{x}(n)+\mathbf{d}^{\mathsf T}(n)\mathbf{u}(n)+v(n)
$$

$$
\mathrm{E}[v(n)]=0,\qquad
\mathrm{E}[v^{2}(n)]=R,\qquad
\mathrm{E}[\mathbf{w}(n)\,v(n)]=\mathbf{0}
$$

$v(n)$ is also uncorrelated with the state. When the state estimate $\hat{\mathbf{x}}$ has converged to the true state $\mathbf{x}$, the observation produced by this model is $\mathbf{c}^{\mathsf T}\hat{\mathbf{x}}+\mathbf{d}^{\mathsf T}\mathbf{u}$. Subtract it from the actual observation

$$
z-\mathbf{c}^{\mathsf T}\hat{\mathbf{x}}-\mathbf{d}^{\mathsf T}\mathbf{u}
=\mathbf{c}^{\mathsf T}(\mathbf{x}-\hat{\mathbf{x}})+v
=v
$$

Only the measurement noise is left, with variance $R$. Because the measurement noise is uncorrelated with the state, converging the state cannot remove it. That residual is the convergence target of the Kalman-filter model.

Once the model is written down, the state error has to be driven down step by step. The state prediction error and its covariance are

$$
\begin{aligned}
\tilde{\mathbf{x}}(n)&=\mathbf{x}(n)-\hat{\mathbf{x}}(n)\\
\mathbf{P}(n)&=\mathrm{E}\bigl[\tilde{\mathbf{x}}(n)\tilde{\mathbf{x}}^{\mathsf T}(n)\bigr]
\end{aligned}
$$

$\mathbf{P}(n)$ is $N\times N$, symmetric, and positive semidefinite. The initial values are $\hat{\mathbf{x}}(0)$ and $\mathbf{P}(0)$.

The true target state is not known, so this formula cannot be used to compute the error directly. If the target value were available, the whole model would be unnecessary. The Kalman filter instead collects the error from the observation. After $z(n)$ is seen, the quantity to estimate is the state prediction error $\tilde{\mathbf{x}}=\mathbf{x}-\hat{\mathbf{x}}$. Split the observation

$$
\begin{aligned}
z&=\mathbf{c}^{\mathsf T}\mathbf{x}+\mathbf{d}^{\mathsf T}\mathbf{u}+v\\
&=\mathbf{c}^{\mathsf T}\hat{\mathbf{x}}+\mathbf{d}^{\mathsf T}\mathbf{u}+\mathbf{c}^{\mathsf T}\tilde{\mathbf{x}}+v
\end{aligned}
$$

$\mathbf{c}^{\mathsf T}\hat{\mathbf{x}}$ and the feedthrough $\mathbf{d}^{\mathsf T}\mathbf{u}$ are both known. What remains is the prediction error

$$
\varepsilon=z-\mathbf{c}^{\mathsf T}\hat{\mathbf{x}}-\mathbf{d}^{\mathsf T}\mathbf{u}=\mathbf{c}^{\mathsf T}\tilde{\mathbf{x}}+v
$$

Once that error is in hand, the goal is to reduce it. LMS walks the error down by gradient descent. The Kalman filter is more direct: it tries to compensate the error back into the state. $\varepsilon$ is a scalar. A linear estimate of the state prediction error multiplies it by an $N\times 1$ gain, $\widehat{\tilde{\mathbf{x}}}=\mathbf{K}\varepsilon$. Add that correction to the prediction

$$
\hat{\mathbf{x}}(n|n)=\hat{\mathbf{x}}(n)+\mathbf{K}(n)\,\varepsilon(n)
$$

$\mathbf{K}$ is chosen to minimize the mean-square error. Some references derive this step by stepping through a gradient descent, and that reading is awkward. The same optimum comes from setting the matrix gradient to zero. Write the corrected error as $\mathbf{e}=\tilde{\mathbf{x}}-\mathbf{K}\varepsilon$. The mean-square error is

$$
\begin{aligned}
J
&=\mathrm{E}[\mathbf{e}^{\mathsf T}\mathbf{e}]\\
&=\mathrm{E}\bigl[(\tilde{\mathbf{x}}-\mathbf{K}\varepsilon)^{\mathsf T}(\tilde{\mathbf{x}}-\mathbf{K}\varepsilon)\bigr]\\
&=\mathrm{E}[\tilde{\mathbf{x}}^{\mathsf T}\tilde{\mathbf{x}}]
-2\mathbf{K}^{\mathsf T}\mathrm{E}[\tilde{\mathbf{x}}\,\varepsilon]
+\mathrm{E}[\varepsilon^{2}]\,\mathbf{K}^{\mathsf T}\mathbf{K}
\end{aligned}
$$

Differentiate in $\mathbf{K}$ and set the gradient to $0$

$$
\frac{\partial J}{\partial\mathbf{K}}
=-2\mathrm{E}[\tilde{\mathbf{x}}\,\varepsilon]+2\mathrm{E}[\varepsilon^{2}]\,\mathbf{K}
=\mathbf{0}
$$

so

$$
\mathbf{K}=\frac{\mathrm{E}[\tilde{\mathbf{x}}\,\varepsilon]}{\mathrm{E}[\varepsilon^{2}]}
$$

Write $\mathrm{E}[\varepsilon^{2}]$ as $R_e$. Substitute $\varepsilon=\mathbf{c}^{\mathsf T}\tilde{\mathbf{x}}+v$. Since $v$ is uncorrelated with $\tilde{\mathbf{x}}$, $\mathrm{E}[\tilde{\mathbf{x}}\,v]=\mathbf{0}$

$$
\begin{aligned}
\mathrm{E}[\tilde{\mathbf{x}}\,\varepsilon]
&=\mathrm{E}[\tilde{\mathbf{x}}\tilde{\mathbf{x}}^{\mathsf T}]\mathbf{c}
=\mathbf{P}\mathbf{c}\\
R_e&=\mathbf{c}^{\mathsf T}\mathbf{P}\mathbf{c}+R\\
\mathbf{K}&=\frac{\mathbf{P}\mathbf{c}}{R_e}
\end{aligned}
$$

After the current state is updated, the posterior error carries both the state prediction error and the measurement noise

$$
\mathbf{x}(n)-\hat{\mathbf{x}}(n|n)
=(\mathbf{I}-\mathbf{K}\mathbf{c}^{\mathsf T})\tilde{\mathbf{x}}
-\mathbf{K}\,v
$$

$v$ is uncorrelated with $\tilde{\mathbf{x}}$, so the posterior covariance is

$$
\begin{aligned}
\mathbf{P}^{+}
&=(\mathbf{I}-\mathbf{K}\mathbf{c}^{\mathsf T})\mathbf{P}(\mathbf{I}-\mathbf{K}\mathbf{c}^{\mathsf T})^{\mathsf T}
+R\,\mathbf{K}\mathbf{K}^{\mathsf T}\\
&=\mathbf{P}-\mathbf{K}\mathbf{c}^{\mathsf T}\mathbf{P}-\mathbf{P}\mathbf{c}\,\mathbf{K}^{\mathsf T}
+\mathbf{K}(\mathbf{c}^{\mathsf T}\mathbf{P}\mathbf{c}+R)\mathbf{K}^{\mathsf T}
\end{aligned}
$$

The parenthesis is the prediction-error variance $R_e$ from above. $\mathbf{c}^{\mathsf T}\mathbf{P}\mathbf{c}$ is the state uncertainty projected onto the observation direction, and $R$ is the variance of the measurement noise itself. We already have

$$
\mathbf{K}=\frac{\mathbf{P}\mathbf{c}}{R_e}
$$

Substitute it back. $\mathbf{K}\mathbf{c}^{\mathsf T}\mathbf{P}$, $\mathbf{P}\mathbf{c}\,\mathbf{K}^{\mathsf T}$, and $R_e\mathbf{K}\mathbf{K}^{\mathsf T}$ are all equal to $\mathbf{P}\mathbf{c}\,\mathbf{c}^{\mathsf T}\mathbf{P}/R_e$. In the expansion, two of these three terms cancel

$$
\mathbf{P}^{+}
=\mathbf{P}-\frac{\mathbf{P}\mathbf{c}\,\mathbf{c}^{\mathsf T}\mathbf{P}}{R_e}
=(\mathbf{I}-\mathbf{K}\mathbf{c}^{\mathsf T})\mathbf{P}
$$

On the next iteration, the prediction steps the posterior estimate from this iteration through $\mathbf{A}$, and the known input is added as before

$$
\begin{aligned}
\hat{\mathbf{x}}(n+1)
&=\mathbf{A}\,\hat{\mathbf{x}}(n|n)+\mathbf{B}\mathbf{u}\\
&=\mathbf{A}\hat{\mathbf{x}}+\mathbf{B}\mathbf{u}+\mathbf{A}\mathbf{K}\,\varepsilon
\end{aligned}
$$

Write $\mathbf{k}=\mathbf{A}\mathbf{P}\mathbf{c}$. It is $N\times 1$. From $\mathbf{K}=\mathbf{P}\mathbf{c}/R_e$ it follows that $\mathbf{A}\mathbf{K}=\mathbf{k}/R_e$, so

$$
\hat{\mathbf{x}}(n+1)
=\mathbf{A}\hat{\mathbf{x}}+\mathbf{B}\mathbf{u}+\frac{\mathbf{k}}{R_e}\,\varepsilon
$$

The error also propagates through the state equation, so the predicted covariance is the posterior covariance passed through $\mathbf{A}$, plus the process noise

$$
\begin{aligned}
\mathbf{P}(n+1)
&=\mathbf{A}\mathbf{P}^{+}\mathbf{A}^{\mathsf T}+\mathbf{Q}\\
&=\mathbf{A}\mathbf{P}\mathbf{A}^{\mathsf T}-\frac{1}{R_e}\mathbf{k}\mathbf{k}^{\mathsf T}+\mathbf{Q}
\end{aligned}
$$

That is one cycle. Put the time index back. Every new observation runs this set

$$
\begin{aligned}
\varepsilon(n)&=z(n)-\mathbf{c}^{\mathsf T}(n)\hat{\mathbf{x}}(n)-\mathbf{d}^{\mathsf T}(n)\mathbf{u}(n)\\
R_e(n)&=R+\mathbf{c}^{\mathsf T}(n)\mathbf{P}(n)\mathbf{c}(n)\\
\mathbf{k}(n)&=\mathbf{A}(n)\mathbf{P}(n)\mathbf{c}(n)\\
\hat{\mathbf{x}}(n+1)
&=\mathbf{A}(n)\hat{\mathbf{x}}(n)+\mathbf{B}(n)\mathbf{u}(n)
+\frac{\mathbf{k}(n)}{R_e(n)}\,\varepsilon(n)\\
\mathbf{P}(n+1)
&=\mathbf{A}(n)\mathbf{P}(n)\mathbf{A}^{\mathsf T}(n)
-\frac{1}{R_e(n)}\mathbf{k}(n)\mathbf{k}^{\mathsf T}(n)
+\mathbf{Q}(n)
\end{aligned}
$$

Each iteration goes in this order:

1. The previous iteration has already produced the prediction $\hat{\mathbf{x}}(n)$, $\mathbf{P}(n)$.
2. This iteration sees the observation and forms $\varepsilon(n)$.
3. The optimal $\mathbf{K}(n)=\mathbf{P}(n)\mathbf{c}(n)/R_e(n)$ produces $\hat{\mathbf{x}}(n|n)$.
4. That is pushed forward to $\hat{\mathbf{x}}(n+1)$ and $\mathbf{P}(n+1)$ for the next iteration.

<a id="model"></a>
## 2. Signal model

Match the ANC Kalman filter onto the model of section 1, one piece at a time. The optimal controller is an FIR of length $M$, with coefficients $\mathbf{w}$. The newest reference tap sits at index $0$

$$
\mathbf{r}(n)=\begin{bmatrix}x(n)&x(n-1)&\cdots&x(n-M+1)\end{bmatrix}^{\mathsf T}
$$

The optimal loudspeaker output, the actual loudspeaker output, and the value actually applied to the secondary path are

$$
\begin{aligned}
u_o(n)&=\mathbf{r}^{\mathsf T}(n)\mathbf{w}(n)\\
y(n)&=\hat{\mathbf{w}}^{\mathsf T}(n)\,\mathbf{r}(n)\\
u(n)&=-y(n)
\end{aligned}
$$

$y(n)$ is computed before the current error is seen. $u(n)$ carries a minus sign, so the controller is applied to the secondary path in antiphase.

The secondary path is an FIR of length $M_s$, with coefficients $\mathbf{s}=[s_0,s_1,\ldots,s_{M_s-1}]^{\mathsf T}$. $s_0$ is the feedthrough. The rest is collected into a row

$$
\mathbf{c}^{\mathsf T}=\begin{bmatrix}s_1&\cdots&s_{M_s-1}\end{bmatrix}
$$

This $\mathbf{c}$ is the path coefficients. The observation vector of section 1 is written $\mathbf{c}_n$ below. It is $s_0\mathbf{r}^{\mathsf T}$ concatenated with this $\mathbf{c}$.

The secondary path has two states. $\boldsymbol{\psi}_1$ is driven by $u_o$, and $\boldsymbol{\psi}_2$ is driven by $u$. The two share one set of $(\mathbf{A},\mathbf{b},\mathbf{c},s_0)$, and they are added

$$
\boldsymbol{\psi}(n)=\boldsymbol{\psi}_1(n)+\boldsymbol{\psi}_2(n)
$$

The paper writes this combined state as $\mathbf{y}$. Here it is $\boldsymbol{\psi}$, so it is not confused with the loudspeaker sample $y(n)$. The length is $M_s-1$. $\psi[0]$ is the combined input from the previous time, and the older samples shift back

$$
\begin{aligned}
\psi_0(n+1)&=u_o(n)+u(n)\\
\psi_i(n+1)&=\psi_{i-1}(n),\quad i=1,\ldots,M_s-2
\end{aligned}
$$

In matrix form, $\boldsymbol{\psi}(n+1)=\mathbf{A}\boldsymbol{\psi}(n)+\mathbf{b}\bigl(u_o(n)+u(n)\bigr)$. $\mathbf{b}=[1,0,\ldots,0]^{\mathsf T}$, and $\mathbf{A}$ shifts the state toward the older samples, clearing component $0$ first.

The state to be estimated stacks the optimal weights with this combined delay line

$$
\mathbf{x}(n)=\begin{bmatrix}\mathbf{w}(n) \cr  \boldsymbol{\psi}(n)\end{bmatrix}
$$

The fictitious model of the weights multiplies them by $\lambda^{-1/2}$ at each sample, with $0<\lambda\le 1$. $u_o=\mathbf{r}^{\mathsf T}\mathbf{w}$ is a linear function of the state, so it is absorbed into the transition. $u=-y$ is a known input, written on its own as $\mathbf{B}_n\hat{\mathbf{w}}$. The known input $\mathbf{u}$ of section 1 is the weight vector $\hat{\mathbf{w}}$ that is currently playing, with $m=M$. The state equation is

$$
\begin{aligned}
\mathbf{A}_n
&=\begin{bmatrix}
\lambda^{-1/2}\mathbf{I}&\mathbf{0} \cr 
\mathbf{b}\,\mathbf{r}^{\mathsf T}(n)&\mathbf{A}
\end{bmatrix}\\
\mathbf{B}_n
&=\begin{bmatrix}
\mathbf{0} \cr 
-\mathbf{b}\,\mathbf{r}^{\mathsf T}(n)
\end{bmatrix}\\
\mathbf{x}(n+1)
&=\mathbf{A}_n\mathbf{x}(n)+\mathbf{B}_n\hat{\mathbf{w}}(n)
\end{aligned}
$$

The primary noise and the antiphase loudspeaker pressure add at the error microphone, together with the measurement noise $v(n)$

$$
\begin{aligned}
d(n)&=s_0\,u_o(n)+\mathbf{c}^{\mathsf T}\boldsymbol{\psi}_1(n)\\
e(n)&=d(n)+s_0\,u(n)+\mathbf{c}^{\mathsf T}\boldsymbol{\psi}_2(n)+v(n)\\
&=s_0\bigl(u_o(n)+u(n)\bigr)+\mathbf{c}^{\mathsf T}\boldsymbol{\psi}(n)+v(n)\\
&=s_0\bigl(\mathbf{r}^{\mathsf T}(n)\mathbf{w}(n)-y(n)\bigr)+\mathbf{c}^{\mathsf T}\boldsymbol{\psi}(n)+v(n)
\end{aligned}
$$

$\mathbf{c}^{\mathsf T}\boldsymbol{\psi}$ is the pressure of the two tails after they have already been added in antiphase. The feedthrough $-s_0 y(n)$ of the current iteration is fixed by the known $\hat{\mathbf{w}}$, so it is not put into the state.

The observation row and the feedthrough coefficient are

$$
\begin{aligned}
\mathbf{c}_n^{\mathsf T}
&=\begin{bmatrix}s_0\,\mathbf{r}^{\mathsf T}(n)&\mathbf{c}^{\mathsf T}\end{bmatrix}\\
\mathbf{d}_n^{\mathsf T}
&=-s_0\,\mathbf{r}^{\mathsf T}(n)
\end{aligned}
$$

The microphone reading is the product of the state and the observation vector, plus this known feedthrough

$$
\begin{aligned}
e(n)
&=\mathbf{c}_n^{\mathsf T}\mathbf{x}(n)+\mathbf{d}_n^{\mathsf T}\hat{\mathbf{w}}(n)+v(n)\\
&=s_0\,\mathbf{r}^{\mathsf T}(n)\mathbf{w}(n)+\mathbf{c}^{\mathsf T}\boldsymbol{\psi}(n)-s_0\,y(n)+v(n)
\end{aligned}
$$

When $s_0=0$, $\mathbf{d}_n=\mathbf{0}$, and the product $\mathbf{c}_n^{\mathsf T}\mathbf{x}(n)$ is itself the observation with the measurement noise removed, so the error signal is the observation of this model.

When $\hat{\mathbf{w}}$ has equalled $\mathbf{w}$ for the last $M_s$ iterations, $u_o+u=0$, and the combined delay line stays at $0$. The observation is only the disturbance

$$
e(n)=v(n)
$$

That is the convergence target. The state, the observation vector, the state equation, and the observation are all known, so the update derived above applies directly. The process-noise covariance is taken as $\mathbf{Q}=\mathbf{0}$. $R$ is the measurement-noise variance. In ANC that variance is not known, so it is used as a tuning parameter. $\mathbf{P}(n)$ is the predicted covariance

$$
\begin{aligned}
\varepsilon(n)&=e(n)-\mathbf{c}^{\mathsf T}\hat{\boldsymbol{\psi}}(n)\\
R_e(n)&=R+\mathbf{c}_n^{\mathsf T}\mathbf{P}(n)\mathbf{c}_n\\
\mathbf{k}(n)&=\mathbf{A}_n\mathbf{P}(n)\mathbf{c}_n\\
\mathbf{P}(n+1)
&=\mathbf{A}_n\mathbf{P}(n)\mathbf{A}_n^{\mathsf T}
-\frac{1}{R_e(n)}\mathbf{k}(n)\mathbf{k}^{\mathsf T}(n)
\end{aligned}
$$

The prediction error in section 1 is $z-\mathbf{c}^{\mathsf T}\hat{\mathbf{x}}-\mathbf{d}^{\mathsf T}\mathbf{u}$. Here $z$ is the error-microphone reading $e$. The estimator and the playback use the same $\hat{\mathbf{w}}$, so the feedthrough cancels and only the delay-line tail $\mathbf{c}^{\mathsf T}\hat{\boldsymbol{\psi}}$ remains.

Split the gain into weights and delay line, $\mathbf{k}^{\mathsf T}=[\mathbf{k}_w^{\mathsf T},\mathbf{k}_\psi^{\mathsf T}]$. The state update is

$$
\begin{aligned}
\hat{\mathbf{w}}(n+1)
&=\lambda^{-1/2}\hat{\mathbf{w}}(n)+\frac{\mathbf{k}_w(n)}{R_e(n)}\,\varepsilon(n)\\
\hat{\boldsymbol{\psi}}(n+1)
&=\mathbf{A}\hat{\boldsymbol{\psi}}(n)+\frac{\mathbf{k}_\psi(n)}{R_e(n)}\,\varepsilon(n)
\end{aligned}
$$

The transition of $\hat{\boldsymbol{\psi}}$ keeps only $\mathbf{A}\hat{\boldsymbol{\psi}}$ and the gain term. The control input $\mathbf{b}\,y(n)$ has already cancelled the matching term on the optimal path.

The initial value sets the weight block to $\delta\mathbf{I}$ and the delay-line block to $0$. This chapter takes the process noise of the secondary-path state as $\mathbf{Q}=\mathbf{0}$, and the initial delay-line covariance as $0$. The algorithm is then similar to RLS. Both are second-order algorithms.

With several channels there are $P$ references, $L$ loudspeakers, and $Q$ error microphones. The state of loudspeaker $l$ is still $[\mathbf{w}_l;\boldsymbol{\psi}_l]$, and the whole set is concatenated into one $\mathbf{x}$. Secondary paths are written $\mathbf{s}_{ql}$ by microphone and loudspeaker, and $\mathbf{c}_{ql}^{\mathsf T}$ is the part of that path after the feedthrough is removed. The observation matrix $\mathbf{C}_n$ has $Q$ rows. Row $q$ concatenates $s_{ql,0}\mathbf{r}^{\mathsf T}$ and $\mathbf{c}_{ql}^{\mathsf T}$ of each loudspeaker. The prediction error and the gain are computed for all $Q$ microphones together

$$
\begin{aligned}
\varepsilon_q(n)
&=e_q(n)-\sum_{l=0}^{L-1}\mathbf{c}_{ql}^{\mathsf T}\hat{\boldsymbol{\psi}}_l(n)\\
\mathbf{R}_e(n)
&=R\mathbf{I}+\mathbf{C}_n^{\mathsf T}\mathbf{P}(n)\mathbf{C}_n\\
\mathbf{K}(n)
&=\mathbf{A}_n\mathbf{P}(n)\mathbf{C}_n\mathbf{R}_e^{-1}(n)\\
\hat{\mathbf{w}}_l(n+1)
&=\lambda^{-1/2}\hat{\mathbf{w}}_l(n)
+\sum_{q=0}^{Q-1}\mathbf{k}_{lq}(n)\,\varepsilon_q(n)
\end{aligned}
$$

$\mathbf{k}_{lq}$ is the block of loudspeaker $l$ in $\mathbf{K}$, column $q$ of the microphones. Every reference tap of one loudspeaker is applied to every error microphone. When $Q=1$, $L=1$, and $P=1$, this set is the same update as the single-channel formulas above. The delay-line shift likewise keeps $\mathbf{A}\hat{\boldsymbol{\psi}}$ and the gain term, and does not write the loudspeaker sample in again.

<a id="example"></a>
## 3. Worked example

Single channel, $M=2$, $M_s=2$, $\mathbf{s}=[0,1]^{\mathsf T}$, so $s_0=0$, $\mathbf{c}=1$, and the delay line has one sample. $\lambda=1$, $R=1$, and the initial weight variance is $\delta=1$. $\hat{\mathbf{w}}(0)=\mathbf{0}$ and $\hat\psi(0)=0$

$$
\mathbf{P}(0)=\begin{bmatrix}1&0&0 \cr 0&1&0 \cr 0&0&0\end{bmatrix}
$$

The inputs are the reference $x$ and the error $e$. At sample 0

$$
x=1,\qquad e=1
$$

The reference taps are $\mathbf{r}=[1,0]^{\mathsf T}$. The observation row is $\mathbf{c}_0=[0,0,1]^{\mathsf T}$. $\mathbf{P}(0)\mathbf{c}_0=\mathbf{0}$, so $R_e(0)=1$ and $\mathbf{k}(0)=\mathbf{0}$. The prediction error is $\varepsilon=1$. The gain is $0$, and the weights and the delay line stay at $0$. The transition at this step is

$$
\mathbf{A}_0=\begin{bmatrix}1&0&0 \cr 0&1&0 \cr 1&0&0\end{bmatrix}
$$

The bottom row is $\mathbf{r}^{\mathsf T}$. The covariance becomes

$$
\mathbf{P}(1)=\mathbf{A}_0\mathbf{P}(0)\mathbf{A}_0^{\mathsf T}
=\begin{bmatrix}1&0&1 \cr 0&1&0 \cr 1&0&1\end{bmatrix}
$$

A cross-covariance has appeared: weight $0$ and the delay line are now correlated. Dot the updated weights with the current reference

$$
y=0
$$

The input at sample 1 is

$$
x=0,\qquad e=1
$$

The reference taps are $\mathbf{r}=[0,1]^{\mathsf T}$. The observation row is still $[0,0,1]^{\mathsf T}$

$$
\mathbf{P}(1)\mathbf{c}_1=\begin{bmatrix}1 \cr 0 \cr 1\end{bmatrix},\qquad
R_e(1)=1+1=2
$$

$$
\mathbf{A}_1=\begin{bmatrix}1&0&0 \cr 0&1&0 \cr 0&1&0\end{bmatrix},\qquad
\mathbf{k}(1)=\mathbf{A}_1\mathbf{P}(1)\mathbf{c}_1=\begin{bmatrix}1 \cr 0 \cr 0\end{bmatrix}
$$

$$
\frac{\mathbf{k}(1)}{R_e(1)}=\begin{bmatrix}1/2 \cr 0 \cr 0\end{bmatrix}
$$

The prediction error is still $1$, so

$$
\hat{\mathbf{w}}=\begin{bmatrix}1/2 \cr 0\end{bmatrix},\qquad\hat\psi=0
$$

Only tap $0$ moved, by $1/2$. What moved is the reference from the previous time: step $0$ wrote $x=1$ into the cross-covariance, and step $1$ uses that cross-covariance to change the matching weight. Dot the updated weights with the current reference

$$
y=0
$$

<a id="simulation"></a>
## 4. Simulation

Repository: https://github.com/liang-nian/anc.git

<a id="simulation-api"></a>
### 4.1 Code and the formulas it implements

`KfancCreate` builds the state from the number of references $P$, loudspeakers $L$, and error microphones $Q$, the control length $M$, the secondary-path order $M_s$, the forgetting factor $\lambda$, the measurement variance $R$, and the initial weight variance $\delta$, and it copies in the secondary paths. Secondary paths are stored by microphone, loudspeaker, and tap. Tap $0$ is the feedthrough $s_0$. The weight-block covariance starts at $\delta\mathbf{I}$, and the delay-line block starts at $0$. Weights are stored at index $(lP+p)M+k$, and $k=0$ is the current tap.

`KfancCore` is called once per sample. Inside, the steps follow the multichannel formulas of section 2.

Push each reference into the taps and concatenate them into $\mathbf{r}$. Compute each loudspeaker output from $\hat{\mathbf{w}}_l$ before the update, and return it

$$
y_l=\hat{\mathbf{w}}_l^{\mathsf T}\mathbf{r}
$$

$y_l$ is formed before the current error is seen, which matches section 2.

Then form each prediction error. $\mathbf{c}_{ql}^{\mathsf T}$ is $\mathbf{s}_{ql}$ with the feedthrough removed

$$
\varepsilon_q
=e_q-\sum_{l=0}^{L-1}\mathbf{c}_{ql}^{\mathsf T}\hat{\boldsymbol{\psi}}_l
$$

Assemble the observation matrix $\mathbf{C}_n$ and the transition $\mathbf{A}_n$. Column $q$ belongs to microphone $q$: the weight block is $s_{ql,0}\mathbf{r}$, and the delay-line block is $\mathbf{c}_{ql}$. The upper left of $\mathbf{A}_n$ is $\lambda^{-1/2}\mathbf{I}$. The delay-line row writes in the current $\mathbf{r}$, and the rest is the shift matrix $\mathbf{A}$.

The innovation covariance, the gain, and the covariance update are

$$
\begin{aligned}
\mathbf{R}_e
&=R\mathbf{I}+\mathbf{C}_n^{\mathsf T}\mathbf{P}\mathbf{C}_n\\
\mathbf{K}
&=\mathbf{A}_n\mathbf{P}\mathbf{C}_n\mathbf{R}_e^{-1}\\
\mathbf{P}
&\leftarrow\mathbf{A}_n\bigl(\mathbf{P}-\mathbf{P}\mathbf{C}_n\mathbf{R}_e^{-1}\mathbf{C}_n^{\mathsf T}\mathbf{P}\bigr)\mathbf{A}_n^{\mathsf T}
\end{aligned}
$$

The code first forms $\mathbf{P}\mathbf{C}_n$, then builds $\mathbf{R}_e$ and inverts it. The covariance first subtracts $\mathbf{P}\mathbf{C}_n\mathbf{R}_e^{-1}\mathbf{C}_n^{\mathsf T}\mathbf{P}$ from $\mathbf{P}$, then multiplies on the left and on the right by $\mathbf{A}_n$. That is the same formula as section 2 written $\mathbf{A}_n\mathbf{P}\mathbf{A}_n^{\mathsf T}-\mathbf{K}\mathbf{R}_e\mathbf{K}^{\mathsf T}$.

Finally, update the weights and the delay line of each loudspeaker

$$
\begin{aligned}
\hat{\mathbf{w}}_l
&\leftarrow\lambda^{-1/2}\hat{\mathbf{w}}_l
+\sum_{q=0}^{Q-1}\mathbf{k}_{lq}\,\varepsilon_q\\
\hat{\boldsymbol{\psi}}_l
&\leftarrow\mathbf{A}\hat{\boldsymbol{\psi}}_l
+\sum_{q=0}^{Q-1}\mathbf{k}_{lq}^{(\psi)}\,\varepsilon_q
\end{aligned}
$$

$\mathbf{k}_{lq}$ is the weight block of loudspeaker $l$ in $\mathbf{K}$, column $q$ of the microphones. $\mathbf{k}_{lq}^{(\psi)}$ is the delay-line block of the same column. The delay line keeps only the shift and the gain. The loudspeaker sample is not written into it again.

`KfancCopyWeights` orders the coefficients as loudspeaker, reference, tap. Tap index 0 is the current tap.

<a id="simulation-design"></a>
### 4.2 Simulation setup

The sample rate is $f_s=2000\,\mathrm{Hz}$, $N_{\mathrm{sim}}=16000$, and the random seed is 7. $P=2$, $L=2$, $Q=2$. The control filters have length $M=8$, and the secondary-path order is $M_s=3$. $\lambda=1$, $R=0.0625$, and the initial weight variance is $\delta=1$. $R$ is the variance of the clean target signal.

The references, the clean target signals, $\mathbf{b}$, and the four secondary paths match [filtered RLS](Filtered-RLS). Tap $0$ is $0$, so the loudspeaker playing now does not affect the error sample being read now. The primary path is the convolution of $\mathbf{s}_{ql}$ with the matching $\mathbf{b}_{lp}$. The target signal is the reference passed through the primary path, plus the clean target signal.

<a id="simulation-results"></a>
### 4.3 Simulation results

![08 Kalman-filter ANC](images/08_kfanc.png)

Waveforms are the last $150\,\mathrm{ms}$ of the record. Power curves are the error power over the whole $8\,\mathrm{s}$, after a $0.2\,\mathrm{s}$ moving average. Spectra use the last $4\,\mathrm{s}$. Error NMSE uses the last $2\,\mathrm{s}$. Coefficients are the values at the end of the run, compared with $\mathbf{b}$.

**Two reference signals.** The black trace is channel 0, about $-2.4$ to $3$. The blue trace is channel 1, about $-1.7$ to $2.4$. The order fluctuation is still there, with each channel's white noise on top.

**Two clean target signals.** Both are white noise of standard deviation 0.25. This stretch is about $-0.9$ to $0.7$.

**Two target signals.** Channel 0 is about $-3.4$ to $3.6$, and channel 1 is about $-2.2$ to $2.2$. Each is the reference after the primary path, plus the clean target signal. The primary path has already passed through the secondary path, and the two cross paths are included.

**Two error-power curves move toward the clean target.** The red and yellow traces quickly sit on the teal dashed line near $-12.1\,\mathrm{dB}$, then jitter around it. The dashed line is the average power of the two clean target signals.

**After convergence, the error on channel 0 sits on the clean target.** The purple trace is the target signal of channel 0. The red trace is the residual after cancellation, and the teal dashed trace is the clean target signal. The two overlap around $-0.9$ to $0.7$. Over the last $2\,\mathrm{s}$, the NMSE of channel 0 is $1.13\times 10^{-3}$, and channel 1 is $1.69\times 10^{-3}$.

**After the orders on channel 0 are cancelled, the spectrum that remains is the clean target.** The purple trace has four peaks at 40, 80, 120, and 160 Hz. The red trace and the teal dashed trace lie on one flat line, and the four peaks are gone.

**Four control filters converge to b.** Dots are $\mathbf{b}$ and crosses are the estimates. All four FIRs land on the dots. The coefficient NMSE is $5.86\times 10^{-4}$.

**Converged coefficients minus b.** Every tap stays inside $\pm 0.017$.

<a id="notes"></a>
## 5. Notes

<a id="note-1"></a>
### 5.1 Forgetting factor $\lambda$, $0<\lambda\le 1$

At $\lambda=1$ the weight model does not amplify, which matches the assumption that the whole record is stationary. At $\lambda=0.99$, a weight $100$ samples back is about $0.37$. The effective memory is about $1/(1-\lambda)$ samples. When the path is stationary, leave $\lambda$ at $1$ or pressed against $1$. When the path is changing, turn it down: tracking gets faster and the error floor rises.

In the code, the weights are multiplied by $\lambda^{-1/2}$ at every step, and the upper left of the state transition is also $\lambda^{-1/2}\mathbf{I}$. When $\lambda<1$, the covariance is lifted along with them, the gain stays larger, and the steady-state jitter grows.

<a id="note-2"></a>
### 5.2 Initial value $\delta$

The covariance of the weight block starts at $\delta\mathbf{I}$, and the delay-line block starts at $0$. A large $\delta$ makes the gain aggressive at the start, and the weights follow quickly. A small $\delta$ leaves the weights almost still for many samples at the start. If the reference already has energy while the coefficients are still stuck at $0$, increase $\delta$. If the first few steps overshoot $\mathbf{b}$ and the error grows before it comes back, decrease $\delta$. Taps in the null space are also pulled toward $0$ by $\delta$. A larger $\delta$ loosens that constraint.

<a id="note-3"></a>
### 5.3 Measurement-noise variance $R$

$R$ is the variance of the measurement noise. The model requires $R>0$. During the recursion it is treated as a constant, not as a state initial value. With several channels the observation is $Q$-dimensional, the measurement-noise covariance is taken as $R\mathbf{I}$, and the innovation covariance is

$$
\mathbf{R}_e(n)=R\mathbf{I}+\mathbf{C}_n^{\mathsf T}\mathbf{P}(n)\mathbf{C}_n
$$

It is the part of the error that the reference cannot explain and the loudspeakers cannot cancel.

$R$ usually cannot be computed directly. An ANC error microphone picks up the controllable noise and the disturbance together. The disturbance cannot be separated out, so its variance cannot be written down. In practice $R$ is a tuning knob. A larger $R$ makes the gain smaller and the update more conservative. A smaller $R$ makes the gain larger, so the filter follows faster and also follows the noise more easily.

In this chapter's simulation the disturbance is the clean target signal that was added in advance, with standard deviation $0.25$, so $R=0.25^{2}=0.0625$. Only a simulation can do that. On a real device there is no clean disturbance channel, and the value is still found by trial.

<a id="note-4"></a>
### 5.4 Relation to RLS

The two derivations start from completely different points of view, and the iterations they arrive at are still very close. Looking only at the final iteration, the difference between the [RLS](RLS-Algorithm) of the earlier chapter and the Kalman filter here is where the secondary path is modeled.

---

Previous: [Fast-Array RLS](Fast-Array-RLS) · Next: [Fast-Array Kalman](Fast-Array-Kalman) · [中文](卡尔曼滤波) · [Home](Home)
