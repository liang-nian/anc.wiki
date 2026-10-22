# Kalman-Filter ANC

[中文](卡尔曼滤波) · [Home](Home)

Previous: [Partitioned Frequency-Domain FxLMS](Partitioned-Frequency-Domain-FxLMS)

## Contents

- [1. The Kalman filter](#kalman)
- [2. Signal model](#model)
- [3. Worked example](#example)
- [4. Simulation](#simulation)
  - [4.1 Code and the formulas it implements](#simulation-api)
  - [4.2 Simulation setup](#simulation-design)
  - [4.3 Simulation results](#simulation-results)
- [5. Notes](#notes)
  - [5.1 Why the recursion has to keep going](#note-1)
  - [5.2 Why it can beat LMS](#note-2)
  - [5.3 The measurement-noise variance $R$](#note-3)

Besides FxLMS and its variants, there are other ANC schemes worth knowing. One of them is the Kalman filter. Treat the coefficients of the optimal control filter as the state to be estimated, and let a Kalman filter estimate them. This page follows the covariance recursion in R. Fraanje, A. H. Sayed, M. Verhaegen, and N. J. Doelman, *A fast-array Kalman filter solution to active noise control*, *International Journal of Adaptive Control and Signal Processing*, 2005, 19 (2–3): 125–152. The model is still feedforward: a reference sensor picks up the reference, the algorithm computes the loudspeaker signal, and that signal reaches the error sensor through the secondary path and is subtracted from the target.

The derivations below follow my own simplified reading. They may not be fully rigorous.

<a id="kalman"></a>
## 1. The Kalman filter

The Kalman filter does not start from the same place as the [Wiener filter](Wiener-Filter). It starts from a system. A system has an input, a state, and an output. The input changes the state. The output comes from observing the state, plus a feedthrough of the input. That modeling view supports many different forms, used in a wide range of fields. Only the form used for ANC below is written out here.

The state $\mathbf{x}(n)$ is $N\times 1$. The state equation says how the state is updated. It moves forward by a linear relation, with process noise $\mathbf{w}(n)$

$$
\mathbf{x}(n+1)=\mathbf{A}(n)\mathbf{x}(n)+\mathbf{B}(n)\mathbf{u}(n)+\mathbf{w}(n)
$$

$\mathbf{A}(n)$ is the $N\times N$ state-transition matrix. $\mathbf{u}(n)$ is a known input, of size $m\times 1$. $\mathbf{B}(n)$ is $N\times m$ and maps that known input into the state. $\mathbf{w}(n)$ is $N\times 1$, white, with mean 0. Its covariance $\mathbf{Q}(n)$ is $N\times N$

$$
\mathrm{E}[\mathbf{w}(n)]=\mathbf{0},\qquad
\mathrm{E}[\mathbf{w}(n)\mathbf{w}^{\mathsf T}(n)]=\mathbf{Q}(n)
$$

The observation in this page is a scalar $z(n)$. The observation vector $\mathbf{c}(n)$ is $N\times 1$. The known input can also enter the observation without passing through the state. That term is the feedthrough, with coefficient $\mathbf{d}(n)$ of size $m\times 1$. The measurement noise $v(n)$ is a scalar, with variance $R>0$

$$
z(n)=\mathbf{c}^{\mathsf T}(n)\mathbf{x}(n)+\mathbf{d}^{\mathsf T}(n)\mathbf{u}(n)+v(n)
$$

$$
\mathrm{E}[v(n)]=0,\qquad
\mathrm{E}[v^{2}(n)]=R,\qquad
\mathrm{E}[\mathbf{w}(n)\,v(n)]=\mathbf{0}
$$

$v(n)$ is also uncorrelated with the state. When the state estimate $\hat{\mathbf{x}}$ has converged to the true state $\mathbf{x}$, the observation produced by this model is $\mathbf{c}^{\mathsf T}\hat{\mathbf{x}}+\mathbf{d}^{\mathsf T}\mathbf{u}$. Subtract that from the actual observation

$$
z-\mathbf{c}^{\mathsf T}\hat{\mathbf{x}}-\mathbf{d}^{\mathsf T}\mathbf{u}
=\mathbf{c}^{\mathsf T}(\mathbf{x}-\hat{\mathbf{x}})+v
=v
$$

and only the measurement noise is left, with variance $R$. Because the measurement noise is uncorrelated with the state, converging the state cannot remove it. That leftover is the convergence target of the Kalman-filter model.

Once the model is written down, the state error still has to be driven down. The state prediction error and its covariance are

$$
\begin{aligned}
\tilde{\mathbf{x}}(n)&=\mathbf{x}(n)-\hat{\mathbf{x}}(n)\\
\mathbf{P}(n)&=\mathrm{E}\bigl[\tilde{\mathbf{x}}(n)\tilde{\mathbf{x}}^{\mathsf T}(n)\bigr]
\end{aligned}
$$

$\mathbf{P}(n)$ is $N\times N$, symmetric, and positive semidefinite. The initial values are $\hat{\mathbf{x}}(0)$ and $\mathbf{P}(0)$.

The true target state is not known, so the error cannot be computed from that formula. If the target were known, the whole model would be pointless. The Kalman filter instead reads the error from the observation. After $z(n)$ is seen, what has to be estimated is the state prediction error $\tilde{\mathbf{x}}=\mathbf{x}-\hat{\mathbf{x}}$. Split the observation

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

Once that error is in hand, the goal is to make it smaller. [LMS](LMS-Algorithm) does this by gradient descent. The Kalman filter is more direct: it tries to add the error back as a correction. $\varepsilon$ is a scalar. A linear estimate of the state prediction error is an $N\times 1$ gain times that scalar, $\widehat{\tilde{\mathbf{x}}}=\mathbf{K}\varepsilon$. Add it to the prediction and the corrected state is

$$
\hat{\mathbf{x}}(n|n)=\hat{\mathbf{x}}(n)+\mathbf{K}(n)\,\varepsilon(n)
$$

$\mathbf{K}$ is chosen to minimize the mean-square error. Some references make this step hard to follow, because they analyze the optimum by imitating gradient descent one step at a time. The same optimum comes from setting the matrix derivative to zero. Write the corrected error as $\mathbf{e}=\tilde{\mathbf{x}}-\mathbf{K}\varepsilon$. The mean-square error is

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

Differentiate with respect to $\mathbf{K}$ and set the gradient to zero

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

The error after this update of the current state carries both the state prediction error and the measurement noise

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

The term in parentheses is the prediction-error variance $R_e$ from above. $\mathbf{c}^{\mathsf T}\mathbf{P}\mathbf{c}$ is the state uncertainty projected onto the observation direction, and $R$ is the variance of the measurement noise itself. With

$$
\mathbf{K}=\frac{\mathbf{P}\mathbf{c}}{R_e}
$$

substitute it back. $\mathbf{K}\mathbf{c}^{\mathsf T}\mathbf{P}$, $\mathbf{P}\mathbf{c}\,\mathbf{K}^{\mathsf T}$, and $R_e\mathbf{K}\mathbf{K}^{\mathsf T}$ are all equal to $\mathbf{P}\mathbf{c}\,\mathbf{c}^{\mathsf T}\mathbf{P}/R_e$. Two of those three terms cancel in the expansion

$$
\mathbf{P}^{+}
=\mathbf{P}-\frac{\mathbf{P}\mathbf{c}\,\mathbf{c}^{\mathsf T}\mathbf{P}}{R_e}
=(\mathbf{I}-\mathbf{K}\mathbf{c}^{\mathsf T})\mathbf{P}
$$

On the next iteration, the prediction propagates the posterior estimate from this iteration through $\mathbf{A}$, and the known input is added as before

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

That is a closed recursion. Put the time index back. Each new observation runs this set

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

1. The previous iteration has already produced the predictions $\hat{\mathbf{x}}(n)$ and $\mathbf{P}(n)$.
2. This iteration sees the observation and computes $\varepsilon(n)$.
3. The optimal $\mathbf{K}(n)=\mathbf{P}(n)\mathbf{c}(n)/R_e(n)$ gives $\hat{\mathbf{x}}(n|n)$.
4. That is propagated to $\hat{\mathbf{x}}(n+1)$ and $\mathbf{P}(n+1)$ for the next iteration.

<a id="model"></a>
## 2. Signal model

Match the pieces onto the model in section 1, one by one, and the ANC Kalman filter appears. The optimal controller is an FIR of length $M$, with coefficients $\mathbf{w}$. The newest reference tap is stored at index 0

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

The secondary path is an FIR of length $M_s$, with coefficients $\mathbf{s}=[s_0,s_1,\ldots,s_{M_s-1}]^{\mathsf T}$. $s_0$ is the feedthrough tap. The rest are collected into a row

$$
\mathbf{c}^{\mathsf T}=\begin{bmatrix}s_1&\cdots&s_{M_s-1}\end{bmatrix}
$$

This $\mathbf{c}$ holds path coefficients. The observation vector from section 1 is written $\mathbf{c}_n$ below. It is built by joining $s_0\mathbf{r}^{\mathsf T}$ with this $\mathbf{c}$.

The secondary path has two states. $\boldsymbol{\psi}_1$ is driven by $u_o$, and $\boldsymbol{\psi}_2$ is driven by $u$. Both use the same $(\mathbf{A},\mathbf{b},\mathbf{c},s_0)$. Their sum is

$$
\boldsymbol{\psi}(n)=\boldsymbol{\psi}_1(n)+\boldsymbol{\psi}_2(n)
$$

The paper calls this combined state $\mathbf{y}$. Here it is $\boldsymbol{\psi}$, so it is not confused with the loudspeaker sample $y(n)$. The length is $M_s-1$. $\psi[0]$ is the combined input from the previous step, and older samples shift back

$$
\begin{aligned}
\psi_0(n+1)&=u_o(n)+u(n)\\
\psi_i(n+1)&=\psi_{i-1}(n),\quad i=1,\ldots,M_s-2
\end{aligned}
$$

In matrix form, $\boldsymbol{\psi}(n+1)=\mathbf{A}\boldsymbol{\psi}(n)+\mathbf{b}\bigl(u_o(n)+u(n)\bigr)$. $\mathbf{b}=[1,0,\ldots,0]^{\mathsf T}$, and $\mathbf{A}$ shifts the state toward the older samples, clearing component 0 first.

The state to be estimated stacks the optimal weights and this combined delay line

$$
\mathbf{x}(n)=\begin{bmatrix}\mathbf{w}(n) \cr \boldsymbol{\psi}(n)\end{bmatrix}
$$

The fictitious model of the weights multiplies them by $\lambda^{-1/2}$ at each step, with $0<\lambda\le 1$. $u_o=\mathbf{r}^{\mathsf T}\mathbf{w}$ is a linear function of the state, so it goes into the state transition. $u=-y$ is a known input, written on its own as $\mathbf{B}_n\hat{\mathbf{w}}$. The known input $\mathbf{u}$ of section 1 is the weight vector $\hat{\mathbf{w}}$ that is currently playing, and $m=M$. The state equation is

$$
\begin{aligned}
\mathbf{A}_n
&=\begin{bmatrix}
\lambda^{-1/2}\mathbf{I}&\mathbf{0}\\
\mathbf{b}\,\mathbf{r}^{\mathsf T}(n)&\mathbf{A}
\end{bmatrix}\\
\mathbf{B}_n
&=\begin{bmatrix}
\mathbf{0}\\
-\mathbf{b}\,\mathbf{r}^{\mathsf T}(n)
\end{bmatrix}\\
\mathbf{x}(n+1)
&=\mathbf{A}_n\mathbf{x}(n)+\mathbf{B}_n\hat{\mathbf{w}}(n)
\end{aligned}
$$

At the error microphone, the primary noise and the antiphase loudspeaker pressure add, together with the measurement noise $v(n)$

$$
\begin{aligned}
d(n)&=s_0\,u_o(n)+\mathbf{c}^{\mathsf T}\boldsymbol{\psi}_1(n)\\
e(n)&=d(n)+s_0\,u(n)+\mathbf{c}^{\mathsf T}\boldsymbol{\psi}_2(n)+v(n)\\
&=s_0\bigl(u_o(n)+u(n)\bigr)+\mathbf{c}^{\mathsf T}\boldsymbol{\psi}(n)+v(n)\\
&=s_0\bigl(\mathbf{r}^{\mathsf T}(n)\mathbf{w}(n)-y(n)\bigr)+\mathbf{c}^{\mathsf T}\boldsymbol{\psi}(n)+v(n)
\end{aligned}
$$

$\mathbf{c}^{\mathsf T}\boldsymbol{\psi}$ is the pressure from the two tails after they have already been added in antiphase. The feedthrough of the current loudspeaker sample, $-s_0 y(n)$, is fixed by the known $\hat{\mathbf{w}}$ and is not put into the state.

The observation row and the feedthrough coefficients are

$$
\begin{aligned}
\mathbf{c}_n^{\mathsf T}
&=\begin{bmatrix}s_0\,\mathbf{r}^{\mathsf T}(n)&\mathbf{c}^{\mathsf T}\end{bmatrix}\\
\mathbf{d}_n^{\mathsf T}
&=-s_0\,\mathbf{r}^{\mathsf T}(n)
\end{aligned}
$$

The microphone reading is the state times the observation vector, plus this known feedthrough

$$
\begin{aligned}
e(n)
&=\mathbf{c}_n^{\mathsf T}\mathbf{x}(n)+\mathbf{d}_n^{\mathsf T}\hat{\mathbf{w}}(n)+v(n)\\
&=s_0\,\mathbf{r}^{\mathsf T}(n)\mathbf{w}(n)+\mathbf{c}^{\mathsf T}\boldsymbol{\psi}(n)-s_0\,y(n)+v(n)
\end{aligned}
$$

When $s_0=0$, $\mathbf{d}_n=\mathbf{0}$, and the product $\mathbf{c}_n^{\mathsf T}\mathbf{x}(n)$ is itself the observation with the measurement noise removed, so the error signal is the observation of this model.

If $\hat{\mathbf{w}}$ has equalled $\mathbf{w}$ for the last $M_s$ iterations, then $u_o+u=0$ and the combined delay line stays at 0. The observation is only the disturbance

$$
e(n)=v(n)
$$

That is the convergence target. The state, the observation vector, the state equation, and the observation are all known, so the update derived above applies directly. The process-noise covariance is taken as $\mathbf{Q}=\mathbf{0}$, and $R$ is the measurement-noise variance. In ANC that variance is not actually known, so it is generally used as a tuning parameter. $\mathbf{P}(n)$ is the predicted covariance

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

The prediction error in section 1 is $z-\mathbf{c}^{\mathsf T}\hat{\mathbf{x}}-\mathbf{d}^{\mathsf T}\mathbf{u}$. Here $z$ is the error-microphone reading $e$. The estimator and the playback use the same $\hat{\mathbf{w}}$, so the feedthrough terms cancel and only the delay-line tail $\mathbf{c}^{\mathsf T}\hat{\boldsymbol{\psi}}$ remains.

Split the gain into weights and delay line, $\mathbf{k}^{\mathsf T}=[\mathbf{k}_w^{\mathsf T},\mathbf{k}_\psi^{\mathsf T}]$. The state update is

$$
\begin{aligned}
\hat{\mathbf{w}}(n+1)
&=\lambda^{-1/2}\hat{\mathbf{w}}(n)+\frac{\mathbf{k}_w(n)}{R_e(n)}\,\varepsilon(n)\\
\hat{\boldsymbol{\psi}}(n+1)
&=\mathbf{A}\hat{\boldsymbol{\psi}}(n)+\frac{\mathbf{k}_\psi(n)}{R_e(n)}\,\varepsilon(n)
\end{aligned}
$$

The transition of $\hat{\boldsymbol{\psi}}$ keeps only $\mathbf{A}\hat{\boldsymbol{\psi}}$ and the gain term. The control input $\mathbf{b}\,y(n)$ has already cancelled against the matching term on the optimal path.

The initial covariance is $\delta\mathbf{I}$ on the weight block and 0 on the delay-line block. This page sets the process noise of the secondary-path state to $\mathbf{Q}=\mathbf{0}$, and the initial delay-line covariance is also 0. The algorithm is then somewhat like RLS. Both are second-order algorithms.

<a id="example"></a>
## 3. Worked example

One channel, $M=2$, $M_s=2$, $\mathbf{s}=[0,1]^{\mathsf T}$, so $s_0=0$, $\mathbf{c}=1$, and the delay line has one sample. $\lambda=1$, $R=1$, and the initial weight variance is $\delta=1$. $\hat{\mathbf{w}}(0)=\mathbf{0}$, $\hat\psi(0)=0$

$$
\mathbf{P}(0)=\begin{bmatrix}1&0&0 \cr 0&1&0 \cr 0&0&0\end{bmatrix}
$$

At step 0, $x(0)=1$ and the error is $e(0)=1$. The reference is $\mathbf{r}(0)=[1,0]^{\mathsf T}$, and the loudspeaker is

$$
y(0)=\hat{\mathbf{w}}^{\mathsf T}(0)\mathbf{r}(0)=0
$$

The observation row is $\mathbf{c}_0=[0,0,1]^{\mathsf T}$. $\mathbf{P}(0)\mathbf{c}_0=\mathbf{0}$, so $R_e(0)=1$ and $\mathbf{k}(0)=\mathbf{0}$. The prediction error is $\varepsilon(0)=1$. The gain is 0, and both the weights and the delay line stay at 0.

The transition at this step is

$$
\mathbf{A}_0=\begin{bmatrix}1&0&0 \cr 0&1&0 \cr 1&0&0\end{bmatrix}
$$

The bottom-left row is $\mathbf{r}^{\mathsf T}(0)$. The covariance becomes

$$
\mathbf{P}(1)=\mathbf{A}_0\mathbf{P}(0)\mathbf{A}_0^{\mathsf T}
=\begin{bmatrix}1&0&1 \cr 0&1&0 \cr 1&0&1\end{bmatrix}
$$

A cross-covariance has appeared: weight 0 and the delay line are now correlated.

At step 1, $x(1)=0$ and $e(1)=1$. The reference is $\mathbf{r}(1)=[0,1]^{\mathsf T}$. The loudspeaker still uses the weights from before the update, so $y(1)=0$. The observation row is still $[0,0,1]^{\mathsf T}$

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

The prediction error is still 1, so

$$
\hat{\mathbf{w}}(1)=\begin{bmatrix}1/2 \cr 0\end{bmatrix},\qquad\hat\psi(1)=0
$$

Only tap 0 moved, by $1/2$. What moved is the reference from the previous step: step 0 wrote $x(0)$ into the cross-covariance, and the error at step 1 reaches the matching weight through that cross-covariance.

<a id="simulation"></a>
## 4. Simulation

Repository: https://github.com/liang-nian/anc.git

<a id="simulation-api"></a>
### 4.1 Code and the formulas it implements

`KfancCreate` builds the state from the control-filter length $M$, the secondary-path length $M_s$, the forgetting factor $\lambda$, the measurement variance $R$, and the initial weight variance $\delta$, and it copies in the secondary path. The secondary path is stored at index $j$, and $j=0$ is the current tap $s_0$. The initial weight covariance is $\delta\mathbf{I}$, and the initial delay-line covariance is 0.

`KfancCore` takes one sample at a time. It first pushes the reference into the taps and computes the loudspeaker signal $y(n)$ with $\hat{\mathbf{w}}(n)$ from before the update, then uses the current error to compute the prediction error and update $\mathbf{P}$ and the state. The tap copied by `KfancCopyWeights` at index 0 is the current tap.

<a id="simulation-design"></a>
### 4.2 Simulation setup

The sample rate is $f_s=2000\,\mathrm{Hz}$, $N_{\mathrm{sim}}=16000$, and the random seed is 7. There is one channel. The control filter has length $M=8$, and the secondary path has length $M_s=3$. $\lambda=1$, $R=0.0625$, and the initial weight variance is $\delta=1$. $R$ is the variance of the clean target signal.

The reference is four orders at 40, 80, 120, and 160 Hz, with amplitudes 1, 0.7, 0.45, and 0.25, plus white noise of standard deviation 0.35. The clean target signal has standard deviation 0.25. The secondary path is

$$
\mathbf{s}=\begin{bmatrix}0&0.9&0.2\end{bmatrix}^{\mathsf T}
$$

Tap 0 is 0, so the current loudspeaker sample does not affect the current error. The coefficients the control filter should converge to are

$$
\mathbf{b}=\begin{bmatrix}0.9&-0.55&0.35&-0.2&0.12&-0.06&0.03&-0.01\end{bmatrix}^{\mathsf T}
$$

The primary path is the convolution of $\mathbf{s}$ and $\mathbf{b}$. The target signal is the reference through the primary path, plus the clean target signal.

<a id="simulation-results"></a>
### 4.3 Simulation results

![Kalman-filter ANC](images/08_kfanc.png)

Titles and axis labels in the figure are Chinese. The panel titles below are the English equivalents.

Waveforms are the last $150\,\mathrm{ms}$. The power curve is the error power over the whole $8\,\mathrm{s}$, after a $0.2\,\mathrm{s}$ moving average. The spectrum uses the last $4\,\mathrm{s}$. Error NMSE uses the last $2\,\mathrm{s}$. Coefficients are the values after the whole run, compared with $\mathbf{b}$.

**Reference signal.** Roughly from $-2.4$ to $3.0$. The order undulation is still there, with white noise on top.

**Clean target signal.** White noise of standard deviation 0.25. This segment runs roughly from $-0.8$ to $0.8$.

**Target signal.** Roughly from $-2.2$ to $2.2$. It contains the reference after the primary path, plus the clean target signal.

**The error power settles onto the clean target signal.** The red trace falls from about $-11.3\,\mathrm{dB}$ to near the dashed line. The dashed line is the power of the clean target signal, about $-12.1\,\mathrm{dB}$.

**After convergence, the error lies on the clean target signal.** Purple is the target, red is the residual after cancellation, and the green dashed trace is the clean target signal. Red and green lie on top of each other, roughly from $-0.8$ to $0.9$ in this segment. The NMSE over the last $2\,\mathrm{s}$ is $6.23\times10^{-4}$.

**Once the orders are cancelled, the remaining spectrum is the clean target signal.** The purple trace has four peaks at 40, 80, 120, and 160 Hz. The red trace removes those four peaks and lies on the green dashed spectrum of the clean target signal.

**The control filter converges to b.** Dots are $\mathbf{b}$, crosses are the estimate. All eight taps land on the dots. The coefficient NMSE is $3.48\times10^{-4}$.

**Converged coefficients minus b.** The difference on all eight taps stays inside $\pm0.011$.

<a id="notes"></a>
## 5. Notes

<a id="note-1"></a>
### 5.1 Why the recursion has to keep going

Each solve is already the optimum for that instant. Why keep iterating? Because each solve is optimal only for the instantaneous value. Signal features, and statistical features, take a long enough time series to build up, so the recursion has to continue. There is another reason. As said earlier, ANC does not run in a strictly steady environment. The state changes, and the observation changes, so the update has to keep running.

<a id="note-2"></a>
### 5.2 Why it can beat LMS

Why does a Kalman filter do better than LMS? My first, and too simple, reading was that each solve writes down the optimum for the current observation directly, instead of approaching the expected value by gradient descent the way [LMS](LMS-Algorithm) does. Put more bluntly: if setting the gradient to zero is thought of as many updates that reach the optimum, that number of updates is far larger than in LMS.

That reading is wrong. If a faster update were enough, nothing beyond LMS would be needed. The real value is the statistics of the signal. The Kalman update is based on the covariance $\mathbf{P}$: the gain is large when the uncertainty is large, and as observations cut $\mathbf{P}$ down, the gain shrinks with it. That is an adaptive step size. The calculation also uses the second-order statistics of the past data, and that is what improves the algorithm.

<a id="note-3"></a>
### 5.3 The measurement-noise variance $R$

$R$ is the variance of the measurement noise $v(n)$. The model requires $R>0$. In the recursion it is a constant, not an initial state. It is the part of the error that the reference cannot explain and the loudspeaker cannot cancel.

$R$ usually cannot be computed directly. The error microphone in ANC hears the controllable noise and the disturbance together. The disturbance cannot be peeled off, so its variance cannot be written down. In practice $R$ is a tuning knob: a larger $R$ makes the gain smaller and the update more cautious; a smaller $R$ makes the gain larger, so the filter follows faster and also wobbles more with the noise.

In the simulation on this page the disturbance is the clean target signal that was added in advance, with standard deviation 0.25, so $R=0.25^{2}=0.0625$ is used directly. Only a simulation can do that. On a real device there is no clean disturbance channel, and $R$ is still found by trial.

---

Previous: [Partitioned Frequency-Domain FxLMS](Partitioned-Frequency-Domain-FxLMS) · [中文](卡尔曼滤波) · [Home](Home)
