# Fast-array Kalman

[中文](快速阵列卡尔曼) · [Home](Home)

Previous: [Kalman-Filter ANC](Kalman-Filter-ANC)

## Contents

- [1. Signal model](#model)
- [2. Worked example](#example)
- [3. Simulation](#simulation)
  - [3.1 Code and the formulas it implements](#simulation-api)
  - [3.2 Simulation setup](#simulation-design)
  - [3.3 Simulation results](#simulation-results)
- [4. Notes](#notes)
  - [4.1 Cost of the earlier simulations](#note-1)
  - [4.2 Performance on one shared simulation](#note-2)
  - [4.3 Cost on that same simulation](#note-3)
  - [4.4 Parameters](#note-4)

The [Kalman filter](Kalman-Filter-ANC) chapter already said that the Kalman filter and RLS have a lot in common, including a cost that is still large, and that a fast array can be used to bring it down. The reference is again R. Fraanje, A. H. Sayed, M. Verhaegen, and N. J. Doelman, *A fast-array Kalman filter solution to active noise control*, *International Journal of Adaptive Control and Signal Processing*, 2005, 19(2–3): 125–152.

The derivations below follow my own simplified reading. They may not be fully rigorous.

<a id="model"></a>
## 1. Signal model

**Symbols**

![Symbols](images/fakf_sym.png)

The figure is a Chinese glossary of the symbols used below.

The underlying idea is the same as the fast-array form of RLS, so the derivation is not repeated. The derived array is

$$
\begin{aligned}
\begin{bmatrix}
R_e^{1/2}&\mathbf{0} \cr 
\bar{\mathbf{k}}&\mathcal{L}
\end{bmatrix}
&\leftarrow
\begin{bmatrix}
R_{e,-}^{1/2}&
s_0\mathbf{x}_{\mathrm{ext}}^{\mathsf T}\mathcal{L}_{w,-}
+\mathbf{c}^{\mathsf T}\mathcal{L}_{\psi,-} \cr 
\begin{bmatrix}
\mathbf{Z}\bar{\mathbf{k}}_{w,-} \cr 
\bar{\mathbf{k}}_{\psi,-}
\end{bmatrix}
&
\mathbf{A}_n\mathcal{L}_{-}
\end{bmatrix}
\Theta\\
\mathbf{k}
&=\bar{\mathbf{k}}\,R_e^{1/2}
\end{aligned}
$$

The iteration is

$$
\begin{aligned}
\varepsilon
&=e-\mathbf{c}^{\mathsf T}\hat{\boldsymbol{\psi}}\\
\begin{bmatrix}
R_e^{1/2}&\mathbf{0} \cr 
\bar{\mathbf{k}}&\mathcal{L}
\end{bmatrix}
&\leftarrow
\begin{bmatrix}
R_{e,-}^{1/2}&
s_0\mathbf{x}_{\mathrm{ext}}^{\mathsf T}\mathcal{L}_{w,-}
+\mathbf{c}^{\mathsf T}\mathcal{L}_{\psi,-} \cr 
\begin{bmatrix}
\mathbf{Z}\bar{\mathbf{k}}_{w,-} \cr 
\bar{\mathbf{k}}_{\psi,-}
\end{bmatrix}
&
\mathbf{A}_n\mathcal{L}_{-}
\end{bmatrix}
\Theta\\
\hat{\mathbf{w}}
&\leftarrow\lambda^{-1/2}\hat{\mathbf{w}}
+\bar{\mathbf{k}}_w\,\varepsilon/R_e^{1/2}\\
\hat{\boldsymbol{\psi}}
&\leftarrow\mathbf{A}\hat{\boldsymbol{\psi}}
+\bar{\mathbf{k}}_{\psi}\,\varepsilon/R_e^{1/2}\\
y
&=\hat{\mathbf{w}}^{\mathsf T}\mathbf{x}
\end{aligned}
$$

The initial values are $\hat{\mathbf{w}}=\mathbf{0}$, $\hat{\boldsymbol{\psi}}=\mathbf{0}$, and $\bar{\mathbf{k}}_w=\mathbf{0}$.

<a id="example"></a>
## 2. Worked example

Take $P=2$, $L=2$, $Q=2$, $M=1$, $M_s=2$, $\lambda=1$, $R=1$, $\delta=1$, and $Q_\psi=0$. The diagonal paths are $\mathbf{s}_{00}=\mathbf{s}_{11}=[0,1]^{\mathsf T}$, and the two cross paths are $0$. The state of each loudspeaker is $[w_0,w_1,\hat\psi]^{\mathsf T}$, length 3. The weight covariance starts at $\mathbf{I}$, and the delay-line variance starts at $0$

$$
\mathbf{P}(0)=\begin{bmatrix}1&0&0 \cr 0&1&0 \cr 0&0&0\end{bmatrix}
$$

The inputs are the reference $\mathbf{x}$ and the error $\mathbf{e}$. At sample 0

$$
\mathbf{x}=\begin{bmatrix}1 \cr 0\end{bmatrix},\qquad
\mathbf{e}=\begin{bmatrix}1 \cr 0\end{bmatrix}
$$

$s_0=0$, so the observation row is $\mathbf{c}=[0,0,1]^{\mathsf T}$. $\mathbf{P}\mathbf{c}=\mathbf{0}$, so $R_e=1$ and the gain is $0$. The prediction error is $1$, and the weights and the delay line stay at $0$. The transition at this step writes the reference into the delay-line row

$$
\mathbf{A}_0=\begin{bmatrix}1&0&0 \cr 0&1&0 \cr 1&0&0\end{bmatrix}
$$

$$
\mathbf{P}(1)=\mathbf{A}_0\mathbf{P}(0)\mathbf{A}_0^{\mathsf T}
=\begin{bmatrix}1&0&1 \cr 0&1&0 \cr 1&0&1\end{bmatrix}
$$

Dot the updated weights with the current reference

$$
y_0=0,\qquad y_1=0
$$

The input at sample 1 is

$$
\mathbf{x}=\begin{bmatrix}0 \cr 1\end{bmatrix},\qquad
\mathbf{e}=\begin{bmatrix}1 \cr 0\end{bmatrix}
$$

The observation row is still $[0,0,1]^{\mathsf T}$

$$
\mathbf{P}(1)\mathbf{c}=\begin{bmatrix}1 \cr 0 \cr 1\end{bmatrix},\qquad R_e=2
$$

$$
\mathbf{A}_1=\begin{bmatrix}1&0&0 \cr 0&1&0 \cr 0&1&0\end{bmatrix},\qquad
\frac{\mathbf{k}}{R_e}=\begin{bmatrix}1/2 \cr 0 \cr 0\end{bmatrix}
$$

Loudspeaker 0

$$
\hat{\mathbf{w}}_0=\begin{bmatrix}1/2 \cr 0\end{bmatrix},\qquad\hat\psi=0
$$

The prediction error of loudspeaker 1 is $0$, so its weights stay at $0$. The fast array does not store $\mathbf{P}$. After these two steps the weights match. Dot the updated weights with the current reference

$$
y_0=0,\qquad y_1=0
$$

<a id="simulation"></a>
## 3. Simulation

Repository: https://github.com/liang-nian/anc.git

<a id="simulation-api"></a>
### 3.1 Code and the formulas it implements

`FakfCreate` builds the state from the number of references $P$, loudspeakers $L$, and error microphones $Q$, the control length $M$, the secondary-path order $M_s$, $\lambda$, $R$, $\delta$, and the process-noise variance $Q_\psi$ of the secondary state. Secondary paths are stored by microphone, loudspeaker, and tap. $Q_\psi$ enters only the initial Riccati recursion. It is not added at every sample. At $Q_\psi=0$ the initial gain of the delay-line block is $0$, and $R_e^{1/2}$ starts at $\sqrt{R}\,\mathbf{I}$. Weights are stored at index $(lP+p)M+k$, and $k=0$ is the current tap.

`FakfCore` is called once per sample. Inside, the steps follow section 1.

Push each reference into the extended taps, of length $M+1$. Then form each prediction error

$$
\varepsilon_q
=e_q-\sum_{l=0}^{L-1}\mathbf{c}_{ql}^{\mathsf T}\hat{\psi}_l
$$

Assemble the prearray. The upper left holds $R_e^{1/2}$ from the previous step. The top of the generator columns is the observation row applied to the generator: the weight block is multiplied by $s_{ql,0}\mathbf{r}$, and the delay-line block by $\mathbf{c}_{ql}$. The lower left is the normalized gain after the shift. The lower right is the generator after $\lambda^{-1/2}$, and those delay-line rows also send the inner product of the reference and the generator into the first bin of $\hat{\psi}_l$. Each generator column is rotated once against every row of the upper left: a $+1$ column uses a Givens rotation, and a $-1$ column uses a hyperbolic rotation. After the rotations, the new $R_e^{1/2}$, the normalized gain, and the generator are written out.

Solve $R_e^{-1/2}\boldsymbol{\varepsilon}$ from $R_e^{1/2}$, then update the weights and the delay line of each loudspeaker

$$
\begin{aligned}
\hat{\mathbf{w}}_l
&\leftarrow\lambda^{-1/2}\hat{\mathbf{w}}_l
+\sum_{q=0}^{Q-1}\mathbf{k}_{lq}\,\varepsilon_q\\
\hat{\psi}_{l,0}
&\leftarrow\sum_{q=0}^{Q-1}k_{\psi,lq,0}\,\varepsilon_q\\
\hat{\psi}_{l,j}
&\leftarrow\hat{\psi}_{l,j-1}
+\sum_{q=0}^{Q-1}k_{\psi,lq,j}\,\varepsilon_q
\end{aligned}
$$

In the code, $\mathbf{k}_{lq}$ and $\mathbf{k}_{\psi,lq}$ are the column of the normalized gain, after the rotations, multiplied by $R_e^{-1/2}$. The delay line keeps only the shift and the gain. The loudspeaker sample is not written into it again. Finally, dot the updated weights with the raw reference

$$
y_l=\hat{\mathbf{w}}_l^{\mathsf T}\mathbf{r}
$$

`FakfCopyWeights` copies only the control coefficients, ordered as loudspeaker, reference, tap. Tap index 0 is the current tap.

<a id="simulation-design"></a>
### 3.2 Simulation setup

The references, the clean target signals, $\mathbf{b}$, and the four secondary paths match [filtered RLS](Filtered-RLS). $f_s=2000\,\mathrm{Hz}$, $N_{\mathrm{sim}}=16000$, seed 7. $P=2$, $L=2$, $Q=2$, $M=8$, $M_s=3$. $\lambda=1$, $R=0.0625$, $\delta=1$, $Q_\psi=0$.

<a id="simulation-results"></a>
### 3.3 Simulation results

![12 Fast-array Kalman](images/12_fakf.png)

Waveforms are the last $150\,\mathrm{ms}$ of the record. Power curves are the error power over the whole $8\,\mathrm{s}$, after a $0.2\,\mathrm{s}$ moving average. Spectra use the last $4\,\mathrm{s}$. Error NMSE uses the last $2\,\mathrm{s}$. Coefficients are the values at the end of the run, compared with $\mathbf{b}$.

**Two reference signals.** The black trace is channel 0, about $-2.4$ to $3$. The blue trace is channel 1, about $-1.7$ to $2.4$. The order fluctuation is still there, with each channel's white noise on top.

**Two clean target signals.** Both are white noise of standard deviation 0.25. This stretch is about $-0.9$ to $0.7$.

**Two target signals.** Channel 0 is about $-3.4$ to $3.6$, and channel 1 is about $-2.2$ to $2.2$. Each is the reference after the primary path, plus the clean target signal. The primary path has already passed through the secondary path, and the two cross paths are included.

**Two error-power curves move toward the clean target.** The red and yellow traces quickly sit on the teal dashed line near $-12.1\,\mathrm{dB}$, then jitter around it. The dashed line is the average power of the two clean target signals.

**After convergence, the error on channel 0 sits on the clean target.** The purple trace is the target signal of channel 0. The red trace is the residual after cancellation, and the teal dashed trace is the clean target signal. The two overlap around $-0.9$ to $0.7$. Over the last $2\,\mathrm{s}$, the NMSE of channel 0 is $1.11\times 10^{-3}$, and channel 1 is $1.65\times 10^{-3}$.

**After the orders on channel 0 are cancelled, the spectrum that remains is the clean target.** The purple trace has four peaks at 40, 80, 120, and 160 Hz. The red trace and the teal dashed trace lie on one flat line, and the four peaks are gone.

**Four control filters converge to b.** Dots are $\mathbf{b}$ and crosses are the estimates. All four FIRs land on the dots. The coefficient NMSE is $5.86\times 10^{-4}$.

**Converged coefficients minus b.** Every tap stays inside $\pm 0.018$.

<a id="notes"></a>
## 4. Notes

<a id="note-1"></a>
### 4.1 Cost of the earlier simulations

Only the algorithms that include a secondary path are counted. The secondary paths in those earlier simulations are not all the same, so the numbers are only a rough picture of the cost. They are not a quantitative comparison.

Blue bars are the mean, and the red line is the standard deviation. The variance printed to the right of each bar is in μs².

![Per-sample cost of the algorithms that include a secondary path](images/cost_sample.png)

| Algorithm | Mean per sample / μs | Variance per sample / μs² |
| --- | --- | --- |
| Kalman filter | 26.14 | 18.45 |
| Filtered RLS | 5.61 | 10.85 |
| Fast-array Kalman | 4.92 | 11.35 |
| Fast-array RLS | 4.71 | 10.69 |
| FxLMS | 4.10 | 12.70 |
| Narrowband FxLMS | 2.81 | 6.83 |
| Frequency-domain FxLMS | 0.91 | 0.27 |
| Partitioned frequency-domain FxLMS | 0.90 | 0.24 |

The Kalman filter costs much more than the others. That is obvious from the algorithm itself. Why does it cost more than filtered RLS? As the earlier chapters said, the difference is where the secondary path is modeled. Filtered RLS only prefilters the reference. The Kalman filter puts the secondary path inside the model, so the path is expanded through the matrices, and that part of the cost grows with the square of the length.

<a id="note-2"></a>
### 4.2 Performance on one shared simulation

The signals and $\mathbf{b}$ match the [filtered RLS](Filtered-RLS) chapter. The secondary path keeps the longest delay of one frequency-domain block: the first 8 samples are 0, the last two samples are the original response, and $M_s=10$. $f_s=2000\,\mathrm{Hz}$, $N=16000$, seed 7. $P=L=Q=2$, the control length is $M=8$, and the frequency-domain block length is also 8. Each algorithm is tuned a little and the best result is kept. The narrowband algorithm is a different problem, so it is left out of this comparison. The performance baseline is the Wiener filter.

![Tuned parameters of each algorithm](images/perf_param.png)

![Error-power drop after one block of delay is left in](images/perf_cmp.png)

The curves are the average of the two error powers, then a $0.1\,\mathrm{s}$ moving average. The black dashed line is the Wiener filter. From the start of the record it sits on a floor near $-12\,\mathrm{dB}$. The coefficient error after convergence is $\hat{\mathbf{w}}-\mathbf{b}$, and the mean and variance are taken over every tap. The energy error over the last $2\,\mathrm{s}$ is, at each sample, the sum of the two squared errors minus the sum of the two squared clean target signals, then the mean and variance of that quantity over the interval. The Wiener filter's mean energy error is negative: solving over the whole record fits a little of the noise in the record as well.

![Convergence speed and the error after convergence](images/perf_err.png)

The simulation is a very clean one. The secondary path has no error, there is no physical delay, and there are no abnormal conditions or strong interference, so a performance gap is usually hard to see. From the other direction, a gap that still shows up in this comparison is likely a real difference between the algorithms. Convergence is fastest for the Kalman family, then the RLS family, then the LMS family. After convergence, the Kalman family and the RLS family both use second-order statistics, the same as the Wiener filter, and the residual is about the same order of magnitude. The LMS family is about an order of magnitude worse than the others, so it is at a disadvantage on performance as well. Why is it still the usual choice?

<a id="note-3"></a>
### 4.3 Cost on that same simulation

This section answers the question left in 4.2, by measuring the cost on the same simulation. The setup is still too clean: the filters are short, and the frequency-domain blocks are short, so it does not show the cost of a real production system. The relative gap is still visible.

Blue bars are the mean, and the red line is the standard deviation.

![Per-sample cost of this simulation](images/perf_time.png)

| Algorithm | Mean per sample / μs | Variance per sample / μs² |
| --- | --- | --- |
| Kalman filter | 65.30 | 30.79 |
| Filtered RLS | 5.28 | 8.23 |
| Fast-array Kalman | 4.89 | 8.95 |
| Fast-array RLS | 4.49 | 8.54 |
| FxLMS | 3.75 | 7.49 |
| Frequency-domain FxLMS | 0.86 | 0.15 |
| Partitioned frequency-domain FxLMS | 0.77 | 0.18 |

The cost differs by a large factor. This is still the clean setup, and every signal is short, so the gap is not as large as it becomes in practice. The cost of the RLS and Kalman families grows at least with the square of the signal length. The next figure is a measurement from a production project, with a filter of 256 taps, and the gap is obvious.

![Per-sample cost at a filter length of 256](images/perf_long.png)

Frequency-domain LMS costs less than time-domain LMS. That is expected. The LMS family also costs far less than the other algorithms, and that is why LMS is the one that gets used. If the sample rate is high, the path being modeled has a long delay and a long reverberation, and low-frequency cancellation is still required, 256 taps will not be enough. The cost of the RLS and Kalman families then grows to a very large number. There is a useful exception. In a vehicle the processing sample rate is usually low, the delay is usually not very long, and the reverberation is usually not severe. Low-frequency noise still has to come down, but those conditions are already enough to try the RLS and Kalman families. What is missing is a chip that can carry them.

<a id="note-4"></a>
### 4.4 Parameters

The parameters match the [Kalman filter](Kalman-Filter-ANC). There is nothing further to add.

---

Previous: [Kalman-Filter ANC](Kalman-Filter-ANC) · [中文](快速阵列卡尔曼) · [Home](Home)
