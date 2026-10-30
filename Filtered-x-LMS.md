# Filtered-x LMS

[中文](FxLMS) · [Home](Home)

Previous: [LMS](LMS-Algorithm) · Next: [Narrowband FxLMS](Narrowband-FxLMS)

## Contents

- [1. Signal model](#model)
- [2. Worked example](#example)
- [3. Simulation](#simulation)
  - [3.1 Code and the formulas it implements](#simulation-api)
  - [3.2 Simulation setup](#simulation-design)
  - [3.3 Simulation results](#simulation-results)
- [4. Notes](#notes)
  - [4.1 Why the update uses the error signal](#note-1)
  - [4.2 Stability in production](#note-2)
  - [4.3 Performance in production](#note-3)
  - [4.4 Why low-frequency cancellation is easier on a real system](#note-4)
  - [4.5 A pitfall when setting the simulated paths](#note-5)

The [LMS](LMS-Algorithm) notes point out a missing piece: the path from the loudspeaker to the cancellation point. Put that path into the model and the result is the filtered-x LMS algorithm, FxLMS. It is the classic ANC algorithm, and the first one that can actually be used in production. It is usually applied to broadband cancellation, for example automotive road-noise control (RNC). The model in this page is: a reference sensor picks up the reference, the algorithm computes a filter, the filtered reference is the loudspeaker signal, and that signal propagates to the error sensor at the cancellation point, where it adds in antiphase and cancels the noise. From here on, every location is named as a concrete sensor.

The derivations below follow my own simplified reading. They may not be fully rigorous.

<a id="model"></a>
## 1. Signal model

Start with one channel. The loudspeaker signal is the convolution of the control filter and the reference

$$
y(n)=\mathbf{w}(n)*x(n)
$$

The secondary path $\mathbf{s}(n)$ is the path from the loudspeaker to the error sensor. The cancelling signal that arrives at the error sensor is

$$
y'(n)=\mathbf{s}(n)*y(n)
$$

At the error sensor, the target signal minus this cancelling signal is

$$
e(n)=d(n)-y'(n)
$$

Convolution commutes and associates, so the secondary path can be moved onto the reference

$$
\begin{aligned}
y'(n)
&=\mathbf{s}(n)*\bigl(\mathbf{w}(n)*x(n)\bigr)\\
&=\mathbf{w}(n)*\bigl(\mathbf{s}(n)*x(n)\bigr)\\
&=\mathbf{w}(n)*x'(n)
\end{aligned}
$$

The filtered reference is the reference passed through the secondary path

$$
x'(n)=\mathbf{s}(n)*x(n)
$$

Write the convolution as an inner product of taps. The control filter has length $M$, and the filtered-reference taps are laid out at that length

$$
\begin{aligned}
y'(n)&=\mathbf{w}^{\mathsf T}(n)\mathbf{x}'(n)\\
\mathbf{x}'(n)
&=\begin{bmatrix}x'(n)&x'(n-1)&\cdots&x'(n-M+1)\end{bmatrix}^{\mathsf T}
\end{aligned}
$$

The error is back in the same form as LMS

$$
e(n)=d(n)-\mathbf{w}^{\mathsf T}\mathbf{x}'(n)
$$

Substitute this error into the [LMS](LMS-Algorithm) update and the FxLMS update drops out:

$$
\mathbf{w}(n+1)=\mathbf{w}(n)+\mu\, e(n)\mathbf{x}'(n)
$$

Summing from $\mathbf{w}(0)$ out to time $n$ is still an accumulated correlation. The inner product uses the filtered reference

$$
\mathbf{w}(n)=\mathbf{w}(0)+\mu\sum_{t=0}^{n-1}e(t)\mathbf{x}'(t)
$$

FxLMS is LMS. The algorithm input is not the reference itself, but the reference prefiltered by the secondary path. Apart from that extra prefiltering stage, every property of the core algorithm is the same as [LMS](LMS-Algorithm). What FxLMS learns is the linear filter of the path difference between the primary path and the secondary path.

With multiple channels there are $P$ references, $L$ loudspeakers, and $Q$ errors. The taps of reference $p$ are

$$
\mathbf{x}_p(n)
=\begin{bmatrix}x_p(n)&x_p(n-1)&\cdots&x_p(n-M+1)\end{bmatrix}^{\mathsf T}
$$

Loudspeaker $l$ sums the filtered references. The first subscript of $\mathbf{w}_{lp}$ is the loudspeaker, the second is the reference

$$
y_l(n)=\sum_{p=0}^{P-1}\mathbf{w}_{lp}^{\mathsf T}(n)\mathbf{x}_p(n)
$$

The secondary path $\mathbf{s}_{ql}$ runs from loudspeaker $l$ to error microphone $q$. The cancelling signal and the error at the cancellation point are

$$
\begin{aligned}
y'_q(n)
&=\sum_{l=0}^{L-1}\mathbf{s}_{ql}(n)*y_l(n)\\
e_q(n)
&=d_q(n)-y'_q(n)
\end{aligned}
$$

The filtered reference used in the update is the convolution of reference $p$ with $\mathbf{s}_{ql}$

$$
x'_{qlp}(n)=\mathbf{s}_{ql}(n)*x_p(n)
$$

Its tap vector is likewise laid out over $M$ samples. Each control filter receives the contribution of every error channel

$$
\mathbf{w}_{lp}(n+1)
=\mathbf{w}_{lp}(n)+\mu\sum_{q=0}^{Q-1}e_q(n)\,\mathbf{x}'_{qlp}(n)
$$

<a id="example"></a>
## 2. Worked example

Take one reference, one loudspeaker, and one error. The length is $M=2$, the secondary path has length $M_s=2$, and the step size is $\mu=1/2$. The secondary path and the 3-point input are

$$
\begin{aligned}
\mathbf{s}&=[1,\;1/2]^{\mathsf T}\\
x(n)&: 1,\;1,\;1\\
d(n)&: 1,\;1,\;1
\end{aligned}
\qquad n=0,1,2
$$

The coefficients start at $\mathbf{w}(0)=[0,\,0]^{\mathsf T}$. History that has not arrived yet is filled with 0.

At $n=0$ the reference taps are $[1,\,0]^{\mathsf T}$, and the loudspeaker history is also 0:

$$
\begin{aligned}
y(0)
&=0\cdot 1+0\cdot 0=0\\
y'(0)
&=1\cdot 0+\frac{1}{2}\cdot 0=0\\
e(0)
&=1-0=1\\
x'(0)
&=1\cdot 1+\frac{1}{2}\cdot 0=1\\
x'(-1)
&=0\\
\mathbf{w}(1)
&=\begin{bmatrix}0 \cr 0\end{bmatrix}+\frac{1}{2}\cdot 1\cdot\begin{bmatrix}1 \cr 0\end{bmatrix}
=\begin{bmatrix}1/2 \cr 0\end{bmatrix}
\end{aligned}
$$

At $n=1$ the reference taps are $[1,\,1]^{\mathsf T}$, and the previous loudspeaker sample is $y(0)=0$:

$$
\begin{aligned}
y(1)
&=\frac{1}{2}\cdot 1+0\cdot 1=\frac{1}{2}\\
y'(1)
&=1\cdot\frac{1}{2}+\frac{1}{2}\cdot 0=\frac{1}{2}\\
e(1)
&=1-\frac{1}{2}=\frac{1}{2}\\
x'(1)
&=1\cdot 1+\frac{1}{2}\cdot 1=\frac{3}{2}\\
x'(0)
&=1\\
\mathbf{w}(2)
&=\begin{bmatrix}1/2 \cr 0\end{bmatrix}+\frac{1}{2}\cdot\frac{1}{2}\cdot\begin{bmatrix}3/2 \cr 1\end{bmatrix}
=\begin{bmatrix}7/8 \cr 1/4\end{bmatrix}
\end{aligned}
$$

The vector added to the coefficients at this step is $[3/2,\,1]^{\mathsf T}$. The two entries are $x'(1)$ and $x'(0)$.

At $n=2$ the reference taps are still $[1,\,1]^{\mathsf T}$. The second tap of the secondary path multiplies $y(1)$, which is no longer zero:

$$
\begin{aligned}
y(2)
&=\frac{7}{8}\cdot 1+\frac{1}{4}\cdot 1=\frac{9}{8}\\
y'(2)
&=1\cdot\frac{9}{8}+\frac{1}{2}\cdot\frac{1}{2}=\frac{11}{8}\\
e(2)
&=1-\frac{11}{8}=-\frac{3}{8}\\
x'(2)
&=1\cdot 1+\frac{1}{2}\cdot 1=\frac{3}{2}\\
x'(1)
&=\frac{3}{2}\\
\mathbf{w}(3)
&=\begin{bmatrix}7/8 \cr 1/4\end{bmatrix}+\frac{1}{2}\cdot\Bigl(-\frac{3}{8}\Bigr)\cdot\begin{bmatrix}3/2 \cr 3/2\end{bmatrix}
=\begin{bmatrix}19/32 \cr -1/32\end{bmatrix}
\end{aligned}
$$

The last increment is $\frac{1}{2}\cdot\bigl(-\frac{3}{8}\bigr)\cdot\frac{3}{2}=-\frac{9}{32}$. Since $\frac{7}{8}=\frac{28}{32}$, subtracting it leaves $\frac{19}{32}$. Since $\frac{1}{4}=\frac{8}{32}$, subtracting it leaves $-\frac{1}{32}$.

<a id="simulation"></a>
## 3. Simulation

Repository: https://github.com/liang-nian/anc.git

<a id="simulation-api"></a>
### 3.1 Code and the formulas it implements

`FxlmsCreate` builds the state from the number of references $P$, loudspeakers $L$, errors $Q$, the control-filter length $M$, the secondary-path length $M_s$, and the step size $\mu$, and it copies in the secondary-path model. Coefficients, reference delay lines, and filtered-reference delay lines are all set to 0.

Control coefficients are stored at index $(lP+p)M+k$, and $k=0$ is the current tap. The secondary-path model is stored at $(qL+l)M_s+j$, and $j=0$ is the current tap. Filtered references are stored at $((qL+l)P+p)M+k$, and $k=0$ is the sample just filtered. The reference delay line is long enough to cover the longer of $M$ and $M_s$. The control filter reads the first $M$ samples, and the secondary-path model reads the first $M_s$ samples.

`FxlmsCore` is called once per sample. Inside, three steps run in order: prefilter the reference, update the coefficients with the error that was passed in, then compute the loudspeaker output with the updated coefficients.

`FxlmsPrefilter` pushes the new reference into the delay line, computes the current filtered-reference sample with the modeled secondary path, and pushes it into the corresponding delay line

$$
x'_{qlp}(n)=\sum_{j=0}^{M_s-1}s_{ql,j}\, x_p(n-j)
$$

`FxlmsUpdate` updates from the errors passed in this call and the filtered reference that was just pushed

$$
w_{lp,k}\leftarrow w_{lp,k}+\mu\sum_{q=0}^{Q-1}e_q\, x'_{qlp}(n-k)
$$

`FxlmsOutput` computes each loudspeaker signal from the updated coefficients and the reference delay line

$$
y_l=\sum_{p=0}^{P-1}\sum_{k=0}^{M-1}w_{lp,k}\, x_p(n-k)
$$

The simulation script measures the error outside the library, then calls `FxlmsCore`. When the loudspeaker history is 0, the error is the target signal itself

$$
\begin{aligned}
y'_q
&=\sum_{l=0}^{L-1}\sum_{j=0}^{M_s-1}s_{ql,j}\, y_l(n-j)\\
e_q
&=d_q-y'_q
\end{aligned}
$$

`FxlmsCopyWeights` copies out the current control coefficients. `FxlmsDestroy` frees the state.

<a id="simulation-design"></a>
### 3.2 Simulation setup

The sample rate is $f_s=2000\,\mathrm{Hz}$, $N=16000$, and the random seed is 7. There are $P=2$ references, $L=2$ loudspeakers, and $Q=2$ errors. Each control filter has length $M=8$, each secondary path has length $M_s=3$, and the step size is $\mu=0.004$.

The two references use the same orders as the LMS simulation, with the same amplitudes and phases, plus white noise of standard deviation 0.35 on each:

$$
\begin{aligned}
c_0(n)=&\sin(2\pi\cdot 40\, n/f_s)+0.7\sin(2\pi\cdot 80\, n/f_s)\\
&+0.45\sin(2\pi\cdot 120\, n/f_s)+0.25\sin(2\pi\cdot 160\, n/f_s)\\
c_1(n)=&0.75\sin(2\pi\cdot 40\, n/f_s+0.6)+0.55\sin(2\pi\cdot 80\, n/f_s+0.6)\\
&+0.30\sin(2\pi\cdot 120\, n/f_s+0.6)+0.20\sin(2\pi\cdot 160\, n/f_s+0.6)\\
x_p(n)=&c_p(n)+0.35\,g_p(n)
\end{aligned}
$$

$c_p(n)$ is the order signal, and $g_p(n)$ are independent unit-variance Gaussian white noises. The phase $0.6$ is in radians.

The four secondary paths are prescribed 3-tap FIRs. Sample 0 is 0, so the loudspeaker and the error sensor are one sample apart. The model used to filter the reference is exactly this true path:

$$
\begin{aligned}
\mathbf{s}_{00}&=[0,\,0.90,\,0.20]^{\mathsf T}\\
\mathbf{s}_{01}&=[0,\,0.15,\,0.05]^{\mathsf T}\\
\mathbf{s}_{10}&=[0,\,0.12,\,-0.04]^{\mathsf T}\\
\mathbf{s}_{11}&=[0,\,0.85,\,0.15]^{\mathsf T}
\end{aligned}
$$

The primary path from the reference to the cancellation point is a set of 8-tap filters passed through the secondary paths. That set of filters is the learning target

$$
\mathbf{h}_{qp}=\sum_{l=0}^{1}\mathbf{s}_{ql}*\mathbf{b}_{lp}
$$

$$
\begin{aligned}
\mathbf{b}_{00}&=[0.90,\,-0.55,\,0.35,\,-0.20,\,0.12,\,-0.06,\,0.03,\,-0.01]^{\mathsf T}\\
\mathbf{b}_{01}&=[0.40,\,0.22,\,-0.12,\,0.06,\,-0.03,\,0.01,\,0,\,0]^{\mathsf T}\\
\mathbf{b}_{10}&=[0.25,\,-0.18,\,0.10,\,-0.05,\,0.02,\,0,\,0,\,0]^{\mathsf T}\\
\mathbf{b}_{11}&=[0.80,\,-0.30,\,0.16,\,-0.08,\,0.04,\,-0.02,\,0.01,\,0]^{\mathsf T}
\end{aligned}
$$

After the convolution each primary path has 10 taps, and tap 0 is also 0:

$$
\begin{aligned}
\mathbf{h}_{00}&=[0,\,0.8475,\,-0.3295,\,0.211,\,-0.1125,\,0.0685,\,-0.029,\,0.015,\,-0.003,\,-0.002]^{\mathsf T}\\
\mathbf{h}_{01}&=[0,\,0.48,\,0.273,\,-0.055,\,0.026,\,-0.013,\,0.002,\,0.0025,\,0.0005,\,0]^{\mathsf T}\\
\mathbf{h}_{10}&=[0,\,0.3205,\,-0.2175,\,0.122,\,-0.0655,\,0.0319,\,-0.009,\,0.006,\,-0.0024,\,0.0004]^{\mathsf T}\\
\mathbf{h}_{11}&=[0,\,0.728,\,-0.1246,\,0.0678,\,-0.032,\,0.016,\,-0.0086,\,0.0051,\,0.0015,\,0]^{\mathsf T}
\end{aligned}
$$

The clean target signal $u_q(n)$ is the part at the target that did not propagate from the reference. The two channels are independent, with standard deviation 0.25, and they are unrelated to the references:

$$
d_q(n)=\sum_{p=0}^{1}\mathbf{h}_{qp}(n)*x_p(n)+u_q(n)
$$

The loudspeaker signals $y_l(n)$ are produced sample by sample by the control filters, then passed through the true secondary paths

$$
\begin{aligned}
y'_q(n)&=\sum_{l=0}^{1}\mathbf{s}_{ql}(n)*y_l(n)\\
e_q(n)&=d_q(n)-y'_q(n)
\end{aligned}
$$

The coefficients start at 0. Cascading $\mathbf{b}_{lp}$ with the secondary path produces $\mathbf{h}_{qp}$, so there is a set of control coefficients that cancels the component coming from the reference. The step size stays at $0.004$, the coefficients still jitter around that set, and the error sits a bit above $u_q$.

<a id="simulation-results"></a>
### 3.3 Simulation results

![Multichannel FxLMS](images/03_fxlms.png)

Titles and axis labels in the figure are Chinese. The panel titles below are the English equivalents.

Waveforms are the last $150\,\mathrm{ms}$. The power curves are the error power over the whole $8\,\mathrm{s}$, after a $0.2\,\mathrm{s}$ moving average. Spectra use the last $4\,\mathrm{s}$. Error NMSE uses the last $2\,\mathrm{s}$. Coefficients are the values after the whole run, compared with $\mathbf{b}_{lp}$.

**Two reference signals.** The black trace is channel 0, roughly from $-2.4$ to $3$. The blue trace is channel 1, roughly from $-1.7$ to $2.3$. The order undulation is still there, with each channel's white noise on top.

**Two clean target signals.** Both are white noise of standard deviation 0.25. This segment runs roughly from $-0.9$ to $0.7$.

**Two target signals.** Channel 0 runs roughly from $-3.4$ to $3.6$, and channel 1 from $-2.2$ to $2.2$. Each contains the references after their primary paths, plus the clean target signal.

**The two error powers settle onto the clean target signals.** The red trace falls from about $-6\,\mathrm{dB}$, and the yellow trace from about $-7.7\,\mathrm{dB}$, toward the teal dashed line at $-12\,\mathrm{dB}$. The dashed line is the average power of the two clean target signals. At the start the coefficients are still 0 and the cascade has not been built, so the error power is above that line.

**After convergence, the channel-0 error lies on the clean target signal.** The purple trace is still the channel-0 target. The red trace is $e_0$, the teal dashed trace is $u_0$, and the two overlap roughly from $-0.9$ to $0.7$. Over the last $2\,\mathrm{s}$, the NMSE of $e_0$ against $u_0$ is $3.50\times 10^{-2}$. The NMSE of channel 1 over the same interval is $2.67\times 10^{-2}$.

**Once the orders on channel 0 are cancelled, the remaining spectrum is the clean target signal.** The purple trace has four peaks at 40, 80, 120, and 160 Hz, about 43, 39, 36, and 32 dB, with the highest near 43 dB. The broadband floor between the peaks is about 15 dB. The red trace and the teal dashed trace lie on a flat line near 11 dB, and the four peaks are gone.

**The four control filters converge to b.** Dots are $\mathbf{b}_{lp}$, crosses are the control coefficients after $8\,\mathrm{s}$, and each filter uses one color. The four groups from left to right are $(l,p)=(0,0)$, $(0,1)$, $(1,0)$, $(1,1)$. The crosses land on the dots. The coefficient NMSE against $\mathbf{b}_{lp}$ is $1.96\times 10^{-3}$.

**Converged coefficients minus b.** The same colors show the converged coefficients minus $\mathbf{b}_{lp}$. The largest difference on one sample is about $0.024$, on loudspeaker 1, reference 0, tap $k=1$.

<a id="notes"></a>
## 4. Notes

<a id="note-1"></a>
### 4.1 Why the update uses the error signal

In a real installation we place error sensors and measure the residual after superposition directly, so using that error in the update matches the hardware. Using the error directly is a large advantage for the arithmetic, and a large disadvantage for analysis. We cannot accurately recover the original noise, so it is hard to tell whether the system is currently cancelling or amplifying.

<a id="note-2"></a>
### 4.2 Stability in production

Performance without stability is meaningless. An ANC system is a playback system. An anomaly in the algorithm is played in full and becomes a serious artifact; in an extreme case it can affect hearing. Stability is an old and difficult problem. In a path measurement or in AEC you can look directly at whether the original noise decayed. ANC cannot do that, so stability has to be watched from other properties, and that watching is not allowed to disturb the performance much.

Classic stability problems include sensor faults, a changing environment, a changing noise, and parameters sitting on a threshold. The stability problems that show up in a real environment are almost impossible to list exhaustively. In a vehicle, even locating the problem is hard. There are many general strategies. WebRTC AEC, for example, adds a shadow filter as a stability monitor and tries to control stability from the single viewpoint of the filter update, avoiding a pile of monitors on other dimensions. It works quite well.

<a id="note-3"></a>
### 4.3 Performance in production

Stability without performance is worthless, so performance has to be part of the design. A real system, especially a vehicle, has long secondary and primary paths, many acoustic cavities, and many candidate error sensors and reference-sensor locations. Move to a different product and the differences are large. Performance cannot be left out.

Classic performance problems include coherence, sensor matching, and filter length. Some are straightforward. Take sensor matching. The FxLMS cost drives the combined error of every error sensor down. If the microphone placement is poor, under some conditions one error sensor can pick up far less energy than the others. The algorithm then raises the signal at that sensor in order to push the noise at the other locations still lower, and part of the zone gets louder. The direct fix is to change the placement until the levels balance. There are other fixes as well.

Other problems are less obvious. The eigenvalues and the condition number of the reference autocorrelation, mentioned earlier, are an example. Sometimes a good global convergence just will not appear, and the cause can sit here. There are many algorithmic remedies. The classic one is the per-bin power normalization WebRTC uses in the frequency domain.

These stability and performance problems keep showing up in production. Solving them takes more than the algorithm. It takes the whole system. That ability, and the experience behind it, is where the value of the work sits.

<a id="note-4"></a>
### 4.4 Why low-frequency cancellation is easier on a real system

I think about this from the signal error. A real system always converges with some error left. A low-frequency wavelength is long. In a vehicle the whole cabin is only about one wavelength, so a small error still cancels on that same wave. At high frequency the path may contain dozens of wavelengths, and in the extreme the accumulated error flips the waveform into phase with the noise.

Take the speed of sound as $340\,\mathrm{m/s}$ and the distance as $3.4\,\mathrm{m}$. Both plots use the same relative frequency error $\delta f/f=2.5\%$. The cancelling signal starts in antiphase with the noise. The phase error is

$$
\delta\varphi=2\pi\frac{\delta f}{f}\frac{x}{\lambda}
$$

It is proportional to the number of wavelengths $x/\lambda$ laid along the path.

![The same frequency error on one wavelength and on twenty](images/04_wavelength.png)

Titles and axis labels in the figure are Chinese. The panel titles below are the English equivalents.

**100 Hz, one wavelength in 3.4 m, frequency 2.5% high.** The wavelength at 100 Hz is 3.4 m, so the path holds one wavelength. Purple is the noise, red is the cancelling signal with the frequency 2.5% high, the solid teal trace is the residual after they cancel, and the dashed teal trace is the residual envelope. At the end the phase is off by only $9^\circ$, the residual amplitude is about 0.16, the purple and red traces still oppose each other, and cancellation is still happening.

**2000 Hz, twenty wavelengths in the same 3.4 m, frequency again 2.5% high.** The same 3.4 m now holds 20 wavelengths. At the end the phase error reaches $180^\circ$, red and purple are in phase, and the residual amplitude reaches 2, so the noise is amplified. The dashed envelope opens from 0 to $\pm 2$. The error accumulates one wavelength at a time.

<a id="note-5"></a>
### 4.5 A pitfall when setting the simulated paths

What does FxLMS actually learn? The difference of the primary path relative to the secondary path. When designing a simulation, the best way to build the primary path is not to write it down directly. Write the difference path first, then convolve to get the primary path. The converged filter can then be compared directly.

That is not enough by itself. It is tempting to set the secondary path to an ideal pass-through, or to some arbitrary coefficients. The algorithm will not converge. The pipeline here imitates a real production system, so the secondary path from output back to input must contain a delay. There has to be at least one sample of delay. That is why the first tap of the secondary path is set to 0 in the simulation.

---

Previous: [LMS](LMS-Algorithm) · Next: [Narrowband FxLMS](Narrowband-FxLMS) · [中文](FxLMS) · [Home](Home)
