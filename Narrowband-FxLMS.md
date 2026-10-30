# Narrowband FxLMS

[中文](窄带-FxLMS) · [Home](Home)

Previous: [Filtered-x LMS](Filtered-x-LMS) · Next: [Frequency-Domain FxLMS](Frequency-Domain-FxLMS)

## Contents

- [1. Signal model](#model)
- [2. Worked example](#example)
- [3. Simulation](#simulation)
  - [3.1 Code and the formulas it implements](#simulation-api)
  - [3.2 Simulation setup](#simulation-design)
  - [3.3 Simulation results](#simulation-results)
- [4. Notes](#notes)
  - [4.1 Orders and harmonics](#note-1)
  - [4.2 What is gained and lost when the reference has no waveform](#note-2)
  - [4.3 What LMS is actually doing](#note-3)
  - [4.4 Narrowband convergence speed](#note-4)
  - [4.5 Generating the reference](#note-5)

For noise that is mostly harmonics and their multiples, such as engine noise or compressor noise, a specialized narrowband active-noise algorithm can be used. This page follows Sen M. Kuo and Dennis R. Morgan, *Active Noise Control Systems: Algorithms and DSP Implementations*. The model is: a reference sensor provides the target frequency, sine and cosine references are synthesized from that frequency, an error sensor provides the error, and the two go into narrowband FxLMS. The secondary sound is played from the loudspeaker, propagates through the secondary path, and cancels at the error sensor.

The derivations below follow my own simplified reading. They may not be fully rigorous.

<a id="model"></a>
## 1. Signal model

Start with one channel and one angular frequency $\omega$. The cosine and sine are

$$
\begin{aligned}
x_c(n)&=\cos(\omega n)\\
x_s(n)&=\sin(\omega n)
\end{aligned}
$$

The goal is to cancel the noise at this frequency. Under the model, every propagation path is linear, so the frequency itself does not change. Two coefficients can then synthesize any amplitude and phase at that frequency, and the loudspeaker signal should be

$$
y(n)=w_c(n)\,x_c(n)+w_s(n)\,x_s(n)
$$

The secondary path $\mathbf{s}(n)$ is the path from the loudspeaker to the error sensor. The cancelling signal that arrives at the error sensor is

$$
y'(n)=\mathbf{s}(n)*y(n)
$$

At the error sensor, the target signal minus this cancelling signal is

$$
e(n)=d(n)-y'(n)
$$

By the convolution formula, move the secondary path onto the cosine and the sine

$$
\begin{aligned}
y'(n)
&=\mathbf{s}(n)*\bigl(w_c(n)\,x_c(n)+w_s(n)\,x_s(n)\bigr)\\
&=w_c(n)\,x'_c(n)+w_s(n)\,x'_s(n)
\end{aligned}
$$

The filtered references are the two references, each passed through the secondary path

$$
\begin{aligned}
x'_c(n)&=\mathbf{s}(n)*x_c(n)\\
x'_s(n)&=\mathbf{s}(n)*x_s(n)
\end{aligned}
$$

The error is

$$
e(n)=d(n)-w_c(n)\,x'_c(n)-w_s(n)\,x'_s(n)
$$

Treat $[x'_c(n),\,x'_s(n)]^{\mathsf T}$ as the reference vector from the [LMS](LMS-Algorithm) page. The two coefficients update as

$$
\begin{aligned}
w_c(n+1)&=w_c(n)+\mu\, e(n)\,x'_c(n)\\
w_s(n+1)&=w_s(n)+\mu\, e(n)\,x'_s(n)
\end{aligned}
$$

With several orders, several loudspeakers, and several errors, write the $i$-th angular frequency as $\omega_i$. The cosine and sine are $x_{c,i}(n)$ and $x_{s,i}(n)$. The first subscript of $w_{c,li}$ and $w_{s,li}$ is the loudspeaker, the second is the order. Loudspeaker $l$ is

$$
y_l(n)=\sum_{i=0}^{I-1}\bigl(w_{c,li}(n)\,x_{c,i}(n)+w_{s,li}(n)\,x_{s,i}(n)\bigr)
$$

The secondary path $\mathbf{s}_{ql}$ runs from loudspeaker $l$ to error microphone $q$. The cancelling signal and the error at the cancellation point are

$$
\begin{aligned}
y'_q(n)&=\sum_{l=0}^{L-1}\mathbf{s}_{ql}(n)*y_l(n)\\
e_q(n)&=d_q(n)-y'_q(n)
\end{aligned}
$$

The filtered references are the convolution of order $i$ with $\mathbf{s}_{ql}$

$$
\begin{aligned}
x'_{c,qli}(n)&=\mathbf{s}_{ql}(n)*x_{c,i}(n)\\
x'_{s,qli}(n)&=\mathbf{s}_{ql}(n)*x_{s,i}(n)
\end{aligned}
$$

Each coefficient receives the contribution of every error channel

$$
\begin{aligned}
w_{c,li}(n+1)
&=w_{c,li}(n)+\mu\sum_{q=0}^{Q-1}e_q(n)\,x'_{c,qli}(n)\\
w_{s,li}(n+1)
&=w_{s,li}(n)+\mu\sum_{q=0}^{Q-1}e_q(n)\,x'_{s,qli}(n)
\end{aligned}
$$

<a id="example"></a>
## 2. Worked example

Take one order, one loudspeaker, and one error. The secondary path has length $M_s=2$, and the step size is $\mu=1/2$. The secondary path and the 3-point input are

$$
\begin{aligned}
\mathbf{s}&=[1,\;1/2]^{\mathsf T}\\
x_c(n)&: 1,\;0,\;-1\\
x_s(n)&: 0,\;1,\;0\\
d(n)&: 1,\;1,\;1
\end{aligned}
\qquad n=0,1,2
$$

These three cosine and sine samples are $\omega=\pi/2$ evaluated from $n=0$. The coefficients start at $w_c(0)=0$ and $w_s(0)=0$. History that has not arrived yet is filled with 0.

At $n=0$ the loudspeaker history is 0:

$$
\begin{aligned}
y(0)
&=0\cdot 1+0\cdot 0=0\\
y'(0)
&=1\cdot 0+\frac{1}{2}\cdot 0=0\\
e(0)
&=1-0=1\\
x'_c(0)
&=1\cdot 1+\frac{1}{2}\cdot 0=1\\
x'_s(0)
&=1\cdot 0+\frac{1}{2}\cdot 0=0\\
w_c(1)
&=0+\frac{1}{2}\cdot 1\cdot 1=\frac{1}{2}\\
w_s(1)
&=0+\frac{1}{2}\cdot 1\cdot 0=0
\end{aligned}
$$

At $n=1$ the previous loudspeaker sample is $y(0)=0$:

$$
\begin{aligned}
y(1)
&=\frac{1}{2}\cdot 0+0\cdot 1=0\\
y'(1)
&=1\cdot 0+\frac{1}{2}\cdot 0=0\\
e(1)
&=1-0=1\\
x'_c(1)
&=1\cdot 0+\frac{1}{2}\cdot 1=\frac{1}{2}\\
x'_s(1)
&=1\cdot 1+\frac{1}{2}\cdot 0=1\\
w_c(2)
&=\frac{1}{2}+\frac{1}{2}\cdot 1\cdot\frac{1}{2}=\frac{3}{4}\\
w_s(2)
&=0+\frac{1}{2}\cdot 1\cdot 1=\frac{1}{2}
\end{aligned}
$$

At $n=2$ the current tap of the secondary path multiplies $y(2)$, and the previous sample $y(1)$ is still 0:

$$
\begin{aligned}
y(2)
&=\frac{3}{4}\cdot(-1)+\frac{1}{2}\cdot 0=-\frac{3}{4}\\
y'(2)
&=1\cdot\Bigl(-\frac{3}{4}\Bigr)+\frac{1}{2}\cdot 0=-\frac{3}{4}\\
e(2)
&=1-\Bigl(-\frac{3}{4}\Bigr)=\frac{7}{4}\\
x'_c(2)
&=1\cdot(-1)+\frac{1}{2}\cdot 0=-1\\
x'_s(2)
&=1\cdot 0+\frac{1}{2}\cdot 1=\frac{1}{2}\\
w_c(3)
&=\frac{3}{4}+\frac{1}{2}\cdot\frac{7}{4}\cdot(-1)=-\frac{1}{8}\\
w_s(3)
&=\frac{1}{2}+\frac{1}{2}\cdot\frac{7}{4}\cdot\frac{1}{2}=\frac{15}{16}
\end{aligned}
$$

The cosine increment at this step is $\frac{1}{2}\cdot\frac{7}{4}\cdot(-1)=-\frac{7}{8}$. Since $\frac{3}{4}=\frac{6}{8}$, subtracting it leaves $-\frac{1}{8}$. The sine increment is $\frac{1}{2}\cdot\frac{7}{4}\cdot\frac{1}{2}=\frac{7}{16}$. Since $\frac{1}{2}=\frac{8}{16}$, adding it leaves $\frac{15}{16}$.

<a id="simulation"></a>
## 3. Simulation

Repository: https://github.com/liang-nian/anc.git

<a id="simulation-api"></a>
### 3.1 Code and the formulas it implements

`NbfxlmsCreate` builds the state from the number of orders $I$, loudspeakers $L$, errors $Q$, the secondary-path length $M_s$, and the step size $\mu$. It copies in the secondary-path model and records each order $o_i$. The orders are fixed at construction and are not changed later. The cosine and sine coefficients, and both reference delay lines, are set to 0. The cosine generator starts at 1 and the sine generator starts at 0, which is $\cos 0$ and $\sin 0$ at $n=0$.

A coefficient pair is stored at index $(lI+i)2+c$. $c=0$ is the cosine coefficient and $c=1$ is the sine coefficient. The secondary-path model is stored at $(qL+l)M_s+j$, and $j=0$ is the current tap. Filtered references are stored at $(qL+l)I+i$, because each coefficient multiplies only the current cosine or sine, so each order keeps only the current sample. The reference delay line has length $M_s$.

The fundamental angular frequency $\omega_0$ is passed in from outside on every sample, in rad/sample. The angular frequency of order $i$ at that sample is

$$
\omega_i(n)=o_i\,\omega_0(n)
$$

The library rotates the generators by this angular frequency and advances them one step

$$
\begin{aligned}
x_c(n+1)&=\cos(\omega_i(n))\, x_c(n)-\sin(\omega_i(n))\, x_s(n)\\
x_s(n+1)&=\sin(\omega_i(n))\, x_c(n)+\cos(\omega_i(n))\, x_s(n)
\end{aligned}
$$

`NbfxlmsCore` is called once per sample, with the $\omega_0$ of that sample. Inside, three steps run in order: synthesize the references and prefilter them, update the coefficients with the error that was passed in, then compute the loudspeaker output with the updated coefficients.

`NbfxlmsPrefilter` takes the current cosine and sine, pushes them into the delay line, and computes the filtered references with the modeled secondary path

$$
\begin{aligned}
x'_{c,qli}(n)&=\sum_{j=0}^{M_s-1}s_{ql,j}\, x_{c,i}(n-j)\\
x'_{s,qli}(n)&=\sum_{j=0}^{M_s-1}s_{ql,j}\, x_{s,i}(n-j)
\end{aligned}
$$

`NbfxlmsUpdate` updates from the errors passed in this call and the filtered references just computed

$$
\begin{aligned}
w_{c,li}
&\leftarrow w_{c,li}+\mu\sum_{q=0}^{Q-1}e_q\, x'_{c,qli}(n)\\
w_{s,li}
&\leftarrow w_{s,li}+\mu\sum_{q=0}^{Q-1}e_q\, x'_{s,qli}(n)
\end{aligned}
$$

`NbfxlmsOutput` computes each loudspeaker signal from the updated coefficients and the cosine and sine of this sample

$$
y_l=\sum_{i=0}^{I-1}\bigl(w_{c,li}\, x_{c,i}(n)+w_{s,li}\, x_{s,i}(n)\bigr)
$$

The simulation script measures the error outside the library, then calls `NbfxlmsCore`. When the loudspeaker history is 0, the error is the target signal itself

$$
\begin{aligned}
y'_q
&=\sum_{l=0}^{L-1}\sum_{j=0}^{M_s-1}s_{ql,j}\, y_l(n-j)\\
e_q
&=d_q-y'_q
\end{aligned}
$$

`NbfxlmsCopyWeights` copies out the current cosine and sine coefficients. `NbfxlmsDestroy` frees the state.

<a id="simulation-design"></a>
### 3.2 Simulation setup

The sample rate is $f_s=2000\,\mathrm{Hz}$, $N=16000$, and the random seed is 7. The orders are fixed at construction as $o_i=1,2,3,4$. The fundamental is $f_0=40\,\mathrm{Hz}$, and every sample is given $\omega_0=2\pi f_0/f_s$, so the four orders sit at 40, 80, 120, and 160 Hz. There are $L=2$ loudspeakers and $Q=2$ errors. The secondary-path length is $M_s=3$, and the step size is $\mu=0.01$.

The four secondary paths are the same set as in the [FxLMS](Filtered-x-LMS) simulation. Tap 0 is 0, so the loudspeaker and the error sensor are one sample apart. The model used to filter the reference is exactly this true path:

$$
\begin{aligned}
\mathbf{s}_{00}&=[0,\,0.90,\,0.20]^{\mathsf T}\\
\mathbf{s}_{01}&=[0,\,0.15,\,0.05]^{\mathsf T}\\
\mathbf{s}_{10}&=[0,\,0.12,\,-0.04]^{\mathsf T}\\
\mathbf{s}_{11}&=[0,\,0.85,\,0.15]^{\mathsf T}
\end{aligned}
$$

Each order is given cosine and sine coefficients in advance. The ideal loudspeaker signal is synthesized from these coefficients and the same cosine and sine generators used inside the library, then passed through the secondary path. That produces the order component that arrives at the cancellation point. The subscript order is loudspeaker, then order. Inside the brackets the cosine comes first, then the sine:

$$
\begin{aligned}
\mathbf{b}_{0}&=
\begin{bmatrix}
0.70&-0.25 \cr 
0.45&0.20 \cr 
0.25&-0.10 \cr 
0.12&0.05
\end{bmatrix}\\
\mathbf{b}_{1}&=
\begin{bmatrix}
0.30&0.40 \cr 
-0.15&0.28 \cr 
0.10&0.16 \cr 
-0.06&0.08
\end{bmatrix}
\end{aligned}
$$

Rows from top to bottom are 40, 80, 120, and 160 Hz.

The clean target signal $u_q(n)$ is the part at the target that did not propagate from these orders. The two channels are independent, with standard deviation 0.25, and they are unrelated to the synthesized references:

$$
d_q(n)=\sum_{l=0}^{1}\mathbf{s}_{ql}(n)*y_l^{\star}(n)+u_q(n)
$$

$y_l^{\star}$ is the ideal loudspeaker signal synthesized from $\mathbf{b}_l$. The coefficients start at 0. Passing $\mathbf{b}$ through the secondary path produces the order component at the cancellation point, so this set of cosine and sine coefficients can cancel it. The step size stays at $0.01$, the coefficients still jitter around $\mathbf{b}$, and the error sits a bit above $u_q$.

<a id="simulation-results"></a>
### 3.3 Simulation results

![Multichannel narrowband FxLMS](images/05_nbfxlms.png)

Titles and axis labels in the figure are Chinese. The panel titles below are the English equivalents.

Waveforms are the last $150\,\mathrm{ms}$. The power curves are the error power over the whole $8\,\mathrm{s}$, after a $0.2\,\mathrm{s}$ moving average. Spectra use the last $4\,\mathrm{s}$. Error NMSE uses the last $2\,\mathrm{s}$. Coefficients are the values after the whole run, compared with $\mathbf{b}$.

**Cosine references at the fundamental and the second order.** The black trace is 40 Hz and the blue trace is 80 Hz. Both run from $-1$ to $1$. The references are synthesized inside the library.

**Two clean target signals.** Both are white noise of standard deviation 0.25. This segment runs roughly from $-0.8$ to $0.8$.

**Two target signals.** Channel 0 runs roughly from $-1.4$ to $2.4$, and channel 1 from $-1.2$ to $1.4$. Each contains the four orders after the ideal coefficients and the secondary paths, plus the clean target signal.

**The two error powers settle onto the clean target signals.** The red trace falls from about $-7.6\,\mathrm{dB}$, and the yellow trace from about $-9.5\,\mathrm{dB}$, toward the teal dashed line at $-12\,\mathrm{dB}$. The dashed line is the average power of the two clean target signals. At the start the coefficients are still 0 and the orders have not been cancelled, so the error power is above that line.

**After convergence, the channel-0 error lies on the clean target signal.** The purple trace is still the channel-0 target. The red trace is $e_0$, the teal dashed trace is $u_0$, and the two overlap roughly from $-0.8$ to $0.8$. Over the last $2\,\mathrm{s}$, the NMSE of $e_0$ against $u_0$ is $2.69\times 10^{-2}$. The NMSE of channel 1 over the same interval is $2.15\times 10^{-2}$.

**Once the orders on channel 0 are cancelled, the remaining spectrum is the clean target signal.** The purple trace has four peaks at 40, 80, 120, and 160 Hz, about 40, 36, 31, and 25 dB. The broadband floor away from the peaks is about 11 dB, the same floor as the clean target signal. The red trace and the teal dashed trace lie on that floor, and the four peaks are gone.

**Cosine and sine coefficients of each order converge to b.** In each group the cosine coefficient is on the left and the sine coefficient is on the right. Dots are $\mathbf{b}$, crosses are the coefficients after $8\,\mathrm{s}$, and each group uses one color. The eight groups from left to right are the four frequencies of loudspeaker 0, then the four frequencies of loudspeaker 1. The crosses land on the dots. The coefficient NMSE against $\mathbf{b}$ is $4.45\times 10^{-3}$.

**Converged coefficients minus b.** The same colors show the converged coefficients minus $\mathbf{b}$. The largest difference is about $0.045$, the cosine coefficient of loudspeaker 1 at 160 Hz.

<a id="notes"></a>
## 4. Notes

<a id="note-1"></a>
### 4.1 Orders and harmonics

The number of orders is not the same kind of count as the number of error sensors, loudspeakers, or reference sensors. Those three belong to one system and they are coupled. Different orders belong to separate systems. In practice the orders do not have to be integer harmonics; they can be any set of tones that together make a compound wave. Each frequency can be controlled on its own, with its own control policy, and the performance can be better for it. In that sense it is already close to the per-bin control of a frequency-domain algorithm, which is an advantage over broadband control.

<a id="note-2"></a>
### 4.2 What is gained and lost when the reference has no waveform

Narrowband FxLMS and broadband FxLMS differ in kind. A broadband reference carries frequency, amplitude, and phase. A narrowband reference carries only frequency. Broadband control therefore learns the propagation path of the noise. Narrowband control does not. It only tries to fit the amplitude and phase of the target noise. Earlier pages noted that the noise path of an ANC system cannot be treated as linear and time-invariant. Over a short time, though, something like 60 ms, the path is stable in most cases, and over a long time the converged coefficients do not swing to an extreme. From that point of view broadband ANC has more room to optimize. On performance, for example, a more widely usable set of coefficients can be learned in advance and used as the initial value, which shortens the time to converge and to take effect.

Narrowband ANC is still worth having, because of cost. It only needs a frequency as the reference. In the extreme, one tachometer is enough, and most machines already have one, so the extra cost is almost zero. Narrowband ANC can also be trimmed further, cutting compute and memory by a large amount. On an embedded target whose resources are extremely tight, that is valuable.

<a id="note-3"></a>
### 4.3 What LMS is actually doing

How does LMS cancel noise? The frequency domain makes the physical meaning clearer. The LMS update term is the correlation of the error and the reference. What is a correlation? It is a transposed convolution. Write the correlation as a convolution and the reference is reversed in time. $\tilde{x}(n)=x(-n)$

$$
\sum_{n}e(n)\,x(n-k)=(e*\tilde{x})(k)
$$

What is a convolution? A product in the frequency domain. What is a reversal? A conjugate in the frequency domain. After a real signal is reversed, its spectrum is conjugated, which gives the frequency-domain correlation

$$
\begin{aligned}
E(\omega)X^*(\omega)
&=|E(\omega)||X(\omega)|\,e^{j\bigl(\phi_E(\omega)-\phi_X(\omega)\bigr)}
\end{aligned}
$$

The correlation of two signals is the product of their spectral magnitudes and the difference of their phases. LMS then updates to compensate, until the theoretical error is 0.

<a id="note-4"></a>
### 4.4 Narrowband convergence speed

In actual use, narrowband ANC converges very fast. Following the earlier derivation, a unit-amplitude cosine and sine pair has the long-term average

$$
E\left[
\begin{bmatrix}\cos(\omega n) \cr \sin(\omega n)\end{bmatrix}
\begin{bmatrix}\cos(\omega n)&\sin(\omega n)\end{bmatrix}
\right]
=\frac{1}{2}\mathbf{I}
$$

The two eigenvalues are equal, both $\lambda=1/2$. The average coefficient error contracts by $(1-\mu/2)^n$, and the time constant is about

$$
\tau=\frac{2}{\mu}
$$

samples. In the simulation $\mu=0.01$, which is about 200 samples. At $f_s=2000\,\mathrm{Hz}$ that is about $0.1\,\mathrm{s}$.

After the secondary path multiplies this reference pair by $|S(e^{j\omega})|$, the eigenvalues become $|S(e^{j\omega})|^2/2$, and the time constant is

$$
\tau=\frac{2}{\mu\,|S(e^{j\omega})|^2}
$$

Amplitude and phase share that one time constant. That is an advantage, and it is also why the loop is easier to disturb from outside. The frequency reference of narrowband ANC is usually taken from a tachometer, and that signal is almost free of interference. The phase and amplitude, however, come entirely from the error sensor, and the error sensor is usually a microphone. Unlike a tachometer, a microphone is easily disturbed by the environment. If that disturbance contains the target frequency, an artifact appears just as quickly as the convergence. That makes stability control harder. The corresponding advantage is that a single tone is easy to detect, so with a suitable policy narrowband control can in fact be the easier of the two.

<a id="note-5"></a>
### 4.5 Generating the reference

The reference is computed from the harmonic oscillator recurrence, usually in float. As time goes on, that recurrence adds products of floating-point numbers whose magnitudes differ a great deal, the precision error appears, and the error keeps accumulating. A real application has to deal with this. I took a shortcut here and used double.

---

Previous: [Filtered-x LMS](Filtered-x-LMS) · Next: [Frequency-Domain FxLMS](Frequency-Domain-FxLMS) · [中文](窄带-FxLMS) · [Home](Home)
