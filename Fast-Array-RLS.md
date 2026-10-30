# Fast-array RLS

[中文](快速阵列-RLS) · [Home](Home)

Previous: [Filtered RLS](Filtered-RLS) · Next: [Kalman-Filter ANC](Kalman-Filter-ANC)

## Contents

- [1. Signal model](#model)
- [2. Worked example](#example)
- [3. Simulation](#simulation)
  - [3.1 Code and the formulas it implements](#simulation-api)
  - [3.2 Simulation setup](#simulation-design)
  - [3.3 Simulation results](#simulation-results)
- [4. Notes](#notes)
  - [4.1 A $2\times 3$ example for $\Theta$](#note-1)
  - [4.2 Parameters](#note-2)

After the matrix inversion lemma has replaced the inverse by the inverse of the autocorrelation, each loudspeaker still stores a full $\mathbf{P}$ and multiplies it by the filtered reference to get the gain. The form is recursive, but the cost is still very large.

The autocorrelation is an expectation on paper. In an application it is a time series. The delay line shifts by one sample, and the taps that remain inside the window were already computed at the previous sample. After they are aligned by the shift, they can be reused. The only samples that do not line up are the one that just entered and the one that just left the window. Only those two have to be updated. The full matrix does not. That is the fast-array RLS algorithm.

The reference is R. Fraanje, A. H. Sayed, M. Verhaegen, and N. J. Doelman, *A fast-array Kalman filter solution to active noise control*, *International Journal of Adaptive Control and Signal Processing*, 2005, 19(2–3): 125–152.

The derivations below follow my own simplified reading. They may not be fully rigorous.

<a id="model"></a>
## 1. Signal model

**Symbols**

![Symbols](images/farls_sym.png)

The figure is a Chinese glossary of the symbols used below.

Write down the recursion derived above. For one reference of length $M$,

$$
\begin{aligned}
\mathbf{k}
&=\frac{\mathbf{P}_{-}\mathbf{x}'}{\lambda+(\mathbf{x}')^{\mathsf T}\mathbf{P}_{-}\mathbf{x}'}\\
\mathbf{P}
&=\lambda^{-1}\bigl(\mathbf{P}_{-}-\mathbf{k}\,(\mathbf{x}')^{\mathsf T}\mathbf{P}_{-}\bigr)
\end{aligned}
$$

Append one trailing $0$ and embed this into an extended inverse autocorrelation of size $(M+1)\times(M+1)$. The upper-left $M\times M$ block is $\mathbf{P}$

$$
\mathbf{P}_{\mathrm{ext}}
=\begin{bmatrix}\mathbf{P}&\mathbf{0} \cr \mathbf{0}^{\mathsf T}&0\end{bmatrix}
$$

The shift $\mathbf{Z}$ moves the taps of this channel one step toward the older samples, and fills the newest sample with $0$

$$
(\mathbf{Z}\mathbf{v})_{0}=0,\qquad
(\mathbf{Z}\mathbf{v})_{i}=v_{i-1},\quad i=1,\ldots,M
$$

The extended matrix from the previous iteration is moved to the lower right by $\mathbf{Z}$, and the whole upper-left block $\mathbf{P}_{-}$ drops down

$$
\mathbf{Z}\mathbf{P}_{\mathrm{ext},-}\mathbf{Z}^{\mathsf T}
=\begin{bmatrix}0&\mathbf{0}^{\mathsf T} \cr \mathbf{0}&\mathbf{P}_{-}\end{bmatrix}
$$

The difference between two successive iterations of the extended inverse autocorrelation is

$$
\mathbf{P}_{\mathrm{ext}}-\mathbf{Z}\mathbf{P}_{\mathrm{ext},-}\mathbf{Z}^{\mathsf T}
=\begin{bmatrix}\mathbf{P}&\mathbf{0} \cr \mathbf{0}^{\mathsf T}&0\end{bmatrix}
-\begin{bmatrix}0&\mathbf{0}^{\mathsf T} \cr \mathbf{0}&\mathbf{P}_{-}\end{bmatrix}
$$

The smallest example takes $\lambda=1$, $\mathbf{P}_{-}=\delta\mathbf{I}$, and $M=2$

$$
\begin{bmatrix}\delta&0&0 \cr 0&\delta&0 \cr 0&0&0\end{bmatrix}
-\begin{bmatrix}0&0&0 \cr 0&\delta&0 \cr 0&0&\delta\end{bmatrix}
=\begin{bmatrix}\delta&0&0 \cr 0&0&0 \cr 0&0&-\delta\end{bmatrix}
$$

The $-\delta$ in the lower right is the last sample of the previous control window. $\mathbf{Z}$ has moved it out of the upper-left $\mathbf{P}$, and the difference still holds that sample. The difference between the extended matrices is now visible. Its rank is $2$, written as two columns

$$
\begin{bmatrix}\delta&0&0 \cr 0&0&0 \cr 0&0&-\delta\end{bmatrix}
=\mathcal{L}\,\mathbf{J}\,\mathcal{L}^{\mathsf T},\qquad
\mathbf{J}=\mathrm{diag}(1,-1),\qquad
\mathcal{L}
=\sqrt{\delta}\begin{bmatrix}1&0 \cr 0&0 \cr 0&1\end{bmatrix}
$$

The first column has sign $+1$ and sits on the tap that just came in. The second column has sign $-1$ and sits on the sample that just left the control window. From here on, the regressor shifts by only one sample: the new sample is written at the front, and the oldest sample is shifted out by $\mathbf{Z}$. The rank of the difference stays $2$, and the signs stay one positive and one negative. For a general length,

$$
\mathbf{P}_{\mathrm{ext}}-\mathbf{Z}\mathbf{P}_{\mathrm{ext},-}\mathbf{Z}^{\mathsf T}
=\mathcal{L}_l\,\mathbf{J}\,\mathcal{L}_l^{\mathsf T}
$$

$\mathcal{L}_l$ is called the generator. Updating these two columns is enough for the iteration. The full $\mathbf{P}$ is no longer updated. Each of the $P$ channels has its own pair, and $\mathbf{J}=\mathrm{diag}(1,-1,1,-1,\ldots)$. Channel $p$ occupies columns $2p$ and $2p+1$, and it is nonzero only in that channel's $M+1$ rows. Column $2p$ has sign $+1$ and holds the sample that just came in. Column $2p+1$ has sign $-1$ and holds the sample that was shifted out. The full $\mathbf{P}$ has $(PM)^{2}$ numbers. The generator has $P(M+1)\cdot 2P$ numbers.

With the matrix iteration in hand, derive the gain iteration. The original gain is the formula above

$$
\mathbf{k}
=\frac{\mathbf{P}_{-}\mathbf{x}'}{\lambda+(\mathbf{x}')^{\mathsf T}\mathbf{P}_{-}\mathbf{x}'}
$$

Write the square root of the denominator as $R_e^{1/2}=(\lambda+(\mathbf{x}')^{\mathsf T}\mathbf{P}_{-}\mathbf{x}')^{1/2}$. The normalized gain is

$$
\bar{\mathbf{k}}
=\frac{\mathbf{P}_{-}\mathbf{x}'}{R_e^{1/2}}
$$

so $\mathbf{k}=\bar{\mathbf{k}}/R_e^{1/2}$. The numerator is $\mathbf{P}_{-}$ times $\mathbf{x}'$ at this sample.

The normalized gain from the previous iteration satisfies $\mathbf{P}_{--}\mathbf{x}'_{-}=R_{e,-}^{1/2}\bar{\mathbf{k}}_{-}$. After it is embedded in the extended length, $\mathbf{Z}$ fills the newest sample with $0$ and shifts the rest down

$$
R_{e,-}^{1/2}\,\mathbf{Z}\bar{\mathbf{k}}_{-}
=\begin{bmatrix}0 \cr \mathbf{P}_{--}\mathbf{x}'_{-}\end{bmatrix}
$$

The generator from the previous iteration is the extended difference from the previous iteration

$$
\begin{bmatrix}\mathbf{P}_{-}&\mathbf{0} \cr \mathbf{0}^{\mathsf T}&0\end{bmatrix}
-\begin{bmatrix}0&\mathbf{0}^{\mathsf T} \cr \mathbf{0}&\mathbf{P}_{--}\end{bmatrix}
=\mathcal{L}_{-}\,\mathbf{J}\,\mathcal{L}_{-}^{\mathsf T}
$$

Right-multiply by the extended regressor $\mathbf{u}$. Its first $M$ samples are $\mathbf{x}'$ at this sample, and the last sample is the one that just left the control window

$$
\begin{bmatrix}\mathbf{P}_{-}\mathbf{x}' \cr 0\end{bmatrix}
-\begin{bmatrix}0 \cr \mathbf{P}_{--}\mathbf{x}'_{-}\end{bmatrix}
=\mathcal{L}_{-}\,\mathbf{J}\,(\mathcal{L}_{-}^{\mathsf T}\mathbf{u})
$$

Add the two formulas. The numerator lands on the first $M$ samples

$$
\begin{bmatrix}\mathbf{P}_{-}\mathbf{x}' \cr 0\end{bmatrix}
=R_{e,-}^{1/2}\,\mathbf{Z}\bar{\mathbf{k}}_{-}
+\mathcal{L}_{-}\,\mathbf{J}\,(\mathcal{L}_{-}^{\mathsf T}\mathbf{u})
$$

The denominator is a quadratic form in the same coefficients, with signature $\mathrm{diag}(1,\mathbf{J})$. The term $({(\mathbf{x}')_{-}})^{\mathsf T}\mathbf{P}_{--}\mathbf{x}'_{-}$ inside the previous denominator is subtracted, which leaves the value at this sample

$$
R_{e,-}+\mathbf{u}^{\mathsf T}\mathcal{L}_{-}\,\mathbf{J}\,\mathcal{L}_{-}^{\mathsf T}\mathbf{u}
=\lambda+(\mathbf{x}')^{\mathsf T}\mathbf{P}_{-}\mathbf{x}'
=R_e
$$

So arrange $R_{e,-}^{1/2}$, $\mathbf{Z}\bar{\mathbf{k}}_{-}$, and $\mathcal{L}_{-}$ into a prearray, with $1+P(M+1)$ rows and $1+2P$ columns. At $\lambda=1$ the generator columns are $\mathcal{L}_{-}$. Writing them as $\lambda^{-1/2}\mathcal{L}_{-}$ lets the same array carry the forgetting factor. The top of column $0$ is $R_e^{1/2}$ from the previous iteration, and below it is the previous gain after $\mathbf{Z}$, with the newest sample of each channel equal to $0$. The top of the remaining columns is $\mathbf{u}^{\mathsf T}\mathcal{L}_{-}$. The prearray is

$$
\mathcal{A}_{-}
=\begin{bmatrix}
R_{e,-}^{1/2}&\mathbf{u}^{\mathsf T}\mathcal{L}_{-} \cr 
\mathbf{Z}\bar{\mathbf{k}}_{l,-}&\lambda^{-1/2}\mathcal{L}_{-}
\end{bmatrix}
$$

The next step needs $R_e^{1/2}$, the normalized gain, and the generator. If there is a $\Theta$ that satisfies

$$
\Theta\,\mathrm{diag}(1,\mathbf{J})\,\Theta^{\mathsf T}
=\mathrm{diag}(1,\mathbf{J})
$$

and $\mathcal{A}=\mathcal{A}_{-}\Theta$, then

$$
\begin{aligned}
\mathcal{A}\,\mathrm{diag}(1,\mathbf{J})\,\mathcal{A}^{\mathsf T}
&=\mathcal{A}_{-}\Theta\,\mathrm{diag}(1,\mathbf{J})\,\Theta^{\mathsf T}\mathcal{A}_{-}^{\mathsf T}\\
&=\mathcal{A}_{-}\,\mathrm{diag}(1,\mathbf{J})\,\mathcal{A}_{-}^{\mathsf T}
\end{aligned}
$$

The quadratic form is unchanged by the product, so the quadratic form of the target array must equal the quadratic form of the prearray.

Compute the quadratic form of the prearray. The upper-left entry is

$$
\begin{aligned}
&\bigl(\mathcal{A}_{-}\mathrm{diag}(1,\mathbf{J})\mathcal{A}_{-}^{\mathsf T}\bigr)_{00}\\
&=(R_{e,-}^{1/2})^{2}
+(\mathbf{u}^{\mathsf T}\mathcal{L}_{-})\,\mathbf{J}\,(\mathcal{L}_{-}^{\mathsf T}\mathbf{u})\\
&=R_{e,-}+\mathbf{u}^{\mathsf T}\mathcal{L}_{-}\,\mathbf{J}\,\mathcal{L}_{-}^{\mathsf T}\mathbf{u}\\
&=R_e
\end{aligned}
$$

Below column $0$, add the two formulas from earlier

$$
\begin{aligned}
&\bigl(\mathcal{A}_{-}\mathrm{diag}(1,\mathbf{J})\mathcal{A}_{-}^{\mathsf T}\bigr)_{\bullet 0}\\
&=R_{e,-}^{1/2}\,\mathbf{Z}\bar{\mathbf{k}}_{l,-}
+\lambda^{-1/2}\mathcal{L}_{-}\,\mathbf{J}\,(\mathcal{L}_{-}^{\mathsf T}\mathbf{u})\\
&=\begin{bmatrix}\mathbf{P}_{-}\mathbf{x}' \cr 0\end{bmatrix}
\end{aligned}
$$

The lower right is

$$
\begin{aligned}
&\bigl(\mathcal{A}_{-}\mathrm{diag}(1,\mathbf{J})\mathcal{A}_{-}^{\mathsf T}\bigr)_{\bullet\bullet}\\
&=\mathbf{Z}\bar{\mathbf{k}}_{l,-}\,(\mathbf{Z}\bar{\mathbf{k}}_{l,-})^{\mathsf T}
+\lambda^{-1}\mathcal{L}_{-}\,\mathbf{J}\,\mathcal{L}_{-}^{\mathsf T}
\end{aligned}
$$

The quadratic form is symmetric, so the upper right is the transpose of the lower left. Embed the normalized gain $\bar{\mathbf{k}}_l=\mathbf{P}_{-}\mathbf{x}'/R_e^{1/2}$ in the extended length and append a trailing $0$. The lower left is then $R_e^{1/2}\bar{\mathbf{k}}_l$. Together,

$$
\begin{aligned}
&\mathcal{A}_{-}\mathrm{diag}(1,\mathbf{J})\mathcal{A}_{-}^{\mathsf T}\\
&=
\begin{bmatrix}
R_e&
R_e^{1/2}\bar{\mathbf{k}}_l^{\mathsf T} \cr 
R_e^{1/2}\bar{\mathbf{k}}_l&
\mathbf{Z}\bar{\mathbf{k}}_{l,-}\,(\mathbf{Z}\bar{\mathbf{k}}_{l,-})^{\mathsf T}
+\lambda^{-1}\mathcal{L}_{-}\,\mathbf{J}\,\mathcal{L}_{-}^{\mathsf T}
\end{bmatrix}
\end{aligned}
$$

First set $\lambda=1$. The weight update is $\mathbf{P}=\mathbf{P}_{-}-\bar{\mathbf{k}}_{l,w}\bar{\mathbf{k}}_{l,w}^{\mathsf T}$, where $\bar{\mathbf{k}}_{l,w}$ is the first $M$ samples of $\bar{\mathbf{k}}_l$. The last sample of $\bar{\mathbf{k}}_l$ is $0$, so the outer product lands only on the upper left of the extended matrix. Then

$$
\begin{aligned}
\mathbf{P}_{\mathrm{ext}}-\mathbf{Z}\mathbf{P}_{\mathrm{ext},-}\mathbf{Z}^{\mathsf T}
&=
\begin{bmatrix}\mathbf{P}&\mathbf{0} \cr \mathbf{0}^{\mathsf T}&0\end{bmatrix}
-
\begin{bmatrix}0&\mathbf{0}^{\mathsf T} \cr \mathbf{0}&\mathbf{P}_{-}\end{bmatrix}\\
&=
\begin{bmatrix}\mathbf{P}_{-}&\mathbf{0} \cr \mathbf{0}^{\mathsf T}&0\end{bmatrix}
-
\begin{bmatrix}0&\mathbf{0}^{\mathsf T} \cr \mathbf{0}&\mathbf{P}_{-}\end{bmatrix}
-\bar{\mathbf{k}}_l\bar{\mathbf{k}}_l^{\mathsf T}
\end{aligned}
$$

The previous generator is

$$
\begin{bmatrix}\mathbf{P}_{-}&\mathbf{0} \cr \mathbf{0}^{\mathsf T}&0\end{bmatrix}
-
\begin{bmatrix}0&\mathbf{0}^{\mathsf T} \cr \mathbf{0}&\mathbf{P}_{--}\end{bmatrix}
=\mathcal{L}_{-}\,\mathbf{J}\,\mathcal{L}_{-}^{\mathsf T}
$$

Subtract the two formulas and the lower-right difference $\mathbf{P}_{-}-\mathbf{P}_{--}$ comes out. The previous step likewise had $\mathbf{P}_{-}=\mathbf{P}_{--}-\bar{\mathbf{k}}_{l,-,w}\bar{\mathbf{k}}_{l,-,w}^{\mathsf T}$. After that outer product is embedded in the extended length and shifted down by $\mathbf{Z}$, it is exactly $\mathbf{Z}\bar{\mathbf{k}}_{l,-}\,(\mathbf{Z}\bar{\mathbf{k}}_{l,-})^{\mathsf T}$. So

$$
\begin{bmatrix}\mathbf{P}_{-}&\mathbf{0} \cr \mathbf{0}^{\mathsf T}&0\end{bmatrix}
-
\begin{bmatrix}0&\mathbf{0}^{\mathsf T} \cr \mathbf{0}&\mathbf{P}_{-}\end{bmatrix}
=\mathcal{L}_{-}\,\mathbf{J}\,\mathcal{L}_{-}^{\mathsf T}
+\mathbf{Z}\bar{\mathbf{k}}_{l,-}\,(\mathbf{Z}\bar{\mathbf{k}}_{l,-})^{\mathsf T}
$$

Substitute back into the extended difference. Section 1 defined the generator by writing this difference as $\mathcal{L}_l\,\mathbf{J}\,\mathcal{L}_l^{\mathsf T}$, so

$$
\begin{aligned}
\mathbf{P}_{\mathrm{ext}}-\mathbf{Z}\mathbf{P}_{\mathrm{ext},-}\mathbf{Z}^{\mathsf T}
&=\mathbf{Z}\bar{\mathbf{k}}_{l,-}\,(\mathbf{Z}\bar{\mathbf{k}}_{l,-})^{\mathsf T}
+\mathcal{L}_{-}\,\mathbf{J}\,\mathcal{L}_{-}^{\mathsf T}
-\bar{\mathbf{k}}_l\bar{\mathbf{k}}_l^{\mathsf T}\\
&=\mathcal{L}_l\,\mathbf{J}\,\mathcal{L}_l^{\mathsf T}
\end{aligned}
$$

Move terms

$$
\mathbf{Z}\bar{\mathbf{k}}_{l,-}\,(\mathbf{Z}\bar{\mathbf{k}}_{l,-})^{\mathsf T}
+\mathcal{L}_{-}\,\mathbf{J}\,\mathcal{L}_{-}^{\mathsf T}
=\bar{\mathbf{k}}_l\bar{\mathbf{k}}_l^{\mathsf T}+\mathcal{L}_l\,\mathbf{J}\,\mathcal{L}_l^{\mathsf T}
$$

When $\lambda\neq 1$, the weight update carries an extra $\lambda^{-1}$. The lower right of the prearray uses $\lambda^{-1/2}\mathcal{L}_{-}$, the outer product carries an extra $\lambda^{-1}$ in front, and the alignment is the same. Collect the four blocks. The target quadratic form is

$$
\begin{bmatrix}
R_e&
R_e^{1/2}\bar{\mathbf{k}}_l^{\mathsf T} \cr 
R_e^{1/2}\bar{\mathbf{k}}_l&
\bar{\mathbf{k}}_l\bar{\mathbf{k}}_l^{\mathsf T}+\mathcal{L}_l\,\mathbf{J}\,\mathcal{L}_l^{\mathsf T}
\end{bmatrix}
$$

Many matrices $\mathcal{B}$ satisfy this form under $\mathcal{B}\,\mathrm{diag}(1,\mathbf{J})\,\mathcal{B}^{\mathsf T}$. The iteration actually needs $R_e^{1/2}$, $\bar{\mathbf{k}}_l$, and $\mathcal{L}_l$, so pick the solution whose upper right is $\mathbf{0}$ and fix the target array as

$$
\mathcal{A}
=\begin{bmatrix}
R_e^{1/2}&\mathbf{0} \cr 
\bar{\mathbf{k}}_l&\mathcal{L}_l
\end{bmatrix}
$$

The upper right is $\mathbf{0}$, which means the generator columns no longer contribute to the denominator. The lower left is the gain, and the lower right is the generator that the next step will keep rotating. A direct product checks that its quadratic form is the block above. Now build a signature-preserving $\Theta$ so that $\mathcal{A}_{-}\Theta$ lands on this shape.

$\Theta$ is a product of small blocks. Block $a$ touches only column $0$ and column $1+a$. The other columns stay put. Write the two numbers on top as $x$ and $y$, the current top of column $0$ and of column $1+a$. For sign $+1$, use a Givens rotation

$$
c=\frac{x}{\sqrt{x^{2}+y^{2}}},\qquad
s=\frac{y}{\sqrt{x^{2}+y^{2}}},\qquad
\mathbf{M}_{+}
=\begin{bmatrix}c&-s \cr  s&c\end{bmatrix}
$$

It satisfies $-sx+cy=0$, so

$$
\begin{bmatrix}x&y\end{bmatrix}\mathbf{M}_{+}
=\begin{bmatrix}\sqrt{x^{2}+y^{2}}&0\end{bmatrix}
$$

For sign $-1$, use a hyperbolic rotation

$$
\mathrm{ch}
=\frac{|x|}{\sqrt{x^{2}-y^{2}}},\qquad
\mathrm{sh}
=\frac{y}{x}\,\mathrm{ch},\qquad
\mathbf{M}_{-}
=\begin{bmatrix}\mathrm{ch}&-\mathrm{sh} \cr  -\mathrm{sh}&\mathrm{ch}\end{bmatrix}
$$

The top becomes $\bigl(\sqrt{x^{2}-y^{2}},\,0\bigr)$. The whole columns are transformed by the same $c,s$ or $\mathrm{ch},\mathrm{sh}$: every row of column $0$ and of column $1+a$ is right-multiplied by this $2\times 2$. Do Givens on every $+1$ column first, then hyperbolic rotations on every $-1$ column. On the later product, the top of column $0$ uses the value rewritten by the previous product. When every product is done, the whole upper-right row is $0$, the upper left is $R_e^{1/2}$, the lower left is $\bar{\mathbf{k}}_l$, and the lower right is $\mathcal{L}_l$.

Every loudspeaker shares one prearray. The upper left changes from $1\times 1$ to a $Q\times Q$ factor $R_e^{1/2}$, and each row belongs to one error microphone. The filtered references are arranged as $Q$ columns. Column $q$ concatenates, across the loudspeakers, the references filtered by $\mathbf{s}_{ql}$. The factor $\lambda^{-1/2}$ on the generator columns multiplies every weight, and the correction uses every error

$$
\mathbf{w}
\leftarrow\lambda^{-1/2}\mathbf{w}
+\bar{\mathbf{K}}_w R_e^{-1/2}\mathbf{e}
$$

$\mathbf{e}$ has length $Q$. At $\lambda=1$, $\lambda^{-1/2}=1$. Split $\mathbf{w}$ and $\bar{\mathbf{K}}_w$ by loudspeaker. Block $l$ is that loudspeaker's taps on every reference, and it is applied to every microphone.

The inputs are the references $x_p$ and every error microphone $e_q$. The outputs are the loudspeakers $y_l$. Each iteration first prefilters the reference by every path, then rotates this one joint prearray, writes every loudspeaker with $R_e^{-1/2}\mathbf{e}$, and finally computes the output. The filtered reference $\mathbf{u}_{ql}$ is the reference convolved with $\mathbf{s}_{ql}$. The window keeps one extra sample, and $\mathbf{x}'$ takes the first $M$ samples of each channel.

$$
\begin{aligned}
(\mathbf{u}_{ql,p})_{m}
&=\sum_{k=0}^{M_s-1}s_{ql,k}\,x_p(n-m-k)\\
\begin{bmatrix}
R_e^{1/2}&\mathbf{0} \cr 
\bar{\mathbf{K}}&\mathcal{L}
\end{bmatrix}
&\leftarrow
\begin{bmatrix}
R_{e,-}^{1/2}&\mathbf{U}^{\mathsf T}\mathcal{L}_{-} \cr 
\mathbf{Z}\bar{\mathbf{K}}_{-}&\lambda^{-1/2}\mathcal{L}_{-}
\end{bmatrix}
\Theta\\
\mathbf{w}
&\leftarrow\lambda^{-1/2}\mathbf{w}
+\bar{\mathbf{K}}_w R_e^{-1/2}\mathbf{e}\\
y_l
&=\mathbf{w}_l^{\mathsf T}\mathbf{x}
\end{aligned}
$$

Column $q$ of $\mathbf{U}$ is the filtered reference of each loudspeaker at microphone $q$. The sign of generator column $a$ is still the $+1$ or $-1$ of section 1. That column is rotated once against every row of the upper left, which clears its entries in the first $Q$ rows to $0$. The initial values are $R_e^{1/2}=\mathbf{I}$, $\bar{\mathbf{K}}=\mathbf{0}$, and $\mathbf{w}=\mathbf{0}$. The generator still places $\sqrt{\delta}$ on the newest tap, by loudspeaker and reference.

<a id="example"></a>
## 2. Worked example

$P=1$, $L=2$, $Q=2$, $M=1$, $M_s=2$, $\lambda=1$, $\delta=1$. The denominator constant is $1$, and $R_e^{1/2}$ starts at $\mathbf{I}$. The four paths are

$$
\mathbf{s}_{00}=\mathbf{s}_{01}=\mathbf{s}_{11}=\begin{bmatrix}0 \cr 1\end{bmatrix},\qquad
\mathbf{s}_{10}=\begin{bmatrix}0 \cr 0\end{bmatrix}
$$

The inputs are the reference $x$ and the error $\mathbf{e}$. At sample 0

$$
x=1,\qquad
\mathbf{e}=\begin{bmatrix}1 \cr 1\end{bmatrix}
$$

$s_{ql,0}=0$, and the current reference has not yet entered the filter window, so every filtered reference is $0$. The top of the generator columns in the prearray is $0$, and the rotations do not change $R_e^{1/2}$ or the gain. The weights stay at $0$. Dot the updated weights with the reference

$$
y_0=0,\qquad y_1=0
$$

The input at sample 1 is still

$$
x=1,\qquad
\mathbf{e}=\begin{bmatrix}1 \cr 1\end{bmatrix}
$$

The previous reference was $1$, and the filtered result takes $s_{ql,1}$, so $u=1$ on every path with $\mathbf{s}_{ql}=[0,1]^{\mathsf T}$, and $u=0$ on $\mathbf{s}_{10}$. After both microphones have been rotated, the gain matches the [filtered RLS](Filtered-RLS) example

$$
w_0=\frac{1}{5},\qquad w_1=\frac{3}{5}
$$

Loudspeaker 0 is connected only to microphone 0. Loudspeaker 1 is connected to both microphones, and both errors have entered $\mathbf{e}$. Dot the updated weights with the current reference

$$
y_0=\frac{1}{5},\qquad y_1=\frac{3}{5}
$$

<a id="simulation"></a>
## 3. Simulation

Repository: https://github.com/liang-nian/anc.git

<a id="simulation-api"></a>
### 3.1 Code and the formulas it implements

`FarlsCreate` builds the state from the number of references $P$, loudspeakers $L$, and error microphones $Q$, the control length $M$, the secondary-path length $M_s$, the forgetting factor $\lambda$, the denominator constant, and $\delta$. Secondary paths are stored by microphone, loudspeaker, and tap. It does not allocate a full $\mathbf{P}$. Every loudspeaker shares one generator $\mathcal{L}$, one normalized gain $\bar{\mathbf{K}}$, and one $Q\times Q$ factor $R_e^{1/2}$. $R_e^{1/2}$ starts at the square root of the denominator constant times the identity. In this simulation that constant is $1$, so it starts at $\mathbf{I}$. The generator places $\sqrt{\delta}$ at the positions of section 1. The filtered-reference coefficients are $s_{ql,k}\lambda^{-k/2}$. Weights are stored at index $(lP+p)M+k$, and $k=0$ is the current tap.

`FarlsCore` is called once per sample. Inside, the steps follow the set at the end of section 1.

Advance each reference, filter it by every path, and assemble $\mathbf{U}$. Column $q$ is the filtered reference of each loudspeaker at microphone $q$

$$
(\mathbf{u}_{ql,p})_{m}
=\sum_{k=0}^{M_s-1}s_{ql,k}\lambda^{-k/2}\,x_p(n-m-k)
$$

Build the prearray and right-multiply by $\Theta$. The upper left holds $R_e^{1/2}$ from the previous step, the upper right is $\mathbf{U}^{\mathsf T}\mathcal{L}_{-}$, the lower left is $\bar{\mathbf{K}}_{-}$ after the shift, and the lower right is $\lambda^{-1/2}\mathcal{L}_{-}$. Each generator column is rotated once against every row of the upper left: a $+1$ column uses a Givens rotation, and a $-1$ column uses a hyperbolic rotation

$$
\begin{bmatrix}
R_e^{1/2}&\mathbf{0} \cr 
\bar{\mathbf{K}}&\mathcal{L}
\end{bmatrix}
\leftarrow
\begin{bmatrix}
R_{e,-}^{1/2}&\mathbf{U}^{\mathsf T}\mathcal{L}_{-} \cr 
\mathbf{Z}\bar{\mathbf{K}}_{-}&\lambda^{-1/2}\mathcal{L}_{-}
\end{bmatrix}
\Theta
$$

After the rotations, the new $R_e^{1/2}$, $\bar{\mathbf{K}}$, and $\mathcal{L}$ are written out. Solve $R_e^{-1/2}\mathbf{e}$ from $R_e^{1/2}$, then update every weight

$$
\mathbf{w}
\leftarrow\lambda^{-1/2}\mathbf{w}
+\bar{\mathbf{K}}_w R_e^{-1/2}\mathbf{e}
$$

$\bar{\mathbf{K}}_w$ is the part of $\bar{\mathbf{K}}$ that corresponds to the control taps. Finally, dot the updated weights with the raw reference

$$
y_l=\mathbf{w}_l^{\mathsf T}\mathbf{x}
$$

`FarlsCopyWeights` orders the coefficients as loudspeaker, reference, tap. Tap index 0 is the current tap.

<a id="simulation-design"></a>
### 3.2 Simulation setup

The references, the clean target signals, and $\mathbf{b}$ match [filtered RLS](Filtered-RLS). The four secondary paths match the [FxLMS](Filtered-x-LMS) chapter. $f_s=2000\,\mathrm{Hz}$, $N_{\mathrm{sim}}=16000$, seed 7. $P=2$, $L=2$, $Q=2$, $M=8$, $M_s=3$. $\lambda=1$, $\delta=1$. The denominator constant is $1$, and $R_e^{1/2}$ starts from $1$

$$
\begin{aligned}
\mathbf{s}_{00}&=\begin{bmatrix}0&0.90&0.20\end{bmatrix}^{\mathsf T}\\
\mathbf{s}_{01}&=\begin{bmatrix}0&0.15&0.05\end{bmatrix}^{\mathsf T}\\
\mathbf{s}_{10}&=\begin{bmatrix}0&0.12&-0.04\end{bmatrix}^{\mathsf T}\\
\mathbf{s}_{11}&=\begin{bmatrix}0&0.85&0.15\end{bmatrix}^{\mathsf T}
\end{aligned}
$$

<a id="simulation-results"></a>
### 3.3 Simulation results

![11 Fast-array RLS](images/11_farls.png)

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
### 4.1 A $2\times 3$ example for $\Theta$

The derivation is still abstract on its own, so here is a small numerical example. To have both a $+1$ column and a $-1$ column, there must be at least $3$ columns, and at least $2$ rows. The signature is $\mathbf{J}=\mathrm{diag}(1,-1)$, and the prearray is

$$
\mathcal{A}_{-}
=\begin{bmatrix}3&4&3 \cr 1&2&1\end{bmatrix}
$$

First the quadratic form of the prearray. $\mathrm{diag}(1,\mathbf{J})=\mathrm{diag}(1,1,-1)$,

$$
\begin{aligned}
\mathcal{A}_{-}\,\mathrm{diag}(1,\mathbf{J})\,\mathcal{A}_{-}^{\mathsf T}
&=
\begin{bmatrix}3&4&3 \cr 1&2&1\end{bmatrix}
\begin{bmatrix}1&0&0 \cr 0&1&0 \cr 0&0&-1\end{bmatrix}
\begin{bmatrix}3&1 \cr 4&2 \cr 3&1\end{bmatrix}
=
\begin{bmatrix}16&8 \cr 8&4\end{bmatrix}
\end{aligned}
$$

Givens on the $+1$ column, with $x=3$ and $y=4$,

$$
c=\frac{3}{5},\qquad s=\frac{4}{5},\qquad
\mathbf{M}_{+}
=\begin{bmatrix}3/5&-4/5 \cr  4/5&3/5\end{bmatrix}
$$

Right-multiply columns $0$ and $1$ by $\mathbf{M}_{+}$. Column $2$ stays put

$$
\mathcal{A}_{1}
=\begin{bmatrix}5&0&3 \cr 11/5&2/5&1\end{bmatrix}
$$

Check the quadratic form

$$
\mathcal{A}_{1}\,\mathrm{diag}(1,\mathbf{J})\,\mathcal{A}_{1}^{\mathsf T}
=\begin{bmatrix}16&8 \cr 8&4\end{bmatrix}
$$

Then a hyperbolic rotation on the $-1$ column. Now $x=5$ and $y=3$,

$$
\mathrm{ch}=\frac{5}{4},\qquad
\mathrm{sh}=\frac{3}{4},\qquad
\mathbf{M}_{-}
=\begin{bmatrix}5/4&-3/4 \cr  -3/4&5/4\end{bmatrix}
$$

Right-multiply columns $0$ and $2$ by $\mathbf{M}_{-}$. Column $1$ stays put

$$
\mathcal{A}
=\begin{bmatrix}4&0&0 \cr 2&2/5&-2/5\end{bmatrix}
$$

Both upper-right entries are $0$, so the array has the target shape. Check the quadratic form again

$$
\mathcal{A}\,\mathrm{diag}(1,\mathbf{J})\,\mathcal{A}^{\mathsf T}
=\begin{bmatrix}16&8 \cr 8&4\end{bmatrix}
$$

It matches the block from the prearray.

<a id="note-2"></a>
### 4.2 Parameters

This only changes the way the quantities are computed. It does not change the conclusions about the parameters, so they match [filtered RLS](Filtered-RLS).

---

Previous: [Filtered RLS](Filtered-RLS) · Next: [Kalman-Filter ANC](Kalman-Filter-ANC) · [中文](快速阵列-RLS) · [Home](Home)
