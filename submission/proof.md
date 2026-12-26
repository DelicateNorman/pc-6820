---
title: "Exponential suppression of thermal angular acceleration in fixed-size reciprocal pinwheels"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-6820"
---

# Prediction

In the local Drude model of Reid et al. [1], the nearly coincident nonzero acceleration curves of Fig. 6 **cannot continue to arbitrarily many identical equally spaced arms at fixed radius and thickness**. Their only possible limiting curve is zero. The convergence is uniform on bounded temperature intervals. It does not require the arms to fill out a disk. We give a shape-dependent signed formula, a geometry-uniform exponential bound and an extra suppression factor for narrow arms or gaps.

Take a homogeneous gold region $D$ contained in a cylinder of radius $R$ and height $h$, invariant under rotation by $2\pi/N$ about its axis, $N\ge3$. Let $r$ denote cylindrical radius, $V=|D|$, $W=\int_D r^2\,dx>0$ and $\rho$ the mass density. The inertia is $I_z=\rho W$. Work in cold vacuum, with body temperature $T>0$, vacuum wave number $k=\omega/c$, and
$$
 \chi(\omega)=-\frac{\omega_p^2}{\omega(\omega+i\gamma)},\qquad
 Z=\omega_p^2/\gamma,\qquad \beta=\hbar/(k_B T).
$$

**Theorem.** Choose any $s>0$ satisfying $Ns\ge1$ and $y=4R\sinh(s/2)/(c\beta)<1$. Define
$$
 \begin{aligned}
 F_j(y)&=\int_0^\infty
 \frac{x^j}{e^x-1}\left[\left(\frac{\sinh(yx/2)}{yx/2}\right)^2-1\right]dx,\\
 K_N(s)&=\frac{\hbar Z^2}{8\pi^3\rho c^6 R^2}
       \frac{N e^{-Ns}(1+2\cosh s)^2}{(1-e^{-(N-2)s})^2}.
 \end{aligned}
$$
The initial angular acceleration $\alpha_N=\tau_z/I_z$ satisfies
$$
 |\alpha_N(T)|\le K_N(s)\,V\,\beta^{-5}F_4(y).                        \tag{1}
$$
For a fixed temperature, with $s_*=2\operatorname{arsinh}(\hbar c/(4Rk_BT))$,
$$
 |\alpha_N(T)|=O_T(V N^4 e^{-N s_*})\quad(N\to\infty).                \tag{2}
$$
For fixed $N\ge3$ the low-temperature upper bound is $O_N(V T^{2N+1})$. These are upper rates. A matching lower asymptotic for a particular spiral is not asserted. For (1) at arbitrarily high temperature one can always use the integral estimate in the proof with $N$ in the numerator of $K_N$ replaced by $\max(N,1/s)$, dropping $Ns\ge1$.

For numerical examples use $R=1\,\mu{\rm m}$, $h=100\,{\rm nm}$, $\omega_p=1.37\times10^{16}\,{\rm s}^{-1}$, $\gamma=5.32\times10^{13}\,{\rm s}^{-1}$ from [1, Eq. (15), Sec. V B] and take $\rho=19300\,{\rm kg\,m^{-3}}$ as the mass-density input. The table gives **upper bounds** in $\mathrm{rad\,s^{-2}}$ with $V$ replaced by $\pi R^2 h$.

| Maximum $T$ (K) | Minimum $N$ | Trial $s$ | Bound on $|\alpha_N|$ |
|---:|---:|---:|---:|
| 100 | 8 | 4.49 | $0.00034$ |
| 300 | 14 | 2.59 | $0.0095$ |
| 300 | 16 | 2.61 | $0.000060$ |
| 300 | 20 | 2.65 | $2.0\times10^{-9}$ |
| 600 | 30 | 1.60 | $4.0\times10^{-6}$ |
| 1000 | 60 | 1.04 | $6.7\times10^{-11}$ |

Each entry applies to every larger symmetry order and lower temperature. The $N$-dependent factor decreases for $Ns\ge1$, and the thermal integrand of the spectral upper bound increases with temperature. At $300$ K the reported small-$N$ scale in [1, Fig. 6] is about $0.05\,\mathrm{rad\,s^{-2}}$. The bound already excludes this scale by $N=14$. We do not infer monotonicity at small arm numbers or extrapolate a continuum gold response into a claim about atomic-scale fabrication.

# A reproducible sequence

Fix $a=R/2$ and a hub $0\le r\le a$, $|z|\le h/2$. Outside the hub, $a<r\le R$, $|z|\le h/2$, include precisely the points satisfying
$$
 \operatorname{dist}\big(N[\phi-\psi(r,z)],\,2\pi\mathbb Z\big)<\pi f_N ,
 \qquad 0<f_N<1,\qquad
 \psi(r,z)=\frac{\pi(r-a)}{4(R-a)}+\epsilon\frac{z}{h}.
$$
Take $\epsilon=0$ for an etched sheet with planar handedness, or $\epsilon=1/8$ for a twist across its thickness. The arms have disjoint interiors and touch the hub. Their arc widths and gaps at fixed $(r,z)$ are $2\pi r f_N/N$ and $2\pi r(1-f_N)/N$. The planform lacks any reflection across a vertical plane because the angle of each sector center varies continuously with radius. The twisted version also excludes a horizontal reflection followed by any rotation because the center varies with $z$. At the stated dimensions the axis is uniquely identified by the inertia tensor, since the transverse moments are equal and strictly smaller than $I_z$. Thus one cannot remove this handedness by choosing a different axis. Replacing $\psi$ by $-\psi$ reflects the body in a vertical plane and reverses the signed torque.

For instance take $f_N=1/2$, $f_N=N^{-b}/2$ or $1-f_N=N^{-b}/2$ for any fixed $b>0$. Put $V_c=\pi R^2h$, $W_c=V_c R^2/2$. Then
$$
 V=V_c[1/4+3 f_N/4],\qquad W=W_c[1/16+15 f_N/16].
$$
For these and general $f_N$ a supplementary estimate is, with $d=(4R^2+h^2)^{1/2}$,
$$
 \begin{aligned}
 |\alpha_N|&\le K_N(s)\frac{V_c W_c}{W}\min(f_N,1-f_N)\\
 &\quad{}\times 3\left[\beta^{-5}F_4(y)+Z^2\beta^{-3}F_2(y)
                 +4Z^2d^4 c^{-4}\beta^{-7}F_6(y)\right].
 \end{aligned}                                                         \tag{3}
$$
Hence one can take the smaller of (1) and (3). For fixed $s<s_*$ and large $N$, (3) gives $O_{s,T}(N e^{-Ns}\min(f_N,1-f_N))$. This quantifies both dilute arms and vanishing slots. The geometric dependence of the actual signed answer is given below in (5) and Section 6.

# Why low angular orders cannot produce a net torque

Use the torque trace [2, Eqs. (15)–(16)] with dimensionless angular generator $J=L_z+S_z$ (that is, angular momentum divided by $\hbar$). Move the two factors of wave number from the scattering potential to the Green operator. On $L^2(D;\mathbb C^3)$ write
$$
 \begin{aligned}
 G&=(k^2 I+\nabla\nabla^T)\frac{e^{ik|x|}}{4\pi |x|},\qquad
 \mathcal T=(\chi^{-1}I-G)^{-1},\\
 R_0 u(n)&=\frac{k^{3/2}}{4\pi}(I-nn^T)
                    \int_D e^{-ik n\cdot x}u(x)\,dx,\quad n\in S^2 .
 \end{aligned}
$$
$G$ denotes distributional convolution after extension by zero, restricted to $D$. Its anti-Hermitian part $G^A=(G-G^\dagger)/(2i)=R_0^\dagger R_0$ by spherical integration. It is bounded, as shown in Section 5. Since $-\operatorname{Im}\chi^{-1}=1/\zeta$, $\zeta=Z/\omega$, the real part of $i(\chi^{-1}I-G)$ dominates $I/\zeta$. Thus the inverse exists and $\|\mathcal T\|\le\zeta$.

Let $A=R_0\mathcal T R_0^\dagger$ and let $P_m$ project angular fields on the unit sphere onto total azimuthal index $m\in\mathbb Z$. This is the eigenspace of the generator $J$ of simultaneous spatial and component rotations. Use $J$ on the sphere in the following expression:
$$
 \tau_z=-\frac{2\hbar}{\pi}\int_0^\infty
 \frac{\operatorname{Tr}[J(A^A-AA^\dagger)]}{e^{\beta\omega}-1}\,d\omega. \tag{4}
$$
Indeed in the notation scaled as above, the radiative kernel in the volume trace is $R_0^\dagger J R_0$. The full-space plane-wave map intertwines rotations, so applying the generator to $G^A$ gives this kernel before restriction to $D$. This does not require the body to have continuous rotation symmetry. Cyclic permutation gives (4) since the source covariance is $\mathcal T^A-\mathcal T G^A\mathcal T^\dagger$. At each frequency $R_0,JR_0$ are Hilbert-Schmidt by their smooth angular kernels and bounded support.

Reciprocity is essential here. With $\mathcal C u(n)=\overline{u(-n)}$ on the sphere and ordinary complex conjugation on $D$, $R_0$ intertwines these conjugations. The kernel $G$ equals its transpose, and scalar $\chi$ gives a symmetric $\mathcal T$ in this same sense. Therefore $\mathcal C A\mathcal C=A^\dagger$. Also $\mathcal C J\mathcal C=-J$. Thus $A^A$ is invariant under this conjugation and its $m$ and $-m$ diagonal traces agree. Its contribution to (4) is zero.

Write $X_{mm'}=\|P_m A P_{m'}\|_{\rm HS}^2$. Reciprocity gives $X_{mm'}=X_{-m',-m}$. Pairing terms in (4) yields the signed acceleration
$$
 \boxed{\displaystyle
 \alpha_N(T)=\frac{\hbar}{\pi\rho W}
 \int_0^\infty
 \frac{\sum_{m,m'}(m-m')X_{mm'}(\omega)}{e^{\beta\omega}-1}\,d\omega .} \tag{5}
$$
At fixed frequency the first absolute moments of the matrix intensities are finite by the Hilbert-Schmidt bounds and reciprocity. The sum in (5) is thermally integrable by Section 4. Discrete rotational symmetry forces
$$
 X_{mm'}=0\quad\text{unless }m-m'\in N\mathbb Z                      \tag{6}
$$
by commutation of $A$ with rotation through $2\pi/N$. This is the usual azimuthal selection rule [3, Eq. (21)]. It is the **difference** in (5) that kills every transition with $m=m'$, including transitions among different polarizations and polar orders. This removes all unsuppressed low-order contributions to reciprocal self-torque.

# Exponential moment and inertia cancellation

Set $r_m=\|P_m R_0\|_{\rm HS}^2$. Then $X_{mm'}\le\zeta^2 r_m r_{m'}$. To bound $r_m$, first omit the transverse projector $I-nn^T$, which is an orthogonal projection commuting with the simultaneous rotations. In a fixed circular Cartesian basis the spin indices are $\sigma=-1,0,1$. The orbital Fourier coefficient of the plane wave at index $l$ has modulus $|J_l(k r\sin\theta)|$ by the Jacobi–Anger expansion, where here $J_l$ denotes a Bessel function. Consequently
$$
 r_m\le\frac{k^3}{4\pi}\sum_{\sigma=-1}^1 b_{m-\sigma},\qquad
 b_l=\int_D\int_{S^2}|J_l(k r\sin\theta)|^2\,\frac{dn}{4\pi}\,dx .
$$
These weights are even and nonnegative. Their generating function is
$$
 B(s)=\sum_l e^{sl} b_l=\int_D
 \frac{\sinh(2kr\sinh(s/2))}{2kr\sinh(s/2)}\,dx,\qquad B(0)=V.         \tag{7}
$$
For a direct derivation, shift the azimuthal argument of the scalar plane wave by $-is/2$. Its Fourier coefficients acquire factors $e^{sl/2}$. By Parseval their squared moduli sum to the azimuthal mean of the shifted modulus squared. On averaging also in polar angle this is the spherical average of $e^{2kr\sinh(s/2)n_y}$ in axes adapted to the source point, giving (7). The plane-wave Fourier series converges on every such strip.

Let $c_l=\sum_{j-j'=l} b_j b_{j'}$, so $c_l=c_{-l}$ and
$$
 B(s)^2-V^2=\sum_{l>0}c_l e^{sl}(1-e^{-sl})^2 .
$$
For $m-m'\ge N$ and any spin pair $\sigma,\sigma'$ the corresponding orbital difference $l=m-m'-\sigma+\sigma'$ is at least $N-2>0$. Since $u e^{-su}$ decreases for $u\ge N$ when $Ns\ge1$,
$$
 \begin{aligned}
 &\sum_{|m-m'|\ge N}|m-m'|r_m r_{m'}\\
 &\quad\le 2\left(\frac{k^3}{4\pi}\right)^2
      N e^{-Ns}\sum_{\sigma,\sigma'}e^{s(\sigma-\sigma')}
                    \sum_{l\ge N-2} c_l e^{sl}\\
 &\quad\le 2\left(\frac{k^3}{4\pi}\right)^2
      \frac{N e^{-Ns}(1+2\cosh s)^2}{(1-e^{-(N-2)s})^2}
                  [B(s)^2-V^2] .
 \end{aligned}                                                        \tag{8}
$$
The factor two accounts for the opposite sign of the index difference. For general $s>0$ one may instead use $u e^{-su}\le\max(N,1/s)e^{-Ns}$ on $[N,\infty)$.

The subtraction of $V^2$ prevents a small-inertia singularity. Put $z=2kR\sinh(s/2)$ and $D_0(v)=\sinh(z\sqrt v)/(z\sqrt v)$ with value one at zero. The series of $D_0(v)^2$ has nonnegative coefficients, so on $0\le v\le1$ it lies below the chord joining its endpoints. By Cauchy–Schwarz and (7),
$$
 B(s)^2-V^2\le V\int_D[D_0(r^2/R^2)^2-1]\,dx
     \le\frac{VW}{R^2}\left[\left(\frac{\sinh z}{z}\right)^2-1\right].      \tag{9}
$$
Insert (8)–(9) and the material bound in (5), cancel $W$ and use $x=\beta\omega$, $z=yx/2$. This proves (1).

For $j=2,4,6$ the integrand defining $F_j$ is integrable at zero and at infinity for $0<y<1$. For $1/2\le y<1$, $F_j(y)=O((1-y)^{1-j})$ by bounding the part $x\ge1$ by $C x^{j-2}e^{-(1-y)x}$. Set $s=s_*-1/N$ for all large $N$. Then $1-y$ is comparable to $1/N$ and (2) follows. For fixed $N$ at low $T$ take $y=1/2$. Now $e^s$ is of order $\beta^2$, proving the stated $T^{2N+1}$ upper bound. Uniformity on a bounded temperature interval follows by using its largest temperature in the positive spectral majorant.

For computation use
$$
 F_4(y)=\frac2{y^2}\left[\zeta_H(3,1-y)+\zeta_H(3,1+y)-2\zeta_H(3,1)\right]
            -24\zeta_H(5,1),                                         \tag{10}
$$
where $\zeta_H$ denotes the Hurwitz zeta function. Expand the Planck factor as a sum of exponentials and use $(\sinh(yx/2)/(yx/2))^2=(e^{yx}+e^{-yx}-2)/(yx)^2$. The table uses ball arithmetic in (10), with $c=299792458\,\mathrm{m/s}$, $k_B=1.380649\times10^{-23}\,\mathrm{J/K}$ and $2\pi\hbar=6.62607015\times10^{-34}\,\mathrm{J\,s}$.

# Sensitivity to the arm and gap scaling

On the full cylinder let $\mathcal T_D$ denote the scattering operator of the gold region, restricted at input and extended by zero at output. The same conventions apply to the hub or the full cylinder as reference region $D_0$. The vacuum operator on the full cylinder satisfies
$$
 \|G\|\le g=1+2 k^2 d^2 .
$$
Indeed the static Hessian of $1/(4\pi|x|)$ is minus the longitudinal Fourier projection including its contact distribution. After its subtraction the two eigenvalues of $4\pi |x|^3$ times the remaining kernel, with $u=k|x|$, are $e^{iu}(u^2+iu-1)+1$ and $2e^{iu}(1-iu)-2$. Both are bounded by $4u^2$, using the derivative bounds $u+u^2$ and $2u$ up to $u=1$. For $u\ge1$ use the triangle inequality for the tangential eigenvalue and integrate the radial derivative bound $2u$ all the way from zero. The subtracted scalar kernel has bounded first derivatives near zero and contributes no new atom. The Schur test over a radius-$d$ ball gives the bound. Compression gives it also on $D$.

For an incident input $v$ of a single total angular order on the full cylinder put $P_0=\mathcal T_{D_0}v$. Both $P_0$ and $v+GP_0$ have azimuth-independent squared magnitude, by continuous rotation symmetry of the reference. Write $P=\mathcal T_D v$ and $A_D=\chi^{-1}I-G$ on $D$.

* If $D_0$ is the hub, then $A_D(P-P_0)=\mathbf1_{D\setminus D_0}(v+GP_0)$ on $D$. The added arms occupy fraction $f_N$ at each outer radius and height. Hence $\|P-P_0\|\le\zeta\sqrt{f_N}(1+g\zeta)\|v\|$.
* If $D_0$ is the full cylinder, put $P_{\rm slot}=\mathbf1_{D_0\setminus D}P_0$. Subtraction gives $A_D(P-\mathbf1_D P_0)=-\mathbf1_D GP_{\rm slot}$. Adding the omitted part by the triangle inequality gives $\|P-P_0\|\le(1+g\zeta)\|P_{\rm slot}\|\le\zeta\sqrt{1-f_N}(1+g\zeta)\|v\|$.

In (5) only different angular orders contribute, and the reference has no such transitions. With the radiation map on the full cylinder, its adjoint applied to an incoming single-order channel is precisely an input of the kind just treated. Thus (8)–(9) apply on the full cylinder with the additional factor $\min(f_N,1-f_N)(1+g\zeta)^2$ and with $V_c W_c$ in the numerator. Divide by the actual inertia and use
$$
 (1+g\zeta)^2\le3[1+Z^2/\omega^2+4 Z^2d^4\omega^2/c^4].
$$
The three thermal moments give (3).

# Convergent signed prediction and scope

The bounds require no field solve. To specify the signed value (5) by a convergent sequence of integrals, put $\delta=1/\zeta$, $M=|\chi^{-1}|+g$, $A_D=\chi^{-1}I-G$ on $D$ and
$$
 B=I-i\delta A_D/M^2,\qquad
 \mathcal T_L=\frac{i\delta}{M^2}\sum_{j=0}^{L-1}B^j,\qquad
 q=\sqrt{1-\delta^2/M^2}.
$$
The coercivity and norm bounds give $\|B\|\le q<1$ by expanding $\|Bu\|^2$. Consequently $\|\mathcal T-\mathcal T_L\|=\|B^L\mathcal T\|\le q^L\zeta$. The approximation commutes with the discrete rotations and is reciprocal. Replace $\mathcal T$ in (5) by $\mathcal T_L$. At each frequency the absolute error is bounded by the integrand of (1), including all constant factors and using the stated high-temperature modification if $Ns<1$, multiplied by $2q^L+q^{2L}$, by the difference of squared Hilbert-Schmidt norms for each block. This quantity tends to zero in thermal integral by dominated convergence. To truncate the angular-difference sum at $|m-m'|\le M_0$ with $M_0\ge N$, one may apply (8) with $N$ there replaced by $M_0+1$ and the general prefactor when $(M_0+1)s<1$ and multiply by $(1+q^L)^2$ for the approximate operator. Each remaining sum at a fixed difference is also the corresponding Fourier coefficient of
$$
 \operatorname{Tr}\big(e^{i\theta J} A e^{-i\theta J}A^\dagger\big)
$$
using the exact or approximated channel map as appropriate. This procedure gives the signed answer for each specified geometry in the model. The norm estimate can converge slowly at large material contrast. We do not present finite-element values for the particular sequence or identify a sharp signed leading coefficient. The explicit finite-$N$ predictions in the table are certified magnitude limits.

If symmetry is broken, (6) no longer removes transitions at small index differences. If reciprocity is broken, the cancellation and pairing in (5) need not hold. Neither independent arm emission nor identification of all large-$N$ shapes with a solid disk is assumed. The temperature conclusions use the specified constant-parameter Drude model over the Planck integral. Changing that material model requires changing the spectral bound.

# Sources

[1] M. T. H. Reid et al., [Photon Torpedoes and Rytov Pinwheels](https://arxiv.org/abs/1708.01985), Eq. (15), Fig. 6 and Sec. V B.

[2] B. Strekha et al., [Trace Expressions and Associated Limits for Non-Equilibrium Casimir Torque](https://arxiv.org/abs/2207.13646), Eqs. (15)–(16).

[3] T. A. Nieminen et al., [Symmetry and the generation and measurement of optical torque](https://arxiv.org/abs/0812.2039), Eq. (21).

The supplemental checks compare the closed thermal moment with direct quadrature and the angular estimate with explicit Bessel sums. A finite reciprocal matrix control tests the sign, selection rule, extinction cancellation and mirror reversal against an independently formed source covariance. Those dimensionless matrices are diagnostics and are not a discretization claimed to yield an absolute acceleration of the gold wheels.
