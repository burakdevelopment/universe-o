# Universe-O

Universe-O is a thought experiment: a universe designed from scratch on top of known physics. General relativity, quantum field theory and thermodynamics are taken as they are. Five extra assumptions (the postulates P1 to P5 below) cover the parts that current physics forbids or does not yet allow, such as exotic matter and lab-made universes. Every equation in this document is either standard physics or carries the tag of the postulate it depends on.

The universe has galaxies that build billions of stars and set their brightness and lifetime, wormholes that cross millions of light years in seconds, child universes with their own physical constants, a galaxy-sized conscious computer, and direct control of spacetime, gravity and matter.

The image below was computed from this model. It shows the Universe-O wormhole as seen from 2.5 throat radii away. The sky around it is our real sky, built from 109,400 catalogued stars. The spiral galaxy inside the throat sits in the other universe. Section 10 explains exactly how it was made.

<img width="1080" height="1350" alt="image" src="https://github.com/user-attachments/assets/1ad95b1c-8b7e-4804-a58f-afd47e32f6be" />

## Contents

0. [Postulates and notation](#0-postulates-and-notation)
1. [Spacetime and the field equations](#1-spacetime-and-the-field-equations)
2. [Starting the universe](#2-starting-the-universe)
3. [Building and controlling stars](#3-building-and-controlling-stars)
4. [The wormhole network](#4-the-wormhole-network)
5. [Child universes with their own laws](#5-child-universes-with-their-own-laws)
6. [A galaxy that thinks](#6-a-galaxy-that-thinks)
7. [Controlling spacetime, gravity and matter](#7-controlling-spacetime-gravity-and-matter)
8. [The creation algorithm](#8-the-creation-algorithm)
9. [Numbers at a glance](#9-numbers-at-a-glance)
10. [How the image was made](#10-how-the-image-was-made)
11. [What is real and what is assumed](#11-what-is-real-and-what-is-assumed)
12. [Named results used](#12-named-results-used)

---

## 0. Postulates and notation

| Tag | Postulate |
|---|---|
| P1 | The multiverse is real. Eternal inflation and the string landscape hold: the scalar potential $V(\phi_i)$ has about $10^{500}$ local minima, and each minimum is a separate universe with its own constants. |
| P2 | Exotic matter exists. Negative energy density that violates the null energy condition (NEC) can be produced in macroscopic amounts and kept stable. Quantum inequalities can be exceeded. |
| P3 | The vacuum can be engineered. A region can be pushed into a false vacuum, and the Farhi–Guth singularity obstacle to creating a child universe can be bypassed. |
| P4 | Integrated Information Theory is correct: a system with integrated information $\Phi > 0$ is conscious. |
| P5 | The builder controls energy and matter at Kardashev type III scale or above. |

Signature is $(-,+,+,+)$. Greek indices run over $0..3$, Latin indices over $1..3$, and repeated indices are summed. Field theory sections use $\hbar = c = 1$ and the reduced Planck mass

```math
M_P = (8\pi G)^{-1/2} = 2.44 \times 10^{18}\ \mathrm{GeV}.
```

Numerical results are in SI units unless stated otherwise.

---

## 1. Spacetime and the field equations

### 1.1 Metric

Spacetime is a 4-dimensional manifold. The interval between two nearby events is

```math
ds^2 = g_{\mu\nu}(x)\, dx^\mu dx^\nu, \qquad \text{flat space: } g_{\mu\nu} = \eta_{\mu\nu} = \mathrm{diag}(-c^2, 1, 1, 1).
```

$g_{\mu\nu}$ is a symmetric $4\times4$ matrix, so it has 10 independent components. Gravity is these 10 functions.

### 1.2 Connection

To differentiate a vector on a curved manifold we define $\nabla_\mu V^\lambda = \partial_\mu V^\lambda + \Gamma^\lambda_{\mu\nu} V^\nu$ and impose two conditions: no torsion ($\Gamma^\lambda_{\mu\nu} = \Gamma^\lambda_{\nu\mu}$) and metric compatibility ($\nabla_\lambda g_{\mu\nu} = 0$). Written out, the second condition is

```math
\partial_\lambda g_{\mu\nu} = \Gamma^\sigma_{\lambda\mu} g_{\sigma\nu} + \Gamma^\sigma_{\lambda\nu} g_{\mu\sigma}.
```

Write it three times with the indices permuted cyclically ($\lambda\mu\nu \to \mu\nu\lambda \to \nu\lambda\mu$), add the first two and subtract the third. Symmetry cancels two pairs of terms and leaves $\partial_\mu g_{\nu\lambda} + \partial_\nu g_{\lambda\mu} - \partial_\lambda g_{\mu\nu} = 2\Gamma^\sigma_{\mu\nu} g_{\sigma\lambda}$. Multiplying by $g^{\lambda\rho}$:

```math
\Gamma^\rho_{\mu\nu} = \tfrac12\, g^{\rho\lambda}\left(\partial_\mu g_{\nu\lambda} + \partial_\nu g_{\lambda\mu} - \partial_\lambda g_{\mu\nu}\right).
```

### 1.3 Geodesics

A free body extremizes its proper time $\tau = \int \sqrt{-g_{\mu\nu}\dot x^\mu \dot x^\nu}\, d\lambda$. The Euler–Lagrange equation, with the connection above, gives

```math
\frac{d^2 x^\rho}{d\tau^2} + \Gamma^\rho_{\mu\nu}\frac{dx^\mu}{d\tau}\frac{dx^\nu}{d\tau} = 0.
```

There is no gravitational force. The body follows the straightest path the geometry allows, so controlling gravity means controlling $\Gamma$, which means controlling $g_{\mu\nu}$.

### 1.4 Curvature

On a curved manifold covariant derivatives do not commute, and the commutator defines the curvature: $[\nabla_\mu, \nabla_\nu] V^\rho = R^\rho{}_{\sigma\mu\nu} V^\sigma$. Substituting the connection:

```math
R^\rho{}_{\sigma\mu\nu} = \partial_\mu \Gamma^\rho_{\nu\sigma} - \partial_\nu \Gamma^\rho_{\mu\sigma} + \Gamma^\rho_{\mu\lambda}\Gamma^\lambda_{\nu\sigma} - \Gamma^\rho_{\nu\lambda}\Gamma^\lambda_{\mu\sigma},
\qquad R_{\mu\nu} = R^\rho{}_{\mu\rho\nu}, \qquad R = g^{\mu\nu} R_{\mu\nu}.
```

### 1.5 Einstein equations from an action

The simplest scalar we can build from curvature is $R$ itself:

```math
S = \int d^4x \sqrt{-g}\left[\frac{c^4}{16\pi G}(R - 2\Lambda) + \mathcal{L}_m\right].
```

Varying it needs three identities:

```math
\delta\sqrt{-g} = -\tfrac12\sqrt{-g}\, g_{\mu\nu}\,\delta g^{\mu\nu}, \qquad
\delta R = R_{\mu\nu}\,\delta g^{\mu\nu} + \nabla_\sigma(\ldots)^\sigma, \qquad
T_{\mu\nu} \equiv -\frac{2}{\sqrt{-g}}\frac{\delta(\sqrt{-g}\,\mathcal{L}_m)}{\delta g^{\mu\nu}}.
```

The first follows from $\delta \ln\det g = g^{\mu\nu}\delta g_{\mu\nu}$. The total derivative in the second is a boundary term and drops out. Setting $\delta S = 0$:

```math
G_{\mu\nu} + \Lambda g_{\mu\nu} = \frac{8\pi G}{c^4} T_{\mu\nu}, \qquad G_{\mu\nu} \equiv R_{\mu\nu} - \tfrac12 R\, g_{\mu\nu}.
```

The factor $8\pi G/c^4$ is fixed by the Newtonian limit. For weak static fields $g_{00} \approx -(1 + 2\Phi/c^2)c^2$, which gives $R_{00} \approx \nabla^2\Phi/c^2$. The 00 component of the field equation reproduces $\nabla^2\Phi = 4\pi G\rho$ only with this coefficient.

The Bianchi identity $\nabla^\mu G_{\mu\nu} = 0$ then forces $\nabla^\mu T_{\mu\nu} = 0$: energy and momentum are conserved locally. Building a universe means choosing a solution of the field equations and constructing the $T_{\mu\nu}$ that produces it.

---

## 2. Starting the universe

### 2.1 The inflaton

By P1, Universe-O starts from a scalar field $\phi$ in the landscape:

```math
S_\phi = \int d^4x\sqrt{-g}\left[-\tfrac12 g^{\mu\nu}\partial_\mu\phi\,\partial_\nu\phi - V(\phi)\right]
\;\Rightarrow\;
T_{\mu\nu} = \partial_\mu\phi\,\partial_\nu\phi - g_{\mu\nu}\left[\tfrac12(\partial\phi)^2 + V\right].
```

For a homogeneous field $\phi(t)$ this is a perfect fluid with

```math
\rho = \tfrac12\dot\phi^2 + V, \qquad p = \tfrac12\dot\phi^2 - V.
```

When $V \gg \dot\phi^2$, $p \approx -\rho$. Negative pressure makes gravity repulsive.

### 2.2 FLRW metric and Friedmann equations

Homogeneity and isotropy require the spatial slices to be maximally symmetric. The only free function left is the scale factor $a(t)$, and $k \in \{-1, 0, +1\}$ sets the spatial curvature ($c = 1$):

```math
ds^2 = -dt^2 + a(t)^2\left[\frac{dr^2}{1 - kr^2} + r^2 d\Omega^2\right].
```

The nonzero connection components are $\Gamma^0_{ij} = a\dot a\,\gamma_{ij}$ and $\Gamma^i_{0j} = (\dot a/a)\delta^i_j$. The curvature is

```math
R_{00} = -3\frac{\ddot a}{a}, \qquad R_{ij} = (a\ddot a + 2\dot a^2 + 2k)\gamma_{ij}, \qquad R = 6\left(\frac{\ddot a}{a} + \frac{\dot a^2}{a^2} + \frac{k}{a^2}\right).
```

With a perfect fluid $T_{\mu\nu} = (\rho + p)u_\mu u_\nu + p g_{\mu\nu}$, the 00 component and the trace of the field equations give

```math
H^2 \equiv \left(\frac{\dot a}{a}\right)^2 = \frac{8\pi G}{3}\rho - \frac{k}{a^2} + \frac{\Lambda}{3}, \qquad
\frac{\ddot a}{a} = -\frac{4\pi G}{3}(\rho + 3p) + \frac{\Lambda}{3}.
```

$\nabla_\mu T^{\mu 0} = 0$ gives the continuity equation

```math
\dot\rho + 3H(\rho + p) = 0 \quad\Rightarrow\quad \rho \propto a^{-3(1+w)} \text{ for } p = w\rho.
```

Inserting this into the first Friedmann equation with $k = 0$:

| Content | $w$ | $a(t)$ |
|---|---|---|
| Matter | 0 | $t^{2/3}$ |
| Radiation | 1/3 | $t^{1/2}$ |
| Vacuum | $-1$ | $e^{Ht}$ |

In the vacuum case $\ddot a > 0$. That is inflation.

### 2.3 Inflation dynamics

Putting $\rho$ and $p$ of the field into the continuity equation and dividing by $\dot\phi$ gives the Klein–Gordon equation in an expanding background:

```math
\ddot\phi + 3H\dot\phi + V'(\phi) = 0, \qquad H^2 = \frac{1}{3M_P^2}\left(\tfrac12\dot\phi^2 + V\right).
```

In slow roll, $\dot\phi^2 \ll V$ and $|\ddot\phi| \ll |3H\dot\phi|$, so $H^2 \approx V/3M_P^2$ and $3H\dot\phi \approx -V'$. Both conditions reduce to two small parameters:

```math
\epsilon = \frac{M_P^2}{2}\left(\frac{V'}{V}\right)^2 \ll 1, \qquad \eta = M_P^2\frac{V''}{V}, \quad |\eta| \ll 1.
```

The amount of expansion is the number of e-folds:

```math
N = \int H\, dt = \int \frac{H}{\dot\phi}\, d\phi = \frac{1}{M_P^2}\int_{\phi_e}^{\phi_i}\frac{V}{V'}\, d\phi.
```

Example: $V = \tfrac12 m^2\phi^2$. Then $V/V' = \phi/2$ and

```math
N = \frac{\phi_i^2 - \phi_e^2}{4M_P^2}, \qquad \epsilon = \frac{2M_P^2}{\phi^2}.
```

Inflation ends when $\epsilon = 1$, so $\phi_e = \sqrt2\,M_P$. Solving the horizon and flatness problems needs $N = 60$:

```math
\phi_i^2 = (4N + 2)M_P^2 = 242\,M_P^2 \quad\Rightarrow\quad \phi_i \approx 15.6\,M_P.
```

The region grows by $e^{60} \approx 10^{26}$, and the curvature term $k/a^2$ shrinks by $e^{-120}$. The universe comes out flat.

### 2.4 Where the mass for billions of stars comes from

During inflation $\rho \approx V$ stays constant while the volume grows as $a^3$, so the total field energy grows as $e^{3Ht}$. This does not break energy conservation: an expanding spacetime has no time-translation symmetry, and in a closed universe the matter energy is balanced exactly by negative gravitational energy, for a total of zero.

When inflation ends, $\phi$ oscillates around its minimum and decays into particles at rate $\Gamma_\phi$ (reheating):

```math
T_{\rm rh} \approx \left(\frac{90}{\pi^2 g_*}\right)^{1/4}\sqrt{\Gamma_\phi M_P},
```

where $g_*$ counts the relativistic degrees of freedom in equilibrium. One galaxy of $10^{11}$ stars with mean mass $0.35\,M_\odot$ needs

```math
E = Mc^2 = 10^{11} \times 0.35\,M_\odot \times c^2 \approx 6.3\times10^{57}\ \mathrm{J},
```

a negligible fraction of what inflation releases.

Matter and antimatter must not annihilate each other, so the chosen vacuum has to satisfy the three Sakharov conditions: baryon number violation, C and CP violation, and departure from thermal equilibrium. In our universe the result is $\eta_B = n_B/n_\gamma \approx 6\times10^{-10}$.

### 2.5 Seeds of galaxies

In de Sitter space the field fluctuates by $\delta\phi = H/2\pi$. This becomes a curvature perturbation $\zeta = H\,\delta\phi/\dot\phi$. With the slow-roll relations:

```math
P_\zeta = \frac{H^2}{8\pi^2\epsilon M_P^2} = \frac{V}{24\pi^2\epsilon M_P^4}, \qquad n_s - 1 = 2\eta - 6\epsilon.
```

The builder picks the density of galaxies by shaping $V$. In our universe $P_\zeta \approx 2.1\times10^{-9}$. For $m^2\phi^2$, $\epsilon = \eta = 1/(2N)$, so $n_s = 1 - 2/N \approx 0.967$.

The seeds grow in the matter era. For $\delta = \delta\rho/\rho$:

```math
\ddot\delta + 2H\dot\delta = 4\pi G\bar\rho\,\delta.
```

With $a \propto t^{2/3}$ the growing solution is $\delta \propto t^{2/3} \propto a$. When the linear contrast reaches $\delta_c = 1.686$ (spherical collapse), the region collapses into a galaxy halo.

---

## 3. Building and controlling stars

### 3.1 Virial theorem

Take the moment of inertia $I = \sum m_i r_i^2$. Differentiating twice with Newton's law gives $\tfrac12\ddot I = 2K + U$, where $K$ is the kinetic energy and $U$ the gravitational energy. In equilibrium $\ddot I = 0$:

```math
2K + U = 0.
```

### 3.2 Jeans mass

For a uniform sphere, build the mass shell by shell: $dU = -Gm(r)\,dm/r$ with $m = \tfrac43\pi\rho r^3$ and $dm = 4\pi\rho r^2 dr$:

```math
U = -\int_0^R \frac{16\pi^2}{3}G\rho^2 r^4\, dr = -\frac35\frac{GM^2}{R}.
```

The thermal energy is $K = \tfrac32 NkT$ with $N = M/\mu m_H$, where $\mu$ is the mean molecular weight. The cloud collapses when $2K < |U|$. Substituting $R = (3M/4\pi\rho)^{1/3}$:

```math
M > M_J = \left(\frac{5kT}{G\mu m_H}\right)^{3/2}\left(\frac{3}{4\pi\rho}\right)^{1/2}.
```

The collapse time follows from $\ddot r = -GM/r^2$. Its energy integral is $\dot r^2 = 2GM(1/r - 1/R)$, and the substitution $r = R\cos^2\theta$ turns the time integral into $t = (\pi/2)\sqrt{R^3/2GM}$:

```math
t_{\rm ff} = \sqrt{\frac{3\pi}{32 G\rho}}.
```

For a molecular cloud with $T = 10$ K, $n = 10^4\ \mathrm{cm^{-3}}$ and $\mu = 2.33$: $\rho = 3.9\times10^{-17}\ \mathrm{kg/m^3}$, $M_J \approx 5.4\,M_\odot$ and $t_{\rm ff} \approx 3.4\times10^5$ yr. Cooling the gas (lower $T$) or compressing it (higher $\rho$) lowers $M_J$, and the cloud breaks into smaller pieces.

### 3.3 How many stars

For a Salpeter initial mass function $\xi(m) \propto m^{-2.35}$ between 0.1 and 100 $M_\odot$:

```math
\langle m\rangle = \frac{\int m\,\xi(m)\, dm}{\int \xi(m)\, dm} \approx 0.35\,M_\odot, \qquad N_\star = \frac{\varepsilon_{\rm SF} M_{\rm gas}}{\langle m\rangle}.
```

$10^{11}$ stars with a star formation efficiency $\varepsilon_{\rm SF} = 0.3$ need $M_{\rm gas} \approx 1.2\times10^{11}\,M_\odot$.

### 3.4 Stellar structure

Force balance on a thin shell, mass continuity, energy generation ($\varepsilon$ is power per unit mass) and radiative diffusion ($F = -\frac{4acT^3}{3\kappa\rho}\frac{dT}{dr}$ with $L = 4\pi r^2 F$) give four equations:

```math
\frac{dP}{dr} = -\frac{Gm\rho}{r^2}, \qquad
\frac{dm}{dr} = 4\pi r^2\rho, \qquad
\frac{dL}{dr} = 4\pi r^2\rho\varepsilon, \qquad
\frac{dT}{dr} = -\frac{3\kappa\rho L}{16\pi a c r^2 T^3}.
```

$\kappa$ is the opacity (m²/kg) and $a = 4\sigma/c$ the radiation constant.

### 3.5 Luminosity and lifetime

Replace derivatives with ratios ($d/dr \to 1/R$). Hydrostatic balance gives $P \sim GM^2/R^4$. The ideal gas law $P = \rho kT/\mu m_H$ with $\rho \sim M/R^3$ gives

```math
T \sim \frac{G\mu m_H M}{kR}.
```

Radiative transport gives $L \sim R^2\cdot\frac{acT^4}{\kappa\rho R} \sim \frac{ac}{\kappa}\frac{R^4T^4}{M}$. Substituting $T$, the radius cancels completely:

```math
L \propto \frac{\mu^4 M^3}{\kappa}, \qquad t_\star = \frac{f X \varepsilon_{\rm nuc} M c^2}{L} \propto \frac{\kappa}{\mu^4 M^2}.
```

For the Sun, with burning core fraction $f = 0.1$, hydrogen fraction $X = 0.7$ and H→He mass-energy efficiency $\varepsilon_{\rm nuc} = 0.007$, this gives $t_\odot \approx 7\times10^9$ yr, on the order of $10^{10}$ yr.

### 3.6 The control panel

In solar units:

```math
\frac{L}{L_\odot} = \left(\frac{\mu}{\mu_\odot}\right)^4\left(\frac{M}{M_\odot}\right)^3\frac{\kappa_\odot}{\kappa}.
```

The birth mass $M$ is the coarsest knob. Doubling it raises $L$ by a factor of 8 and cuts the lifetime by a factor of 4.

Composition sets $\mu$: about 0.6 for pure hydrogen plasma and 1.33 for pure helium. Adding helium can raise $L$ by up to $(1.33/0.6)^4 \approx 24$.

Opacity follows Kramers' law, $\kappa \propto Z(1+X)\rho T^{-3.5}$. Injecting metals ($Z$) raises $\kappa$, which dims the star and extends its life.

At fixed $L$, $\mu^4/\kappa \propto L/M^3$, so $t_\star \propto M/L$. The only way to lengthen a star's life without changing its brightness is to feed hydrogen into the core.

Radiation pressure cannot exceed gravity. With electron scattering opacity $\kappa_{\rm es} = 0.034$ m²/kg:

```math
L_{\rm Edd} = \frac{4\pi G M c}{\kappa_{\rm es}} \approx 3.8\times10^4\,L_\odot\,\frac{M}{M_\odot}.
```

Setting $M^3 = 3.8\times10^4 M$ (solar units) gives $M_{\max} \approx 200\,M_\odot$. The lower limit is about $0.08\,M_\odot$: below it, electron degeneracy pressure stops the core before it reaches the $\sim3\times10^6$ K needed for hydrogen burning.

---

## 4. The wormhole network

### 4.1 Morris–Thorne metric

The most general static, spherically symmetric traversable geometry is

```math
ds^2 = -e^{2\Phi(r)}c^2 dt^2 + \frac{dr^2}{1 - b(r)/r} + r^2 d\Omega^2.
```

$\Phi(r)$ is the redshift function. It comes from $g_{tt}$ and sets clock rates and tidal forces. It must be finite everywhere, otherwise a horizon forms. $b(r)$ is the shape function. The throat sits at $r = b_0$ with $b(b_0) = b_0$.

### 4.2 Embedding and the flare-out condition

Take the slice $t = $ const, $\theta = \pi/2$ and match it to the surface $dz^2 + dr^2 + r^2 d\varphi^2$ in flat 3-space. The result is $dz/dr = \pm(r/b - 1)^{-1/2}$. For the throat to open like a funnel we need $d^2r/dz^2 > 0$:

```math
\frac{d^2 r}{dz^2} = \frac{b - b' r}{2b^2} > 0 \quad\Rightarrow\quad b'(b_0) < 1.
```

### 4.3 The matter the geometry needs

Put the metric into the field equations and read them in the orthonormal frame of a static observer:

```math
\rho c^2 = \frac{c^4}{8\pi G}\frac{b'}{r^2}, \qquad
\tau = \frac{c^4}{8\pi G}\frac{b/r - 2(r - b)\Phi'}{r^2}, \qquad
p = \frac r2\left[(\rho c^2 - \tau)\Phi' - \tau'\right] - \tau.
```

$\tau$ is the radial tension (negative pressure). $p$ follows from $\nabla_\mu T^{\mu r} = 0$.

### 4.4 Proof that exotic matter is required

For a null vector $k^\mu$ the NEC says $T_{\mu\nu}k^\mu k^\nu \ge 0$. In the radial direction this is $\rho c^2 - \tau \ge 0$. At the throat $r - b = 0$, so the $\Phi'$ term drops out:

```math
(\rho c^2 - \tau)\Big|_{b_0} = \frac{c^4}{8\pi G}\frac{b'(b_0) - 1}{b_0^2} < 0.
```

The flare-out condition makes this negative in every case. A traversable wormhole is impossible without exotic matter. This is where P2 comes in.

### 4.5 A concrete design

Choose $\Phi = 0$ and $b = b_0^2/r$ (the Ellis form). Then $b'(b_0) = -1 < 1$, so the throat flares out. The density is

```math
\rho c^2 = -\frac{c^4 b_0^2}{8\pi G r^4}.
```

The total exotic mass:

```math
M_{\rm ex} = \int_{b_0}^{\infty} 4\pi r^2\rho\, dr = -\frac{c^2 b_0^2}{2G}\int_{b_0}^{\infty}\frac{dr}{r^2} = -\frac{c^2 b_0}{2G}.
```

With $c^2/G = 1.35\times10^{27}$ kg/m, a throat of $b_0 = 1$ km needs $M_{\rm ex} \approx -6.7\times10^{29}$ kg $\approx -0.34\,M_\odot$.

The proper radial distance follows from $d\ell = dr/\sqrt{1 - b_0^2/r^2}$:

```math
\ell = \pm\sqrt{r^2 - b_0^2}, \qquad r(\ell) = \sqrt{\ell^2 + b_0^2}.
```

The coordinate $\ell$ passes smoothly through the throat: $\ell < 0$ is one galaxy, $\ell > 0$ the other.

### 4.6 Crossing time

With $\Phi = 0$ the radial tidal acceleration vanishes. A traveller of height $\xi$ moving at speed $v$ (Lorentz factor $\gamma$) feels a lateral tidal acceleration that must stay below Earth gravity:

```math
|\Delta a| = \frac{\gamma^2 v^2}{2r^2}\left|b' - \frac br\right|\xi \le g_\oplus.
```

At the throat $|b' - b/r| = 2$, so

```math
v \le \frac{b_0}{\gamma}\sqrt{\frac{g_\oplus}{\xi}} \;\xrightarrow{\;b_0 = 1\ \mathrm{km},\ \xi = 2\ \mathrm{m}\;}\; v \lesssim 2.2\ \mathrm{km/s}.
```

Crossing the region $-5\ \mathrm{km} < \ell < 5\ \mathrm{km}$ takes about 4.5 s. The outside distance between the mouths, whether 2 million or 200 million light years, never appears in the metric. The crossing time depends only on the throat geometry.

### 4.7 Placing the mouths

The wormholes are built before inflation, in a small region. A throat is a gravitationally bound structure and does not expand, but the proper distance between its mouths grows with $a(t)$ by $e^{60} \approx 10^{26}$. The mouths end up millions of light years apart without anyone carrying them. If the mouths moved relative to each other, closed timelike curves could form, so they are kept comoving.

---

## 5. Child universes with their own laws

### 5.1 Thin-wall bubble

Let two vacua differ in energy density by $\varepsilon = V_+ - V_-$, separated by a wall of tension $\sigma$. The wall profile obeys the first integral $\tfrac12\phi'^2 = V(\phi) - V_+$, so

```math
\sigma = \int \phi'^2\, dx = \int \sqrt{2(V - V_+)}\, d\phi.
```

The Euclidean O(4) bounce action and the nucleation rate are

```math
B(R) = 2\pi^2 R^3\sigma - \frac{\pi^2}{2}R^4\varepsilon
\;\Rightarrow\;
R_c = \frac{3\sigma}{\varepsilon}, \qquad
B = \frac{27\pi^2\sigma^4}{2\varepsilon^3}, \qquad
\frac{\Gamma}{V} = A\, e^{-B/\hbar}.
```

$R_c$ comes from $dB/dR = 0$, and $B$ from putting $R_c$ back in.

### 5.2 Child universe

Here we want the reverse: a bubble of false (high-energy) vacuum inside our true vacuum. Inside, the Hubble rate is $H_f^2 = 8\pi G\rho_f/3c^2$. The bubble inflates if it is larger than its own Hubble radius. Seen from outside, its mass is

```math
M \approx \frac{4\pi}{3}\frac{\rho_f}{c^2}\left(\frac{c}{H_f}\right)^3 \propto \rho_f^{-1/2}.
```

At the grand unification scale, $\rho_f = (10^{16}\ \mathrm{GeV})^4/(\hbar c)^3 \approx 2\times10^{101}\ \mathrm{J/m^3}$. Then $c/H_f \approx 8\times10^{-30}$ m and $M \approx 6$ grams. An outside observer sees a tiny black hole. Inside, a new universe inflates and pinches off from ours (Blau–Guendelman–Guth). The Farhi–Guth theorem says that doing this classically requires an initial singularity. P3 removes that obstacle.

### 5.3 Choosing the laws

By P1, the field inside the bubble is placed in a chosen minimum $\phi_k$. The constants are functions of the vacuum:

```math
m_e = \frac{y_e v}{\sqrt2}, \qquad
\frac{1}{\alpha(\mu)} = \frac{1}{\alpha(\mu_0)} - \frac{b}{2\pi}\ln\frac{\mu}{\mu_0}, \qquad
G_{\rm eff} = \frac{1}{8\pi M_{P,\rm eff}^2}.
```

Here $v$ is the Higgs vacuum expectation value, $y_e$ the electron Yukawa coupling and $b$ a beta-function coefficient. The consequences can be derived.

Chemistry. The Bohr radius is

```math
a_0 = \frac{\hbar}{\alpha m_e c} = 5.3\times10^{-11}\ \mathrm{m}.
```

Change $\alpha$ or $v$ and every atom and molecule changes with it.

Star masses. The Fermi energy of relativistic degenerate electrons is $E_F \sim \hbar c N^{1/3}/R$, and the gravitational energy per nucleon is $\sim GNm_p^2/R$. Both scale as $1/R$, so collapse wins once

```math
N > \left(\frac{\hbar c}{G m_p^2}\right)^{3/2} = \alpha_G^{-3/2}, \qquad \alpha_G = \frac{G m_p^2}{\hbar c} = 5.9\times10^{-39}.
```

This gives $N_\star \approx 2\times10^{57}$ nucleons and $M_\star \approx 1.9\,M_\odot$. A larger $G$ makes smaller, shorter-lived stars.

Number of dimensions. In $d$ space dimensions the gravitational potential goes as $r^{-(d-2)}$. The effective potential $V_{\rm eff} = -k/r^n + L^2/2mr^2$ has a stable minimum only for $n < 2$, which means $d < 4$. Planets with stable orbits need $d = 3$.

Before the child universe pinches off, it can be kept connected to ours as an Einstein–Rosen bridge held open with exotic matter (section 4). That bridge is the way in.

---

## 6. A galaxy that thinks

### 6.1 Energy: Dyson and Matrioshka shells

A shell of radius $R$ in equilibrium radiates $L = 4\pi R^2\sigma T^4$. For the Sun at 1 AU, $T \approx 394$ K. Nested shells reuse the waste heat of the inner layer and radiate at a lower temperature $T_{\rm out}$ from the outermost one.

### 6.2 Landauer limit

Erasing one bit halves the number of accessible states, so $\Delta S = k\ln2$. The second law requires $Q \ge T\Delta S$:

```math
E_{\rm bit} \ge kT\ln 2 \quad\Rightarrow\quad \dot N_{\rm bit} \le \frac{L}{kT\ln2}.
```

| Radiating temperature | Bit erasures per second, one Sun |
|---|---|
| 394 K | $1.0\times10^{47}$ |
| 30 K | $1.3\times10^{48}$ |
| 3 K | $1.3\times10^{49}$ |

$10^9$ stars at 3 K give $1.3\times10^{58}$ bit/s. A human brain runs at about $10^{16}$ operations per second, so this is roughly $10^{42}$ brains.

### 6.3 Speed and memory limits

By the Margolus–Levitin theorem, a quantum state needs at least $\tau_\perp \ge \pi\hbar/2E$ to evolve into an orthogonal state. The Bekenstein bound limits the information in a region of radius $R$ and energy $E$:

```math
\frac{\text{ops}}{\mathrm{s}} \le \frac{2E}{\pi\hbar}\ \ (1\ \mathrm{kg}: 5.4\times10^{50}), \qquad
I \le \frac{2\pi R E}{\hbar c\ln2}\ \ (1\ \mathrm{kg},\ 1\ \mathrm{m}: 2.6\times10^{43}\ \text{bits}).
```

### 6.4 Latency and the wormhole fix

In a galaxy $D = 10^5$ light years across, a signal needs $\tau = D/c = 10^5$ years. The "thought rate" $f \sim 1/\tau \approx 3\times10^{-13}$ Hz is far too slow for a single integrated mind.

With wormhole links of length $\ell = 10$ km, $\tau = \ell/c = 3.3\times10^{-5}$ s. If each node has $k = 10$ links in a small-world network of $N = 10^9$ nodes, the network diameter is

```math
\frac{\ln N}{\ln k} = \frac{\ln 10^9}{\ln 10} = 9 \text{ hops},
```

so the global latency is about $3\times10^{-4}$ s and $f \sim 3$ kHz, faster than neuron firing rates (about 100 Hz).

Data links can use $b_0 = 1$ m, which from section 4.5 needs $M_{\rm ex} = -6.7\times10^{26}$ kg per link. $5\times10^9$ links total about $-1.7\times10^6\,M_\odot$, around $10^{-5}$ of the galaxy's mass.

### 6.5 Condition for consciousness (P4)

The integrated information of a system $S$ is measured against the partition that loses the least information:

```math
\Phi(S) = \min_{\mathcal P} D_{\rm KL}\!\left[p(S_t\,|\,S_{t-1})\ \Big\|\ \prod_k p(M^k_t\,|\,M^k_{t-1})\right].
```

For $\Phi$ to be large, every cut through the network must carry high Shannon capacity, $C = B\log_2(1 + S/N)$, and the minimum cut must not be a bottleneck. The wormhole links provide exactly that.

---

## 7. Controlling spacetime, gravity and matter

### 7.1 Artificial gravity and gravity shielding

In a weak field $g_{\mu\nu} = \eta_{\mu\nu} + h_{\mu\nu}$ and, in Lorenz gauge,

```math
\partial^\alpha\partial_\alpha \bar h_{\mu\nu} = -\frac{16\pi G}{c^4}T_{\mu\nu}.
```

The static limit is $\nabla^2\Phi = 4\pi G\rho$. Gauss's law for an infinite sheet of surface density $\Sigma$ gives $2gA = 4\pi G\Sigma A$, so $g = 2\pi G\Sigma$. For 1 g:

```math
\Sigma = \frac{g_\oplus}{2\pi G} \approx 2.3\times10^{10}\ \mathrm{kg/m^2}.
```

A positive sheet and a negative one (P2) form a gravity capacitor: the field between them is $4\pi G\Sigma$ and zero outside.

### 7.2 Warp drive (Alcubierre)

For moving wormhole mouths and local travel:

```math
ds^2 = -c^2dt^2 + \left(dx - v_s f(r_s)\,dt\right)^2 + dy^2 + dz^2, \qquad
T^{00} = -\frac{c^4}{8\pi G}\frac{v_s^2(y^2 + z^2)}{4r_s^2}\left(\frac{df}{dr_s}\right)^2 < 0.
```

$f$ is 1 inside the bubble and 0 outside. The ship inside is locally at rest on a geodesic while space contracts ahead of it and expands behind. $T^{00} < 0$ means P2 is needed again.

### 7.3 Source of negative energy: the Casimir effect

Between two plates separated by $a$, the wave number across the gap is quantized, $q_n = n\pi/a$. With two polarizations, the zero-point energy per area is

```math
\frac EA = \sum_n 2\cdot\frac\hbar2\int\frac{d^2k}{(2\pi)^2}\, c\sqrt{k^2 + q_n^2}.
```

In dimensional regularization

```math
\int\frac{d^2k}{(2\pi)^2}\sqrt{k^2 + q^2} = \frac{\Gamma(-3/2)}{4\pi\,\Gamma(-1/2)}\,q^3 = -\frac{q^3}{6\pi},
```

so $E/A = -\frac{\hbar c\pi^2}{6a^3}\sum n^3 = -\frac{\hbar c\pi^2}{6a^3}\zeta(-3)$. With $\zeta(-3) = 1/120$:

```math
\frac EA = -\frac{\pi^2\hbar c}{720\,a^3}, \qquad P = -\frac{\pi^2\hbar c}{240\,a^4}.
```

For $a = 1\ \mu$m, $E/A = -4.3\times10^{-10}\ \mathrm{J/m^2}$ and $P = -1.3\times10^{-3}$ Pa. This negative energy is real but tiny. The Ford–Roman quantum inequality

```math
\int \rho(t)\,\frac{t_0/\pi}{t^2 + t_0^2}\,dt \ge -\frac{3\hbar}{32\pi^2 c^3 t_0^4}
```

forbids holding large negative energy for long. Reaching $-0.34\,M_\odot$ requires P2.

### 7.4 Matter from energy

The critical field at which the vacuum produces electron-positron pairs (Schwinger), and the pair production rate:

```math
E_c = \frac{m_e^2 c^3}{e\hbar} \approx 1.3\times10^{18}\ \mathrm{V/m}, \qquad
\Gamma = \frac{e^2E^2}{4\pi^3\hbar^2 c}\sum_{n=1}^{\infty}\frac{1}{n^2}\,e^{-n\pi E_c/E}.
```

Galaxy-scale matter comes from reheating (section 2.4). Local production uses the Schwinger mechanism or $\gamma\gamma \to e^+e^-$, with threshold $E_1E_2(1 - \cos\theta) \ge 2m_e^2c^4$.

---

## 8. The creation algorithm

1. Choose the vacuum (P1). Picking $\phi_k$ fixes $\alpha$, $\alpha_G$, $v$, $d = 3$ and the Sakharov conditions (section 5.3).
2. Nucleate the bubble (P3): about 6 g of GUT-scale false vacuum (section 5.2). A new universe inflates inside it.
3. Before inflation, plant the wormhole seeds (P2, section 4).
4. Inflate for $N \ge 60$ e-folds. The value of $P_\zeta$ sets the galaxy density (section 2.5), and inflation pulls the mouths $10^{26}$ times apart.
5. Reheat (section 2.4). Baryons form, and nucleosynthesis yields $X \approx 0.75$, $Y \approx 0.25$, which sets $\mu$.
6. Let structure form. $\delta$ grows as $a$ and collapses at $\delta_c = 1.686$. Gas cools, Jeans fragmentation sets in (section 3.2) and $N_\star = \varepsilon_{\rm SF}M/\langle m\rangle$ stars are born.
7. Tune the stars (section 3.6): $L \propto \mu^4M^3/\kappa$ and $t \propto \kappa/\mu^4M^2$, within $0.08$ to $200\,M_\odot$.
8. Compute and think: $10^9$ Matrioshka shells, $k = 10$ wormhole links per node, $1.3\times10^{58}$ bit/s, $\Phi > 0$ (P4).
9. Local control: gravity capacitors (7.1), warp (7.2), Schwinger pair production (7.4). For a new child universe, return to step 2.

---

## 9. Numbers at a glance

| Quantity | Formula | Value |
|---|---|---|
| Child universe mass | $\tfrac{4\pi}{3}\rho_f c^{-2}(c/H_f)^3$ | ≈ 6 g |
| Start of inflation | $\phi_i = \sqrt{4N + 2}\,M_P$ | $15.6\,M_P$ |
| Mass-energy of one galaxy of stars | $Mc^2$ | $6.3\times10^{57}$ J |
| Jeans mass (10 K, $10^4$ cm⁻³) | section 3.2 | $5.4\,M_\odot$ |
| Free-fall time | $\sqrt{3\pi/32G\rho}$ | $3.4\times10^5$ yr |
| Mean stellar mass (Salpeter 0.1–100) | $\int m\xi/\int\xi$ | $0.35\,M_\odot$ |
| Solar lifetime | $fX\varepsilon_{\rm nuc}Mc^2/L$ | ~$10^{10}$ yr |
| Largest star | $L \propto M^3 = L_{\rm Edd}$ | ≈ $200\,M_\odot$ |
| Exotic mass, 1 km throat | $-c^2 b_0/2G$ | $-0.34\,M_\odot$ |
| Crossing time, 1 km throat | $v \le b_0\sqrt{g/\xi}$ | ≈ 4.5 s |
| Galaxy computer | $N L/kT\ln2$ | $1.3\times10^{58}$ bit/s |
| Network latency | $(\ln N/\ln k)\,\ell/c$ | $3\times10^{-4}$ s |
| Exotic mass of the network | $5\times10^9 \times 6.7\times10^{26}$ kg | $-1.7\times10^6\,M_\odot$ |
| 1 g gravity sheet | $g/2\pi G$ | $2.3\times10^{10}$ kg/m² |
| Schwinger field | $m_e^2c^3/e\hbar$ | $1.3\times10^{18}$ V/m |

---

## 10. How the image was made

The picture at the top is not an artist's impression. Every pixel was computed by tracing a light ray backwards from the camera through the wormhole of section 4.5 and looking up what that ray sees. No AI image model was used.

### 10.1 Light rays through the throat

The render uses the same Ellis throat as section 4.5 ($\Phi = 0$, $b = b_0^2/r$). In the coordinate $\ell$ the metric is

```math
ds^2 = -c^2dt^2 + d\ell^2 + (b_0^2 + \ell^2)\,d\Omega^2.
```

Spherical symmetry lets every light ray stay in a plane. Two quantities are conserved along a null geodesic, and with impact parameter $b$ they give

```math
\left(\frac{d\ell}{d\lambda}\right)^2 = 1 - \frac{b^2}{b_0^2 + \ell^2}, \qquad
\frac{d\varphi}{d\lambda} = \frac{b}{b_0^2 + \ell^2}
\quad\Rightarrow\quad
\frac{d\varphi}{d\ell} = \frac{b}{\sqrt{b_0^2 + \ell^2}\,\sqrt{b_0^2 + \ell^2 - b^2}}.
```

The camera sits at $\ell_c$ on our side, at radius $r_c = \sqrt{b_0^2 + \ell_c^2}$. A pixel whose ray makes an angle $\theta$ with the direction to the throat has $b = r_c\sin\theta$. Three cases follow.

If $b < b_0$, the ray goes through the throat and escapes to $\ell \to -\infty$, into the other universe:

```math
\varphi = \int_{-\infty}^{\ell_c}\frac{d\varphi}{d\ell}\,d\ell.
```

If $b > b_0$, the ray turns around at $\ell_t = \sqrt{b^2 - b_0^2}$ and comes back to our side. The turning point is an integrable singularity. The substitution $x^2 = b_0^2 + \ell^2 - b^2$ removes it:

```math
\varphi = \int_0^{x_c}\frac{b\,dx}{\sqrt{(x^2 + b^2 - b_0^2)(x^2 + b^2)}} + \int_0^{\infty}\frac{b\,dx}{\sqrt{(x^2 + b^2 - b_0^2)(x^2 + b^2)}}, \qquad x_c = \sqrt{r_c^2 - b^2}.
```

If $\theta > 90°$, the ray points away from the throat and $\varphi = \int_{\ell_c}^{\infty} (d\varphi/d\ell)\, d\ell$.

The outward half of the turning orbit has a closed form in the complete elliptic integral $K(m)$:

```math
\varphi_{\rm out} = K\!\left(m = \frac{b_0^2}{b^2}\right),
```

and an orbit that passes all the way through the throat (from $+\infty$ to $-\infty$) sweeps $2\,(b/b_0)\,K(m = b^2/b_0^2)$. Setting $b_0 = 0$ gives $K(0) = \pi/2$, the straight-line result in flat space, which is a useful check.

The integrals were evaluated numerically (scipy `quad`) on a table of 40,001 values of $\theta$ between 0 and $\pi$. Two checks on the table for $\ell_c = 2.5\,b_0$: a ray at $\theta = 90°$ sweeps $93.4°$ (flat space: $90°$), and a ray at $\theta = 143°$ sweeps $37.7°$ (flat space: $37°$). Deviations from flat space appear only near the throat, as they should.

For the final camera at $\ell_c = 2.5\,b_0$:

```math
\theta_{\rm shadow} = \arcsin\frac{b_0}{r_c} = 21.8°, \qquad
\left.\frac{d\varphi}{d\theta}\right|_{\theta=0} = r_c\left(\frac\pi2 + \arctan\frac{\ell_c}{b_0}\right) = 7.43.
```

So the dark disk in the image has an angular radius of 21.8°, and the sky of the other universe is compressed by a factor of about 7.4 at its centre, more towards the edge. The thin bright ring at the rim is light that circles the throat many times before reaching the camera.

### 10.2 From angle to sky direction

Put the camera's angular position on the $+\hat z$ axis. For a pixel ray $\hat v$, let $\hat p$ be the unit vector along the part of $\hat v$ perpendicular to $\hat z$. After sweeping $\varphi$, the ray leaves to infinity in the direction

```math
\hat d = \cos\varphi\,\hat z + \sin\varphi\,\hat p.
```

That direction is looked up in our sky if the ray turned back, and in the other universe's sky if it went through. Gravitational lensing conserves surface brightness, so each pixel simply takes the surface brightness of the sky in direction $\hat d$. Both skies are stored as equirectangular maps in units of $10^{-0.4\mu}\cdot 4.2545\times10^{10}$ per steradian, where $\mu$ is the surface brightness in mag/arcsec².

### 10.3 Our side: real sky data

Stars come from the HYG database v4.1 (astronexus/HYG-Database on GitHub): 109,400 stars with real positions, V magnitudes and B−V colours. The Sun is removed. Positions are rotated from J2000 equatorial to galactic coordinates with the standard matrix, then into the camera frame. The direction behind the throat is galactic longitude 25°, latitude +26°, so the Milky Way band passes below the throat and is bent into arcs around it.

B−V is converted to temperature with Ballesteros' formula,

```math
T = 4600\left(\frac{1}{0.92(B - V) + 1.7} + \frac{1}{0.92(B - V) + 0.62}\right)\ \mathrm{K},
```

and the temperature to colour by integrating the Planck spectrum against analytic fits to the CIE 1931 colour matching functions (Wyman, Sloan and Shirley 2013), followed by the XYZ to linear sRGB matrix.

The diffuse light of the Milky Way is integrated along every line of sight from 5 pc to 30 kpc (140 logarithmic steps), from a model galaxy with the Sun at $R_0 = 8.2$ kpc and $z_\odot = 25$ pc:

```math
I_\lambda(\hat n) = \int_0^{s_{\max}} j_\lambda(\mathbf r(s))\; e^{-\tau_\lambda(s)}\, ds, \qquad
\tau_\lambda(s) = \frac{A_\lambda}{A_V}\,\kappa_V\int_0^s n_d(\mathbf r(s'))\,ds'.
```

| Component | Density | Parameters |
|---|---|---|
| Thin disk | $e^{-(R-R_0)/h_R - \lvert z\rvert/h_z}$ | $h_R = 2.6$ kpc, $h_z = 0.30$ kpc |
| Thick disk | $0.12\,e^{-(R-R_0)/h_R - \lvert z\rvert/h_z}$ | $h_R = 2.0$ kpc, $h_z = 0.90$ kpc |
| Bar / bulge | $180\,e^{-\sqrt{(x_b/1.1)^2 + (y_b/0.45)^2 + (z/0.33)^2}}$ | bar angle 27°, lengths in kpc |
| Young disk (blue) | $0.35\,e^{-(R-R_0)/3.0 - \lvert z\rvert/0.09}$ | $R > 3$ kpc |
| Dust | $e^{-(R-R_0)/3.2 - \lvert z\rvert/0.10}$ | $R > 2.5$ kpc, $\kappa_V = 0.921$ kpc⁻¹ (1 mag/kpc) |

The disk scale lengths and heights, the solar position and the bar angle follow Bland-Hawthorn and Gerhard (2016). The young disk, the bulge weight and the extinction ratios $A_\lambda/A_V = 0.82, 1.00, 1.32$ for the R, G, B channels are my choices. The band is normalized so that its 99th percentile has a surface brightness of 21.3 mag/arcsec².

The catalogue only goes to about magnitude 9 to 10, so 3 million fainter stars (V = 9.5 to 15.5) were added. They are placed with a probability that follows the modelled light and get magnitudes from $N(<m) \propto 10^{0.3m}$. Star clouds and dark dust filaments near the galactic plane are multi-octave noise drawn in galactic coordinates, so they stay attached to the sky when the camera turns. These statistical parts are model, not catalogue data.

The map is 8192 × 4096 pixels.

### 10.4 The other side: the created galaxy

The spiral galaxy is a face-on texture of 4096 × 4096 pixels covering 48 kpc, built from section 3:

```math
\Sigma(R,\theta) = \Sigma_{\rm disk} + \Sigma_{\rm arms} + \Sigma_{\rm bar} + \Sigma_{\rm bulge} + \Sigma_{\rm HII} + \Sigma_{\rm OB}.
```

The old disk is exponential with $R_d = 3.4$ kpc and is brightened by 60% on the arms. The arm phase is a logarithmic spiral, $\psi = 2(\theta - \ln R/\tan 15°) + w(R,\theta)$, with a weaker three-armed term at 24° pitch and a noise warp $w$ that breaks the perfect symmetry. Young blue light follows the arms in clumps. There are 15,000 H-alpha regions and 50,000 OB associations, placed along the young light. Dust lanes sit just upstream of the arms, plus a filament network. The face-on surface brightness at $R = R_d$ is set to 21.7 mag/arcsec², close to the Milky Way disk.

The observer in that universe sits 11.5 kpc above the disk plane, near the centre, so the galaxy appears face-on. Each sky pixel is intersected with the disk plane; the emission is treated as a thin slab with dust in its mid-plane, so roughly half the light passes through the dust at a path length $1/\mu$, with $\mu$ the cosine of the viewing angle. The bulge is a Sérsic $n = 4$ profile projected along the line of sight.

Stars in the created universe are drawn from a Salpeter IMF between 0.1 and 60 $M_\odot$ and given luminosity and temperature from the scaling laws of section 3:

```math
L = M^3, \qquad T = 5778\ \mathrm{K}\times M^{0.5}\qquad (\text{solar units}).
```

Only stars brighter than apparent magnitude 16.5 are kept. Three companion galaxies and 7,000 faint background galaxies complete that sky, which is stored as a 4096 × 2048 map.

### 10.5 Sampling and development

The camera renders 2160 × 2700 rays (2× supersampling) with a 66° vertical field of view. Strong lensing compresses the sky by different amounts in the radial and tangential directions, so each sky map is kept as an image pyramid and the level is chosen per pixel from the smaller of the two magnifications. Stars stay sharp in the stretched direction; the supersampling handles aliasing in the compressed one.

The linear image is developed the way an astrophotograph is. A sky pedestal of 24.6 mag/arcsec² is subtracted, then an asinh stretch maps 21.6 mag/arcsec² to the knee and 18.2 mag/arcsec² to white:

```math
y = \frac{\operatorname{asinh}(x/s_0)}{\operatorname{asinh}(x_w/s_0)}.
```

Light glare from bright sources is added at three scales, then a mild vignette, sRGB gamma, 2× downsampling to 1080 × 1350 and a small amount of sensor noise.

The circular star streaks around the throat are not motion blur. Near the throat the sky is magnified strongly in the tangential direction, so stars that lie almost directly behind the wormhole are drawn out into Einstein arcs.

---

## 11. What is real and what is assumed

Sections 1 to 7 use established physics, and every number in them was computed from those equations. What makes Universe-O impossible in our world is P1 to P5, most of all exotic matter (P2) and the bubble singularity (P3). Accept those five, and the nine steps of section 8 form a closed, self-consistent recipe.

Several results are order-of-magnitude scalings, not detailed models: the mass-luminosity relation, the stellar mass from $\alpha_G$, the bubble mass and the lifetimes are good to a factor of a few. The image uses real data for our side of the sky and a physical but invented model for the other side, because the other side does not exist.

---

## 12. Named results used

These are the standard results behind the equations above, listed by the names physicists use for them.

- Einstein–Hilbert action and field equations (Einstein 1915, Hilbert 1915)
- Friedmann–Lemaître–Robertson–Walker cosmology
- Slow-roll inflation and the inflationary power spectrum
- Sakharov conditions for baryogenesis (Sakharov 1967)
- Jeans instability (Jeans 1902)
- Salpeter initial mass function (Salpeter 1955)
- Kramers opacity law and the Eddington luminosity
- Chandrasekhar-type stellar mass scale from $\alpha_G$
- Morris–Thorne traversable wormhole (Morris and Thorne 1988)
- Ellis drainhole metric (Ellis 1973)
- Coleman–De Luccia vacuum decay (Coleman and De Luccia 1980)
- Child universes from false vacuum bubbles (Blau, Guendelman and Guth 1987; Farhi and Guth 1987)
- Landauer's principle (Landauer 1961)
- Margolus–Levitin theorem (Margolus and Levitin 1998)
- Bekenstein bound (Bekenstein 1981)
- Integrated Information Theory (Tononi 2004)
- Alcubierre warp metric (Alcubierre 1994)
- Casimir effect (Casimir 1948)
- Ford–Roman quantum inequalities (Ford and Roman 1995)
- Schwinger pair production (Schwinger 1951)
- Breit–Wheeler pair production (Breit and Wheeler 1934)
- Milky Way structure parameters (Bland-Hawthorn and Gerhard 2016)
- B−V to temperature (Ballesteros 2012)
- Analytic CIE colour matching functions (Wyman, Sloan and Shirley 2013)
- HYG star database v4.1: https://github.com/astronexus/HYG-Database
- Visualizing a wormhole by ray tracing (James, von Tunzelmann, Franklin and Thorne 2015)
