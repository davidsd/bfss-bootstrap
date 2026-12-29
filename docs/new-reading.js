(() => {
 const t=String.raw
 window.reading.E=[
   t`Far from the origin, the matrices are almost commuting. The collective coordinate of the two branes is slow, while the off-diagonal oscillators have a gap of order their separation[@Frohlich:1999zf,Lin:2014wka]. For a state with amplitude $\mathcal A$ and power $\nu$ in $d$ directions we obtain the integrated probability`,
   'E.1',
   t`If $\mathcal A$ vanishes, there is no second, more rapidly decaying power law. The argument starts with the norm $m_R$ on an annulus $|X|\sim R$. The annulus can be enlarged by a constant factor in each estimate.`,
   ['Bounding the growth of a polynomial',
     t`Write $B$ for the array of two-by-two minors of $X$ and $F$ for the fermion term, linear in $X$. In canonical units the Hamiltonian is`,
     'E.2',
     t`Let $W_m$ be any word of length $m$ in components of $P$ and $B$. Counting either as half a power of the radius amounts to the estimate`,
     'E.3',
     t`Take $w=W_m\Omega$ and localize to the shell with a smooth function $\zeta$ satisfying $|\nabla\zeta|\lesssim1/R$. Integration by parts gives`,
     'E.4',
     t`The commutator replaces a letter by $X$ times another letter or produces shorter words. If (E.3) holds for $m$ letters, the right-hand side is at most of order $R^{m+1}m_R^2$. Taking a square root proves the next step.`
   ],
   ['Separating the transverse oscillators',
     t`Let $s$ be the largest singular value of $X$, and $u,v$ its color and spatial unit vectors. The remaining matrix $Y$ describes deviations from rank one.`,
     'E.5',
     t`In these coordinates the measure close to rank one becomes`,
     'E.6',
     t`Away from the commuting matrices, $|B|$ is of order $R^2$ and (E.3) makes the contribution smaller than every power. Inside the tube, the transverse Hamiltonian is`,
     'E.7',
     t`The bosonic zero-point energy $(d-1)s$ cancels the fermionic ground energy. Exciting a transverse oscillator costs at least $s$. Let $e$ be the part of $t\Omega$ orthogonal to the fast ground states. Since $F(Y)$ is odd, its ground-to-ground matrix element vanishes, and localization gives`,
     'E.8',
     t`Absorb the term linear in $\|e\|_R$ into the left side. The resulting estimates control both the excited states and the action of a radial cutoff.`,
     'E.9'
   ],
   t`Set $y=\sqrt{s}\,Y$ and absorb the square root $w$ of the new Jacobian into the state. Expand in orthonormal fast ground states $\Phi_i$, leaving $e$ orthogonal to them.`,
   'E.10',
   t`The leading transverse supercharge kills each $\Phi_i$. The projection of the next term is`,
   'E.11',
   ['Which exponents do the symmetries allow?',
     t`For nine spatial matrices the unique invariant profile has $\nu=9$. For five matrices the only decaying candidate has $\nu=4$ but changes sign when the branes are exchanged. In three dimensions only constant solutions remain.`,
     t`With two matrices the diagonal fermions carry spin $m=\pm1/4$. Exchange symmetry requires $j-3m$ to be an even integer. The exponent is`,
     'E.12',
     t`For $|j|=5/4,13/4,\ldots$ one obtains $\nu=|j|+1/4$. Only the first two of these sectors lie within the angular momentum bound in section 4.4.`
   ],
   t`Test the exact supercharge equation against a smooth radial test function times $T^\alpha\Phi_i$. Integrating by parts moves derivatives onto the known profile. The gap estimate (E.9) then gives, for a single channel,`,
   'E.13',
   t`Cauchy–Schwarz bounds the variation of $s^ka(s)$ on a dyadic shell by a constant times $R^{k-2}m_R$. For BFSS, $k=5$. Starting from bounded norm, summing outward improves the decay of $m_R$ successively to $R^{-3/2}$, $R^{-3}$, then $R^{-9/2}\log R$. Now the variations are summable and we can define`,
   'E.14',
   t`If $\mathcal A=0$, sum back from infinity. Given $m_R=O(R^{-b})$ with $b>k-2$, this gives $s^ka(s)=O(s^{k-2-b})$. The shell norm improves to $O(R^{-b-3/2})$ and we can repeat indefinitely. Every fixed polynomial moment converges by (E.3). If $\mathcal A\ne0$, the leading term $a(s)\sim\mathcal A s^{-k}$ gives (E.1).`,
   '@tailLink'
 ]
 window.reading['I.3']=[
   t`How much energy does it cost to excite the one-row string? At large $\ell_1=J_{12}$ the quadratic Green–Schwarz action gives eight physical bosonic and eight physical fermionic modes. We keep the ultraviolet ends in the same state and consider normalizable bulk fluctuations.`,
   '@modes',
   t`A transverse mode with $m=0$ tilts the rotation plane. It generates descendants in the same multiplet, so we leave it unoccupied in a highest-weight state. For fixed occupation numbers and large $\ell_1$, the energy above the unexcited string is`,
   'I.12',
   t`The bosonic occupations are nonnegative integers. Each fermionic oscillator has occupation zero or one. The frequencies determine excitation energies without requiring a choice of zero-point energy. Additional states localized at the ultraviolet ends are outside this calculation.`,
   ['From oscillators to representations',
     t`At a given mode number, $n$ transverse bosons transform in $\mathrm{Sym}^n\mathbf7$ of $\mathrm{Spin}(7)$ and $p$ fermions in $\wedge^p\mathbf8$. Take the tensor product over modes. The three components of each highest weight give the last three rows of the $\mathrm{Spin}(9)$ representation.`,
     t`A $2\pi$ rotation changes the sign of every spinor in the rotating frame. Single-valuedness requires $e^{2\pi iJ_{12}}=(-1)^F$. All four spins are integers for even fermion number and half-integers for odd fermion number.`,
     t`One $m=1$ transverse boson gives $(\ell_1,1,0,0)$ at cost $\sqrt{11}\,\omega_1$. One $m=0$ fermion gives $(\ell_1,\tfrac12,\tfrac12,\tfrac12)$ at cost $3\omega_1$. Two fermions in the $\mathbf{21}$ at $m=0$ give $(\ell_1,1,1,0)$ at cost $6\omega_1$. For the $\mathbf{35}$ use distinct modes $m=0,1$ to get $(\ell_1,1,1,1)$ at cost $17\omega_1/2$.`
   ],
   ['Radial fluctuations of the tip',
     t`Use $\tau=\omega_1t$ and a spatial coordinate with constant angular momentum density $\Pi_\phi$. Set $h=\log(r/r_1)$ and $p=\Pi_h/\Pi_\phi$. The Virasoro constraint gives`,
     'I.13',
     t`Expand at fixed first spin about $p=0$ and $\partial_s h=x^4z$. Integrating the mixed term by parts gives the action for $\eta=\delta h$,`,
     'I.14',
     t`The regular solutions are Gegenbauer polynomials $C_m^{(13/10)}(z)$. The ground radial mode moves the tip at frequency $\sqrt{15/2}\,\omega_1$. The first odd mode has frequency $\sqrt{30}\,\omega_1$ and reverses charge conjugation.`
   ],
   ['Fermions and the normalizability condition',
     t`Write $w=x^{-5/2}=\cos(5\sigma/2)$ and $f=\sqrt{C_1}\,x^{7/4}$. With $\rho_i$ the pulled-back gamma matrices[@Itzhaki:1998dd,Wulff:2013kga], the fermion operator, spin connection and flux terms are`,
     'I.15',
     t`Fixing kappa symmetry simplifies the flux term through the identity`,
     'I-d262',
     t`After a field rescaling, the sixteen real components form eight two-component Majorana fermions. Their equation is`,
     'I.16',
     t`Set $v=\pi/4+5\sigma/4$ and $b=7/10$. Eliminating one component gives`,
     'I.17',
     t`At zero frequency each solution fails to be normalizable at one end. For positive frequency both components must be normalizable. Factoring out $(\sin v)^{b+1}(\cos v)^b$ leaves a Jacobi polynomial of degree $m$, giving`,
     'I-d265'
   ],
   ['Why is there no degenerate superpartner?',
     t`The supercharges carry $J_{12}=\pm1/2$. A degenerate partner would have frequency $\omega_1/2$ in the rotating frame. The D0 Killing spinor gives a solution at this frequency, but its norm diverges at the ultraviolet ends. The two arms approach the same boundary point with opposite orientations and impose opposite supersymmetry projections. For the Maldacena–Wilson line the endpoints are antipodal.`
   ]
 ]
})()
