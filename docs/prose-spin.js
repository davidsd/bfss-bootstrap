(() => {
  const t = String.raw;
  Object.assign(window.reading, {
    '6': [
      ['Identifying the representation of a rotating string',
        t`To identify the irrep of a semiclassical solution, we consider the angular momentum tensor $\mathcal J=(J_{ij})$. An $\mathrm{SO}(9)$ rotation $R$ brings $\mathcal J$ to the form`,
        '6.2',
        t`In this coordinate system the row lengths are just components of the angular momentum, $\ell_1=J_{12}$, $\ell_2=J_{34}$, and so on. We begin with a folded string rotating in the $12$-plane. Transverse oscillations of this solution give the leading cost of adding shorter rows when $\ell_2+\ell_3+\ell_4\ll\ell_1$ and each occupied row is large enough to be treated classically.`
      ]
    ],
    'I.1': [
      t`We derive the expansion of the two-row energy (6.49) at infinite radial cutoff. The tip moves as we turn on the second spin. To keep it at the same coordinate throughout the expansion, let $r_{\min}$ be the turning radius of the two-row string and use`,
      'I.1',
      t`On either side of the fold, $z$ runs from $0$ at the turn to $1$ at infinity. We work on the side with positive transverse displacement. The two complex coordinates on the unit sphere are $(\cos\theta\,e^{i\omega_1 t},\sin\theta\,e^{i\omega_2t})$. As in the main text, $\varepsilon=\sin\theta(1)$ is the transverse amplitude at the UV endpoint.`,
      t`Write $\alpha=\omega_2/\omega_1$ and $\mu=\alpha^2-1$. Substitution in the Nambu–Goto action gives the stationary profile by extremizing`,
      'I.2',
      t`Choose a parameter $s$ along the string so that $(\mathrm dx/\mathrm ds)^2+x^2(\mathrm d\theta/\mathrm ds)^2=Q$ and write $K=A^5[(\mathrm dx/\mathrm ds)/z]^2$. With primes denoting $z$ derivatives, the radial and angular equations become`,
      'I.3',
      t`The angle is odd across the turn. At $z=1$ the Neumann condition is $\lim_{z\to1}(1-z^2)^{4/5}\sqrt K\,\theta'=0$. On the one-row background $K=1$, and the lowest odd mode has profile $z$ and frequency $\alpha_*=\sqrt{11}$.`,
      t`To find the first frequency shift, set`,
      'I.5',
      ['Solving for the first frequency shift',
        t`The radial equation gives $K=1+\varepsilon^2(5/2+15z^2/4)+O(\varepsilon^4)$. Since $\mathrm dx/\mathrm ds\to1$ at infinity, $K(1)=A^5$. Thus $A=1+5\varepsilon^2/4+O(\varepsilon^4)$, in agreement with the turning radius found in Section 6.5.`,
        t`At order $\varepsilon^3$ the angular equation gives`,
        'I.6',
        t`The operator $L$ is self-adjoint with weight $(1-z^2)^{-1/5}$ and $Lz=0$, so the source must be orthogonal to $z$ in this weight. Since $Lz^3=6z-46z^3/5$, the allowed source is proportional to $Lz^3$. Matching its two coefficients fixes $m=1050/23$. The remaining multiple of $z$ in $g$ is fixed by $\sin\theta(1)=\varepsilon$.`
      ],
      t`With the frequency chosen to give a regular odd solution and the amplitude fixed at the endpoint, we obtain`,
      'I.7',
      t`To express the frequency in terms of $j=\ell_2/\ell_1$, we take the ratio of the two angular momenta. The common normalization, including the factor of two from the fold, cancels in`,
      'I.8',
      t`At leading order this is $j=(5\sqrt{11}/13)\varepsilon^2+O(\varepsilon^4)$. Together with the frequency shift it gives $\alpha=\sqrt{11}+(1365/253)j+O(j^2)$.`,
      t`The first law $\mathrm d E=\omega_1\mathrm d\ell_1+\omega_2\mathrm d\ell_2$ now determines the energy. Taking the ratio of the two partial derivatives of (6.48) gives`,
      'I.9',
      t`In particular, $f''(0)/2=5\alpha(0)^2/9-\alpha'(0)/3=9820/2277$.`,
      ['The cubic and quartic terms in the binding energy',
        t`At each higher order we integrate the radial equation and solve the angular equation with the same operator $L$. The frequency correction is fixed by the existence of a regular odd solution. The charge integrals reduce to moments $\int_0^1\mathrm dz\,z^{2k}(1-z^2)^{-1/5}=B(k+1/2,4/5)/2$. Eliminating $\varepsilon^2$ in favor of $j$ through the next two orders gives`,
        'I.10',
        t`Integrating the first law yields the cubic and quartic terms in (6.49).`
      ]
    ],
    'I.2': [
      t`To give the angular momentum tensor two additional nonzero skew eigenvalues we need two distinct transverse modes. For a single mode all displacements lie in the span of its sine and cosine amplitudes. The angular momentum in the transverse directions is proportional to their antisymmetric product, which has rank at most two.`,
      t`Choose circular polarizations in the 34- and 56-planes,`,
      'I-d255',
      t`A mixed component such as $J_{35}$ contains the overlap of $F_m$ and $F_n$. For $m\ne n$ this vanishes by (6.36), whereas $J_{34}$ and $J_{56}$ contain the nonzero norms of the two profiles. The angular momentum tensor therefore has separate blocks in the two chosen planes.`,
      t`For $k$ macroscopic rows with $\sum_{i=2}^k\ell_i\ll\ell_1$, different assignments of distinct nonconstant modes give states of the same representation with different energies. To leading order we find`,
      'I.11',
      t`Since the frequencies in (6.34) increase with $m$, the least costly assignment pairs the longest lower row with the lowest nonconstant mode and proceeds in order. Thus $m_i=i-1$, and to first order in the row ratios the lower rows contribute`,
      'I-d257',
      t`Absent rows are set to zero. Restricting all transverse profiles to be odd would select $m=1,3,5$ and give the coefficients $\sqrt{11},\sqrt{137/2},\sqrt{176}$. The two assignments first differ for three rows.`,
      ['Charge conjugation of the two assignments',
        t`Each quantum of mode $m$ contributes a factor of $(-1)^{m+1}$ to $c$. Thus the assignment $m_i=i-1$ gives $c=(-1)^{\ell_1+\ell_3}$, while restricting to odd modes gives $c=(-1)^{\ell_1}$. In particular, for positive even $\ell_3$, the two assignments have the same charge conjugation quantum number but different energies.`
      ]
    ],
    'I.4': [
      t`Maldacena and Milekhin introduced[@Maldacena:2018vsr] the supersymmetric Hamiltonian`,
      'I.18',
      t`Here $G$ generates $\mathrm{SU}(N)$ color rotations. In the adjoint sector this corresponds to a Wilson line coupled to $A_t+X^1$, the Maldacena–Wilson line[@Maldacena:1998im]. It preserves eight supercharges and the $\mathrm{SO}(8)$ that rotates $X^2,\ldots,X^9$.`,
      t`The two UV ends of the string are pinned at opposite poles of the $S^8$, along $+X^1$ and $-X^1$. We subtract the energy of a static string with these boundary conditions, denote the energy above the minimum by $\Delta E$, and take $r_\infty$ to infinity.`,
      t`With this subtraction $\Delta E\geq0$. The static energy is the string tension times the Euclidean length of the curve in the coordinates $r\vec n$, where $\vec n\in S^8$. This length is at least the pole-to-pole diameter, and motion can only increase the energy.`,
      '@21',
      t`Does fixing the $\mathrm{SO}(8)$ irrep raise the threshold? The eight angular fluctuations of a straight radial string transform as a vector of $\mathrm{SO}(8)$. Figure 21 shows a fluctuation in the $X^2$ direction. For a mode $y(r)e^{-i\omega t}$ the quadratic string equation is`,
      'I.19',
      t`In the coordinate $\xi=2\sqrt{\lambda d_0}/(5r^{5/2})$ the deep throat extends to $\xi=\infty$. Writing $y=\xi^{-3/10}\chi$ gives $-\chi''-21\chi/(100\xi^2)=\omega^2\chi$, with derivatives taken in $\xi$. The potential tends to zero, so a transverse vector wave packet can have arbitrarily small positive energy.`,
      t`In the quadratic theory we can place one quantum in each of $k$ distinct soft radial modes and project their polarizations onto any irrep in the $k$-fold tensor product of the vector. Thus in the leading semiclassical approximation the adjoint spectrum has a continuum starting from zero in every tensor irrep of the preserved $\mathrm{SO}(8)$. This argument applies in the planar IIA regime, before the string enters the M-theory region.`
    ]
  });
  Object.assign(window.why, {
    '6.38': ['Why excite just one circular polarization?', t`At quadratic order the two circular polarizations of mode $m$ in the $34$-plane cost the same energy $\alpha_m\omega_1$ per quantum but carry $J_{34}=\pm1$. At fixed $J_{34}>0$ the energy is minimized by exciting only the positive polarization.`],
    'I.9': ['How does the first law fix the energy?', t`Differentiate the scaling form (6.48) once at fixed $\ell_1$ and once at fixed $\ell_2$. The ratio of the derivatives is $\omega_2/\omega_1=\alpha$. The two derivatives have the common factor $-e_1\lambda^{1/3}\ell_1^{-5/3}$, leaving $\alpha=f'/(-2f/3-jf')$. Solving for $f'/f$ gives (I.9).`],
    'I.11': ['Which modes minimize the energy?', t`Suppose two rows have lengths $a>b$ and the longer one carries the higher frequency $\omega>\omega'$. Swapping their modes lowers the energy by $(a-b)(\omega-\omega')$. The least costly assignment therefore gives the longest lower row the smallest available frequency.`]
  });
})();
