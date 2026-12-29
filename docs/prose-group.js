(() => {
  const t=String.raw;
  Object.assign(window.reading,{
    'A':[
      t`Let $(E_{i,j})_{ab}=\delta_{ia}\delta_{jb}-\delta_{ja}\delta_{ib}$ be elementary skew-symmetric matrices. We choose our basis of Cartan generators of $B_n$ to be $H=(iE_{1,2},iE_{3,4},\dots,iE_{2n-1,2n})$. A weight vector $w$ with weight $\lambda=(\lambda_1,\dots,\lambda_n)$ is a simultaneous eigenvector of these generators.`,
      'A.1',
      t`For a tensor representation $V_\lambda$, the components of the highest weight $\lambda$ give the lengths of the rows of the Young diagram. For example, the vector has highest weight $(1,0,\dots,0)$ and a rank-two antisymmetric tensor has highest weight $(1,1,0,\dots,0)$. The highest weight of the spinor representation is $(\tfrac12,\dots,\tfrac12)$.`
    ],
    'A.1':[
      t`In each two-plane we take the two complex linear combinations of the real basis vectors that diagonalize the rotation. We denote the remaining real basis vector by $e_0$. Our basis of weight vectors is`,
      'A.2',
      t`The only nonzero component of the weight of $v_i$ or $v_{\bar\imath}$ is the $i$th component. The vector $v_0$ is fixed by all the rotations.`,
      'A.3',
      t`The conjugation map takes $\overline{v_i}=v_{\bar\imath}$ and $\overline{v_0}=v_0$.`
    ],
    'A.2':[
      t`Let $S_d=2^{\lfloor d/2\rfloor}$ denote the dimension of the spinor representation, $I_n$ the $n\times n$ identity matrix and $\sigma^1,\sigma^2,\sigma^3$ the Pauli matrices. We define the $d$-dimensional $\Gamma$ matrices recursively.`,
      'A.4',
      t`As usual, the spinor representation maps $iE_{ab}$ to $\tfrac{i}{4}[\Gamma_a,\Gamma_b]$. With these conventions the Cartan generators are diagonal, so each basis vector $s_i$ is a weight vector.`,
      ['The sixteen spinor weights in nine dimensions',
        t`For $n=4$ each of the four components can take the values $\pm\tfrac12$. The order matters when we specify a comb channel block by the labels of its weight vectors. In the basis defined by (A.4) we find`,
        'A.5']
    ],
    'B.1':[
      t`Let $W,V$ be finite-dimensional representations whose weight spaces are one-dimensional, as is the case for the vector and spinor representations of $B_n$. Fix a weight $\nu$ of $W\otimes V$ and let $t_a=w_a\otimes v_a$ be a basis of $(W\otimes V)[\nu]$.`,
      t`For generic $\lambda$, any intertwiner $\Phi:M_\lambda\to M_{\lambda-\nu}\otimes W\otimes V$ is determined by its expectation value $u=\langle\Phi\rangle$. We can un-fuse it into a sum of compositions of intertwiners for $W$ and $V$.`,
      'B.1',
      t`The $a$th term in this sum factors through the intermediate Verma module $M_{\kappa_a}$, where`,
      'B.2',
      t`Now suppose that $\lambda_0$ and $\mu_0=\lambda_0-\nu$ are dominant integral weights, and that we are given an intertwiner between finite-dimensional representations.`,
      'B.3',
      t`What happens if we simply set $\lambda=\lambda_0$ in (B.1)? The intermediate weight $\kappa_a$ may fail to be dominant. Even if it is dominant, the two required intertwiners might not exist. Finally, the coefficients $c_a(\lambda)$ may have poles at $\lambda_0$.`,
      t`We call $a$ admissible if $\kappa_a$ is dominant and there exist nonzero maps $V_{\lambda_0}\to V_{\kappa_a}\otimes V$ and $V_{\kappa_a}\to V_{\mu_0}\otimes W$ commuting with the group action. For such an index let $[w_a,v_a]$ denote their composition with the normalization below. The correct prescription is to restrict the sum to admissible indices.`,
      'B.4',
      t`In fact, for every dominant $\kappa_a$, the coefficient $c_a(\lambda)$ is regular at $\lambda_0$. If $\kappa_a$ is dominant but $a$ is inadmissible, $c_a(\lambda_0)=0$. For a non-dominant $\kappa_a$ the coefficient may have a pole or it may be finite and nonzero. In either case we must discard it.`
    ],
    'B.2':[
      t`Let $U$ be a finite-dimensional representation. As in (2.16), we define $\langle\Phi\rangle$ to be the coefficient of the highest weight vector $x_{\mu_0}$ in $\Phi(x_{\lambda_0})$. An intertwiner between finite-dimensional representations is still determined by this coefficient.`,
      ['Why the expectation value determines the map',
        t`The vector $z=\Phi(x_{\lambda_0})$ is a highest weight vector in $V_{\mu_0}\otimes U$. Expand $z=\sum_i y_i\otimes u_i$, where the $u_i$ are linearly independent and the $y_i$ are weight vectors. Consider the terms for which the weight of $y_i$ is maximal.`,
        t`The condition $(e_\alpha\otimes1+1\otimes e_\alpha)z=0$ implies $e_\alpha y_i=0$ for these terms for all positive roots $\alpha$. Thus $y_i$ is proportional to $x_{\mu_0}$. If $\langle\Phi\rangle$ vanishes, $z$ vanishes. This proves injectivity. In general the map $\Phi\mapsto\langle\Phi\rangle$ need not be surjective.`],
      t`In particular, if the weight spaces of $U$ are one-dimensional, the space of intertwiners $V_{\lambda_0}\to V_{\mu_0}\otimes U$ is at most one-dimensional. When it is nonzero there is a unique intertwiner with prescribed expectation value $w\in U[\lambda_0-\mu_0]$.`,
      'B.5',
      t`For an admissible index $a$, we compose two such intertwiners.`,
      'B.6',
      t`Decomposing $V_{\mu_0}\otimes W$ into irreducible representations shows that these compositions form a basis. We denote the corresponding expectation values by`,
      'B.7',
      t`Write $b\succ a$ if $\mathrm{wt}(v_b)-\mathrm{wt}(v_a)$ is a nonzero sum of positive roots. Then $j_a=t_a+\sum_{b\succ a}(\cdots)t_b$. Indeed, every descendant of $x_{\kappa_a}$ in the first step has to be accompanied by a raising of the weight in $V$.`,
      t`We also need the Casimir equation. Write $c(\lambda)=\lambda\cdot(\lambda+2\rho)$ and $\mathcal X=\sum_{\alpha>0}e_{-\alpha}\otimes e_\alpha$. Define the following operator on $W\otimes V$.`,
      'B.8',
      t`Insert the Casimir between the two intertwiners in (B.6). Acting on $V_{\kappa_a}$ it gives $c(\kappa_a)$. Moving it to the left as in the derivation of the ABRR equation gives $\widehat{\mathrm{Cas}}(\lambda_0)j_a$. Thus`,
      'B.9'
    ],
    'B.3':[
      t`Let $\ell_a(\lambda)$ denote the $a$th row of $J_{WV}(\lambda)^{-1}$. By unitriangularity, $\ell_a(\lambda)(t_b)$ can be nonzero only if $b\preceq a$, and $\ell_a(\lambda)(t_a)=1$. The remaining components are determined by the recursion for the inverse fusion operator.`,
      'B.10',
      t`Since $\mathcal X$ is strictly triangular, the right hand side involves only components with $b\prec b'\preceq a$. The only denominators that appear are $c(\kappa_b)-c(\kappa_a)$ with $b\prec a$. In this case $\kappa_b=\kappa_a+\eta$ where $\eta$ is a nonzero sum of positive roots.`,
      'B.11',
      t`Consequently if $\kappa_a$ is dominant at $\lambda_0$, the entire row is regular there. By continuity it is a left eigenvector of $\widehat{\mathrm{Cas}}(\lambda_0)$ with eigenvalue $c(\kappa_a)$.`,
      t`Now expand $\Phi$ in the basis (B.6), with coefficients $\gamma_b$. Taking expectation values gives $u=\sum_{b\ \text{admissible}}\gamma_b j_b$. Applying the row $\ell_a(\lambda_0)$ gives`,
      'B.12',
      t`We claim that $\ell_a(\lambda_0)(j_b)=\delta_{ab}$. For $b=a$, the row and the column overlap only at $t_a$, where both coefficients are one. For $b\ne a$ the only possible overlap is for $b\prec a$. Acting with $\widehat{\mathrm{Cas}}(\lambda_0)$ to the left and to the right, we find`,
      'B.13',
      t`For $b\prec a$ the eigenvalues are distinct by (B.11). Thus $c_a(\lambda_0)=\gamma_a$ if $a$ is admissible, and $c_a(\lambda_0)=0$ if $\kappa_a$ is dominant but $a$ is inadmissible. This proves (B.4).`
    ],
    'B.4':[
      t`In applications, we act on the external legs of a comb channel block. To compute the expectation value of the resulting map we need the $j_a$ themselves. For $W,V$ vector or spinor representations of $B_n$ and $a$ admissible, the $a$th column of $J_{WV}(\lambda)$ is regular at $\lambda_0$ and gives exactly`,
      'B.14',
      ['Why the denominators in the column are nonzero',
        t`The column recursion involves $b\succ a$. Set $\beta=\mathrm{wt}(v_a)$ and $\beta'=\mathrm{wt}(v_b)=\beta+\eta$, where $\eta$ is a nonzero sum of positive roots. The Casimir difference is now`,
        'B.15',
        t`This quantity can vanish for general representations. For a spinor $\beta$ and $\beta'$ have equal squared length. Since the components of $\lambda_0+\rho$ are positive and strictly decreasing and the partial sums of $\eta$ are nonnegative, $(\lambda_0+\rho)\cdot\eta>0$.`,
        t`For a vector, write $K=\kappa_a+\rho$ and let $\epsilon_i$ be the weight of $v_i$. The four possibilities for $\eta$ are $\epsilon_i-\epsilon_j$ with $i<j$, $\epsilon_i+\epsilon_j$ with $i\ne j$, $2\epsilon_i$ and $\epsilon_i$. The differences are respectively $-2(K_i-K_j-1)$, $-2(K_i+K_j-1)$, $-4(K_i-1)$ and $-(2K_i-1)$.`,
        t`The second never vanishes. A zero in the first or third case violates dominance of $\lambda_0=\kappa_a+\beta$. In the fourth case a zero requires $i=n$ and $(\kappa_a)_n=0$. Either $\beta=-\epsilon_n$ and $\lambda_0$ fails to be dominant, or $\beta=0$ and the zero-weight step is inadmissible.`],
      t`The column and $j_a$ are now eigenvectors with the same eigenvalue and the same leading term $t_a$. Since the recursion uniquely determines all higher terms, the two vectors agree.`,
      t`For example, to swap indices, take $\Phi=(1\otimes P)[w,v]$. Its expectation value is $PJ_{WV}(\lambda_0)(w\otimes v)$. Un-fusing with $J_{VW}^{-1}$ gives the exchange operator of (2.46) with only the admissible terms retained.`
    ],
    'B.5':[
      t`To illustrate why inadmissible terms must be discarded, consider the simplest case $B_1=\mathrm{SO}(3)$, with $W=V=\Box$ the vector representation. The zero-weight space has basis`,
      'B.16',
      t`The intermediate weights are $\lambda+1,\lambda,\lambda-1$. In this basis $\mathcal X t_1=t_2$, $\mathcal X t_2=t_3$ and $\mathcal X t_3=0$. Solving the ABRR equation gives`,
      'B.17',
      t`Let us set $\lambda_0=\mu_0=0$. The only admissible index is $a=1$, corresponding to the path $\{0,1,0\}$. The first column of the fusion matrix is regular at zero and gives the invariant tensor in $\Box\otimes\Box$.`,
      'B.18',
      t`The index $a=2$ has intermediate weight zero, but the trivial representation does not appear in $V_0\otimes\Box$. The index $a=3$ has a non-dominant intermediate weight $-1$. Now un-fuse the invariant tensor itself. For generic $\lambda$ we find`,
      'B.19',
      t`At $\lambda=0$ the first two coefficients are $1$ and $0$, as expected. The third coefficient is $-1$. Keeping it would incorrectly introduce the chain $[\bar1,1]$.`,
      ['How the two inadmissible terms cancel',
        t`For generic $\lambda$ the second and third terms are individually nonzero. In the limit $\lambda\to0$ the pole in the second column of the fusion matrix causes their expectation values to cancel.`,
        'B.20']
    ],
  });
  Object.assign(window.why,{
    'B.11':['Where is dominance used?',t`The weight $\kappa_a+\rho$ lies strictly inside the dominant Weyl chamber, so its inner product with every positive root is positive. This remains true for any nonzero sum $\eta$ of positive roots. Thus each denominator in the inverse fusion recursion is nonzero.`],
    'B.19':['Why discard a finite coefficient?',t`The third coefficient tends to $-1$, but its intermediate weight tends to $-1$ as well. There is no corresponding finite-dimensional representation. The cancellation in (B.20) explains why the two inadmissible terms drop out together.`],
    '2.60':['Why reverse both the word and the chain?',t`Taking the adjoint reverses the product of the letters. The weight vectors attached to those letters follow them in the reversed order, and complex conjugation reverses each weight. Concatenating with the second chain then gives a path ending at zero.`]
  });
})();
