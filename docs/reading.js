window.reading = {};
(() => {
  const t=String.raw;
  Object.assign(window.reading,{
    C:[
      t`We impose this additional condition at the minima of $\langle\operatorname{tr}X^4\rangle$ at levels 11 and 13 in Figure 4, for the results of Appendix D and for the level 13 bounds on the adjoint gap in Figure 15.`,
      t`Let $\psi_\alpha$ be the sixteen real components of the fermion, normalized in the planar limit so that $\langle\operatorname{tr}\psi_\alpha\psi_\beta\rangle=\frac12\delta_{\alpha\beta}$. Each $\psi_\alpha$ is an $N\times N$ matrix of operators. We can think of $\sum_\alpha\psi_\alpha\psi_\alpha$ as an operator on $\mathbb C^N\otimes\mathcal H$, where $\mathcal H$ is the Hilbert space of the theory. We claim that this operator is bounded.`,
      'C.1',
      t`The normalized color trace in (C.2) gives $8(1-1/N^2)$ since the generators are traceless. Its planar limit is $8$, so (C.1) is a nontrivial statement about how far the fermion bilinear can fluctuate.`,
      [t`Deriving the bound from the $\mathrm{SU}(N)$ Casimirs`,
        t`Write $\psi_\alpha=\sum_A\psi_\alpha^A T^A$, where the traceless Hermitian generators obey $\operatorname{Tr}(T^AT^B)=\delta^{AB}$. The fermions satisfy $\{\psi_\alpha^A,\psi_\beta^B\}=\delta_{\alpha\beta}\delta^{AB}/N$. Splitting $\psi_\alpha^A\psi_\alpha^B$ into its symmetric and antisymmetric parts in $A,B$, we find`,
        'C.2',
        t`Here $C_F=(N^2-1)/N$ is the Casimir of the fundamental representation, and $S^A$ are the charges of the fermions. On an irreducible component $V_{\mu+w}\subset V_\mu\otimes\mathbb C^N$, the operator $S\cdot T$ equals $\tfrac12(c(\mu+w)-c(\mu)-C_F)$.`,
        t`By a theorem of Kostant[@Kostant1997], the Fock space of a single adjoint Majorana fermion is a direct sum of copies of $V_\rho$, where $\rho$ is the Weyl vector. In BFSS the highest weights therefore satisfy $\mu\leq16\rho$. The smallest eigenvalue of $S\cdot T$ occurs for $\mu=16\rho$ and $w$ the lowest weight of the fundamental. It equals $-9(N-1)$. Substitution gives (C.1).`
      ],
      t`Now consider the open-string operators of (2.58). Applying (C.1) to the vectors $\mathcal O_i^\dagger|\Omega\rangle$, we find that the following matrix is positive semidefinite.`,
      'C.3',
      t`Since $\kappa_N$ increases with $N$, we can use $\kappa=\kappa_\infty=17$ at any $N$. The ordering matters. There is no analogous bound with the bilinear acting on the other side of $\mathcal O_2\mathcal O_1^\dagger$.`,
      t`The insertion adds three to the level. At level $\ell$ we can impose (C.3) for operators of level at most $(\ell-3)/2$. At level 13 this adds 28 blocks with 769 rows in total. The largest has 77 rows.`
    ],
    D:[
      t`In the notation of the main text, $x_2=\langle\operatorname{tr}X^2\rangle$ and $x_4=\langle\operatorname{tr}X^4\rangle$. For the higher moments we need to specify the order of the matrices and how their indices are contracted. We use`,
      'D.1',
      t`Here $X^{\{IJ\}}$ and $X^{\{IJK\}}$ are the symmetric traceless products`,
      'D.2',
      t`The parentheses in $X^{(I}X^JX^{K)}$ denote the average over the six orderings of the three matrices.`,
      ['Comb channel conventions',
        t`In terms of the comb channel blocks of section 2, we have $x_{2k}=18^{-k}\langle\operatorname{tr}(X^{2k})^{[w_1,\ldots,w_{2k}]}\rangle$. The first two chains are $[1,\bar 1]$ and $[1,\bar 1,1,\bar 1]$.`,
        t`For $x_6$ we use $[1,1,\bar 1,\bar 1,1,\bar 1]$. The chains for $x_8$ and $x_{10}$ are $[1,1,\bar 1,\bar 1,1,1,\bar 1,\bar 1]$ and $[1,1,1,\bar 1,\bar 1,\bar 1,1,1,\bar 1,\bar 1]$, respectively.`
      ],
      t`For the four-fermion operators we use the normalized combinations`,
      'D.3',
      t`The color components of $\psi_\alpha$ obey the anticommutation relations of Appendix C, and the $\gamma^I$ are real symmetric gamma matrices. In terms of the two independent four-fermion expectation values of our semidefinite program,`,
      'D.4',
      t`The constant $128$ comes from $\langle\operatorname{tr}\psi_\alpha\psi_\beta\rangle=\tfrac12\delta_{\alpha\beta}$.`,
      '@minima'
    ]
  });
  Object.assign(window.why,{
    'D.1':['Which moments are being minimized?',t`For each choice of $x_4,x_6,x_8$ or $x_{10}$ we solve a separate optimization problem with the fermion bound (C.3). The other entries in the same row of Tables 10–13 are measured at that solution. They need not themselves be minima.`],
    'D.2':['Why does the rank-three trace carry a factor of 1/11?',t`Contract $I$ and $J$ with $\delta^{IJ}$. The first subtraction gives nine copies of the traced tensor, and each of the two remaining subtractions gives one more. Dividing by $9+1+1$ removes the trace. The rank-two case has a single subtraction and gives $1/9$.`],
    'C.3':['How does the operator bound become a matrix inequality?',t`Apply the positive operator $\kappa_N-\sum_\alpha\psi_\alpha\psi_\alpha$ to a general linear combination of the vectors $\mathcal O_i^\dagger|\Omega\rangle$. Expanding the quadratic form gives the matrix in (C.3).`]
  });
})();

(() => {
 const t=String.raw;
 Object.assign(window.reading,{
  'F.1':[
    t`The model is obtained by dimensional reduction of three-dimensional $\mathcal N=1$ super Yang–Mills theory. The two bosonic matrices combine into one complex matrix $Z$. Its conjugate momentum $P$ and a complex fermion $\psi$ are also in the adjoint representation. We write $\bar Z=Z^\dagger$, $\bar P=P^\dagger$ and $\bar\psi=\psi^\dagger$, with`,
    'F.1',
    t`All other commutators and anticommutators vanish. The supercharges are`,
    'F.2',
    t`On gauge-invariant states $Q^2=\bar Q^2=0$. The Hamiltonian is`,
    'F.3',
    t`We rescale $Z,P,\psi$ by $1/\sqrt N$ and write $\operatorname{tr}=\operatorname{Tr}/N$, so that expectation values of single traces are of order one at large $N$. We study the analogues of $\langle\operatorname{tr} X^2\rangle$ and $\langle K\rangle$,`,
    'F.4',
    t`In particular $y=N^{-1}\sum_{i,j}\|\bar P_{ji}|\Omega\rangle\|^2\geq0$.`,
    ['Symmetries and the numerical scan',
      t`Under the $U(1)$ symmetry, $Z$ and $P$ have charge one, $\psi$ has charge $1/2$, and the barred letters have opposite charges. A unitary symmetry $\mathcal C$ exchanges each letter with its barred partner. Together they generate $O(2)$. The matrices of norms split into blocks labeled by the charge $q$, and at $q=0$ further by the parity under $\mathcal C$.`,
      t`At levels 6, 7 and 9 it suffices to scan over $x$ and compute upper and lower bounds on $y$. At levels 11 and 13, multi-trace terms containing $\operatorname{tr}P\bar P$ appear. We fix both $x$ and $y$, substitute their values into every multi-trace term containing either trace, and apply relaxation to the remaining products. We locate each edge by bisecting in $y$.`
    ]
  ],
  'F.2':[
    t`At level 4, positivity gives $y\geq1/(4x)$, with no positive lower bound on $x$ and no upper bound on $y$. At level 5 the allowed region is $x\geq1/2$, $1/(4x)\leq y\leq\sqrt{x/2}$, with its tip at $(1/2,1/2)$.`,
    '@20',
    t`Each peninsula lies inside the one at the previous level. The tip moves steadily to larger $x$, reaching $x\simeq0.928$ at level 13. The upper edge grows with $x$, so the peninsulas remain open at large $x$, as for BFSS.`
  ],
  'F.3':[
    t`At fixed $y$, the variable $x$ appears polynomially in the semidefinite program. We replace its powers and products with other variables by independent variables, keeping a positive semidefinite Hankel matrix of moments. This relaxes the original problem at every value of $x$ simultaneously.`,
    t`At level 11, after facial reduction, $y$ appears only in the constant term, through a quadratic polynomial. A single certificate obtained at $y=0.104715$ excludes an entire interval. Thus level 11 implies`,
    'F.5',
    t`At level 13, three of the remaining variables still multiply $y$. Replacing each product by a new independent variable gives a further relaxation. A single certificate obtained at $y=0.1284$ then gives`,
    'F.6',
    t`Each bound was verified in exact rational arithmetic by two independent programs. A certificate at one value of $y$ does not by itself exclude smaller values. We check the resulting quadratic over the whole interval.`
  ],
  G:[
    t`Forward elimination, back substitution and the solves for additional primes can run on a GPU[@SparseRREF], with the matrix kept in GPU memory throughout. The additional solves reuse the pivots found for the first prime.`,
    t`We discard the residues for each prime as soon as the corresponding entries have been reconstructed. For the example above, memory usage fell from 23 GB to 4.3 GB. Every GPU code path computes exactly the same result as its CPU counterpart.`
  ],
  'H.1':[
    t`SDPB was originally designed for polynomial matrix programs[@Simmons-Duffin:2015qma,Landry:2019qug]. Encoding the general constraint (3.19) in the same way would require one linear equation for each independent matrix element. We treat the constraint directly in primal form.`,
    t`Write $X=F_0+\sum_i x_iF_i$ with $X\succeq0$ and let $Y\succeq0$ be the matrix of Lagrange multipliers. In an SDPA input file the constant matrix must be $-F_0$, while the matrices $F_i$ for $i\geq1$ keep their signs. The search direction obeys`,
    'H.1',
    t`Here $r_i$ is built from the current residuals and $S$ is the Schur complement matrix. Forming $S$ is the most expensive step. We compute Cholesky decompositions $X=L_XL_X^T$ and $Y=L_YL_Y^T$ block by block and form the matrices`,
    'H.2',
    t`It follows that $S_{ij}=\operatorname{Tr}(G_i^TG_j)$. Arranging the entries of each $G_i$ into a column vector and collecting these columns into a matrix $P$, we have simply $S=P^TP$.`
  ],
  'H.2':[
    t`For general semidefinite programs we store the constraint matrices on the GPU in sparse form[@SDPBgpusdpa]. Each positivity block contributes a Gram matrix built from its transformed constraint matrices. Blocks of similar size are grouped together so that we can compute their Cholesky decompositions and triangular inverses in batches.`,
    t`Our level 13 BFSS solves used one or two NVIDIA H200 GPUs each. The solves ran on the Symmetry cluster at the Perimeter Institute, except for one point in the adjoint gap scan at $x_2=0.45$, computed at Caltech.`
  ],
  '3.2':[
    ['Finding a recession direction',
      t`If a diagonal entry of a positive semidefinite matrix vanishes, the corresponding row and column vanish. Applying this observation repeatedly gives linear constraints on the possible directions. Let $d^a$ span the space of solutions and write $D^a=D(d^a)$. After removing their common kernel, we search for a positive semidefinite combination by solving a smaller problem,`,
      '3.22',
      t`If the optimum is positive, $d=\sum_a\alpha_a d^a$ is a recession direction. We round the coefficients to nearby rational numbers and verify positivity exactly. A failure of the numerical solver or of the rounding procedure never establishes the absence of recession directions.`
    ]
  ]
 });
})();

(() => {
 const t=String.raw;
 Object.assign(window.reading,{
  '4.1':[
    ['Counting the independent correlators',
      t`At fixed $N$ we can write out all operators in terms of components of $X,P,\psi$. For example,`,
      '4-d101',
      t`Both $X$ and $P$ have $9(N^2-1)$ components, and $\psi$ has $16(N^2-1)$. Exchanging two neighboring components only produces additional terms of lower level. We can therefore bring any product into a canonical order. Each bosonic component appears with a power between zero and $\ell$. A fermion component appears at most once, since its square is a number. The number of independent correlators up to level $\ell$ is at most`,
      '4-d102',
      t`This is a polynomial in $\ell$ at fixed $N$. At infinite $N$ there are no trace relations. Even the traces built only from $X$’s give at least $9^\ell/(2\ell)$ words up to cyclic rotations and reversal.`,
      t`To see the restriction imposed by supersymmetry, let $\partial_I$ remove one $X^I$ at a time by differentiating under $X^I\to X^I+x^I\mathbf1$. Suppose a combination of singlet traces $O$ is fixed by supersymmetry, $O=\sum_\alpha Q_\alpha O_\alpha$ up to lower levels. Then $Q_1\cdots Q_{16}O$ is a time derivative. Shifting $\psi\to\psi+\eta\mathbf1$ and keeping the coefficient of $\eta_1\cdots\eta_{16}$ gives, up to a sign,`,
      '4-d103',
      t`Shifting the momenta by multiples of the identity leaves the left-hand side unchanged and shifts the time derivative by $p\cdot\partial$. Matching powers of $p$ imposes a restriction on which singlet traces can be fixed in this way.`
    ]
  ]
 });
})();
