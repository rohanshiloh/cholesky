/ ch.q - the Cholesky factor, for the MCMC chapters. Pure q, no libraries.
/ L is lower triangular throughout, a list of rows, with L mmu flip L equal to the matrix it came from.
/ Load: q ch.q        Labs: \l labs.q        Tests: q dump.q

/ ======================= the factor =======================
.ch.eye:{[n] "f"$(til n)=/:til n}
.ch.dg:{[A] A@'til count A}
/ peel (done;rest): take one column off the matrix. A pivot that is not positive is an error, not a null.
.ch.peel:{[s] A:s 1; p:A[0;0]; if[not p>0f;'"not positive definite"];
  c:A[0]%sqrt p; (s[0],enlist c;1_'1_A-c*/:c)}
/ chol A: peel n times, then pad each column with the zeros above it
.ch.chol:{[A] n:count A; c:first n .ch.peel/(();A); flip((til n)#\:0f),'c}

/ ======================= two solves =======================
/ fwd[L;b]: x with L x = b, top down.   bwd[L;b]: x with L' x = b, the same solve read backwards
.ch.fwd:{[L;b] {[L;b;x;i] x,(b[i]-(i#L i)wsum x)%L[i;i]}[L;b]/[0#0f;til count b]}
.ch.bwd:{[L;b] reverse .ch.fwd[reverse reverse each flip L;reverse b]}
.ch.solve:{[L;b] .ch.bwd[L;.ch.fwd[L;b]]}
/ logdet L: log det of the matrix L came from.   lpn[m;L;x]: the log density of N(m, L L') at x
.ch.logdet:{[L] 2*sum log .ch.dg L}
.ch.lpn:{[m;L;x] y:.ch.fwd[L;x-m]; neg .5*(y wsum y)+.ch.logdet[L]+count[x]*log 2*acos -1}

/ ======================= one draw =======================
/ draw[P;r;z]: one draw from N(inv[P] mmu r, inv P), with no inverse. z is a vector of standard normals
.ch.draw:{[P;r;z] L:.ch.chol P; .ch.bwd[L;z+.ch.fwd[L;r]]}

/ ======================= a factor that moves =======================
/ rot: one rotation, clearing entry k of v against column k of L (a row of C, which is flip L)
.ch.rot:{[sg;s;k] C:s 0; v:s 1; a:C[k;k]; r2:(a*a)+sg*v[k]*v k;
  if[not r2>0f;'"not positive definite"];
  c:(sqrt r2)%a; t:v[k]%a; w:(C[k]+sg*t*v)%c; (@[C;k;:;w];@[(c*v)-t*w;k;:;0f])}
/ up[1;L;v]: the factor of A + v v'.   up[-1;L;v]: of A - v v', or an error if that is not positive definite
.ch.up:{[sg;L;v] flip first .ch.rot[sg]/[(flip L;v);til count v]}
/ ewma[lam;L;x]: the factor of lam*A + (1-lam)*x x'
.ch.ewma:{[lam;L;x] .ch.up[1;L*sqrt lam;x*sqrt 1-lam]}

/ ======================= a step that learns its shape =======================
/ Robust adaptive Metropolis (Vihola, 2012): after every step, stretch or shrink L along the direction just tried,
/ until the acceptance rate is ast. Steps are damped by i^-gam. Z: rows of normals, U: uniforms in (0,1].
.ch.ram1:{[lp;ast;gam;s;i;z;u] w:s[`L]mmu z; p:s[`th]+w; l:lp p; a:1f&exp l-s`lp;
  d:(a-ast)*1f&count[z]*(i+1)xexp neg gam;
  L:.ch.up[signum d;s`L;w*sqrt(abs d)%z wsum z];
  $[u<a;`th`lp`L`a!(p;l;L;a);`th`lp`L`a!(s`th;s`lp;L;a)]}
.ch.ram:{[lp;th;L;ast;gam;Z;U] .ch.ram1[lp;ast;gam]\[`th`lp`L`a!(th;lp th;L;0f);til count U;Z;U]}
/ rwm[lp;th;L;Z;U]: the plain random walk with L held fixed
.ch.rwm1:{[lp;L;s;z;u] p:s[`th]+L mmu z; l:lp p; $[u<exp l-s`lp;`th`lp`acc!(p;l;1+s`acc);s]}
.ch.rwm:{[lp;th;L;Z;U] .ch.rwm1[lp;L]\[`th`lp`acc!(th;lp th;0);Z;U]}

/ ======================= a whole path at once =======================
/ band[d;e]: the factor of a tridiagonal matrix, diagonal d and off-diagonal e: (its diagonal; the entries below it)
.ch.band:{[d;e] s:{[x;d;e] m:e%x 0; (sqrt d-m*m;m)}\[(sqrt d 0;0f);1_d;e]; flip enlist[(sqrt d 0;0f)],s}
/ path[d;e;r;z]: draw, for a tridiagonal precision. Three scans, so the cost is linear in the length
.ch.path:{[d;e;r;z] f:.ch.band[d;e]; D:f 0; M:f 1; g:{[y;b;m;d] (b-m*y)%d};
  y:z+g\[0f;r;M;D]; reverse g\[0f;reverse y;reverse(1_M),0f;reverse D]}
/ ar: the precision and r for a path h ~ AR(1) about mu, seen as o = h + N(0,R)
.ch.ar:{[mu;phi;s2;o;R] n:count o; i:0,n-1;
  d:(1%R)+@[n#1f+phi*phi;i;:;1f]%s2;
  r:(o%R)+mu*@[n#(1-phi)*1-phi;i;:;1-phi]%s2;
  `d`e`r!(d;(n-1)#neg phi%s2;r)}

/ ======================= when the matrix is not one =======================
.ch.pd:{[A] @[{.ch.chol x;1b};A;{0b}]}
/ shr C: the least weight w on the identity that makes (1-w)*C + w*I factor. 40 halvings
.ch.shr:{[C] I:.ch.eye count C;
  last 40{[C;I;b] m:avg b; $[.ch.pd((1-m)*C)+m*I;(b 0;m);(m;b 1)]}[C;I]/0 1f}
/ jit[A;k]: factor A with k of its own diagonal added, so the nudge has A's units
.ch.jit:{[A;k] .ch.chol A+(k*.ch.dg A)*.ch.eye count A}

/ ======================= the nearest matrix that is one =======================
/ eig A: Jacobi's method, as in the Givens paper: (values; vectors), the vectors as rows, largest value first
.ch.jrot:{[A;i;j;c;s] @[A;i,j;:;((c*A i)+s*A j;(c*A j)-s*A i)]}
.ch.jstep:{[S;p] A:S 0; i:p 0; j:p 1; if[0f=A[i;j];:S];
  tau:(A[j;j]-A[i;i])%2*A[i;j]; t:$[tau<0;-1f;1f]%abs[tau]+sqrt 1+tau*tau;
  c:1%sqrt 1+t*t; G:.ch.jrot[;i;j;c;neg t*c]; (G flip G A;G S 1)}
.ch.eig:{[A] n:count A; P:raze{[n;j] j,/:(j+1)_til n}[n]each til n-1; tol:1e-15*sqrt sum raze A*A;
  off:{sqrt sum raze{x*x}x*not .ch.eye count x};
  S:{[P;S] (.ch.jstep/[2#S;P]),1+S 2}[P]/[{[off;tol;S] (30>S 2)&tol<off S 0}[off;tol];(A;.ch.eye n;0)];
  d:.ch.dg S 0; o:idesc d; (d o;S[1]o)}
/ clip[R;d]: the nearest matrix to R whose eigenvalues are all at least d
.ch.clip:{[R;d] e:.ch.eig R; flip[e 1]mmu(d|e 0)*e 1}
/ one trip: to the valid side and back to the pinned entries. s is (Y; what the last clip added; the gap; trips so far)
.ch.trip:{[C;M;d;s] R:s[0]-s 1; X:.ch.clip[R;d]; Y:(C*M)+X*not M;
  (Y;X-R;max raze raze abs(Y-X;Y-s 0);1+s 3)}
/ nearest[C;M;d]: the closest correlation matrix to C with eigenvalues of at least d, leaving alone the entries where M is 1b.
/ The diagonal is always pinned; M is 0b to pin nothing else. trips[C;M;d] is the same with the whole state
.ch.trips:{[C;M;d] C:"f"$C; if[any null raze C;'"null in the matrix"];
  .ch.trip[C;M|(til n)=/:til n:count C;d]/[{(2000>x 3)&1e-10<x 2};(C;0*C;0w;0)]}
.ch.nearest:{[C;M;d] s:.ch.trips[C;M;d]; if[1e-10<s 2;'"no valid matrix keeps those entries"]; s 0}
.ch.dist:{[A;B] sqrt sum raze d*d:A-B}
