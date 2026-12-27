/ labs.q - data for the labs. Every random number comes from one fixed generator, so q and mirror.py draw the same ones.
if[not `ch in key `;system"l ch.q"];
/ u[s;n]: n uniforms from a Lehmer generator; the seed s is first spread out, because small seeds start small.
/ z[s;n]: n standard normals from it, by Box-Muller
.lab.u:{[s;n] (1_n{(16807*x)mod 2147483647}\(1000003*s)mod 2147483647)%2147483647}
.lab.z:{[s;n] m:ceiling n%2; x:.lab.u[s;2*m]; r:sqrt -2*log m#x; t:2*acos[-1]*m _x; n#(r*cos t),r*sin t}
.lab.Z:{[s;n;k] (n;k)#.lab.z[s;n*k]}

/ Chapter Three's five factors: their correlations, and daily volatilities in %
.lab.C:(1 .3 .2 .1 .3;.3 1 .4 -.2 .1;.2 .4 1 -.3 -.1;.1 -.2 -.3 1 .2;.3 .1 -.1 .2 1)
.lab.sd:1 .5 .5 .6 .4
.lab.S:.lab.C*.lab.sd*/:.lab.sd
/ three correlations, each measured on its own days
.lab.bad:(1 .9 .9;.9 1 .5;.9 .5 1)
/ the VaR paper's five factors, eq fx ir cs vo: 500 days of correlation, to two decimals. stress: eq against cs and vo, typed in as -.95
.lab.five:(1 .28 .31 -.58 -.59;.28 1 .21 -.25 -.3;.31 .21 1 -.33 -.35;-.58 -.25 -.33 1 .49;-.59 -.3 -.35 .49 1)
.lab.typed:(00011b;00000b;00000b;10000b;10000b)
.lab.stress:(.lab.five*not .lab.typed)-0.95*.lab.typed
/ a book long equity, and long spreads and volatility against it: its variance under a matrix
.lab.book:100 0 0 60 60f
.lab.bvar:{[C] .lab.book mmu C mmu .lab.book}

/ the chapters' .mc.chol, unchanged
.lab.mcchol:{[A] n:count A; L:(n;n)#0f; j:0;
  while[j<n; i:j;
    while[i<n; v:A[i;j]-L[i;til j] wsum L[j;til j];
      L[i;j]:$[i=j;sqrt v;v%L[j;j]]; i+:1];
    j+:1];
  L}

/ two regressors a fraction g apart, and the precision of their coefficients
.lab.near:{[g] a:.lab.z[11;500]; X:flip(500#1f;a;a+g*.lab.z[12;500]); flip[X]mmu X}
/ how far a factor of the covariance is from whitening P: max |K' P K - I|
.lab.white:{[P;K] max max abs .ch.eye[count P]-flip[K]mmu P mmu K}
.lab.viainv:{[P] .lab.white[P;.ch.chol inv P]}
.lab.direct:{[P] L:.ch.chol P; .lab.white[P;flip .ch.bwd[L]each .ch.eye count P]}

/ GARCH(1,1) on % returns, as in Chapter One: th is omega, a, b
.lab.gsim:{[w;a;b;z] last each{[w;a;b;s;z] h:w+(a*s[1]*s 1)+b*s 0; (h;z*sqrt h)}[w;a;b]\[(w%1-a+b;0f);z]}
.lab.garch:{[r;th] w:th 0; a:th 1; b:th 2; if[(w<=0)|(a<0)|(b<0)|1<=a+b;:-0w];
  h:(var r),{[w;a;b;hp;rp] w+(a*rp*rp)+b*hp}[w;a;b]\[var r;-1_r]; neg .5*sum(log h)+(r*r)%h}
/ effective sample size, as in Chapter Two: autocorrelations summed to the first that is not positive
.lab.ess:{n:count x; x:x-avg x; v:x wsum x; r:({[x;k](k _ x)wsum neg[k]_x}[x]each 1+til 2000&n-1)%v; n%1+2*sum((r<=0)?1b)#r}

/ a log-volatility path, seen through noise
.lab.sv:{[n;mu;phi;s2;z;e] h:mu+{[phi;s;x;z] (phi*x)+s*z}[phi;sqrt s2]\[0f;z]; `h`o!(h;h+e)}
/ Chapter Two's route to the same path's mean: the Kalman filter forward, then the smoother back
.lab.kal:{[mu;phi;s2;o;R]
  F:{[mu;phi;s2;x;o;R] a:mu+phi*x[0]-mu; P:(phi*phi*x 1)+s2; K:P%P+R; (a+K*o-a;P*1-K)}[mu;phi;s2]\[(mu;s2%1-phi*phi);o;R];
  m:F[;0]; C:F[;1];
  reverse last[m],{[mu;phi;s2;hn;m;C] J:phi*C%(phi*phi*C)+s2; m+J*hn-mu+phi*m-mu}[mu;phi;s2]\[last m;reverse -1_m;reverse -1_C]}

/ a rolling window of 250 rows kept as a factor: one update in, one downdate out
.lab.roll:{[X;L;n] {[X;L;i] .ch.up[-1;.ch.up[1;L;X i];X i-250]}[X]\[L;250+til n]}
.lab.gap:{[L;A] (max max abs A-L mmu flip L)%max max abs A}
