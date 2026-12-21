/ dump.q - the tests, then the timings the paper leaves to your machine. Run: q dump.q
system"l labs.q";
.t.F:0;
.t.err:{[f;x;msg] r:@[f;x;{x}]; $[10h=type r;$[r like msg;0f;1f];1f]}   / 0 if f signals msg
.t.run:{[name;f;tol] r:@[{(1b;x[])};f;{(0b;x)}]; e:$[r 0;@[{$[0>type x;"f"$x;0w]};r 1;{0w}];0w]; p:(e<=tol)&not null e;
  .t.F+:not p; -1 (52$name),$[p;"PASS  ";"FAIL  "],$[r 0;string e;"'",r 1];}
mx:{max max abs x}
A:(4 2 -2f;2 10 5f;-2 5 6f); S:.lab.S; L:.ch.chol S; P:inv S; LP:.ch.chol P; b:1 2 3 4 5f; v:.5 -1 2 .3 .7; z0:5#0f; zz:.lab.z[7;5];
.t.run["by hand: 2 0 0, 1 3 0, -1 2 1";{mx(2 0 0f;1 3 0f;-1 2 1f)-.ch.chol A};1e-12];
.t.run["L L' gives the matrix back";{mx S-L mmu flip L};1e-14];
.t.run["same factor as the chapters' .mc.chol";{mx L-.lab.mcchol S};1e-14];
.t.run["upper triangle is exactly zero";{mx L*(til 5)>/:til 5};0f];
.t.run["last pivot is a conditional variance";{abs(xexp[last last L;2])-1%last last P};1e-14];
.t.run["second pivot: 1 - rho^2";{abs(1-.09)-xexp[.ch.chol[.lab.C][1;1];2]};1e-14];
.t.run["solve: A x = b";{max abs b-S mmu .ch.solve[L;b]};1e-12];
.t.run["log det -6.199381";{abs(-6.199380627091425)-.ch.logdet L};1e-12];
.t.run["log density at 1 1 1 1 1";{abs(-10.010000717563768)-.ch.lpn[z0;L;5#1f]};1e-12];
.t.run["draw with no noise is the mean";{max abs .ch.draw[P;b;z0]-S mmu b};1e-12];
.t.run["draw's noise has covariance inv P";{K:flip .ch.bwd[LP]each .ch.eye 5; mx S-K mmu flip K};1e-14];
.t.run["indefinite matrix is refused";{.t.err[.ch.chol;.lab.bad;"not positive*"]};0f];
.t.run["the chapters' version returns a null instead";{$[null last last .lab.mcchol .lab.bad;0f;1f]};0f];
.t.run["update = factor again";{mx .ch.up[1;L;v]-.ch.chol S+v*/:v};1e-13];
.t.run["downdate undoes update";{mx L-.ch.up[-1;.ch.up[1;L;v];v]};1e-13];
.t.run["downdate too far is refused";{.t.err[.ch.up[-1;L];10*v;"not positive*"]};0f];
X:.lab.Z[51;1250;5]mmu flip L;
.t.run["EWMA factor after 1250 ticks";{.lab.gap[.ch.ewma[.99]/[L;X];{[A;x] (.99*A)+.01*x*/:x}/[S;X]]};1e-12];
W:{flip[x]mmu x}; Y:X; Y[500;0]+:10000f;
.t.run["rolling window, clean, after 1000 ticks";{.lab.gap[last .lab.roll[X;.ch.chol W 250#X;1000];W 1000_X]};1e-12];
.t.run["rolling window, after a bad print has left: > 1e-11";{e:.lab.gap[last .lab.roll[Y;.ch.chol W 250#Y;1000];W 1000_Y]; $[e within 1e-11 1e-6;0f;1f]};0f];
s:.lab.sv[1500;-.5;.97;.04;.lab.z[41;1500];(sqrt 2)*.lab.z[42;1500]]; R:1500#2f; q:.ch.ar[-.5;.97;.04;s`o;R];
.t.run["path with no noise = Kalman smoother";{max abs .ch.path[q`d;q`e;q`r;1500#0f]-.lab.kal[-.5;.97;.04;s`o;R]};1e-12];
q6:.ch.ar[-.5;.97;.04;6#s`o;6#2f]; D6:(.ch.eye[6]*q6`d)+q6[`e;0]*1=abs(til 6)-/:til 6;
.t.run["path = draw on the full matrix";{max abs .ch.path[q6`d;q6`e;q6`r;6#1f]-.ch.draw[D6;q6`r;6#1f]};1e-12];
.t.run["least shrink weight 0.04499248";{abs .04499248326710832-.ch.shr .lab.bad};1e-9];
r:.lab.gsim[.02;.08;.9;.lab.z[21;1500]]; lp:.lab.garch r;
c:.ch.ram[lp;.05 .1 .8;.ch.eye[3]*.01 .02 .02;.234;.66;.lab.Z[33;5000;3];1-.lab.u[34;5000]];
.t.run["adaptive walk settles near its target, .234";{abs .234-avg -1000#c`a};.03];
L3:last c`L; D:.ch.rwm[lp;last c`th;L3;.lab.Z[31;20000;3];1-.lab.u[32;20000]];
.t.run["frozen walk: posterior mean of b, 0.852";{abs .852324-avg D[`th][;2]};.005];
-1 $[.t.F;string[.t.F]," FAILED";"all passed"];
/ ======================= timings, in ms =======================
-1"\ntimings (ms, repeats in brackets)";
.t.ms:{[name;n;e] -1 (52$name),string system"t:",string[n]," ",e;}
P50:W[.lab.Z[81;500;50]]; b50:50#1f; z50:50#1f;
.t.ms["k=5   .mc.chol, scalar loop [1000]";1000;".lab.mcchol S"];
.t.ms["k=5   .ch.chol, column at a time [1000]";1000;".ch.chol S"];
.t.ms["k=5   draw: inv, then factor the inverse [1000]";1000;"(Q mmu b)+.lab.mcchol[Q:inv P]mmu zz"];
.t.ms["k=5   draw: .ch.draw [1000]";1000;".ch.draw[P;b;zz]"];
.t.ms["k=50  .mc.chol [20]";20;".lab.mcchol P50"];
.t.ms["k=50  .ch.chol [20]";20;".ch.chol P50"];
.t.ms["k=50  draw: inv, then factor the inverse [20]";20;"(Q mmu b50)+.lab.mcchol[Q:inv P50]mmu z50"];
.t.ms["k=50  draw: .ch.draw [20]";20;".ch.draw[P50;b50;z50]"];
.t.ms["T=1500 path: .ch.path [20]";20;".ch.path[q`d;q`e;q`r;R]"];
exit .t.F
