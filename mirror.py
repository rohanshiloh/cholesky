"""ch.q and labs.q in NumPy, function for function, on the same random numbers. Needs no q."""
import numpy as np, json, math
M=2147483647
def u(s,n):
    o=np.empty(n); x=1000003*s%M
    for i in range(n): x=16807*x%M; o[i]=x/M
    return o
def z(s,n):
    m=-(-n//2); x=u(s,2*m); r=np.sqrt(-2*np.log(x[:m])); t=2*np.pi*x[m:]
    return np.r_[r*np.cos(t),r*np.sin(t)][:n]
def Z(s,n,k): return z(s,n*k).reshape(n,k)
class NotPD(Exception): pass
def chol(A):
    A=np.array(A,float); n=len(A); L=np.zeros((n,n))
    for j in range(n):
        p=A[0,0]
        if not p>0: raise NotPD
        c=A[0]/math.sqrt(p); L[j:,j]=c; A=(A-np.outer(c,c))[1:,1:]
    return L
def fwd(L,b):
    x=np.zeros(len(b))
    for i in range(len(b)): x[i]=(b[i]-L[i,:i]@x[:i])/L[i,i]
    return x
def bwd(L,b): return fwd(L.T[::-1,::-1],b[::-1])[::-1]
def solve(L,b): return bwd(L,fwd(L,b))
def logdet(L): return 2*np.log(np.diag(L)).sum()
def lpn(m,L,x): y=fwd(L,x-m); return -.5*(y@y+logdet(L)+len(x)*math.log(2*math.pi))
def draw(P,r,zz): L=chol(P); return bwd(L,zz+fwd(L,r))
def up(sg,L,v):
    C=L.T.copy(); v=np.array(v,float)
    for k in range(len(v)):
        a=C[k,k]; r2=a*a+sg*v[k]*v[k]
        if not r2>0: raise NotPD
        c=math.sqrt(r2)/a; t=v[k]/a; C[k]=(C[k]+sg*t*v)/c; v=c*v-t*C[k]; v[k]=0
    return C.T
def ram(lp,th,L,ast,gam,ZZ,U):
    l=lp(th); T=[];A=[]
    for i,(zz,uu) in enumerate(zip(ZZ,U)):
        w=L@zz; p=th+w; lq=lp(p); a=min(1.,math.exp(min(0,lq-l))); d=(a-ast)*min(1.,len(zz)*(i+1)**-gam)
        L=up(np.sign(d),L,w*math.sqrt(abs(d)/(zz@zz)))
        if uu<a: th,l=p,lq
        T.append(th);A.append(a)
    return np.array(T),np.array(A),L
def rwm(lp,th,L,ZZ,U):
    l=lp(th);T=[];acc=0
    for zz,uu in zip(ZZ,U):
        p=th+L@zz; lq=lp(p)
        if uu<math.exp(min(0,lq-l)): th,l=p,lq; acc+=1
        T.append(th)
    return np.array(T),acc/len(U)
def band(d,e):
    D=np.empty(len(d));N=np.zeros(len(d)); D[0]=math.sqrt(d[0])
    for t in range(1,len(d)): N[t]=e[t-1]/D[t-1]; D[t]=math.sqrt(d[t]-N[t]**2)
    return D,N
def path(d,e,r,zz):
    D,N=band(d,e); n=len(d); y=np.empty(n); x=np.empty(n); q=0
    for t in range(n): q=(r[t]-N[t]*q)/D[t]; y[t]=q
    y=y+zz; q=0; N2=np.r_[N[1:],0]
    for t in range(n-1,-1,-1): q=(y[t]-N2[t]*q)/D[t]; x[t]=q
    return x
def ar(mu,phi,s2,o,R):
    n=len(o); d=np.full(n,1+phi*phi); d[[0,-1]]=1; r=np.full(n,(1-phi)**2); r[[0,-1]]=1-phi
    return 1/R+d/s2, np.full(n-1,-phi/s2), o/R+mu*r/s2
def pd(A):
    try: chol(A); return True
    except NotPD: return False
def shr(C):
    I=np.eye(len(C)); lo,hi=0.,1.
    for _ in range(40):
        m=(lo+hi)/2
        if pd((1-m)*C+m*I): hi=m
        else: lo=m
    return hi
def eig(A):
    A=np.array(A,float); n=len(A); V=np.eye(n); tol=1e-15*np.sqrt((A*A).sum())
    def G(B,i,j,c,s): B=B.copy(); x,y=B[i].copy(),B[j].copy(); B[i]=c*x+s*y; B[j]=c*y-s*x; return B
    for _ in range(30):
        if np.sqrt(((A-np.diag(np.diag(A)))**2).sum())<=tol: break
        for i in range(n-1):
            for j in range(i+1,n):
                if A[i,j]==0: continue
                tau=(A[j,j]-A[i,i])/(2*A[i,j]); t=(-1. if tau<0 else 1.)/(abs(tau)+math.sqrt(1+tau*tau)); c=1/math.sqrt(1+t*t)
                A=G(G(A,i,j,c,-t*c).T,i,j,c,-t*c); V=G(V,i,j,c,-t*c)
    d=np.diag(A); o=np.argsort(-d,kind='stable'); return d[o],V[o]
def clip(R,d): w,V=eig(R); return V.T@(np.maximum(d,w)[:,None]*V)
def trips(C,M,d,fix=1):                         # fix=0 drops Dykstra's correction: plain back and forth
    C=np.array(C,float); M=np.eye(len(C),dtype=bool)|M; Y,D,e,k=C,0*C,math.inf,0
    while k<2000 and e>1e-10:
        R=Y-fix*D; X=clip(R,d); Z=np.where(M,C,X); e=max(abs(Z-X).max(),abs(Z-Y).max()); Y,D,k=Z,X-R,k+1
    return Y,D,e,k
def nearest(C,M,d):
    s=trips(C,M,d)
    if s[2]>1e-10: raise NotPD
    return s[0]
def dist(A,B): return math.sqrt(((A-B)**2).sum())
five=np.array([[1,.28,.31,-.58,-.59],[.28,1,.21,-.25,-.3],[.31,.21,1,-.33,-.35],[-.58,-.25,-.33,1,.49],[-.59,-.3,-.35,.49,1]])
typed=np.zeros((5,5),bool); typed[0,3:]=typed[3:,0]=True; stress=np.where(typed,-.95,five)
book=np.array([100,0,0,60,60.]); bvar=lambda C: book@C@book
C5=np.array([[1,.3,.2,.1,.3],[.3,1,.4,-.2,.1],[.2,.4,1,-.3,-.1],[.1,-.2,-.3,1,.2],[.3,.1,-.1,.2,1]]); sd=np.array([1,.5,.5,.6,.4])
S=C5*np.outer(sd,sd); bad=np.array([[1,.9,.9],[.9,1,.5],[.9,.5,1]])
def near(g): a=z(11,500); X=np.c_[np.ones(500),a,a+g*z(12,500)]; return X.T@X
def white(P,K): return abs(np.eye(len(P))-K.T@(P@K)).max()
def viainv(P): return white(P,chol(np.linalg.inv(P)))
def direct(P): L=chol(P); return white(P,np.array([bwd(L,e) for e in np.eye(len(P))]).T)
def gsim(w,a,b,zz):
    h,r=w/(1-a-b),0.; o=[]
    for q in zz: h=w+a*r*r+b*h; r=q*math.sqrt(h); o.append(r)
    return np.array(o)
def garch(r):
    v=r.var(); r2=list(r*r)
    def f(th):
        w,a,b=map(float,th)
        if w<=0 or a<0 or b<0 or a+b>=1: return -math.inf
        h=v; s=math.log(h)+r2[0]/h
        for q,q1 in zip(r2[:-1],r2[1:]): h=w+a*q+b*h; s+=math.log(h)+q1/h
        return -.5*s
    return f
def ess(x):
    n=len(x); x=x-x.mean(); f=np.fft.rfft(x,2*n); ac=np.fft.irfft(f*f.conj())[:n]; r=ac[1:2001]/ac[0]
    k=np.argmax(r<=0) if (r<=0).any() else len(r); return n/(1+2*r[:k].sum())
def kal(mu,phi,s2,o,R):
    m,C=mu,s2/(1-phi*phi); F=[]
    for a0,r in zip(o,R): a=mu+phi*(m-mu); P=phi*phi*C+s2; K=P/(P+r); m=a+K*(a0-a); C=P*(1-K); F.append((m,C))
    h=F[-1][0]; out=[h]
    for m,C in F[-2::-1]: J=phi*C/(phi*phi*C+s2); h=m+J*(h-(mu+phi*(m-mu))); out.append(h)
    return np.array(out[::-1])
def gap(L,A): return abs(A-L@L.T).max()/abs(A).max()

def labs():
    """the numbers the labs tell you to expect"""
    L=chol(S); print('A',chol([[4,2,-2],[2,10,5],[-2,5,6]]).tolist())
    print('B',L[4,4]**2,1/np.linalg.inv(S)[4,4],S[4,4])
    P=near(.1); r=np.array([1,2,3.]); print('C',np.linalg.inv(P)@r,draw(P,r,np.zeros(3)),draw(P,r,z(5,3)))
    print('D',[(viainv(near(g)),direct(near(g))) for g in(1e-2,1e-4,1e-6)])
    B=np.array([[1,0,0],[.9,math.sqrt(.19),0],[.9,-.31/math.sqrt(.19),np.nan]]); th=np.zeros(3); l=0.; acc=0   # q's sum skips nulls
    for a,u0 in zip(Z(71,2000,3),1-u(72,2000)):
        p=th+B@a; q=-.5*np.nansum(p*p)
        if u0<math.exp(min(0,q-l)): th,l=p,q; acc+=1
    print('E',acc/2000,th)
    X=Z(51,1250,5)@L.T; K,A=L,S
    for x in X: K=up(1,K*.99**.5,x*.01**.5); A=.99*A+.01*np.outer(x,x)
    print('F',gap(K,A))
    for bad_print in(0,1e4):
        Y=X.copy(); Y[500,0]+=bad_print; K=chol(Y[:250].T@Y[:250])
        for i in range(1000): K=up(-1,up(1,K,Y[250+i]),Y[i])
        print('G',gap(K,Y[1000:].T@Y[1000:]))
    lp=garch(gsim(.02,.08,.9,z(21,1500))); ZZ,U=Z(31,20000,3),1-u(32,20000)
    T,a,K=ram(lp,np.array([.05,.1,.8]),np.diag([.01,.02,.02]),.234,.66,Z(33,5000,3),1-u(34,5000))
    for M0 in(np.diag([.029,.0195,.0444]),K):
        C,acc=rwm(lp,T[-1],M0,ZZ,U); print('H',acc,[round(ess(C[:,j])) for j in range(3)],C.mean(0))
    h=-.5+np.array(np.frompyfunc(lambda x,q:.97*x+.2*q,2,1).accumulate(np.r_[0.,z(41,1500)].astype(object))[1:],float)
    o=h+2**.5*z(42,1500); R=np.full(1500,2.); d,e,r=ar(-.5,.97,.04,o,R); m=path(d,e,r,np.zeros(1500))
    print('I',abs(m-kal(-.5,.97,.04,o,R)).max(),np.sqrt(np.mean((o-h)**2)),np.sqrt(np.mean((m-h)**2)))
    w=shr(bad); print('J',w,(1-w)*bad+w*np.eye(3))
    s=trips(bad,False,1e-6); x=np.roots([4,0,-2,-.9]).real.max(); print('K',eig(bad)[0],s[0],s[3],'root',x,2*x*x-1,'dist',dist(s[0],bad),dist((1-w)*bad+w*np.eye(3),bad))
    w,V=eig(stress); print('L',repr(w[-1]),V[-1],bvar(five),bvar(stress)); w=shr(stress)
    for n,A,k in(('shrink',(1-w)*stress+w*np.eye(5),0),)+tuple((n,s[0],s[3]) for n,s in(('nearest',trips(stress,False,1e-6)),('pinned',trips(stress,typed,1e-6)),('floor .01',trips(stress,typed,1e-2)))):
        print(' ',n,k,'dist',repr(dist(A,stress)),'moved',abs(A-stress).max(),'cs vo',repr(A[3,4]),'eq cs',A[0,3],'variance',bvar(A),'\n',A.round(4))
    print('  plain, no correction',[dist(trips(stress,M,1e-6,0)[0],stress) for M in(False,typed)])
if __name__=='__main__': np.set_printoptions(precision=7); labs()
