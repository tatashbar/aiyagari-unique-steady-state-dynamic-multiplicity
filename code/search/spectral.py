"""Exploratory EGM / market-clearing frequency experiment. Never a proof.
Run OPENBLAS_NUM_THREADS=1 python spectral.py
"""
from math import comb
import numpy as np
from scipy.sparse import csr_matrix, diags, eye, vstack
from scipy.sparse.linalg import spsolve
from scipy.optimize import brentq

def rouwenhorst(n,rho,sigma):
    """sigma is the stationary standard deviation of log earnings."""
    p=(1+rho)/2
    P=np.ones((1,1))
    for j in range(2,n+1):
        Q=np.zeros((j,j))
        for i in (0,1):
            for k in (0,1):
                Q[i:i+j-1,k:k+j-1] += (p if i==k else 1-p)*P
        Q[1:-1,:] *= .5
        P=Q
    pi=np.array([comb(n-1,j)/2**(n-1) for j in range(n)])
    l=np.exp(sigma*np.linspace(-1,1,n)*np.sqrt(n-1))
    return l/(pi@l),P

def transition(P,a,s):
    m,n=s.shape
    j=(a.searchsorted(s,side="right")-1).clip(0,n-2)
    h=a[j+1]-a[j]
    frac=(s-a[j])/h
    i=np.arange(m*n).reshape(m,n,1,1)
    cols=j[:,:,None,None]+np.arange(m)[None,None,:,None]*n+np.arange(2)
    rows=np.broadcast_to(i,cols.shape)
    def mat(w):
        weights=P[:,None,:,None]*w[:,:,None,:]
        return csr_matrix((weights.ravel(),(rows.ravel(),cols.ravel())),shape=(m*n,m*n))
    return j,frac,mat(np.stack([1-frac,frac],axis=-1)),mat(np.stack([-1/h,1/h],axis=-1))

def stationary(M):
    n=M.shape[0]
    B=vstack([np.ones(n),(eye(n)-M.T).tocsr()[1:]],format='csc')
    rhs=np.zeros(n);rhs[0]=1.
    mu=spsolve(B,rhs)
    if mu.min() < -1.e-8 or abs(mu@M-mu).max()>1.e-9:raise ArithmeticError("invariant law")
    return mu

def household(P,l,a,beta,gamma,R,warm=None):
    x=l[:,None]+R*a
    V=R*(l[:,None]+.02*a)**(-gamma) if warm is None else warm
    def step(v):
        C=(beta*(P@v))**(-1/gamma)
        s=np.array([np.interp(xx,a+c,a) for xx,c in zip(x,C)])
        c=x-s
        return R*c**(-gamma),c,s,C
    for it in range(20000):
        W,c,s,C=step(V)
        if np.max(np.abs(W/V-1)) < 2.e-11:break
        V=W
    else:raise ArithmeticError("EGM iteration")
    j,f,M,L=transition(P,a,s)
    mu=stationary(M)
    K=mu@np.tile(a,len(P))
    return K,(V,c,s,C,j,f,M,L,mu)

def equilibrium(P,l,a,beta,gamma,alpha,delta):
    warm=[None]
    def residual(r):
        K,fields=household(P,l,a,beta,gamma,1+r,warm[0])
        warm[0]=fields[0]
        return (r+delta)*K-alpha/(1-alpha)
    if residual(0)>=0:raise ValueError("root not bracketed at zero")
    r=brentq(residual,0,1/beta-1-1.e-7,xtol=1.e-11)
    K,fields=household(P,l,a,beta,gamma,1+r,warm[0])
    assert abs((r+delta)*K-alpha/(1-alpha))<1.e-7
    return r,K,fields

def derivatives(P,l,a,beta,gamma,alpha,delta,r,K,fields,T):
    V,c,s,C,j,f,M,L,mu=fields
    assert mu.reshape(s.shape)[:,-1].sum()<1.e-7
    m,n=s.shape
    R=1+r
    Rdot=(alpha-1)*(delta+r)
    dx=Rdot*a+alpha*l[:,None]
    i=np.arange(m)[:,None]
    # Endogenous-grid saving derivative, conditional on current interpolation cells.
    theta=(a[j+1]-a[j])/(a[j+1]-a[j]+C[i,j+1]-C[i,j])
    theta[(s==0)|(s==a[-1])]=0.
    delta_s=theta*dx
    y=np.tile(a,m)
    impulse=[]; prediction=[]
    for k in range(T):
        impulse.append(delta_s.ravel()/K)
        prediction.append(mu*(L@y))
        dV=V*((Rdot/R if k==0 else 0.)-gamma*((dx if k==0 else 0.)-delta_s)/c)
        dC=-(beta/gamma)*C**(1+gamma)*(P@dV)
        delta_s=-theta*((1-f)*dC[i,j]+f*dC[i,j+1])
        y=M@y
    return np.array(prediction)@np.array(impulse).T

def symbol(F,N=8192):
    # For x_t=z^t, F[i,j] multiplies z^(j-i-1) in aggregate wealth at t.
    T=len(F)
    assert N>=2*T
    a=np.zeros(N)
    for k in range(1-T,T):
        a[k-1]=np.trace(F,offset=k)
    return np.fft.ifft(a)*N-1

def diagnostics(H):
    arg=np.angle(np.roll(H,-1)/H)
    return tuple([H[0].real,H[len(H)//2].real,H.real.max(),np.min(abs(H)),round(np.sum(arg)/(2*np.pi)),max(abs(arg))])

def evaluate(beta=.96,gamma=2.,alpha=.36,delta=.08,rho=.95,sigma=.5,m=5,n=160,top=200.,T=384,N=8192):
    Pargs=rouwenhorst(m,rho,sigma)
    l,P=Pargs
    a=top*np.linspace(0,1,n)**3
    args=(P,l,a,beta,gamma,alpha,delta)
    r,K,fields=equilibrium(*args)
    F=derivatives(*args,r,K,fields,T)
    H=symbol(F,N)
    return r,K,*diagnostics(H),np.abs(H-symbol(F[:T//2,:T//2],N)).max()

if __name__=='__main__':
    print("r K/w H(1) H(-1) maxRe minAbs winding maxStep halfHorizonDiff")
    for n,T in [(100,256),(200,512),(400,1024)]:
        print(n,T,*evaluate(n=n,T=T),flush=True)
