"""Compare analytic derivatives to nonlinear two-phase EGM differences."""
from tail import *

def check(beta=.96,gamma=2.,alpha=.36,delta=.08,rho=.95,sigma=.5):
    l,P=rouwenhorst(5,rho,sigma)
    a=400*np.linspace(0,1,120)**3
    args=(P,l,a,beta,gamma,alpha,delta)
    r,K,fields=equilibrium(*args)
    B,U,b,S0,G,W,h=matrices(*args,r,K,fields)
    def backward(v,x):
        R=1-delta+(r+delta)*np.exp((alpha-1)*x)
        cash=l[:,None]*np.exp(alpha*x)+a*R
        C=(beta*(P@v))**(-1/gamma)
        s=np.array([np.interp(xx,a+c,a) for xx,c in zip(cash,C)])
        return R*(cash-s)**(-gamma),s
    def nonlinear(x,z):
        v=fields[0].copy()
        for it in range(30000):
            v1,s1=backward(v,x*z)
            v0,s0=backward(v1,x)
            if np.max(abs(v0/v-1))<2.e-14:break
            v=v0
        else: raise ArithmeticError("no periodic EGM convergence")
        M0=transition(P,a,s0)[2]
        M1=transition(P,a,s1)[2]
        mu=stationary(M0@M1)
        return (mu@np.tile(a,len(P)))/K-np.exp(x)
    for z in (1.,-1.):
        dV=spsolve(eye(B.shape[0],format='csr')-z*B,b)
        E=W@spsolve(eye(G.shape[0],format='csr')-G/z,h)
        H=(E@(S0+z*(U@dV)))/z-1.
        err=[]
        for step in (1.e-5,1.e-6,1.e-7):
            diff=(nonlinear(step,z)-nonlinear(-step,z))/(2*step)
            err.append(abs(diff-H))
        print('z',z,'H',H,'finite difference errors',err)
        assert min(err)<1.e-5*max(1.,abs(H))

if __name__=='__main__':
    check()
    check(.94,2.,.25,.12,.98,.25)
