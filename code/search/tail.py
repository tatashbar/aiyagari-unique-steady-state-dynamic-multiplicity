"""Infinite-horizon *numerical* diagnostic on a finite EGM interpolation grid.
Errors in floating point and asset approximation are not certified.
"""
from spectral import *
from scipy.sparse import kron, tril
from scipy.fft import rfft, irfft, next_fast_len


def matrices(P,l,a,beta,gamma,alpha,delta,r,K,fields):
    V,c,s,C,j,f,M,L,mu=fields
    assert mu.reshape(s.shape)[:,-1].sum()<1.e-7
    m,n=s.shape
    indices=np.arange(m)[:,None]
    h=a[j+1]-a[j]
    theta=h/(h+C[indices,j+1]-C[indices,j])
    theta[(s==0)|(s==a[-1])]=0.
    Rdot=(alpha-1)*(delta+r)
    dx=Rdot*a+alpha*l[:,None]
    s0=theta*dx
    dV=(V*(Rdot/(1+r)-gamma*(dx-s0)/c)).ravel()
    # Consumption derivatives with respect to the next marginal value.
    out=np.arange(m*n).reshape(m,n,1)
    rows=np.broadcast_to(out,(m,n,2))
    cols=n*indices[:,:,None]+j[:,:,None]+np.arange(2)
    interp=csr_matrix((np.stack([1-f,f],axis=-1).ravel(),(rows.ravel(),cols.ravel())),shape=M.shape)
    U=(diags(theta.ravel())@interp@diags((beta/gamma)*C.ravel()**(1+gamma))@kron(P,eye(n))).tocsr()
    B=(diags((gamma*V/c).ravel())@U).tocsr()
    # Work in first differences so constants per labor state are removed.
    D=kron(eye(m),diags([-1.,1.],[0,1],shape=(n-1,n)),format='csr')
    J=kron(eye(m),tril(np.ones((n,n-1)),-1),format='csr')
    G=(D@(M@J)).tocsr()
    assert G.min()>-5.e-13
    G.data[G.data<1.e-15]=0.
    G.eliminate_zeros()
    W=(diags(mu)@(L@J)).tocsr()
    return B,U/K,dV,s0.ravel()/K,G,W,np.tile(np.diff(a),m)


def sums(A,b):
    # A>=0. A positive solution of (I-A)v=1 checks the spectral radius.
    v,x=spsolve(eye(A.shape[0],format='csc')-A.tocsc(),np.column_stack([np.ones_like(b),b])).T
    assert v.min()>.99 and x.min()>-1.e-9 and max(abs(v-A@v-1))<1.e-5
    return x


def screen(mats,eps=.01,limit=32000):
    B,U,dV,s0,G,W,d=mats
    # S_j=U B^(j-1)dV, j>=1. E_i=W G^i d.
    # Absolute sums and tails give an upper bound on the error from omitted terms.
    x=sums(B,np.abs(dV))
    y=sums(G,d)
    Sabs=abs(s0)+U@x
    Eabs=abs(W)@y
    S=[s0];E=[W@d]
    x1=x;y1=G@y
    d=G@d
    for t in range(1,limit):
        S.append(U@dV);E.append(W@d)
        x1=B@x1;y1=G@y1
        dV=B@dV;d=G@d
        if (t+1)%128==0:
            rem=Eabs@(U@x1)+Sabs@(abs(W)@y1)
            if rem<eps:break
    T=len(S)
    # Cross-correlation along time. Keep the coefficients of z^(j-i-1).
    S=np.array(S);E=np.array(E)
    nfft=next_fast_len(2*T,real=True)
    freq=0
    for start in range(0,S.shape[1],48):
        cols=slice(start,start+48)
        freq=freq+np.sum(rfft(E[::-1,cols],nfft,axis=0)*rfft(S[:,cols],nfft,axis=0),axis=1)
    coeff=irfft(freq,nfft)[:2*T-1]
    coeff[T]-=1.
    # A second derivative bound plus linear interpolation on each arc.
    DD=abs(coeff)@((np.arange(len(coeff))-T)**2)
    N=next_fast_len(max(2*T,8192,int(np.pi*np.sqrt(DD/(2*eps)))+1),real=True)
    if N%2:N=next_fast_len(N+1,real=True)*2
    H=rfft(np.roll(np.pad(coeff,(0,N-len(coeff))),-T))
    arc=DD*(np.pi/N)**2/2
    return T,N,rem,arc,H[0].real,H[-1].real,max(H.real),max(H.real)+arc+rem


def evaluate_tail(beta=.96,gamma=2.,alpha=.36,delta=.08,rho=.95,sigma=.5,m=5,n=120,top=400.,eps=.01):
    l,P=rouwenhorst(m,rho,sigma)
    a=top*np.linspace(0,1,n)**3
    args=(P,l,a,beta,gamma,alpha,delta)
    r,K,fields=equilibrium(*args)
    return r,K,*screen(matrices(*args,r,K,fields),eps=eps)


if __name__=='__main__':
    print("r K/w T N tail arc H(1) H(-1) maxReal maxRealPlusErrors")
    for p in [(),(.94,2.,.25,.12,.98,.25),(.99,1.,.40,.04,.8,.25)]:
        print(*evaluate_tail(*p),flush=True)
