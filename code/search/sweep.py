"""Systematic screening exercise using spectral.py. This is a finite numerical diagnostic."""
from itertools import product
from tail import evaluate_tail
from multiprocessing import Pool

def job(p):
    try:
        result=evaluate_tail(*p)
    except (ArithmeticError,ValueError,AssertionError) as e:
        result=[type(e).__name__,str(e)]
    return ','.join(map(str,(*p,*result)))
if __name__=='__main__':
    print("beta,gamma,alpha,delta,rho,sigma,r,K/w,T,N,tail,arc,H(1),H(-1),maxReal,maxRealPlusErrors")
    with Pool(3) as pool:
        for line in pool.imap(job,product([.94,.965,.99],[1.,2.,5.],[.25,.40],[.04,.12],[.8,.95,.98],[.25,.5,.8])):
            print(line,flush=True)
