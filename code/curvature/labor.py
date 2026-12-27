"""Generate the gradual-revelation chain one label at a time, exactly.

No growing table of all prefixes is necessary. One state is (length of
middle, age, tuple of signed sites so far). This generates the sparse
reference process before the open set perturbation. N is free. The proof
is for all sufficiently large N and gives no explicit cutoff. The smoke
checks below are tests of the formulas and do not certify a specific N.
"""
from fractions import Fraction as F


if not __debug__: raise RuntimeError('Enable assertions')
# Absolute levels in thousandths as independently transcribed from Section 18.2.
DATA = {
 'A': (
  (0,121,255,389,523,657,791,925,1059,1193,1327,1461,1595,1729,1608,1376,1061,714,392,146),
  (551,720,720,720,720,720,720,720,720,720,720,720,720,560,927,962,969,963,936,784)),
 'B': (
  (0,111,245,379,513,647,779,908,1039,1173,1307,1441,1575,1702,1590,1364,1055,714,393,145),
  (510,779,779,779,779,770,755,763,779,779,779,779,740,541,936,966,973,969,947,820))
}
class Labor:
 def __init__(self,N,variant='A',beta='.96',alpha='.36',delta='.08'):
  assert N>1
  beta,alpha,delta=map(F,(beta,alpha,delta))
  self.N=N
  self.g=1-F(1,N*N)
  self.r=(1-F(9,10*N*N))/beta
  self.S=alpha/(1-alpha)/(self.r-1+delta)
  self.B=self.S*F(2*N+1201,2*N+601)
  G=(2-self.g**(N+600)-self.g**(N+601))/((1-self.g)*(2*N+1201))
  self.k=(1+(self.r-1)*self.S)/G
  h,adv=DATA[variant]
  self.p=[F(w,1000) for w in adv]
  inv=[1/w for w in self.p]
  self.pi=[x/sum(inv) for x in inv]
  mean=sum(w*y for w,y in zip(self.pi,h))
  self.z={(i,s):(v-mean)/1000+F(s,4000) for i,v in enumerate(h) for s in (-1,1)}
 def start(self):
  for n in [self.N,self.N+1]:
   for (i,s) in self.z:
    yield (n,0,((i,s),)), self.pi[i]/4
 def next(self,state):
  n,t,obs=state
  if t==n+599:
   yield from self.start()
  elif 300<=t+1<300+n:
   i=obs[-1][0]
   for k,w in enumerate((1-self.p[i],self.p[i])):
    for s in (-1,1):
     yield (n,t+1,obs+(((i+k)%20,s),)),w/2
  else:
   yield (n,t+1,obs),F(1)
 def asset(self,n,j,obs):
  k=min(n,max(0,j-300))
  return (self.B+self.z[obs[k]])*min(F(1),F(j,300),F(n+600-j,300))
 def level(self,state):
  n,t,obs=state
  assert len(obs)==1+min(n,max(0,t-299))
  return self.k*self.g**t+self.asset(n,t+1,obs)-self.r*self.asset(n,t,obs)
if __name__=='__main__':
 for variant,cut in [('A',F('.06006')),('B',F('.05527'))]:
  proc=Labor(25,variant)
  assert sum(q for _,q in proc.start())==1
  assert sum(proc.pi[i]*z/2 for (i,s),z in proc.z.items())==0
  for state,q in proc.start():
   n,t,obs=state
   nxt=list(proc.next((n,299,obs)))
   assert sum(p for _,p in nxt)==1
   levels=[(proc.level(j),p) for j,p in nxt]
   mean=sum(x*p for x,p in levels)
   assert sum((x-mean)**2*p for x,p in levels)>cut**2
  for n in [25,26]:
   obs=((0,1),)*(n+1)
   stream=[proc.level((n,t,obs[:1+min(n,max(0,t-299))])) for t in range(n+600)]
   assert sum((x-proc.k*proc.g**t)/proc.r**t for t,x in enumerate(stream))==0
 print('PASS: sparse labor generator timing, innovation bounds and reference budgets')
