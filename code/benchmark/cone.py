"""Pass the benchmark directory and optionally paths of the curvature-five
input module and C++ verifier. Use the same local_area.py as direct_check.py.
Checks the cone test independently with arbitrary precision and re-integrates."""
from local_area import verify,folder, D, N
from bisect import bisect_right
import sys,contextlib,io,struct,subprocess,tempfile
from pathlib import Path
from fractions import Fraction as Q
if not __debug__:
    raise RuntimeError("enable assertions")
def pair(grid,g):
    left=verify(g,0)
    right=verify(g,1)
    m=100012
    seg=[]
    for i in (0,1):
        j=0
        avail=0
        closed=len(grid)-2
        blocks={}
        for a,size in left[i]:
            x=min(closed,bisect_right(grid,a*100000//m)-1)
            while size:
                if not avail:
                    b,avail=right[i][j]
                    y=min(closed,bisect_right(grid,b*m//100000)-1)
                    j+=1
                assert 0<=x<=y
                flow=min(size,avail)
                size-=flow
                avail-=flow
                blocks[(x,y)]=blocks.get((x,y),0)+flow
        assert avail==0 and j==len(right[i]) and sum(blocks.values())==D//2
        seg.append(blocks)
    return seg

def run():
    extended='--four' in sys.argv
    if extended:
        sys.argv.remove('--four')
    py=Path(sys.argv[2]) if len(sys.argv)>2 else folder/'direct5.py'
    cpp=Path(sys.argv[3]) if len(sys.argv)>3 else folder/'direct5.cpp'
    spec={'__name__':'verify5','__file__':str(py)}
    exec(compile(py.read_text(),str(py),'exec'),spec)
    src=cpp.read_text()
    hook='if(val1(C.l,bb,W(aa)*L,0,ratio)<0)'
    assert src.count(hook)==1
    ins=r'''
     static_assert(sizeof(D)==8);
     D val=val1(C.l,bb,W(aa)*L,0,ratio);
     D rec[]={C.l,bb,aa,ratio,val,ma,Y,v.u,invz.u};
     assert(fwrite(rec,sizeof(D),9,stdout)==9);
     if(val<0)'''
    src=src.replace(hook,ins).replace('cout<<','cerr<<')
    cells=0
    with tempfile.TemporaryDirectory() as d:
        base=Path(d)
        (base/'a.cpp').write_text(src)
        subprocess.run(['g++','-O3','-std=c++17','-fsanitize=signed-integer-overflow',
                        '-fno-sanitize-recover=all',str(base/'a.cpp'),'-o',str(base/'a')],check=True)
        with (base/'input').open('w') as f,contextlib.redirect_stdout(f):
            if extended:
                grid=spec['edges'](10)
                steps=list(range(-1020,-220,50))+list(range(-220,-100,20))+list(range(-100,380,10))+list(range(380,401,2))
                print(len(grid)-1,len(steps)-1)
                emit=spec['emit']
                emit(spec['K'],spec['h'])
                for v,w in zip(steps,steps[1:]):
                    emit(*spec['pricebox'](v*N//10000,w*N//10000))
                for i in (0,1):
                    for x,y in zip(grid,grid[1:]):
                        emit(*spec['household'](i,x,y))
            else:
                spec['data']()
        with (base/'input').open() as inp:
            nbin,m=map(int,inp.readline().split())
            next(inp)
            v=-102*N//1000
            for j in range(m):
                a,b=map(int,inp.readline().split()[:2])
                assert a==v and b>a and not a<0<b
                v=b
            assert 35*N//1000<=v<=40*N//1000 and (not extended or v==40*N//1000)
            print('Checked price coverage through',Q(v,N),m,'bins',flush=True)
        with (base/'input').open('rb') as f,(base/'costs').open('wb') as z:
            child=subprocess.Popen([str(base/'a')],stdin=f,stdout=subprocess.PIPE,stderr=z)
            L=10**10
            while True:
                chunk=child.stdout.read(72*8192)
                if not chunk:
                    break
                for C,b,a,t,r,x,y,v,zmax in struct.iter_unpack('=9q',chunk):
                    assert x>=0 and y>0 and t*y>=L*x and zmax*y>=L*v
                    assert a>=r and C*t*t+b*t*L+(a-r)*L*L>=0
                    if C>0 and 0<-b*L<2*C*t:
                        assert 4*C*(a-r)>=b*b
                    cells+=1
            assert child.wait()==0
            print('PASS exact cone checks',cells,flush=True)
        costs=[list(map(int,t.split())) for t in (base/'costs').read_text().splitlines()]
    grid=spec['edges'](10)
    n=len(grid)-1
    assert n==nbin and len(costs)==2*n and all(len(row)==m and min(row)>=0 for row in costs)
    seg=pair(grid,5)
    areas=[]
    with contextlib.redirect_stdout(io.StringIO()):
        for row in zip(*costs):
            raw=sum(flow*max(row[n*i+x:n*i+y+1]) for i in (0,1) for (x,y),flow in seg[i].items())
            areas.append(Q(raw,D*10**10))
    assert max(areas)<1
    print('PASS independent quantile area',max(areas),float(max(areas)),areas.index(max(areas)))
if __name__=='__main__':
    run()
