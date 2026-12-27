"""Pass path of the directory containing direct4.py and direct4.cpp.
The C++ verifier is instrumented only in memory and a temporary directory.
Each quadratic lower bound is checked independently with Python integers.
Uses local_area.py beside this file for the separate area calculation.
"""
from pathlib import Path
import contextlib, io, struct, subprocess, tempfile
from local_area import area,folder
import direct4
if not __debug__:
    raise RuntimeError('assertions required')
L=10**10
INF=4*10**18
def test(A,B,C,D,E,F,x,X,y,Y,a):
    assert a<=0
    if x>X or y>Y:
        return
    assert 0<=x<INF and 0<=y<INF and X<=INF and Y<=INF
    F-=a
    # Edge polynomial h t^2 + j t + k in the integer lattice coordinate.
    # Check endpoints and, if interior, the vertex by a discriminant sign.
    def edge(h,j,k,l,u):
        assert (h*l+j)*l+k>=0
        if u<INF:
            assert (h*u+j)*u+k>=0
        else:
            assert h>0
        if h>0 and 2*h*l < -j and (u==INF or -j<2*h*u):
            assert j*j<=4*h*k
    for t in (x,X):
        if t<INF:
            edge(C,B*t+E*L,(A*t+D*L)*t+F*L*L,y,Y)
    for t in (y,Y):
        if t<INF:
            edge(A,B*t+D*L,(C*t+E*L)*t+F*L*L,x,X)
    disc=4*A*C-B*B
    if X==INF or Y==INF:
        assert A>0 and disc>0
    if A>0 and disc>0:
        zx=L*(B*E-2*C*D)
        zy=L*(B*D-2*A*E)
        if (x*disc<zx and (X==INF or zx<X*disc)
            and y*disc<zy and (Y==INF or zy<Y*disc)):
            assert F*disc>=C*D*D-B*D*E+A*E*E

def run():
    src=(folder/'direct4.cpp').read_text()
    assert src.count('D minQ(')==1 and 'struct Price{' in src
    instr=r'''
D minQ(D A,D B,D C,D d,D E,D F,D x,D X,D y,D Y){
    static_assert(sizeof(D)==8);
    D a=original(A,B,C,d,E,F,x,X,y,Y);
    D record[]={A,B,C,d,E,F,x,X,y,Y,a};
    assert(fwrite(record,sizeof(D),11,stdout)==11);
    return a;
}
'''
    src=src.replace('D minQ(', 'D original(').replace('struct Price{',instr+'struct Price{')
    src=src.replace('cout<<','cerr<<')
    with tempfile.TemporaryDirectory() as foldername:
        base=Path(foldername)
        (base/'a.cpp').write_text(src)
        subprocess.run(['g++','-O3','-std=c++17','-fsanitize=signed-integer-overflow',
                        '-fno-sanitize-recover=all',str(base/'a.cpp'),'-o',str(base/'a')],check=True)
        with (base/'input').open('w') as f, contextlib.redirect_stdout(f):
            direct4.data()
        with (base/'input').open('rb') as f,(base/'costs').open('wb') as z:
            child=subprocess.Popen([str(base/'a')],stdin=f,stdout=subprocess.PIPE,stderr=z)
            count=0
            while True:
                chunk=child.stdout.read(88*8192)
                if not chunk:
                    break
                for args in struct.iter_unpack('=11q',chunk):
                    test(*args)
                    count+=1
            assert child.wait()==0 and count>0
            print('PASS exact quadratic lower bounds',count,flush=True)
        costs=[list(map(int,t.split())) for t in (base/'costs').read_text().splitlines()]
    grid=direct4.edges(50)
    n=len(grid)-1
    assert len(costs)==2*n and all(len(row)==90 and min(row)>=0 for row in costs)
    # The cross-check expects costs in units 10^-14.
    areas=[]
    with contextlib.redirect_stdout(io.StringIO()):
        for row in zip(*costs):
            whole=[10000*x for x in row]
            areas.append(area(4,grid,[whole[:n],whole[n:]])/10**14)
    assert max(areas)<1
    print('PASS independent quantile area', max(areas),float(max(areas)),areas.index(max(areas)))
if __name__=='__main__':
    run()
