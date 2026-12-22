import math,struct
from pathlib import Path
def generate(path):
    triangles=[]
    def quad(a,b,c,d):triangles.extend(((a,b,c),(a,c,d)))
    N=72
    def ring(i,r,z):
        a=2*math.pi*(i%N)/N
        return (r*math.cos(a),r*math.sin(a),z)
    for i in range(N):
        j=i+1
        ob,nb=ring(i,10,0),ring(j,10,0)
        ot,nt=ring(i,10,4),ring(j,10,4)
        ib,jb=ring(i,3,0),ring(j,3,0)
        it,jt=ring(i,3,4),ring(j,3,4)
        quad(ob,nb,nt,ot)
        quad(jb,ib,it,jt)
        quad(ot,nt,jt,it)
        quad(nb,ob,ib,jb)
    p=[(x,y,z) for z in (0,4) for x,y in ((16,-4),(24,-4),(24,4),(16,4))]
    for corners in ((0,3,2,1),(4,5,6,7),(0,1,5,4),(1,2,6,5),(2,3,7,6),(3,0,4,7)):
        quad(*(p[j] for j in corners))
    with Path(path).open('xb') as f:
        f.write(b'Independent synthetic annulus and block. Intended mm.'.ljust(80,b' '))
        f.write(struct.pack('<I',len(triangles)))
        for t in triangles:
            u=[t[1][i]-t[0][i] for i in range(3)];v=[t[2][i]-t[0][i] for i in range(3)]
            n=(u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0])
            size=math.hypot(*n)
            f.write(struct.pack('<12fH',*(k/size for k in n),*(q for p in t for q in p),0))
if __name__=='__main__':
    import sys
    generate(sys.argv[1])
