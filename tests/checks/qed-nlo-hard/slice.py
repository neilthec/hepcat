"""Independent integral of standalone MG5 real amplitudes. Fixed kinematics of
the four-point tests. The only amplitude called here is generated SMATRIX."""
from pathlib import Path
import numpy as np
from scipy.stats import qmc
import argparse,subprocess,re,os,math
import ctypes as C
from math import pi,sqrt,log
HERE=Path(__file__).resolve().parent
names={'inv':'aaeE','ann':'eEaa','com':'eaea','moller':'eeee','bhabha':'eEeE'}
energy=2.5
def build(d,name):
    if not (d/name).exists():raise RuntimeError("Run the standalone MadGraph card first")
    root=d/name
    p,=root.glob('SubProcesses/P*_*')
    card=root/'Cards/param_card.dat'
    s=card.read_text()
    for key,v in [('aEWM1','137.035999084'),('Me',1),('yme',1)]:
        s,n=re.subn(r'(?m)^([ \t]*\d+\s+)\S+([ \t]+# '+key+r'\s*$)',lambda r:r[1]+str(v)+r[2],s)
        assert n==1
    card.write_text(s)
    src=(p/'matrix.f').read_text()
    expected=4*math.factorial((names[name][2:]+'a').count('a'))*(2 if name=='moller' else 1)
    assert int(re.search(r'DATA IDEN/\s*(\d+)',src)[1])==expected
    # Recompute all helicities even if the first few samples are exceptional.
    test='IF (GOODHEL(IHEL) .OR. NTRY .LT. 20.OR.USERHEL.NE.-1)'
    if src.count(test)!=1:raise RuntimeError("Unexpected SMATRIX template")
    (p/'unfiltered.f').write_text(src.replace(test,'IF (.TRUE.)'))
    (p/'driver.f90').write_text("""subroutine initialize() bind(c)
    call setpara('param_card.dat')
end subroutine
subroutine evaluate(n,p,w) bind(c)
    implicit none
    integer, value :: n
    integer :: i
    double precision p(0:3,5,n),w(n)
    do i=1,n
       call smatrix(p(:,:,i),w(i))
    enddo
end subroutine
""")
    subprocess.run(['gfortran','-O3','-fPIC','-ffixed-line-length-none','-dynamiclib' if os.uname().sysname=='Darwin' else '-shared',
                    'driver.f90','unfiltered.f','-L../../lib','-ldhelas','-lmodel','-o','mgme.so'],cwd=p,check=True)
    return p

def integrate(name,work,ns,rep):
    p=build(work,name)
    os.chdir(p)
    lib=C.CDLL(str(p/'mgme.so'))
    lib.initialize.restype=None
    lib.initialize()
    lib.evaluate.argtypes=[C.c_int,C.c_void_p,C.c_void_p]
    lib.evaluate.restype=None
    legs=names[name]
    m=np.array([float(c!='a') for c in legs])
    sq=energy**2
    e=(sq+m[0]-m[1])/(2*energy)
    pin=sqrt(e*e-m[0])
    top=(sq-(m[2]+m[3])**2)/(2*energy)
    photons=1+legs[2:].count('a')
    # Hard and soft partitions at two cutoffs. Integrate photon energy
    # logarithmically, the photon polar cosine, and the two pair angles.
    samples=[]
    for j in range(rep):
        u=qmc.Sobol(4,scramble=True,seed=8234+j).random_base2(ns)
        c=2*u[:,1]-1
        z=2*u[:,2]-1
        t=np.sqrt(1-z*z)
        phi=2*pi*u[:,3]
        direction=np.column_stack((np.sqrt(1-c*c),np.zeros_like(c),c))
        axis=np.column_stack((t*np.cos(phi),t*np.sin(phi),z))
        x=[]
        for low,high in [(1.e-4,top),(1.e-5,1.e-4)]:
            k=low*np.exp(u[:,0]*log(high/low))
            M=np.sqrt(sq-2*energy*k)
            e3=(M*M+m[2]-m[3])/(2*M)
            r=np.sqrt(e3*e3-m[2])
            v=-k[:,None]*direction
            q0=energy-k
            star=r[:,None]*axis
            a=np.sum(star*v,axis=1)
            ps=np.zeros((len(u),5,4))
            ps[:,0,:]=(e,0,0,pin)
            ps[:,1,:]=(energy-e,0,0,-pin)
            ps[:,2,0]=(q0*e3+a)/M
            ps[:,2,1:]=star+v*((e3+a/(q0+M))/M)[:,None]
            ps[:,3,0]=q0-ps[:,2,0]
            ps[:,3,1:]=v-ps[:,2,1:]
            ps[:,4,0]=k
            ps[:,4,1:]=-v
            ok=np.ones(len(u),bool)
            for h in (2,3):
                if m[h]==0:ok&=ps[:,h,0]>k
                if legs.lower()=='eeee':
                    ok&=np.abs(ps[:,h,3])<.8*np.linalg.norm(ps[:,h,1:],axis=1)
            pp=np.ascontiguousarray(ps[ok])
            w=np.empty(len(pp))
            lib.evaluate(len(pp),pp.ctypes.data,w.ctypes.data)
            assert np.isfinite(w).all() and min(w)>=0
            # SMATRIX includes the initial average and the full factorial.
            # The least energetic final photon labels an equivalent sector.
            pref=photons*389379660*log(high/low)/(4*energy*pin*16*pi**3)
            x.append(pref*np.sum(w*(r/M*k**2)[ok])/len(u))
        samples.append([x[0],sum(x)])
        np.savetxt(work/(name+'.hard'),samples,header='hard_1e-4_pb hard_1e-5_pb')
        if j==0 or j+1==rep:
            print(name,j+1,np.mean(samples,axis=0),np.std(samples,axis=0)/sqrt(len(samples)),flush=True)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory',type=Path)
    parser.add_argument('process',choices=names)
    parser.add_argument('--power',type=int,default=15)
    parser.add_argument('--replicas',type=int,default=10)
    args=parser.parse_args()
    integrate(args.process,args.directory.resolve(),args.power,args.replicas)
