"""Wall-resolved scalar Ekman experimental family. All outputs are conditional.

k = epsilon + A x exp(-1.4 x) D(x,A)^2 exp(sum a_n sin(n pi x/4)),
D=1-exp(-x/x_v), x_v = Aplus nu kappa / (A K_r).
Given dimensionless q(0), self-consistency requires A=κδ/Kr sqrt(Kr G/δ |q(0)|).
"""
import ctypes, os
from pathlib import Path
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import numpy as np
from scipy.optimize import brentq
from numpy.polynomial.legendre import leggauss

HERE=Path(__file__).resolve().parent
LIB=ctypes.CDLL(str(HERE/'forward.so'))
P=ctypes.POINTER(ctypes.c_double)
LIB.solve_profile.argtypes=[P,P,ctypes.c_int,P,ctypes.c_int,P]
NU=1.5e-5; KR=5.; G=10.; F=1e-4; KAPPA=.4; APLUS=17.406894230421; L=4.
DELTA=np.sqrt(2*KR/F); EPS=NU/KR; FREQ=np.arange(1.,7.)*np.pi/L
SCALE=KR*G/DELTA


def mesh(level=1):
    return np.unique(np.r_[0.,np.geomspace(1e-9,.2,200*level),np.linspace(.2,4.,200*level+1)])

def profile(x,A,a,derivative=False):
    x=np.asarray(x,dtype=float); a=np.asarray(a,dtype=float)
    xv=APLUS*NU*KAPPA/(A*KR)
    d=-np.expm1(-x/xv)
    ex=np.exp(-x/xv)
    amp=np.exp(np.sin(np.outer(x,FREQ))@a)
    g=A*x*np.exp(-1.4*x)*d*d
    k=EPS+g*amp
    if not derivative:return k
    gp=A*np.exp(-1.4*x)*((1-1.4*x)*d*d+2*x*d*ex/xv)
    grad=amp*(gp+g*(np.cos(np.outer(x,FREQ))@(a*FREQ)))
    return k,grad

def forward(A,a,grid=None,xs=(0.,.5,.75,1.,1.5,2.,4.)):
    if grid is None:grid=mesh()
    grid=np.ascontiguousarray(grid,dtype='float64')
    xs=np.ascontiguousarray(xs,dtype='float64')
    k=np.ascontiguousarray(profile(grid,A,a),dtype='float64')
    assert np.all(np.diff(grid)>0) and np.all(np.diff(xs)>=0) and np.min(k)>0
    o=np.empty((len(xs),4),dtype='float64')
    LIB.solve_profile(grid.ctypes.data_as(P),k.ctypes.data_as(P),len(grid)-1,xs.ctypes.data_as(P),len(xs),o.ctypes.data_as(P))
    return o[:,0]+1j*o[:,1],o[:,2]+1j*o[:,3]

def consistent_residual(A,q):
    return A-KAPPA*DELTA/KR*np.sqrt(SCALE*abs(q))

def consistent_A(a,grid=None):
    grid=mesh() if grid is None else grid
    return brentq(lambda A:consistent_residual(A,forward(A,a,grid,xs=(0.,))[1][0]),.05,30.,xtol=1e-10)

class Experiment:
    def __init__(self,level=1,heights=(.5,1.,1.5,2.),tol=.01):
        self.grid=mesh(level);self.heights=np.asarray(heights);self.tol=tol
        self.nx=np.linspace(0.,L,1601);self.freq=FREQ
        self.A0=consistent_A(np.zeros(6),self.grid)
        self.k0=profile(self.nx,self.A0,np.zeros(6))
        x1,w1=leggauss(120);x2,w2=leggauss(240)
        self.xint=np.r_[.0005*(x1+1),.001+(L-.001)*.5*(x2+1)]
        self.wint=np.r_[.0005*w1,(L-.001)*.5*w2]
        self.k0int,self.dk0int=profile(self.xint,self.A0,np.zeros(6),True)
        self.xs=np.unique(np.r_[0.,self.heights,.75,1.5,4.]);self.xs.sort()
        self.w0,self.q0v=forward(self.A0,np.zeros(6),self.grid,self.xs)
        self.iw=np.searchsorted(self.xs,self.heights);self.ib=np.searchsorted(self.xs,[.75,1.5])
        self.q0=self.q0v[0];self.veer0=np.angle((self.w0[self.ib[1]]+1)*np.conj(self.w0[self.ib[0]]+1))
        self._key=None
    def evaluate(self,v):
        v=np.asarray(v);key=v.tobytes()
        if self._key!=key:
            A=v[0];a=v[1:];w,q=forward(A,a,self.grid,self.xs)
            k=profile(self.nx,A,a);ki,dki=profile(self.xint,A,a,True);diff=ki-self.k0int;diffd=dki-self.dk0int
            self._last={'w':w,'q':q,'k':k,'integral':np.dot(self.wint,diff),'l2':np.dot(self.wint,diff*diff),'h1':np.dot(self.wint,diffd*diffd),'wind_rms':np.sqrt(np.mean(np.abs(w[self.iw]-self.w0[self.iw])**2)), 'self':consistent_residual(A,q[0]),'veer':np.angle((w[self.ib[1]]+1)*np.conj(w[self.ib[0]]+1))}
            self._key=key
        return self._last
    def initial(self):return np.r_[self.A0,np.zeros(6)]
    def self_A(self,a):return consistent_A(a,self.grid)
