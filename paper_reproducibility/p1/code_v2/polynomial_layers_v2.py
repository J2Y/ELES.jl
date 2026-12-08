"""Positive Bernstein polynomial layers evaluated by the manuscript recurrence."""
from dns_examples_v2 import *
from numpy.polynomial import Polynomial
from math import comb

class PolynomialLayers(LayerSolution):
    def __init__(self,edges,values,degree,gamma,bottom,top,order=40,refinement=1):
        self.gamma=gamma;self.original_edges=np.asarray(edges);self.values=np.asarray(values);self.degree=degree
        # Bernstein coefficients are positive, hence K is positive throughout.
        controls=np.asarray(values).reshape(-1,1) if degree==0 else np.array([values[j*degree:j*degree+degree+1] for j in range(len(edges)-1)])
        polys=[];computational=[edges[0]];coeffs=[]
        for j,b in enumerate(controls):
            p=Polynomial([0.])
            for i,bi in enumerate(b):p+=bi*comb(degree,i)*Polynomial([0,1])**i*Polynomial([1,-1])**(degree-i)
            polys.append(p)
            # Exact re-expression on smaller intervals, adding no free parameters.
            count=max(4,4*int(np.ceil(np.log(max(b)/min(b))/np.log(2))) if max(b)>min(b) else 4)
            count*=refinement
            sub=np.linspace(edges[j],edges[j+1],count+1)
            for a,z in zip(sub[:-1],sub[1:]):
                mid=(a+z)/2;half=(z-a)/2
                pp=p(Polynomial([(mid-edges[j])/(edges[j+1]-edges[j]),half/(edges[j+1]-edges[j])]))
                coeffs.append(np.pad(pp.coef,(0,degree+1-len(pp.coef))))
            computational.extend(sub[1:])
        self.polys=polys;self.edges=np.array(computational);self.mid=(self.edges[:-1]+self.edges[1:])/2;self.half=np.diff(self.edges)/2
        self.kpower=np.array(coeffs);self.k0=self.kpower[:,0]
        N=len(self.k0);c=np.zeros((N,order+1,2),complex);c[:,0,0]=1;c[:,1,1]=1
        for n in range(order-1):
            rhs=gamma*self.half[:,None]**2*c[:,n]
            for i in range(1,min(degree,n+1)+1):rhs-=(n+1)*(n-i+2)*self.kpower[:,i,None]*c[:,n-i+2]
            c[:,n+2]=rhs/(self.k0[:,None]*(n+1)*(n+2))
        self.c=c;self.order=order
        self.tail=float(np.max(abs(c[:,-2:,:])/np.maximum(np.max(abs(c),axis=1)[:,None,:],1e-300)))
        if self.tail>1e-12:
            assert refinement<64, 'Taylor convergence requires further investigation'
            self.__init__(edges,values,degree,gamma,bottom,top,order=order,refinement=2*refinement)
            return
        left=self._basis(np.arange(N),-np.ones(N));right=self._basis(np.arange(N),np.ones(N))
        kl=self.kpower@((-1.)**np.arange(degree+1));kr=np.sum(self.kpower,axis=1)
        M=np.zeros((2*N,2*N),complex);rhs=np.zeros(2*N,complex);M[0,:2]=left[0,:2];rhs[0]=bottom
        for k in range(N-1):
            M[2*k+1,2*k:2*k+2]=right[k,:2];M[2*k+1,2*k+2:2*k+4]=-left[k+1,:2]
            M[2*k+2,2*k:2*k+2]=kr[k]*right[k,2:];M[2*k+2,2*k+2:2*k+4]=-kl[k+1]*left[k+1,2:]
        M[-1,-2:]=right[-1,:2];rhs[-1]=top
        self.coef=solve(M,rhs,check_finite=False).reshape(N,2)
        self.jump_value=float(np.max(abs(np.sum(right[:-1,:2]*self.coef[:-1],axis=1)-np.sum(left[1:,:2]*self.coef[1:],axis=1)))) if N>1 else 0.
        self.jump_flux=float(np.max(abs(kr[:-1]*np.sum(right[:-1,2:]*self.coef[:-1],axis=1)-kl[1:]*np.sum(left[1:,2:]*self.coef[1:],axis=1)))) if N>1 else 0.
    def at(self,x):
        x=np.asarray(x);k=np.clip(np.searchsorted(self.edges,x,side='right')-1,0,len(self.k0)-1);t=(x-self.mid[k])/self.half[k];b=self._basis(k,t)
        kval=np.sum(self.kpower[k]*t[:,None]**np.arange(self.degree+1),axis=1)
        return np.sum(b[:,:2]*self.coef[k],axis=1),kval*np.sum(b[:,2:]*self.coef[k],axis=1)
    def viscosity(self,x):
        x=np.asarray(x);j=np.clip(np.searchsorted(self.original_edges,x,side='right')-1,0,len(self.polys)-1)
        return np.array([self.polys[k]((z-self.original_edges[k])/(self.original_edges[k+1]-self.original_edges[k])) for z,k in zip(x,j)])
    def independent(self,x):
        # Independent adaptive BVP integration, with flux as a state variable.
        from scipy.integrate import solve_bvp
        xx=np.unique(np.r_[np.linspace(self.original_edges[0],self.original_edges[-1],300),self.original_edges])
        bot=self.at(xx[:1])[0][0];top=self.at(xx[-1:])[0][0]
        def fun(z,y):
            kval=self.viscosity(z);w=y[0]+1j*y[1];q=y[2]+1j*y[3]
            dw=q/kval;dq=self.gamma*w
            return np.array([dw.real,dw.imag,dq.real,dq.imag])
        def bc(a,b):return np.array([a[0]-bot.real,a[1]-bot.imag,b[0]-top.real,b[1]-top.imag])
        y=np.zeros((4,len(xx)));y[0]=np.linspace(bot.real,top.real,len(xx));y[1]=np.linspace(bot.imag,top.imag,len(xx))
        if self.degree==0:
            # Integrate each constant layer independently to handle K jumps.
            F=[np.eye(2,dtype=complex)]
            for a,b,kval in zip(self.original_edges[:-1],self.original_edges[1:],self.values):
                funlayer=lambda z,y: (np.array([[0,1/kval],[self.gamma,0]])@y.reshape(2,2)).ravel()
                integ=solve_ivp(funlayer,(a,b),F[-1].ravel(),method='DOP853',rtol=1e-11,atol=1e-13,dense_output=True)
                F.append(integ.y[:,-1].reshape(2,2))
            initial=np.array([bot,(top-F[-1][0,0]*bot)/F[-1][0,1]])
            answer=[]
            for z in x:
                j=np.clip(np.searchsorted(self.original_edges,z,side='right')-1,0,len(self.values)-1)
                kval=self.values[j]
                integ=solve_ivp(lambda zz,yy:np.array([yy[1]/kval,self.gamma*yy[0]]),(self.original_edges[j],z),F[j]@initial,method='DOP853',rtol=1e-11,atol=1e-13)
                answer.append(integ.y[0,-1])
            return np.array(answer)
        sol=solve_bvp(fun,bc,xx,y,tol=1e-9,max_nodes=15000)
        assert sol.success,sol.message
        z=sol.sol(x);return z[0]+1j*z[1]
