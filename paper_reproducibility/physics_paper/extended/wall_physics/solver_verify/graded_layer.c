#include <complex.h>
#include <math.h>
#include <stdlib.h>

/* Transfer matrices for (k W')'=2 i W, affine k per layer.  The Taylor
   series is expanded about the left edge; callers must verify |delta k|/k_a
   is well below 1 and independently check convergence in series order. */
#define ORDER 48
static void one(double ka, double kb, double h, double t, double complex *p) {
    const double d=kb-ka;
    for (int col=0; col<2; col++) {
        double complex a[ORDER+1];
        a[0] = col == 0 ? 1.0 : 0.0;
        a[1] = col == 0 ? 0.0 : h/ka;
        for (int n=0; n<ORDER-1; n++)
            a[n+2]=(2.0*I*h*h*a[n]-d*(n+1)*(n+1)*a[n+1])/(ka*(n+1)*(n+2));
        double complex w=a[ORDER], v=ORDER*a[ORDER];
        for (int n=ORDER-1; n>=0; n--) {w=w*t+a[n]; if(n>=1) v=v*t+n*a[n];}
        p[col]=w; p[2+col]=(ka+d*t)*v/h;
    }
}
static void mul(double complex *a, const double complex *b) {
    double complex x0=a[0]*b[0]+a[1]*b[2], x1=a[0]*b[1]+a[1]*b[3];
    double complex x2=a[2]*b[0]+a[3]*b[2], x3=a[2]*b[1]+a[3]*b[3];
    a[0]=x0; a[1]=x1; a[2]=x2; a[3]=x3;
}
/* Output columns Re W, Im W, Re q, Im q at ordered requested x, and q(0).
   All nodes are explicit; no assumption of uniform grid. */
void solve_profile(const double *nodes, const double *k, int nl, const double *xs, int nx, double *out, double *qzero) {
    double complex P[4]={1.,0.,0.,1.}, T[4];
    for (int j=0; j<nl; j++) {one(k[j],k[j+1],nodes[j+1]-nodes[j],1.,T); mul(T,P); for(int a=0;a<4;a++)P[a]=T[a];}
    double complex q0=P[0]/P[1], w=-1., q=q0;
    qzero[0]=creal(q0); qzero[1]=cimag(q0);
    int idx=0;
    for (int j=0; j<nl; j++) {
        double l=nodes[j], h=nodes[j+1]-l;
        while (idx<nx && xs[idx] <= nodes[j+1]+1e-14) {
            double t=fmin(1.,fmax(0.,(xs[idx]-l)/h));
            one(k[j],k[j+1],h,t,T);
            double complex v=T[0]*w+T[1]*q, z=T[2]*w+T[3]*q;
            out[4*idx]=creal(v);out[4*idx+1]=cimag(v);out[4*idx+2]=creal(z);out[4*idx+3]=cimag(z);idx++;
        }
        one(k[j],k[j+1],h,1.,T);
        double complex v=T[0]*w+T[1]*q,z=T[2]*w+T[3]*q; w=v;q=z;
    }
}
