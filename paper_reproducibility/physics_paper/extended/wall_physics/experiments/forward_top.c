#include <complex.h>
#include <math.h>
#define ORDER 32
static void one(double ka,double kb,double h,double t,double complex *p) {
 double d=kb-ka;
 for(int col=0;col<2;col++){
  double complex a[ORDER+1];a[0]=col==0?1.:0.;a[1]=col==0?0.:h/ka;
  for(int n=0;n<ORDER-1;n++)
   a[n+2]=(2.0*I*h*h*a[n]-d*(n+1)*(n+1)*a[n+1])/(ka*(n+1)*(n+2));
  double complex w=a[ORDER],v=ORDER*a[ORDER];
  for(int n=ORDER-1;n>=0;n--){w=w*t+a[n];if(n>=1)v=v*t+n*a[n];}
  p[col]=w;p[2+col]=(ka+d*t)*v/h;
 }
}
static void mul(double complex *a,const double complex *b) {
 double complex z0=a[0]*b[0]+a[1]*b[2],z1=a[0]*b[1]+a[1]*b[3],z2=a[2]*b[0]+a[3]*b[2],z3=a[2]*b[1]+a[3]*b[3];
 a[0]=z0;a[1]=z1;a[2]=z2;a[3]=z3;
}
void solve_profile(const double *edges,const double *k,int layers,const double *xs,int n,double *out) {
 double complex P[4]={1.,0.,0.,1.},T[4];
 for(int j=0;j<layers;j++){one(k[j],k[j+1],edges[j+1]-edges[j],1.,T);mul(T,P);for(int a=0;a<4;a++)P[a]=T[a];}
 double complex w=-1.,q=P[2]/P[3];int idx=0;
 while(idx<n && xs[idx]<=0.){out[4*idx]=creal(w);out[4*idx+1]=cimag(w);out[4*idx+2]=creal(q);out[4*idx+3]=cimag(q);idx++;}
 for(int j=0;j<layers;j++){
  double l=edges[j],h=edges[j+1]-l,r=edges[j+1];
  while(idx<n&&xs[idx]<=r+1e-14){double t=fmin(1.,fmax(0.,(xs[idx]-l)/h));one(k[j],k[j+1],h,t,T);double complex v=T[0]*w+T[1]*q,z=T[2]*w+T[3]*q;out[4*idx]=creal(v);out[4*idx+1]=cimag(v);out[4*idx+2]=creal(z);out[4*idx+3]=cimag(z);idx++;}
  one(k[j],k[j+1],h,1.,T);double complex v=T[0]*w+T[1]*q,z=T[2]*w+T[3]*q;w=v;q=z;
 }
}
