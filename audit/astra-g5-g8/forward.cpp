// Independent forward integration of the star of 16 hidden oscillators. Inputs are fixed.
#include <complex>
#include <cmath>
using z=std::complex<double>;
extern "C" void settle(int npaths, int nstarts, int steps, const z* hidden0, const z* diag, const z* drive, const z* cross, z* outputs) {
 #pragma omp parallel for schedule(static)
 for (int p=0;p<npaths*nstarts;p++){
  const int idx=p/nstarts, trial=p%nstarts;
  const auto *c=cross+16*idx, *d=diag+17*idx, *u=drive+17*(idx*4+trial%4);
  z h[16]; const auto *v=hidden0+p*17;
  for(int j=0;j<16;j++)h[j]=v[j];
  z o=v[16];
  for(int t=0;t<steps;t++){
   z f=u[16];
   for(int j=0;j<16;j++){
    f+=h[j]*c[j];
    h[j]+=0.09*(u[j]+d[j]*h[j]+c[j]*o+(0.45-0.5*std::norm(h[j]))*h[j]);
   }
   o+=0.09*(f+d[16]*o+(0.45-0.5*std::norm(o))*o);
  }
  outputs[p]=o;
 }
}
// Recording version.
extern "C" void record(int npaths, int nstarts, int steps, const z* hidden0, const z* diag, const z* drive, const z* cross, z* outputs) {
 #pragma omp parallel for schedule(static)
 for (int p=0;p<npaths*nstarts;p++){
  const int idx=p/nstarts, trial=p%nstarts;
  const auto *c=cross+16*idx, *d=diag+17*idx, *u=drive+17*(idx*4+trial%4);
  z h[16]; const auto *v=hidden0+p*17;
  for(int j=0;j<16;j++)h[j]=v[j];
  z o=v[16];
  for(int t=0;t<steps;t++){
   z f=u[16];
   for(int j=0;j<16;j++){
    f+=h[j]*c[j];
    h[j]+=0.09*(u[j]+d[j]*h[j]+c[j]*o+(0.45-0.5*std::norm(h[j]))*h[j]);
   }
   o+=0.09*(f+d[16]*o+(0.45-0.5*std::norm(o))*o);
  }
  outputs[17*p+16]=o;for(int k=0;k<16;k++)outputs[17*p+k]=h[k];
 }
}
