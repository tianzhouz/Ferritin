#include <string.h>
__declspec(dllexport) void apply(int w,int l,int r,int n,int *ix,int *pa,int *ja,double *a,int *pb,int *jb,double *b,double *x,double *y,double *tmp){
 for(int t=0;t<w;t++){
   memset(tmp,0,sizeof(double)*l*r);
   for(int k=0;k<n;k++){
     int i=ix[k]/r+t*l,j=ix[k]%r;
     for(int p=pa[i];p<pa[i+1];p++)tmp[ja[p]*r+j]+=a[p]*x[k];
   }
   for(int k=0;k<n;k++){
     int i=ix[k]/r,j=ix[k]%r+t*r;
     double s=0;
     for(int p=pb[j];p<pb[j+1];p++)s+=b[p]*tmp[i*r+jb[p]];
     y[k]+=s;
   }
 }
}
