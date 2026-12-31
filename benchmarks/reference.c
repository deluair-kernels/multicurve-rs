// Independent specialized reference. Annual coupons, two curves, unit accrual.
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
enum { N = 6, M = 2*N };
static double q[M], x[M], inv[M][M];

static int fit(void) {
    for (int i=0;i<M;i++) x[i]=0.02*(1+i%N);
    for (int iter=0;iter<=80;iter++) {
        double a[M][2*M+1]={{0}}, err=0;
        for(int c=0;c<M;c+=N) {
            double den=0,num=0,dn[M]={0},dd[M]={0};
            for(int i=0;i<N;i++) {
                int r=c+i;
                double d=exp(-x[i]), g=expm1(x[r]-(i?x[r-1]:0));
                den+=d;
                num+=d*g;
                dd[i]-=d;
                dn[i]-=d*g;
                dn[r]+=d*(1+g);
                if(i) dn[r-1]-=d*(1+g);
                for(int k=0;k<M;k++) a[r][k]=(dn[k]-num/den*dd[k])/den;
                a[r][M]=q[r]-num/den;
                err=fmax(err,fabs(a[r][M]));
                a[r][M+1+r]=1;
            }
        }
        int last=err<=1e-12, cols=last?2*M+1:M+1;
        for(int k=0;k<M;k++){
            int pivot=k;
            for(int i=k+1;i<M;i++) if(fabs(a[i][k])>fabs(a[pivot][k])) pivot=i;
            if(fabs(a[pivot][k])<1e-15) return -1;
            for(int j=k;j<cols;j++){
                double v=a[k][j]; a[k][j]=a[pivot][j]; a[pivot][j]=v;
            }
            double v=a[k][k];
            for(int j=k;j<cols;j++) a[k][j]/=v;
            for(int i=0;i<M;i++) if(i!=k){
                double z=a[i][k];
                for(int j=k;j<cols;j++) a[i][j]-=z*a[k][j];
            }
        }
        if(last){
            for(int i=0;i<M;i++) for(int j=0;j<M;j++) inv[i][j]=a[i][M+1+j];
            return iter;
        }
        for(int i=0;i<M;i++) x[i]+=a[i][M];
    }
    return -1;
}
static double now(void){
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC,&t);
    return (double)t.tv_sec*1e9+t.tv_nsec;
}
int main(int argc,char **argv){
    if(argc!=M+2) return 1;
    int reps=atoi(argv[1]);
    for(int i=0;i<M;i++) q[i]=strtod(argv[i+2],NULL);
    if(reps<=0 || fit()<0) return 2;
    double t=now();
    int it=0;
    for(int i=0;i<reps;i++){
        it=fit();
        if(it<0) return 3;
        __asm__ volatile("" ::: "memory");
    }
    printf("{\"ns\":%.0f,\"iterations\":%d,\"parameters\":[",now()-t,it);
    for(int i=0;i<M;i++) printf("%s%.17g",i?",":"",x[i]);
    printf("],\"inverse\":[");
    for(int i=0;i<M;i++){
        printf("%s[",i?",":"");
        for(int j=0;j<M;j++) printf("%s%.17g",j?",":"",inv[i][j]);
        printf("]");
    }
    puts("]}");
    return 0;
}
