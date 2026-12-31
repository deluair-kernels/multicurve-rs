// Same layout, warmup, f64 arithmetic and padding as the Rust batch kernel.
#include <math.h>
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

enum { W=128, N=30 };
typedef double Panel[N][W];
typedef struct { Panel discount, risk; } Strip;

static void kernel(const Panel q, Strip *restrict out) {
    double roots[N+1][W], ann[W]={0}, da[W]={0}, dy[W];
    for(int j=0;j<W;j++) roots[0][j]=1;
    for(int i=0;i<N;i++){
        for(int j=0;j<W;j++){
            double c=q[i][j], p=roots[i][j], b=0.5*c*p;
            double v=fma(-c,ann[j],1);
            double rad=sqrt(fma(1+c,v,b*b));
            double y=v>0 ? v/(rad+b) : NAN;
            ann[j]=fma(y,p+y,ann[j]);
            out->discount[i][j]=y*y;
            out->risk[i][j]=ann[j];
            roots[i+1][j]=y;
        }
    }
    for(int j=0;j<W;j++) dy[j]=2*roots[N][j];
    for(int i=N-1;i>=0;i--){
        for(int j=0;j<W;j++){
            double y=roots[i+1][j], c=q[i][j], slope=2*y+roots[i][j];
            double adj=fma(da[j],slope,dy[j])/fma(c,slope,2*y);
            out->risk[i][j]*=-0.5*adj;
            da[j]=fma(-c,adj,da[j]);
            dy[j]=y*da[j];
        }
    }
}


static pthread_mutex_t mutex=PTHREAD_MUTEX_INITIALIZER;
static pthread_cond_t gate=PTHREAD_COND_INITIALIZER;
static int batch, workers, arrived, generation;
static void barrier(void){
    pthread_mutex_lock(&mutex);
    int phase=generation;
    if(++arrived==workers){
        arrived=0;
        generation++;
        pthread_cond_broadcast(&gate);
    } else while(phase==generation) pthread_cond_wait(&gate,&mutex);
    pthread_mutex_unlock(&mutex);
}
static long long now(void) {
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC,&t);
    return t.tv_sec*1000000000LL+t.tv_nsec;
}
typedef struct {
    Panel *q;
    Strip *out;
    int first, end, runs;
    long long *starts, *ends;
} Job;
static void *run(void *arg){
    Job *job=arg;
    for(int r=0;r<=job->runs;r++){
        barrier();
        job->starts[r]=now();
        for(int j=0;j<batch;j++){
        for(int k=job->first;k<job->end;k++) kernel(job->q[k],&job->out[k]);
        __asm__ volatile("" : : "r"(job->out) : "memory");
        }
        job->ends[r]=now();
    }
    return NULL;
}

int main(int argc,char **argv) {
    if(argc!=7) return 1;
    int n=atoi(argv[1]), runs=atoi(argv[2]);
    if(n<1 || n>1000000 || runs<1) return 1;
    int count=(n+W-1)/W;
    Panel *q=calloc(count,sizeof(Panel));
    Strip *out=calloc(count,sizeof(Strip));
    FILE *input=fopen(argv[3],"rb");
    if(!q || !out || !input) return 1;
    for(int k=0;k<n;k++) for(int i=0;i<N;i++)
        if(fread(&q[k/W][i][k%W],sizeof(double),1,input)!=1) return 1;
    fclose(input);
    batch=atoi(argv[6]);
    if(batch<1 || batch>1000) return 1;
    workers=atoi(argv[5]);
    if(workers<1 || workers>64 || workers>count || runs>10000) return 1;
    pthread_t ids[64];
    Job jobs[64];
    for(int k=0;k<workers;k++){
        jobs[k]=(Job){q,out,count*k/workers,count*(k+1)/workers,runs,
                      calloc(runs+1,sizeof(long long)),calloc(runs+1,sizeof(long long))};
        if(!jobs[k].starts || !jobs[k].ends || pthread_create(&ids[k],NULL,run,&jobs[k])) return 1;
    }
    for(int k=0;k<workers;k++) if(pthread_join(ids[k],NULL)) return 1;
    for(int r=1;r<=runs;r++){
        long long a=INT64_MAX,b=0;
        for(int k=0;k<workers;k++){
            if(jobs[k].starts[r]<a) a=jobs[k].starts[r];
            if(jobs[k].ends[r]>b) b=jobs[k].ends[r];
        }
        printf("%lld\n",b-a);
    }
    for(int k=0;k<workers;k++){
        free(jobs[k].starts);
        free(jobs[k].ends);
    }
    FILE *output=fopen(argv[4],"wb");
    if(!output) return 1;
    for(int k=0;k<n;k++) for(int i=0;i<2*N;i++){
        double x=(i<N?out[k/W].discount:out[k/W].risk)[i%N][k%W];
        if(fwrite(&x,sizeof(double),1,output)!=1) return 1;
    }
    free(q);
    free(out);
    return fclose(output)!=0;
}
