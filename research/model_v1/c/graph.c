/* graph.c -- model_v1, stage S5c.  Directors on any closed cube complex: cube i has 6 neighbours, reached across squares normal to its
   own axis nor[i][k]; the director q of cube i, carried into neighbour k, is perm[i][k][q].  Cost J for a square whose two directors
   agree and lie in it.  R copies, Metropolis-free heat bath one cube at a time in random order.
   stdin: n R J therm meas every seed, then per cube 6 times (neighbour, normal axis, p0, p1, p2)
   stdout per measurement: D per cube (mean of copies), then for the pairs of copies (0,1), (2,3), ..: |overlap|^2 summed over the four
   components of (1/n) sum v_a(copy) v_b(copy'), v(q) the unit vector at angle 120 q degrees in the cube's own axes; mean over pairs; share of
   cubes whose director is their own axis 2 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
static uint64_t s[4];
static inline uint64_t rl(uint64_t x,int k){return (x<<k)|(x>>(64-k));}
static inline uint64_t nx(void){uint64_t r=rl(s[1]*5,7)*9,t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rl(s[3],45);return r;}
int main(void){int n,R,ev;double J;long th,me,seed;if(scanf("%d %d %lf %ld %ld %d %ld",&n,&R,&J,&th,&me,&ev,&seed)!=7)return 1;
  s[0]=seed*7919+1;s[1]=0x9E3779B97F4A7C15ull;s[2]=0xBF58476D1CE4E5B9ull;s[3]=0x94D049BB133111EBull;for(int i=0;i<99;i++)nx();
  int*nb=malloc(n*6*sizeof(int));signed char*c=malloc(n*18); /* c[i][k][q']: the state of i that a neighbour in state q' forbids, or 3 */
  for(int i=0;i<n;i++)for(int k=0;k<6;k++){int j,a,p[3];if(scanf("%d %d %d %d %d",&j,&a,p,p+1,p+2)!=5)return 1;nb[i*6+k]=j;for(int q=0;q<3;q++)c[i*18+k*3+p[q]]=q==a?3:q;}
  unsigned char*t=malloc((long)n*R);for(long i=0;i<(long)n*R;i++)t[i]=nx()%3;
  double B[8];for(int k=0;k<8;k++)B[k]=exp(-J*k);double cs[3],sn[3];for(int q=0;q<3;q++){cs[q]=cos(2*M_PI*q/3);sn[q]=sin(2*M_PI*q/3);}
  for(long m=-th;m<me*ev;m++){for(int r=0;r<R;r++){unsigned char*u=t+(long)r*n;for(int h=0;h<n;h++){uint64_t w=nx();int i=(int)(((w>>32)*(uint64_t)n)>>32);int e[4]={0};
        for(int k=0;k<6;k++)e[c[i*18+k*3+u[nb[i*6+k]]]]++;double a=B[e[0]],b=B[e[1]],d=B[e[2]],x=(w&0xffffffffu)*0x1.0p-32*(a+b+d);u[i]=(x>=a)+(x>=a+b);}}
    if(m>=0&&m%ev==ev-1){double E=0,Q=0;for(int r=0;r<R;r++){unsigned char*u=t+(long)r*n;long z=0;for(int i=0;i<n;i++)for(int k=0;k<6;k++)z+=c[i*18+k*3+u[nb[i*6+k]]]==u[i];E+=z/2.;}
      for(int r=0;r+1<R;r+=2){unsigned char*u=t+(long)r*n,*v=u+n;long H[3][3]={{0}};for(int i=0;i<n;i++)H[u[i]][v[i]]++;double q[4]={0};
        for(int a=0;a<3;a++)for(int b=0;b<3;b++){q[0]+=H[a][b]*cs[a]*cs[b];q[1]+=H[a][b]*cs[a]*sn[b];q[2]+=H[a][b]*sn[a]*cs[b];q[3]+=H[a][b]*sn[a]*sn[b];}
        for(int k=0;k<4;k++)Q+=q[k]*q[k]/((double)n*n);}
      {double z=0;for(long i=0;i<(long)R*n;i++)z+=t[i]==2;printf("%.6f %.8f %.6f\n",E/R/n,Q/(R/2),z/R/n);}}}
  return 0;}
