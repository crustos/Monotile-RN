/* cover.c -- model_v1, stage S5b.  Directors on a two-sheet cover of an L^3 torus with a branching that moves: u[a][i] = 1 when
   the link from block i along axis a changes sheet.  Energy: J (equal neighbours, not equal to the axis) + mu[a] for every
   square normal to a with an odd number of changes (a unit of hinge along a).  Heat bath for directors and links.
   usage: cover L J mu0 mu1 mu2 therm meas every seed start   (start -1: random directors, no hinges; 3a+b: even blocks a, odd b)
   stdout per measurement: D per block (both sheets, per 2 L^3), staggered order re im (mean of both sheets),
   hinge units per square along 0, 1, 2; last line "#": mean of exp(-change of the weight) over proposed link flips (exactly 1) */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
static uint64_t s[4];
static inline uint64_t rl(uint64_t x,int k){return (x<<k)|(x>>(64-k));}
static inline uint64_t nx(void){uint64_t r=rl(s[1]*5,7)*9,t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rl(s[3],45);return r;}
int main(int c,char**v){(void)c;int L=atoi(v[1]);double J=atof(v[2]),mu[3]={atof(v[3]),atof(v[4]),atof(v[5])};long th=atol(v[6]),me=atol(v[7]);int ev=atoi(v[8]);
  s[0]=atol(v[9])*7919+1;s[1]=0x9E3779B97F4A7C15ull;s[2]=0xBF58476D1CE4E5B9ull;s[3]=0x94D049BB133111EBull;for(int i=0;i<99;i++)nx();
  int st=atoi(v[10]),V=L*L*L;unsigned char*t=malloc(2*V),*u[3],*par=malloc(V);int*up=malloc(3*V*sizeof(int)),*dn=malloc(3*V*sizeof(int));
  for(int a=0;a<3;a++)u[a]=calloc(V,1);
  int S[3]={L*L,L,1};
  for(int i=0;i<V;i++){int x[3]={i/(L*L),i/L%L,i%L};par[i]=(x[0]+x[1]+x[2])&1;for(int a=0;a<3;a++){up[3*i+a]=i+((x[a]+1)%L-x[a])*S[a];dn[3*i+a]=i+((x[a]+L-1)%L-x[a])*S[a];}
    for(int k=0;k<2;k++)t[k*V+i]=st<0?nx()%3:(par[i]?st%3:st/3);}
  static uint32_t P0[343],P1[343];
  for(int a=0;a<7;a++)for(int b=0;b<7;b++)for(int d=0;d<7;d++){double x=exp(-J*a),y=exp(-J*b),z=exp(-J*d),q=x+y+z;P0[a*49+b*7+d]=(uint32_t)(x/q*4294967295.);P1[a*49+b*7+d]=(uint32_t)((x+y)/q*4294967295.);}
  int W[3][3]={{0,7,1},{49,0,1},{49,7,0}};double id=0;long nid=0;
#define FL(i,b,d) (u[b][i]^u[d][up[3*(i)+(b)]]^u[b][up[3*(i)+(d)]]^u[d][i])
  for(long m=-th;m<me*ev;m++){
    for(int p=0;p<2;p++)for(int i=0;i<V;i++)if(par[i]==p)for(int k=0;k<2;k++){int w=0;
      for(int a=0;a<3;a++){int j=up[3*i+a],h=dn[3*i+a];w+=W[a][t[(k^u[a][i])*V+j]]+W[a][t[(k^u[a][h])*V+h]];}
      uint32_t R=nx()>>32;t[k*V+i]=(R>=P0[w])+(R>=P1[w]);}
    for(int a=0;a<3;a++)for(int i=0;i<V;i++){int j=up[3*i+a],x0=t[i],x1=t[V+i],y0=t[j],y1=t[V+j];
      int same=(x0==y0&&x0!=a)+(x1==y1&&x1!=a),cross=(x0==y1&&x0!=a)+(x1==y0&&x1!=a);
      double E1=J*(cross-same);int o=u[a][i];double g=0;       /* g: hinge weight of u = 1 minus u = 0 */
      for(int q=1;q<3;q++){int b=(a+q)%3,n=3-a-b;int f=FL(i,a,b)^o,h=dn[3*i+b],f2=FL(h,a,b)^o;g+=mu[n]*((f?-1:1)+(f2?-1:1));}
      double d=E1+g;                                           /* weight(1)/weight(0) = exp(-d) */
      if(m>=0){id+=exp(o?d:-d);nid++;}
      u[a][i]=((nx()>>11)*0x1.0p-53)*(1+exp(-d))>=1;}
    if(m>=0&&m%ev==ev-1){long E=0,h[3]={0},H[3]={0};for(int i=0;i<V;i++)for(int a=0;a<3;a++){int j=up[3*i+a];for(int k=0;k<2;k++){int q=t[k*V+i];E+=q==t[(k^u[a][i])*V+j]&&q!=a;}
        h[a]+=FL(i,(a+1)%3,(a+2)%3);}
      for(int k=0;k<2;k++)for(int i=0;i<V;i++)H[t[k*V+i]]+=par[i]?-1:1;
      double re=0,im=0;for(int q=0;q<3;q++){re+=H[q]*cos(2*M_PI*q/3);im+=H[q]*sin(2*M_PI*q/3);}
      printf("%.6f %.6f %.6f %.6f %.6f %.6f\n",E/(2.*V),re/(2.*V),im/(2.*V),(double)h[0]/V,(double)h[1]/V,(double)h[2]/V);}}
  printf("# %.6f\n",id/nid);return 0;}
