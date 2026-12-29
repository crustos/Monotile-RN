/* director.c -- model_v1, stage S3d.  Directors t in {0,1,2} on a periodic L^3 lattice (L even), cost 1 for two neighbours
   along axis a that are equal and, in mode 0 (the law), not equal to a; mode 1: any equal pair (Potts antiferromagnet).
   Heat bath.  Staggered order phi = (1/V) sum (-1)^x exp(2 pi i t/3).
   usage: director mode L J therm meas every seed ordered     stdout: one line per measurement:
   E/V  phi_re phi_im  then for each axis a, at the smallest wave vector along a (added to the staggered one):
   |A|^2/V, |B|^2/V with A the component of phi along state a (cosine), B across it (sine)                            */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
static uint64_t s[4];
static inline uint64_t rl(uint64_t x,int k){return (x<<k)|(x>>(64-k));}
static inline uint64_t nx(void){uint64_t r=rl(s[1]*5,7)*9,t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rl(s[3],45);return r;}
int main(int c,char**v){int mode=atoi(v[1]),L=atoi(v[2]);double J=atof(v[3]);long th=atol(v[4]),me=atol(v[5]);int ev=atoi(v[6]);
  s[0]=atol(v[7])*7919+1;s[1]=0x9E3779B97F4A7C15ull;s[2]=0xBF58476D1CE4E5B9ull;s[3]=0x94D049BB133111EBull;for(int i=0;i<99;i++)nx();
  int ord=atoi(v[8]);int V=L*L*L;unsigned char*t=malloc(V);
  /* table over the counts: along axis a the two neighbours; n0 = cost of state 0,1,2 each 0..6 (law: 0..4) */
  static uint32_t P0[343],P1[343];
  for(int a=0;a<7;a++)for(int b=0;b<7;b++)for(int d=0;d<7;d++){double x=exp(-J*a),y=exp(-J*b),z=exp(-J*d),q=x+y+z;P0[a*49+b*7+d]=(uint32_t)(x/q*4294967295.);P1[a*49+b*7+d]=(uint32_t)((x+y)/q*4294967295.);}
  static int W[3][3];int pw[3]={49,7,1};for(int a=0;a<3;a++)for(int k=0;k<3;k++)W[a][k]=(mode==0&&a==k)?0:pw[k];
  for(int i=0;i<V;i++){int x=i/(L*L),y=i/L%L,z=i%L;t[i]=ord?(((x+y+z)&1)?1+(nx()>>63):0):nx()%3;}
  double cs[3],sn[3];for(int k=0;k<3;k++){cs[k]=cos(2*M_PI*k/3);sn[k]=sin(2*M_PI*k/3);}
  double*ck=malloc(L*8),*sk=malloc(L*8);for(int i=0;i<L;i++){ck[i]=cos(2*M_PI*i/L);sk[i]=sin(2*M_PI*i/L);}
  int (*H)[3][3]=malloc(L*sizeof(*H));
  for(long m=-th;m<me*ev;m++){
    for(int p=0;p<2;p++)for(int x=0;x<L;x++){int xu=(x+1==L?0:x+1)*L*L,xd=(x?x-1:L-1)*L*L,x0=x*L*L;for(int y=0;y<L;y++){int yu=(y+1==L?0:y+1)*L,yd=(y?y-1:L-1)*L,y0=y*L;
      for(int z=(x+y+p)&1;z<L;z+=2){int zu=z+1==L?0:z+1,zd=z?z-1:L-1;
        int k=W[0][t[xu+y0+z]]+W[0][t[xd+y0+z]]+W[1][t[x0+yu+z]]+W[1][t[x0+yd+z]]+W[2][t[x0+y0+zu]]+W[2][t[x0+y0+zd]];
        uint32_t r=nx()>>32;t[x0+y0+z]=(r>=P0[k])+(r>=P1[k]);}}}
    if(m>=0&&m%ev==ev-1){long E=0;int h[3][3];(void)h;
      /* staggered histograms of the states by plane, for each axis */
      double re=0,im=0;double out[6];
      for(int a=0;a<3;a++){for(int i=0;i<L;i++)for(int k=0;k<3;k++)H[i][a][k]=0;}
      for(int x=0,i=0;x<L;x++)for(int y=0;y<L;y++)for(int z=0;z<L;z++,i++){int g=((x+y+z)&1)?-1:1,q=t[i];H[x][0][q]+=g;H[y][1][q]+=g;H[z][2][q]+=g;
        int A=t[(x+1==L?0:x+1)*L*L+y*L+z],B=t[x*L*L+(y+1==L?0:y+1)*L+z],C=t[x*L*L+y*L+(z+1==L?0:z+1)];
        E+=(q==A&&(mode||q!=0))+(q==B&&(mode||q!=1))+(q==C&&(mode||q!=2));}
      for(int i=0;i<L;i++)for(int k=0;k<3;k++){re+=H[i][0][k]*cs[k];im+=H[i][0][k]*sn[k];}
      for(int a=0;a<3;a++){double Ac=0,As=0,Bc=0,Bs=0;for(int i=0;i<L;i++)for(int k=0;k<3;k++){int d=(k-a+3)%3;Ac+=H[i][a][k]*cs[d]*ck[i];As+=H[i][a][k]*cs[d]*sk[i];Bc+=H[i][a][k]*sn[d]*ck[i];Bs+=H[i][a][k]*sn[d]*sk[i];}
        out[2*a]=(Ac*Ac+As*As)/V;out[2*a+1]=(Bc*Bc+Bs*Bs)/V;}
      printf("%.6f %.6f %.6f %.5f %.5f %.5f %.5f %.5f %.5f\n",(double)E/V,re/V,im/V,out[0],out[1],out[2],out[3],out[4],out[5]);}}
  return 0;}
