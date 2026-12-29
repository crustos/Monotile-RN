/* hinge.c -- model_v1, stage S5a.  n sheets of an Lx x Ly x Lz torus of directors with the law of S3 (cost J for two
   neighbours along axis a that are equal and not a).  The y links from y = Ly-1 to y = 0 at x < r go from sheet s to s+1.
   At x = r they have weight (1-lam) straight and lam crossed.  Heat bath.
   usage: hinge n Lx Ly Lz J r lam therm sweeps seed state(-1: random; 3a+b: even blocks a, odd blocks b)
   stdout: mean of (E_crossed - E_straight) of the column x = r, per unit length and in units of J; its error (20 blocks);
           mean energy per block; mean |staggered order| of sheet 0, and the length of its mean; then for
           every sheet the mean staggered order (re, im) over the run;
           then the column mean and the number of measurements while all sheets have their angle in one 60 degree sector,
           for the sectors centred on 30, 90, 150 (mod 180)                                                                                                   */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
static uint64_t s[4];
static inline uint64_t rl(uint64_t x,int k){return (x<<k)|(x>>(64-k));}
static inline uint64_t nx(void){uint64_t r=rl(s[1]*5,7)*9,t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rl(s[3],45);return r;}
int main(int c,char**v){(void)c;int n=atoi(v[1]),X=atoi(v[2]),Y=atoi(v[3]),Z=atoi(v[4]);double J=atof(v[5]);int r=atoi(v[6]);double lam=atof(v[7]);
  long th=atol(v[8]),sw=atol(v[9]);s[0]=atol(v[10])*7919+1;s[1]=0x9E3779B97F4A7C15ull;s[2]=0xBF58476D1CE4E5B9ull;s[3]=0x94D049BB133111EBull;for(int i=0;i<99;i++)nx();
  int st=atoi(v[11]);long S=(long)X*Y*Z,V=S*n;unsigned char*t=malloc(V);
  static uint32_t P0[343],P1[343];
  for(int a=0;a<7;a++)for(int b=0;b<7;b++)for(int d=0;d<7;d++){double x=exp(-J*a),y=exp(-J*b),z=exp(-J*d),q=x+y+z;P0[a*49+b*7+d]=(uint32_t)(x/q*4294967295.);P1[a*49+b*7+d]=(uint32_t)((x+y)/q*4294967295.);}
  int W[3][3]={{0,7,1},{49,0,1},{49,7,0}};
#define I(k,x,y,z) ((((long)(k)*X+(x))*Y+(y))*Z+(z))
  for(int k=0;k<n;k++)for(int x=0;x<X;x++)for(int y=0;y<Y;y++)for(int z=0;z<Z;z++)t[I(k,x,y,z)]=st<0?nx()%3:((x+y+z)&1?st%3:st/3);
  double cs[3]={0};long cn[3]={0};double bl[20]={0},tot=0,en=0,od=0,mr=0,mi=0;long ne=0;double fr[16]={0},fi[16]={0};
  for(long m=-th;m<sw;m++){
    if(st>=0&&m==-th/2)for(int k=1;k<n;k++)for(long i=0;i<S;i++)t[k*S+i]=t[i];   /* ordered starts: all sheets in one state */
    for(int p=0;p<2;p++)for(int k=0;k<n;k++)for(int x=0;x<X;x++){int xu=x+1==X?0:x+1,xd=x?x-1:X-1;for(int y=0;y<Y;y++){
      int ku=k,kd=k,yu=y+1,yd=y-1;if(yu==Y){yu=0;if(x<r)ku=(k+1)%n;}if(yd<0){yd=Y-1;if(x<r)kd=(k+n-1)%n;}
      int mix=(x==r)&&(y==0||y==Y-1);
      unsigned char*q=t+I(k,x,y,0),*a=t+I(k,xu,y,0),*b=t+I(k,xd,y,0),*u=t+I(ku,x,yu,0),*d=t+I(kd,x,yd,0);
      if(!mix)for(int z=(x+y+p)&1;z<Z;z+=2){int zu=z+1==Z?0:z+1,zd=z?z-1:Z-1;
        int w=W[0][a[z]]+W[0][b[z]]+W[1][u[z]]+W[1][d[z]]+W[2][q[zu]]+W[2][q[zd]];uint32_t R=nx()>>32;q[z]=(R>=P0[w])+(R>=P1[w]);}
      else{unsigned char*uc=y==Y-1?t+I((k+1)%n,x,0,0):NULL,*dc=y==0?t+I((k+n-1)%n,x,Y-1,0):NULL;
        for(int z=(x+y+p)&1;z<Z;z+=2){int zu=z+1==Z?0:z+1,zd=z?z-1:Z-1;double e[3]={0,0,0};
          if(a[z]!=0)e[a[z]]+=1;if(b[z]!=0)e[b[z]]+=1;if(q[zu]!=2)e[q[zu]]+=1;if(q[zd]!=2)e[q[zd]]+=1;
          double wu=uc?1-lam:1,wd=dc?1-lam:1;if(u[z]!=1)e[u[z]]+=wu;if(d[z]!=1)e[d[z]]+=wd;
          if(uc&&uc[z]!=1)e[uc[z]]+=lam;if(dc&&dc[z]!=1)e[dc[z]]+=lam;
          double g0=exp(-J*e[0]),g1=exp(-J*e[1]),g2=exp(-J*e[2]);double R=(nx()>>11)*0x1.0p-53*(g0+g1+g2);q[z]=(R>=g0)+(R>=g0+g1);}}}}
    if(m>=0){long D=0;for(int k=0;k<n;k++){unsigned char*q=t+I(k,r,Y-1,0),*u=t+I(k,r,0,0),*uc=t+I((k+1)%n,r,0,0);for(int z=0;z<Z;z++)D+=(q[z]==uc[z]&&q[z]!=1)-(q[z]==u[z]&&q[z]!=1);}
      double d=(double)D/Z;tot+=d;bl[m*20/sw]+=d;
      if(st>=0&&m%5==0){int sec=-1;for(int k=0;k<n;k++){double a=0,b=0;long h[3]={0};for(long i=0,x=0;x<X;x++)for(int y=0;y<Y;y++)for(int z=0;z<Z;z++,i++)h[t[k*S+i]]+=(x+y+z)&1?-1:1;
          for(int q=0;q<3;q++){a+=h[q]*cos(2*M_PI*q/3);b+=h[q]*sin(2*M_PI*q/3);}
          int g=(int)floor((atan2(b,a)+2*M_PI)/(M_PI/3))%6;if(k==0)sec=g;else if(sec!=g)sec=-1;}
        if(sec>=0){cs[sec%3]+=d;cn[sec%3]++;}}
      if(m%50==0){long E=0;double re=0,im=0;for(int x=0;x<X;x++)for(int y=0;y<Y-1;y++)for(int z=0;z<Z;z++){int q=t[I(0,x,y,z)],g=(x+y+z)&1?-1:1;E+=(q==t[I(0,(x+1)%X,y,z)]&&q!=0)+(q==t[I(0,x,y+1,z)]&&q!=1)+(q==t[I(0,x,y,(z+1)%Z)]&&q!=2);re+=g*cos(2*M_PI*q/3);im+=g*sin(2*M_PI*q/3);}
        en+=(double)E/(X*(Y-1.)*Z);od+=sqrt(re*re+im*im)/(X*(Y-1.)*Z);mr+=re/(X*(Y-1.)*Z);mi+=im/(X*(Y-1.)*Z);ne++;
        for(int k=0;k<n;k++)for(int x=0;x<X;x++)for(int y=0;y<Y;y++)for(int z=0;z<Z;z++){int q=t[I(k,x,y,z)],g=(x+y+z)&1?-1:1;fr[k]+=g*cos(2*M_PI*q/3)/S;fi[k]+=g*sin(2*M_PI*q/3)/S;}}}}
  tot/=sw;double er=0;for(int k=0;k<20;k++){double z=bl[k]/(sw/20.)-tot;er+=z*z;}er=sqrt(er/380);
  printf("%.8f %.8f %.6f %.6f %.6f",tot,er,en/ne,od/ne,sqrt(mr*mr+mi*mi)/ne);for(int k=0;k<n;k++)printf(" %.5f %.5f",fr[k]/ne,fi[k]/ne);for(int k=0;k<3;k++)printf(" %.8f %ld",cn[k]?cs[k]/cn[k]:0.,cn[k]);printf("\n");return 0;}
