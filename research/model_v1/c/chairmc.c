/* chairmc.c -- model_v1, stage S3b.  Chairs as sites of a periodic (2L)^N lattice, F frames each; along direction d the
   link from x to x+e_d is hard (inside a block) when x_d is even and costs 1 when its kind does not occur (across a
   face) when x_d is odd.  Moves are exact heat baths: N=4, a cycle of four chairs of a block (transfer matrices), and a turn of a whole block;
   N=3, a whole block (its list of markings).
   stdin: N F, then for d<N, parity<2, i<F, j<F the table in[], then ac[];  N=3: the number of markings and the list;
          the number of block turns and their action on the frames of both parities;
          then L, seed, the number of betas, therm, sweeps, every, start(0 = tile the first block marking, 1 = read), betas,
          and the start configuration (or one block's marking).
   stdout per beta: beta, <D>, <D^2>, then the configurations go to the file argv[1] (one byte per site).           */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
static uint64_t s[4];
static inline uint64_t rl(uint64_t x,int k){return (x<<k)|(x>>(64-k));}
static inline double rnd(void){uint64_t r=rl(s[1]*5,7)*9,t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rl(s[3],45);return (r>>11)*0x1.0p-53;}
static int N,F,L,n; static unsigned char in[4][2][12][12],ac[4][2][12][12];
static int *nb; static unsigned char *f,*par; static int *xc;
static int nfill; static unsigned char fill[64][8];
#define UP(i,d) nb[(i)*8+2*(d)]
#define DN(i,d) nb[(i)*8+2*(d)+1]
static long energy(void){long e=0;for(int i=0;i<n;i++)for(int d=0;d<N;d++)if(xc[i*4+d]&1){int j=UP(i,d);e+=!ac[d][par[i]][f[i]][f[j]];}
  else if(!in[d][par[i]][f[i]][f[UP(i,d)]]){fprintf(stderr,"hard constraint broken\n");exit(2);}return e;}
/* allowed as a table row: is (frame a at i, frame b at j) allowed for the link i-j in direction d, i the lower end */
static double boltz;
static void site_w(int i,int skip1,int skip2,double*w){for(int a=0;a<F;a++)w[a]=1;
  for(int d=0;d<N;d++){int odd=xc[i*4+d]&1; int u=UP(i,d),v=DN(i,d);
    int pi=par[i];
    /* inside link: up if even, down if odd */
    if(d!=skip1&&d!=skip2){ if(!odd){int b=f[u];for(int a=0;a<F;a++)if(!in[d][pi][a][b])w[a]=0;}
                            else{int b=f[v];for(int a=0;a<F;a++)if(!in[d][1-pi][b][a])w[a]=0;} }
    if(odd){int b=f[u];for(int a=0;a<F;a++)if(!ac[d][pi][a][b])w[a]*=boltz;}
    else{int b=f[v];for(int a=0;a<F;a++)if(!ac[d][1-pi][b][a])w[a]*=boltz;} } }
static int pick(double*w,int m){double t=0;for(int a=0;a<m;a++)t+=w[a];double r=rnd()*t;int last=-1;for(int a=0;a<m;a++){if(w[a]>0){last=a;r-=w[a];if(r<0)return a;}}return last;}
static inline int okin(int i,int d,int a,int b){return (xc[i*4+d]&1)?in[d][1-par[i]][b][a]:in[d][par[i]][a][b];}
static void cycle(int x,int d1,int d2){ /* x is even in d1 and d2 */
  int c[4]={x,UP(x,d1),0,UP(x,d2)};c[2]=UP(c[1],d2);int dir[4]={d1,d2,d1,d2};double w[4][12];
  for(int k=0;k<4;k++)site_w(c[k],d1,d2,w[k]);
  static double T[4][12][12];
  for(int k=0;k<4;k++)for(int a=0;a<F;a++)for(int b=0;b<F;b++)T[k][a][b]=okin(c[k],dir[k],a,b)?w[(k+1)&3][b]:0;
  /* right messages: R3[b][a0]=T3[b][a0]; R2=T2 R3; R1=T1 R2; total(a0)=sum_b T0[a0][b] R1[b][a0] */
  static double R2[12][12],R1[12][12];
  for(int a=0;a<F;a++)for(int z=0;z<F;z++){double t=0;for(int b=0;b<F;b++)t+=T[2][a][b]*T[3][b][z];R2[a][z]=t;}
  for(int a=0;a<F;a++)for(int z=0;z<F;z++){double t=0;for(int b=0;b<F;b++)t+=T[1][a][b]*R2[b][z];R1[a][z]=t;}
  double q[12];for(int z=0;z<F;z++){double t=0;for(int b=0;b<F;b++)t+=T[0][z][b]*R1[b][z];q[z]=t;}
  int z=pick(q,F);for(int b=0;b<F;b++)q[b]=T[0][z][b]*R1[b][z];int b1=pick(q,F);
  for(int b=0;b<F;b++)q[b]=T[1][b1][b]*R2[b][z];int b2=pick(q,F);
  for(int b=0;b<F;b++)q[b]=T[2][b2][b]*T[3][b][z];int b3=pick(q,F);
  f[c[0]]=z;f[c[1]]=b1;f[c[2]]=b2;f[c[3]]=b3;}
static void block3(int x){int c[8];for(int k=0;k<8;k++){int y=x;if(k&4)y=UP(y,0);if(k&2)y=UP(y,1);if(k&1)y=UP(y,2);c[k]=y;}
  double w[8][12],q[64];
  for(int k=0;k<8;k++){for(int a=0;a<F;a++)w[k][a]=1;int i=c[k];for(int d=0;d<N;d++){int pi=par[i];
     if(xc[i*4+d]&1){int b=f[UP(i,d)];for(int a=0;a<F;a++)if(!ac[d][pi][a][b])w[k][a]*=boltz;}
     else{int b=f[DN(i,d)];for(int a=0;a<F;a++)if(!ac[d][1-pi][b][a])w[k][a]*=boltz;}}}
  for(int m=0;m<nfill;m++){q[m]=1;for(int k=0;k<8;k++)q[m]*=w[k][fill[m][k]];}
  int m=pick(q,nfill);for(int k=0;k<8;k++)f[c[k]]=fill[m][k];}
static int nturn;static unsigned char turn[12][2][12];
/* N=4: multiply all frames of a block by the same even permutation of the world axes; keeps every inside contact */
static void turnblock(int x){int c[16],K=1<<N;for(int k=0;k<K;k++){int y=x;for(int d=0;d<N;d++)if(k>>d&1)y=UP(y,d);c[k]=y;}
  double q[12];for(int g=0;g<nturn;g++){int e=0;for(int k=0;k<K;k++){int i=c[k],a=turn[g][par[i]][f[i]];for(int d=0;d<N;d++){
     if(xc[i*4+d]&1)e+=!ac[d][par[i]][a][f[UP(i,d)]];else e+=!ac[d][1-par[i]][f[DN(i,d)]][a];}}q[g]=pow(boltz,e);}
  int g=pick(q,nturn);for(int k=0;k<K;k++)f[c[k]]=turn[g][par[c[k]]][f[c[k]]];}
static int ri(void){int v;if(scanf("%d",&v)!=1){fprintf(stderr,"input\n");exit(1);}return v;}
int main(int ac_,char**av){N=ri();F=ri();
  for(int d=0;d<N;d++)for(int p=0;p<2;p++)for(int i=0;i<F;i++)for(int j=0;j<F;j++)in[d][p][i][j]=ri();
  for(int d=0;d<N;d++)for(int p=0;p<2;p++)for(int i=0;i<F;i++)for(int j=0;j<F;j++)ac[d][p][i][j]=ri();
  nfill=ri();for(int m=0;m<nfill;m++)for(int k=0;k<8;k++)fill[m][k]=ri();
  nturn=ri();for(int g=0;g<nturn;g++)for(int p=0;p<2;p++)for(int a=0;a<F;a++)turn[g][p][a]=ri();
  L=ri();s[0]=ri();s[1]=0x9E3779B97F4A7C15ull;s[2]=0xBF58476D1CE4E5B9ull;s[3]=0x94D049BB133111EBull;for(int i=0;i<99;i++)rnd();
  int nbeta=ri(),therm=ri(),sweeps=ri(),every=ri();double be[256];for(int i=0;i<nbeta;i++)if(scanf("%lf",be+i)!=1)exit(1);
  int S=2*L;n=1;for(int d=0;d<N;d++)n*=S;nb=malloc(n*8*sizeof(int));f=malloc(n);par=malloc(n);xc=calloc(n*4,sizeof(int));
  for(int i=0;i<n;i++){int r=i,q=0;for(int d=N-1;d>=0;d--){xc[i*4+d]=r%S;q+=r%S;r/=S;}par[i]=q&1;
    int st=1;for(int d=N-1;d>=0;d--){int x=xc[i*4+d];UP(i,d)=i+((x+1)%S-x)*st;DN(i,d)=i+((x+S-1)%S-x)*st;st*=S;}}
  for(int i=0;i<n;i++)f[i]=ri();
  FILE*o=ac_>1?fopen(av[1],"wb"):NULL;energy();
  for(int b=0;b<nbeta;b++){boltz=exp(-be[b]);double m1=0,m2=0;long c=0;
    double bl[10]={0};
    for(int t=-therm;t<sweeps;t++){
      if(N==3){for(int k=0;k<n/8;k++){int x=(int)(rnd()*n);for(int d=0;d<3;d++)if(xc[x*4+d]&1)x=DN(x,d);block3(x);}}
      else for(int k=0;k<n/4;k++){int x=(int)(rnd()*n),d1=(int)(rnd()*4),d2=(int)(rnd()*3);if(d2>=d1)d2++;
        if(xc[x*4+d1]&1)x=DN(x,d1);if(xc[x*4+d2]&1)x=DN(x,d2);cycle(x,d1,d2);
        if(k%8==0){x=(int)(rnd()*n);for(int d=0;d<N;d++)if(xc[x*4+d]&1)x=DN(x,d);turnblock(x);}}
      if(t>=0){double e=energy();m1+=e;m2+=e*e;c++;bl[t*10L/sweeps]+=e;if(o&&every&&t%every==every-1)fwrite(f,1,n,o);}}
    m1/=c;m2/=c;double er=0;for(int k=0;k<10;k++){double z=bl[k]/(sweeps/10)-m1;er+=z*z;}er=sqrt(er/90);
    printf("%.6f %.8f %.8f %.8f\n",be[b],m1/n,(m2-m1*m1)/n,er/n);fflush(stdout);}
  return 0;}
