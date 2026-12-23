/* Lattice sums on SL(n)/SO(n), n = 2, 3, 5, by theta-function splitting, with analytic gradients.
   Metric (1/4) tr (M^-1 dM)^2, that is the action R - |d phi|^2.
   1. The R^4 coefficient in D = 7 at known points and at random points of the moduli space.
   2. The replacement of Theorem 5 in D = 8 (p = 2) and D = 7 (p = 3), c = 1.
   Compile: cc -O2 -o replacement replacement.c -lm   Run: ./replacement   (about one second) */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#define PI 3.14159265358979323846
#define GAM 0.57721566490153286061
#define Z3 1.20205690315959428540
#define NM 5
typedef double Mat[NM][NM];
static int bad=0;
static void ck(const char*s,double v,double w,double tol){ int ok=fabs(v-w)<=tol; if(!ok)bad++; printf("  %-66s %.8g (expected %.8g) %s\n",s,v,w,ok?"ok":"FAILED"); }
static void yes(const char*s,int ok){ if(!ok)bad++; printf("  %-66s %s\n",s,ok?"ok":"FAILED"); }
static unsigned long long sd=88172645463325252ULL;
static double U(void){ sd^=sd<<13; sd^=sd>>7; sd^=sd<<17; return (sd>>11)/9007199254740992.0; }

/* G(a,z) = int_1^inf t^(a-1) e^(-zt) dt for a a multiple of 1/2 */
static double E1(double z){ if(z<1.5){ double s=-GAM-log(z),t=1; for(int k=1;k<40;k++){ t*=-z/k; s-=t/k; } return s; }
  double c=0; for(int k=80;k>0;k--) c=k/(1+k/(z+c)); return exp(-z)/(z+c); }
static double G(double a,double z){ double e=exp(-z),g,b; int half=fabs(a-floor(a))>0.25;
  if(half){ b=0.5; g=sqrt(PI/z)*erfc(sqrt(z)); } else if(a>0.5){ b=1; g=e/z; } else { b=0; g=E1(z); }
  while(b<a-0.1){ g=(e+b*g)/z; b+=1; } while(b>a+0.1){ b-=1; g=(z*g-e)/b; } return g; }

/* LLL reduction of the rows of B */
static double dot(int n,const double*a,const double*b){ double s=0; for(int i=0;i<n;i++)s+=a[i]*b[i]; return s; }
static void gso(int n,Mat B,Mat S,Mat mu,double*q){ for(int i=0;i<n;i++){ memcpy(S[i],B[i],sizeof(double)*NM); for(int j=0;j<i;j++){ mu[i][j]=dot(n,B[i],S[j])/q[j]; for(int k=0;k<n;k++)S[i][k]-=mu[i][j]*S[j][k]; } q[i]=dot(n,S[i],S[i]); } }
static void lll(int n,Mat B){ Mat S,mu; double q[NM]; int k=1; while(k<n){ gso(n,B,S,mu,q); for(int j=k-1;j>=0;j--){ double r=rint(dot(n,B[k],S[j])/q[j]); if(r!=0)for(int i=0;i<n;i++)B[k][i]-=r*B[j][i]; } gso(n,B,S,mu,q);
  if(q[k]>=(0.9-mu[k][k-1]*mu[k][k-1])*q[k-1])k++; else { for(int i=0;i<n;i++){double t=B[k][i];B[k][i]=B[k-1][i];B[k-1][i]=t;} k=k>1?k-1:1; } } }
static void dual(int n,Mat B,Mat D){ double A[NM][2*NM]; for(int i=0;i<n;i++)for(int j=0;j<n;j++){A[i][j]=B[i][j];A[i][n+j]=i==j;}
  for(int c=0;c<n;c++){ int p=c; for(int i=c;i<n;i++)if(fabs(A[i][c])>fabs(A[p][c]))p=i; for(int j=0;j<2*n;j++){double t=A[c][j];A[c][j]=A[p][j];A[p][j]=t;} double f=A[c][c]; for(int j=0;j<2*n;j++)A[c][j]/=f; for(int i=0;i<n;i++)if(i!=c){f=A[i][c];for(int j=0;j<2*n;j++)A[i][j]-=f*A[c][j];} }
  for(int i=0;i<n;i++)for(int j=0;j<n;j++)D[i][j]=A[j][n+i]; }

/* sum over all vectors w != 0 with |w|^2 < QM, one of each pair +-w */
#define QM 9.0
typedef struct{ int n; double a,t0,sg; double f; Mat S; double q1; double (*B)[NM]; Mat st,mu; double q[NM]; } Acc;
static void leaf(Acc*A,const double*w){ int n=A->n; double Q=dot(n,w,w); if(Q<A->q1)A->q1=Q; double z=PI*Q; A->f+=2*pow(A->t0,A->a)*G(A->a,z*A->t0); double d=-2*PI*pow(A->t0,A->a+1)*G(A->a+1,z*A->t0)*A->sg; for(int i=0;i<n;i++)for(int j=0;j<n;j++)A->S[i][j]+=d*w[i]*w[j]; }
static void rec(Acc*A,int k,double left,const double*w,const double*c,int zero){ /* c[j]: coefficient of st[j] collected so far */
  if(k<0){ if(!zero)leaf(A,w); return; } double r=sqrt(left/A->q[k]); int lo=zero?0:(int)ceil(-r-c[k]),hi=(int)floor(r-c[k]);
  for(int m=lo;m<=hi;m++){ double x=m+c[k],l=left-x*x*A->q[k]; if(l<0)continue; double w2[NM],c2[NM]; for(int i=0;i<A->n;i++)w2[i]=w[i]+m*A->B[k][i]; for(int j=0;j<k;j++)c2[j]=c[j]+m*A->mu[k][j]; rec(A,k-1,l,w2,c2,zero&&m==0); } }
static void run(Acc*A,Mat B){ A->B=B; gso(A->n,B,A->st,A->mu,A->q); double w[NM]={0},c[NM]={0}; A->f=0; A->q1=1e9; memset(A->S,0,sizeof(Mat)); rec(A,A->n-1,QM,w,c,1); }

/* I(s) = value of pi^(-s) Gamma(s) sum' (m.M.m)^(-s), continued, without the pole terms if pole = 0.
   grad: squared norm of the gradient; sv: d log-type matrix, df = tr(X S) for dM = g X g^T */
typedef struct{ double f; Mat S; double q1; }Val;
static Val eps(int n,Mat B0,double s,double t0){ Mat B,D; memcpy(B,B0,sizeof(Mat)); lll(n,B); dual(n,B,D); lll(n,D); Acc A,H; A.n=H.n=n; A.a=s; H.a=n/2.0-s; A.t0=t0; H.t0=1/t0; A.sg=1; H.sg=-1; run(&A,B); run(&H,D);
  Val v; v.f=A.f+H.f; v.q1=A.q1; for(int i=0;i<n;i++)for(int j=0;j<n;j++)v.S[i][j]=A.S[i][j]+H.S[i][j];
  if(fabs(s-n/2.0)>1e-9) v.f-=pow(t0,s)/s+pow(t0,s-n/2.0)/(n/2.0-s); else v.f+=-pow(t0,s)/s+log(t0); /* pole removed */
  double c=pow(PI,s)/tgamma(s); v.f*=c; for(int i=0;i<n;i++)for(int j=0;j<n;j++)v.S[i][j]*=c; return v; }
static double g2(int n,Mat S){ double t=0,s=0; for(int i=0;i<n;i++)t+=S[i][i]/n; for(int i=0;i<n;i++)for(int j=0;j<n;j++){double x=S[i][j]-(i==j?t:0);s+=x*x;} return 4*s; }
/* random points for the invariant measure: sublattices of index P (Hecke points) */
static void hecke(int n,Mat B){ const double P=10007; double c=pow(P,-1.0/n); memset(B,0,sizeof(Mat)); B[0][0]=P*c; for(int i=1;i<n;i++){B[i][0]=floor(P*U())*c;B[i][i]=c;} }
static void cusp(int n,double r,Mat B){ double t[NM],m=0; for(int i=0;i<n;i++){t[i]=r*(2*U()-1);m+=t[i]/n;} memset(B,0,sizeof(Mat)); for(int i=0;i<n;i++){B[i][i]=exp(t[i]-m);for(int j=0;j<i;j++)B[i][j]=(U()-.5)*exp(t[j]-m);} }
static void diag(int n,const double*d,Mat B){ memset(B,0,sizeof(Mat)); for(int i=0;i<n;i++)B[i][i]=sqrt(d[i]); }
/* replacement: returns (D-2)|grad log L|^2 ; r1, r2: the two sums divided by (shortest vector)^(-2s) */
static double rep7(Mat B,double*r1,double*r2){ const double p=3; Mat D; dual(5,B,D); Val a=eps(5,B,1.5*p,1),b=eps(5,D,p,1); Mat S; for(int i=0;i<5;i++)for(int j=0;j<5;j++)S[i][j]=a.S[i][j]-b.S[i][j];
  if(r1){*r1=a.f*pow(a.q1,1.5*p);*r2=b.f*pow(b.q1,p);} double f=a.f+b.f; return 5*g2(5,S)/f/f/36/p/p; }
static double rep8(Mat B,Mat C,double*r1,double*r2){ const double p=2; Val a=eps(3,B,1.5*p,1),b=eps(2,C,p,1); if(r1){*r1=a.f*pow(a.q1,1.5*p);*r2=b.f*pow(b.q1,p);} double f=a.f+b.f; return 6*(g2(3,a.S)+g2(2,b.S))/f/f/36/p/p; }
static double F7(Mat B,double t0,double*sl){ Val v=eps(5,B,1.5,t0); if(sl)*sl=5*g2(5,v.S)/v.f/v.f/36; return v.f; }

int main(void){ Mat B,C; double one[5]={1,1,1,1,1},r1,r2;
  printf("1. Lattice sums at points with known values\n");
  diag(2,one,B); ck("Z^2, s=2: 4 zeta(2) beta(2)",eps(2,B,2,1).f,4*PI*PI/6*0.915965594177219015,1e-9);
  diag(4,one,B); ck("Z^4, s=3: 8(1-1/16) zeta(3) zeta(2)",eps(4,B,3,1).f,7.5*Z3*PI*PI/6,1e-8);
  ck("Z^4, s=1 (continued): -8 log 2",eps(4,B,1,1).f,-8*log(2),1e-9);
  diag(3,one,B); double c3=2*PI*(log(4*PI)-GAM); ck("Z^3, s=3/2 regularised (2310.07213: 9.13479)",eps(3,B,1.5,1).f+c3,9.13479,6e-6);
  { double c=pow(2,-1./3); Mat A={{c,c,0},{c,-c,0},{0,c,-c}}; for(int i=0;i<3;i++)for(int j=0;j<3;j++)A[i][j]*=1; ck("fcc lattice, s=3/2 regularised (2310.07213: 8.79961)",eps(3,A,1.5,1).f+c3,8.79961,6e-6); }
  diag(5,one,B); ck("Z^5, s=3/2: F_7 at the cubic point",F7(B,1,0),-8.4574198,1e-6);
  { double c=pow(2,-.2); Mat A={{c,c,0,0,0},{c,-c,0,0,0},{0,c,-c,0,0},{0,0,c,-c,0},{0,0,0,c,-c}}; ck("D5 lattice: F_7 (Bossard, Loty 2308.02847: -9.50663)",F7(A,1,0),-9.50663,1e-5); }
  { double y=.1,d[5]={pow(y,.8),pow(y,-.2),pow(y,-.2),pow(y,-.2),pow(y,-.2)}; double s; diag(5,d,B); F7(B,1,&s); ck("weak coupling y=0.1, square three-torus: 5|grad log L|^2",s,2.936499,2e-6); }
  { double v[2]; for(int i=0;i<2;i++){ double x=exp(2.+i),a=pow(x,-.8),b=pow(x,1.2),d[5]={a,a,a,b,b}; diag(5,d,B); v[i]=F7(B,1,0)*pow(x,-1.2);} ck("one large circle, D=7 to 8: coefficient of +4 pi log(r/l_8)",(v[1]-v[0])/4/PI,1,1e-5); }
  { hecke(5,B); lll(5,B); double f0=eps(5,B,1.5,1).f,h=1e-4,s=0; Val v=eps(5,B,1.5,1); for(int i=0;i<5;i++)for(int j=0;j<=i;j++){ double q[2]; for(int e=0;e<2;e++){ Mat X; double t=e?h:-h; for(int r=0;r<5;r++)for(int c=0;c<5;c++)X[r][c]=B[r][c]; /* g -> g(1+tX/2+t^2X^2/8) */
        if(i!=j){ double a=t/2,ch=1+a*a/2; for(int r=0;r<5;r++){ double u=B[r][i],w=B[r][j]; X[r][i]=ch*u+a*w; X[r][j]=ch*w+a*u; } } else for(int r=0;r<5;r++)for(int c=0;c<5;c++)X[r][c]=B[r][c]*exp(t/2*((c==i)-.2)); q[e]=eps(5,X,1.5,1).f; }
      double d=(q[1]-q[0])/2/h; s+=i!=j?2*d*d:4*d*d; } ck("gradient against finite differences, random point: ratio",g2(5,v.S)/s,1,1e-5); (void)f0; }
  printf("2. F_7 at random points (invariant measure)\n");
  { int N=1200,neg=0; double mn=0,df=0; for(int i=0;i<N;i++){ hecke(5,B); double f=F7(B,1,0); if(f<0)neg++; if(f<mn)mn=f; if(i%60==0){double d=fabs(F7(B,1.2,0)-f);if(d>df)df=d;} } double q=(double)neg/N; printf("  F_7 < 0 at %d of %d points: %.3f, standard error %.3f; smallest value %.4f\n",neg,N,q,sqrt(q*(1-q)/N),mn); yes("the two splitting points 1 and 1.2 give the same values (1e-6)",df<1e-6); yes("no value below the D5 minimum",mn>-9.50664); yes("both signs occur",neg>0&&neg<N); }
  printf("3. The replacement in D = 7, p = 3, c = 1:  5 |grad log L|^2, bound 1\n");
  { double mx=0,a1=1e9,b1=0,a2=1e9,b2=0; int hi=0,N=0; for(int i=0;i<700;i++){ if(i<350)hecke(5,B);
      else cusp(5,1.2,B);
      double s=rep7(B,&r1,&r2); N++; if(s>mx)mx=s; if(s>.9)hi++; if(r1<a1)a1=r1; if(r1>b1)b1=r1; if(r2<a2)a2=r2; if(r2>b2)b2=r2; }
    printf("  %d points: largest value %.6f; sums divided by their largest term: %.2f to %.2f and %.2f to %.2f\n",N,mx,a1,b1,a2,b2); yes("bound holds at every point (up to rounding, 1e-9)",mx<1+1e-9); yes("control: the lower bound 0.9 is violated somewhere",hi>0);
    double e=1e-3,d1[5]={pow(e,.8),pow(e,-.2),pow(e,-.2),pow(e,-.2),pow(e,-.2)},d2[5]={pow(e,-.8),pow(e,.2),pow(e,.2),pow(e,.2),pow(e,.2)},x=8,d3[5]={pow(x,-.8),pow(x,-.8),pow(x,-.8),pow(x,1.2),pow(x,1.2)};
    diag(5,d1,B); ck("limit of weak string coupling",rep7(B,0,0),1,1e-3); diag(5,d2,B); ck("limit of large M-theory torus",rep7(B,0,0),4./9,1e-3); diag(5,d3,B); ck("limit of one large circle",rep7(B,0,0),1./6,1e-3);
    double g[5]={.7,.9,1.1,1.2,1/(.7*.9*1.1*1.2)}; diag(5,g,B); printf("  at M = diag(0.7, 0.9, 1.1, 1.2, .): %.8f\n",rep7(B,0,0)); }
  printf("4. The replacement in D = 8, p = 2, c = 1:  6 |grad log L|^2, bound 1\n");
  { double mx=0; int hi=0,N=0; for(int i=0;i<4000;i++){ if(i<2000){hecke(3,B);hecke(2,C);} else {cusp(3,1.5,B);cusp(2,1.5,C);} double s=rep8(B,C,0,0); N++; if(s>mx)mx=s; if(s>.9)hi++; } printf("  %d points: largest value %.6f\n",N,mx); yes("bound holds at every point (up to rounding, 1e-9)",mx<1+1e-9); yes("control: the lower bound 0.9 is violated somewhere",hi>0);
    double n=25,d[3]={pow(n,1./3),pow(n,1./3),pow(n,-2./3)}; diag(3,d,B); diag(2,one,C); printf("  at tau = i, nu = 25, B = 0, U = i: %.8f\n",rep8(B,C,0,0)); double e=1e-3,u[2]={e,1/e},a[3]={e*e,1/e,1/e}; diag(3,one,B); diag(2,u,C); ck("limit of large M-theory torus",rep8(B,C,0,0),1./3,1e-3); diag(3,a,B); diag(2,one,C); ck("limit of weak string coupling",rep8(B,C,0,0),1,1e-3); }
  if(bad)printf("RESULT NOT PASSED\n"); else printf("RESULT ALL CHECKS PASSED\n"); return bad!=0; }
