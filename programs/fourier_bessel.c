/* Fourier-Bessel expansions with analytic gradients. Metric: action R - |d phi|^2. slope = |grad log F|^2/36, bound 1/(D-2).
   D = 10, 9: sampled. D = 8: the regularised coefficient and the subtracted function of 2310.07213, eq. 6.8. D = 7: square three-torus.
   Compile: cc -O2 -o fourier_bessel fourier_bessel.c -lm   Run: ./fourier_bessel   (under one second) */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
#define PI 3.14159265358979323846
static const double Z3=1.2020569031595942854;
static void K01(double w,double*k0,double*k1){ if(w>60){*k0=*k1=0;return;} double h=0.125,a=0.5*exp(-w),b=a; for(int i=1;i<60;i++){double c=cosh(i*h),e=w*c; if(e>w+45)break; double x=exp(-e); a+=x; b+=x*c;} *k0=a*h; *k1=b*h; }
/* ---- D=10 IIB: E_{3/2}(t1,t2), and derivatives in t1, t2 */
static void E32(double t1,double t2,double*f,double*f1,double*f2){ double F=2*Z3*pow(t2,1.5)+2*PI*PI/3/sqrt(t2),A=0,B=3*Z3*sqrt(t2)-PI*PI/3*pow(t2,-1.5);
 for(int p=1;p<=12;p++)for(int n=1;n<=12;n++){double w=2*PI*t2*p*n; if(w>50)break; double k0,k1;K01(w,&k0,&k1); double c=cos(2*PI*p*n*t1),s=sin(2*PI*p*n*t1),q=16*PI*(double)p/n;
  F+=q*sqrt(t2)*k1*c; A+=-q*sqrt(t2)*k1*s*2*PI*p*n; B+=q*c*(0.5/sqrt(t2)*k1+sqrt(t2)*2*PI*p*n*(-k0-k1/w));} *f=F;*f1=A;*f2=B; }
/* ---- D=8: r(T) = -2 pi log|eta(T)|^4 and derivatives */
static void rT(double t1,double t2,double*f,double*f1,double*f2){ double complex q=cexp(2*PI*I*(t1+I*t2)),l=0,E2=1,qn=1; for(int n=1;n<200;n++){qn*=q; if(cabs(qn)<1e-18)break; l+=clog(1-qn); E2-=24*n*qn/(1-qn);} 
 *f=2*PI*PI/3*t2-8*PI*creal(l); double complex d=-8*PI*(PI*I/12)*E2; /* d/dT of -8 pi log eta; f=Re */ *f1=creal(d); *f2=-cimag(d); }
/* N(y,T,th) with derivatives d/dlogy, dT1, dT2, dth1, dth2 */
static void Nfun(double y,double T1,double T2,double a,double b,double*o){ for(int i=0;i<6;i++)o[i]=0; int m3=(int)ceil(sqrt(60*y/T2/39.0)*2)+2; 
 for(int j=-m3;j<=m3;j++){ int c0=(int)lround(-j*T1),R=(int)ceil(sqrt(1.6*y*T2))+3; for(int i=c0-R;i<=c0+R;i++){ if(!i&&!j)continue; double u=i+j*T1,Q=(u*u+j*j*T2*T2)/T2,rho=sqrt(Q/y);
  for(int k=1;k<30;k++){double w=2*PI*k*rho; if(w>42)break; double k0,k1;K01(w,&k0,&k1); double k2=k0+2*k1/w,ph=2*PI*k*(a*i+b*j),c=2*cos(ph),s=-2*sin(ph)*2*PI*k,P=8*PI*PI*(double)k*k/y; double t=P*k1/w; /* one sign of k; c carries both */
   o[0]+=t*c; o[1]+=P*k0/2*c; double dQ=-P/2*k2/Q; /* dt/dQ */ o[2]+=dQ*2*u*j/T2*c; o[3]+=dQ*(2.0*j*j-Q/T2)*c; o[4]+=t*s*i; o[5]+=t*s*j; } } } }
typedef struct{double F,g2;}FG;
/* cl: coefficient of log y ; ct: 1 keeps the invariant -2pi log T2; cu: 1 keeps -2pi log U2. Eq. 6.8 of the source keeps the first and not the second. */
static FG F8(double y,double T1,double T2,double a,double b,double U1,double U2,double cl,int ct,int cu,double C){ double r,r1,r2,s,s1,s2,n[6]; rT(T1,T2,&r,&r1,&r2); rT(U1,U2,&s,&s1,&s2); Nfun(y,T1,T2,a,b,n);
 FG z; z.F=2*Z3/y+cl*log(y)+r+s+n[0]+C; double gy=-2*Z3/y+cl+n[1]; r1+=n[2]; r2+=n[3]; if(ct){z.F-=2*PI*log(T2); r2-=2*PI/T2;} if(cu){z.F-=2*PI*log(U2); s2-=2*PI/U2;}
 double MT=(n[4]*n[4]+2*T1*n[4]*n[5]+(T1*T1+T2*T2)*n[5]*n[5])/T2;
 z.g2=6*gy*gy+2*T2*T2*(r1*r1+r2*r2)+2*U2*U2*(s1*s1+s2*s2)+2/y*MT; return z; }
static double E3M(double M[3][3]){ double a1=M[0][0],a=M[0][1]/a1,b=M[0][2]/a1,p=M[1][1]-a*a*a1,q=M[1][2]-a*b*a1,r=M[2][2]-b*b*a1,y=pow(a1,1.5),T2=1/(p*sqrt(a1)),T1=q/p; (void)r; 
 double f,x,z,n[6]; rT(T1,T2,&f,&x,&z); Nfun(y,T1,T2,a,b,n); return 2*Z3/y+2*PI/3*log(y)+f-2*PI*log(T2)+n[0]; }
/* ---- D=7 along y at T = Z^4 : y^{6/5}E */
static double r4(int n){int s=0;for(int d=1;d<=n;d++)if(n%d==0&&d%4)s+=d;return 8.*s;}
static void F7(double y,double*F,double*sl){ double n=0,ny2=0; for(int m=1;m<200;m++){double rho=sqrt(m/y); if(2*PI*rho>42)break; for(int k=1;k<30;k++){double w=2*PI*k*rho; if(w>42)break; double k0,k1;K01(w,&k0,&k1); double P=16*PI*PI*k*k*r4(m); n+=P*k1/w; ny2+=P*(k0+2*k1/w)/2;}}
 double h=2*Z3-16*log(2)*y+n, d=-16*log(2)*y+ny2; *F=pow(y,-1.2)*h; double s=-1.2+d/h; *sl=5*s*s/36; }
static int bad=0;
static void ck(const char*s,double v,double w,double tol){ int ok=fabs(v-w)<=tol; if(!ok)bad++; printf("  %-72s %.8g (expected %.8g) %s\n",s,v,w,ok?"ok":"FAILED"); }
static void yes(const char*s,int ok){ if(!ok)bad++; printf("  %-72s %s\n",s,ok?"ok":"FAILED"); }
static unsigned long long sd=88172645463325252ULL;
static double U(void){ sd^=sd<<13; sd^=sd>>7; sd^=sd<<17; return (sd>>11)/9007199254740992.0; }
static double s68(double nu,double*F){ FG z=F8(1/nu,0,1,0,0,0,1,2*PI,1,0,0); if(F)*F=z.F; return z.g2/z.F/z.F/6; }   /* eq. 6.8 at tau = i, B = 0, U = i */
static double inv(double lam,double C){ FG z=F8(1/lam/lam,0,1,0,0,0,1,2*PI/3,1,1,C); return z.g2/z.F/z.F/6; }
int main(void){ double f,g,h;
 printf("D = 10 and 9\n"); E32(0,1,&f,&g,&h); ck("E_{3/2}(i)  (2310.07213: 9.03)",f,9.03362,6e-6); E32(.5,sqrt(3)/2,&f,&g,&h); ck("E_{3/2}(exp(i pi/3))  (2612.37743: 8.8927)",f,8.8927,6e-5);
 double m10=0,m9=0; int c10=0,c9=0; for(int i=0;i<4000;i++){ double t1=U()-.5,t2=sqrt(1-t1*t1)*exp(6*U()*U()); E32(t1,t2,&f,&g,&h); double s=2*t2*t2*(g*g+h*h)/f/f; if(s/36>m10)m10=s/36;
  double v=exp(24*U()-12),A=f*pow(v,-9./14),B=2*PI*PI/3*pow(v,6./7),gv=(-9./14*A+6./7*B),S=(14./9*gv*gv+s*A*A)/(A+B)/(A+B)/36; if(S>m9)m9=S; if(S*7>.95)c9++; if(s/36*8>.95)c10++; }
 printf("  4000 points: largest 8 slope %.6f (D=10), largest 7 slope %.6f (D=9)\n",8*m10,7*m9); yes("bound holds at every point",8*m10<1&&7*m9<1); yes("control: a bound lowered to 0.95 is violated",c10>0&&c9>0);
 printf("D = 8\n"); double MI[3][3]={{1,0,0},{0,1,0},{0,0,1}},c=pow(2,-2./3),MA[3][3]={{2*c,-c,0},{-c,2*c,-c},{0,-c,2*c}},e=pow(2,-4./3),MB[3][3]={{3*e,-e,-e},{-e,3*e,-e},{-e,-e,3*e}};
 ck("regularised SL(3) series at the cubic point (2310.07213)",E3M(MI),9.13479,6e-6); ck("at A3 (2310.07213)",E3M(MA),8.79961,6e-6); ck("at the dual of A3 (2310.07213: 8.8031)",E3M(MB),8.8031,6e-6);
 printf("  invariant coefficient, C = 0, T = U = i, 6 slope at lambda = 5, 20, 39, 45, 100:"); double L[5]={5,20,39,45,100}; for(int i=0;i<5;i++)printf(" %.8f",inv(L[i],0)); printf("\n"); yes("below the bound at 38, above it at 45",inv(38,0)<1&&inv(45,0)>1);
 { double C=22*PI/3; printf("  the same with C = 22 pi/3, lambda = 5000, 9000, 10000, 20000:"); double K[4]={5000,9000,10000,20000}; for(int i=0;i<4;i++)printf(" 1%+.3e",inv(K[i],C)-1); printf("\n"); yes("below the bound at 9000, above it at 10000",inv(9000,C)<1&&inv(10000,C)>1); }
 double F; double s=s68(25,&F); ck("eq. 6.8 at tau = U = i, B = 0, nu = 25: value",F,53.131656,1e-5); ck("eq. 6.8 there: 6 slope",s,1.030727,2e-6); { double a=2,b=25; for(int i=0;i<50;i++){double m=(a+b)/2; if(s68(m,0)>1)b=m; else a=m;} ck("eq. 6.8 on this line: bound passed at nu =",b,21.9076,1e-3); }
 { FG z=F8(1./25,0,1,0,0,0,1,0,0,0,0); ck("eq. 6.8 in the reduced frame of the same point: 6 slope",z.g2/z.F/z.F/6,0.676186,2e-6); }
 { FG z=F8(.5,.2,1.1,.3,-.4,.1,1.2,0,0,0,0); ck("generic point with all axions: value",z.F,19.956166,1e-5); ck("generic point: |grad F|^2",z.g2,365.0663,1e-3); }
 double mx=0; int hi=0; for(int i=0;i<9000;i++){ double T1=U()-.5,T2=sqrt(1-T1*T1)*exp(2*U()*U()*U()),U1=U()-.5,U2=sqrt(1-U1*U1)*exp(2*U()*U()*U()),a=U()-.5,b=U()-.5,t2=sqrt(1-a*a)*exp(4*U()*U()); FG z=F8(1/(T2*t2*t2),T1,T2,a,b,U1,U2,0,0,0,0); double q=z.g2/z.F/z.F/6; if(q>mx)mx=q; if(q>.95)hi++; }
 printf("  eq. 6.8 at 9000 points, each in a reduced frame: largest 6 slope %.6f\n",mx); yes("bound holds at each of them",mx<1); yes("control: a bound lowered to 0.95 is violated",hi>0);
 printf("D = 7, square self-dual three-torus, y = g^2\n"); double Y[6]={1,.3,.2,.1,.01,.001},WF[6]={-8.4574198,-3.9123998,1.2836133,20.525609,576.02837,9526.798},WS[6]={0,0,119.533511,2.936499,1.082227,1.007739}; char t[99];
 for(int i=0;i<6;i++){ double q; F7(Y[i],&F,&q); sprintf(t,"F_7 at y = %g",Y[i]); ck(t,F,WF[i],1e-7*fabs(WF[i])+1e-7); if(F>0){ sprintf(t,"5 slope at y = %g",Y[i]); ck(t,5*q,WS[i],1e-6*WS[i]); } }
 { double a=.2,b=.25,q; for(int i=0;i<60;i++){double m=(a+b)/2; F7(m,&F,&q); if(F<0)b=m; else a=m;} ck("zero of F_7 at y =",a,0.2168,1e-4); }
 if(bad)printf("RESULT NOT PASSED\n"); else printf("RESULT ALL CHECKS PASSED\n"); return bad!=0; }
