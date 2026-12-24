// Direct numerical solution (floating point, no proof): thresholds of the harmonics l = 2 to 6 from the long form of the master potential, Kodama and Ishibashi (5.61), (5.63), integrated inwards from r_c.
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
static int n,N;static double k2,m,la,x,q,rc,dl,g1;
static double ff(double r){double s=pow(r,-N);return 1-la*r*r-x*s+q*s*s;}
static double Vf(double r){double X=x*pow(r,-N),y=la*r*r,H=m+n*(n+1)/2.*g1*X;double a=n,b=n+1;
 double U=((-4*a*a*a*(a+2)*b*b*g1*g1*X*X+48*a*a*b*(a-2)*m*g1*X-16*(a-2)*(a-4)*m*m)*y-a*a*a*(3*a-2)*b*b*b*b*dl*g1*g1*g1*X*X*X*X-4*a*a*b*b*g1*g1*(b*(3*a-2)*m*dl-a*a)*X*X*X
  +4*b*g1*(m*(a-2)*(a-4)*b*(m+a*a)*dl+4*a*(2*a*a-3*a+4)*m+a*a*(a-2)*(a-4)*b)*X*X-16*m*(b*m*(-4*m+3*a*a*(a-2))*dl+3*a*(a-4)*m+3*a*a*b*(a-2))*X+64*m*m*m+16*a*(a+2)*m*m);return U/(64*r*r*H*H);}
static void hole(int nn,int l,double rho,double qq){n=nn;N=n-1;rc=1/rho;q=qq;double sc=pow(rho,N);la=(1-sc)*(1-q*sc)/(rc*rc-sc);x=1+q-la;k2=l*(l+N);m=k2-n;double A=.5*((n+1)*x+sqrt((n+1.)*(n+1)*x*x+16*m*q));g1=A/((n+1)*x);dl=(g1-1)/m;}
static double qext(int nn,double rho){int NN=nn-1;double sc=pow(rho,NN),l0=(1-sc)/(1/rho/rho-sc),k=(nn+1.)/NN*l0;return (1-k)/(1-k*sc);} // k1=1-q-la(n+1)/N=0
#define M 6000
static double RR[M+1],PH[M+1],PS[M+1];
// returns 1 if a zero (growth for sg2=0: the operator has an eigenvalue below -sg2); Psi at the hole in *ps
static int shoot(double sg2,double*ps,int keep){double Z=15,h=-2*Z/M,sg=sqrt(sg2),P=1,S=-sg;double w=rc-1;{double r=1+w/(1+exp(-Z)),d=rc-r;double F=ff(r);if(sg2==0)S=-Vf(rc)*d;(void)F;}
 #define RHS(xi,P,S,dP,dS) {double e_=exp(-(xi)),yy=1/(1+e_),r_=1+w*yy,dr=w*yy*yy*e_,F_=ff(r_);dP=dr/F_*(S);dS=dr*(Vf(r_)+sg2/F_)*(P);}
 int zero=0;for(int i=0;i<=M;i++){double xi=Z+i*h;if(keep){RR[i]=1+w/(1+exp(-xi));PH[i]=P;PS[i]=S;}if(i==M)break;double a1,b1,a2,b2,a3,b3,a4,b4;RHS(xi,P,S,a1,b1);RHS(xi+h/2,P+h/2*a1,S+h/2*b1,a2,b2);RHS(xi+h/2,P+h/2*a2,S+h/2*b2,a3,b3);RHS(xi+h,P+h*a3,S+h*b3,a4,b4);P+=h/6*(a1+2*a2+2*a3+a4);S+=h/6*(b1+2*b2+2*b3+b4);if(P<=0){zero=1;if(!keep)break;}double c=fabs(P)+fabs(S);if(c>1e100&&!keep){P/=c;S/=c;}}
 *ps=S/(fabs(P)+fabs(S));return zero;}
static int grows(int nn,int l,double rho,double qq){double ps;hole(nn,l,rho,qq);return shoot(0,&ps,0)||ps>0;} // Psi>0 at the hole: Phi -> -infinity logarithmically further in
static double qcrit(int nn,int l,double rho){double hi=qext(nn,rho)*(1-1e-7),lo=0.0;if(!grows(nn,l,rho,hi))return -1;for(int i=0;i<44;i++){double c=.5*(lo+hi);if(grows(nn,l,rho,c))hi=c;else lo=c;}return .5*(lo+hi);}
static double rate(int nn,int l,double rho,double qq){double ps;hole(nn,l,rho,qq);if(!grows(nn,l,rho,qq))return 0;hole(nn,l,rho,qq);double lo=0,hi=40;for(int i=0;i<44;i++){double c=.5*(lo+hi);if(shoot(c,&ps,0))lo=c;else hi=c;}return sqrt(.5*(lo+hi));}
static double rnd(){return rand()/(RAND_MAX+1.0);}
int main(){int ds[]={8,11,17};double rs[]={.1,.2,.35,.5,.65,.8,.9,.96,.99};srand(3);
 printf("check, D = 9, Q_2/Q_ext at rho .927 .867 .794: %.5f %.5f %.5f\n",sqrt(qcrit(7,2,.927)/qext(7,.927)),sqrt(qcrit(7,2,.867)/qext(7,.867)),sqrt(qcrit(7,2,.794)/qext(7,.794)));
 for(int a=0;a<3;a++){int nn=ds[a]-2;for(int b=0;b<9;b++){double rho=rs[b],qe=qext(nn,rho),q2=qcrit(nn,2,rho);printf("D %d rho %.2f Q_ext %.5f | Q_l/Q_ext l=2: %.6f",ds[a],rho,sqrt(qe),q2<0?-1:sqrt(q2/qe));double q3=-1;for(int l=3;l<=nn-2&&l<=6;l++){double z=qcrit(nn,l,rho);if(l==3)q3=z;if(z<0)printf("  %d: none",l);else printf("  %d: %.6f%s",l,sqrt(z/qe),z<=q2?" VIOLATION":"");}
   printf("\n");
   if(q2>0&&(b==3||b==5||b==7)){ // rates around the curve
     double z[3]={q2*.98,q3>0?.5*(q2+q3):q2+.5*(qe-q2),q3>0?q3+.3*(qe-q3):q2+.9*(qe-q2)};for(int j=0;j<3;j++)printf("    Q/Q_ext %.5f growth rates r_h*sigma: l=2 %.6f  l=3 %.6f  l=4 %.6f\n",sqrt(z[j]/qe),rate(nn,2,rho,z[j]),rate(nn,3,rho,z[j]),rate(nn,4,rho,z[j]));}
   if(q2>0){ // at the critical hole: p, t_h, (S), and random barriers: W must have both signs
     double ps;hole(nn,2,rho,q2);shoot(0,&ps,1);double A=.5*((n+1)*x+sqrt((n+1.)*(n+1)*x*x+16*m*q)),B=n*A/(2*m),be=B/n,bh=fmin(1,be/sqrt(q)),th=(n-B)/(1+B),mS=1e9,mA=1e9,mt=1e9,pm=-1e9,p0=1e9,sS=0;
     for(int i=M/40;i<=M-M/40;i++){double r=RR[i],s=pow(r,-N),f=ff(r),u1=PS[i]/PH[i]+f*((n/2.-1)-N*B*s/(1+B*s))/r,p=-r*u1/2,sg=1+B*s,E=p*p/f,g=bh/sg,t=n*(1-be*s-p)/sg;double S2=g*((n+1.)*(n+1)*(1-p)-N/sg*p*(n+1-n*p)+2*(n+1)*E)-(n+3)*E,SA=g*g*pow(n+1-n*p,2)-E;if(S2<mS){mS=S2;sS=s;}mA=fmin(mA,SA);mt=fmin(mt,t-th);pm=fmax(pm,p);p0=fmin(p0,p);}
     int one=0,tot=0,one2=0,tot2=0;for(int shift=0;shift<2;shift++){hole(nn,2,rho,shift?q2+(rnd()<.5?.6*(qe-q2):-.6*q2):q2);A=.5*((n+1)*x+sqrt((n+1.)*(n+1)*x*x+16*m*q));be=A/(2*m);B=n*be;double bb=N/(n+1.),y0=1-bb*la;for(int k=0;k<1500;k++){double z1=pow(10,-3*rnd()),cp=(rnd()<.3)?0:2*(rnd()-.4)*pow(10,-2*rnd()),c=y0-z1-cp;int pos=0,neg=0,ok=1;for(int i=0;i<=200&&ok;i++){double r=1+(rc-1)*pow(i/200.,2)*(1-1e-9)+1e-12,s=pow(r,-N),L=la*r*r,f=fmax(ff(r),0),ze=1-bb*L-c*s-cp*s*s;if(ze<=0){ok=0;break;}double rf=-2*L+N*x*s-2*N*q*s*s,rz=-2*bb*L+N*c*s+2*N*cp*s*s,W=(n+1)*(1-(n-2)*be*s)*ze*ze+(1+B*s)*(rf*ze-f*rz-N*f*ze-2*f)+2*N*B*s*f*ze;double tol=1e-9;if(W>tol)pos=1;if(W<-tol)neg=1;}if(!ok)continue;if(shift){tot2++;one2+=!(pos&&neg);}else{tot++;one+=!(pos&&neg);}}}
     printf("    at Q_2: B %.4f of (%.3f, %d), p in [%.2g, %.4f] < %.4f, min(t-t_h) %.2g, min S_2/lambda %.3g at s %.3g, min S_A %.3g; one-signed W: %d of %d barriers; shifted hole: %d of %d\n",be*n,n/(n-2.),n,p0,pm,(n+1.)/n,mt,mS/la,sS,mA,one,tot,one2,tot2);}
 }}return 0;}
