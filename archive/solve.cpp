#include<bits/stdc++.h>
#include<omp.h>
using namespace std;
using D=vector<double>;using S=string;
constexpr double pi=M_PI;
struct Run{
 int pc,a,b,rep;bool small;
 mt19937_64 rng;normal_distribution<double>normal;
 Run(int n,int c,int r,bool test):pc(n),a(c%4),b(c/4),rep(r),small(test),rng(1000003ULL*n+r){}
 double U(){return generate_canonical<double,53>(rng);}
 double G(){return normal(rng);}
};
struct Record{
 ostringstream o;
 Record(){o<<setprecision(9);}
 void val(S k,double x){if(!isfinite(x))throw runtime_error("numeric");o<<",\""<<k<<"\":"<<x;}
 void vec(S k,const D&v){o<<",\""<<k<<"\":[";int j=0;for(auto x:v){if(!isfinite(x))throw runtime_error("nonfinite");o<<(j++?",":"")<<x;}o<<"]";}
};
void execute(Run&,Record&);
int main(int argc,char**argv){
 if(argc<5)return 2;
 int pc=stoi(argv[1]),task=stoi(argv[2]);bool quick=argc>5;
 double deadline=omp_get_wtime()+stod(argv[3]);int cnt=quick?8:atoi(getenv("RUNS"));
 vector<S>rows(cnt);int fail=0;
 #pragma omp parallel for schedule(dynamic,1) reduction(+:fail)
 for(int i=0;i<cnt;i++){
    if(omp_get_wtime()>deadline)continue;
    int c=quick?i:task*2+i%2,rep=quick?0:i/2;
    try{Run r(pc,c,rep,quick);Record row;execute(r,row);
        rows[i]="{\"case\":"+to_string(c)+",\"rep\":"+to_string(rep)+row.o.str()+"}";}
    catch(exception&e){fail++;}
 }
 ofstream f(argv[4]);f<<"{\"problem\":\"PC-"<<pc<<"\",\"task\":"<<task<<",\"requested\":"<<cnt<<",\"failed\":"<<fail<<",\"cases\":[";
 int k=0;for(auto&s:rows)if(s.size())f<<(k++?",":"")<<s<<"\n";
 f<<"]}\n";f.close();return !k||!f;
}
void kink(Run&r,Record&o){
 int n=16<<r.a,rounds=r.small?6:80;
 using V=array<double,3>;
 auto dot=[](V a,V b){return inner_product(a.begin(),a.end(),b.begin(),0.);};
 auto unit=[&](V a){double s=sqrt(dot(a,a));for(auto&x:a)x/=s;return a;};
 vector<V> p(n),q(n),u(n);D cusp,rough,fraction;
 // Random antipodally paired tangent polygons satisfy loop closure exactly.
 for(auto z:{&p,&q})for(int i=0;i<n/2;i++){
  (*z)[i]=unit({r.G(),r.G(),r.G()});for(int j=0;j<3;j++)(*z)[i+n/2][j]=-(*z)[i][j];}
 for(int t=0;t<rounds;t++){
  double g=0,best=0,count=0;
  for(int i=0;i<n;i++){
   g+=1-dot(p[i],p[(i+1)%n]);
   for(int j=0;j<n;j++){double x=-dot(p[i],q[j]);best=max(best,x);count+=x>.995;}
  }
  if(t%4==0){rough.push_back(g/n);cusp.push_back(1-best);fraction.push_back(count/(n*n));}
  double alpha=r.b?.12:.018;
  for(auto z:{&p,&q}){
   for(int i=0;i<n;i++){
    for(int j=0;j<3;j++)u[i][j]=(1-2*alpha)*(*z)[i][j]+alpha*((*z)[(i+n-1)%n][j]+(*z)[(i+1)%n][j]);
    u[i]=unit(u[i]);}
   z->swap(u);
  }
 }
 o.vec("roughness",rough);o.vec("cuspMismatch",cusp);o.vec("cuspFraction",fraction);
}
void loops(Run&r,Record&o){
 int n=r.small?100:8192;
 double gamma=50*1e-9,p=(r.a+1)*.375,cut=r.b?6000:1;D ratio(24),tdecay(24),len(24),spectrum(128);
 if(r.pc==14128){
  double f[]={0,.003,.03,.09};double longest=0;int found=0,miss=0,total=r.b?1000:100;
  for(int i=0;i<total;i++){
   double x=exp(log(100.)+r.U()*log(100.)),tmax=5*x*exp(.6*r.G());bool slow=r.U()<f[r.a];
   double tau=(slow?.002*x*x:.2*x)*exp(.35*r.G());
   longest=max(longest,min(tau,tmax)/x);if(min(tau,tmax)>2*x)found++;else miss+=slow;
  }
  o.val("longest",longest);o.val("truth",f[r.a]);o.val("sample",total);o.val("detected",found);o.val("missed",miss);o.val("zeroCountIdealLimit",1-pow(.05,1./total));return;
 }
 if(r.pc==8646){
  for(int j=0;j<24;j++){
   double x=pow(10.,3+.55*j);len[j]=x;
   for(int i=0;i<n;i++){
    double loss=.5*exp(.5*r.G())*pow(max(1.,x/cut),-p);
    ratio[j]+=gamma/(loss+gamma)/n;tdecay[j]+=1./(gamma+loss)/n;
   }
  }
  o.vec("length",len);o.vec("gwFraction",ratio);o.vec("instantTimeOverLength",tdecay);return;
 }
 int m=r.small?16:256;
 auto scale=[](double t){return t<1e-5?pow(1e-5,2./3.)*sqrt(t/1e-5):pow(t,2./3.);};
 for(int i=0;i<n;i++){
  double ti=exp(-r.U()*26),L=.1*ti,weight=26*pow(scale(ti)/ti,3)/n,t=ti;
  double core=1e-21,tau=exp(.5*r.G());
  while(t<1&&L>core){
   double loss=gamma+.5*tau*pow(max(1.,L/(cut*core)),-p);
   double dt=min({.05*t,1-t,.08*L/loss}),a=scale(t);
   int j=int(log10(2*a/L)*5);
   if(j>=0&&j<128)spectrum[j]+=dt*weight*gamma*1e-9*a;
   t+=dt;L-=loss*dt;
  }
 }
 o.vec("gwSpectrum",spectrum);
}
void execute(Run&r,Record&o){if(r.pc==2468)kink(r,o);else loops(r,o);}
