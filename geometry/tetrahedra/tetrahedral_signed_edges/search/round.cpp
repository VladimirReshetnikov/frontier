// Reduce decimal precision only when the candidate still has a usable margin.
#define ROUNDING_ONLY
#include "solve.cpp"
ifstream input;
long long getint(){long long n=0;input>>n; if(!input)abort();return n;}
int counts[15]{};
double minmar=100;
void cert(int obj,long long a=0){
 V X{};Vec U{};
 for(int j=0;j<D;j++)X[j]=getint()*1./unit;
 for(int j=0;j<m;j++)U[j]=getint()*1./unit;
 for(int k=obj<0?4:11;k<=11;k++){
  double z=pow(10,k); V y{};Vec w{};
  for(int j=0;j<D;j++)y[j]=round(X[j]*z)/z;
  V gr{};double val=0;
  for(int j=0;j<m;j++){
   w[j]=round(U[j]*z)/z;
   if(w[j]==0)continue;
   val+=w[j]*off[j];
   add(gr,lin[j],w[j]);
   if(obj>=0&&j==0)continue;
   for(const auto&[d,v]:r[j].f){
    double u=dot(v,y),e=w[j]*d*exp(u);
    val+=e*(1-u);add(gr,v,e);
   }
  }
  val-=a*1./unit;
  for(int i=0;i<D;i++)val-=abs(gr[i])*(obj>=0?24:(i<12?1.5:(i==12?2.7:(i==14?4:1.2))));
  if(val>3.e-7||k==11){
   if(!(val>3.e-8)){cerr<<"tiny "<<val<<endl;exit(9);}
   minmar=min(minmar,val);
   counts[k]++;
   cout<<k;for(int i=0;i<D;i++)cout<<" "<<llround(y[i]*z);
   for(int i=0;i<m;i++)cout<<" "<<llround(w[i]*z);
   cout<<"\n";
   return;
  }
 }
}
void pack(Box lo,Box hi){
 auto pos=input.tellg();
 long long code=getint();getint();
 char c=input.peek();
 if(c=='\n'){
  long long d=code;input.seekg(pos);getint();auto a=getint();
  assert(d>=0&&d<K);cout<<d<<" "<<a<<"\n";Box L=lo,H2=hi;H2[d]=L[d]=a;pack(lo,H2);pack(L,hi);
 }else{
  input.seekg(pos);setup(lo,hi,-1);cert(-1);
 }
}
int main(int argc,char**argv){
 ios::sync_with_stdio(false);
 if(argc!=2)return 1;
 cin.tie(nullptr);read();input.open(argv[1]);if(!input)return 1;
 Box lo{},hi{};
 for(int j=0;j<14;j++){
  long long a=getint();if(j%2==0)lo[j/2]=a;else hi[j/2]=-a;
  cout<<a<<" ";setup(lo,hi,j);cert(j,a);
 }
 for(int j=7;j<K;j++){lo[j]=lo[6];hi[j]=hi[6];}
 pack(lo,hi);
 long long z;assert(!(input>>z));
 cerr<<argv[1]<<" min "<<minmar<<" ";for(int t:counts)cerr<<t<<" ";cerr<<endl;
}
