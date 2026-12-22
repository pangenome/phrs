// What the 2 kb conversion scan calls when every arm was founded ONCE by one haplotype and nothing was exchanged later: neutral coalescent, 2 kb bins, time unit 2Ne, theta/2 per site.
// share: stdin "id theta side K P1..PK" (P = divergence to each other arm): percent of haplotypes closer by 0.25% to some other arm. side a = the end is the source of every copy
//        (upper bound), h = the source of each copy with probability 1/2 (its own copies join at the oldest copy that it received). Output: id, percent, allelic and nearest median divergence (%).
// pair:  stdin "id theta P": arm Y was founded by one haplotype of arm A. Output: id, bins, bins in which >= 1% of the haplotypes of A are closer to Y, the same for Y closer to A, both.
// usage: one_founder_null share|pair BINS SEED HAPLOTYPES < IN > OUT ; build: g++ -O3 -o one_founder_null one_founder_null.cpp
#include <bits/stdc++.h>
using namespace std; mt19937_64 R; 
double ex(double m){return exponential_distribution<double>(1/m)(R);} int po(double m){return m<=0?0:poisson_distribution<int>(m)(R);} int un(int n){return uniform_int_distribution<int>(0,n-1)(R);}
struct Tree{int n; vector<int> par,mut; vector<double> b,e; vector<int> toroot; double tr;
 void make(int N,double rate,double tmax){n=N;int M=2*N-1;par.assign(M,-1);mut.assign(M,0);b.assign(M,0);e.assign(M,1e18);vector<int> a(N);iota(a.begin(),a.end(),0);double t=0;
  for(int w=N;w<M;w++){int m=a.size();t=min(t+ex(2.0/(m*(m-1.0))),tmax);int i=un(m),x=a[i];a[i]=a.back();a.pop_back();int j=un(m-1),y=a[j];par[x]=par[y]=w;e[x]=e[y]=t;mut[x]=po(rate*(t-b[x]));mut[y]=po(rate*(t-b[y]));b[w]=t;a[j]=w;}
  tr=t;toroot.assign(N,0);for(int i=0;i<N;i++)for(int x=i;par[x]>=0;x=par[x])toroot[i]+=mut[x];}
 vector<int> top(int h,double T,double rate){ // substitutions from every leaf to the point at time T above leaf h
  vector<int> d(n);if(T>=tr){int s=po(rate*(T-tr));for(int i=0;i<n;i++)d[i]=toroot[i]+s;return d;}
  int x=h;while(e[x]<=T)x=par[x];int low=binomial_distribution<int>(mut[x],(T-b[x])/(e[x]-b[x]))(R);map<int,int> up;int c=mut[x]-low;for(int p=par[x];p>=0;p=par[p]){up[p]=c;c+=mut[p];}
  for(int i=0;i<n;i++){int s=0,y=i;while(y!=x&&!up.count(y)){s+=mut[y];y=par[y];}d[i]=y==x?s+low:s+up[y];}return d;}
 vector<vector<int>> D(){vector<vector<int>> d(n,vector<int>(n));vector<vector<pair<int,int>>> l(2*n-1);for(int i=0;i<n;i++)l[i]={{i,0}};
  for(int x=0;x<2*n-2;x++){int p=par[x];for(auto&q:l[x])q.second+=mut[x];for(auto&q:l[p])for(auto&r:l[x])d[q.first][r.first]=d[r.first][q.first]=q.second+r.second;l[p].insert(l[p].end(),l[x].begin(),l[x].end());vector<pair<int,int>>().swap(l[x]);}return d;}};
int med(vector<int> v){size_t k=v.size()/2;nth_element(v.begin(),v.begin()+k,v.end());return v[k];}
int main(int c,char**v){string mode=v[1];int B=atoi(v[2]);R.seed(atoi(v[3]));int N=atoi(v[4]);string line;while(getline(cin,line)){istringstream in(line);string id,side;double th;int K;in>>id>>th;
 if(mode=="share"){in>>side>>K;vector<double> P(K);for(auto&p:P)in>>p;double rate=th/2*2000;long conv=0;double sa=0,sn=0;for(int q=0;q<B;q++){vector<char> src(K,1);double cap=1e18;if(side=="h")for(int k=0;k<K;k++)if(un(2)){src[k]=0;cap=min(cap,max(P[k]/th-1,1e-6));}
  Tree A;A.make(N,rate,cap);auto D=A.D();vector<int> best(N,1<<30);
  for(int k=0;k<K;k++){double T=max(P[k]/th-1,1e-6);Tree Y;Y.make(N,rate,src[k]?T:1e18);vector<int> dist;if(src[k]){dist=A.top(un(N),T,rate);int s=po(rate*(T-Y.tr));for(auto&x:dist)x+=s;}
   else{double tj=max({A.tr,Y.tr,T});int s=po(rate*(tj-A.tr))+po(rate*(tj-Y.tr));dist=A.toroot;for(auto&x:dist)x+=s;}
   int mt=med(Y.toroot);for(int i=0;i<N;i++)best[i]=min(best[i],dist[i]+mt);}
  for(int i=0;i<N;i++){vector<int> w;for(int j=0;j<N;j++)if(j!=i)w.push_back(D[i][j]);int a=med(w);conv+=a-best[i]>=5;sa+=a;sn+=best[i];}}
 printf("%s\t%.5f\t%.4f\t%.4f\n",id.c_str(),100.0*conv/B/N,sa/B/N/20,sn/B/N/20);}
 else{double P;in>>P;double rate=th/2*2000,T=max(P/th-1,1e-6);int f=0,g=0,both=0;for(int q=0;q<B;q++){Tree A,Y;A.make(N,rate,1e18);Y.make(N,rate,T);auto DA=A.D(),DY=Y.D();auto d=A.top(un(N),T,rate);int s=po(rate*(T-Y.tr));for(auto&x:d)x+=s;int md=med(d),mt=med(Y.toroot),ff=0,fg=0;
   for(int i=0;i<N;i++){vector<int> w,z;for(int j=0;j<N;j++)if(j!=i){w.push_back(DA[i][j]);z.push_back(DY[i][j]);}ff+=med(w)-(d[i]+mt)>=5;fg+=med(z)-(Y.toroot[i]+md)>=5;}f+=ff*100>=N;g+=fg*100>=N;both+=ff*100>=N&&fg*100>=N;}
  printf("%s\t%d\t%d\t%d\t%d\n",id.c_str(),B,f,g,both);}}}
