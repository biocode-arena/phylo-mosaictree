#include <bits/stdc++.h>
#include <omp.h>
#include <sys/resource.h>
using namespace std;
struct Node { vector<int> nb; vector<double> len; int leaf=-1; };
vector<Node> tree;
vector<string> names, seqs;
void linkedge(int a,int b,double d) { tree[a].nb.push_back(b);tree[a].len.push_back(max(1e-5,d));tree[b].nb.push_back(a);tree[b].len.push_back(max(1e-5,d)); }
#include "likelihood.hpp"
int main(int argc,char **argv){
 if(argc!=4){cerr<<"usage: treebuild input output threads\n";return 1;}
 int threads=max(1,atoi(argv[3]));omp_set_num_threads(threads);
 ifstream in(argv[1]);if(!in){cerr<<"Cannot open alignment\n";return 1;}
 string line;while(getline(in,line)){if(!line.empty() && line.back()=='\r')line.pop_back();if(line.empty())continue;if(line[0]=='>'){names.push_back(line.substr(1));seqs.emplace_back();}else if(!seqs.empty())for(char c:line)if(!isspace((unsigned char)c))seqs.back().push_back(toupper((unsigned char)c));}
 int n=names.size();if(n<2){cerr<<"Need at least two sequences\n";return 1;}int L=seqs[0].size();for(auto&s:seqs)if((int)s.size()!=L){cerr<<"Unequal lengths\n";return 1;}
 long long nuc=0,other=0;for(auto&s:seqs)for(char c:s){if(string("-?.X*").find(c)!=string::npos)continue;if(string("ACGTUNRYKMSWBDHV").find(c)!=string::npos)nuc++;else other++;}bool dna=(nuc+other==0)||other*100<(nuc+other)*2;
 string alphabet=dna?"ACGT":"ARNDCQEGHILKMFPSTWYV";int S=alphabet.size(), bits=dna?2:5, W=(L+63)/64;
 vector<uint64_t> dat((size_t)n*(bits+1)*W);vector<double> freq(S,0.01);
 for(int i=0;i<n;i++)for(int p=0;p<L;p++){char c=seqs[i][p];if(dna&&c=='U')c='T';auto k=alphabet.find(c);if(k==string::npos)continue;freq[k]++;size_t base=(size_t)i*(bits+1)*W;uint64_t bit=1ULL<<(p%64);dat[base+p/64]|=bit;for(int b=0;b<bits;b++)if((k>>b)&1)dat[base+(b+1)*W+p/64]|=bit;}
 double sum=accumulate(freq.begin(),freq.end(),0.0),c=1;for(auto&x:freq){x/=sum;c-=x*x;}
 cerr<<"Taxa "<<n<<", sites "<<L<<", "<<(dna?"DNA":"protein")<<"\n";
 vector<float> D((size_t)n*n,0);
 #pragma omp parallel for schedule(dynamic,1)
 for(int i=0;i<n;i++){size_t ai=(size_t)i*(bits+1)*W;for(int j=0;j<i;j++){size_t aj=(size_t)j*(bits+1)*W;int valid=0,diff=0;for(int w=0;w<W;w++){uint64_t v=dat[ai+w]&dat[aj+w],x=0;for(int b=0;b<bits;b++)x|=dat[ai+(b+1)*W+w]^dat[aj+(b+1)*W+w];valid+=__builtin_popcountll(v);diff+=__builtin_popcountll(v&x);}double p=valid?double(diff)/valid:c*.95;double z=max(0.05,1-p/c);double d=min(6.0,c*(1/sqrt(z)-1)*2);if(n>2500){double d2=min(8.0,c*.5*(1/(z*z)-1));d=(d+d2)*.5;}D[(size_t)i*n+j]=D[(size_t)j*n+i]=d;}}
 dat.clear(); dat.shrink_to_fit();
 refine_distances(n,seqs,dna,freq,D);
 tree.resize(2*n+1);vector<int> cluster(n),active(n,1);iota(cluster.begin(),cluster.end(),0);for(int i=0;i<n;i++)tree[i].leaf=i;
 vector<double> rows(n,0);for(int i=0;i<n;i++)for(int j=0;j<n;j++)rows[i]+=D[(size_t)i*n+j];
 struct Candidate{float d;int j;};const int K=24;vector<vector<Candidate>> near(n);
 auto refill=[&](int i){vector<Candidate> v;v.reserve(n);for(int j=0;j<n;j++)if(active[j]&&i!=j)v.push_back({D[(size_t)i*n+j],j});int k=min(K,(int)v.size());if(k<(int)v.size())nth_element(v.begin(),v.begin()+k,v.end(),[](auto&a,auto&b){return a.d<b.d;});v.resize(k);sort(v.begin(),v.end(),[](auto&a,auto&b){return a.d<b.d;});near[i]=move(v);};
 if(n>2000){
 #pragma omp parallel for schedule(dynamic)
 for(int i=0;i<n;i++)refill(i);}
 int m=n,next=n;
 while(m>3){
   double best=1e300;int bi=-1,bj=-1;
   if(m<=2000){
    #pragma omp parallel
    {double b=1e300;int a1=-1,a2=-1;
     #pragma omp for schedule(dynamic,4) nowait
     for(int i=0;i<n;i++)if(active[i])for(int j=0;j<i;j++)if(active[j]){double q=(m-2)*D[(size_t)i*n+j]-rows[i]-rows[j];if(q<b){b=q;a1=i;a2=j;}}
     #pragma omp critical
     {if(b<best){best=b;bi=a1;bj=a2;}}}
   }else{
    #pragma omp parallel
    {double b=1e300;int a1=-1,a2=-1;
     #pragma omp for schedule(dynamic,32) nowait
     for(int i=0;i<n;i++)if(active[i]){auto& v=near[i];v.erase(remove_if(v.begin(),v.end(),[&](auto&x){return !active[x.j];}),v.end());if(v.size()<4)refill(i);for(auto x:v){int j=x.j;double q=(m-2)*x.d-rows[i]-rows[j];if(q<b){b=q;a1=i;a2=j;}}}
     #pragma omp critical
     {if(b<best){best=b;bi=a1;bj=a2;}}}
   }
   if(bi<0||bj<0){cerr<<"NJ failed\n";return 1;}int a=bi,b=bj;double dij=D[(size_t)a*n+b];double limb=0.5*(dij+(rows[a]-rows[b])/(m-2));double la=max(1e-5,limb),lb=max(1e-5,dij-limb);int u=next++;linkedge(u,cluster[a],la);linkedge(u,cluster[b],lb);cluster[a]=u;active[b]=0;
   double newrow=0;for(int k=0;k<n;k++)if(active[k]&&k!=a){double da=D[(size_t)a*n+k],db=D[(size_t)b*n+k],du=max(0.,0.5*(da+db-dij));rows[k]+=du-da-db;D[(size_t)a*n+k]=D[(size_t)k*n+a]=du;newrow+=du;if(m>2000){auto&v=near[k];v.erase(remove_if(v.begin(),v.end(),[&](auto&x){return x.j==a||x.j==b;}),v.end());if(v.size()<K||du<v.back().d){auto it=lower_bound(v.begin(),v.end(),(float)du,[](auto&x,float d){return x.d<d;});v.insert(it,{(float)du,a});if(v.size()>K)v.pop_back();}}}rows[a]=newrow;D[(size_t)a*n+a]=0;m--;if(m>2000)refill(a);
 }
 vector<int> last;for(int i=0;i<n;i++)if(active[i])last.push_back(i);if(m==3){int a=last[0],b=last[1],c1=last[2],u=next++;double ab=D[(size_t)a*n+b],ac=D[(size_t)a*n+c1],bc=D[(size_t)b*n+c1];linkedge(u,cluster[a],(ab+ac-bc)*.5);linkedge(u,cluster[b],(ab+bc-ac)*.5);linkedge(u,cluster[c1],(ac+bc-ab)*.5);}else {int u=next++;double d=D[(size_t)last[0]*n+last[1]]/2;linkedge(u,cluster[last[0]],d);linkedge(u,cluster[last[1]],d);}
 if(n>=4){MLSearch search(n,seqs,dna,freq,D,next);D.clear();D.shrink_to_fit();search.search(n>=5000?10:18);search.escape();}
 auto quote=[](string s){string q="'";for(char c:s){q+=c;if(c=='\'')q+='\'';}return q+"'";};
 ofstream out(argv[2]);if(!out){cerr<<"Cannot open output\n";return 1;}out<<setprecision(9);function<void(int,int)> write=[&](int u,int p){if(tree[u].leaf>=0)out<<quote(names[tree[u].leaf]);else{out<<"(";bool first=true;for(int k=0;k<(int)tree[u].nb.size();k++)if(tree[u].nb[k]!=p){if(!first)out<<",";first=false;write(tree[u].nb[k],u);out<<":"<<tree[u].len[k];}out<<")";}};write(next-1,-1);out<<";\n";
}
