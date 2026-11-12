// Likelihood search: reversible continuous-time Markov model, discrete rates.
int sample_site(int p,int count,int L){unsigned x=(unsigned)p+0x9e3779b9u;x^=x>>16;x*=0x7feb352du;x^=x>>15;x*=0x846ca68bu;x^=x>>16;double f=(x+.5)/4294967296.0;return min(L-1,(int)((p+f)*L/count));}
uint32_t state_mask(char c,bool dna){
 if(dna){switch(c){case 'A':return 1;case 'C':return 2;case 'G':return 4;case 'T':case 'U':return 8;case 'R':return 5;case 'Y':return 10;case 'K':return 12;case 'M':return 3;case 'S':return 6;case 'W':return 9;case 'B':return 14;case 'D':return 13;case 'H':return 11;case 'V':return 7;default:return 15;}}
 const char *abc="ARNDCQEGHILKMFPSTWYV";const char *p=strchr(abc,c);if(p&&c)return 1u<<(p-abc);switch(c){case 'B':return (1u<<2)|(1u<<3);case 'Z':return (1u<<5)|(1u<<6);case 'J':return (1u<<9)|(1u<<10);default:return (1u<<20)-1;}
}
struct Model {
 int S; vector<double> pi, eval, evec, weighted, ratio; double rates[4]={0.0333878,0.251916,0.820268,2.894428};
 Model(int s, vector<double> f, const vector<string>&seq, bool dna, const vector<float>&D): S(s),pi(move(f)),eval(s),evec(s*s) {
  vector<double> R(S*S,1.0);
  if(!dna) {ifstream in("lg.dat");if(!in)throw runtime_error("missing lg.dat");for(int i=1;i<S;i++)for(int j=0;j<i;j++){double x;in>>x;R[i*S+j]=R[j*S+i]=x;} }
  else {
   double cnt[4][4]={{0}};int n=seq.size(),L=seq[0].size();int step=max(1,n/400),pstep=max(1,L/1500);
   string abc="ACGT";
   for(int i=0;i<n;i+=step){vector<pair<float,int>> near;for(int j=0;j<n;j++)if(j!=i)near.emplace_back(D[(size_t)i*n+j],j);int nk=min(5,(int)near.size());partial_sort(near.begin(),near.begin()+nk,near.end());for(int k=0;k<nk;k++){int j=near[k].second;for(int p=0;p<L;p+=pstep){auto a=abc.find(seq[i][p]),b=abc.find(seq[j][p]);if(a<4&&b<4&&a!=b)cnt[a][b]++;}}}
   double tot=0;for(int i=0;i<4;i++)for(int j=0;j<4;j++)tot+=cnt[i][j];
   for(int i=0;i<4;i++)for(int j=0;j<i;j++){double v=(cnt[i][j]+cnt[j][i]+tot*.01+1.0)/(pi[i]*pi[j]);R[i*S+j]=R[j*S+i]=v;}
  }
  vector<double> A(S*S);double mu=0;for(int i=0;i<S;i++)for(int j=0;j<S;j++)if(i!=j)mu+=pi[i]*R[i*S+j]*pi[j];
  for(int i=0;i<S;i++){double diag=0;for(int j=0;j<S;j++)if(i!=j){diag-=R[i*S+j]*pi[j]/mu;A[i*S+j]=R[i*S+j]*sqrt(pi[i]*pi[j])/mu;}A[i*S+i]=diag;evec[i*S+i]=1;}
  for(int it=0;it<100*S*S;it++){int p=0,q=1;double best=0;for(int i=0;i<S;i++)for(int j=i+1;j<S;j++)if(abs(A[i*S+j])>best){best=abs(A[i*S+j]);p=i;q=j;}if(best<1e-13)break;double app=A[p*S+p],aqq=A[q*S+q],apq=A[p*S+q];double angle=.5*atan2(2*apq,aqq-app),cs=cos(angle),sn=sin(angle);for(int k=0;k<S;k++)if(k!=p&&k!=q){double x=A[k*S+p],y=A[k*S+q];A[k*S+p]=A[p*S+k]=cs*x-sn*y;A[k*S+q]=A[q*S+k]=sn*x+cs*y;}A[p*S+p]=cs*cs*app-2*sn*cs*apq+sn*sn*aqq;A[q*S+q]=sn*sn*app+2*sn*cs*apq+cs*cs*aqq;A[p*S+q]=A[q*S+p]=0;for(int k=0;k<S;k++){double x=evec[k*S+p],y=evec[k*S+q];evec[k*S+p]=cs*x-sn*y;evec[k*S+q]=sn*x+cs*y;}}
  for(int i=0;i<S;i++)eval[i]=min(0.,A[i*S+i]);weighted.resize(S*S);ratio.resize(S*S);for(int i=0;i<S;i++)for(int j=0;j<S;j++){weighted[i*S+j]=sqrt(pi[i])*evec[i*S+j];ratio[i*S+j]=sqrt(pi[j]/pi[i]);}
 }
 vector<float> matrix(double t)const {vector<float> P(4*S*S);double e[80];for(int c=0;c<4;c++)for(int k=0;k<S;k++)e[c*S+k]=exp(eval[k]*rates[c]*t);for(int c=0;c<4;c++)for(int i=0;i<S;i++)for(int j=0;j<S;j++){double v=0;for(int k=0;k<S;k++)v+=evec[i*S+k]*evec[j*S+k]*e[c*S+k];P[(c*S+i)*S+j]=max(0.,v*ratio[i*S+j]);}return P;}
};
// Pairwise likelihood distances under the same reversible, four-rate model.
void refine_distances(int n, const vector<string>&seq, bool dna, const vector<double>&freq, vector<float>&D){
 int L=seq[0].size();if(n>2500&&L>1500)return;int S=dna?4:20;long long observed=0,total=0;string allowed=dna?"ACGT":"ARNDCQEGHILKMFPSTWYV";for(int i=0;i<n;i+=max(1,n/100))for(int p=0;p<L;p+=max(1,L/1000)){observed+=allowed.find(seq[i][p])!=string::npos;total++;}int P=min(L,observed*2<total?32768:8192);Model m(S,freq,seq,dna,D);const int G=256;vector<double> grid(G);vector<float> tab((size_t)G*S*S);double lo=log(1e-5),hi=log(8.0);
 for(int g=0;g<G;g++){grid[g]=exp(lo+(hi-lo)*g/(G-1));auto M=m.matrix(grid[g]);for(int i=0;i<S;i++)for(int j=0;j<S;j++){double x=0;for(int c=0;c<4;c++)x+=M[(c*S+i)*S+j];tab[(size_t)g*S*S+i*S+j]=log(max(x/4,1e-30));}}
 string abc=dna?"ACGT":"ARNDCQEGHILKMFPSTWYV";vector<unsigned char> code((size_t)n*P,255);for(int i=0;i<n;i++)for(int p=0;p<P;p++){char c=seq[i][sample_site(p,P,L)];if(dna&&c=='U')c='T';auto a=abc.find(c);if(a!=string::npos)code[(size_t)i*P+p]=a;}
 #pragma omp parallel for schedule(dynamic,1)
 for(int i=0;i<n;i++){vector<int> count(S*S), nz;for(int j=0;j<i;j++){fill(count.begin(),count.end(),0);int valid=0;for(int p=0;p<P;p++){int a=code[(size_t)i*P+p],b=code[(size_t)j*P+p];if(a<S&&b<S){count[a*S+b]++;valid++;}}if(valid<20)continue;nz.clear();for(int k=0;k<S*S;k++)if(count[k])nz.push_back(k);
 auto score=[&](int g){const float *t=&tab[(size_t)g*S*S];double x=0;for(int k:nz)x+=count[k]*t[k];return x;};int l=0,r=G-1;while(r-l>1){int x=(l+r)/2;if(score(x)<score(x+1))l=x+1;else r=x;}int best=score(l)>=score(r)?l:r;double old=D[(size_t)i*n+j];double blend=0.5*old+0.5*grid[best];D[(size_t)i*n+j]=D[(size_t)j*n+i]=blend;}}
 cerr<<"Pairwise model distances: "<<P<<" sites\n";
}
struct MLSearch {
 int n,N,S,P,V; const vector<string>&seq; bool dna; Model model; vector<int> sites,parent,pslot,order; vector<vector<vector<float>>> msg,mat; vector<array<double,3>> proposal; vector<int> edgeU,edgeV,lastU,lastV; vector<array<double,4>> lastres; set<pair<int,int>> frozen;
 MLSearch(int n_,const vector<string>&seq_,bool dna_,const vector<double>&freq,const vector<float>&D,int count):n(n_),N(count),S(dna_?4:20),seq(seq_),dna(dna_),model(S,freq,seq_,dna_,D){
  int L=seq[0].size();long long budget=28LL<<30;auto applylimit=[&](long long cap){budget=min(budget,(long long)((cap>(2LL<<30)?cap-(2LL<<30):cap/2)*.65));};struct rlimit rl;for(auto resource:{RLIMIT_RSS,RLIMIT_AS})if(getrlimit(resource,&rl)==0&&rl.rlim_cur!=RLIM_INFINITY)applylimit((long long)min<rlim_t>(rl.rlim_cur,LLONG_MAX));for(const char *path:{"/sys/fs/cgroup/memory.max","/sys/fs/cgroup/memory/memory.limit_in_bytes"}){ifstream cf(path);string x;if(cf>>x && !x.empty() && isdigit((unsigned char)x[0]))try{applylimit((long long)min<unsigned long long>(stoull(x),LLONG_MAX));}catch(const exception&) {}}long long maxsites=max(1LL,budget/((4LL*n-6)*4*S*(int)sizeof(float)));int lim=(int)min(n<3000?16384LL:800LL,maxsites);P=min(L,lim);V=P*4*S;sites.resize(P);for(int i=0;i<P;i++)sites[i]=sample_site(i,P,L);
  msg.resize(N);mat.resize(N);for(int u=0;u<N;u++){int deg=tree[u].nb.size();msg[u].resize(deg);mat[u].resize(deg);for(int k=0;k<deg;k++)msg[u][k].resize(V);}
  parent.resize(N);pslot.resize(N);proposal.resize(N);cerr<<"ML sites "<<P<<" states "<<S<<"\n";
 }
 int slot(int a,int b){for(int k=0;k<(int)tree[a].nb.size();k++)if(tree[a].nb[k]==b)return k;abort();}
 void orient(){fill(parent.begin(),parent.end(),-2);int root=n<N?n:0;parent[root]=-1;order.clear();order.push_back(root);for(size_t i=0;i<order.size();i++){int u=order[i];for(int v:tree[u].nb)if(v!=parent[u]){parent[v]=u;pslot[v]=slot(v,u);order.push_back(v);}}}
 void matrices(){
  #pragma omp parallel for schedule(dynamic,4)
  for(int u=0;u<N;u++)for(int k=0;k<(int)tree[u].nb.size();k++)mat[u][k]=model.matrix(tree[u].len[k]);
 }
 // Directed message is a conditional likelihood at the other endpoint of the edge.
 double compute(int u,int target,bool track=false){
  int t=slot(u,target);float *dst=msg[u][t].data();auto &M=mat[u][t];int deg=tree[u].nb.size();
  if(tree[u].leaf>=0){auto &s=seq[tree[u].leaf];uint32_t full=(1u<<S)-1;for(int p=0;p<P;p++){uint32_t mask=state_mask(s[sites[p]],dna);if(mask==full){for(int c=0;c<4;c++)for(int i=0;i<S;i++)dst[(p*4+c)*S+i]=1;}else if((mask&(mask-1))==0){int j=__builtin_ctz(mask);for(int c=0;c<4;c++)for(int i=0;i<S;i++)dst[(p*4+c)*S+i]=M[(c*S+i)*S+j];}else for(int c=0;c<4;c++)for(int i=0;i<S;i++){double z=0;for(int j=0;j<S;j++)if(mask&(1u<<j))z+=M[(c*S+i)*S+j];dst[(p*4+c)*S+i]=z;}}return 0;}
  int x=-1,y=-1;for(int k=0;k<deg;k++)if(k!=t){int v=tree[u].nb[k],q=slot(v,u);if(x<0)x=k;else y=k;}
  int vx=tree[u].nb[x],vy=tree[u].nb[y];const float *a=msg[vx][slot(vx,u)].data(),*b=msg[vy][slot(vy,u)].data();
  double scalelog=0;for(int p=0;p<P;p++){float mx=0;for(int c=0;c<4;c++){int off=(p*4+c)*S;for(int i=0;i<S;i++){double z=0;for(int j=0;j<S;j++)z+=M[(c*S+i)*S+j]*(double)a[off+j]*b[off+j];float v=dst[off+i]=z;mx=max(mx,v);}}if(mx>0){if(track)scalelog+=log(mx);for(int k=0;k<4*S;k++)dst[p*4*S+k]/=mx;}}return scalelog;
 }
 void messages(){
  orient();matrices();vector<vector<int>> levels(1);vector<int> depth(N,0);levels[0].push_back(order[0]);for(int i=1;i<N;i++){int u=order[i];depth[u]=depth[parent[u]]+1;if((int)levels.size()<=depth[u])levels.resize(depth[u]+1);levels[depth[u]].push_back(u);}
  for(int d=(int)levels.size()-1;d>0;d--){auto &lev=levels[d];
   #pragma omp parallel for schedule(dynamic,8) if(lev.size()>=32)
   for(int i=0;i<(int)lev.size();i++){int u=lev[i];compute(u,parent[u]);}}
  for(int d=1;d<(int)levels.size();d++){auto &lev=levels[d];
   #pragma omp parallel for schedule(dynamic,8) if(lev.size()>=32)
   for(int i=0;i<(int)lev.size();i++){int u=lev[i];compute(parent[u],u);}}
 }
 const float* incoming(int u,int v){return msg[v][slot(v,u)].data();}
 // Coefficients of sum_k c_k exp(lambda_k rate t) for each site/category.
 void coeff(const float*a,const float*b,const float*c,const float*d,vector<float>&co){
  co.resize(V);for(int p=0;p<P;p++)for(int cat=0;cat<4;cat++){int off=(p*4+cat)*S;double x[20]={},y[20]={};for(int i=0;i<S;i++){double ai=(double)a[off+i]*b[off+i],ci=(double)c[off+i]*d[off+i];const double *w=&model.weighted[i*S];
   #pragma omp simd
   for(int k=0;k<S;k++){x[k]+=w[k]*ai;y[k]+=w[k]*ci;}}
   for(int k=0;k<S;k++)co[off+k]=x[k]*y[k];}
 }
 pair<double,double> optimize(const vector<float>&co,double start){
  auto eval=[&](double t,bool deriv){double ex[80],f1[80],f2[80];for(int c=0;c<4;c++)for(int k=0;k<S;k++){double l=model.eval[k]*model.rates[c],v=exp(l*t);ex[c*S+k]=v;f1[c*S+k]=v*l;f2[c*S+k]=v*l*l;}double ll=0,g=0,h=0;for(int p=0;p<P;p++){double v=0,d=0,dd=0;for(int c=0;c<4;c++)for(int k=0;k<S;k++){double x=co[(p*4+c)*S+k];v+=x*ex[c*S+k];if(deriv){d+=x*f1[c*S+k];dd+=x*f2[c*S+k];}}v=max(v,1e-25);ll+=log(v);if(deriv){double z=d/v;g+=z;h+=dd/v-z*z;}}return array<double,3>{ll,g,h};};
  double t=max(.00001,min(5.,start)),bt=t;double best=eval(t,false)[0];double low=eval(.00001,false)[0];if(low>best){best=low;bt=.00001;}
  for(int it=0;it<7;it++){auto z=eval(t,true);if(z[0]>best){best=z[0];bt=t;}double step=z[2]<-1e-9?-z[1]/z[2]:(z[1]>0?.3:-.3);step=max(-.5*(t+.03),min(.5*(t+.15),step));double nt=max(.00001,min(5.,t+step));if(abs(nt-t)<1e-5)break;t=nt;}
  double v=eval(t,false)[0];if(v>best){best=v;bt=t;}return {best,bt};
 }
 // Regularized lower incomplete gamma and equal-probability category means.
 double gammap(double a,double x){if(x<=0)return 0;double fac=exp(-x+a*log(x)-lgamma(a));if(x<a+1){double z=1/a,sum=z;for(int k=1;k<1000;k++){z*=x/(a+k);sum+=z;if(abs(z)<abs(sum)*1e-14)break;}return min(1.,sum*fac);}double b=x+1-a,c=1e300,d=1/b,h=d;for(int k=1;k<1000;k++){double an=-double(k)*(k-a);b+=2;d=an*d+b;if(abs(d)<1e-300)d=1e-300;c=b+an/c;if(abs(c)<1e-300)c=1e-300;d=1/d;double delta=d*c;h*=delta;if(abs(delta-1)<1e-14)break;}return max(0.,1-fac*h);}
 void setshape(double a){double last=0;for(int k=0;k<4;k++){double upper;if(k==3)upper=1;else {double l=0,h=max(1.,a);while(gammap(a,h)<(k+1)*.25)h*=2;for(int j=0;j<55;j++){double mid=(l+h)/2;if(gammap(a,mid)<(k+1)*.25)l=mid;else h=mid;}upper=gammap(a+1,(l+h)/2);}model.rates[k]=4*(upper-last);last=upper;}}
 double likelihood(){
  orient();matrices();vector<vector<int>> levels(1);vector<int> depth(N,0);levels[0].push_back(order[0]);for(int i=1;i<N;i++){int u=order[i];depth[u]=depth[parent[u]]+1;if((int)levels.size()<=depth[u])levels.resize(depth[u]+1);levels[depth[u]].push_back(u);}double scales=0;
  for(int d=(int)levels.size()-1;d>0;d--){auto &lev=levels[d];double levelscale=0;
   #pragma omp parallel for schedule(dynamic,8) reduction(+:levelscale) if(lev.size()>=32)
   for(int i=0;i<(int)lev.size();i++){int u=lev[i];levelscale+=compute(u,parent[u],true);}scales+=levelscale;}
  int root=order[0];const float *a=incoming(root,tree[root].nb[0]),*b=incoming(root,tree[root].nb[1]),*c=incoming(root,tree[root].nb[2]);for(int p=0;p<P;p++){double x=0;for(int cat=0;cat<4;cat++)for(int i=0;i<S;i++){int off=(p*4+cat)*S+i;x+=model.pi[i]*(double)a[off]*b[off]*c[off];}scales+=log(max(x*.25,1e-300));}return scales;
 }
 void fitshape(){double best=-1e300,shape=.5;for(double a:{.125,.25,.5,1.,2.,4.,8.}){setshape(a);double ll=likelihood();if(ll>best){best=ll;shape=a;}}setshape(shape);cerr<<"Gamma shape "<<shape<<", log-likelihood "<<best<<"\n";}
 void tipcoeff(int leaf,vector<float>&co){
  int u=tree[leaf].nb[0],other[2],j=0;for(int v:tree[u].nb)if(v!=leaf)other[j++]=v;const float *a=incoming(u,other[0]),*b=incoming(u,other[1]);co.resize(V);
  for(int p=0;p<P;p++){uint32_t mask=state_mask(seq[tree[leaf].leaf][sites[p]],dna);double y[20]={};for(int k=0;k<S;k++)for(int i=0;i<S;i++)if(mask&(1u<<i))y[k]+=model.weighted[i*S+k];for(int c=0;c<4;c++){int off=(p*4+c)*S;double x[20]={};for(int i=0;i<S;i++){double ai=(double)a[off+i]*b[off+i];const double *w=&model.weighted[i*S];
   #pragma omp simd
   for(int k=0;k<S;k++)x[k]+=w[k]*ai;}
   for(int k=0;k<S;k++)co[off+k]=x[k]*y[k];}}
 }
 void search(int rounds,bool adjustshape=true){
  int stagnant=0,noimprove=0;double bestll=likelihood();auto besttree=tree;array<double,4> bestrates;copy(model.rates,model.rates+4,bestrates.begin());
  for(int round=0;round<rounds;round++){
   messages();edgeU.clear();edgeV.clear();for(int u=0;u<N;u++)if(tree[u].nb.size()==3)for(int v:tree[u].nb)if(v>u&&tree[v].nb.size()==3){edgeU.push_back(u);edgeV.push_back(v);}
   int E=edgeU.size();vector<array<double,4>> res(E); 
   #pragma omp parallel for schedule(dynamic,1)
   for(int e=0;e<E;e++){int u=edgeU[e],v=edgeV[e];int a[2],b[2],z=0;for(int x:tree[u].nb)if(x!=v)a[z++]=x;z=0;for(int x:tree[v].nb)if(x!=u)b[z++]=x;const float *A=incoming(u,a[0]),*B=incoming(u,a[1]),*C=incoming(v,b[0]),*D=incoming(v,b[1]);vector<float> co;double oldlen=tree[u].len[slot(u,v)];coeff(A,B,C,D,co);auto old=optimize(co,oldlen);coeff(A,C,B,D,co);auto x=optimize(co,oldlen);coeff(A,D,B,C,co);auto y=optimize(co,oldlen);int best=1;double gain=x.first-old.first,bl=x.second;if(y.first-old.first>gain){best=2;gain=y.first-old.first;bl=y.second;}res[e]={gain,(double)best,bl,old.second};}
   lastU=edgeU;lastV=edgeV;lastres=res;
   vector<double> tiplen(n);
   #pragma omp parallel for schedule(dynamic,1)
   for(int leaf=0;leaf<n;leaf++){vector<float> co;tipcoeff(leaf,co);tiplen[leaf]=optimize(co,tree[leaf].len[0]).second;}
   vector<int> idx(E);iota(idx.begin(),idx.end(),0);sort(idx.begin(),idx.end(),[&](int a,int b){return res[a][0]>res[b][0];});vector<char> blocked(N,0);int changes=0;
   for(int e:idx){int u=edgeU[e],v=edgeV[e];if(res[e][0]<0.05||blocked[u]||blocked[v]||(round==0&&frozen.count({u,v})))continue;int a[2],b[2],z=0;for(int x:tree[u].nb)if(x!=v)a[z++]=x;z=0;for(int x:tree[v].nb)if(x!=u)b[z++]=x;int x=a[1],y=b[(int)res[e][1]-1],ux=slot(u,x),vy=slot(v,y),xu=slot(x,u),yv=slot(y,v);double lx=tree[u].len[ux],ly=tree[v].len[vy];tree[u].nb[ux]=y;tree[u].len[ux]=ly;tree[y].nb[yv]=u;tree[v].nb[vy]=x;tree[v].len[vy]=lx;tree[x].nb[xu]=v;tree[u].len[slot(u,v)]=tree[v].len[slot(v,u)]=res[e][2];changes++;blocked[u]=blocked[v]=1;for(int w:tree[u].nb)blocked[w]=1;for(int w:tree[v].nb)blocked[w]=1;}
   // Update other internal edge lengths using the same fixed conditional messages.
   for(int e=0;e<E;e++){int u=edgeU[e],v=edgeV[e];if(!blocked[u]&&!blocked[v])tree[u].len[slot(u,v)]=tree[v].len[slot(v,u)]=res[e][3];}
   for(int leaf=0;leaf<n;leaf++){int u=tree[leaf].nb[0];if(!blocked[u]&&!blocked[leaf])tree[leaf].len[0]=tree[u].len[slot(u,leaf)]=tiplen[leaf];}
   cerr<<"ML round "<<round+1<<": "<<changes<<" NNI moves\n";if(adjustshape&&(round==2||round==7)){fitshape();stagnant=0;}else if(changes==0)stagnant++;else stagnant=0;
   double ll=likelihood();if(ll>bestll+1e-5){bestll=ll;besttree=tree;copy(model.rates,model.rates+4,bestrates.begin());noimprove=0;}else noimprove++;if((stagnant>=3&&round>=5)||noimprove>=6)break;
  }
  tree=move(besttree);copy(bestrates.begin(),bestrates.end(),model.rates);cerr<<"Best log-likelihood "<<bestll<<"\n";
 }
 void escape(){
  if(lastres.empty())return;auto backup=tree;double before=likelihood();vector<int> idx(lastres.size());iota(idx.begin(),idx.end(),0);sort(idx.begin(),idx.end(),[&](int a,int b){return lastres[a][0]>lastres[b][0];});vector<char> blocked(N,0);int count=0,cap=max(1,n/40);frozen.clear();
  for(int e:idx){int u=lastU[e],v=lastV[e];double gain=lastres[e][0];if(gain>0.05||gain < -2.0 ||blocked[u]||blocked[v]||find(tree[u].nb.begin(),tree[u].nb.end(),v)==tree[u].nb.end())continue;unsigned h=(unsigned)u*2654435761u+(unsigned)v*2246822519u;if((h&3)!=0)continue;int a[2],b[2],z=0;for(int x:tree[u].nb)if(x!=v)a[z++]=x;z=0;for(int x:tree[v].nb)if(x!=u)b[z++]=x;int x=a[1],y=b[(int)lastres[e][1]-1],ux=slot(u,x),vy=slot(v,y),xu=slot(x,u),yv=slot(y,v);double lx=tree[u].len[ux],ly=tree[v].len[vy];tree[u].nb[ux]=y;tree[u].len[ux]=ly;tree[y].nb[yv]=u;tree[v].nb[vy]=x;tree[v].len[vy]=lx;tree[x].nb[xu]=v;tree[u].len[slot(u,v)]=tree[v].len[slot(v,u)]=lastres[e][2];frozen.insert({u,v});blocked[u]=blocked[v]=1;for(int w:tree[u].nb)blocked[w]=1;for(int w:tree[v].nb)blocked[w]=1;if(++count>=cap)break;}
  if(count==0)return;cerr<<"Perturbation: "<<count<<" near-neutral moves\n";search(n>=5000?7:10,false);double after=likelihood();if(after+1e-5<before){tree=move(backup);cerr<<"Restored tree after likelihood decreased\n";}else cerr<<"Perturbation likelihood gain "<<after-before<<"\n";frozen.clear();
 }

};
