// Standalone finite checks for trace-lift.tex. Requires C++17, no dependencies.
// All field elements are integers encoding base-p polynomial coefficients.
// A candidate modulus is accepted only after its indeterminate generates
// p^m - 1 distinct units. Matrix rank is measured after scalar extension.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>
using namespace std;
using i64 = int64_t;
using u64 = uint64_t;
using Mat = array<int,9>;
using Vec = vector<int>;
static void require(bool ok,const string &msg){ if(!ok) throw runtime_error(msg); }
static i64 ipow(i64 p,int n){ i64 v=1; for(int j=0;j<n;j++) v*=p; return v; }
static vector<int> prime_divisors(int n){
    vector<int> a;
    for(int p=2;p*p<=n;p++) if(n%p==0){ a.push_back(p); while(n%p==0)n/=p; }
    if(n>1)a.push_back(n);
    return a;
}
struct Field {
    int p,m,Q,half,poly;
    Vec exp_table,log_table,low_sum;
    int slowadd(int a,int b) const {
        if(p==2) return a^b;
        int c=0,base=1;
        while(a||b){ c+=((a%p+b%p)%p)*base; a/=p; b/=p; base*=p; }
        return c;
    }
    int digitmul(int a,int c) const {
        int r=0;
        while(c-->0) r=slowadd(r,a);
        return r;
    }
    int xmul(int a) const {
        int q=a*p/Q;
        int u=a*p%Q;
        return q?slowadd(u,digitmul(poly,p-q)):u;
    }
    int slowmul(int a,int b) const {
        int c=0;
        while(b){ c=slowadd(c,digitmul(a,b%p)); a=xmul(a); b/=p; }
        return c;
    }
    int slowpower(int a,int n) const {
        int c=1;
        while(n){if(n&1)c=slowmul(c,a);a=slowmul(a,a);n>>=1;}
        return c;
    }
    Field(int p_,int m_):p(p_),m(m_),Q(ipow(p,m)),half(ipow(p,(m+1)/2)),poly(1){
        require(Q>p&&Q<=1100000,"field bound exceeded");
        auto factors=prime_divisors(Q-1);
        for(;poly<Q;poly++){
            if(poly%p==0||slowpower(p,Q-1)!=1)continue;
            bool ok=true;
            for(int f:factors)if(slowpower(p,(Q-1)/f)==1)ok=false;
            if(ok)break;
        }
        require(poly<Q,"failed to find primitive polynomial");
        exp_table.resize(2*Q);log_table.assign(Q,-1);
        int a=1;
        for(int i=0;i<Q-1;i++){
            require(a!=0&&log_table[a]==-1,"incomplete cycle");
            exp_table[i]=exp_table[i+Q-1]=a;log_table[a]=i;a=xmul(a);
        }
        require(a==1,"cycle period");
        if(p!=2){
            low_sum.resize(half*half);
            for(int i=0;i<half;i++)for(int j=0;j<half;j++)
                low_sum[i*half+j]=slowadd(i,j);
        }
    }
    int add(int a,int b) const{
        if(p==2)return a^b;
        return low_sum[(a%half)*half+b%half]+half*low_sum[(a/half)*half+b/half];
    }
    int mul(int a,int b)const{return (!a||!b)?0:exp_table[log_table[a]+log_table[b]];}
    int neg(int a)const{return p==2?a:mul(a,p-1);}
    int sub(int a,int b)const{return p==2?(a^b):add(a,neg(b));}
    int powr(int a,i64 n)const{
        if(n==0)return 1;
        if(!a){if(n<0)throw runtime_error("inverse of zero");return 0;}
        i64 k=log_table[a]*(n%(Q-1))%(Q-1);
        if(k<0)k+=Q-1;
        return exp_table[k];
    }
    int inv(int a)const{if(!a)throw runtime_error("division by zero");return exp_table[Q-1-log_table[a]];}
    int divi(int a,int b)const{return mul(a,inv(b));}
    bool belongs(int a,int size)const{return a==0||log_table[a]%((Q-1)/(size-1))==0;}
    int primitive(int size) const{require((Q-1)%(size-1)==0,"invalid subfield");return exp_table[(Q-1)/(size-1)];}
    Vec elems(int size,bool zero=false)const{
        Vec out;
        if(zero)out.push_back(0);
        int d=(Q-1)/(size-1);
        for(int j=0;j<size-1;j++)out.push_back(exp_table[j*d]);
        return out;
    }
    Vec basis(int deg)const{
        int a=primitive(ipow(p,deg));Vec out;
        for(int i=0;i<deg;i++)out.push_back(powr(a,i));
        return out;
    }
    int trace(int x,int size,int n)const{
        int z=0;
        for(int i=0;i<n;i++){z=add(z,x);x=powr(x,size);}
        return z;
    }
    Mat addmat(const Mat&a,const Mat&b)const{
        Mat z{};
        for(int i=0;i<9;i++)z[i]=add(a[i],b[i]);
        return z;
    }
    Mat multmat(const Mat&a,const Mat&b)const{
        Mat z{};
        for(int i=0;i<3;i++)for(int j=0;j<3;j++)for(int k=0;k<3;k++)
            z[3*i+j]=add(z[3*i+j],mul(a[3*i+k],b[3*k+j]));
        return z;
    }
    int minor(int a,int b,int c,int d)const{return sub(mul(a,d),mul(b,c));}
    int matrixrank(const Mat&v)const{
        const int d0=minor(v[4],v[5],v[7],v[8]);
        const int d1=minor(v[3],v[5],v[6],v[8]);
        const int d2=minor(v[3],v[4],v[6],v[7]);
        int det=add(sub(mul(v[0],d0),mul(v[1],d1)),mul(v[2],d2));
        if(det)return 3;
        if(d0||d1||d2)return 2;
        for(int i=1;i<3;i++)for(int j=0;j<3;j++){
            int k=(j+1)%3;
            if(minor(v[j],v[k],v[3*i+j],v[3*i+k]))return 2;
        }
        for(int x:v)if(x)return 1;
        return 0;
    }
    Vec flatten(const Mat &v)const{
        Vec z;z.reserve(9*m);
        for(int a:v)for(int i=0;i<m;i++){z.push_back(a%p);a/=p;}
        return z;
    }
};
struct Span{
    int p;
    map<int,Vec> rows;
    explicit Span(int p_):p(p_){}
    Vec reduce(Vec v)const{
        for(const auto& kv:rows){
            int i=kv.first,c=v[i];
            if(!c)continue;
            const Vec&u=kv.second;
            if(p==2){for(size_t j=i;j<v.size();j++)v[j]^=u[j];}
            else{for(size_t j=i;j<v.size();j++)v[j]=(v[j]+(p-c)*u[j])%p;}
        }
        return v;
    }
    bool push(Vec v){
        v=reduce(std::move(v));
        for(size_t i=0;i<v.size();i++)if(v[i]){
            int scale=1;
            while(scale*v[i]%p!=1)scale++;
            for(int &x:v)x=x*scale%p;
            rows.emplace(int(i),std::move(v));return true;
        }
        return false;
    }
    int dim()const{return int(rows.size());}
};
struct Instance:Field {
    int e,q,s,E,K,L,H,tau,y,z,w,F0,h,xi;
    int N(int a)const{return powr(a,(L-1)/(E-1));}
    int pert(int a,int z0)const{return sub(a,mul(z0,trace(a,q,3)));}
    int shift(int a,int n)const{
        n=((n%3)+3)%3;
        for(int i=0;i<n;i++)a=powr(a,tau);
        return a;
    }
    bool goodw(int w0,int z0,int f0,int a=1)const{
        return w0&&belongs(mul(powr(f0,a),mul(z0,N(w0))),q);
    }
    Instance(int pp,int ee,int ss,bool reverse=false):
        Field(pp,ee*lcm(6,2*ss)),e(ee),q(ipow(p,e)),s(ss),E(q*q),K(E*q),L(K*K),H(ipow(E,s)),
        tau(reverse?E*E:E),y(ss==1?1:primitive(H)),z(0),w(0),F0(powr(neg(y),(H-1)/(E-1))),h(0),xi(0){
        for(int a:elems(E))if(!belongs(a,q)&&trace(a,q,2)==1){z=a;break;}
        for(int a:elems(L))if(goodw(a,z,F0)){w=a;break;}
        for(int a:elems(E))if(trace(a,q,2)==0){h=a;break;}
        for(int a:elems(H)){
            bool ok=true;
            for(int j=0;j<s;j++)if(trace(mul(a,powr(y,j)),E,s)!=(j==0)){ok=false;break;}
            if(ok){xi=a;break;}
        }
        require(xi&&w&&z&&h&&belongs(F0,E),"bad parameters");
    }
    int z2()const{return powr(z,q);}
    int w2()const{return mul(inv(F0),shift(inv(w),-s));}
    Mat term(int a,int j)const{
        Mat out{};
        for(int i=0;i<3;i++)out[3*i+(i+j)%3]=mul(shift(a,i),powr(y,(i+j)/3));
        return out;
    }
    vector<Mat> gen(int distance_index)const{
        vector<Mat> out;
        int zs=distance_index==1?z:z2();
        int ws=distance_index==1?w:w2();
        require(goodw(ws,zs,F0,distance_index),"dual weight");
        for(int a:basis(3*e))out.push_back(term(a,0));
        for(int j=1;j<distance_index*s;j++)
            for(int a:basis(6*e))out.push_back(term(a,j));
        for(int a:basis(3*e))out.push_back(term(mul(ws,pert(a,zs)),distance_index*s));
        return out;
    }
    void spaces(const vector<Mat>&A,const vector<Mat>&B)const{
        Span sp(p),spb(p),inside(p),alg(p);
        for(auto v:A)sp.push(flatten(v));
        for(auto v:B)spb.push(flatten(v));
        require(sp.dim()==6*e*s&&spb.dim()==12*e*s,"space dimension");
        inside=sp;
        for(auto v:A){for(int &a:v)a=mul(a,z);inside.push(flatten(v));}
        require(inside.dim()==6*e*(s+1),"E-span");
        for(auto &a:A)for(auto &b:B){
            Mat m0=multmat(a,b);
            int tr=add(add(m0[0],m0[4]),m0[8]);
            require(belongs(tr,H)&&trace(mul(mul(h,xi),tr),q,2*s)==0,"trace duality");
        }
        auto idim=[&](bool right){
            Span equations(p);
            for(auto &a:A){
                Vec col;
                for(auto &b:A){
                    Vec resid=sp.reduce(flatten(right?multmat(b,a):multmat(a,b)));
                    col.insert(col.end(),resid.begin(),resid.end());
                }
                equations.push(std::move(col));
            }
            return sp.dim()-equations.dim();
        };
        int left=idim(false),right=idim(true);
        require(left==e&&right==e,"prime idealizer dimensions");
        if(s>=2){
            // LX is contained in the code. All products (bX)X^{j-1}
            // therefore belong to the generated algebra.
            for(int b:basis(6*e)){
                Mat v=term(b,1);
                for(int j=1;j<=3*s;j++){
                    alg.push(flatten(v));
                    v=multmat(v,term(1,1));
                }
            }
            require(alg.dim()==18*e*s,"full generated algebra");
        }
        cout<<"  prime dimensions C1,C2 = "<<sp.dim()<<","<<spb.dim()
            <<"   E-closed part = "<<2*sp.dim()-inside.dim()
            <<"   idealizers = "<<left<<","<<right
            <<"   trace duality OK";
        if(s>=2)cout<<"   generated algebra = "<<alg.dim();
        cout<<"\n";
    }
    void ranks(const vector<Mat>&G,int a,i64 limit)const{
        // Recursion over all prime coefficients. For large spaces, use a
        // deterministic xorshift stream instead. No samples are called exhaustive.
        i64 count=1;
        for(size_t i=0;i<G.size()&&count<=limit;i++)count*=p;
        array<i64,4> hist{};
        if(count<=limit){
            auto rec=[&](auto &&self,Mat v,int j)->void{
                if(j==int(G.size())){hist[matrixrank(v)]++;return;}
                for(int b=0;b<p;b++){
                    if(b)v=addmat(v,G[j]);
                    self(self,v,j+1);
                }
            };
            rec(rec,Mat{},0);
            require(hist[0]==1&&accumulate(hist.begin(),hist.end(),i64(0))==count,"word count");
            if(a==2)require(hist[2]==(i64(H)*H+H+1)*(i64(H)*H*H-1),"rank two distribution");
        }else{
            u64 seed=0x435950544fULL+Q+e+100*s+tau;
            for(int t=0;t<32768;t++){
                Mat v{};
                for(const auto &g:G){
                    seed^=seed<<13; seed^=seed>>7; seed^=seed<<17;
                    for(int b=int(seed%p);b>0;b--)v=addmat(v,g);
                }
                hist[matrixrank(v)]++;
            }
        }
        require(hist[1]==0&&(a!=1||hist[2]==0),"rank bound");
        cout<<"  C"<<a<<(count<=limit?" exhaustive":" sample")<<" ranks 0,1,2,3 = "
            <<hist[0]<<","<<hist[1]<<","<<hist[2]<<","<<hist[3]<<"\n";
    }
    int canonical_root(int r)const{
        int v=r;
        for(int j=1;j<s;j++){r=powr(r,E);v=min(v,r);}
        return v;
    }
    int coset(int a)const{
        return log_table[a]/((Q-1)/(L-1))%(K+1);
    }
    int rep(int c)const{return exp_table[c*((Q-1)/(L-1))];}
    int stabilizer()const{
        int ans=0;
        for(int j=0;j<6*e;j++){
            i64 th=ipow(p,j);
            if(powr(z,th)!=z)continue;
            for(int c:elems(E)){
                if(canonical_root(divi(powr(y,th),c))!=canonical_root(y))continue;
                if(s%3==0&&coset(w)!=coset(mul(powr(w,th),powr(c,s/3))))continue;
                ans++;
            }
        }
        return ans;
    }
    i64 aut()const{
        return i64(stabilizer())*(H-1)*(s%3==0?i64(q-1)*(L-1)/(E-1):K-1);
    }
    void census()const{
        // F is represented by the least integer among its conjugate roots.
        // Count fixed points and orbit sizes, with independent Burnside check.
        Vec Z,roots;
        for(int a:elems(E))if(!belongs(a,q)&&trace(a,q,2)==1)Z.push_back(a);
        for(int a:elems(H)){
            bool full=true;
            int t=a;
            for(int j=1;j<s;j++){t=powr(t,E);if(t<=a){full=false;break;}}
            if(full)roots.push_back(a);
        }
        auto cs=elems(E);
        using Key=array<int,3>;
        set<Key> unseen;
        for(int r:roots)for(int zz:Z){
            int f0=powr(neg(r),(H-1)/(E-1));
            if(s%3!=0)unseen.insert({r,zz,0});
            else for(int j=0;j<=K;j++)if(goodw(rep(j),zz,f0))unseen.insert({r,zz,j});
        }
        int total=int(unseen.size()),orbits=0;
        require(total==int(roots.size()*Z.size())*(s%3==0?E-q+1:1),"parameter count");
        i64 fixed_count=0;
        map<int,int> sizes;
        auto image=[&](Key a,int j,int c){
            i64 theta=ipow(p,j);
            return Key{canonical_root(divi(powr(a[0],theta),c)),powr(a[1],theta),
                s%3==0?coset(mul(powr(rep(a[2]),theta),powr(c,s/3))):0};
        };
        for(auto a:unseen)for(int j=0;j<6*e;j++)for(int c:cs)
            fixed_count+=image(a,j,c)==a;
        while(!unseen.empty()){
            auto a=*unseen.begin();
            set<Key> orb;
            for(int j=0;j<6*e;j++)for(int c:cs)orb.insert(image(a,j,c));
            for(auto b:orb)require(unseen.erase(b)==1,"orbits disjoint");
            orbits++;sizes[int(orb.size())]++;
        }
        require(fixed_count==i64(orbits)*(6*e)*(E-1),"Burnside check");
        cout<<"  parameters = "<<total<<"   Knuth orbits = "<<orbits<<"   orbit-size counts";
        for(auto kv:sizes)cout<<"  "<<kv.first<<"x"<<kv.second;
        cout<<"   Burnside OK\n";
    }
    void normalizer2()const{
        // Independent representation when s=2. The two multiplication fields
        // L and H generate Omega=F_{q^12}. P normalizes both and acts as
        // lambda times a prime Frobenius on Omega. PR is H-linear and
        // normalizes Omega. Its Frobenius must be trivial since the middle
        // coefficient is the only one with dimension six over k.
        require(s==2&&Q==H*H*H,"s=2 representation size");
        auto sig=[&](int v,int j){
            j=(j*(tau==E?2:1))%3;
            while(j-->0)v=powr(v,H);
            return v;
        };
        int gamma=p;
        require(sig(primitive(L),1)==shift(primitive(L),1),"companion on L");
        require(mul(mul(gamma,sig(gamma,1)),sig(gamma,2))==y,"shift cube");
        int g2=mul(gamma,sig(gamma,1));
        Vec high;
        vector<char> occurs(Q,false);
        for(int b:elems(K,true))occurs[mul(mul(w,g2),pert(b,z))]=true;
        for(int b:basis(3*e))high.push_back(mul(mul(w,g2),pert(b,z)));
        i64 count=0;
        const auto Ds=elems(K);
        for(int i=0;i<m;i++){
            i64 theta=ipow(p,i);
            Vec high_theta;
            for(int v:high)high_theta.push_back(powr(v,theta));
            for(int u=0;u<(Q-1)/(H-1);u++){
                int lambda=exp_table[u];
                int a=divi(mul(lambda,powr(gamma,theta)),mul(gamma,sig(lambda,1)));
                if(!belongs(a,L))continue;
                int b=divi(lambda,sig(lambda,2));
                for(int d:Ds){
                    int factor=mul(b,sig(d,2));
                    bool ok=true;
                    for(int v:high_theta)if(!occurs[mul(factor,v)]){ok=false;break;}
                    if(ok)count+=H-1;
                }
            }
        }
        require(count==aut(),"s=2 direct stabilizer");
        cout<<"  direct semilinear normalizer count = "<<count<<"   multiplication-field model OK\n";
    }
    void normalizer3()const{
        // When s=3, H and L coincide as abstract fields but act by scalars
        // and twisted diagonals respectively. A simultaneous normalizer P
        // over the prime field is a Frobenius followed by a cyclic permutation
        // and diagonal scaling. PR has to be diagonal since it normalizes
        // L and the two nontrivial cyclic diagonals form the distinguished B.
        require(s==3&&H==L&&Q==L,"s=3 representation size");
        using Triple=array<int,3>;
        set<Triple> diag;
        for(int a:elems(K,true)) for(int b:elems(K,true)){
            int c=mul(w,pert(b,z));
            Triple v{};
            for(int i=0;i<3;i++)v[i]=add(shift(a,i),mul(y,shift(c,i)));
            diag.insert(v);
        }
        require(int(diag.size())==L,"twisted diagonal cardinality");
        vector<Triple> A;
        for(const Mat&v:gen(1))if(v[0])A.push_back({v[0],v[4],v[8]});
        require(int(A.size())==6*e,"twisted diagonal prime basis");
        i64 count=0;
        for(int i=0;i<6*e;i++)for(int rot=0;rot<3;rot++){
            i64 th=ipow(p,i);
            vector<Triple> valid;
            for(auto d:diag)if(d[0]){
                bool ok=true;
                for(auto a:A){
                    Triple b{};
                    for(int r=0;r<3;r++)b[r]=mul(powr(a[(r+rot)%3],th),d[r]);
                    if(!diag.count(b)){ok=false;break;}
                }
                if(ok)valid.push_back(d);
            }
            if(valid.empty())continue;
            for(int u1=1;u1<L;u1++)for(int u2=1;u2<L;u2++){
                Triple u{1,u1,u2};
                Triple coeff[3];
                for(int j=1;j<=2;j++)for(int r=0;r<3;r++){
                    int col=(r+j)%3;
                    int before=((r+rot)%3+j>=3)?powr(y,th):1;
                    int after=(r+j>=3)?y:1;
                    coeff[j][r]=divi(mul(u[r],before),mul(u[col],after));
                }
                for(auto d:valid){
                    bool ok=true;
                    for(int j=1;j<=2&&ok;j++){
                        int a=mul(coeff[j][0],d[j]);
                        for(int r=1;r<3;r++){
                            a=shift(a,1);
                            if(a!=mul(coeff[j][r],d[(r+j)%3])){ok=false;break;}
                        }
                    }
                    if(ok)count+=H-1;
                }
            }
        }
        require(count==aut(),"s=3 direct stabilizer");
        cout<<"  direct semilinear normalizer count = "<<count<<"   diagonal model OK\n";
    }
    void run(i64 limit,bool orbits,bool direct)const{
        cout<<"q="<<q<<" s="<<s<<" tau="<<tau<<" Omega="<<p<<"^"<<m
            <<" modulus="<<ipow(p,m)+poly<<" y="<<y<<" F0="<<F0<<" z="<<z<<" w="<<w<<"\n";
        auto A=gen(1),B=gen(2);
        spaces(A,B);
        ranks(A,1,limit);ranks(B,2,limit);
        if(s>=2){
            cout<<"  admissible automorphism pairs = "<<stabilizer()<<"   autotopism order = "<<aut()<<"\n";
            if(orbits)census();
            if(direct&&s==2)normalizer2();
            if(direct&&s==3)normalizer3();
        }
        cout.flush();
    }
};
int main(int argc,char**argv){
    try{
        const bool quick=argc==2&&string(argv[1])=="--quick";
        require(argc==1||quick,"usage: verify [--quick]");
        const i64 limit=quick?100000:390000000;
        Instance(2,1,1).run(limit,false,false);
        Instance(2,1,2).run(limit,true,true);
        Instance(2,1,3).run(limit,true,true);
        Instance(2,1,6,true).run(limit,true,false);
        Instance(3,1,1,true).run(limit,false,false);
        Instance(3,1,2,true).run(limit,true,true);
        Instance(3,1,3).run(limit,true,!quick);
        Instance(2,2,3,true).run(limit,!quick,false);
        Instance(5,1,3).run(limit,false,false);
        Instance(7,1,3,true).run(limit,false,false);
        Instance(2,3,3).run(limit,false,false);
        Instance(3,2,3,true).run(limit,false,false);
        cout<<"All finite checks passed.\n";
    }catch(const exception&e){
        cerr<<"CHECK FAILED: "<<e.what()<<"\n";return 1;
    }
}
