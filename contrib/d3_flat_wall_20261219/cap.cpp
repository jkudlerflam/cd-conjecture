// Validated exclusion of longer gaps. See CAP.md for all error budgets.
// Use C++17, binary64 round-to-nearest, no fast math, contraction off.
#include <algorithm>
#include <array>
#include <cassert>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <limits>
#include <string>

using std::max;
using std::min;
constexpr int maxgap=5200;
#ifdef SPARSE
constexpr int N=471,first=2;
constexpr int rivals[]={2,3,4,5,20,7,8,9,10,13,17,21,30,41,50,73,96,123,166,203};
#else
constexpr int N=316,first=3;
constexpr int rivals[]={4,7,20,105,1374,3,5,8,13,17,29,40,61,74,125,162,
                        211,296,417,594,833,1000,1301,1300};
#endif
using Row=std::array<double,N>;
Row s,r,E[maxgap+1];
struct Range { double a,b; };
using Box=std::array<Range,4>;
long long nodes,ordered,small,large,previous,adjacent;
bool free_adjacent=false;

double read_number() {
    std::uint64_t bits;
    std::cin>>bits;
    assert(std::cin);
    double x;
    std::memcpy(&x,&bits,8);
    return x;
}

void prepare() {
    static_assert(std::numeric_limits<double>::is_iec559 && sizeof(double)==8);
    assert(std::fegetround()==FE_TONEAREST);
    for (int j=0;j<N;j++) {
        s[j]=read_number();
        r[j]=read_number();
        double powers[13];
        for (double &x:powers) x=read_number();
        for (int m=first;m<=maxgap;m++) {
            double y=1;
            for (int k=0;k<13;k++) if ((m-1)&(1<<k)) y*=powers[k];
            E[m][j]=y;
        }
    }
    std::string trailer;
    std::cin>>trailer;
    assert(trailer=="certified");
}

// log(1+v), with the lower clipping and polynomial in CAP.md.
inline double log_term(double v) {
    int e=0;
    double t;
    if (std::abs(v)<=.5) t=v/(2+v);
    else {
        const double x=std::frexp(1+max(v,-1+0x1p-40),&e)*2;
        --e;
        t=(x-1)/(x+1);
    }
    const double t2=t*t;
    double w=1./33;
    for (int k=31;k>=1;k-=2) w=1./k+t2*w;
    return 2*t*w+e*0x1.62e42fefa39efp-1;
}

inline Range multiply(Range f,Range g) {
    return {min({f.a*g.a,f.a*g.b,f.b*g.a,f.b*g.b}),
            max({f.a*g.a,f.a*g.b,f.b*g.a,f.b*g.b})};
}

// +/- the product, rescaled to absolute value <=1.
// Two lower envelopes, one for each parity. Large sentinel means infinity.
constexpr double infinity=0x1p100;
void envelopes(const Box &b,Row (&out)[2],double (&score)[4]) {
    for (int j=0;j<N;j++) {
        Range c[2];
        for (int i=0;i<4;i+=2) {
            auto eval=[&](double A,double B) {
                if (A==infinity||B==infinity) return 1/(r[j]*r[j]);
                const double H=A/s[j]+B*s[j];
                return (H-r[j])/(r[j]*(r[j]*H+1));
            };
            const double l=eval(b[i].a,b[i+1].a);
            const double h=eval(b[i].b,b[i+1].b);
            c[i/2]={l,h};
            // Branching heuristic only. These weights certify nothing.
            const double u=(b[i].b-b[i].a)/s[j],v=(b[i+1].b-b[i+1].a)*s[j];
            const double wt=min(1.,s[j]*1500)*min(1.,1/(s[j]*s[j]*9));
            if (u+v==0) continue;
            score[i]+=wt*(h-l)*(.005+u/(u+v));
            score[i+1]+=wt*(h-l)*(.005+v/(u+v));
        }
        const Range x=multiply(c[0],c[1]);
        out[0][j]=x.a;
        out[1][j]=-x.b;
    }
}

double integral(const Row &q,int m) {
    double ans=0;
    for (int j=0;j<N;j++) ans+=s[j]*log_term(q[j]*E[m][j]);
    return ans;
}

// Split only at a common binary64 endpoint. End boxes include zero or infinity.
double split(Range z) {
    double x;
    if (z.a==0 && z.b==infinity) x=1;
    else if (z.a==0) x=z.b*0x1p-10;
    else if (z.b==infinity) x=z.a*0x1p10;
    else x=std::sqrt(z.a*z.b);
    assert(z.a<x && x<z.b && 0x1p-80<x && x<0x1p80);
    return x;
}

// m=0 tests the infinite tail, otherwise [m,n] has a fixed parity.
bool exclude(const Box &b,int m,int n,int depth) {
    assert(depth<170);
    if (b[0].a>b[2].b) { ++ordered; return true; }
    ++nodes;
    Row q[2];
    double score[4]={};
    envelopes(b,q,score);
    double upper=.0014;
    if (m!=0) {
        double diff=0;
        upper=0;
        int p=m&1;
        for (int j=0;j<N;j++) {
            // Moving together in m makes the log difference monotone
            // for each sign. Near sign ties use Lipschitz continuity.
            double l=q[p][j],h=-q[1-p][j];
            int a=(l>0?n:m),c=(h>0?m:n);
            diff+=s[j]*(log_term(l*E[a-2][j])-log_term(l*E[a][j]));
            upper+=s[j]*log_term(h*E[c][j]);
        }
        if (diff>1.e-9) { ++previous; return true; }
        if (first==3 && upper< -1.e-9) { ++large; return true; }
    }
    for (int k:rivals) {
        assert(k>=first);
        if (m!=0 && k>=m) continue;
        double lower=integral(q[k&1],k);
        if (lower>upper+1.e-9) { ++small; return true; }
        if (free_adjacent && k==2 && b[1].a>=1 && b[3].a>=1) {
            double fields=1/std::sqrt(b[1].a)+1/std::sqrt(b[3].a);
            double price=std::sqrt(1+fields*fields)-1.27323954473;
            double gap=upper-lower+1.e-9;
            if (price+gap*(gap<0?.04412:.04413)<-1.e-8) {
                ++adjacent; return true;
            }
        }
    }
    const int i=int(std::max_element(score,score+4)-score);
    if (m!=0 && n>m && (n-m)*7.>m*score[i]) {
        const int middle=m+2*((n-m)/4);
        return exclude(b,m,middle,depth+1) && exclude(b,middle+2,n,depth+1);
    }
    Box left=b,right=b;
    left[i].b=right[i].a=split(b[i]);
    return exclude(left,m,n,depth+1)&&exclude(right,m,n,depth+1);
}

int main() {
    prepare();
    #ifdef SPARSE
    for (int m:{256,257,252,253,63,64,41,42,45,46}) {
        nodes=ordered=small=large=previous=adjacent=0;
        Box b;
        b.fill({0,infinity});
        b[0]={0,0};
        if (m==252||m==253) b[1]={infinity,infinity};
        if (m<100) b[2]={0,0};
        if (m==41||m==42) b[3]={infinity,infinity};
        free_adjacent=(m==45||m==46);
        int last=1378-(m&1);
        if (!exclude(b,m,last,0)) return 1;
        std::cout<<"start "<<m<<" through "<<last<<" tested "<<nodes
            <<" short "<<small<<" negative "<<large<<" two shorter "<<previous
            <<" adjacent "<<adjacent<<std::endl;
    }
    #else
    for (int m:{0,1379,1380,1375,1376}) {
        nodes=ordered=small=large=previous=0;
        Box b;
        b.fill({0,infinity});
        const int n=m==0?0:maxgap-(m&1);
        if (m==1375||m==1376) b[0]={0,0};
        if (!exclude(b,m,n,0)) return 1;
        std::cout<<(m==1375||m==1376?"zero end ":"full ")<<"start "<<m<<" end "<<n<<" tested "<<nodes
                 <<" by symmetry "<<ordered<<" short witness "<<small
                 <<" negative "<<large<<" two shorter "<<previous<<std::endl;
    }
    std::cout<<"no selected length above 1378 in the XY case"<<std::endl;
    #endif
}
