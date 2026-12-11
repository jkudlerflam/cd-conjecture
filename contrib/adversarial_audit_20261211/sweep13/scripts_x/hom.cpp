// search transformation reps rho:{0..3}->T_n (maps on n points) satisfying rho(a)rho(b)=rho(c)rho(d) for pairs in same class
// (word applied left to right: state after reading word). Report first rep separating w1,w2.
#include <bits/stdc++.h>
using namespace std; int n; vector<array<int,8>> T; vector<pair<int,int>> rels; string w1,w2; long long cnt=0;
int asg[4];
bool ok(int upto){ // check relations involving letters <=upto with max letter == upto
  for(auto&r:rels){int a=r.first/4,b=r.first%4,c=r.second/4,d=r.second%4; int m=max(max(a,b),max(c,d)); if(m!=upto)continue;
    for(int x=0;x<n;x++) if(T[asg[b]][T[asg[a]][x]]!=T[asg[d]][T[asg[c]][x]]) return false;} return true;}
int img(const string&w,int x){for(char c:w)x=T[asg[c-'0']][x];return x;}
bool rec(int k){ if(k==4){cnt++; for(int x=0;x<n;x++) if(img(w1,x)!=img(w2,x)){printf("SEPARATES n=%d:",n);for(int i=0;i<4;i++){printf(" %d->[",i);for(int y=0;y<n;y++)printf("%d",T[asg[i]][y]);printf("]");}printf(" start %d: %d vs %d\n",x,img(w1,x),img(w2,x));return true;} return false;}
  for(size_t t=0;t<T.size();t++){asg[k]=t; if(ok(k)&&rec(k+1))return true;} return false;}
int main(int argc,char**argv){string cls=argv[1];w1=argv[2];w2=argv[3];n=atoi(argv[4]);
  stringstream ss(cls);string c;while(getline(ss,c,';')){vector<int>m;stringstream s2(c);string p;while(getline(s2,p,','))m.push_back((p[0]-'0')*4+p[1]-'0');for(size_t i=1;i<m.size();i++)rels.push_back({m[0],m[i]});}
  int N=1;for(int i=0;i<n;i++)N*=n; for(int t=0;t<N;t++){array<int,8>a;int x=t;for(int i=0;i<n;i++){a[i]=x%n;x/=n;}T.push_back(a);}
  if(!rec(0))printf("no separating rep in T_%d (%lld reps)\n",n,cnt);}
