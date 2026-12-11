// bidirectional BFS on words over {0..3}, OBC, length L<=31; moves: replace adjacent pair by another pair of same class.
// usage: bb 'cl;cl;..' w1 w2 logcap   -> prints SAME + path, or DIFFERENT, or CAP
#include <bits/stdc++.h>
using namespace std; typedef uint64_t u64;
int L; vector<int> alt[16];
u64 CAP; u64 *K,*V; u64 MASK; const u64 EMPTY=~0ULL;
static inline u64 hsh(u64 x){x^=x>>33;x*=0xff51afd7ed558ccdULL;x^=x>>33;x*=0xc4ceb9fe1a85ec53ULL;x^=x>>33;return x;}
// returns pointer to slot; inserted flag
static inline u64* find(u64 k,bool &ins,u64 v){u64 i=hsh(k)&MASK;while(true){if(K[i]==EMPTY){K[i]=k;V[i]=v;ins=true;return &V[i];}if(K[i]==k){ins=false;return &V[i];}i=(i+1)&MASK;}}
static inline u64* get(u64 k){u64 i=hsh(k)&MASK;while(true){if(K[i]==EMPTY)return 0;if(K[i]==k)return &V[i];i=(i+1)&MASK;}}
u64 enc(const string&s){u64 x=0;for(char c:s)x=x*4+(c-'0');return x;}
string dec(u64 x){string s(L,'0');for(int i=L-1;i>=0;i--){s[i]='0'+(x&3);x>>=2;}return s;}
vector<u64> path(u64 x){vector<u64> p;p.push_back(x);while(true){u64 v=*get(x)&((1ULL<<62)-1);if(v==x)break;x=v;p.push_back(x);}return p;}
int main(int argc,char**argv){
  string cls=argv[1]; string w1=argv[2],w2=argv[3]; int lc=atoi(argv[4]); L=w1.size();
  {stringstream ss(cls);string c;while(getline(ss,c,';')){vector<int> m;stringstream s2(c);string p;while(getline(s2,p,','))m.push_back((p[0]-'0')*4+(p[1]-'0'));for(int a:m)for(int b:m)if(a!=b)alt[a].push_back(b);}}
  CAP=1ULL<<lc;MASK=CAP-1;K=(u64*)malloc(CAP*8);V=(u64*)malloc(CAP*8);memset(K,0xff,CAP*8);
  u64 a=enc(w1),b=enc(w2);bool ins; u64 SIDE=1ULL<<62;
  *find(a,ins,a)=a; *find(b,ins,b)=b|SIDE;
  vector<u64> fr[2]={{a},{b}}; u64 cnt[2]={1,1}; u64 tot=2;
  while(fr[0].size()&&fr[1].size()){
    int s=(cnt[0]<=cnt[1])?0:1; vector<u64> nf; u64 sb=s?SIDE:0;
    for(u64 x:fr[s]){
      for(int i=0;i+1<L;i++){int sh=2*(L-2-i);int p=(x>>sh)&15; for(int q:alt[p]){u64 y=(x&~(15ULL<<sh))|((u64)q<<sh);
        u64*v=find(y,ins,x|sb); if(ins){nf.push_back(y);tot++;if(tot>CAP*0.7){printf("CAP %llu %llu\n",(unsigned long long)cnt[0],(unsigned long long)cnt[1]);return 0;}}
        else if(((*v)&SIDE)!=sb){ // meet
          vector<u64> p1=path(s?y:x), p2=path(s?x:y); reverse(p1.begin(),p1.end());
          printf("SAME pathlen %zu states %llu\n",p1.size()+p2.size()-1,(unsigned long long)tot);
          for(u64 z:p1)printf("%s\n",dec(z).c_str());for(u64 z:p2)printf("%s\n",dec(z).c_str());return 0;}
      }}}
    cnt[s]+=nf.size(); fr[s].swap(nf); fprintf(stderr,"side %d cnt %llu %llu\n",s,(unsigned long long)cnt[0],(unsigned long long)cnt[1]);
  }
  printf("DIFFERENT exhausted %llu %llu\n",(unsigned long long)cnt[0],(unsigned long long)cnt[1]);
}
