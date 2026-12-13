// Exact affine-normalized check of the N=18 boundary inverse question over F_7^2.
// Compile: c++ -O3 -std=c++17 check_boundary_p7.cpp -o check_boundary_p7
// Run: ./check_boundary_p7 [n3 [n2]].
// Compile with -DCHOICES=7, 8 or 9. At odd lengths every failure must
// have a two-row cover. At length 8 no failure is allowed.
#ifndef CHOICES
#define CHOICES 7
#endif

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <cassert>
using namespace std;
using bits=uint64_t;
constexpr int p=7,N=18,P=p*p,K=CHOICES;
static_assert(7 <= K && K <= 9);
constexpr bits FULL=(1ULL<<P)-1;
constexpr bits rowmask=127;
constexpr bits colmask=FULL/rowmask;
bits maskx[P]; int ty[P],tx[P];
int linesAtPoint[P][8];
bits lineMask[56];

inline bits moveby(bits b,int q){
  int x=tx[q],y=ty[q];
  bits v=((b&maskx[q])<<x)|((b&~maskx[q])>>(7-x));
  return ((v<<y)&FULL)|(v>>(49-y));
}

struct State {
  bits dp[K+1]; int mass; int ln[56]; uint64_t used; int a[49];
  State():dp{1},mass(0),ln{},used(0),a{} {}
  bool twoRows() const {
    for(int direction=0;direction<8;direction++)
      for(int u=0;u<p;u++)for(int v=u+1;v<p;v++)
        if((used & ~(lineMask[direction*p+u]|lineMask[direction*p+v]))==0) return true;
    return false;
  }
  bool add(int q,int mult) {
    for(int l:linesAtPoint[q]) { ln[l]+=mult; if(ln[l]>9) return false; }
    used|=1ULL<<q; a[q]=mult;
    while(mult--){
      int b=min(K,++mass);
      for(int j=b;j>0;--j) dp[j]|=moveby(dp[j-1],q);
    }
    if(dp[K]==FULL) return false;
    if(mass==N) {
      if(K == 8 || !twoRows()) {
        printf("COUNTEREXAMPLE target=%d\n",__builtin_ctzll(FULL^dp[K]));
        for(int z=0;z<P;z++)if(a[z])printf("(%d,%d)^%d ",z%7,z/7,a[z]);
        printf("\n"); fflush(stdout); exit(1);
      }
      return false;
    }
    return true;
  }
};

uint64_t candidates[19],live[19],tworow_failures;
int vals[18],nlab;

void search(const State& s,int d,int lower,bool normalized){
  const int mult=vals[d]; const int top=normalized?48:7;
  for(int q=lower;q<=top;q++){
    if(s.used&(1ULL<<q))continue;
    bool nrm=normalized||q==7;
    State t=s; candidates[s.mass+mult]++;
    if(!t.add(q,mult)) {
      if(t.mass==N && t.dp[K]!=FULL && t.twoRows())tworow_failures++;
      continue;
    }
    live[t.mass]++;
    if(d+1<nlab)search(t,d+1,vals[d+1]==mult?q+1:2,nrm);
  }
}

int main(int ac,char**av){
  for(int q=0;q<P;q++){
    int x=q%7,y=q/7; tx[q]=x; ty[q]=7*y;
    maskx[q]=((1ULL<<(7-x))-1)*colmask;
    for(int m=0;m<7;m++){
      linesAtPoint[q][m]=m*7+(y-m*x+49)%7;
      lineMask[linesAtPoint[q][m]]|=1ULL<<q;
    }
    linesAtPoint[q][7]=49+x; lineMask[49+x]|=1ULL<<q;
  }
  for(int q=0;q<P;q++)for(int z=0;z<P;z++)
    if(moveby(1ULL<<z,q)!=(1ULL<<(((q%7+z%7)%7)+7*((q/7+z/7)%7))))return 3;

  for(int n3=6;n3>=0;n3--)for(int n2=(N-3*n3)/2;n2>=0;n2--){
    if((ac>1&&n3!=atoi(av[1]))||(ac>2&&n2!=atoi(av[2])))continue;
    int n1=N-3*n3-2*n2; nlab=n3+n2+n1;
    for(int d=0;d<nlab;d++) vals[d]=(d<n3?3:(d<n3+n2?2:1));
    State s; if(!s.add(0,vals[0]) || !s.add(1,vals[1]))return 2;
    fill(candidates,candidates+19,0); fill(live,live+19,0); tworow_failures=0;
    search(s,2,2,false);
    uint64_t total=0;for(int m=0;m<=18;m++)total+=candidates[m];
    printf("n3=%d n2=%d n1=%d candidates=%llu terminal_two_row_failures=%llu no non-two-row failure\n",
      n3,n2,n1,(unsigned long long)total,(unsigned long long)tworow_failures);
    fflush(stdout);
  }
}
