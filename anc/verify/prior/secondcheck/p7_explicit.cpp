// Exact exhaustive search after affine normalization, p=7, N=19.
// Compile with g++ -O3 -std=c++17 p7_explicit.cpp -o p7 ; run ./p7 [n3 [n2]].
// A distinct point (x,y) is numbered x+7*y. Indices are zero based.
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <cassert>
using namespace std;
using bits=uint64_t;
constexpr int p=7,N=19,h=3,P=p*p;
constexpr bits FULL=(1ULL<<P)-1;
constexpr bits row=127;
constexpr bits col=FULL/row;
bits maskx[P];int ty[P],tx[P];
int lines[P][8];
inline bits moveby(bits b,int q){
  int x=tx[q],y=ty[q];bits v=((b&maskx[q])<<x)|((b&~maskx[q])>>(7-x));
  return ((v<<y)&FULL)|(v>>(49-y));
}
struct State {bits dp[10];int mass;int ln[56];uint64_t used;int a[49];
  State():dp{1},mass(0),ln{},used(0),a{} {}
  bool add(int q,int mult) {
    for(int l:lines[q]){ln[l]+=mult;if(ln[l]>10)return false;}
    used|=1ULL<<q;a[q]=mult;
    while(mult--){
      int b=min(9,++mass);
      for(int j=b;j>0;--j)dp[j]|=moveby(dp[j-1],q);
    }
    if(mass<8)return true;
    // Any full j-sum covers [j,j+19-mass] in the final sequence by padding.
    int lo=6;
    for(int j=1;j<=min(lo,9);j++)if(dp[j]==FULL)lo=max(lo,j+N-mass+1);
    if(lo>9)return false;
    if(mass==N){
      printf("COUNTEREXAMPLE k=%d target=%d\n",lo,__builtin_ctzll(FULL^dp[lo]));
      for(int q1=0;q1<P;q1++)if(a[q1])printf("(%d,%d)^%d ",q1%7,q1/7,a[q1]);
      printf("\n");fflush(stdout);exit(1);
    }
    return true;
  }
};
uint64_t counts[20],live[20];int vals[20],nlab;
void search(const State& s,int d,int lower,bool normalized){
  const int mult=vals[d]; const int top=normalized?48:7;
  for(int q=lower;q<=top;q++){
    if(s.used&(1ULL<<q))continue;
    bool nrm=normalized||q==7;
    State t=s;counts[s.mass+mult]++;
    if(!t.add(q,mult))continue;
    live[t.mass]++;
    // Labels are ordered by multiplicity first. Until the first off-axis
    // point, only x-axis points and the fixed (0,1) have to be considered.
    // When this pivot has been placed, points of equal multiplicity on the
    // x-axis may have been skipped if lower resets, which only duplicates.
    if(d+1<nlab)search(t,d+1,vals[d+1]==mult?q+1:2,nrm);
  }
}
int main(int ac,char**av){
  for(int q=0;q<P;q++){
    int x=q%7,y=q/7;tx[q]=x;ty[q]=7*y;maskx[q]=((1ULL<<(7-x))-1)*col;
    for(int m=0;m<7;m++)lines[q][m]=m*7+(y-m*x+49)%7;
    lines[q][7]=49+x;
  }
  for(int q=0;q<P;q++)for(int z=0;z<P;z++)if(moveby(1ULL<<z,q)!=
      (1ULL<<(((q%7+z%7)%7)+7*((q/7+z/7)%7)))) return 3;
  for(int n3=6;n3>=0;n3--)for(int n2=(N-3*n3)/2;n2>=0;n2--){
    if((ac>1&&n3!=atoi(av[1]))||(ac>2&&n2!=atoi(av[2])))continue;
    int n1=N-3*n3-2*n2;nlab=n3+n2+n1;
    for(int d=0;d<nlab;d++)vals[d]=(d<n3?3:(d<n3+n2?2:1));
    State s; if(!s.add(0,vals[0]) || !s.add(1,vals[1])) return 2;
    fill(counts,counts+20,0);fill(live,live+20,0);
    search(s,2,2,false);uint64_t total=0;for(int m=0;m<=19;m++)total+=counts[m];
    printf("n3=%d n2=%d n1=%d candidates=%llu leaves=%llu no failure\n",n3,n2,n1,
       (unsigned long long)total,(unsigned long long)counts[19]);fflush(stdout);
  }
}
