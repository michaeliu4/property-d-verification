// Exhaustive heaviest-line search. Compile with -std=c++17 -O3.
// g++ -std=c++17 -O3 -DPRIME=7 line.cpp -o /tmp/line7
// /tmp/line7 [support_cap [first_row_weight [last_row_weight]]]
#include <cstdlib>
#include <cstdio>
#include <algorithm>
#include <cstdint>
#include <array>
using namespace std;
#ifndef PRIME
#define PRIME 7
#endif
constexpr int p=PRIME,h=(p-1)/2,N=6*h+1, K=3*h, P=p*p, full=(1<<p)-1;
static_assert(p==7 || p==11 || p==13 || p==17);
using bits=conditional_t<(p<=7),uint8_t,conditional_t<(p<=13),uint16_t,uint32_t>>;
using layer=array<bits,p>;
struct Set {
  layer B[K+1];
  Set(): B{} { B[0][0]=1; }
};
// R[m][x] is translation by x of the subset m of F_p.
bits R[full+1][p];
int residue[P][p]; // x + a y
int cnt[p][p];      // masses on all nonhorizontal lines
int row[p],wt[P];  // horizontal masses, point multiplicities
int M,cap,max_support;
using count_t=unsigned long long;
count_t seeds,tries,rejects,pruned,terminal,expanded;
void extend(Set& t,const Set& s,int q,int b,int mass){
  t=s;
  int x=q%p,y=q/p;
  for(int a=1;a<=b;++a){
    int dx=x*a%p,dy=y*a%p;
    for(int k=0;k<=min(K-a,mass);++k){
      for(int j=0;j<p;++j)t.B[k+a][(j+dy)%p]|=R[s.B[k][j]][dx];
    }
  }
}
bool all(const layer& B){
  int match=full;
  for(bits v:B)match&=v;
  return match==full;
}
#ifdef FAST
// Test just the required layers first. At most branches the recursive state
// never has to be made. Formula is exactly the one used in extend.
bool enough(const Set& s,int q,int b,int mass){
  int x=q%p,y=q/p;
  for(int k=2*h;k<=max(2*h,K-N+mass+b);k++){
    for(int j=0;j<p;j++){
      int mask=s.B[k][j];
      for(int a=1;mask!=full && a<=b;a++){
        mask|=R[s.B[k-a][(j+p-y*a%p)%p]][x*a%p];
      }
      if(mask!=full)return false;
    }
  }
  return true;
}
#endif
void search(const Set& s,int mass,int support,int ceiling,int first){
  // Cover [2h,3h] using full consecutive layers beginning at 2h, then padding.
  int j=2*h;
  while(j<=K && all(s.B[j]))++j;
  if(j>2*h && j-1+N-mass>=K){
    if(mass==N)terminal++;else pruned++;
    return;
  }
  if(mass==N){
    printf("FAIL k=%d M=%d\n",j,M);
    for(int i=0;i<P;i++)if(wt[i])
      printf("  (%d,%d)^%d\n",i%p,i/p,wt[i]);
    exit(1);
  }
  ++expanded;
  const int remain=N-mass;
  int need=(remain+max_support-support-1)/(max_support-support);
  for(int b=min(ceiling,remain);b>=need;--b){
    for(int q=(b==ceiling?first:p+1);q<P;++q){
      int y=q/p;
      if(wt[q] || b+row[y]>M)continue;
      if(b==1 && P-q<remain)break;
      tries++;
      bool ok=true;
      for(int a=0;a<p;a++)if(cnt[a][residue[q][a]]+b>M){ok=false;break;}
      if(!ok){rejects++;continue;}
#ifdef FAST
      if(enough(s,q,b,mass)){
        if(mass+b==N)terminal++;else pruned++;
        continue;
      }
#endif
      wt[q]=b; row[y]+=b;
      for(int a=0;a<p;a++)cnt[a][residue[q][a]]+=b;
      Set t;extend(t,s,q,b,mass);
      search(t,mass+b,support+1,b,q+1);
      for(int a=0;a<p;a++)cnt[a][residue[q][a]]-=b;
      row[y]-=b; wt[q]=0;
    }
  }
}
bool canonical(){
  // choose lexicographically greatest vector among all affine relabelings on the line
  for(int a=1;a<p;a++)for(int b=0;b<p;b++){
    for(int i=0;i<p;i++){
      int u=wt[(a*i+b)%p];
      if(wt[i]>u)break;
      if(wt[i]<u)return false;
    }
  }
  return true;
}
void enumerate_line(int x,int r,int supp){
  if(x<p){
    int l=max(0,r-cap*(p-x-1)),u=min(cap,r);
    for(int b=l;b<=u;b++){
      if(x>0 && b>wt[0])continue;
      if(supp+(b!=0)>=max_support)continue;
      wt[x]=b;
      enumerate_line(x+1,r-b,supp+(b!=0));
      wt[x]=0;
    }
    return;
  }
  if(r || !canonical())return;
  int need=(N-M+max_support-supp-1)/(max_support-supp);
  if(need>cap)return;
  int total=0;
  Set S;
  for(int i=0;i<p;i++)if(wt[i]){
    Set t; extend(t,S,i,wt[i],total);
    S=t; total+=wt[i];
  }
#ifdef ROW
  // A complete interval of layers in the heaviest row can finish the proof
  // via projection. The worst other rows are as packed as possible.
  for(int i=1;2*i<=M && i<=h;i++){
    int t=2*h-i;
    int clips=min(M-2*i,t)+(N-M)/M*min(M,t)+min((N-M)%M,t);
    if(clips<2*h+t)continue;
    bool ok=true;
    for(int j=i;j<=M-i;j++)if(S.B[j][0]!=full)ok=false;
    if(ok)return;
  }
#endif
  row[0]=M;
  for(int b=need;b<=cap && b+wt[0]<=M;b++){
    for(int a=0;a<p;a++)for(int i=0;i<p;i++)cnt[a][i]=wt[i]+(i==a?b:0);
    row[1]=wt[p]=b;
    Set t; extend(t,S,p,b,M);
    ++seeds;
    search(t,M+b,supp+1,b,p+1);
    row[1]=wt[p]=0;
  }
  row[0]=0;
}
int main(int argc,char**argv){
  max_support=(argc>1?atoi(argv[1]):N);
  int low=(argc>2?atoi(argv[2]):1);
  int high=(argc>3?atoi(argv[3]):3*h+1);
  if(max_support<7 || max_support>N || low<1 || high>3*h+1 || high<low)return 2;
  for(int m=0;m<=full;m++)for(int x=0;x<p;x++)for(int i=0;i<p;i++)
    if((m>>i)&1)R[m][x]|=(1<<((i+x)%p));
  for(int q=0;q<P;q++)for(int a=0;a<p;a++)residue[q][a]=(q%p+a*(q/p))%p;
  printf("p=%d N=%d support<=%d\n",p,N,max_support);
  for(M=low;M<=high;M++){
    cap=min(h,((p+1)*M-N)/p);
    if(cap<=0 || cap*max_support<N){
      printf("M=%d impossible by pencils\n",M);continue;
    }
    seeds=tries=rejects=pruned=terminal=expanded=0;
    enumerate_line(0,M,0);
    printf("M=%d cap=%d seeds=%llu tried=%llu rejected=%llu internal=%llu pruned=%llu terminal=%llu OK\n",
       M,cap,seeds,tries,rejects,expanded,pruned,terminal);
    fflush(stdout);
  }
}
