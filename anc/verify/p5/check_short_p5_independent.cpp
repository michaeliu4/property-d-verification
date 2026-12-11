// Independent replay of the p=5, N=13 finite addendum, 2026-12-10.
// clang++ -O3 -std=c++17 check_short_p5_independent.cpp -o /tmp/p5-independent
// Uses explicit point addition for its translation tables, explicit line
// lists, vector combination recursion, and checks every length 4,...,9.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>

using Mask = std::uint32_t;
constexpr Mask full = (Mask(1) << 25) - 1;
std::array<std::array<int,5>,30> lines;
Mask shift_table[25][5][32]{};
std::uint64_t total[7]{}, valid[7]{};
int weight[25]{};

Mask translate(Mask bits, int a) {
    return shift_table[a][0][bits & 31]
         | shift_table[a][1][(bits >> 5) & 31]
         | shift_table[a][2][(bits >> 10) & 31]
         | shift_table[a][3][(bits >> 15) & 31]
         | shift_table[a][4][(bits >> 20) & 31];
}

void check(int m) {
    ++total[m];
    for (const auto &line: lines) {
        int n=0;
        for (int a: line) n += weight[a];
        if (n>7) return;
    }
    ++valid[m];
    std::array<Mask,10> dp{};
    dp[0]=1;
    int used=0;
    for (int a=0;a<25;++a) for (int j=0;j<weight[a];++j) {
        ++used;
        for (int k=std::min(9,used);k>=1;--k)
            dp[k] |= translate(dp[k-1],a);
    }
    if (used!=13) throw std::runtime_error("wrong mass");
    for (int k=4;k<=9;++k) if (dp[k]!=full) {
        std::cerr << "Failure at length " << k << ":";
        for (int a=0;a<25;++a) std::cerr << ' ' << weight[a];
        std::cerr << '\n';
        throw std::runtime_error("coverage failure");
    }
}

void singles(int start,int left,int m) {
    if (!left) { check(m); return; }
    int available=0;
    for (int a=start;a<25;++a) available += weight[a]==0;
    for (int a=start;a<25 && available>=left;++a) if (!weight[a]) {
        weight[a]=1;
        singles(a+1,left-1,m);
        weight[a]=0;
        --available;
    }
}

void doubles(int start,int left,int m) {
    if (!left) { singles(0,13-2*m,m); return; }
    int available=0;
    for (int a=start;a<25;++a) available += weight[a]==0;
    for (int a=start;a<25 && available>=left;++a) if (!weight[a]) {
        weight[a]=2;
        doubles(a+1,left-1,m);
        weight[a]=0;
        --available;
    }
}

int main() {
    // Independently generate lines y=s*x+c and vertical lines x=c.
    for (int s=0;s<5;++s) for (int c=0;c<5;++c)
        for (int x=0;x<5;++x) lines[5*s+c][x]=5*x+(s*x+c)%5;
    for (int c=0;c<5;++c) for (int y=0;y<5;++y)
        lines[25+c][y]=5*c+y;
    for (int a=0;a<25;++a) for (int x=0;x<5;++x)
        for (int bits=0;bits<32;++bits) for (int y=0;y<5;++y)
            if (bits & (1<<y)) {
                int xx=(x+a/5)%5, yy=(y+a%5)%5;
                shift_table[a][x][bits] |= Mask(1)<<(5*xx+yy);
            }
    for (int m=0;m<=2;++m) {
        weight[0]=m>=1 ? 2:1;
        weight[5]=m>=2 ? 2:1;
        weight[1]=1;
        singles(0,10-m,m);
        weight[0]=weight[5]=weight[1]=0;
    }
    for (int x=2;x<5;++x) {
        weight[0]=weight[5]=weight[5*x]=2;
        weight[1]=1;
        singles(0,6,3);
        weight[0]=weight[5]=weight[5*x]=weight[1]=0;
    }
    for (int m=3;m<=6;++m) {
        weight[0]=weight[5]=weight[1]=2;
        doubles(0,m-3,m);
        weight[0]=weight[5]=weight[1]=0;
    }
    std::uint64_t sum=0, good=0;
    for (int m=0;m<=6;++m) {
        sum+=total[m]; good+=valid[m];
        std::cout << "doubled=" << m << " normalized=" << total[m]
                  << " admissible=" << valid[m] << '\n';
    }
    std::cout << "normalized=" << sum << " admissible=" << good
              << " failures=0 lengths=4,5,6,7,8,9\n";
}
