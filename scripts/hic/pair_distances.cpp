// Distances of the real Hi-C pairs near the chromosome ends, from the allValidPairs of HiC-Pro (stdin). Two sets of pairs on one chromosome: "flank" = both reads in the 100 kb flank of one PHR,
// "inner" = first read in the 5 Mb after the flank, second read at most MAX_DISTANCE away (500 kb). Classes: 20 per decade. usage: pair_distances DOMAINS_TSV OUT_PREFIX [MAX_DISTANCE] < allValidPairs
// With MAX_DISTANCE a domain may have an empty flank (mouse).
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>
struct W { long fs, fe, is, ie; };
int main(int c, char** v) {
    if (c != 3 && c != 4) return 2; const long M = c == 4 ? atol(v[3]) : 500000;
    std::unordered_map<std::string, std::vector<W>> D; std::ifstream f(v[1]); std::string l; std::getline(f, l);
    while (std::getline(f, l)) { std::istringstream s(l); std::string e, ch, arm; long ps, pe, fs, fe; s >> e >> ch >> arm >> ps >> pe >> fs >> fe; if (fe > fs || c == 4) D[ch].push_back({fs, fe, arm == "q" ? fs - 5000000 : fe, arm == "q" ? fs : fe + 5000000}); }
    std::vector<long> E{0, 1}; for (int i = 1; ; ++i) { long x = std::lround(std::pow(10, i / 20.0)); if (x > M) x = M; if (x > E.back()) E.push_back(x); if (x == M) break; }
    std::vector<std::vector<long>> H(2, std::vector<long>(E.size(), 0)), FR = H; static char b[1 << 16]; long n = 0, cis = 0; setvbuf(stdin, nullptr, _IOFBF, 1 << 24);
    while (fgets(b, sizeof b, stdin)) {
        ++n; char* p[7]; char* q = b; int k = 0; for (; k < 7 && q; ++k) { p[k] = q; q = strchr(q, '\t'); if (q) *q++ = 0; } if (k < 7) { fprintf(stderr, "bad line %ld\n", n); return 1; }
        if (strcmp(p[1], p[4])) continue; ++cis; auto it = D.find(p[1]); if (it == D.end()) continue; long x = atol(p[2]), y = atol(p[5]), d = std::labs(x - y); if (d >= M) continue; int t = -1;
        for (auto& w : it->second) { if (x >= w.fs && x < w.fe && y >= w.fs && y < w.fe) t = 0; else if (x >= w.is && x < w.ie && t < 0) t = 1; }
        if (t < 0) continue; int i = std::upper_bound(E.begin(), E.end(), d) - E.begin() - 1; ++H[t][i]; bool f1 = p[3][0] == '+', f2 = p[6][0] == '+'; FR[t][i] += x <= y ? (f1 && !f2) : (!f1 && f2);
    }
    for (int t = 0; t < 2; ++t) { std::ofstream o(std::string(v[2]) + (t ? ".inner.tsv" : ".flank.tsv")); o << "lo\thi\tpairs\tinward\n"; long a = 0, s1 = 0, s10 = 0; for (size_t i = 0; i + 1 < E.size(); ++i) { o << E[i] << '\t' << E[i + 1] << '\t' << H[t][i] << '\t' << FR[t][i] << '\n'; a += H[t][i]; if (E[i + 1] <= 1000) s1 += H[t][i]; if (E[i + 1] <= 10000) s10 += H[t][i]; } printf("%s: %ld pairs, below 1 kb %.3f, below 10 kb %.3f\n", t ? "inner" : "flank", a, double(s1) / a, double(s10) / a); }
    printf("lines %ld, same chromosome %ld\n", n, cis);
}
