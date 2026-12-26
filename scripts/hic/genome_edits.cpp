// Smallest edit distance of every read (whole read, any place, both strands) to every sequence of a genome, exhaustive: Myers bit-parallel search of the first 64 bases of 8 queries at a time, then the whole read around every place
// with at most k edits. usage: zcat GENOME_FA_GZ | genome_edits READS_TSV(id, sequence, k) THREADS > OUT_TSV(id, chrom, edits, position of the end); a read without a place with at most k edits on a chromosome has no line for it
// build (static, the cluster has an older libc): g++ -static -O3 -march=x86-64-v3 -fopenmp -o genome_edits genome_edits.cpp
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#include <immintrin.h>
#include <omp.h>
typedef uint64_t v4 __attribute__((vector_size(32))); typedef int64_t s4 __attribute__((vector_size(32)));
struct Q {int read, k; std::string s;};
static int code(char c) {switch (c & 95) {case 'A': return 0; case 'C': return 1; case 'G': return 2; case 'T': return 3; default: return 4;}}
// whole read against t[a, b): smallest edits (global in the read, local in the target) and the end of the first best place
static std::pair<int, long> whole(const std::string& q, const std::string& t, long a, long b) {
    int m = q.size(), W = (m + 63) / 64; std::vector<uint64_t> P(5 * W), pv(W, ~0ull), mv(W, 0); int s = m, best = m; long at = a;
    for (int i = 0; i < m; i++) if (q[i] < 4) P[q[i] * W + i / 64] |= 1ull << (i % 64);
    for (long j = a; j < b; j++) {
        const uint64_t* e = &P[t[j] * W]; int h = 0;
        for (int w = 0; w < W; w++) {
            uint64_t Pv = pv[w], Mv = mv[w], Eq = t[j] < 4 ? e[w] : 0, Xv = Eq | Mv; if (h < 0) Eq |= 1;
            uint64_t Xh = (((Eq & Pv) + Pv) ^ Pv) | Eq, Ph = Mv | ~(Xh | Pv), Mh = Pv & Xh, top = w == W - 1 ? 1ull << ((m - 1) % 64) : 1ull << 63; int o = (Ph & top) ? 1 : (Mh & top) ? -1 : 0;
            Ph <<= 1; Mh <<= 1; if (h < 0) Mh |= 1; else if (h > 0) Ph |= 1; pv[w] = Mh | ~(Xv | Ph); mv[w] = Ph & Xv; h = o;
        }
        s += h; if (s < best) best = s, at = j + 1;
    }
    return {best, at};
}
int main(int c, char** v) {
    if (c != 3) {std::cerr << "usage: zcat FA | genome_edits READS_TSV THREADS\n"; return 2;}
    std::ifstream f(v[1]); std::string l, id, s; int k; std::vector<std::string> ids; std::vector<Q> R; omp_set_num_threads(atoi(v[2]));
    while (std::getline(f, l)) {
        std::istringstream i(l); if (!(i >> id >> s >> k)) {std::cerr << "ERROR line " << l << "\n"; return 1;}
        std::string a, b; for (char x : s) a += (char)code(x); for (int j = a.size() - 1; j >= 0; j--) b += (char)(a[j] < 4 ? 3 - a[j] : 4); R.push_back({(int)ids.size(), k, a}); R.push_back({(int)ids.size(), k, b}); ids.push_back(id);
    }
    std::sort(R.begin(), R.end(), [](const Q& a, const Q& b) {return a.k != b.k ? a.k < b.k : a.read < b.read;}); std::cerr << ids.size() << " reads\n"; std::string name, t; long total = 0; bool more = true; std::ios::sync_with_stdio(false);
    auto run = [&]() {
        if (name.empty()) return; long n = t.size(); total += n; for (char& x : t) x = (char)code(x); std::vector<std::pair<int, long>> B(R.size(), {1 << 20, 0}); long verified = 0;
        #pragma omp parallel for schedule(dynamic, 1) reduction(+ : verified)
        for (size_t g = 0; g < R.size(); g += 8) {
            v4 P[5][2] = {}, top[2]; s4 lim[2], sc0[2]; long open[8], last[8]; int nq = std::min<size_t>(8, R.size() - g);
            for (int i = 0; i < 8; i++) {open[i] = -1; lim[i / 4][i % 4] = -1; sc0[i / 4][i % 4] = 64; top[i / 4][i % 4] = 1; if (i >= nq) continue; const Q& q = R[g + i]; int m = std::min<int>(64, q.s.size()); for (int j = 0; j < m; j++) if (q.s[j] < 4) P[(int)q.s[j]][i / 4][i % 4] |= 1ull << j; top[i / 4][i % 4] = 1ull << (m - 1); sc0[i / 4][i % 4] = m; lim[i / 4][i % 4] = q.k;}
            auto close = [&](int i) {const Q& q = R[g + i]; int m = std::min<int>(64, q.s.size()); auto r = whole(q.s, t, std::max(0l, open[i] - m - q.k), std::min(n, last[i] + (long)q.s.size() - m + q.k)); verified++; open[i] = -1; if (r.first <= lim[i / 4][i % 4]) B[g + i] = r, lim[i / 4][i % 4] = r.first - 1;};
            const v4 one = {1, 1, 1, 1}, T0 = top[0], T1 = top[1]; v4 p0 = ~(one ^ one), p1 = p0, m0 = one ^ one, m1 = m0; s4 c0 = sc0[0], c1 = sc0[1], l0 = lim[0], l1 = lim[1]; const char* tt = t.data();
            #define STEP(E, p, m, c, T) {v4 Xv = E | m, Xh = (((E & p) + p) ^ p) | E, Ph = m | ~(Xh | p), Mh = p & Xh; c -= (s4)((Ph & T) == T); c += (s4)((Mh & T) == T); Ph += Ph; Mh += Mh; p = Mh | ~(Xv | Ph); m = Ph & Xv;}
            for (long j = 0; j < n; j++) {
                const v4 *e = P[(int)tt[j]]; v4 e0 = e[0], e1 = e[1]; STEP(e0, p0, m0, c0, T0) STEP(e1, p1, m1, c1, T1)
                int no = _mm256_movemask_pd((__m256d)(c0 > l0)) | _mm256_movemask_pd((__m256d)(c1 > l1)) << 4;
                if (__builtin_expect(no != 255, 0)) {for (int i = 0; i < nq; i++) if (!(no >> i & 1)) {if (open[i] >= 0 && (j + 1 - last[i] > 64 || j - open[i] > 4096)) close(i); if ((i < 4 ? c0[i] : c1[i - 4]) <= lim[i / 4][i % 4]) {if (open[i] < 0) open[i] = j + 1; last[i] = j + 1;}} l0 = lim[0]; l1 = lim[1];}
            }
            for (int i = 0; i < nq; i++) if (open[i] >= 0) close(i);
        }
        std::vector<std::pair<int, long>> O(ids.size(), {1 << 20, 0}); long w = 0; for (size_t i = 0; i < R.size(); i++) if (B[i].first < O[R[i].read].first) O[R[i].read] = B[i];
        for (size_t i = 0; i < ids.size(); i++) if (O[i].first < 1 << 20) printf("%s\t%s\t%d\t%ld\n", ids[i].c_str(), name.c_str(), O[i].first, O[i].second), w++;
        fflush(stdout); std::cerr << name << " " << n << " bp, " << verified << " places searched with the whole read, " << w << " reads with a place\n"; t.clear();
    };
    while (more) {more = (bool)std::getline(std::cin, l); if (!more || (!l.empty() && l[0] == '>')) {run(); if (more) name = l.substr(1, l.find_first_of(" \t") - 1);} else t += l;}
    std::cerr << "done, " << total << " bp\n"; return total == 0;
}
