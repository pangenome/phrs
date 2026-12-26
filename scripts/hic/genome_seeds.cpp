// Same input, output and result as genome_edits.cpp (smallest edit distance of every whole read, any place, both strands, to every sequence of a genome), faster: a place with at most k edits holds, without an edit, at least one of
// k + 1 pieces of the read that do not overlap, so only the places where a piece matches exactly are searched with the whole read. Nothing is lost. Reads with pieces shorter than MIN_PIECE or 8 bases and reads longer than 4096 bases go to UNSEEDED_TSV, for genome_edits.
// usage: zcat GENOME_FA_GZ | genome_seeds READS_TSV(id, sequence, k) THREADS MIN_PIECE UNSEEDED_TSV > OUT_TSV(id, chrom, edits, position of the end of a best place)
// build (static, the cluster has an older libc): g++ -static -O3 -march=x86-64-v3 -fopenmp -o genome_seeds genome_seeds.cpp
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>
#include <omp.h>
struct Q {int read, k; std::string s; std::vector<uint64_t> P;}; struct H {uint64_t key; int q, at;};
static int code(char c) {switch (c & 95) {case 'A': return 0; case 'C': return 1; case 'G': return 2; case 'T': return 3; default: return 4;}}
// first m bases of a read against t[a, b): smallest edits (global in the read, local in the target) and the end of the first best place. Stops when no place with at most lim edits is left
static std::pair<int, long> myers(const Q& q, int m, const char* t, long a, long b, int lim) {
    int W = (m + 63) / 64, F = (q.s.size() + 63) / 64, s = m, best = m; uint64_t pv[64], mv[64]; long at = a; std::fill(pv, pv + W, ~0ull); std::fill(mv, mv + W, 0);
    for (long j = a; j < b && s - (b - j) <= std::min(best - 1, lim); j++) {
        const uint64_t* e = t[j] < 4 ? &q.P[t[j] * F] : nullptr; int h = 0;
        for (int w = 0; w < W; w++) {
            uint64_t Pv = pv[w], Mv = mv[w], Eq = e ? e[w] : 0, Xv = Eq | Mv; if (h < 0) Eq |= 1;
            uint64_t Xh = (((Eq & Pv) + Pv) ^ Pv) | Eq, Ph = Mv | ~(Xh | Pv), Mh = Pv & Xh, top = w == W - 1 ? 1ull << ((m - 1) % 64) : 1ull << 63; int o = (Ph & top) ? 1 : (Mh & top) ? -1 : 0;
            Ph <<= 1; Mh <<= 1; if (h < 0) Mh |= 1; else if (h > 0) Ph |= 1; pv[w] = Mh | ~(Xv | Ph); mv[w] = Ph & Xv; h = o;
        }
        s += h; if (s < best) best = s, at = j + 1;
    }
    return {best, at};
}
int main(int c, char** v) {
    if (c != 5) {std::cerr << "usage: zcat FA | genome_seeds READS_TSV THREADS MIN_PIECE UNSEEDED_TSV\n"; return 2;}
    std::ifstream f(v[1]); std::ofstream un(v[4]); std::string l, id, s; int k, T = atoi(v[2]), least = atoi(v[3]); std::vector<std::string> ids; std::vector<Q> R; omp_set_num_threads(T); long unseeded = 0;
    std::map<int, std::vector<H>> S; std::vector<int> sizes = {8, 9, 10, 11, 12, 13, 14, 15, 16, 18, 20, 23, 26, 32};
    while (std::getline(f, l)) {
        std::istringstream i(l); if (!(i >> id >> s >> k)) {std::cerr << "ERROR line " << l << "\n"; return 1;}
        int m = s.size(), p = m / (k + 1); if (p < least || p < sizes[0] || m > 4096) {un << l << "\n"; unseeded++; continue;}
        int z = *(std::upper_bound(sizes.begin(), sizes.end(), p) - 1); std::string a, b; for (char x : s) a += (char)code(x); for (int j = m - 1; j >= 0; j--) b += (char)(a[j] < 4 ? 3 - a[j] : 4);
        for (auto& x : {a, b}) {
            Q q{(int)ids.size(), k, x, std::vector<uint64_t>(4 * ((m + 63) / 64), 0)}; for (int j = 0; j < m; j++) if (x[j] < 4) q.P[x[j] * ((m + 63) / 64) + j / 64] |= 1ull << (j % 64);
            for (int j = 0; j <= k; j++) {uint64_t y = 0; bool ok = true; for (int u = 0; u < z; u++) {ok &= x[j * p + u] < 4; y = y << 2 | (x[j * p + u] & 3);} if (ok) S[z].push_back({y, (int)R.size(), j * p});}
            R.push_back(q);
        }
        ids.push_back(id);
    }
    un.close(); std::cerr << ids.size() << " reads, " << unseeded << " reads with pieces shorter than " << least << " written to " << v[4] << "\n"; std::string name, t; long total = 0; bool more = true; std::ios::sync_with_stdio(false);
    auto mix = [](uint64_t x) {x ^= x >> 31; x *= 0x9E3779B97F4A7C15ull; return x ^ (x >> 29);}; std::map<int, std::vector<uint64_t>> bits; std::map<int, std::vector<int>> index; const int B = 26, I = 22;
    for (auto& [z, h] : S) {
        std::sort(h.begin(), h.end(), [&](const H& a, const H& b) {uint64_t x = mix(a.key), y = mix(b.key); return x != y ? x < y : a.q != b.q ? a.q < b.q : a.at < b.at;}); bits[z].assign(1ull << (B - 6), 0); index[z].assign((1 << I) + 1, 0);
        for (auto& x : h) {uint64_t y = mix(x.key); bits[z][y >> (64 - B + 6)] |= 1ull << (y >> (64 - B) & 63); index[z][(y >> (64 - I)) + 1]++;} for (int i = 0; i < 1 << I; i++) index[z][i + 1] += index[z][i]; std::cerr << "pieces of " << z << " bases: " << h.size() << "\n";
    }
    auto run = [&]() {
        if (name.empty()) return; long n = t.size(), step = 1 << 22, verified = 0, hits = 0; total += n; for (char& x : t) x = (char)code(x); std::vector<std::vector<std::pair<int, long>>> Z(T, std::vector<std::pair<int, long>>(ids.size(), {1 << 20, 0}));
        #pragma omp parallel reduction(+ : verified, hits)
        {
            auto& O = Z[omp_get_thread_num()]; std::vector<long> last(R.size());
            #pragma omp for schedule(dynamic, 1)
            for (long a = 0; a < n; a += step) {
                std::fill(last.begin(), last.end(), -(1l << 40)); long from = std::max(0l, a - 64), b = std::min(n, a + step); // a piece belongs to the part of the sequence that holds its last base
                for (auto& [z, h] : S) {
                    auto& bit = bits[z]; auto& ix = index[z]; uint64_t y = 0, mask = z == 32 ? ~0ull : (1ull << 2 * z) - 1; int good = 0; std::fill(last.begin(), last.end(), -(1l << 40));
                    for (long j = from; j < b; j++) {
                        if (t[j] > 3) {good = 0; continue;} y = (y << 2 | t[j]) & mask; if (++good < z || j < a) continue; uint64_t x = mix(y); if (!(bit[x >> (64 - B + 6)] >> (x >> (64 - B) & 63) & 1)) continue;
                        for (int i = ix[x >> (64 - I)], e = ix[(x >> (64 - I)) + 1]; i < e; i++) if (h[i].key == y) {
                            const Q& q = R[h[i].q]; long d = j + 1 - z - h[i].at; hits++; if (std::abs(d - last[h[i].q]) <= q.k) continue; last[h[i].q] = d; // the window of the last search holds this place too
                            int m = q.s.size(), lim = std::min(q.k, O[q.read].first - 1); if (lim < 0) continue; long u = std::max(0l, d - 2 * q.k), w = std::min(n, d + m + 2 * q.k);
                            if (m > 64 && myers(q, 64, t.data(), u, std::min(n, d + 64 + 2 * q.k), lim).first > lim) continue; verified++; auto r = myers(q, m, t.data(), u, w, lim); if (r.first <= lim) O[q.read] = r;
                        }
                    }
                }
            }
        }
        long w = 0; for (size_t i = 0; i < ids.size(); i++) {std::pair<int, long> r{1 << 20, 0}; for (auto& O : Z) r = std::min(r, O[i]); if (r.first < 1 << 20) printf("%s\t%s\t%d\t%ld\n", ids[i].c_str(), name.c_str(), r.first, r.second), w++;}
        fflush(stdout); std::cerr << name << " " << n << " bp, " << hits << " pieces found, " << verified << " places searched with the whole read, " << w << " reads with a place\n"; t.clear();
    };
    while (more) {more = (bool)std::getline(std::cin, l); if (!more || (!l.empty() && l[0] == '>')) {run(); if (more) name = l.substr(1, l.find_first_of(" \t") - 1);} else t += l;}
    std::cerr << "done, " << total << " bp\n"; return total == 0;
}
