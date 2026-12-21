// E019-A: exact OBTM stage-3 BFS over the 440,974,716,000 cells (14,999,140 Edge3 classes x 29,400 Center3) with the
// 20 OBTM H3 moves = geom move indices 0..19 (U U2 U' F F2 F' D D2 D' B B2 B' R2 L2 Uw2 Rw2 Fw2 Dw2 Lw2 Bw2).  Copied
// from src/e016/bt_s3_bfs.cpp (E016 engine, unchanged algorithm); the class tables keep their 29 columns, only moves
// 0..19 are used (closure of 0..19 under the 16 symmetries and inverses is asserted at start-up).
//   obtm_s3_bfs <geomdir> <tabdir> <workdir> <threads> <mini_cells_csv> <published.txt> <out.json> <b16_out.bin>
// Phase 1 (RAM): depths 0..9 as sorted cell lists; depths 0..8 must equal the independent mini_obtm_s3_bfs counts.
// Phase 2 (disk): 1-bit sets U, FA, FB (14,999,140 x 3,680 B each, uncached on macOS); layers 10..16.
// Every layer must equal Chen's cell count and Rokicki's raw count (published.txt, exported from the pinned
// third_party audit JSON by scripts/e019_published.py).  Terminal: after layer 16 the unvisited set must be EMPTY
// (diameter exactly 16); 100,000-sample Bellman checks at depth 15 (vs 14) and depth 16 (vs 15); the depth-16 cells
// are written sorted as uint64 keys (e << 15 | c) to <b16_out.bin>.
#include <fcntl.h>
#include <sys/resource.h>
#include <unistd.h>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <future>
#include <random>
#include <thread>

#include "../e016/s3bt.hpp"
// explicit standard headers (E035: no reliance on transitive includes; Linux GCC / Clang)
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <string>
#include <vector>

using namespace s3bt;
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static int T = 10;
template <class F> static void par(F f) { std::vector<std::thread> th; for (int t = 0; t < T; t++) th.emplace_back(f, t); for (auto& x : th) x.join(); }
#ifdef __APPLE__
static double rss_gib() { rusage r; getrusage(RUSAGE_SELF, &r); return r.ru_maxrss / 1073741824.0; }  // macOS: bytes
#else
static double rss_gib() { rusage r; getrusage(RUSAGE_SELF, &r); return r.ru_maxrss * 1024.0 / 1073741824.0; }  // Linux / POSIX: KiB
#endif
static FILE* LOG = stderr;

static const int NMU = 20;  // OBTM H3 = geom moves 0..19
static long PUB_CELLS[17], PUB_RAW[17];
static std::string PUB_TOTAL_CELLS, PUB_TOTAL_RAW;

static Geom G; static Cls K; static CellC CC;
static std::vector<uint8_t> W;  // 16 / |Stab|
static uint32_t NCLS;
static constexpr size_t SLICE_B = SW * 8;

// ---------------- file I/O ----------------
static int open_big(const std::string& f, bool create) {
  int fd = open(f.c_str(), O_RDWR | (create ? O_CREAT : 0), 0644);
  if (fd < 0) { perror(f.c_str()); exit(3); }
  if (create && ftruncate(fd, (off_t)NCLS * SLICE_B)) { perror("ftruncate"); exit(3); }
#ifdef __APPLE__
  fcntl(fd, F_NOCACHE, 1);
#else
  (void)posix_fadvise(fd, 0, 0, POSIX_FADV_DONTNEED);  // Linux / POSIX: advisory only (the page cache is not bypassed)
#endif
  return fd;
}
static void rd(int fd, void* p, size_t n, off_t off) {
  char* b = (char*)p;
  while (n) { size_t k = std::min(n, (size_t)256 << 20); ssize_t r = pread(fd, b, k, off); if (r <= 0) { perror("pread"); exit(3); } b += r; n -= r; off += r; }
}
static void wr(int fd, const void* p, size_t n, off_t off) {
  const char* b = (const char*)p;
  while (n) { size_t k = std::min(n, (size_t)256 << 20); ssize_t r = pwrite(fd, b, k, off); if (r <= 0) { perror("pwrite"); exit(3); } b += r; n -= r; off += r; }
}
static bool bit_in_file(int fd, uint32_t e, int c) {
  uint64_t w; if (pread(fd, &w, 8, (off_t)e * SLICE_B + (c >> 6) * 8) != 8) { perror("pread1"); exit(3); }
  return (w >> (c & 63)) & 1;
}
static inline void neighbour(uint32_t e, int c, int m, uint32_t& e2, int& c2) {
  uint32_t v = K.trans[(size_t)e * NM + m]; e2 = v >> 4; c2 = CC.fwd(m, v & 15)[c];
}

// ---------------- phase 1: RAM layers ----------------
struct Count { long cells = 0; long double raw = 0; };
static Count count_list(const std::vector<uint64_t>& L) {
  Count r; r.cells = (long)L.size();
  for (uint64_t k : L) r.raw += W[k >> 15];
  return r;
}
static std::vector<uint64_t> next_layer(const std::vector<uint64_t>& cur, const std::vector<uint64_t>& prev, long& conflicts) {
  const int NB = 512;
  size_t n = cur.size();
  std::vector<std::vector<size_t>> cnt(T, std::vector<size_t>(NB, 0));
  auto bucket = [&](uint64_t key) { return (int)((key >> 15) * (uint64_t)NB / NCLS); };
  auto gen = [&](uint64_t k, int m) {
    uint32_t e = (uint32_t)(k >> 15); int c = (int)(k & 32767); uint32_t e2; int c2;
    neighbour(e, c, m, e2, c2); return (uint64_t)e2 << 15 | (uint64_t)c2;
  };
  par([&](int t) { for (size_t i = n * t / T; i < n * (t + 1) / T; i++) for (int m = 0; m < NMU; m++) cnt[t][bucket(gen(cur[i], m))]++; });
  std::vector<size_t> bstart(NB + 1, 0);
  std::vector<std::vector<size_t>> off(T, std::vector<size_t>(NB));
  size_t tot = 0;
  for (int b = 0; b < NB; b++) { bstart[b] = tot; for (int t = 0; t < T; t++) { off[t][b] = tot; tot += cnt[t][b]; } }
  bstart[NB] = tot;
  std::vector<uint64_t> buf(tot);
  par([&](int t) { auto o = off[t]; for (size_t i = n * t / T; i < n * (t + 1) / T; i++) for (int m = 0; m < NMU; m++) { uint64_t k = gen(cur[i], m); buf[o[bucket(k)]++] = k; } });
  std::vector<std::vector<uint64_t>> outb(NB);
  std::atomic<int> nb{0}; std::atomic<long> conf{0};
  auto seen = [&](uint64_t k) { return std::binary_search(cur.begin(), cur.end(), k) || std::binary_search(prev.begin(), prev.end(), k); };
  par([&](int) {
    long cf = 0;
    for (int b; (b = nb++) < NB;) {
      std::vector<uint64_t> v(buf.begin() + bstart[b], buf.begin() + bstart[b + 1]);
      std::sort(v.begin(), v.end()); v.erase(std::unique(v.begin(), v.end()), v.end());
      std::vector<uint64_t> o; o.reserve(v.size());
      for (uint64_t k : v) if (!seen(k)) o.push_back(k);
      size_t base = o.size();
      for (size_t i = 0; i < base; i++) {
        uint32_t e = (uint32_t)(o[i] >> 15); uint16_t st = K.stab[e];
        if (__builtin_popcount(st) < 2) continue;
        for (int t = 1; t < NSYM; t++) if (st >> t & 1) {
          uint64_t k2 = (uint64_t)e << 15 | G.cs(t, (int)(o[i] & 32767));
          if (seen(k2)) cf++; else o.push_back(k2);
        }
      }
      std::sort(o.begin(), o.end()); o.erase(std::unique(o.begin(), o.end()), o.end());
      outb[b].swap(o);
    }
    conf += cf;
  });
  conflicts = conf;
  std::vector<uint64_t>().swap(buf);
  size_t total = 0; for (auto& v : outb) total += v.size();
  std::vector<uint64_t> out; out.reserve(total);
  for (auto& v : outb) { out.insert(out.end(), v.begin(), v.end()); std::vector<uint64_t>().swap(v); }
  return out;
}

// ---------------- phase 2: disk layers ----------------
static const int S = 8;
static const uint32_t CH = 16384;
static const int NG = 120;  // destination groups per shard (dynamic scheduling)
static uint32_t shard_lo(int s) { return (uint32_t)((uint64_t)NCLS * s / S); }
static inline void process(const uint64_t* F, uint64_t* U, uint64_t* N, uint16_t& rem, int pc, const uint16_t* cf, const uint16_t* ci) {
  if (!rem) return;
  if (rem < pc) {
    for (int w = 0; w < SW; w++) {
      uint64_t x = U[w];
      while (x) {
        int b = __builtin_ctzll(x); x &= x - 1;
        int c = ci[w * 64 + b];
        if ((F[c >> 6] >> (c & 63)) & 1) { U[w] &= ~(1ull << b); N[w] |= 1ull << b; if (!--rem) return; }
      }
    }
  } else {
    for (int w = 0; w < SW; w++) {
      uint64_t x = F[w];
      while (x) {
        int b = __builtin_ctzll(x); x &= x - 1;
        int c2 = cf[w * 64 + b];
        uint64_t bit = 1ull << (c2 & 63);
        if (U[c2 >> 6] & bit) { U[c2 >> 6] ^= bit; N[c2 >> 6] |= bit; if (!--rem) return; }
      }
    }
  }
}
struct LayerStat { int depth; long cells; long double raw; double wall; long conflicts; long bell_n, bell_fail; double rss; long pairs_fwd, pairs_bwd; };

static LayerStat disk_layer(int d, int fcur, int fnext, int fu, int fcur_rand, uint64_t* Ub, uint64_t* Nb, uint64_t* chunk[2],
                            std::vector<uint16_t>& rem) {
  double t0 = now();
  LayerStat st{}; st.depth = d + 1;
  std::atomic<long> conflicts{0}, pf{0}, pb{0};
  std::mt19937_64 rng(4242 + d);
  for (int s = 0; s < S; s++) {
    uint32_t lo = shard_lo(s), hi = shard_lo(s + 1), n = hi - lo;
    rd(fu, Ub, (size_t)n * SLICE_B, (off_t)lo * SLICE_B);
    par([&](int t) {
      uint32_t a = (uint32_t)((uint64_t)n * t / T), b = (uint32_t)((uint64_t)n * (t + 1) / T);
      memset(Nb + (size_t)a * SW, 0, (size_t)(b - a) * SLICE_B);
      for (uint32_t i = a; i < b; i++) { int pc = 0; const uint64_t* u = Ub + (size_t)i * SW; for (int w = 0; w < SW; w++) pc += __builtin_popcountll(u[w]); rem[i] = (uint16_t)pc; }
    });
    // stream the frontier
    uint32_t nch = (NCLS + CH - 1) / CH;
    auto load = [&](uint32_t k, uint64_t* dst) { uint32_t a = k * CH, b = std::min(NCLS, a + CH); rd(fcur, dst, (size_t)(b - a) * SLICE_B, (off_t)a * SLICE_B); };
    std::future<void> fut = std::async(std::launch::async, load, 0u, chunk[0]);
    std::vector<std::vector<std::vector<uint64_t>>> pairs(NG, std::vector<std::vector<uint64_t>>(NG));
    std::vector<uint16_t> pcs(CH);
    for (uint32_t k = 0; k < nch; k++) {
      fut.get();
      uint64_t* F = chunk[k & 1];
      if (k + 1 < nch) fut = std::async(std::launch::async, load, k + 1, chunk[(k + 1) & 1]);
      uint32_t a0 = k * CH, cn = std::min(NCLS, a0 + CH) - a0;
      std::atomic<int> piece{0};
      par([&](int) {
        for (int p; (p = piece++) < NG;) {
          for (auto& v : pairs[p]) v.clear();
          for (uint32_t i = (uint32_t)((uint64_t)cn * p / NG); i < (uint32_t)((uint64_t)cn * (p + 1) / NG); i++) {
            const uint64_t* f = F + (size_t)i * SW; int pc = 0;
            for (int w = 0; w < SW; w++) pc += __builtin_popcountll(f[w]);
            pcs[i] = (uint16_t)pc;
            if (!pc) continue;
            const uint32_t* tr = &K.trans[(size_t)(a0 + i) * NM];
            for (int m = 0; m < NMU; m++) {
              uint32_t dst = tr[m] >> 4;
              if (dst < lo || dst >= hi) continue;
              uint32_t dl = dst - lo; int g = (int)((uint64_t)dl * NG / n);
              pairs[p][g].push_back((uint64_t)i | (uint64_t)m << 14 | (uint64_t)(tr[m] & 15) << 19 | (uint64_t)dl << 23);
            }
          }
        }
      });
      std::atomic<int> grp{0};
      par([&](int) {
        long f1 = 0, b1 = 0;
        for (int g; (g = grp++) < NG;) {
          for (int p = 0; p < NG; p++) for (uint64_t q : pairs[p][g]) {
            uint32_t i = q & 16383; int m = (int)(q >> 14 & 31), s1 = (int)(q >> 19 & 15); uint32_t dl = (uint32_t)(q >> 23);
            uint16_t& r = rem[dl]; if (!r) continue;
            (r < pcs[i] ? b1 : f1)++;
            process(F + (size_t)i * SW, Ub + (size_t)dl * SW, Nb + (size_t)dl * SW, r, pcs[i], CC.fwd(m, s1), CC.inv(m, s1));
          }
        }
        pf += f1; pb += b1;
      });
    }
    // stabiliser duplicate closure
    par([&](int t) {
      long cf = 0;
      for (uint32_t dl = (uint32_t)((uint64_t)n * t / T); dl < (uint32_t)((uint64_t)n * (t + 1) / T); dl++) {
        uint16_t sb = K.stab[lo + dl];
        if (__builtin_popcount(sb) < 2) continue;
        uint64_t* Nn = Nb + (size_t)dl * SW; uint64_t* Uu = Ub + (size_t)dl * SW;
        uint64_t snap[SW]; bool any = false;
        for (int w = 0; w < SW; w++) { snap[w] = Nn[w]; any |= snap[w] != 0; }
        if (!any) continue;
        for (int tt = 1; tt < NSYM; tt++) if (sb >> tt & 1) {
          for (int w = 0; w < SW; w++) for (uint64_t x = snap[w]; x; x &= x - 1) {
            int c2 = G.cs(tt, w * 64 + __builtin_ctzll(x)); uint64_t bit = 1ull << (c2 & 63);
            if (Uu[c2 >> 6] & bit) { Uu[c2 >> 6] ^= bit; Nn[c2 >> 6] |= bit; rem[dl]--; }
            else if (!(Nn[c2 >> 6] & bit)) cf++;
          }
        }
      }
      conflicts += cf;
    });
    // counts
    std::vector<long> cc(T, 0); std::vector<long double> rr(T, 0);
    par([&](int t) {
      for (uint32_t dl = (uint32_t)((uint64_t)n * t / T); dl < (uint32_t)((uint64_t)n * (t + 1) / T); dl++) {
        const uint64_t* Nn = Nb + (size_t)dl * SW; int pc = 0;
        for (int w = 0; w < SW; w++) pc += __builtin_popcountll(Nn[w]);
        cc[t] += pc; rr[t] += (long double)pc * W[lo + dl];
      }
    });
    long shard_cells = 0; for (int t = 0; t < T; t++) { shard_cells += cc[t]; st.cells += cc[t]; st.raw += rr[t]; }
    // Bellman sample: 2,500 new cells of this shard must have a neighbour in the current frontier
    if (shard_cells) {
      for (int q = 0; q < 2500; q++) {
        uint32_t dl; const uint64_t* Nn;
        for (;;) { dl = (uint32_t)(rng() % n); Nn = Nb + (size_t)dl * SW; bool any = false; for (int w = 0; w < SW && !any; w++) any = Nn[w]; if (any) break; }
        std::vector<int> bits; for (int w = 0; w < SW; w++) for (uint64_t x = Nn[w]; x; x &= x - 1) bits.push_back(w * 64 + __builtin_ctzll(x));
        int c = bits[rng() % bits.size()]; bool ok = false;
        for (int m = 0; m < NMU && !ok; m++) { uint32_t e2; int c2; neighbour(lo + dl, c, m, e2, c2); ok = bit_in_file(fcur_rand, e2, c2); }
        st.bell_n++; st.bell_fail += !ok;
      }
    }
    wr(fu, Ub, (size_t)n * SLICE_B, (off_t)lo * SLICE_B);
    wr(fnext, Nb, (size_t)n * SLICE_B, (off_t)lo * SLICE_B);
    fprintf(LOG, "  layer %d shard %d: cells %ld (%.0fs)\n", d + 1, s, shard_cells, now() - t0); fflush(LOG);
  }
  st.conflicts = conflicts; st.pairs_fwd = pf; st.pairs_bwd = pb; st.wall = now() - t0; st.rss = rss_gib();
  return st;
}

static std::string ld(long double x) { char b[64]; snprintf(b, sizeof b, "%.0Lf", x); return b; }

// Bellman sample: n random cells of the frontier file fd_hi (depth d) each have a neighbour in fd_lo (depth d-1)
static void bellman_file(int fd_hi, int fd_lo, long want, uint64_t seed, long& bn, long& bfail) {
  std::mt19937_64 rng(seed); std::vector<uint64_t> sl(SW); bn = 0; bfail = 0;
  while (bn < want) {
    uint32_t e = (uint32_t)(rng() % NCLS);
    if (pread(fd_hi, sl.data(), SLICE_B, (off_t)e * SLICE_B) != (ssize_t)SLICE_B) { perror("pread"); exit(3); }
    std::vector<int> bits; for (int w = 0; w < SW; w++) for (uint64_t x = sl[w]; x; x &= x - 1) bits.push_back(w * 64 + __builtin_ctzll(x));
    if (bits.empty()) continue;
    int c = bits[rng() % bits.size()]; bool ok = false;
    for (int m = 0; m < NMU && !ok; m++) { uint32_t e2; int c2; neighbour(e, c, m, e2, c2); ok = bit_in_file(fd_lo, e2, c2); }
    bn++; bfail += !ok;
  }
}

int main(int argc, char** argv) {
  if (argc != 9) { fprintf(stderr, "usage: obtm_s3_bfs <geomdir> <tabdir> <workdir> <threads> <mini_cells_csv> <published.txt> <out.json> <b16_out.bin>\n"); return 2; }
  std::string gdir = argv[1], tdir = argv[2], wdir = argv[3]; T = atoi(argv[4]);
  auto csv = [](const std::string& s) { std::vector<long> v; size_t p = 0; while (p < s.size()) { size_t q = s.find(',', p); if (q == std::string::npos) q = s.size(); v.push_back(atol(s.substr(p, q - p).c_str())); p = q + 1; } return v; };
  std::vector<long> mini = csv(argv[5]);
  { std::ifstream in(argv[6]); std::string a, b; std::getline(in, a); std::getline(in, b); std::getline(in, PUB_TOTAL_CELLS); std::getline(in, PUB_TOTAL_RAW);
    auto c = csv(a), r = csv(b);
    if (c.size() != 17 || r.size() != 17) { fprintf(stderr, "bad published file\n"); return 2; }
    for (int i = 0; i < 17; i++) { PUB_CELLS[i] = c[i]; PUB_RAW[i] = r[i]; } }
  double t0 = now();
  G.load(gdir); K.load(tdir); NCLS = K.ncls; CC.build(G);
  for (int sy = 0; sy < NSYM; sy++) for (int m = 0; m < NMU; m++) if (G.conj[sy][m] >= NMU) { fprintf(stderr, "move subset not closed under symmetry\n"); return 1; }
  for (int m = 0; m < NMU; m++) if (G.move_inv[m] >= NMU) { fprintf(stderr, "move subset not closed under inverse\n"); return 1; }
  W.resize(NCLS); for (uint32_t k = 0; k < NCLS; k++) W[k] = (uint8_t)(16 / __builtin_popcount(K.stab[k]));
  fprintf(LOG, "loaded tables: %u classes (%.1fs, rss %.2f GiB)\n", NCLS, now() - t0, rss_gib());
  std::vector<LayerStat> stats;
  std::vector<std::vector<uint64_t>> L;
  L.push_back({0});
  if (K.rep[0] != 0) { fprintf(stderr, "class 0 is not the identity\n"); return 1; }
  { LayerStat s0{}; s0.depth = 0; s0.cells = 1; s0.raw = W[0]; stats.push_back(s0); }
  for (int d = 0; d < 9; d++) {
    double t1 = now(); long conf = 0;
    std::vector<uint64_t> empty;
    L.push_back(next_layer(L[d], d ? L[d - 1] : empty, conf));
    Count c = count_list(L[d + 1]);
    LayerStat s{}; s.depth = d + 1; s.cells = c.cells; s.raw = c.raw; s.wall = now() - t1; s.conflicts = conf; s.rss = rss_gib();
    stats.push_back(s);
    fprintf(LOG, "depth %d: cells %ld raw %s conflicts %ld (%.1fs, rss %.2f)\n", d + 1, c.cells, ld(c.raw).c_str(), conf, s.wall, s.rss);
    fflush(LOG);
    if (d + 1 < (int)mini.size() && c.cells != mini[d + 1]) { fprintf(stderr, "MISMATCH with mini_obtm_s3_bfs at depth %d\n", d + 1); return 1; }
    if (conf || c.cells != PUB_CELLS[d + 1] || (long)c.raw != PUB_RAW[d + 1]) { fprintf(stderr, "STOP: depth %d differs from the published layer (or closure conflict)\n", d + 1); return 1; }
  }
  std::string fU = wdir + "/U.bin", fA = wdir + "/FA.bin", fB = wdir + "/FB.bin";
  int fu = open_big(fU, true), fa = open_big(fA, true), fb = open_big(fB, true);
  int fa_r = open(fA.c_str(), O_RDONLY), fb_r = open(fB.c_str(), O_RDONLY);
  uint32_t nmax = 0; for (int s = 0; s < S; s++) nmax = std::max(nmax, shard_lo(s + 1) - shard_lo(s));
  uint64_t* Ub = (uint64_t*)aligned_alloc(16384, ((size_t)nmax * SLICE_B + 16383) / 16384 * 16384);
  uint64_t* Nb = (uint64_t*)aligned_alloc(16384, ((size_t)nmax * SLICE_B + 16383) / 16384 * 16384);
  uint64_t* chunk[2];
  for (auto& c : chunk) c = (uint64_t*)aligned_alloc(16384, ((size_t)CH * SLICE_B + 16383) / 16384 * 16384);
  std::vector<uint16_t> rem(nmax);
  {
    double t1 = now();
    for (int s = 0; s < S; s++) {
      uint32_t lo = shard_lo(s), hi = shard_lo(s + 1), n = hi - lo;
      par([&](int t) {
        for (uint32_t i = (uint32_t)((uint64_t)n * t / T); i < (uint32_t)((uint64_t)n * (t + 1) / T); i++) {
          uint64_t* u = Ub + (size_t)i * SW; for (int w = 0; w < SW - 1; w++) u[w] = ~0ull; u[SW - 1] = (1ull << 24) - 1;
          memset(Nb + (size_t)i * SW, 0, SLICE_B);
        }
      });
      for (int d = 0; d <= 9; d++) {
        auto a = std::lower_bound(L[d].begin(), L[d].end(), (uint64_t)lo << 15), b = std::lower_bound(L[d].begin(), L[d].end(), (uint64_t)hi << 15);
        for (auto it = a; it != b; ++it) {
          uint32_t dl = (uint32_t)(*it >> 15) - lo; int c = (int)(*it & 32767);
          Ub[(size_t)dl * SW + (c >> 6)] &= ~(1ull << (c & 63));
          if (d == 9) Nb[(size_t)dl * SW + (c >> 6)] |= 1ull << (c & 63);
        }
      }
      wr(fu, Ub, (size_t)n * SLICE_B, (off_t)lo * SLICE_B);
      wr(fa, Nb, (size_t)n * SLICE_B, (off_t)lo * SLICE_B);
    }
    fprintf(LOG, "disk init done (%.0fs)\n", now() - t1); fflush(LOG);
    for (auto& v : L) std::vector<uint64_t>().swap(v);
  }
  int cur = 0;  // 0: FA holds the current frontier
  const int LAST = 16;
  long b15n = 0, b15f = 0, b16n = 0, b16f = 0;
  bool layers_ok = true;
  for (int d = 9; d < LAST; d++) {
    int fc = cur ? fb : fa, fn = cur ? fa : fb, fcr = cur ? fb_r : fa_r;
    LayerStat s = disk_layer(d, fc, fn, fu, fcr, Ub, Nb, chunk, rem);
    stats.push_back(s);
    fprintf(LOG, "depth %d: cells %ld raw %s conflicts %ld bellman %ld/%ld fail, pairs fwd %ld bwd %ld (%.0fs, rss %.2f)\n", s.depth,
            s.cells, ld(s.raw).c_str(), s.conflicts, s.bell_fail, s.bell_n, s.pairs_fwd, s.pairs_bwd, s.wall, s.rss);
    fflush(LOG);
    cur ^= 1;
    if (s.conflicts || s.bell_fail || s.cells != PUB_CELLS[s.depth] || (long)s.raw != PUB_RAW[s.depth]) {
      fprintf(stderr, "STOP: depth %d differs from the published layer (or conflict / Bellman failure)\n", s.depth); layers_ok = false; break;
    }
    if (s.depth == 15) {  // files now hold depth 14 (other) and 15 (cur); sample before 14 is overwritten
      double tb = now(); bellman_file(cur ? fb_r : fa_r, cur ? fa_r : fb_r, 100000, 20261215, b15n, b15f);
      fprintf(LOG, "bellman15: %ld/%ld fail (%.0fs)\n", b15f, b15n, now() - tb); fflush(LOG);
    }
  }
  if (!layers_ok) return 1;
  // ---- terminal: the unvisited set after layer 16 must be empty; write the depth-16 cells sorted
  double tt0 = now();
  int f16 = cur ? fb_r : fa_r, f15 = cur ? fa_r : fb_r;
  long unvisited = 0;
  FILE* bo = fopen(argv[8], "wb"); if (!bo) { perror("b16 out"); return 3; }
  long b16_written = 0; long double b16_raw = 0;
  std::vector<uint64_t> keys;
  for (int s = 0; s < S; s++) {
    uint32_t lo = shard_lo(s), hi = shard_lo(s + 1), n = hi - lo;
    rd(fu, Ub, (size_t)n * SLICE_B, (off_t)lo * SLICE_B);
    for (uint32_t i = 0; i < n; i++) { const uint64_t* u = Ub + (size_t)i * SW; for (int w = 0; w < SW; w++) unvisited += __builtin_popcountll(u[w]); }
    rd(f16, Nb, (size_t)n * SLICE_B, (off_t)lo * SLICE_B);
    keys.clear();
    for (uint32_t i = 0; i < n; i++) { const uint64_t* x = Nb + (size_t)i * SW; for (int w = 0; w < SW; w++) for (uint64_t y = x[w]; y; y &= y - 1) { keys.push_back((uint64_t)(lo + i) << 15 | (uint64_t)(w * 64 + __builtin_ctzll(y))); b16_raw += W[lo + i]; } }
    if (fwrite(keys.data(), 8, keys.size(), bo) != keys.size()) { perror("fwrite"); return 3; }
    b16_written += (long)keys.size();
  }
  fclose(bo);
  bellman_file(f16, f15, 100000, 20261216, b16n, b16f);
  fprintf(LOG, "terminal: unvisited after 16 = %ld; depth-16 cells written %ld raw %s; bellman16 %ld/%ld fail (%.0fs)\n",
          unvisited, b16_written, ld(b16_raw).c_str(), b16f, b16n, now() - tt0); fflush(LOG);
  // ---- output
  long double tc = 0, tr = 0; for (auto& s : stats) { tc += s.cells; tr += s.raw; }
  bool match = stats.size() == 17;
  for (size_t i = 0; i < stats.size() && i < 17; i++) match &= stats[i].cells == PUB_CELLS[i] && (long)stats[i].raw == PUB_RAW[i];
  long conf_total = 0, bell_fail_total = 0; for (auto& s : stats) { conf_total += s.conflicts; bell_fail_total += s.bell_fail; }
  bool ok = match && ld(tc) == PUB_TOTAL_CELLS && ld(tr) == PUB_TOTAL_RAW && unvisited == 0 && b16_written == PUB_CELLS[16] &&
            (long)b16_raw == PUB_RAW[16] && conf_total == 0 && bell_fail_total == 0 && b15f == 0 && b16f == 0;
  FILE* f = fopen(argv[7], "w");
  fprintf(f, "{\n \"metric\": \"OBTM stage 3, 20 H3 moves\",\n \"layers\": [\n");
  for (size_t i = 0; i < stats.size(); i++) {
    auto& s = stats[i];
    fprintf(f, "  {\"depth\": %d, \"cells\": %ld, \"raw\": %s, \"published_cells\": %ld, \"published_raw\": %ld, \"match\": %s, \"wall_s\": %.1f, "
               "\"closure_conflicts\": %ld, \"bellman_samples\": %ld, \"bellman_failures\": %ld, \"pairs_forward\": %ld, "
               "\"pairs_backward\": %ld, \"peak_rss_gib\": %.2f}%s\n",
            s.depth, s.cells, ld(s.raw).c_str(), i < 17 ? PUB_CELLS[i] : -1, i < 17 ? PUB_RAW[i] : -1,
            (i < 17 && s.cells == PUB_CELLS[i] && (long)s.raw == PUB_RAW[i]) ? "true" : "false", s.wall, s.conflicts,
            s.bell_n, s.bell_fail, s.pairs_fwd, s.pairs_bwd, s.rss, i + 1 < stats.size() ? "," : "");
  }
  fprintf(f, " ],\n \"total_cells\": %s,\n \"total_raw\": %s,\n \"published_total_cells\": %s,\n \"published_total_raw\": %s,\n",
          ld(tc).c_str(), ld(tr).c_str(), PUB_TOTAL_CELLS.c_str(), PUB_TOTAL_RAW.c_str());
  fprintf(f, " \"all_17_layers_match_published\": %s,\n \"unvisited_after_16\": %ld,\n \"diameter\": %d,\n", match ? "true" : "false",
          unvisited, unvisited == 0 && stats.size() == 17 ? 16 : -1);
  fprintf(f, " \"b16_cells_written\": %ld,\n \"b16_raw\": %s,\n \"bellman_depth15_samples\": %ld,\n \"bellman_depth15_failures\": %ld,\n"
             " \"bellman_depth16_samples\": %ld,\n \"bellman_depth16_failures\": %ld,\n \"closure_conflicts_total\": %ld,\n"
             " \"per_layer_bellman_failures_total\": %ld,\n \"wall_s\": %.0f,\n \"status\": \"%s\"\n}\n",
          b16_written, ld(b16_raw).c_str(), b15n, b15f, b16n, b16f, conf_total, bell_fail_total, now() - t0, ok ? "PASS" : "FAIL");
  fclose(f);
  fprintf(LOG, "status %s (%.0fs)\n", ok ? "PASS" : "FAIL", now() - t0);
  return ok ? 0 : 1;
}
