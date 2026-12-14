#include <cstring>
#include <cstdint>
// E016-A: full exact BT stage-3 BFS over the 440,974,716,000 cells (14,999,140 Edge3 classes x 29,400 Center3).
//   bt_s3_bfs <geomdir> <tabdir> <workdir> <threads> <mini.json-counts "r0,r1,..;c0,c1,.."> <out.json>
// Phase 1 (RAM): depths 0..9 as sorted cell lists (key = e << 15 | c), with stabiliser duplicate closure; depths 0..7
// must equal the independent mini_s3_bfs counts before anything else runs.
// Phase 2 (disk): 1-bit sets U (unvisited), FA/FB (alternating frontiers), each 14,999,140 x 3,680 B, F_NOCACHE.
// Layer d -> d+1, shard by shard (8 shards of destination classes in RAM: U[s], N[s]); the current frontier is streamed in
// 16,384-slice chunks.  Pairs (src slice, move) are bucketed by destination group; a group is processed by one thread at
// a time (no atomics).  Per pair: forward over the frontier bits (c -> cf[m][s1][c]) or backward over the remaining
// unvisited bits (c' -> ci[m][s1][c']), whichever is smaller.  After the stream, stabiliser duplicate closure.
// Terminal: after layer 14 every cell still unvisited is checked against all 29 neighbours in frontier 14.
#include <fcntl.h>
#include <sys/resource.h>
#include <unistd.h>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <future>
#include <random>
#include <thread>

#include "s3bt.hpp"

using namespace s3bt;
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static int T = 10;
template <class F> static void par(F f) { std::vector<std::thread> th; for (int t = 0; t < T; t++) th.emplace_back(f, t); for (auto& x : th) x.join(); }
static double rss_gib() {
  rusage r;
  getrusage(RUSAGE_SELF, &r);
#ifdef __APPLE__
  return r.ru_maxrss / 1073741824.0;
#else
  return r.ru_maxrss / 1048576.0; // Linux reports KiB
#endif
}
static FILE* LOG = stderr;

static const long BYUN_CELLS[16] = {1, 2, 21, 161, 1241, 11370, 118119, 1343991, 16060630, 193946480, 2292495217L,
                                    23951494782L, 161124758056L, 247678669058L, 5715816866L, 5};
static const long BYUN_RAW[16] = {1, 3, 49, 600, 7814, 102809, 1348606, 17868420, 234452146, 2974523970L, 35959010450L,
                                  380135222472L, 2571726262872L, 3958934429976L, 91340289756L, 56};
static const char* BYUN_TOTAL_CELLS = "440974716000";
static const char* BYUN_TOTAL_RAW = "7041323520000";

static Geom G; static Cls K; static CellC CC;
static std::vector<uint8_t> W;  // 16 / |Stab|
static uint32_t NCLS;
static constexpr size_t SLICE_B = SW * 8;

// ---------------- file I/O ----------------
static int open_big(const std::string& f, bool create) {
  int fd = open(f.c_str(), O_RDWR | (create ? O_CREAT : 0), 0644);
  if (fd < 0) { perror(f.c_str()); exit(3); }
  if (create && ftruncate(fd, (off_t)NCLS * SLICE_B)) { perror("ftruncate"); exit(3); }
#ifdef F_NOCACHE
  fcntl(fd, F_NOCACHE, 1);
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
  par([&](int t) { for (size_t i = n * t / T; i < n * (t + 1) / T; i++) for (int m = 0; m < NM; m++) cnt[t][bucket(gen(cur[i], m))]++; });
  std::vector<size_t> bstart(NB + 1, 0);
  std::vector<std::vector<size_t>> off(T, std::vector<size_t>(NB));
  size_t tot = 0;
  for (int b = 0; b < NB; b++) { bstart[b] = tot; for (int t = 0; t < T; t++) { off[t][b] = tot; tot += cnt[t][b]; } }
  bstart[NB] = tot;
  std::vector<uint64_t> buf(tot);
  par([&](int t) { auto o = off[t]; for (size_t i = n * t / T; i < n * (t + 1) / T; i++) for (int m = 0; m < NM; m++) { uint64_t k = gen(cur[i], m); buf[o[bucket(k)]++] = k; } });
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
            for (int m = 0; m < NM; m++) {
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
        for (int m = 0; m < NM && !ok; m++) { uint32_t e2; int c2; neighbour(lo + dl, c, m, e2, c2); ok = bit_in_file(fcur_rand, e2, c2); }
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

int main(int argc, char** argv) {
  if (argc != 7) { fprintf(stderr, "usage: bt_s3_bfs <geomdir> <tabdir> <workdir> <threads> <mini_cells_csv> <out.json>\n"); return 2; }
  std::string gdir = argv[1], tdir = argv[2], wdir = argv[3]; T = atoi(argv[4]);
  std::vector<long> mini; { std::string s = argv[5]; size_t p = 0; while (p < s.size()) { size_t q = s.find(',', p); if (q == std::string::npos) q = s.size(); mini.push_back(atol(s.substr(p, q - p).c_str())); p = q + 1; } }
  double t0 = now();
  G.load(gdir); K.load(tdir); NCLS = K.ncls; CC.build(G);
  W.resize(NCLS); for (uint32_t k = 0; k < NCLS; k++) W[k] = (uint8_t)(16 / __builtin_popcount(K.stab[k]));
  fprintf(LOG, "loaded tables: %u classes (%.1fs, rss %.2f GiB)\n", NCLS, now() - t0, rss_gib());
  std::vector<LayerStat> stats;
  // ---- phase 1
  std::vector<std::vector<uint64_t>> L;
  L.push_back({0});  // identity Edge3 (index 0 = class 0) and solved centre (0)
  if (K.rep[0] != 0) { fprintf(stderr, "class 0 is not the identity\n"); return 1; }
  { LayerStat s0{}; s0.depth = 0; s0.cells = 1; s0.raw = W[0]; stats.push_back(s0); }
  // closure of depth 0
  for (int d = 0; d < 9; d++) {
    double t1 = now(); long conf = 0;
    std::vector<uint64_t> empty;
    L.push_back(next_layer(L[d], d ? L[d - 1] : empty, conf));
    Count c = count_list(L[d + 1]);
    LayerStat s{}; s.depth = d + 1; s.cells = c.cells; s.raw = c.raw; s.wall = now() - t1; s.conflicts = conf; s.rss = rss_gib();
    stats.push_back(s);
    fprintf(LOG, "depth %d: cells %ld raw %s conflicts %ld (%.1fs, rss %.2f)\n", d + 1, c.cells, ld(c.raw).c_str(), conf, s.wall, s.rss);
    fflush(LOG);
    if (d + 1 < (int)mini.size() && c.cells != mini[d + 1]) { fprintf(stderr, "MISMATCH with mini_s3_bfs at depth %d\n", d + 1); return 1; }
    if (conf || c.cells != BYUN_CELLS[d + 1] || (long)c.raw != BYUN_RAW[d + 1]) { fprintf(stderr, "STOP: depth %d differs from the published layer (or closure conflict)\n", d + 1); return 1; }
  }
  // ---- phase 2
  std::string fU = wdir + "/U.bin", fA = wdir + "/FA.bin", fB = wdir + "/FB.bin";
  int fu = open_big(fU, true), fa = open_big(fA, true), fb = open_big(fB, true);
  int fa_r = open(fA.c_str(), O_RDONLY), fb_r = open(fB.c_str(), O_RDONLY);
  uint32_t nmax = 0; for (int s = 0; s < S; s++) nmax = std::max(nmax, shard_lo(s + 1) - shard_lo(s));
  uint64_t* Ub = (uint64_t*)aligned_alloc(16384, ((size_t)nmax * SLICE_B + 16383) / 16384 * 16384);
  uint64_t* Nb = (uint64_t*)aligned_alloc(16384, ((size_t)nmax * SLICE_B + 16383) / 16384 * 16384);
  uint64_t* chunk[2];
  for (auto& c : chunk) c = (uint64_t*)aligned_alloc(16384, ((size_t)CH * SLICE_B + 16383) / 16384 * 16384);
  std::vector<uint16_t> rem(nmax);
  {  // init: U = all valid cells minus depths 0..9, FA = depth 9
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
  const int LAST = 14;
  for (int d = 9; d < LAST; d++) {
    int fc = cur ? fb : fa, fn = cur ? fa : fb, fcr = cur ? fb_r : fa_r;
    LayerStat s = disk_layer(d, fc, fn, fu, fcr, Ub, Nb, chunk, rem);
    stats.push_back(s);
    fprintf(LOG, "depth %d: cells %ld raw %s conflicts %ld bellman %ld/%ld fail, pairs fwd %ld bwd %ld (%.0fs, rss %.2f)\n", s.depth,
            s.cells, ld(s.raw).c_str(), s.conflicts, s.bell_fail, s.bell_n, s.pairs_fwd, s.pairs_bwd, s.wall, s.rss);
    fflush(LOG);
    cur ^= 1;
    if (s.conflicts || s.bell_fail || s.cells != BYUN_CELLS[s.depth] || (long)s.raw != BYUN_RAW[s.depth]) {
      fprintf(stderr, "STOP: depth %d differs from the published layer (or conflict / Bellman failure)\n", s.depth); return 1;
    }
  }
  // ---- terminal: cells still unvisited after layer 14
  double tt0 = now();
  int f14 = cur ? fb_r : fa_r, f13 = cur ? fa_r : fb_r;  // cur now names the file holding depth 14
  struct Rem { uint32_t e; int c; int nb14; };
  std::vector<Rem> remc;
  for (int s = 0; s < S; s++) {
    uint32_t lo = shard_lo(s), hi = shard_lo(s + 1), n = hi - lo;
    rd(fu, Ub, (size_t)n * SLICE_B, (off_t)lo * SLICE_B);
    for (uint32_t i = 0; i < n; i++) { const uint64_t* u = Ub + (size_t)i * SW; for (int w = 0; w < SW; w++) for (uint64_t x = u[w]; x; x &= x - 1) if (remc.size() < 10000000) remc.push_back({lo + i, w * 64 + __builtin_ctzll(x), 0}); }
  }
  long all_have_nb = 0, strict = 0; long double rem_raw = 0;
  for (auto& r : remc) {
    for (int m = 0; m < NM; m++) { uint32_t e2; int c2; neighbour(r.e, r.c, m, e2, c2); r.nb14 += bit_in_file(f14, e2, c2); }
    all_have_nb += r.nb14 > 0; strict += r.nb14 == NM; rem_raw += W[r.e];
  }
  // Bellman: 100,000 random depth-14 cells (random slice with depth-14 bits, random bit) have a neighbour in depth 13
  std::mt19937_64 rng(20261213); long bn = 0, bfail = 0; std::vector<uint64_t> sl(SW);
  while (bn < 100000) {
    uint32_t e = (uint32_t)(rng() % NCLS);
    if (pread(f14, sl.data(), SLICE_B, (off_t)e * SLICE_B) != (ssize_t)SLICE_B) { perror("pread"); return 3; }
    std::vector<int> bits; for (int w = 0; w < SW; w++) for (uint64_t x = sl[w]; x; x &= x - 1) bits.push_back(w * 64 + __builtin_ctzll(x));
    if (bits.empty()) continue;
    int c = bits[rng() % bits.size()]; bool ok = false;
    for (int m = 0; m < NM && !ok; m++) { uint32_t e2; int c2; neighbour(e, c, m, e2, c2); ok = bit_in_file(f13, e2, c2); }
    bn++; bfail += !ok;
  }
  fprintf(LOG, "terminal: %zu remaining cells, %ld with a depth-14 neighbour, %ld strict maxima, raw %s; bellman14 %ld/%ld fail (%.0fs)\n",
          remc.size(), all_have_nb, strict, ld(rem_raw).c_str(), bfail, bn, now() - tt0);
  if (all_have_nb == (long)remc.size()) {
    LayerStat s{}; s.depth = LAST + 1; s.cells = (long)remc.size(); s.raw = rem_raw; stats.push_back(s);
  }
  // ---- output
  long double tc = 0, tr = 0; for (auto& s : stats) { tc += s.cells; tr += s.raw; }
  bool match = stats.size() == 16;
  for (size_t i = 0; i < stats.size() && i < 16; i++) match &= stats[i].cells == BYUN_CELLS[i] && (long)stats[i].raw == BYUN_RAW[i];
  long conf_total = 0, bell_fail_total = 0; for (auto& s : stats) { conf_total += s.conflicts; bell_fail_total += s.bell_fail; }
  bool ok = match && ld(tc) == BYUN_TOTAL_CELLS && ld(tr) == BYUN_TOTAL_RAW && all_have_nb == (long)remc.size() &&
            strict == (long)remc.size() && conf_total == 0 && bell_fail_total == 0 && bfail == 0;
  FILE* f = fopen(argv[6], "w");
  fprintf(f, "{\n \"layers\": [\n");
  for (size_t i = 0; i < stats.size(); i++) {
    auto& s = stats[i];
    fprintf(f, "  {\"depth\": %d, \"cells\": %ld, \"raw\": %s, \"byun_cells\": %ld, \"byun_raw\": %ld, \"match\": %s, \"wall_s\": %.1f, "
               "\"closure_conflicts\": %ld, \"bellman_samples\": %ld, \"bellman_failures\": %ld, \"pairs_forward\": %ld, "
               "\"pairs_backward\": %ld, \"peak_rss_gib\": %.2f}%s\n",
            s.depth, s.cells, ld(s.raw).c_str(), i < 16 ? BYUN_CELLS[i] : -1, i < 16 ? BYUN_RAW[i] : -1,
            (i < 16 && s.cells == BYUN_CELLS[i] && (long)s.raw == BYUN_RAW[i]) ? "true" : "false", s.wall, s.conflicts,
            s.bell_n, s.bell_fail, s.pairs_fwd, s.pairs_bwd, s.rss, i + 1 < stats.size() ? "," : "");
  }
  fprintf(f, " ],\n \"total_cells\": %s,\n \"total_raw\": %s,\n \"byun_total_cells\": %s,\n \"byun_total_raw\": %s,\n",
          ld(tc).c_str(), ld(tr).c_str(), BYUN_TOTAL_CELLS, BYUN_TOTAL_RAW);
  fprintf(f, " \"all_16_layers_match_byun\": %s,\n \"remaining_after_14\": [\n", match ? "true" : "false");
  for (size_t i = 0; i < remc.size() && i < 1000; i++) {
    auto& r = remc[i]; P12 p = eperm(K.rep[r.e]); auto& c3 = G.c3[r.c];
    fprintf(f, "  {\"class\": %u, \"c\": %d, \"stab\": %d, \"raw\": %d, \"rep_index\": %u, \"pi\": [", r.e, r.c,
            __builtin_popcount(K.stab[r.e]), W[r.e], K.rep[r.e]);
    for (int j = 0; j < 12; j++) fprintf(f, "%s%d", j ? ", " : "", p[j]);
    fprintf(f, "], \"c3_ud_fb_rl_bit\": [%d, %d, %d, %d], \"neighbours_at_depth14\": %d}%s\n", c3[0], c3[1], c3[2], c3[3], r.nb14,
            i + 1 < remc.size() ? "," : "");
  }
  fprintf(f, " ],\n \"remaining_cells\": %zu,\n \"remaining_raw\": %s,\n \"remaining_with_depth14_neighbour\": %ld,\n"
             " \"strict_maxima\": %ld,\n \"diameter_le_15\": %s,\n",
          remc.size(), ld(rem_raw).c_str(), all_have_nb, strict, all_have_nb == (long)remc.size() ? "true" : "false");
  fprintf(f, " \"bellman_depth14_samples\": %ld,\n \"bellman_depth14_failures\": %ld,\n \"closure_conflicts_total\": %ld,\n"
             " \"per_layer_bellman_failures_total\": %ld,\n \"frontier14_file\": \"%s\",\n \"frontier13_file\": \"%s\",\n"
             " \"wall_s\": %.0f,\n \"status\": \"%s\"\n}\n",
          bn, bfail, conf_total, bell_fail_total, cur ? "FB.bin" : "FA.bin", cur ? "FA.bin" : "FB.bin", now() - t0, ok ? "PASS" : "FAIL");
  fclose(f);
  fprintf(LOG, "status %s (%.0fs)\n", ok ? "PASS" : "FAIL", now() - t0);
  return ok ? 0 : 1;
}
