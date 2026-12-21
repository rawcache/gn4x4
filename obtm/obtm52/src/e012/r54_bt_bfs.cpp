// E012 r54_bt_bfs: exact phase-1 BFS on the pinned r54 dense symmetry quotient (6,902,491,710 classes) for a chosen
// move set: the 36 OBTM literal moves (self-test) or the 54 rotation-reduced BT moves.
//
// Shared (read-only, pinned): r54 full_orbit_index.cpp / enhanced_dense_bfs_mt.cpp (dense class index, centre_move,
// move_edges, 48 symmetries, targets).  Everything else (BT move construction, class-graph closure check, per-(a-orbit,
// move) relative-bit maps, top-down / bottom-up BFS driver, 4-bit table, tracing) is written here.
//
// BT move index = 18*axis + 3*block + (e-1); axis 0 U, 1 R, 2 F; block 0 [1], 1 [2], 2 [3], 3 [4], 4 [12], 5 [23]
// (layers counted from the U/R/F face); e = quarter turns clockwise seen from the U/R/F face.  Each BT move is built as
// a product of r54 literal moves (centre_move + move_edges): [1]=U, [4]=D^-1, [12]=Uw, [2]=Uw U^-1, [3]=Dw^-1 D,
// [23]=[2][3] (all per power e; same-axis factors commute).  The fixed-frame blocks [34],[123],[234] equal [12]^-1,
// [4]^-1, [1]^-1 times a whole-cube rotation; rotations are among the 48 slot symmetries of the quotient and are even on
// wings, so they add no classes (checked in Python against geom.py: results/E012/bt_moves.json).
//
// Correctness checks run at start-up: (1) class-graph closure: for every symmetry s and move m there are a move m' and a
// symmetry t with T_m o T_s = T_t o T_m' as slot maps and equal wing parity (so class distances are well defined);
// (2) exact inverses exist; (3) the fast (orbit,move) maps agree with r54 dense_id(literal move) on random classes.
//
// Table file: 4 bits per dense id, id 2k in the low nibble of byte k, 0..14 = depth, 15 = unvisited.  No header.
// Commands:
//   dumpmoves <out.json>
//   bfs <obtm|bt> <threads> <maxd|-1> <out.nib|-> <out.json> [--ball <ball8.bin>] [--mode auto|td:<k>]
//        [--maxids <out.bin>]   (td:<k>: top-down for layers <= k, bottom-up after)
//   trace <bt|obtm> <nib> <n> <seed> <out.jsonl>
#define ENHANCED_DENSE_BFS_MT_NO_MAIN
#include "enhanced_dense_bfs_mt.cpp"

#include <cstdio>
#include <cstring>
#include <fstream>
#include <sstream>
#include <thread>
// explicit standard headers (E035: no reliance on transitive includes; Linux GCC / Clang)
#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <iostream>
#include <memory>
#include <random>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace e12 {
using u64 = uint64_t;
using u32 = uint32_t;
constexpr u64 NCLS = 6902491710ull;
constexpr std::array<u64, 13> kHist = {4, 9, 41, 406, 4421, 54523, 712560, 9349475, 118573717,
                                       1242871835, 4670577531ull, 860329718, 17470};

Permutation ident() { Permutation p{}; for (int i = 0; i < 24; ++i) p[i] = i; return p; }
std::array<uint8_t, 24> dest_of(const Permutation& v) { std::array<uint8_t, 24> d{}; for (int p = 0; p < 24; ++p) d[v[p]] = p; return d; }

struct MoveSet {
  std::vector<Permutation> vals;  // r54 "values" arrays (content at p came from vals[p])
  std::vector<uint8_t> par;
  std::vector<std::string> name;
  int size() const { return int(vals.size()); }
};

MoveSet obtm_moves() {
  MoveSet M;
  const char* fam[12] = {"U", "R", "F", "D", "L", "B", "Uw", "Rw", "Fw", "Dw", "Lw", "Bw"};
  const char* suf[3] = {"", "2", "'"};
  for (int m = 0; m < 36; ++m) {
    Permutation c = ident(), w = ident();
    center_move(c, m); move_edges(w, m);
    M.vals.push_back(c); M.par.push_back(parity_of(w));
    M.name.push_back(std::string(fam[m / 3]) + suf[m % 3]);
  }
  return M;
}

MoveSet bt_moves() {
  MoveSet M;
  const char* ax[3] = {"U", "R", "F"};
  const char* blk[6] = {"[1]", "[2]", "[3]", "[4]", "[12]", "[23]"};
  for (int a = 0; a < 3; ++a)
    for (int b = 0; b < 6; ++b)
      for (int e = 1; e <= 3; ++e) {
        Permutation c = ident(), w = ident();
        auto term = [&](int family, int power) {
          power = ((power % 4) + 4) % 4;
          if (!power) return;
          center_move(c, 3 * family + power - 1); move_edges(w, 3 * family + power - 1);
        };
        const int F = a, Fo = a + 3, W = 6 + a, Wo = 9 + a;
        if (b == 0) term(F, e);
        if (b == 3) term(Fo, -e);
        if (b == 4) term(W, e);
        if (b == 1 || b == 5) { term(W, e); term(F, -e); }
        if (b == 2 || b == 5) { term(Wo, -e); term(Fo, e); }
        M.vals.push_back(c); M.par.push_back(parity_of(w));
        M.name.push_back(std::string(ax[a]) + blk[b] + std::to_string(e));
      }
  return M;
}

struct Engine {
  std::array<Permutation, 48> sym;
  std::vector<ChunkTransform> tr;
  std::unique_ptr<AOrbitIndex> A;
  std::unique_ptr<DenseFullOrbitIndex> I;
  MoveSet M;
  std::vector<ChunkTransform> mtr;
  struct Tr { uint16_t dst; uint8_t par; uint8_t bperm[16]; uint8_t cperm[8]; };
  std::vector<Tr> T;  // [orbit * nm + m]
  std::vector<uint16_t> unB, rk16;
  std::vector<uint8_t> unC, rk8;
  std::vector<uint8_t> nontriv;
  int nm = 0;

  explicit Engine(MoveSet ms) : M(std::move(ms)) {
    sym = enumerate_symmetries();
    for (auto& s : sym) tr.emplace_back(s);
    A = std::make_unique<AOrbitIndex>(sym, tr);
    I = std::make_unique<DenseFullOrbitIndex>(tr, *A);
    require(I->total_orbits == NCLS, "class count");
    nm = M.size();
    for (auto& v : M.vals) mtr.emplace_back(v);
    closure_check();
    unB.resize(6435); rk16.assign(65536, 0xFFFF); unC.resize(35); rk8.assign(256, 0xFF);
    std::vector<int> p16(16), p8(8);
    for (int i = 0; i < 16; ++i) p16[i] = i;
    for (int i = 0; i < 8; ++i) p8[i] = i;
    for (u32 r = 0; r < 6435; ++r) unB[r] = relative_unrank(r, p16, 8);
    for (u32 r = 0; r < 35; ++r) unC[r] = relative_unrank(r, p8, 4);
    for (u32 v = 0; v < 65536; ++v) if (std::popcount(v) == 8) rk16[v] = relative_rank(0xFFFF, v, 8);
    for (u32 v = 0; v < 256; ++v) if (std::popcount(v) == 4) rk8[v] = relative_rank(0xFF, v, 4);
    nontriv.resize(kAOrbits);
    for (int o = 0; o < kAOrbits; ++o) nontriv[o] = I->blocks[o].nontrivial;
    T.resize(size_t(kAOrbits) * nm);
    std::vector<std::array<uint8_t, 24>> dm(nm);
    for (int m = 0; m < nm; ++m) dm[m] = dest_of(M.vals[m]);
    for (int o = 0; o < kAOrbits; ++o) {
      const u32 a = A->representatives[o];
      int O[16], In[8], no = 0, ni = 0;
      for (int p = 0; p < 24; ++p) (a >> p & 1) ? (void)(In[ni++] = p) : (void)(O[no++] = p);
      for (int m = 0; m < nm; ++m) {
        Tr& t = T[size_t(o) * nm + m];
        const u32 ma = mtr[m](a);
        const u32 rk = rank_mask(ma, 24, 8);
        t.dst = A->orbit_by_rank[rk];
        const uint8_t s = A->symmetry_to_rep[rk];
        const auto ds = dest_of(sym[s]);
        const u32 a2 = A->representatives[t.dst];
        require(tr[s](ma) == a2, "normalisation");
        int pos2[24];
        int k2o = 0, k2i = 0;
        for (int p = 0; p < 24; ++p) pos2[p] = (a2 >> p & 1) ? k2i++ : k2o++;
        for (int k = 0; k < 16; ++k) { const int q = ds[dm[m][O[k]]]; require(!(a2 >> q & 1), "b side"); t.bperm[k] = pos2[q]; }
        for (int k = 0; k < 8; ++k) { const int q = ds[dm[m][In[k]]]; require(a2 >> q & 1, "c side"); t.cperm[k] = pos2[q]; }
        t.par = M.par[m];
      }
    }
    verify(4000);
  }

  void closure_check() {
    std::vector<std::array<uint8_t, 24>> dm(nm), dsy(48);
    for (int m = 0; m < nm; ++m) dm[m] = dest_of(M.vals[m]);
    for (int s = 0; s < 48; ++s) dsy[s] = dest_of(sym[s]);
    for (int s = 0; s < 48; ++s)
      for (int m = 0; m < nm; ++m) {
        std::array<uint8_t, 24> lhs;
        for (int x = 0; x < 24; ++x) lhs[x] = dm[m][dsy[s][x]];
        bool ok = false;
        for (int m2 = 0; m2 < nm && !ok; ++m2) {
          if (M.par[m2] != M.par[m]) continue;
          for (int t = 0; t < 48 && !ok; ++t) {
            bool eq = true;
            for (int x = 0; x < 24 && eq; ++x) eq = lhs[x] == dsy[t][dm[m2][x]];
            ok = eq;
          }
        }
        require(ok, "class-graph closure fails for symmetry " + std::to_string(s) + " move " + M.name[m]);
      }
    for (int m = 0; m < nm; ++m) {
      bool ok = false;
      for (int m2 = 0; m2 < nm && !ok; ++m2) {
        bool eq = M.par[m2] == M.par[m];
        for (int x = 0; x < 24 && eq; ++x) eq = dm[m2][dm[m][x]] == x;
        ok = eq;
      }
      require(ok, "no exact inverse for " + M.name[m]);
    }
    std::cerr << "closure check PASS (" << 48 * nm << " conjugates, " << nm << " inverses)\n";
  }

  struct Maps { uint16_t mb[6435]; uint8_t mc[35]; };
  void build(const Tr& t, Maps& mp) const {
    uint16_t lo[256], hi[256];
    uint8_t c8[256];
    lo[0] = hi[0] = 0; c8[0] = 0;
    for (u32 v = 1; v < 256; ++v) {
      const int k = std::countr_zero(v);
      lo[v] = lo[v & (v - 1)] | uint16_t(1u << t.bperm[k]);
      hi[v] = hi[v & (v - 1)] | uint16_t(1u << t.bperm[k + 8]);
      c8[v] = c8[v & (v - 1)] | uint8_t(1u << t.cperm[k]);
    }
    for (u32 r = 0; r < 6435; ++r) { const u32 u = unB[r]; mp.mb[r] = rk16[lo[u & 255] | hi[u >> 8]]; }
    for (u32 r = 0; r < 35; ++r) mp.mc[r] = rk8[c8[unC[r]]];
  }
  inline u64 nbr(const Tr& t, const Maps& mp, u32 packed) const {  // packed = br<<7 | cr<<1 | p
    const u32 tail = ((u32(mp.mb[packed >> 7]) * 35 + mp.mc[(packed >> 1) & 63]) << 1) | ((packed ^ t.par) & 1);
    if (!nontriv[t.dst]) return I->offsets[t.dst] + tail;
    const OrbitBlock& B = I->blocks[t.dst];
    return I->offsets[t.dst] + B.local_rank(B.canonical_tail(tail));
  }
  static u32 pack(u32 tail) { const u32 pr = tail >> 1; return ((pr / 35) << 7) | ((pr % 35) << 1) | (tail & 1); }
  u32 tail_of(int o, u32 local) const { return nontriv[o] ? I->blocks[o].local_select(local) : local; }
  int orbit_of(u64 id) const { return int(std::upper_bound(I->offsets.begin(), I->offsets.end(), id) - I->offsets.begin() - 1); }
  EnhancedState literal(const EnhancedState& s, int m) const {
    return {mtr[m](s.a), mtr[m](s.b), mtr[m](s.c), uint8_t(s.parity ^ M.par[m])};
  }
  void verify(int samples) const {
    std::mt19937_64 rng(0xE012);
    auto mp = std::make_unique<Maps>();
    for (int i = 0; i < samples; ++i) {
      u64 id = rng() % NCLS;
      if (i < 64) id = I->offsets[rng() % kAOrbits];  // include orbit starts
      if (i % 7 == 0) {  // a class in a nontrivial-stabiliser orbit
        int o; do o = rng() % kAOrbits; while (!nontriv[o]);
        id = I->offsets[o] + rng() % (I->offsets[o + 1] - I->offsets[o]);
      }
      const int o = orbit_of(id);
      const EnhancedState s = I->representative(id);
      require(I->dense_id(s) == id, "representative round trip");
      const u32 pk = pack(tail_of(o, u32(id - I->offsets[o])));
      for (int m = 0; m < nm; ++m) {
        const Tr& t = T[size_t(o) * nm + m];
        build(t, *mp);
        require(nbr(t, *mp, pk) == I->dense_id(literal(s, m)), "fast neighbour != r54 dense_id(literal move) for " + M.name[m]);
      }
    }
    std::cerr << "fast neighbour map == r54 dense_id on " << samples << " classes x " << nm << " moves PASS\n";
  }
};

// ---------------------------------------------------------------- BFS
struct Table {
  u64 n;
  std::unique_ptr<uint8_t[]> nib;
  explicit Table(u64 n_) : n(n_), nib(new uint8_t[(n_ + 1) / 2]) {}
  inline int get(u64 id) const { return (nib[id >> 1] >> ((id & 1) << 2)) & 15; }
  inline void set(u64 id, int d) { uint8_t& b = nib[id >> 1]; b = (id & 1) ? uint8_t((b & 0x0F) | (d << 4)) : uint8_t((b & 0xF0) | d); }
};
inline bool tst(const u64* w, u64 id) { return w[id >> 6] >> (id & 63) & 1; }
inline void aor(u64* w, u64 id) { __atomic_fetch_or(&w[id >> 6], u64(1) << (id & 63), __ATOMIC_RELAXED); }

template <class F> void par_for(unsigned th, F&& f) {
  std::vector<std::thread> ws;
  for (unsigned t = 1; t < th; ++t) ws.emplace_back(f, t);
  f(0u);
  for (auto& w : ws) w.join();
}
template <class F> void par_range(unsigned th, u64 n, F&& f) {
  par_for(th, [&](unsigned t) { f(n * t / th, n * (t + 1) / th); });
}

struct Bfs {
  Engine& E;
  unsigned th;
  Table D;
  u64 W;
  std::unique_ptr<u64[]> cur, nxt;
  std::vector<u64> layer, raw;
  std::vector<std::string> modes;
  std::vector<double> secs;
  Bfs(Engine& e, unsigned t) : E(e), th(t), D(NCLS), W((NCLS + 63) / 64), cur(new u64[W]), nxt(new u64[W]) {
    par_range(th, (NCLS + 1) / 2, [&](u64 b, u64 e) { std::memset(D.nib.get() + b, 0xFF, e - b); });
    par_range(th, W, [&](u64 b, u64 e) { std::memset(cur.get() + b, 0, (e - b) * 8); std::memset(nxt.get() + b, 0, (e - b) * 8); });
  }
  u64 popc(const u64* w) {
    std::vector<u64> c(th, 0);
    par_for(th, [&](unsigned t) { for (u64 i = W * t / th; i < W * (t + 1) / th; ++i) c[t] += std::popcount(w[i]); });
    u64 s = 0; for (u64 x : c) s += x; return s;
  }
  u64 raw_weight(const u64* w) {  // sum of r54 orbit weights of the classes in w
    std::atomic<int> next{0};
    std::vector<u64> c(th, 0);
    par_for(th, [&](unsigned t) {
      for (int o; (o = next.fetch_add(1)) < kAOrbits;) {
        const u64 lo = E.I->offsets[o], hi = E.I->offsets[o + 1];
        const OrbitBlock& B = E.I->blocks[o];
        for (u64 id = lo; id < hi;) {
          if ((id & 63) == 0 && id + 64 <= hi) {
            const u64 x = w[id >> 6];
            if (!B.nontrivial) { c[t] += u64(B.a_weight) * std::popcount(x); id += 64; continue; }
            if (!x) { id += 64; continue; }
          }
          if (tst(w, id)) c[t] += u64(B.a_weight) * B.tail_orbit_weight(E.tail_of(o, u32(id - lo)));
          ++id;
        }
      }
    });
    u64 s = 0; for (u64 x : c) s += x; return s;
  }
  void run(int maxd, int td_upto) {
    for (u64 t : targets(*E.I, false)) { D.set(t, 0); aor(cur.get(), t); }
    layer.push_back(popc(cur.get()));
    raw.push_back(raw_weight(cur.get()));
    modes.push_back("seed"); secs.push_back(0);
    u64 visited = layer[0];
    std::cerr << "layer 0 classes " << layer[0] << " raw " << raw[0] << "\n";
    for (int d = 1; maxd < 0 || d <= maxd; ++d) {
      require(d <= 14, "depth overflow");
      const u64 F = layer.back(), U = NCLS - visited;
      if (F == 0 || U == 0) break;
      const bool td = td_upto >= 0 ? d <= td_upto : F * 10 < U;
      const auto t0 = std::chrono::steady_clock::now();
      std::atomic<int> next{0};
      par_for(th, [&](unsigned) {
        auto mp = std::make_unique<Engine::Maps>();
        std::vector<u32> pk;
        std::vector<u64> ids;
        for (int o; (o = next.fetch_add(1)) < kAOrbits;) {
          const u64 lo = E.I->offsets[o], hi = E.I->offsets[o + 1];
          pk.clear(); ids.clear();
          if (td) {
            for (u64 id = lo; id < hi; ++id) {
              if ((id & 63) == 0 && id + 64 <= hi && !cur[id >> 6]) { id += 63; continue; }
              if (tst(cur.get(), id)) pk.push_back(Engine::pack(E.tail_of(o, u32(id - lo))));
            }
            if (pk.empty()) continue;
            for (int m = 0; m < E.nm; ++m) {
              const auto& t = E.T[size_t(o) * E.nm + m];
              E.build(t, *mp);
              for (u32 p : pk) { const u64 y = E.nbr(t, *mp, p); if (D.get(y) == 15) aor(nxt.get(), y); }
            }
          } else {
            for (u64 id = lo; id < hi; ++id) {
              if ((id & 15) == 0 && id + 16 <= hi) {  // skip 16 nibbles when none equals 15
                u64 x; std::memcpy(&x, D.nib.get() + (id >> 1), 8);
                if (!(x & (x >> 1) & (x >> 2) & (x >> 3) & 0x1111111111111111ull)) { id += 15; continue; }
              }
              if (D.get(id) == 15) { pk.push_back(Engine::pack(E.tail_of(o, u32(id - lo)))); ids.push_back(id); }
            }
            size_t n = pk.size();
            for (int m = 0; m < E.nm && n; ++m) {
              const auto& t = E.T[size_t(o) * E.nm + m];
              E.build(t, *mp);
              size_t k = 0;
              for (size_t i = 0; i < n; ++i) {
                if (tst(cur.get(), E.nbr(t, *mp, pk[i]))) aor(nxt.get(), ids[i]);
                else { pk[k] = pk[i]; ids[k] = ids[i]; ++k; }
              }
              n = k;
            }
          }
        }
      });
      // commit layer d
      std::vector<u64> cnt(th, 0);
      par_for(th, [&](unsigned t) {
        for (u64 w = W * t / th; w < W * (t + 1) / th; ++w)
          for (u64 x = nxt[w]; x; x &= x - 1) { const u64 id = w * 64 + std::countr_zero(x); D.set(id, d); ++cnt[t]; }
      });
      u64 c = 0; for (u64 x : cnt) c += x;
      layer.push_back(c);
      raw.push_back(raw_weight(nxt.get()));
      visited += c;
      cur.swap(nxt);
      par_range(th, W, [&](u64 b, u64 e) { std::memset(nxt.get() + b, 0, (e - b) * 8); });
      secs.push_back(std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
      modes.push_back(td ? "top-down" : "bottom-up");
      std::cerr << "layer " << d << " classes " << c << " raw " << raw.back() << " " << modes.back() << " wall "
                << secs.back() << "s visited " << visited << "\n";
    }
  }
};

u64 read_u64(std::ifstream& f) { u64 x; f.read((char*)&x, 8); return x; }

// exact comparison with E007 ball8.bin (depth <= 8 membership bitset + sorted ids of depth < 8 with depths)
std::string compare_ball(const Bfs& B, const std::string& path, int maxd, bool& pass) {
  std::ifstream f(path, std::ios::binary);
  char m[8]; f.read(m, 8);
  require(std::memcmp(m, "G4BALL01", 8) == 0, "ball magic");
  uint32_t Dd; f.read((char*)&Dd, 4);
  const u64 nw = read_u64(f), ni = read_u64(f);
  std::vector<u64> words(nw), ids(ni); std::vector<uint8_t> dep(ni);
  f.read((char*)words.data(), nw * 8); f.read((char*)ids.data(), ni * 8); f.read((char*)dep.data(), ni);
  require(bool(f) && int(Dd) >= maxd, "ball read");
  std::vector<u64> bad(B.th, 0), mine(B.th, 0);
  par_for(B.th, [&](unsigned t) {
    for (u64 id = NCLS * t / B.th; id < NCLS * (t + 1) / B.th; ++id) {
      const int d = B.D.get(id);
      if (d > maxd) continue;
      ++mine[t];
      int bd = -1;
      if (words[id >> 6] >> (id & 63) & 1) {
        auto it = std::lower_bound(ids.begin(), ids.end(), id);
        bd = (it != ids.end() && *it == id) ? dep[it - ids.begin()] : int(Dd);
      }
      if (bd != d) ++bad[t];
    }
  });
  u64 nb = 0, nm = 0, nref = 0;
  for (unsigned t = 0; t < B.th; ++t) { nb += bad[t]; nm += mine[t]; }
  for (int d = 0; d <= maxd; ++d) nref += kHist[d];
  pass = nb == 0 && nm == nref;
  std::ostringstream os;
  os << "{\"ball\":\"" << path << "\",\"maxd\":" << maxd << ",\"classes_compared\":" << nm << ",\"ball_classes\":" << nref
     << ",\"depth_mismatches\":" << nb << ",\"status\":\"" << (pass ? "PASS" : "FAIL") << "\"}";
  return os.str();
}

void dump_moves(const std::string& out) {
  std::ofstream f(out);
  auto emit = [&](const char* key, const MoveSet& M) {
    f << "\"" << key << "\":[";
    for (int m = 0; m < M.size(); ++m) {
      f << (m ? "," : "") << "{\"name\":\"" << M.name[m] << "\",\"parity\":" << int(M.par[m]) << ",\"values\":[";
      for (int p = 0; p < 24; ++p) f << (p ? "," : "") << int(M.vals[m][p]);
      f << "]}";
    }
    f << "]";
  };
  f << "{";
  emit("obtm", obtm_moves());
  f << ",";
  emit("bt", bt_moves());
  const auto S = enumerate_symmetries();
  f << ",\"symmetries\":[";
  for (int s = 0; s < 48; ++s) { f << (s ? "," : "") << "["; for (int p = 0; p < 24; ++p) f << (p ? "," : "") << int(S[s][p]); f << "]"; }
  f << "]}\n";
}
}  // namespace e12

int main(int argc, char** argv) {
  using namespace e12;
  try {
    require(argc >= 2, "usage: r54_bt_bfs dumpmoves|bfs|trace ...");
    const std::string cmd = argv[1];
    if (cmd == "dumpmoves") { dump_moves(argv[2]); return 0; }
    if (cmd == "bfs") {
      require(argc >= 7, "bfs <obtm|bt> <threads> <maxd> <out.nib|-> <out.json> [opts]");
      const std::string set = argv[2];
      const unsigned th = std::stoi(argv[3]);
      const int maxd = std::stoi(argv[4]);
      std::string ball, maxids;
      int td = -1;
      for (int i = 7; i + 1 < argc; i += 2) {
        const std::string k = argv[i], v = argv[i + 1];
        if (k == "--ball") ball = v;
        else if (k == "--maxids") maxids = v;
        else if (k == "--mode") td = (v == "auto") ? -1 : std::stoi(v.substr(3));
        else fail("unknown option " + k);
      }
      const auto t0 = std::chrono::steady_clock::now();
      Engine E(set == "bt" ? bt_moves() : obtm_moves());
      const double setup = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
      Bfs B(E, th);
      B.run(maxd, td);
      u64 tot = 0, rawtot = 0;
      for (u64 x : B.layer) tot += x;
      for (u64 x : B.raw) rawtot += x;
      std::ostringstream js;
      js << "{\"tool\":\"r54_bt_bfs\",\"move_set\":\"" << set << "\",\"moves\":" << E.nm << ",\"threads\":" << th
         << ",\"setup_seconds\":" << setup << ",\"classes_total\":" << NCLS << ",\"visited\":" << tot
         << ",\"raw_visited\":" << rawtot << ",\"raw_total\":" << kRawCoordinateSize << ",\"layers\":[";
      for (size_t d = 0; d < B.layer.size(); ++d)
        js << (d ? "," : "") << "{\"depth\":" << d << ",\"classes\":" << B.layer[d] << ",\"raw\":" << B.raw[d]
           << ",\"mode\":\"" << B.modes[d] << "\",\"wall_s\":" << B.secs[d] << "}";
      js << "],\"diameter\":" << (tot == NCLS ? int(B.layer.size()) - 1 : -1);
      if (set == "obtm") {
        bool hp = true;
        for (size_t d = 0; d < B.layer.size(); ++d) hp = hp && B.layer[d] == kHist[d];
        js << ",\"published_histogram_match\":" << (hp ? "true" : "false");
      }
      if (!ball.empty()) {
        bool pass;
        js << ",\"ball_compare\":" << compare_ball(B, ball, int(B.layer.size()) - 1 > 8 ? 8 : int(B.layer.size()) - 1, pass);
      }
      if (!maxids.empty() && tot == NCLS && B.layer.back() <= 5000000) {
        std::vector<u64> v;
        for (u64 w = 0; w < B.W; ++w) for (u64 x = B.cur[w]; x; x &= x - 1) v.push_back(w * 64 + std::countr_zero(x));
        std::ofstream f(maxids, std::ios::binary);
        f.write((const char*)v.data(), v.size() * 8);
        js << ",\"max_layer_ids_file\":\"" << maxids << "\",\"max_layer_ids\":" << v.size();
      }
      if (std::string(argv[5]) != "-") {
        std::ofstream f(std::string(argv[5]) + ".tmp", std::ios::binary);
        f.write((const char*)B.D.nib.get(), (NCLS + 1) / 2);
        require(bool(f), "table write");
        f.close();
        std::rename((std::string(argv[5]) + ".tmp").c_str(), argv[5]);
        js << ",\"table\":\"" << argv[5] << "\",\"table_bytes\":" << (NCLS + 1) / 2;
      }
      js << "}";
      std::ofstream(argv[6]) << js.str() << "\n";
      std::cout << js.str() << "\n";
      return 0;
    }
    if (cmd == "trace") {
      require(argc == 7, "trace <bt|obtm> <nib> <n> <seed> <out.jsonl>");
      Engine E(std::string(argv[2]) == "bt" ? bt_moves() : obtm_moves());
      Table D(NCLS);
      { std::ifstream f(argv[3], std::ios::binary); f.read((char*)D.nib.get(), (NCLS + 1) / 2); require(bool(f), "table read"); }
      const int n = std::stoi(argv[4]);
      int maxd = 0;
      for (u64 id = 0; id < NCLS; ++id) maxd = std::max(maxd, D.get(id) == 15 ? 99 : D.get(id));
      require(maxd < 15, "table has unvisited entries");
      std::vector<u64> pool;  // reservoir sample of n classes at the maximum depth
      std::mt19937_64 rng(std::stoull(argv[5]));
      u64 seen = 0;
      for (u64 id = 0; id < NCLS; ++id) {
        if (D.get(id) != maxd) continue;
        ++seen;
        if (int(pool.size()) < n) pool.push_back(id);
        else { const u64 j = rng() % seen; if (j < u64(n)) pool[j] = id; }
      }
      std::set<u64> rawt;
      for (int blk = 0; blk < 3; ++blk) {
        u32 a = 0; for (int p = blk * 8; p < blk * 8 + 8; ++p) a |= 1u << p;
        const auto in = selected_positions(a), out = selected_positions(kFull24 ^ a);
        for (int cr : kTargetRanks) rawt.insert(raw_encode({a, relative_unrank(0, out, 8), relative_unrank(cr, in, 4), 0}));
      }
      std::ofstream o(argv[6]);
      int ok = 0;
      for (u64 id : pool) {
        EnhancedState s = E.I->representative(id);
        const EnhancedState s0 = s;
        std::vector<int> w;
        for (int d = maxd; d > 0; --d) {
          int pick = -1;
          for (int m = 0; m < E.nm && pick < 0; ++m) if (D.get(E.I->dense_id(E.literal(s, m))) == d - 1) pick = m;
          require(pick >= 0, "no descending move");
          s = E.literal(s, pick);
          w.push_back(pick);
        }
        const bool end_ok = rawt.count(raw_encode(s)) == 1;
        ok += end_ok;
        o << "{\"id\":" << id << ",\"depth\":" << maxd << ",\"start\":[" << s0.a << "," << s0.b << "," << s0.c << ","
          << int(s0.parity) << "],\"word\":[";
        for (size_t i = 0; i < w.size(); ++i) o << (i ? "," : "") << w[i];
        o << "],\"end\":[" << s.a << "," << s.b << "," << s.c << "," << int(s.parity) << "],\"end_is_raw_target\":"
          << (end_ok ? "true" : "false") << "}\n";
      }
      std::cout << "{\"traced\":" << pool.size() << ",\"end_at_raw_target\":" << ok << ",\"depth\":" << maxd << "}\n";
      return ok == int(pool.size()) ? 0 : 1;
    }
    fail("unknown command " + cmd);
  } catch (const std::exception& e) {
    std::cerr << "ERROR " << e.what() << "\n";
    return 1;
  }
}
