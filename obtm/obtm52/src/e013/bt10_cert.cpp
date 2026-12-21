// E013 bt10_cert: 10+6 certificates for the 2,113,678 BT phase-1 depth-10 classes (r54 quotient, 54 reduced BT moves,
// stage 2 over MOVE2_BT with Good_6^BT).
//
// Model (E007 conventions, docs/early_reduction_math.md; docs/e013_bt10_math.md):
//  * raw state y = r54 EnhancedState; BT move m acts by the r54 centre table (product of r54 literal moves) and has the
//    wing source array LM_m (product of r54 move_edges = Byun's LM); word signature L_w = LM_m1 o ... o LM_mk.
//  * at literal target t (sigtab): phi = L o rho_t, centre code c_t; the word covers the row-frame masks
//    phi(Good_6(c_t)) (bit j -> bit phi[j], canonical min(h, ~h)).
//  * U4(y0) for a depth-4 class representative y0 = union over ALL BT words of length 4 from y0 to a literal target
//    (built here by brute-force enumeration; every such word is shortest).
//  * symmetry k of the quotient: centre source array S_k (r54) and wing source array W_k (geom-derived,
//    results/E013/sym_tables.txt).  Transport (proved from the exhaustive move squares + target covariance checked at
//    start-up, and tested by brute force): U(S_k(y0)) = W_k^-1(U(y0)).
//  * row x0 (depth 10): a descending 6-prefix u reaches raw y = S_k(y0) at depth 4; the 10-words u.v cover
//    psi(U4(y0)) with psi = L_u o W_k^-1.  The residual R = canonical balanced masks covered by no hit.  |R| <= 1023
//    certifies the row by pigeonhole (every pairing has 1,024 distinct legal canonical cuts); otherwise the exact
//    uncovered-pairing search (e7::pc_search) decides it.
//
// Commands:
//   selftest <ctx...> <n_transport> <n_dp> <out.json>
//   run <ctx...> <threads> <ids: all|sample:N:seed> <kmax> <pc_nodes> <certdir|-> <summary.json>
//   <ctx...> = <nib> <maxids.bin> <good6dir> <sigtab> <sym_tables.txt> <bt_wing_geom.txt>
#define main e007_main_unused
#include "../e007/e007.cpp"
#undef main

#include <chrono>
#include <thread>
#include <unordered_set>
// explicit standard headers (E035: no reliance on transitive includes; Linux GCC / Clang)
#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <fstream>
#include <iostream>
#include <memory>
#include <random>
#include <sstream>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace e13 {
using namespace e7;
using u64 = uint64_t;
using u32 = uint32_t;
constexpr u64 NCLS = 6902491710ull;
constexpr u32 NCAN = 1352078;
constexpr u32 NWD = (NCAN + 63) / 64;

double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

struct Ranker {  // canonical balanced masks (bit 23 clear, popcount 12) <-> [0, 1352078): 2 lookups
  u32 off[2048];
  uint16_t lr[4096];
  std::vector<u32> un;
  Ranker() {
    int cnt[13] = {};
    for (u32 lo = 0; lo < 4096; ++lo) lr[lo] = uint16_t(cnt[std::popcount(lo)]++);
    u32 acc = 0;
    for (u32 hi = 0; hi < 2048; ++hi) { off[hi] = acc; acc += cnt[12 - std::popcount(hi)]; }
    require(acc == NCAN, "ranker count");
    un.resize(NCAN);
    for (u32 hi = 0; hi < 2048; ++hi)
      for (u32 lo = 0; lo < 4096; ++lo)
        if (std::popcount(hi) + std::popcount(lo) == 12) un[off[hi] + lr[lo]] = hi << 12 | lo;
    for (u32 r = 0; r < NCAN; r += 997) require(rank(un[r]) == r, "ranker round trip");
  }
  inline u32 rank(u32 h) const { return off[h >> 12] + lr[h & 4095]; }
};
inline u32 canon(u32 h) { return (h >> 23) ? h ^ FULL : h; }

struct PermT {  // mask image under slot map A: bit j -> bit A[j]
  u32 T[3][256];
  void set(const uint8_t* A) {
    for (int k = 0; k < 3; ++k) {
      T[k][0] = 0;
      for (int v = 1; v < 256; ++v) T[k][v] = T[k][v & (v - 1)] | (1u << A[8 * k + std::countr_zero(unsigned(v))]);
    }
  }
  inline u32 operator()(u32 h) const { return T[0][h & 255] | T[1][(h >> 8) & 255] | T[2][h >> 16]; }
};

struct Key {
  u32 a, b, c, p;
  bool operator==(const Key& o) const { return a == o.a && b == o.b && c == o.c && p == o.p; }
};
inline Key key_of(const EnhancedState& s) {
  const u32 out = FULL ^ s.a;
  return {s.a, std::min(s.b, out ^ s.b), std::min(s.c, s.a ^ s.c), s.parity};
}
struct KeyHash { size_t operator()(const Key& k) const { return (u64(k.a) * 0x9E3779B97F4A7C15ull) ^ (u64(k.b) << 21) ^ (u64(k.c) << 7) ^ k.p; } };

struct Ctx {
  P1 p;
  SigTab tab;
  Ranker rk;
  std::unique_ptr<uint8_t[]> nib;
  std::vector<u64> d10;                       // depth-10 ids (maxids file)
  std::vector<u64> d4;                        // sorted depth-4 ids
  std::vector<EnhancedState> rep4;            // representatives
  std::vector<std::array<Key, 48>> img4;      // keys of S_k(rep)
  std::vector<std::vector<u64>> U4;           // bitsets over canonical ranks
  std::vector<u32> pop4;                      // |U4|
  std::vector<u32> nsig4, nword4;
  // BT moves
  std::vector<ChunkTransform> btr;
  uint8_t bpar[54], bw[54][24];
  Permutation bc[54];
  // symmetries
  uint8_t sw[48][24], swi[48][24];
  int sprop[48];
  // Good_6 per code index and target-frame families G_t (as canonical masks, sorted)
  std::array<std::vector<u32>, 6> good;
  std::vector<u32> Gt[18];

  Ctx(const std::string& sigtab) : tab(sigtab) {}
  inline int depth(u64 id) const { return (nib[id >> 1] >> ((id & 1) << 2)) & 15; }
  inline EnhancedState mv(const EnhancedState& s, int m) const {
    return {btr[m](s.a), btr[m](s.b), btr[m](s.c), uint8_t(s.parity ^ bpar[m])};
  }
  inline int slot4(u64 id) const {
    auto it = std::lower_bound(d4.begin(), d4.end(), id);
    return (it != d4.end() && *it == id) ? int(it - d4.begin()) : -1;
  }
};

void build_bt(Ctx& X) {
  for (int a = 0; a < 3; ++a)
    for (int b = 0; b < 6; ++b)
      for (int e = 1; e <= 3; ++e) {
        const int idx = 18 * a + 3 * b + e - 1;
        Permutation c, w;
        for (int i = 0; i < 24; ++i) c[i] = w[i] = i;
        auto term = [&](int family, int power) {
          power = ((power % 4) + 4) % 4;
          if (!power) return;
          center_move(c, 3 * family + power - 1);
          move_edges(w, 3 * family + power - 1);
        };
        const int F = a, Fo = a + 3, W = 6 + a, Wo = 9 + a;
        if (b == 0) term(F, e);
        if (b == 3) term(Fo, -e);
        if (b == 4) term(W, e);
        if (b == 1 || b == 5) { term(W, e); term(F, -e); }
        if (b == 2 || b == 5) { term(Wo, -e); term(Fo, e); }
        X.bc[idx] = c;
        X.btr.emplace_back(c);
        for (int i = 0; i < 24; ++i) X.bw[idx][i] = w[i];
        X.bpar[idx] = parity_of(w);
      }
}

std::vector<std::vector<int>> read_rows(const std::string& path, int ncol) {
  std::ifstream f(path);
  require(bool(f), "missing " + path);
  std::vector<std::vector<int>> rows;
  std::string l;
  while (std::getline(f, l)) {
    if (l.empty()) continue;
    std::istringstream is(l);
    std::vector<int> r;
    int v;
    while (is >> v) r.push_back(v);
    require(int(r.size()) == ncol, "bad row in " + path);
    rows.push_back(r);
  }
  return rows;
}

// geom-derived tables must equal the r54/sigtab-derived ones; symmetries' wing arrays come from geom
void load_tables(Ctx& X, const std::string& symf, const std::string& btf, std::ostringstream& js) {
  auto bt = read_rows(btf, 50);
  require(bt.size() == 54, "54 BT rows");
  int okc = 0, okw = 0;
  for (int m = 0; m < 54; ++m) {
    bool c = bt[m][0] == m && bt[m][1] == X.bpar[m], w = true;
    for (int i = 0; i < 24; ++i) { c &= bt[m][2 + i] == X.bc[m][i]; w &= bt[m][26 + i] == X.bw[m][i]; }
    okc += c; okw += w;
  }
  require(okc == 54 && okw == 54, "BT tables differ from geom");
  auto sy = read_rows(symf, 50);
  require(sy.size() == 48, "48 sym rows");
  int oks = 0;
  for (int k = 0; k < 48; ++k) {
    bool c = sy[k][0] == k;
    for (int i = 0; i < 24; ++i) c &= sy[k][2 + i] == X.p.symmetries[k][i];
    oks += c;
    X.sprop[k] = sy[k][1];
    for (int i = 0; i < 24; ++i) X.sw[k][i] = uint8_t(sy[k][26 + i]);
    for (int i = 0; i < 24; ++i) X.swi[k][X.sw[k][i]] = uint8_t(i);
    require(parity24(X.sw[k]) == 0, "odd symmetry wing action");
  }
  require(oks == 48, "symmetry centre arrays differ from r54");
  js << "\"bt_tables_equal_geom\":\"54/54 centre, 54/54 wing\",\"sym_centre_equal_r54\":\"48/48\",\"sym_wing_even\":\"48/48\"";
}

// exhaustive move squares (centres + wings + parity) and target covariance of G_t under all 48 symmetries
void check_squares_and_targets(Ctx& X, std::ostringstream& js) {
  int nsq = 0;
  for (int k = 0; k < 48; ++k) {
    std::vector<int> img;
    for (int m = 0; m < 54; ++m) {
      int found = -1;
      for (int m2 = 0; m2 < 54 && found < 0; ++m2)
        for (int k2 = 0; k2 < 48; ++k2) {
          if (X.bpar[m2] != X.bpar[m]) continue;
          bool ok = true;
          for (int q = 0; q < 24 && ok; ++q)
            ok = X.p.symmetries[k][X.bc[m][q]] == X.bc[m2][X.p.symmetries[k2][q]] && X.sw[k][X.bw[m][q]] == X.bw[m2][X.sw[k2][q]];
          if (ok) { found = m2; break; }
        }
      require(found >= 0, "move square missing");
      img.push_back(found);
      ++nsq;
    }
    std::sort(img.begin(), img.end());
    for (int m = 0; m < 54; ++m) require(img[m] == m, "move square map not bijective");
  }
  // target covariance: for every r and target t', t = S_r(t') is a target and W_r(G_t) = G_t'
  std::vector<std::vector<u64>> gb(18, std::vector<u64>(NWD, 0));
  for (int t = 0; t < 18; ++t) for (u32 h : X.Gt[t]) gb[t][X.rk.rank(h) >> 6] |= 1ull << (X.rk.rank(h) & 63);
  int ncov = 0;
  for (int r = 0; r < 48; ++r) {
    PermT P;
    P.set(X.sw[r]);
    for (int t2 = 0; t2 < 18; ++t2) {
      const EnhancedState s2 = raw_decode(X.tab.traw[t2]);
      const int t = X.tab.target_of(raw_encode(transform_state(s2, X.p.tr[r])));
      require(t >= 0, "symmetry image of a target is not a target");
      require(X.Gt[t].size() == X.Gt[t2].size(), "target family sizes differ");
      for (u32 h : X.Gt[t]) {
        const u32 r2 = X.rk.rank(canon(P(h)));
        require(gb[t2][r2 >> 6] >> (r2 & 63) & 1, "target covariance fails");
      }
      ++ncov;
    }
  }
  js << ",\"move_squares\":\"" << nsq << "/2592 (bijective per symmetry)\",\"target_covariance_Good6\":\"" << ncov << "/864\"";
}

void load_nib(Ctx& X, const std::string& path) {
  X.nib.reset(new uint8_t[(NCLS + 1) / 2]);
  std::ifstream f(path, std::ios::binary);
  f.read(reinterpret_cast<char*>(X.nib.get()), (NCLS + 1) / 2);
  require(bool(f) && f.gcount() == std::streamsize((NCLS + 1) / 2), "nib read");
}

template <class F>
void par_for(int th, u64 n, F f) {
  std::atomic<u64> next{0};
  std::vector<std::thread> T;
  for (int t = 0; t < th; ++t)
    T.emplace_back([&, t] { for (u64 i; (i = next.fetch_add(1)) < n;) f(t, i); });
  for (auto& x : T) x.join();
}

// all distinct signatures (code index, phi) of the words of length exactly `len` from raw y to a literal target,
// enumerated by DFS with the exact depth table (child depth must equal remaining length)
void sigs_from(const Ctx& X, const EnhancedState& y, int len, std::vector<Sig>& out, u64& words) {
  struct Fr { EnhancedState s; uint8_t L[24]; int rem; };
  std::vector<Fr> st;
  Fr f0{y, {}, len};
  for (int i = 0; i < 24; ++i) f0.L[i] = uint8_t(i);
  st.push_back(f0);
  while (!st.empty()) {
    Fr f = st.back();
    st.pop_back();
    if (f.rem == 0) {
      const int t = X.tab.target_of(raw_encode(f.s));
      require(t >= 0, "depth-0 state is not a literal target");
      Sig s;
      std::memset(&s, 0, sizeof s);
      s.ci = uint8_t(code_index(X.tab.code[t]));
      for (int i = 0; i < 24; ++i) s.phi[i] = f.L[X.tab.rho[t][i]];
      s.b = uint8_t(y.parity ^ parity24(s.phi));
      out.push_back(s);
      ++words;
      continue;
    }
    for (int m = 0; m < 54; ++m) {
      const EnhancedState z = X.mv(f.s, m);
      if (X.depth(fast_dense_id(*X.p.index, z)) != f.rem - 1) continue;
      Fr g{z, {}, f.rem - 1};
      for (int i = 0; i < 24; ++i) g.L[i] = f.L[X.bw[m][i]];
      st.push_back(g);
    }
  }
  std::sort(out.begin(), out.end());
  out.erase(std::unique(out.begin(), out.end()), out.end());
}

void union_of(const Ctx& X, const std::vector<Sig>& sigs, std::vector<u64>& bits) {
  bits.assign(NWD, 0);
  PermT P;
  for (const Sig& s : sigs) {
    require(s.b == 0, "legality bit 1 (Lemma P3 violated)");
    P.set(s.phi);
    for (u32 g : X.good[s.ci]) {
      const u32 r = X.rk.rank(canon(P(g)));
      bits[r >> 6] |= 1ull << (r & 63);
    }
  }
}
inline bool tst(const std::vector<u64>& b, u32 r) { return b[r >> 6] >> (r & 63) & 1; }
u32 popc(const std::vector<u64>& b) { u32 c = 0; for (u64 w : b) c += std::popcount(w); return c; }

void build_context(Ctx& X, char** a, int threads, std::ostringstream& js) {
  // a: nib maxids good6dir sigtab symtab btwing
  double t0 = now();
  build_bt(X);
  load_tables(X, a[4], a[5], js);
  for (int ci = 0; ci < 6; ++ci) X.good[ci] = load_masks(std::string(a[2]) + "/good_masks_code" + std::to_string(kCodes[ci]) + ".txt");
  for (int t = 0; t < 18; ++t) {
    PermT P;
    P.set(X.tab.rho[t]);
    for (u32 g : X.good[code_index(X.tab.code[t])]) X.Gt[t].push_back(canon(P(g)));
    std::sort(X.Gt[t].begin(), X.Gt[t].end());
    require(std::adjacent_find(X.Gt[t].begin(), X.Gt[t].end()) == X.Gt[t].end(), "G_t duplicate");
    require(parity24(X.tab.rho[t]) == 0, "odd rho_t");
  }
  check_squares_and_targets(X, js);
  verify_fast_dense(X.p, 20000);
  load_nib(X, a[0]);
  {
    std::ifstream f(a[1], std::ios::binary | std::ios::ate);
    const u64 n = u64(f.tellg()) / 8;
    f.seekg(0);
    X.d10.resize(n);
    f.read(reinterpret_cast<char*>(X.d10.data()), n * 8);
    require(n == 2113678 && bool(f), "maxids size");
    for (u64 i = 0; i < n; ++i) require((i == 0 || X.d10[i] > X.d10[i - 1]) && X.depth(X.d10[i]) == 10, "maxids not sorted depth-10");
  }
  // depth-4 classes (scan) and exact layer counts 0..4 / 10 as a table sanity check
  std::vector<std::vector<u64>> part(threads);
  std::vector<std::array<u64, 16>> hist(threads);
  for (auto& h : hist) h.fill(0);
  const u64 chunk = 1ull << 26, nch = (NCLS + chunk - 1) / chunk;
  par_for(threads, nch, [&](int t, u64 c) {
    const u64 lo = c * chunk, hi = std::min(NCLS, lo + chunk);
    for (u64 id = lo; id < hi; ++id) {
      const int d = X.depth(id);
      ++hist[t][d];
      if (d == 4) part[t].push_back(id);
    }
  });
  std::array<u64, 16> H{};
  for (int t = 0; t < threads; ++t) { for (int d = 0; d < 16; ++d) H[d] += hist[t][d]; X.d4.insert(X.d4.end(), part[t].begin(), part[t].end()); }
  std::sort(X.d4.begin(), X.d4.end());
  const std::array<u64, 11> expect = {4, 12, 107, 1497, 30808, 713511, 16523281, 331895704, 3415487644ull, 3135725464ull, 2113678};
  for (int d = 0; d <= 10; ++d) require(H[d] == expect[d], "nib histogram");
  require(H[15] == 0 && X.d4.size() == 30808, "depth-4 count");
  const size_t n4 = X.d4.size();
  X.rep4.resize(n4); X.img4.resize(n4); X.U4.resize(n4); X.pop4.resize(n4); X.nsig4.resize(n4); X.nword4.resize(n4);
  double t1 = now();
  par_for(threads, n4, [&](int, u64 i) {
    const EnhancedState y = X.p.index->representative(X.d4[i]);
    require(fast_dense_id(*X.p.index, y) == X.d4[i], "rep round trip");
    X.rep4[i] = y;
    for (int k = 0; k < 48; ++k) X.img4[i][k] = key_of(transform_state(y, X.p.tr[k]));
    std::vector<Sig> sigs;
    u64 words = 0;
    sigs_from(X, y, 4, sigs, words);
    union_of(X, sigs, X.U4[i]);
    X.pop4[i] = popc(X.U4[i]);
    X.nsig4[i] = u32(sigs.size());
    X.nword4[i] = u32(words);
  });
  js << ",\"context_s\":" << (t1 - t0) << ",\"u4_build_wall_s\":" << (now() - t1);
}

// ---------------------------------------------------------------- per-row certification
struct Hit {
  int slot, k;
  uint8_t u[6];
  uint8_t psi[24];
};
inline void make_psi(const Ctx& X, const uint8_t* L, int k, uint8_t* psi) {
  for (int p = 0; p < 24; ++p) psi[p] = L[X.swi[k][p]];
}
inline int find_sym(const Ctx& X, int slot, const EnhancedState& y) {
  const Key ky = key_of(y);
  for (int k = 0; k < 48; ++k) if (X.img4[slot][k] == ky) return k;
  return -1;
}

struct RowOut {
  u64 id;
  uint8_t tag;  // 1 PIG10 (pass 1), 2 PIG10_DEEP (all 6-prefixes), 3 UNSAT_PC10 (exact search), 0 OPEN
  uint32_t finalR;
  std::vector<std::array<uint8_t, 6>> words;
  u64 pc_nodes = 0;
  double sec = 0;
  int pc_status = -1;
};

int g_pool = 64;  // hits drawn before the first filter, processed in decreasing |U4| order (env E13_POOL)

struct Worker {
  const Ctx& X;
  std::mt19937_64 rng;
  std::vector<u32> R;
  std::unordered_map<Key, std::vector<uint8_t>, KeyHash> desc;
  std::unordered_set<u64> seen;
  explicit Worker(const Ctx& x, u64 seed) : X(x), rng(seed) { R.reserve(NCAN); }

  const std::vector<uint8_t>& descending(const EnhancedState& z, int d) {
    const Key k = key_of(z);
    auto it = desc.find(k);
    if (it != desc.end()) return it->second;
    std::vector<uint8_t> v;
    for (int m = 0; m < 54; ++m)
      if (X.depth(fast_dense_id(*X.p.index, X.mv(z, m))) == d - 1) v.push_back(uint8_t(m));
    require(!v.empty(), "no descending move");
    return desc.emplace(k, std::move(v)).first->second;
  }
  bool finish_hit(const EnhancedState& y, const uint8_t* L, const uint8_t* u, Hit& h) {
    const u64 id = fast_dense_id(*X.p.index, y);
    h.slot = X.slot4(id);
    require(h.slot >= 0, "prefix end not at depth 4");
    h.k = find_sym(X, h.slot, y);
    require(h.k >= 0, "no symmetry maps the representative to the raw state");
    std::memcpy(h.u, u, 6);
    make_psi(X, L, h.k, h.psi);
    u64 hv = 1469598103934665603ull ^ u64(h.slot);
    for (int p = 0; p < 24; ++p) hv = (hv ^ h.psi[p]) * 1099511628211ull;
    return seen.insert(hv).second;
  }
  bool random_hit(const EnhancedState& x0, Hit& h) {
    EnhancedState z = x0;
    uint8_t L[24], u[6];
    for (int i = 0; i < 24; ++i) L[i] = uint8_t(i);
    for (int s = 0; s < 6; ++s) {
      const auto& v = descending(z, 10 - s);
      const int m = v[rng() % v.size()];
      u[s] = uint8_t(m);
      uint8_t L2[24];
      for (int i = 0; i < 24; ++i) L2[i] = L[X.bw[m][i]];
      std::memcpy(L, L2, 24);
      z = X.mv(z, m);
    }
    return finish_hit(z, L, u, h);
  }
  void seed_residual(const Hit& h) {
    R.clear();
    PermT P;
    P.set(h.psi);
    const auto& B = X.U4[h.slot];
    for (u32 w = 0; w < NWD; ++w) {
      u64 z = ~B[w];
      if (w == NWD - 1) z &= (1ull << (NCAN - 64 * (NWD - 1))) - 1;
      for (; z; z &= z - 1) R.push_back(canon(P(X.rk.un[64 * w + std::countr_zero(z)])));
    }
  }
  void filter(const Hit& h) {
    uint8_t pinv[24];
    for (int p = 0; p < 24; ++p) pinv[h.psi[p]] = uint8_t(p);
    PermT P;
    P.set(pinv);
    const auto& B = X.U4[h.slot];
    size_t o = 0;
    for (size_t i = 0; i < R.size(); ++i) {
      const u32 r = X.rk.rank(canon(P(R[i])));
      if (!(B[r >> 6] >> (r & 63) & 1)) R[o++] = R[i];
    }
    R.resize(o);
  }
  // all distinct (raw state, L) endpoints of descending 6-prefixes (words kept)
  void all_prefixes(const EnhancedState& x0, std::vector<Hit>& out) {
    struct Nd { EnhancedState s; uint8_t L[24]; uint8_t u[6]; };
    std::vector<Nd> cur(1);
    cur[0].s = x0;
    for (int i = 0; i < 24; ++i) cur[0].L[i] = uint8_t(i);
    for (int s = 0; s < 6; ++s) {
      std::vector<Nd> nx;
      std::unordered_set<u64> dd;
      for (const Nd& n : cur)
        for (uint8_t m : descending(n.s, 10 - s)) {
          Nd c;
          c.s = X.mv(n.s, m);
          for (int i = 0; i < 24; ++i) c.L[i] = n.L[X.bw[m][i]];
          std::memcpy(c.u, n.u, 6);
          c.u[s] = m;
          const Key k = key_of(c.s);
          u64 hv = KeyHash()(k);
          for (int i = 0; i < 24; ++i) hv = (hv ^ c.L[i]) * 1099511628211ull;
          if (dd.insert(hv).second) nx.push_back(c);
        }
      cur.swap(nx);
    }
    for (const Nd& n : cur) {
      Hit h;
      if (finish_hit(n.s, n.L, n.u, h)) out.push_back(h);
    }
  }

  RowOut certify(u64 id, int kmax, u64 pc_nodes) {
    const double t0 = now();
    RowOut o;
    o.id = id;
    desc.clear();
    seen.clear();
    const EnhancedState x0 = X.p.index->representative(id);
    require(fast_dense_id(*X.p.index, x0) == id && X.depth(id) == 10, "row rep");
    std::vector<Hit> used, pool;
    int attempts = 0;
    while (int(pool.size()) < g_pool && attempts < 50 * g_pool) { Hit h; ++attempts; if (random_hit(x0, h)) pool.push_back(h); }
    std::sort(pool.begin(), pool.end(), [&](const Hit& a, const Hit& b) { return X.pop4[a.slot] > X.pop4[b.slot]; });
    seed_residual(pool[0]);
    used.push_back(pool[0]);
    size_t pi = 1;
    while (R.size() >= 1024 && int(used.size()) < kmax && attempts < 40 * kmax) {
      Hit h;
      if (pi < pool.size()) h = pool[pi++];
      else { ++attempts; if (!random_hit(x0, h)) continue; }
      const size_t before = R.size();
      filter(h);
      if (R.size() < before) used.push_back(h);
    }
    o.tag = R.size() < 1024 ? 1 : 0;
    if (!o.tag) {  // pass 2: every descending 6-prefix
      std::vector<Hit> all;
      all_prefixes(x0, all);
      std::sort(all.begin(), all.end(), [&](const Hit& a, const Hit& b) { return X.pop4[a.slot] > X.pop4[b.slot]; });
      for (const Hit& h : all) {
        if (R.size() < 1024) break;
        const size_t before = R.size();
        filter(h);
        if (R.size() < before) used.push_back(h);
      }
      if (R.size() < 1024) o.tag = 2;
      else if (pc_nodes) {
        Union U;
        std::fill(U.bits.begin(), U.bits.end(), ~0ull);
        for (u32 m : R) { U.bits[m >> 6] &= ~(1ull << (m & 63)); U.bits[(m ^ FULL) >> 6] &= ~(1ull << ((m ^ FULL) & 63)); }
        PCResult pr = pc_search(U, x0.parity, pc_nodes, 1);
        o.pc_status = pr.status;
        o.pc_nodes = pr.nodes;
        if (pr.status == 0) o.tag = 3;
      }
    }
    o.finalR = u32(R.size());
    for (const Hit& h : used) { std::array<uint8_t, 6> w; std::memcpy(w.data(), h.u, 6); o.words.push_back(w); }
    o.sec = now() - t0;
    return o;
  }
};

// brute-force transport tests: U(raw y) by direct enumeration vs W_k^-1 (U4(rep)), on raw states y = S_k(rep) and on
// raw depth-4 states reached by random descending walks; plus the DP identity
// U4(y0) = union over descending moves m of LM_m-pullbacks of U3(class(y0.m)), on n_dp random depth-4 classes
void selftest(Ctx& X, int ntr, int ndp, int threads, std::ostringstream& js) {
  std::mt19937_64 rng(20261213);
  std::atomic<int> bad{0};
  std::vector<std::pair<int, int>> cases;
  for (int i = 0; i < ntr; ++i) cases.push_back({int(rng() % X.d4.size()), int(rng() % 48)});
  par_for(threads, cases.size(), [&](int, u64 i) {
    const int slot = cases[i].first, k = cases[i].second;
    const EnhancedState y = transform_state(X.rep4[slot], X.p.tr[k]);
    std::vector<Sig> sg; u64 w = 0;
    sigs_from(X, y, 4, sg, w);
    std::vector<u64> B;
    union_of(X, sg, B);
    PermT P;
    P.set(X.swi[k]);
    std::vector<u64> T(NWD, 0);
    for (u32 r = 0; r < NCAN; ++r) if (tst(X.U4[slot], r)) { const u32 q = X.rk.rank(canon(P(X.rk.un[r]))); T[q >> 6] |= 1ull << (q & 63); }
    if (T != B || w != X.nword4[slot]) ++bad;
  });
  js << ",\"transport_bruteforce\":{\"cases\":" << ntr << ",\"mismatches\":" << bad.load() << "}";
  require(bad == 0, "transport brute-force mismatch");
  // DP identity on random depth-4 classes, using brute-force U3 of the depth-3 classes
  std::atomic<int> badp{0}, nedge{0};
  std::vector<int> pick;
  for (int i = 0; i < ndp; ++i) pick.push_back(int(rng() % X.d4.size()));
  par_for(threads, pick.size(), [&](int, u64 i) {
    const int slot = pick[i];
    const EnhancedState y0 = X.rep4[slot];
    std::vector<u64> acc(NWD, 0);
    for (int m = 0; m < 54; ++m) {
      const EnhancedState z = X.mv(y0, m);
      const u64 id = fast_dense_id(*X.p.index, z);
      if (X.depth(id) != 3) continue;
      ++nedge;
      const EnhancedState z0 = X.p.index->representative(id);
      int k = -1;
      for (int q = 0; q < 48 && k < 0; ++q) if (key_of(transform_state(z0, X.p.tr[q])) == key_of(z)) k = q;
      require(k >= 0, "dp sym");
      std::vector<Sig> sg; u64 w = 0;
      sigs_from(X, z0, 3, sg, w);
      std::vector<u64> U3;
      union_of(X, sg, U3);
      uint8_t psi[24];
      make_psi(X, X.bw[m], k, psi);
      PermT P;
      P.set(psi);
      for (u32 r = 0; r < NCAN; ++r) if (tst(U3, r)) { const u32 q = X.rk.rank(canon(P(X.rk.un[r]))); acc[q >> 6] |= 1ull << (q & 63); }
    }
    if (acc != X.U4[slot]) ++badp;
  });
  js << ",\"u4_dp_identity\":{\"classes\":" << ndp << ",\"descending_edges\":" << nedge.load() << ",\"mismatches\":" << badp.load() << "}";
  require(badp == 0, "U4 DP identity mismatch");
}

void u4_stats(const Ctx& X, std::ostringstream& js) {
  std::vector<u32> p(X.pop4), rs, ns(X.nsig4), nw(X.nword4);
  for (u32 v : p) rs.push_back(NCAN - v);
  auto q = [](std::vector<u32> v) {
    std::sort(v.begin(), v.end());
    std::ostringstream o;
    o << "{\"min\":" << v.front() << ",\"p10\":" << v[v.size() / 10] << ",\"median\":" << v[v.size() / 2] << ",\"p90\":"
      << v[v.size() * 9 / 10] << ",\"max\":" << v.back() << "}";
    return o.str();
  };
  u64 cert = 0;
  for (u32 v : rs) cert += v < 1024;
  js << ",\"u4\":{\"classes\":" << X.d4.size() << ",\"bytes\":" << X.d4.size() * NWD * 8 << ",\"coverage\":" << q(p)
     << ",\"residual\":" << q(rs) << ",\"signatures\":" << q(ns) << ",\"words\":" << q(nw)
     << ",\"classes_residual_lt_1024\":" << cert << "}";
}
}  // namespace e13

#ifndef BT10_NO_MAIN
int main(int argc, char** argv) {
  using namespace e13;
  try {
    std::cout << std::unitbuf;
    require(argc >= 2, "usage: see header");
    const std::string cmd = argv[1];
    if (cmd == "selftest") {
      require(argc == 12, "selftest <nib> <maxids> <good6> <sigtab> <symtab> <btwing> <threads> <n_tr> <n_dp> <out.json>");
      Ctx X(argv[5]);
      std::ostringstream js;
      js << "{";
      build_context(X, argv + 2, std::stoi(argv[8]), js);
      u4_stats(X, js);
      selftest(X, std::stoi(argv[9]), std::stoi(argv[10]), std::stoi(argv[8]), js);
      js << ",\"status\":\"PASS\"}";
      std::ofstream(argv[11]) << js.str() << "\n";
      std::cout << js.str() << "\n";
      return 0;
    }
    if (cmd == "run") {
      require(argc == 15, "run <nib> <maxids> <good6> <sigtab> <symtab> <btwing> <threads> <ids> <kmax> <pc_nodes> <certdir|-> <summary.json> <u4stats.json|->");
      const int threads = std::stoi(argv[8]);
      Ctx X(argv[5]);
      std::ostringstream js;
      js << "{";
      build_context(X, argv + 2, threads, js);
      {
        std::ostringstream us;
        us << "{";
        u4_stats(X, us);
        us << "}";
        if (std::string(argv[14]) != "-") std::ofstream(argv[14]) << "{" << us.str().substr(2) << "\n";
      }
      std::vector<u64> ids;
      const std::string sel = argv[9];
      if (sel == "all") ids = X.d10;
      else {
        require(sel.rfind("sample:", 0) == 0, "ids spec");
        const auto c2 = sel.find(':', 7);
        const u64 n = std::stoull(sel.substr(7, c2 - 7)), seed = std::stoull(sel.substr(c2 + 1));
        std::mt19937_64 r(seed);
        std::vector<u64> v = X.d10;
        for (u64 i = 0; i < n; ++i) std::swap(v[i], v[i + r() % (v.size() - i)]);
        ids.assign(v.begin(), v.begin() + n);
        std::sort(ids.begin(), ids.end());
      }
      if (const char* e = std::getenv("E13_POOL")) g_pool = std::max(1, std::atoi(e));
      const int kmax = std::stoi(argv[10]);
      const u64 pcn = std::stoull(argv[11]);
      const std::string certdir = argv[12];
      std::vector<RowOut> outs(ids.size());
      std::vector<std::unique_ptr<Worker>> W;
      for (int t = 0; t < threads; ++t) W.emplace_back(new Worker(X, 0xE013ull * 1000003 + t));
      const double t0 = now();
      std::atomic<u64> done{0};
      par_for(threads, ids.size(), [&](int t, u64 i) {
        outs[i] = W[t]->certify(ids[i], kmax, pcn);
        const u64 d = ++done;
        if (d % 50000 == 0) std::cerr << "rows " << d << " / " << ids.size() << " " << (now() - t0) << " s\n";
      });
      const double wall = now() - t0;
      u64 cnt[4] = {}, hits = 0, maxh = 0, maxR = 0;
      double cpu = 0, maxs = 0;
      std::vector<u32> nh;
      for (auto& o : outs) {
        ++cnt[o.tag];
        hits += o.words.size();
        maxh = std::max<u64>(maxh, o.words.size());
        cpu += o.sec;
        maxs = std::max(maxs, o.sec);
        nh.push_back(u32(o.words.size()));
        if (o.tag) maxR = std::max<u64>(maxR, o.finalR);
      }
      std::sort(nh.begin(), nh.end());
      if (certdir != "-") {
        std::ofstream f(certdir + "/bt10_certs.bin", std::ios::binary);
        f.write("G4BT10C1", 8);
        const u64 n = outs.size();
        f.write(reinterpret_cast<const char*>(&n), 8);
        for (auto& o : outs) {
          const uint8_t nw = uint8_t(std::min<size_t>(o.words.size(), 255));
          require(o.words.size() <= 255, "too many hits for record");
          f.write(reinterpret_cast<const char*>(&o.id), 8);
          f.write(reinterpret_cast<const char*>(&o.tag), 1);
          f.write(reinterpret_cast<const char*>(&nw), 1);
          f.write(reinterpret_cast<const char*>(&o.finalR), 4);
          for (auto& w : o.words) f.write(reinterpret_cast<const char*>(w.data()), 6);
        }
        require(bool(f), "cert write");
      }
      js << ",\"rows\":" << ids.size() << ",\"ids\":\"" << sel << "\",\"kmax\":" << kmax << ",\"pool\":" << g_pool << ",\"pc_nodes\":" << pcn
         << ",\"PIG10\":" << cnt[1] << ",\"PIG10_DEEP\":" << cnt[2] << ",\"UNSAT_PC10\":" << cnt[3] << ",\"OPEN\":" << cnt[0]
         << ",\"hits_total\":" << hits << ",\"hits_median\":" << nh[nh.size() / 2] << ",\"hits_p99\":" << nh[nh.size() * 99 / 100]
         << ",\"hits_max\":" << maxh << ",\"max_final_R_certified\":" << maxR << ",\"row_thread_s_total\":" << cpu
         << ",\"row_ms_mean\":" << 1000 * cpu / ids.size() << ",\"row_ms_max\":" << 1000 * maxs << ",\"sweep_wall_s\":" << wall;
      js << ",\"open_ids\":[";
      bool first = true;
      for (auto& o : outs)
        if (!o.tag) { js << (first ? "" : ",") << "{\"id\":" << o.id << ",\"R\":" << o.finalR << ",\"pc\":" << o.pc_status << "}"; first = false; }
      js << "]}";
      std::ofstream(argv[13]) << js.str() << "\n";
      std::cout << js.str().substr(0, 4000) << "\n";
      return 0;
    }
    fail("unknown command");
  } catch (const std::exception& e) {
    std::cerr << "FATAL " << e.what() << "\n";
    return 1;
  }
  return 0;
}
#endif  // BT10_NO_MAIN
