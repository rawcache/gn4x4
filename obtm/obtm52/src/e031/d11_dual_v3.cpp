// E031 d11_dual_v3 = src/e030/d11_dual_v2.cpp + a Zobrist-edge Bloom fast path for the secondary family B(18, 0).
// A secondary row keeps its survivors as indices into B(18, 0) (no relabelled copies are built at the anchor).  A
// family kill phi pulls a survivor P back to tau(P), tau = phi^-1 o A (A = the effective anchor; sigma folded in for
// code 56).  With 64-bit SplitMix64 keys Z[e] for the 276 unordered slot pairs e, H(P) = XOR of Z over P's 12 pairs,
// and H(tau(P)) = XOR over P's pairs of Z_tau[e] with Z_tau[{u, v}] = Z[{tau u, tau v}] (built once per phi).  H of every
// B(18, 0) pairing is in a 2^25-bit Bloom filter (3 probes): a Bloom miss proves tau(P) is not in B(18, 0) (killed,
// no false negatives); a hit is decided exactly (relabel, rank, exact hash set).  So every kill decision, and hence
// every certificate, is the same as in d11_dual_v2 (tested: byte-identical sorted certificate streams).  Survivors are
// materialised as relabelled pairings only after the code-18/56 DFS (phases 2 / 3 and the self-tests use them).
// Original header follows.
// E030 d11_dual_v2: depth-11 dual-anchor closure, version 2 of src/e029/d11_dual_fast.cpp (same engine, same G4D11C1
// witness-word certificates) with three additions:
//   (1) reaches_c46 pruning (--reach file, --prune 1): a class at depth d in {5, 6, 7, 8} whose descending sub-tree has
//       no depth-5 representative with a code-46 witness entry is skipped by the code-46 DFS.  The bit is a property of
//       the class (the descent graph and the per-representative code-46 flag are symmetry invariant, exactly the flag
//       E029 uses to skip a depth-5 leaf), so the code-46 leaves, their order and hence the anchor, the kills and the
//       certificate are unchanged (tested: identical certificate bytes against E029 and against --prune 0).
//   (2) a secondary dual anchor on code 18 / 56 (--secondary 1) for rows with no code-46 leaf: B(SS6_complete(18), 0)
//       (artifacts/E030/b18_p0.u64, two independent exact enumerations) and the mirror sigma = wing action of the first
//       proper symmetry with sigma(SS6_complete(18)) = SS6_complete(56) (found and checked at start-up; every symmetry
//       wing action is even, so sigma preserves the legality bit).  A code-56 signature phi covers phi(sigma(F18)), i.e.
//       it acts as the code-18 signature phi o sigma.  The first code-18/56 11-move phi (full bit 0) anchors the
//       candidates {push(P, phi') : P in B(18, 0)} (single-parity law, self-tested); later code-18/56 phis kill by a
//       Bloom-guarded exact hash lookup of the pull-back in B(18, 0); survivors go to phase 2 (other-code 11-move
//       words, 1,024-cut test against SS6_complete) and phase 3 (12-move words, SS5).  Statuses 4 / 5 / 6
//       (C18_ONLY / 18_MIXED / 18_SS5).  Rows with neither code 46 nor code 18/56 exit as FALLBACK_RESIDUAL (ids in
//       <out>.residual.txt).
//   (3) row sources: a seeded sample (bench), an id file (ids) or a fixed chunk of the ascending depth-11 id list
//       (chunk size:index).  Mode reach-build computes the reaches_c46 tables (exact at the requested depths, sampled
//       density at a further depth).
// Targets / LM come ONLY from G4's clean table (magic G4OBTM1); byun / sigtab / third_party paths are refused.
//
//   d11_dual_v2 bench|ids|chunk|reach-build --key value ...
//     common: --nib --d6 --d5 --tab --sym --b46 [--b46p1] [--b18] [--b18p1] [--reach] [--prune 0|1] [--secondary 0|1]
//             [--secondary-codes 18,56 (default) | 56 | 18  (test: restrict the secondary family, e.g. force code-56 anchors)]
//             --threads --node-cap --out [--self N] [--phys-dir D --phys-n N]
//     bench: --rows n11:seed:lo:hi     ids: --ids file     chunk: --chunk size:index
//     reach-build: --depths 6,7 --sample-depth 8 --sample-n N --reach-out file
#include "../../build/e029/dual_anchor.inc"

#include <filesystem>
// explicit standard headers (E035: no reliance on transitive includes; Linux GCC / Clang)
#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <exception>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <mutex>
#include <random>
#include <sstream>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace v2 {
using namespace e13;
using namespace o15;
using da::P24;
using e26::End;

struct WE { uint8_t ci; uint8_t w[5]; P24 phi; };
struct WTab {
  std::vector<u32> off;
  std::vector<uint16_t> n46, n1856;  // code-46 entries first, then code 18 / 56, then the rest
  std::vector<WE> e;
};

struct FlatSet {
  std::vector<u64> t;
  u64 mask = 0;
  size_t n = 0;
  static u64 mix(u64 x) { x ^= x >> 33; x *= 0xff51afd7ed558ccdull; x ^= x >> 33; x *= 0xc4ceb9fe1a85ec53ull; x ^= x >> 33; return x; }
  void build(const std::vector<u64>& v, u64 mult = 4) {
    u64 m = 16;
    while (m < mult * v.size()) m <<= 1;
    t.assign(m, ~0ull);
    mask = m - 1;
    n = v.size();
    for (u64 x : v) { u64 h = mix(x); while (t[h & mask] != ~0ull && t[h & mask] != x) ++h; t[h & mask] = x; }
  }
  bool has(u64 x) const { u64 h = mix(x); for (;; ++h) { const u64 y = t[h & mask]; if (y == x) return true; if (y == ~0ull) return false; } }
};
struct Bloom {  // 2^25 bits (4 MiB), 3 probes; no false negatives
  std::vector<u64> w;
  void build(const std::vector<u64>& v) { w.assign(1u << 19, 0); for (u64 x : v) for (int i = 0; i < 3; ++i) { const u32 b = probe(x, i); w[b >> 6] |= 1ull << (b & 63); } }
  static u32 probe(u64 x, int i) { return u32(FlatSet::mix(x + 0x9E3779B97F4A7C15ull * u64(i + 1)) >> 39); }
  bool maybe(u64 x) const { for (int i = 0; i < 3; ++i) { const u32 b = probe(x, i); if (!(w[b >> 6] >> (b & 63) & 1)) return false; } return true; }
};

// reaches_c46 table: per depth, the minority set (alive ids if alive < dead, else dead ids)
struct Reach {
  std::array<int, 16> kind{};  // -1 none, 1 = set lists alive ids, 0 = set lists dead ids
  std::array<FlatSet, 16> s;
  std::array<u64, 16> total{}, alive{};
  Reach() { kind.fill(-1); }
  bool has(int d) const { return d >= 0 && d < 16 && kind[d] >= 0; }
  bool live(int d, u64 id) const { return kind[d] == 1 ? s[d].has(id) : !s[d].has(id); }
};
void write_reach(const std::string& p, const std::array<std::vector<u64>, 16>& ids, const std::array<std::vector<uint8_t>, 16>& bit) {
  std::ofstream f(p, std::ios::binary);
  f.write("G4RC46A1", 8);
  for (int d = 0; d < 16; ++d) {
    if (ids[d].empty()) continue;
    u64 al = 0;
    for (uint8_t b : bit[d]) al += b;
    const uint8_t kind = al <= ids[d].size() - al ? 1 : 0;
    std::vector<u64> v;
    for (size_t i = 0; i < ids[d].size(); ++i) if (bit[d][i] == kind) v.push_back(ids[d][i]);
    const uint8_t dd = uint8_t(d);
    const u64 tot = ids[d].size(), n = v.size();
    f.write(reinterpret_cast<const char*>(&dd), 1);
    f.write(reinterpret_cast<const char*>(&kind), 1);
    f.write(reinterpret_cast<const char*>(&tot), 8);
    f.write(reinterpret_cast<const char*>(&al), 8);
    f.write(reinterpret_cast<const char*>(&n), 8);
    f.write(reinterpret_cast<const char*>(v.data()), std::streamsize(8 * n));
  }
}
void read_reach(const std::string& p, Reach& R) {
  std::ifstream f(p, std::ios::binary);
  char mg[8];
  f.read(mg, 8);
  require(bool(f) && std::memcmp(mg, "G4RC46A1", 8) == 0, "not a G4RC46A1 reach file");
  for (;;) {
    uint8_t dd, kind;
    if (!f.read(reinterpret_cast<char*>(&dd), 1)) break;
    u64 tot, al, n;
    f.read(reinterpret_cast<char*>(&kind), 1);
    f.read(reinterpret_cast<char*>(&tot), 8);
    f.read(reinterpret_cast<char*>(&al), 8);
    f.read(reinterpret_cast<char*>(&n), 8);
    std::vector<u64> v(n);
    f.read(reinterpret_cast<char*>(v.data()), std::streamsize(8 * n));
    require(bool(f) && dd < 16, "reach file truncated");
    R.kind[dd] = kind;
    R.total[dd] = tot;
    R.alive[dd] = al;
    R.s[dd].build(v, 2);
  }
}

struct VEnt { u32 stamp, a, b, c; uint8_t p; uint8_t L[24]; };
struct VSet {
  std::vector<VEnt> t;
  u64 mask = 0;
  u32 n = 0, st = 0;
  void init(int lg) { t.assign(1ull << lg, VEnt{}); mask = (1ull << lg) - 1; n = 0; }
  static u64 hash(const EnhancedState& z, const uint8_t* L) {
    u64 h = (u64(z.a) * 0x9E3779B97F4A7C15ull) ^ (u64(z.b) << 21) ^ (u64(z.c) << 7) ^ z.parity;
    for (int i = 0; i < 24; ++i) h = (h ^ L[i]) * 1099511628211ull;
    return h ^ (h >> 29);
  }
  void reset(u32 stamp) { st = stamp; n = 0; }
  bool insert(const EnhancedState& z, const uint8_t* L) {
    if (2 * (u64(n) + 1) > t.size()) grow();
    for (u64 h = hash(z, L);; ++h) {
      VEnt& e = t[h & mask];
      if (e.stamp != st) { e.stamp = st; e.a = z.a; e.b = z.b; e.c = z.c; e.p = z.parity; std::memcpy(e.L, L, 24); ++n; return true; }
      if (e.a == z.a && e.b == z.b && e.c == z.c && e.p == z.parity && std::memcmp(e.L, L, 24) == 0) return false;
    }
  }
  void grow() {
    std::vector<VEnt> old;
    old.swap(t);
    int lg = 0;
    while ((1ull << lg) < 2 * old.size()) ++lg;
    init(lg);
    for (const VEnt& e : old)
      if (e.stamp == st)
        for (u64 h = hash(EnhancedState{e.a, e.b, e.c, e.p}, e.L);; ++h) { VEnt& f = t[h & mask]; if (f.stamp != st) { f = e; ++n; break; } }
  }
};

struct Word { uint8_t len; std::array<uint8_t, 12> m; };
struct Phi { P24 phi; int ci; Word w; };

struct Row {
  u64 id = 0;
  int parity = 0, acode = 0;
  std::string v;
  u64 nodes = 0, leaves = 0, leaves46 = 0, phis46 = 0, pruned = 0, nodes2 = 0, leaves2 = 0, phis2 = 0, replay_fallback = 0, cand0 = 0, after_dfs = 0,
      after2 = 0, after3 = 0, hits12 = 0, killers = 0, full_bit_nonzero = 0, bloom_neg = 0, bloom_pos = 0, aut_skips = 0;
  int exit_side = -1;
  double ms = 0, ms_dfs = 0, ms_dfs2 = 0, ms_p23 = 0;
  std::vector<Word> cert;
  u64 st_cand = 0, st_relabel_bad = 0, st_b0_realisable = 0, st_b0 = 0, st_b1_realisable = 0, st_b1 = 0, st_banchor_bad = 0, st_kill_pairs = 0,
      st_kill_bit_bad = 0, st_hash_mismatch = 0, st_leaf_cmp = 0, st_leaf_mismatch = 0;
  std::array<u64, 5> st_mut_fail{};
};

struct Eng {
  Ctx& X;
  const WTab& T;
  const std::array<da::Bits24, 6>& F6;
  const std::array<da::Bits24, 6>& F5;
  const FlatSet& B46;
  const std::vector<u64>& b46v;
  const std::vector<u64>& b46v1;
  const FlatSet& B18;
  const Bloom& BL18;
  const std::vector<u64>& b18v;
  const std::vector<u64>& b18v1;
  const uint8_t (&cm)[48][36];
  const uint8_t* sigma;  // F56 = sigma(F18), bit j -> bit sigma[j]
  const Reach& R;
  size_t node_cap;
  int c46, c18, c56;
  bool prune, secondary;
  int sec_only;  // -1: codes 18 and 56; else only this code index in the secondary family (test: forces code-56 anchors)
  std::string physdir;
  int phys_n;
  const std::vector<P24>* b18P = nullptr;  // B(18, 0) unranked once (secondary anchor set-up)
  const std::vector<u32>* f18raw = nullptr;  // SS6_complete(18) masks (automorphism test of a secondary kill)
  const std::vector<std::array<uint16_t, 12>>* b18E = nullptr;  // the 12 pair indices of each B(18, 0) pairing
  const uint64_t* Z = nullptr;                                   // Zobrist keys of the 276 slot pairs
  const std::vector<u64>* zbloom = nullptr;                      // 2^25-bit Bloom filter of H over B(18, 0)
};

// slot pair {u, v} (u != v) -> 0..275
inline int pair_index(int u, int v) {
  if (u > v) std::swap(u, v);
  return u * 23 - u * (u - 1) / 2 + (v - u - 1);
}
inline void zb_probes(u64 h, u32 (&b)[3]) {
  b[0] = u32(h & 0x1FFFFFFu);
  b[1] = u32((h >> 25) & 0x1FFFFFFu);
  u64 g = h * 0x9E3779B97F4A7C15ull;
  b[2] = u32((g >> 39) & 0x1FFFFFFu);
}
inline bool zb_maybe(const std::vector<u64>& w, u64 h) {
  u32 b[3];
  zb_probes(h, b);
  return (w[b[0] >> 6] >> (b[0] & 63) & 1) && (w[b[1] >> 6] >> (b[1] & 63) & 1) && (w[b[2] >> 6] >> (b[2] & 63) & 1);
}

inline int par24(const uint8_t* p) { return parity24(p); }

bool replay5(const Eng& E, const EnhancedState& z, const uint8_t* L, int k, const uint8_t* u, P24& phi, int& ci, uint8_t* w5) {
  EnhancedState y = z;
  uint8_t Lw[24];
  std::memcpy(Lw, L, 24);
  for (int j = 0; j < 5; ++j) {
    const int m = E.cm[k][u[j]];
    w5[j] = uint8_t(m);
    y = E.X.mv(y, m);
    uint8_t L2[24];
    for (int i = 0; i < 24; ++i) L2[i] = Lw[E.X.bw[m][i]];
    std::memcpy(Lw, L2, 24);
  }
  const int t = E.X.tab.target_of(raw_encode(y));
  if (t < 0) return false;
  for (int i = 0; i < 24; ++i) phi[i] = Lw[E.X.tab.rho[t][i]];
  ci = code_index(E.X.tab.code[t]);
  return true;
}

// admitted phis (full bit 0) of a leaf: mode 1 = code 46 entries, 2 = code 18 / 56 entries, 0 = all
void leaf_phis(const Eng& E, const EnhancedState& x0, const EnhancedState& z, const uint8_t* L, const uint8_t* pre, int npre, int slot, int k,
               int mode, std::vector<Phi>& out, Row& r) {
  const u32 o = E.T.off[slot];
  u32 lo = o, hi = E.T.off[slot + 1];
  if (mode == 1) hi = o + E.T.n46[slot];
  if (mode == 2) { lo = o + E.T.n46[slot]; hi = lo + E.T.n1856[slot]; }
  bool fb = false;
  for (u32 i = lo; i < hi && !fb; ++i) {
    Phi f;
    int ci = -1;
    uint8_t w5[5];
    if (mode == 2 && E.sec_only >= 0 && E.T.e[i].ci != E.sec_only) continue;
    if (!replay5(E, z, L, k, E.T.e[i].w, f.phi, ci, w5) || ci != E.T.e[i].ci) { fb = true; break; }
    f.ci = ci;
    f.w.len = uint8_t(npre + 5);
    f.w.m.fill(255);
    for (int j = 0; j < npre; ++j) f.w.m[j] = pre[j];
    for (int j = 0; j < 5; ++j) f.w.m[npre + j] = w5[j];
    if ((x0.parity ^ par24(f.phi.data())) != 0) { ++r.full_bit_nonzero; continue; }
    out.push_back(f);
  }
  if (!fb) return;
  ++r.replay_fallback;
  out.clear();
  std::vector<e26::SigW> sw;
  e26::sigs_words(E.X, z, 5, sw);
  for (const auto& q : sw) {
    if (mode == 1 && q.s.ci != E.c46) continue;
    if (mode == 2 && q.s.ci != E.c18 && q.s.ci != E.c56) continue;
    if (mode == 2 && E.sec_only >= 0 && q.s.ci != E.sec_only) continue;
    Phi f;
    for (int i = 0; i < 24; ++i) f.phi[i] = L[q.s.phi[i]];
    f.ci = q.s.ci;
    f.w.len = uint8_t(npre + 5);
    f.w.m.fill(255);
    for (int j = 0; j < npre; ++j) f.w.m[j] = pre[j];
    for (int j = 0; j < 5; ++j) f.w.m[npre + j] = q.w[j];
    if ((x0.parity ^ par24(f.phi.data())) != 0) { ++r.full_bit_nonzero; continue; }
    out.push_back(f);
  }
}

struct Worker {
  WorkerO W;
  std::array<VSet, 7> vis;
  u32 stamp = 0;
  std::unordered_map<Key, std::array<uint8_t, NM>, KeyHash> nd2;  // low 4 bits depth, bit 4 = reaches_c46 (or not tabled)
  std::map<P24, bool> aut;  // tau -> tau(SS6_complete(18)) == SS6_complete(18)
  Worker(Ctx& X, u64 seed) : W(X, seed) { for (auto& v : vis) v.init(12); }
  const std::array<uint8_t, NM>& ndep2(const Eng& E, const EnhancedState& z) {
    const Key k = key_of(z);
    auto it = nd2.find(k);
    if (it != nd2.end()) return it->second;
    std::array<uint8_t, NM> a;
    for (int m = 0; m < NM; ++m) {
      const u64 id = fast_dense_id(*E.X.p.index, E.X.mv(z, m));
      const int d = E.X.depth(id);
      bool live = true;
      if (d == 5) { const int sl = E.X.slot4(id); live = sl >= 0 && E.T.n46[sl] > 0; }
      else if (E.R.has(d)) live = E.R.live(d, id);
      a[m] = uint8_t(d | (live ? 16 : 0));
    }
    if (nd2.size() > 1500000) nd2.clear();
    return nd2.emplace(k, a).first->second;
  }
};

struct RowRun {
  const Eng& E;
  Worker& K;
  Row& r;
  EnhancedState x0;
  bool self, phys;
  int phase = 1;  // 1: code-46 DFS (pruned if enabled); 2: code-18/56 DFS (unpruned)
  bool anchored = false;
  int fam_ci = -1;  // c46 or c18
  const FlatSet* BS = nullptr;
  const std::vector<u64>* bv0 = nullptr;
  const std::vector<u64>* bv1 = nullptr;
  Phi anchor;
  P24 aphi;  // effective anchor phi (code-18 frame for a code-56 anchor)
  std::vector<P24> Q, Qall;
  std::vector<u32> S;  // secondary survivors as B(18, 0) indices (index space) while pspace
  bool pspace = false;
  size_t alive() const { return pspace ? S.size() : Q.size(); }
  void materialize() {  // index space -> relabelled pairings Q = A(P)
    if (!pspace) return;
    Q.resize(S.size());
    for (size_t i = 0; i < S.size(); ++i) Q[i] = da::push((*E.b18P)[S[i]], aphi.data());
    S.clear();
    S.shrink_to_fit();
    pspace = false;
  }
  uint8_t u[8];
  std::vector<Phi> buf;
  bool cap_hit = false;
  int kills_selftested = 0;

  RowRun(const Eng& e, Worker& k, Row& rr, const EnhancedState& x, bool s, bool ph) : E(e), K(k), r(rr), x0(x), self(s), phys(ph) {}

  P24 eff(const Phi& f) const {
    if (f.ci != E.c56) return f.phi;
    P24 p;
    for (int j = 0; j < 24; ++j) p[j] = f.phi[E.sigma[j]];
    return p;
  }
  size_t kill_hash(const P24& phi) {
    uint8_t inv[24];
    for (int j = 0; j < 24; ++j) inv[phi[j]] = uint8_t(j);
    size_t w = 0;
    const bool sec = fam_ci == E.c18;
    if (sec) {
      // Every survivor is Q = A(P), P in B(18, 0) (A = the effective anchor), and its pull-back is tau(P) with
      // tau = phi^-1 o A.  If tau maps SS6_complete(18) onto itself, tau maps B(18, 0) onto itself (the bit is kept: the
      // full bits of phi and A are both 0), so this phi kills nothing: skipped exactly (no certificate change).
      P24 tau;
      for (int j = 0; j < 24; ++j) tau[j] = inv[aphi[j]];
      auto it = K.aut.find(tau);
      if (it == K.aut.end()) {
        bool a = true;
        for (u32 g : *E.f18raw) {
          u32 m = 0;
          for (u32 x = g; x; x &= x - 1) m |= 1u << tau[std::countr_zero(x)];
          if (!E.F6[E.c18].has(m)) { a = false; break; }
        }
        if (K.aut.size() > 4096) K.aut.clear();
        it = K.aut.emplace(tau, a).first;
      }
      if (it->second) { ++r.aut_skips; return 0; }
      if (pspace) {
        uint64_t zt[276];
        for (int a = 0; a < 24; ++a)
          for (int b = a + 1; b < 24; ++b) zt[pair_index(a, b)] = E.Z[pair_index(tau[a], tau[b])];
        const auto& EE = *E.b18E;
        const auto& PP = *E.b18P;
        for (size_t i = 0; i < S.size(); ++i) {
          const auto& e = EE[S[i]];
          u64 h = 0;
          for (int k = 0; k < 12; ++k) h ^= zt[e[k]];
          bool in;
          if (!zb_maybe(*E.zbloom, h)) { ++r.bloom_neg; in = false; }
          else {
            ++r.bloom_pos;
            const P24& P = PP[S[i]];
            P24 P2;
            for (int j = 0; j < 24; ++j) P2[tau[j]] = tau[P[j]];
            in = BS->has(da::prank(P2));
          }
          if (in) S[w++] = S[i];
        }
        const size_t k = S.size() - w;
        S.resize(w);
        return k;
      }
    }
    for (size_t i = 0; i < Q.size(); ++i) {
      P24 P2;
      for (int j = 0; j < 24; ++j) P2[j] = inv[Q[i][phi[j]]];
      const u64 rk = da::prank(P2);
      bool in;
      if (sec) {
        if (!E.BL18.maybe(rk)) { ++r.bloom_neg; in = false; }
        else { ++r.bloom_pos; in = BS->has(rk); }
      } else in = BS->has(rk);
      if (in) Q[w++] = Q[i];
    }
    const size_t k = Q.size() - w;
    Q.resize(w);
    return k;
  }
  size_t kill_cut(const P24& phi, const da::Bits24& F) {
    size_t w = 0;
    for (size_t i = 0; i < Q.size(); ++i) {
      const P24 P2 = da::pull(Q[i], phi.data());
      const int s2 = da::cut_bit(P2, da::mask_pre(da::some_cut(Q[i], x0.parity), phi.data()));
      if (!da::meets(P2, s2, F)) Q[w++] = Q[i];
    }
    const size_t k = Q.size() - w;
    Q.resize(w);
    return k;
  }

  void set_anchor(const Phi& f, const EnhancedState& z, int slot, int k, const uint8_t* L) {
    anchored = true;
    anchor = f;
    aphi = eff(f);
    r.acode = kCodes[f.ci];
    r.cert.push_back(f.w);
    if (phase == 1) { fam_ci = E.c46; BS = &E.B46; bv0 = &E.b46v; bv1 = &E.b46v1; }
    else { fam_ci = E.c18; BS = &E.B18; bv0 = &E.b18v; bv1 = &E.b18v1; }
    if (fam_ci == E.c18) {
      pspace = true;
      S.resize(bv0->size());
      for (size_t i = 0; i < S.size(); ++i) S[i] = u32(i);
      Q.clear();
    } else {
      Q.resize(bv0->size());
      for (size_t i = 0; i < bv0->size(); ++i) Q[i] = da::push(da::punrank((*bv0)[i]), aphi.data());
    }
    r.cand0 = alive();
    if (self) selftest_anchor();
    if (phys) dump_phys(z, slot, k, L);
  }

  void dump_phys(const EnhancedState& z, int slot, int k, const uint8_t* L) {
    const std::string base = E.physdir + "/row_" + std::to_string(r.id);
    uint8_t psi[24];
    make_psi(E.X, L, k, psi);
    const EnhancedState y = E.X.rep4[slot];
    std::ostringstream o;
    o << "{\"id\":" << r.id << ",\"x0\":[" << x0.a << "," << x0.b << "," << x0.c << "," << int(x0.parity) << "],\"side\":-1,\"moves6\":[";
    for (int st = 0; st < 6; ++st) o << (st ? "," : "") << int(u[st]);
    o << "],\"z\":[" << z.a << "," << z.b << "," << z.c << "," << int(z.parity) << "],\"k\":" << k << ",\"slot\":" << slot << ",\"rep5_id\":" << E.X.d4[slot]
      << ",\"rep5\":[" << y.a << "," << y.b << "," << y.c << "," << int(y.parity) << "],\"psi\":[";
    for (int i = 0; i < 24; ++i) o << (i ? "," : "") << int(psi[i]);
    o << "],\"anchor_code\":" << r.acode << ",\"anchor_phi_raw\":[";
    for (int i = 0; i < 24; ++i) o << (i ? "," : "") << int(anchor.phi[i]);
    o << "],\"anchor_phi\":[";
    for (int i = 0; i < 24; ++i) o << (i ? "," : "") << int(aphi[i]);
    o << "],\"anchor_word\":[";
    for (int i = 0; i < anchor.w.len; ++i) o << (i ? "," : "") << int(anchor.w.m[i]);
    o << "],\"family\":\"SS6_complete\",\"b_set\":\"" << (fam_ci == E.c18 ? "B(18)" : "B(46)") << "\"}";
    std::ofstream(base + ".json") << o.str() << "\n";
    // candidate sample in the row frame: rank(Q) << 1 | row bit, 200 per anchor-frame bit
    std::vector<u64> cr;
    std::mt19937_64 rng(r.id);
    for (int s1 = 0; s1 < 2; ++s1) {
      const std::vector<u64>& v = s1 ? *bv1 : *bv0;
      if (v.empty()) continue;
      for (int i = 0; i < 200; ++i) {
        const P24 P = da::punrank(v[rng() % v.size()]);
        const P24 Qc = da::push(P, aphi.data());
        const int s = da::cut_bit(Qc, da::mask_img(da::some_cut(P, s1), aphi.data()));
        cr.push_back(da::prank(Qc) << 1 | u64(s));
      }
    }
    std::ofstream fk(base + ".cand.u64", std::ios::binary);
    fk.write(reinterpret_cast<const char*>(cr.data()), std::streamsize(8 * cr.size()));
  }

  void selftest_anchor() {
    if (pspace) {
      Qall.resize(S.size());
      for (size_t i = 0; i < S.size(); ++i) Qall[i] = da::push((*E.b18P)[S[i]], aphi.data());
    } else {
      Qall = Q;
    }
    const int pa = par24(aphi.data());
    r.st_banchor_bad += (x0.parity ^ pa) != 0;
    r.st_mut_fail[4] += (x0.parity ^ pa) != 1;
    for (int s1 = 0; s1 < 2; ++s1) {
      const std::vector<u64>& v = s1 ? *bv1 : *bv0;
      for (u64 rk : v) {
        const P24 P = da::punrank(rk);
        const P24 Qc = da::push(P, aphi.data());
        const int s = da::cut_bit(Qc, da::mask_img(da::some_cut(P, s1), aphi.data()));
        ++r.st_cand;
        r.st_relabel_bad += s != (s1 ^ pa);
        const bool realisable = s == x0.parity;
        (s1 ? r.st_b1 : r.st_b0) += 1;
        (s1 ? r.st_b1_realisable : r.st_b0_realisable) += realisable;
        if (s1 == 1) r.st_mut_fail[0] += !realisable;
        if (s1 == 0) r.st_mut_fail[1] += s != (x0.parity ^ 1);
        r.st_mut_fail[2] += s != (s1 ^ pa ^ 1);
      }
    }
  }
  void selftest_kill(const P24& phi) {
    // primary: every anchor candidate; secondary: the first 3 kill phis on the first 20,000 candidates
    size_t lim = Qall.size();
    if (fam_ci == E.c18) { if (kills_selftested >= 3) return; lim = std::min<size_t>(lim, 20000); }
    ++kills_selftested;
    for (size_t i = 0; i < lim; ++i) {
      const P24& Qc = Qall[i];
      const P24 P2 = da::pull(Qc, phi.data());
      const int s2 = da::cut_bit(P2, da::mask_pre(da::some_cut(Qc, x0.parity), phi.data()));
      ++r.st_kill_pairs;
      r.st_kill_bit_bad += s2 != 0;
      r.st_mut_fail[3] += s2 != 1;
      r.st_hash_mismatch += BS->has(da::prank(P2)) == da::meets(P2, 0, E.F6[fam_ci]);
    }
  }
  void selftest_leaf(int slot, int k, const uint8_t* L, const std::vector<Phi>& ph) {
    uint8_t psi[24];
    make_psi(E.X, L, k, psi);
    auto killed = [&](const std::vector<P24>& phis) {
      std::vector<uint8_t> kd(Qall.size(), 0);
      for (const P24& phi : phis) {
        uint8_t inv[24];
        for (int j = 0; j < 24; ++j) inv[phi[j]] = uint8_t(j);
        for (size_t i = 0; i < Qall.size(); ++i) {
          P24 P2;
          for (int j = 0; j < 24; ++j) P2[j] = inv[Qall[i][phi[j]]];
          kd[i] |= !E.B46.has(da::prank(P2));
        }
      }
      return kd;
    };
    std::vector<P24> a, b;
    for (const Phi& f : ph) a.push_back(f.phi);
    for (u32 i = E.T.off[slot]; i < E.T.off[slot] + E.T.n46[slot]; ++i) {
      P24 phi;
      for (int j = 0; j < 24; ++j) phi[j] = psi[E.T.e[i].phi[j]];
      if ((x0.parity ^ par24(phi.data())) == 0) b.push_back(phi);
    }
    ++r.st_leaf_cmp;
    r.st_leaf_mismatch += killed(a) != killed(b);
  }

  bool leaf(const EnhancedState& z, const uint8_t* L) {
    const u64 id = fast_dense_id(*E.X.p.index, z);
    const int slot = E.X.slot4(id);
    require(slot >= 0, "leaf not in the depth-5 list");
    if (phase == 1) {
      ++r.leaves;
      if (E.T.n46[slot] == 0) return false;
      ++r.leaves46;
    } else {
      ++r.leaves2;
      if (E.T.n1856[slot] == 0) return false;
    }
    const int k = find_sym(E.X, slot, z);
    require(k >= 0, "no symmetry maps the representative to the leaf");
    buf.clear();
    leaf_phis(E, x0, z, L, u, 6, slot, k, phase == 1 ? 1 : 2, buf, r);
    for (const Phi& f : buf) {
      (phase == 1 ? r.phis46 : r.phis2) += 1;
      if (!anchored) { set_anchor(f, z, slot, k, L); continue; }
      const P24 pe = eff(f);
      if (self) selftest_kill(pe);
      if (alive() == 0) continue;
      if (kill_hash(pe)) { r.cert.push_back(f.w); ++r.killers; }
    }
    if (self && anchored && phase == 1) selftest_leaf(slot, k, L, buf);
    return anchored && alive() == 0 && !self;
  }

  bool dfs(int s, const EnhancedState& z, const uint8_t* L, int d) {
    if (s == 6) return leaf(z, L);
    const auto& a = K.ndep2(E, z);
    for (int m = 0; m < NM; ++m) {
      if ((a[m] & 15) != d - 1) continue;
      if (phase == 1 && E.prune && !(a[m] & 16)) { ++r.pruned; continue; }
      const EnhancedState q = E.X.mv(z, m);
      uint8_t L2[24];
      for (int i = 0; i < 24; ++i) L2[i] = L[E.X.bw[m][i]];
      if (!K.vis[s + 1].insert(q, L2)) continue;
      (phase == 1 ? r.nodes : r.nodes2) += 1;
      if (K.vis[s + 1].n > E.node_cap) { cap_hit = true; return true; }
      u[s] = uint8_t(m);
      if (dfs(s + 1, q, L2, d - 1)) return true;
    }
    return false;
  }
};

const char* status_name(int s) {
  static const char* n[] = {"OPEN", "CLOSED_C46_ONLY", "CLOSED_11_MIXED", "CLOSED_12_SS5", "CLOSED_C18_ONLY", "CLOSED_18_MIXED", "CLOSED_18_SS5"};
  return n[s];
}

void run(const Eng& E, int th, const std::vector<u64>& ids, int n_self, const std::string& outp, std::vector<Row>& rows) {
  std::vector<std::unique_ptr<Worker>> Wk;
  for (int t = 0; t < th; ++t) Wk.emplace_back(new Worker(E.X, 29 + t));
  rows.assign(ids.size(), Row{});
  std::ofstream rj(outp + ".rows.jsonl");
  std::ofstream cf(outp + ".cert", std::ios::binary);
  std::ofstream rf(outp + ".residual.txt");
  cf.write("G4D11C1\0", 8);
  std::mutex mu;
  std::atomic<int> nphys{0};
  static const int order[7] = {1, 0, 2, 3, 4, 5, 6};
  par_for(th, ids.size(), [&](int t, u64 q) {
    Row& r = rows[q];
    Worker& K = *Wk[t];
    r.id = ids[q];
    const double c0 = tcpu();
    if (K.W.nd.size() > 300000) K.W.nd.clear();
    const EnhancedState x0 = E.X.p.index->representative(r.id);
    r.parity = x0.parity;
    const bool self = int(q) < n_self;
    RowRun R(E, K, r, x0, self, false);
    ++K.stamp;
    for (auto& v : K.vis) v.reset(K.stamp);
    uint8_t L0[24];
    for (int i = 0; i < 24; ++i) L0[i] = uint8_t(i);
    R.dfs(0, x0, L0, 11);
    r.ms_dfs = 1000 * (tcpu() - c0);
    if (!R.cap_hit && !R.anchored && E.secondary) {
      const double c1 = tcpu();
      R.phase = 2;
      R.phys = !E.physdir.empty() && nphys.fetch_add(1) < E.phys_n;
      ++K.stamp;
      for (auto& v : K.vis) v.reset(K.stamp);
      R.dfs(0, x0, L0, 11);
      r.ms_dfs2 = 1000 * (tcpu() - c1);
    }
    R.materialize();
    r.after_dfs = R.Q.size();
    int st = 0;
    const int base = R.fam_ci == E.c18 ? 3 : 0;
    if (R.cap_hit) r.v = "ENUM_CAP";
    else if (!R.anchored) r.v = E.secondary ? "FALLBACK_RESIDUAL" : "FALLBACK_NO_C46";
    else if (R.Q.empty()) { st = base + 1; r.v = status_name(st); }
    else {
      const double c2 = tcpu();
      bool ok = true;
      u64 pn = 0, ml = 0;
      std::vector<End> ends;
      ok = e26::enumerate(E.X, K.W, x0, 11, -1, E.node_cap, ends, pn, ml);
      for (size_t i = 0; i < ends.size() && ok && !R.Q.empty(); ++i) {
        const End& e = ends[i];
        std::vector<Phi> ph;
        leaf_phis(E, x0, e.z, e.L.data(), e.h.u, 6, e.h.slot, e.h.k, 0, ph, r);
        for (const Phi& f : ph) {
          if (R.Q.empty()) break;
          if (f.ci == E.c46) continue;  // all code-46 11-move phis were applied by hash (or none is admitted)
          if (R.fam_ci == E.c18 && (E.sec_only >= 0 ? f.ci == E.sec_only : (f.ci == E.c18 || f.ci == E.c56))) continue;  // applied by hash
          if (R.kill_cut(f.phi, E.F6[f.ci])) { r.cert.push_back(f.w); ++r.killers; }
        }
      }
      r.after2 = R.Q.size();
      for (int oi = 0; oi < 7 && ok && !R.Q.empty(); ++oi) {
        const int side = order[oi];
        std::vector<End> e12;
        if (!e26::enumerate(E.X, K.W, x0, 11, side, E.node_cap, e12, pn, ml)) { ok = false; break; }
        r.hits12 += e12.size();
        for (size_t i = 0; i < e12.size() && !R.Q.empty(); ++i) {
          const End& e = e12[i];
          std::vector<Phi> ph;
          leaf_phis(E, x0, e.z, e.L.data(), e.h.u, 7, e.h.slot, e.h.k, 0, ph, r);
          for (const Phi& f : ph) {
            if (R.Q.empty()) break;
            if (R.kill_cut(f.phi, E.F5[f.ci])) { r.cert.push_back(f.w); ++r.killers; }
          }
        }
        if (R.Q.empty()) r.exit_side = side;
      }
      r.after3 = R.Q.size();
      r.ms_p23 = 1000 * (tcpu() - c2);
      if (!ok) r.v = "ENUM_CAP";
      else if (r.after2 == 0) { st = base + 2; r.v = status_name(st); }
      else if (r.after3 == 0) { st = base + 3; r.v = status_name(st); }
      else r.v = "OPEN";
    }
    r.ms = 1000 * (tcpu() - c0);
    std::lock_guard<std::mutex> lk(mu);
    if (st > 0) {
      cf.write(reinterpret_cast<const char*>(&r.id), 8);
      const uint8_t s8 = uint8_t(st);
      cf.write(reinterpret_cast<const char*>(&s8), 1);
      const uint16_t nw = uint16_t(r.cert.size());
      cf.write(reinterpret_cast<const char*>(&nw), 2);
      for (const Word& w : r.cert) { cf.write(reinterpret_cast<const char*>(&w.len), 1); cf.write(reinterpret_cast<const char*>(w.m.data()), w.len); }
    } else if (r.v == "FALLBACK_RESIDUAL" || r.v == "FALLBACK_NO_C46" || r.v == "OPEN" || r.v == "ENUM_CAP") {
      rf << r.id << "\t" << r.v << "\n";
    }
    u64 cb = 0;
    if (st > 0) { cb = 11; for (const Word& w : r.cert) cb += 1 + w.len; }
    rj << "{\"id\":" << r.id << ",\"parity\":" << r.parity << ",\"v\":\"" << r.v << "\",\"acode\":" << r.acode << ",\"nodes\":" << r.nodes << ",\"leaves\":" << r.leaves
       << ",\"leaves46\":" << r.leaves46 << ",\"phis46\":" << r.phis46 << ",\"pruned\":" << r.pruned << ",\"nodes2\":" << r.nodes2 << ",\"leaves2\":" << r.leaves2
       << ",\"phis2\":" << r.phis2 << ",\"cand0\":" << r.cand0 << ",\"after_dfs\":" << r.after_dfs << ",\"after2\":" << r.after2 << ",\"after3\":" << r.after3
       << ",\"hits12\":" << r.hits12 << ",\"exit_side\":" << r.exit_side << ",\"killers\":" << r.killers << ",\"cert_words\":" << (st > 0 ? r.cert.size() : 0)
       << ",\"cert_bytes\":" << cb << ",\"replay_fallback\":" << r.replay_fallback << ",\"full_bit_nonzero\":" << r.full_bit_nonzero
       << ",\"bloom_neg\":" << r.bloom_neg << ",\"bloom_pos\":" << r.bloom_pos << ",\"aut_skips\":" << r.aut_skips << ",\"ms\":" << r.ms << ",\"ms_dfs\":" << r.ms_dfs << ",\"ms_dfs2\":" << r.ms_dfs2
       << ",\"ms_p23\":" << r.ms_p23;
    if (self)
      rj << ",\"selftest\":{\"cand\":" << r.st_cand << ",\"relabel_bad\":" << r.st_relabel_bad << ",\"b0\":" << r.st_b0 << ",\"b0_realisable\":"
         << r.st_b0_realisable << ",\"b1\":" << r.st_b1 << ",\"b1_realisable\":" << r.st_b1_realisable << ",\"b_anchor_bad\":" << r.st_banchor_bad
         << ",\"kill_pairs\":" << r.st_kill_pairs << ",\"kill_bit_bad\":" << r.st_kill_bit_bad << ",\"hash_mismatch\":" << r.st_hash_mismatch
         << ",\"leaf_cmp\":" << r.st_leaf_cmp << ",\"leaf_mismatch\":" << r.st_leaf_mismatch << ",\"mut_fail\":[" << r.st_mut_fail[0] << ","
         << r.st_mut_fail[1] << "," << r.st_mut_fail[2] << "," << r.st_mut_fail[3] << "," << r.st_mut_fail[4] << "]}";
    rj << "}" << std::endl;
  });
}
}  // namespace v2

int main(int argc, char** argv) {
  using namespace e13;
  using namespace o15;
  try {
    std::cout << std::unitbuf;
    require(argc >= 2, "usage: d11_dual_v3 bench|ids|chunk|reach-build --key value ...");
    const std::string mode = argv[1];
    std::map<std::string, std::string> opt;
    for (int a = 2; a < argc; a += 2) {
      const std::string k = argv[a];
      require(k.rfind("--", 0) == 0 && a + 1 < argc, "options are --key value pairs");
      opt[k.substr(2)] = argv[a + 1];
    }
    for (auto& kv : opt)
      require(kv.second.find("byun") == std::string::npos && kv.second.find("sigtab") == std::string::npos && kv.second.find("third_party") == std::string::npos,
              "refusing a sigtab / byun / third_party data path");
    auto O = [&](const std::string& k) { require(opt.count(k) > 0, "missing --" + k); return opt[k]; };
    auto OD = [&](const std::string& k, const std::string& d) { return opt.count(k) ? opt[k] : d; };
    const int th = std::stoi(O("threads"));
    const std::string outp = O("out");
    const double T0 = now();
    Ctx X(O("tab"));
    require(X.tab.g4clean, "the target table is not G4's clean table (magic G4OBTM1)");
    std::ostringstream js;
    js << "{\"tool\":\"d11_dual_v3 " << mode << " (src/e031/d11_dual_v3.cpp; engine src/e026/d11_comb.cpp + src/e028/d11_dual_anchor.cpp helpers, E029 dual)\",\"target_table\":\""
       << O("tab") << "\",\"target_table_g4clean\":true,";
    build_obtm(X, js);
    load_sym(X, O("sym"), js);
    set_good(X, O("d6"));
    check_sq_tc(X, js, 6);
    verify_fast_dense(X.p, 20000);
    load_nib(X, O("nib"));
    const u64 blk = 1ull << 26, nblk = (NCLS + blk - 1) / blk;
    std::vector<std::array<u64, 16>> bcount(nblk);
    {
      std::vector<std::vector<u64>> part(nblk);
      par_for(th, nblk, [&](int, u64 c) {
        const u64 a = c * blk, b = std::min(NCLS, a + blk);
        auto& h = bcount[c];
        h.fill(0);
        for (u64 id = a; id < b; ++id) { const int d = X.depth(id); ++h[d]; if (d == 5) part[c].push_back(id); }
      });
      std::array<u64, 16> H{};
      for (u64 c = 0; c < nblk; ++c) { for (int d = 0; d < 16; ++d) H[d] += bcount[c][d]; X.d4.insert(X.d4.end(), part[c].begin(), part[c].end()); }
      for (int d = 0; d <= 12; ++d) require(H[d] == kObtm[d], "OBTM nib histogram");
      require(H[13] == 0 && H[14] == 0 && H[15] == 0, "OBTM nib has depth > 12");
      require(std::is_sorted(X.d4.begin(), X.d4.end()) && X.d4.size() == 54523, "depth-5 count");
      js << ",\"obtm_nib_histogram_equal_published\":\"13/13\"";
    }
    // ids at depth d with ordinal in [lo, hi) of the ascending depth-d list
    auto ids_range = [&](int d, u64 lo, u64 hi) {
      std::vector<u64> out;
      u64 base = 0;
      std::vector<std::pair<u64, u64>> need_blocks;  // (block, ordinal of its first depth-d id)
      for (u64 c = 0; c < nblk; ++c) { const u64 n = bcount[c][d]; if (base + n > lo && base < hi) need_blocks.push_back({c, base}); base += n; }
      std::vector<std::vector<u64>> part(need_blocks.size());
      par_for(th, need_blocks.size(), [&](int, u64 i) {
        const u64 c = need_blocks[i].first;
        u64 ord = need_blocks[i].second;
        const u64 a = c * blk, b = std::min(NCLS, a + blk);
        for (u64 id = a; id < b; ++id) if (X.depth(id) == d) { if (ord >= lo && ord < hi) part[i].push_back(id); ++ord; }
      });
      for (auto& p : part) out.insert(out.end(), p.begin(), p.end());
      return out;
    };
    const size_t n5 = X.d4.size();
    X.rep4.resize(n5); X.img4.resize(n5);
    par_for(th, n5, [&](int, u64 i) {
      const EnhancedState y = X.p.index->representative(X.d4[i]);
      require(fast_dense_id(*X.p.index, y) == X.d4[i], "rep round trip");
      X.rep4[i] = y;
      for (int k = 0; k < 48; ++k) X.img4[i][k] = key_of(transform_state(y, X.p.tr[k]));
    });
    static uint8_t cm[48][36];
    {
      int bad = 0;
      for (int k = 0; k < 48; ++k)
        for (int m = 0; m < NM; ++m) {
          int found = -1, nf = 0;
          for (int m2 = 0; m2 < NM; ++m2) {
            bool ok = true;
            for (size_t i = 0; i < 64 && ok; ++i) {
              const EnhancedState y = X.rep4[(i * 853) % n5];
              const EnhancedState A = transform_state(X.mv(y, m), X.p.tr[k]), B = X.mv(transform_state(y, X.p.tr[k]), m2);
              ok = A.a == B.a && A.b == B.b && A.c == B.c && A.parity == B.parity;
            }
            if (ok) { found = m2; ++nf; }
          }
          bad += nf != 1;
          cm[k][m] = uint8_t(found < 0 ? 0 : found);
        }
      require(bad == 0, "move conjugation map not unique");
      js << ",\"move_conjugation_map\":\"1728/1728 unique on 64 states\"";
    }
    const int c46 = code_index(46), c18 = code_index(18), c56 = code_index(56);
    v2::WTab T;
    {
      std::vector<std::vector<e26::SigW>> sw(n5);
      par_for(th, n5, [&](int, u64 i) { e26::sigs_words(X, X.rep4[i], 5, sw[i]); });
      T.off.assign(n5 + 1, 0);
      T.n46.assign(n5, 0);
      T.n1856.assign(n5, 0);
      u64 n46s = 0, nwith = 0, n1856s = 0, nwith1856 = 0;
      for (size_t i = 0; i < n5; ++i) {
        T.off[i] = u32(T.e.size());
        for (int pass = 0; pass < 3; ++pass)
          for (const auto& q : sw[i]) {
            const int cls = q.s.ci == c46 ? 0 : ((q.s.ci == c18 || q.s.ci == c56) ? 1 : 2);
            if (cls != pass) continue;
            v2::WE w;
            w.ci = q.s.ci;
            std::memcpy(w.w, q.w.data(), 5);
            std::memcpy(w.phi.data(), q.s.phi, 24);
            T.e.push_back(w);
            if (pass == 0) ++T.n46[i];
            if (pass == 1) ++T.n1856[i];
          }
        n46s += T.n46[i]; nwith += T.n46[i] > 0;
        n1856s += T.n1856[i]; nwith1856 += T.n1856[i] > 0;
      }
      T.off[n5] = u32(T.e.size());
      js << ",\"witness_table\":{\"reps\":" << n5 << ",\"entries\":" << T.e.size() << ",\"code46_entries\":" << n46s << ",\"reps_with_c46\":" << nwith
         << ",\"code18_56_entries\":" << n1856s << ",\"reps_with_c18_56\":" << nwith1856 << "}";
    }
    if (mode == "reach-build") {
      // exact reaches_c46 at the requested depths (ascending), sampled density at --sample-depth
      std::vector<int> depths;
      { std::stringstream ss(O("depths")); std::string t; while (std::getline(ss, t, ',')) depths.push_back(std::stoi(t)); }
      std::array<std::vector<u64>, 16> ids;
      std::array<std::vector<uint8_t>, 16> bit;
      ids[5] = X.d4;
      bit[5].resize(n5);
      for (size_t i = 0; i < n5; ++i) bit[5][i] = T.n46[i] > 0;
      auto live_child = [&](int dc, u64 cid) {
        const auto it = std::lower_bound(ids[dc].begin(), ids[dc].end(), cid);
        require(it != ids[dc].end() && *it == cid, "child not in its depth list");
        return bit[dc][it - ids[dc].begin()] != 0;
      };
      auto eval = [&](int d, u64 id) {
        const EnhancedState y = X.p.index->representative(id);
        for (int m = 0; m < NM; ++m) {
          const u64 c = fast_dense_id(*X.p.index, X.mv(y, m));
          if (X.depth(c) == d - 1 && live_child(d - 1, c)) return true;
        }
        return false;
      };
      js << ",\"reach\":{\"5\":{\"classes\":" << n5 << ",\"alive\":" << std::count(bit[5].begin(), bit[5].end(), 1) << "}";
      int last = 5;
      for (int d : depths) {
        require(d == last + 1, "depths must be consecutive from 6");
        const double w0 = now(), c0 = tcpu();
        ids[d] = ids_range(d, 0, kObtm[d]);
        require(ids[d].size() == kObtm[d], "depth list size");
        bit[d].assign(ids[d].size(), 0);
        std::atomic<double> cpu{0};
        std::vector<double> tc(th, 0);
        par_for(th, ids[d].size(), [&](int t, u64 i) { const double a = tcpu(); bit[d][i] = eval(d, ids[d][i]); tc[t] += tcpu() - a; });
        double cs = 0;
        for (double c : tc) cs += c;
        const u64 al = std::count(bit[d].begin(), bit[d].end(), 1);
        js << ",\"" << d << "\":{\"classes\":" << ids[d].size() << ",\"alive\":" << al << ",\"fraction\":" << double(al) / ids[d].size()
           << ",\"wall_s\":" << now() - w0 << ",\"thread_cpu_s\":" << cs << "}";
        (void)c0;
        last = d;
      }
      const int sd = std::stoi(OD("sample-depth", "0"));
      if (sd == last + 1) {
        const u64 ns = std::stoull(O("sample-n"));
        std::mt19937_64 rng(20261220);
        std::vector<u64> ords;
        for (u64 i = 0; i < ns; ++i) ords.push_back(rng() % kObtm[sd]);
        std::sort(ords.begin(), ords.end());
        ords.erase(std::unique(ords.begin(), ords.end()), ords.end());
        // map ordinals to ids block by block
        std::vector<u64> sid;
        {
          u64 base = 0;
          size_t p = 0;
          for (u64 c = 0; c < nblk && p < ords.size(); ++c) {
            const u64 n = bcount[c][sd];
            if (base + n > ords[p]) {
              const u64 a = c * blk, b = std::min(NCLS, a + blk);
              u64 ord = base;
              for (u64 id = a; id < b && p < ords.size(); ++id) if (X.depth(id) == sd) { while (p < ords.size() && ords[p] == ord) { sid.push_back(id); ++p; } ++ord; }
            }
            base += n;
          }
        }
        std::vector<uint8_t> sb(sid.size());
        std::vector<double> tc(th, 0);
        const double w0 = now();
        par_for(th, sid.size(), [&](int t, u64 i) { const double a = tcpu(); sb[i] = eval(sd, sid[i]); tc[t] += tcpu() - a; });
        double cs = 0;
        for (double c : tc) cs += c;
        const u64 al = std::count(sb.begin(), sb.end(), 1);
        const double f = double(al) / sid.size(), se = std::sqrt(f * (1 - f) / sid.size());
        js << ",\"" << sd << "_sample\":{\"classes\":" << kObtm[sd] << ",\"sampled\":" << sid.size() << ",\"alive\":" << al << ",\"fraction\":" << f
           << ",\"ci95\":[" << f - 1.96 * se << "," << f + 1.96 * se << "],\"wall_s\":" << now() - w0 << ",\"thread_cpu_s\":" << cs
           << ",\"projected_full_cpu_s\":" << cs / sid.size() * kObtm[sd] << "}";
      }
      js << "}";
      ids[5].clear();
      v2::write_reach(O("reach-out"), ids, bit);
      u64 fb = std::filesystem::file_size(O("reach-out"));
      js << ",\"reach_file\":\"" << O("reach-out") << "\",\"reach_file_bytes\":" << fb << ",\"wall_s\":" << now() - T0 << ",\"status\":\"DONE\"}";
      std::ofstream(outp) << js.str() << "\n";
      std::cout << js.str() << "\n";
      return 0;
    }
    std::array<da::Bits24, 6> F6, F5;
    std::array<std::vector<u32>, 6> raw6;
    for (int ci = 0; ci < 6; ++ci) {
      raw6[ci] = load_masks(O("d6") + "/good_masks_code" + std::to_string(kCodes[ci]) + ".txt");
      for (u32 g : raw6[ci]) F6[ci].add(g);
      for (u32 g : load_masks(O("d5") + "/good_masks_code" + std::to_string(kCodes[ci]) + ".txt")) F5[ci].add(g);
    }
    const int n_self = std::stoi(OD("self", "0"));
    std::vector<u64> b46 = da::read_u64(O("b46")), b46_1;
    if (n_self > 0 && opt.count("b46p1")) b46_1 = da::read_u64(O("b46p1"));
    const bool secondary = OD("secondary", "0") == "1";
    std::vector<u64> b18, b18_1;
    if (secondary) {
      b18 = da::read_u64(O("b18"));
      if (n_self > 0 && opt.count("b18p1")) b18_1 = da::read_u64(O("b18p1"));
    }
    std::atomic<u64> bad{0};
    auto recheck = [&](const std::vector<u64>& v, int s, int ci) {
      par_for(th, v.size(), [&](int, u64 i) { const auto P = da::punrank(v[i]); bad += da::prank(P) != v[i] || da::meets(P, s, F6[ci]); });
    };
    recheck(b46, 0, c46); recheck(b46_1, 1, c46); recheck(b18, 0, c18); recheck(b18_1, 1, c18);
    require(bad == 0, "B-set pairing has a legal cut in its family");
    v2::FlatSet B46, B18;
    v2::Bloom BL18;
    B46.build(b46);
    // mirror sigma: wing action of the first proper symmetry mapping SS6_complete(18) onto SS6_complete(56)
    uint8_t sigma[24];
    int ksig = -1;
    {
      auto canon = [](u32 m) { return (m >> 23) ? (m ^ 0xFFFFFFu) : m; };
      std::vector<u32> f56;
      for (u32 g : raw6[c56]) f56.push_back(canon(g));
      std::sort(f56.begin(), f56.end());
      for (int k = 0; k < 48 && ksig < 0; ++k) {
        if (!X.sprop[k]) continue;
        std::vector<u32> img;
        for (u32 g : raw6[c18]) { u32 m = 0; for (int j = 0; j < 24; ++j) if (g >> j & 1) m |= 1u << X.sw[k][j]; img.push_back(canon(m)); }
        std::sort(img.begin(), img.end());
        if (img == f56) { ksig = k; for (int j = 0; j < 24; ++j) sigma[j] = X.sw[k][j]; }
      }
      require(ksig >= 0 && parity24(sigma) == 0, "no even proper mirror SS6_complete(18) -> SS6_complete(56)");
      js << ",\"mirror\":{\"symmetry\":" << ksig << ",\"proper\":true,\"even\":true,\"sigma\":[";
      for (int j = 0; j < 24; ++j) js << (j ? "," : "") << int(sigma[j]);
      js << "]}";
    }
    if (secondary) {
      B18.build(b18);
      BL18.build(b18);
      // the mirrored set sigma(B(18, 0)) has no bit-0 legal cut in SS6_complete(56) (B(56, 0) = sigma(B(18, 0)))
      std::atomic<u64> mbad{0};
      par_for(th, b18.size(), [&](int, u64 i) {
        const auto P = da::punrank(b18[i]);
        P24 M;
        for (int j = 0; j < 24; ++j) M[sigma[j]] = sigma[P[j]];
        mbad += da::meets(M, 0, F6[c56]);
      });
      require(mbad == 0, "sigma(B(18, 0)) meets SS6_complete(56)");
    }
    js << ",\"b46_loaded\":[" << b46.size() << "," << b46_1.size() << "],\"b18_loaded\":[" << b18.size() << "," << b18_1.size() << "],\"b_anchor\":0";
    v2::Reach RC;
    const bool prune = OD("prune", "0") == "1";
    if (opt.count("reach")) {
      read_reach(O("reach"), RC);
      js << ",\"reach_depths\":[";
      bool f = true;
      for (int d = 0; d < 16; ++d) if (RC.has(d)) { js << (f ? "" : ",") << d; f = false; }
      js << "]";
    }
    require(!prune || opt.count("reach"), "--prune 1 needs --reach");
    std::vector<u64> ids;
    if (mode == "bench") {
      std::vector<u64> p;
      { std::stringstream ss(O("rows")); std::string t; while (std::getline(ss, t, ':')) p.push_back(std::stoull(t)); }
      require(p.size() == 4, "--rows n11:seed:lo:hi");
      const std::vector<u64> all = e26::sample_rows(X, int(p[0]), p[1]);
      require(p[2] <= p[3] && p[3] <= all.size(), "row range");
      ids.assign(all.begin() + p[2], all.begin() + p[3]);
      js << ",\"rows\":\"" << O("rows") << "\"";
    } else if (mode == "ids" || mode == "words") {
      std::ifstream f(O("ids"));
      for (u64 x; f >> x;) ids.push_back(x);
      for (u64 id : ids) require(X.depth(id) == 11 || (mode == "words" && X.depth(id) == 12), "id not at depth 11 (words: 11 or 12)");
      js << ",\"ids_file\":\"" << O("ids") << "\"";
    } else if (mode == "chunk") {
      std::vector<u64> p;
      { std::stringstream ss(O("chunk")); std::string t; while (std::getline(ss, t, ':')) p.push_back(std::stoull(t)); }
      require(p.size() == 2 && p[0] > 0, "--chunk size:index");
      const u64 lo = p[0] * p[1], hi = std::min<u64>(kObtm[11], lo + p[0]);
      require(lo < hi, "chunk index out of range");
      ids = ids_range(11, lo, hi);
      require(ids.size() == hi - lo, "chunk size");
      if (opt.count("ids-out")) {
        std::ofstream fo(O("ids-out"), std::ios::binary);
        fo.write(reinterpret_cast<const char*>(ids.data()), std::streamsize(8 * ids.size()));
      }
      js << ",\"chunk\":{\"size\":" << p[0] << ",\"index\":" << p[1] << ",\"ordinal_lo\":" << lo << ",\"ordinal_hi\":" << hi << ",\"first_id\":" << ids.front()
         << ",\"last_id\":" << ids.back() << "}";
    } else require(false, "mode");
    js << ",\"n_rows\":" << ids.size() << ",\"threads\":" << th << ",\"n_self\":" << n_self << ",\"prune\":" << prune << ",\"secondary\":" << secondary
       << ",\"node_cap\":" << O("node-cap") << ",\"setup_wall_s\":" << now() - T0;
    std::string physdir = OD("phys-dir", "");
    if (!physdir.empty()) std::filesystem::create_directories(physdir);
    const std::string sc = OD("secondary-codes", "18,56");
    require(sc == "18,56" || sc == "56" || sc == "18", "--secondary-codes 18,56|18|56");
    const int sec_only = sc == "56" ? c56 : (sc == "18" ? c18 : -1);
    js << ",\"secondary_codes\":\"" << sc << "\"";
    v2::Eng E{X, T, F6, F5, B46, b46, b46_1, B18, BL18, b18, b18_1, cm, sigma, RC, std::stoull(O("node-cap")), c46, c18, c56, prune, secondary, sec_only,
              physdir, std::stoi(OD("phys-n", "0"))};
    std::vector<v2::P24> b18P(b18.size());
    par_for(th, b18.size(), [&](int, u64 i) { b18P[i] = da::punrank(b18[i]); });
    E.b18P = &b18P;
    E.f18raw = &raw6[c18];
    // Zobrist-edge Bloom filter over B(18, 0)
    static uint64_t Zk[276];
    {
      uint64_t x = 0x4734303331ull;  // "G4031"
      for (int e = 0; e < 276; ++e) {
        x += 0x9E3779B97F4A7C15ull;
        uint64_t z = x;
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
        Zk[e] = z ^ (z >> 31);
      }
    }
    std::vector<std::array<uint16_t, 12>> b18E(b18.size());
    std::vector<u64> zbloom(secondary ? (1u << 19) : 0, 0);
    if (secondary) {
      std::vector<u64> hs(b18.size());
      par_for(th, b18.size(), [&](int, u64 i) {
        int k = 0;
        u64 h = 0;
        for (int a = 0; a < 24; ++a)
          if (b18P[i][a] > a) { const int e = v2::pair_index(a, b18P[i][a]); b18E[i][k++] = uint16_t(e); h ^= Zk[e]; }
        require(k == 12, "B(18, 0) pairing is not a perfect matching");
        hs[i] = h;
      });
      for (u64 h : hs) { u32 b[3]; v2::zb_probes(h, b); for (u32 x : b) zbloom[x >> 6] |= 1ull << (x & 63); }
      u64 ones = 0;
      for (u64 w : zbloom) ones += std::popcount(w);
      js << ",\"zobrist_bloom\":{\"pairs\":276,\"bits\":33554432,\"probes\":3,\"set_bits\":" << ones << ",\"b18_records\":" << b18.size() << "}";
    }
    E.b18E = &b18E;
    E.Z = Zk;
    E.zbloom = &zbloom;
    if (mode == "words") {
      // per row: one raw OBTM word per distinct admitted (full bit 0) signature of the plain descent (d0 - 5 prefix
      // moves to depth 5, then the witness 5-move words): JSON lines for scripts/e030_d12_raw_phys.py
      std::vector<std::string> outl(ids.size());
      std::vector<std::unique_ptr<WorkerO>> Wk;
      for (int t = 0; t < th; ++t) Wk.emplace_back(new WorkerO(X, 31 + t));
      par_for(th, ids.size(), [&](int t, u64 q) {
        const u64 id = ids[q];
        const EnhancedState x0 = X.p.index->representative(id);
        const int d0 = X.depth(id);
        std::vector<e26::End> ends;
        u64 pn = 0, ml = 0;
        require(e26::enumerate(X, *Wk[t], x0, d0, -1, E.node_cap, ends, pn, ml), "words: ENUM_CAP");
        v2::Row r;
        std::map<std::pair<int, v2::P24>, v2::Word> sig;
        for (const auto& e : ends) {
          std::vector<v2::Phi> ph;
          v2::leaf_phis(E, x0, e.z, e.L.data(), e.h.u, d0 - 5, e.h.slot, e.h.k, 0, ph, r);
          for (const auto& f : ph) sig.emplace(std::make_pair(f.ci, f.phi), f.w);
        }
        std::ostringstream o;
        o << "{\"id\":" << id << ",\"depth\":" << d0 << ",\"x0\":[" << x0.a << "," << x0.b << "," << x0.c << "," << int(x0.parity)
          << "],\"hits\":" << ends.size() << ",\"sigs_full_bit1\":" << r.full_bit_nonzero << ",\"replay_fallback\":" << r.replay_fallback << ",\"sigs\":[";
        bool f1 = true;
        for (const auto& kv : sig) {
          o << (f1 ? "" : ",") << "{\"code\":" << kCodes[kv.first.first] << ",\"phi\":[";
          for (int j = 0; j < 24; ++j) o << (j ? "," : "") << int(kv.first.second[j]);
          o << "],\"word\":[";
          for (int j = 0; j < kv.second.len; ++j) o << (j ? "," : "") << int(kv.second.m[j]);
          o << "]}";
          f1 = false;
        }
        o << "]}";
        outl[q] = o.str();
      });
      std::ofstream wf(outp + ".words.jsonl");
      for (const auto& l : outl) wf << l << "\n";
      js << ",\"words_file\":\"" << outp << ".words.jsonl\",\"wall_s\":" << now() - T0 << ",\"status\":\"DONE\"}";
      std::ofstream(outp) << js.str() << "\n";
      std::cout << js.str().substr(0, 2000) << "\n";
      return 0;
    }
    std::vector<v2::Row> rows;
    const double w0 = now();
    v2::run(E, th, ids, n_self, outp, rows);
    const double wall = now() - w0;
    std::map<std::string, u64> cnt;
    std::vector<double> ms;
    u64 S[12] = {}, MF[5] = {}, fbk = 0, nodes = 0, leaves = 0, pruned = 0;
    for (const auto& r : rows) {
      ++cnt[r.v];
      ms.push_back(r.ms);
      fbk += r.replay_fallback;
      nodes += r.nodes; leaves += r.leaves; pruned += r.pruned;
      const u64 v[12] = {r.st_cand, r.st_relabel_bad, r.st_b0, r.st_b0_realisable, r.st_b1, r.st_b1_realisable, r.st_banchor_bad, r.st_kill_pairs,
                         r.st_kill_bit_bad, r.st_hash_mismatch, r.st_leaf_cmp, r.st_leaf_mismatch};
      for (int i = 0; i < 12; ++i) S[i] += v[i];
      for (int i = 0; i < 5; ++i) MF[i] += r.st_mut_fail[i] > 0;
    }
    int mrej = 0;
    for (int i = 0; i < 5; ++i) mrej += MF[i] > 0;
    const bool st_ok = S[1] == 0 && S[2] == S[3] && S[5] == 0 && S[6] == 0 && S[8] == 0 && S[9] == 0 && S[11] == 0 && (n_self == 0 || mrej == 5);
    js << ",\"counts\":{";
    bool first = true;
    for (auto& kv : cnt) { js << (first ? "" : ",") << "\"" << kv.first << "\":" << kv.second; first = false; }
    js << "},\"ms_per_row\":" << e26::quant(ms) << ",\"wall_rows_s\":" << wall << ",\"nodes_total\":" << nodes << ",\"leaves_total\":" << leaves
       << ",\"pruned_total\":" << pruned << ",\"replay_fallback_leaves\":" << fbk << ",\"selftest\":{\"cand\":" << S[0] << ",\"relabel_bad\":" << S[1]
       << ",\"b0\":" << S[2] << ",\"b0_realisable\":" << S[3] << ",\"b1\":" << S[4] << ",\"b1_realisable\":" << S[5] << ",\"b_anchor_bad\":" << S[6]
       << ",\"kill_pairs\":" << S[7] << ",\"kill_bit_bad\":" << S[8] << ",\"hash_mismatch\":" << S[9] << ",\"leaf_cmp\":" << S[10] << ",\"leaf_mismatch\":"
       << S[11] << ",\"bitflip_mutations_rows_detected\":[" << MF[0] << "," << MF[1] << "," << MF[2] << "," << MF[3] << "," << MF[4]
       << "],\"bitflip_mutations_rejected\":\"" << mrej << "/5\",\"status\":\"" << (n_self == 0 ? "NOT_RUN" : (st_ok ? "PASS" : "FAIL")) << "\"}";
    js << ",\"wall_s\":" << now() - T0 << ",\"status\":\"DONE\"}";
    std::ofstream(outp) << js.str() << "\n";
    std::cout << js.str().substr(0, 3000) << "\n";
    return (n_self == 0 || st_ok) ? 0 : 2;
  } catch (const std::exception& e) {
    std::cerr << "FATAL " << e.what() << "\n";
    return 1;
  }
}
