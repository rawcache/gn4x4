// E026-C d11_comb: depth-11 geometry (C1) and the combined family F_comb = U_11(x; SwitchSafe_6_full) u U_12(x; SS5) (C2).
// Structure copied from src/e025/d12_good5_oracle.cpp (itself from src/e024/d11_rows_rerun.cpp / src/e022/d11_uncapped_bench.cpp);
// engine = build/e020/obtm52_engine.inc (src/e015/obtm52_u5_bench.cpp before main(), included verbatim).
// Rows: the E020/E022 uniform depth-11 sampler (std::mt19937_64(seed), id = rng() % NCLS kept if depth 11, n11 distinct,
// sorted) -- with seed 20261212, n11 = 1000 these are the exact E022/E023 rows.
// Paths.  A phase-1 path of length 12 from a depth-11 class to a literal target has exactly one non-descending step,
// and it is sideways (same depth; a step up would need 13 moves).  The table route reaches a depth-5 class after 7
// steps and finishes with one of its 5-move descending words (the U5 signatures), so the 12-move hits are exactly the
// 7-step paths 11 -> 5 with ONE sideways step at step index s in 0..6 (depth 11 - s; s = 6 is a 5 -> 5 step).  Each
// side position is enumerated separately (exact merging on (a,b,c,parity,L) per level, exact dedupe on (slot, psi)),
// so the hits are attributable: s = 0 is pattern (ii) "11 -> 11 + 6-step descent", s = 1 is pattern (iii)
// "11 -> 10, 10 -> 10, 5-step descent".  The 11-move hits (pattern (i)) are the 6-step descents (no sideways step).
// Budget: 11 + SwitchSafe_6_full (<= 6) = 17 and 12 + SS5 (<= 5) = 17, both with stage 3 <= 15 (B16 escape) or the
// Good_<=5 / Good_<=4 parts with stage 3 <= 16.
// Legality / transport: the engine's union_of requires the legality bit of every signature of the depth-5
// representative to be 0 (Lemma P3).  The bit is a function of the representative's parity and phi only, so it does
// not depend on the length of the path that reached the class; this is CHECKED here (transport self-test): for sampled
// 12-move (and 11-move) path ends the signatures are recomputed from the RAW endpoint z (no symmetry, no
// representative), composed with the path's wing relabelling (phi_full[i] = L[phi_z[i]]), the row-frame legality bit
// x0.parity ^ parity(phi_full) must be 0, and the row-frame bitset must equal the transported table bitset exactly.
// Modes:
//   geom <nib> <sigtab> <symtab> <threads> <n11> <seed> <node_cap> <out.json>
//       per row: OBTM neighbours at depths 10 / 11 / 12 (moves and distinct classes) and the distinct depth-5 ancestors
//       (classes = slots, hits = (slot, psi)) of patterns (i), (ii), (iii) and of all 12-move paths.
//   comb <nib> <ss6_root> <ss5_root> <sigtab> <symtab> <threads> <n11> <seed> <t_peel_s> <node_cap> <n_phys> <physdir> <out.json>
//       Env E26_PASS=1|2 and E26_R11=<file>: the passes run as two processes (two 9.2 GB tables never coexist; a freed
//       table is not reliably returned to the OS by the allocator).
//       pass 1 (table U5 over <ss6_root>/d6): every 11-move hit applied -> R11 (exact residual of U_11), written to E26_R11;
//       pass 2 (table U5 over <ss5_root>/d5, R11 read back): R11 filtered with every 12-move hit, side positions
//       in the order 0, 1, ..., 6 (R after s = 0 and after s = 1 recorded); PIG if |R| < 1,024, else the upc::peel with a
//       t_peel_s wall cap.  For n_phys rows (the first rows in sample order whose best 12-move hit removes a cut of
//       R11) the hit is dumped for scripts/e026_c2_phys.py: <physdir>/row_<id>.json (x0, 7 moves, side, z, k, the
//       depth-5 representative and its signatures with one 5-move word each) and row_<id>.cov.u32 (the canonical
//       row-frame masks covered by the hit, sorted) and row_<id>.rfin.u32 (the final residual, sorted).
#include "../../build/e020/obtm52_engine.inc"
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
#include <map>
#include <memory>
#include <mutex>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

namespace e26 {
using namespace e13;
using namespace o15;

std::string quant(std::vector<double> v) {
  std::sort(v.begin(), v.end());
  const size_t n = v.size();
  double m = 0;
  for (double x : v) m += x;
  std::ostringstream o;
  o << "{\"n\":" << n << ",\"mean\":" << (n ? m / n : 0) << ",\"min\":" << (n ? v[0] : 0) << ",\"p10\":" << (n ? v[n / 10] : 0)
    << ",\"p25\":" << (n ? v[n / 4] : 0) << ",\"median\":" << (n ? v[n / 2] : 0) << ",\"p75\":" << (n ? v[n * 3 / 4] : 0)
    << ",\"p90\":" << (n ? v[n * 9 / 10] : 0) << ",\"p95\":" << (n ? v[n * 95 / 100] : 0) << ",\"p99\":" << (n ? v[n * 99 / 100] : 0)
    << ",\"max\":" << (n ? v[n - 1] : 0) << "}";
  return o.str();
}

struct Node { EnhancedState z; std::array<uint8_t, 24> L; std::array<uint8_t, 8> u; };
struct NodeKey {
  u32 a, b, c, p;
  std::array<uint8_t, 24> L;
  bool operator==(const NodeKey& o) const { return a == o.a && b == o.b && c == o.c && p == o.p && L == o.L; }
};
struct NodeKeyHash {
  size_t operator()(const NodeKey& k) const {
    u64 h = (u64(k.a) * 0x9E3779B97F4A7C15ull) ^ (u64(k.b) << 21) ^ (u64(k.c) << 7) ^ k.p;
    for (uint8_t x : k.L) h = (h ^ x) * 1099511628211ull;
    return size_t(h);
  }
};
struct HitKey {
  int slot;
  std::array<uint8_t, 24> psi;
  bool operator<(const HitKey& o) const { return slot != o.slot ? slot < o.slot : psi < o.psi; }
};
struct End { HitO h; EnhancedState z; std::array<uint8_t, 24> L; int side; };

HitKey key_of_hit(const HitO& h) { HitKey k{h.slot, {}}; std::memcpy(k.psi.data(), h.psi, 24); return k; }

// all distinct hits of the paths from x0 (depth d0) to depth 5 with exactly one sideways step at index `side`
// (side < 0: the plain descent, d0 - 5 steps).  Returns false if a level exceeds node_cap.
bool enumerate(const Ctx& X, WorkerO& W, const EnhancedState& x0, int d0, int side, size_t node_cap, std::vector<End>& ends,
               u64& path_nodes, u64& max_level) {
  const int steps = d0 - 5 + (side >= 0 ? 1 : 0);
  std::vector<Node> cur(1);
  cur[0].z = x0;
  for (int i = 0; i < 24; ++i) cur[0].L[i] = uint8_t(i);
  cur[0].u.fill(255);
  int d = d0;
  for (int s = 0; s < steps; ++s) {
    const int want = s == side ? d : d - 1;
    std::unordered_set<NodeKey, NodeKeyHash> seen;
    std::vector<Node> nxt;
    for (const Node& n : cur) {
      const auto a = W.ndep(n.z);  // copy: the cache may be cleared by later calls
      for (int m = 0; m < NM; ++m) {
        if (a[m] != want) continue;
        Node q;
        q.z = X.mv(n.z, m);
        for (int i = 0; i < 24; ++i) q.L[i] = n.L[X.bw[m][i]];
        q.u = n.u;
        q.u[s] = uint8_t(m);
        const NodeKey k{q.z.a, q.z.b, q.z.c, u32(q.z.parity), q.L};
        if (seen.insert(k).second) nxt.push_back(q);
        ++path_nodes;
      }
      if (nxt.size() > node_cap) return false;
    }
    cur.swap(nxt);
    d = want;
    max_level = std::max<u64>(max_level, cur.size());
  }
  require(d == 5, "path end depth");
  std::set<HitKey> hs;
  for (const Node& n : cur) {
    const u64 id = fast_dense_id(*X.p.index, n.z);
    require(X.depth(id) == 5, "path end depth (nib)");
    End e;
    e.h.slot = X.slot4(id);
    require(e.h.slot >= 0, "endpoint not in the depth-5 list");
    e.h.k = find_sym(X, e.h.slot, n.z);
    require(e.h.k >= 0, "no symmetry maps the representative to the endpoint");
    e.h.len = steps;
    std::memcpy(e.h.u, n.u.data(), 8);
    make_psi(X, n.L.data(), e.h.k, e.h.psi);
    e.z = n.z;
    e.L = n.L;
    e.side = side;
    if (hs.insert(key_of_hit(e.h)).second) ends.push_back(e);
  }
  return true;
}

// signatures with one word each (words of length exactly len from raw y to a literal target, exact depth table)
struct SigW { Sig s; std::array<uint8_t, 5> w; };
void sigs_words(const Ctx& X, const EnhancedState& y, int len, std::vector<SigW>& out) {
  struct Fr { EnhancedState s; uint8_t L[24]; int rem; std::array<uint8_t, 5> w; };
  std::vector<Fr> st;
  Fr f0{y, {}, len, {}};
  for (int i = 0; i < 24; ++i) f0.L[i] = uint8_t(i);
  st.push_back(f0);
  std::map<std::vector<uint8_t>, SigW> got;
  while (!st.empty()) {
    Fr f = st.back();
    st.pop_back();
    if (f.rem == 0) {
      const int t = X.tab.target_of(raw_encode(f.s));
      require(t >= 0, "depth-0 state is not a literal target");
      SigW q;
      std::memset(&q.s, 0, sizeof q.s);
      q.s.ci = uint8_t(code_index(X.tab.code[t]));
      for (int i = 0; i < 24; ++i) q.s.phi[i] = f.L[X.tab.rho[t][i]];
      q.s.b = uint8_t(y.parity ^ parity24(q.s.phi));
      q.w = f.w;
      std::vector<uint8_t> k(sizeof(Sig));
      std::memcpy(k.data(), &q.s, sizeof(Sig));
      got.emplace(k, q);
      continue;
    }
    for (int m = 0; m < NM; ++m) {
      const EnhancedState z = X.mv(f.s, m);
      if (X.depth(fast_dense_id(*X.p.index, z)) != f.rem - 1) continue;
      Fr g{z, {}, f.rem - 1, f.w};
      g.w[len - f.rem] = uint8_t(m);
      for (int i = 0; i < 24; ++i) g.L[i] = f.L[X.bw[m][i]];
      st.push_back(g);
    }
  }
  for (auto& kv : got) out.push_back(kv.second);
}

// transported table bitset of a hit, as canonical row-frame mask ranks
void transported(const Ctx& X, const TabO& T, const HitO& h, std::vector<u64>& B) {
  B.assign(NWD, 0);
  PermT P;
  P.set(h.psi);
  const auto& U = T.U[h.slot];
  for (u32 w = 0; w < NWD; ++w)
    for (u64 z = U[w]; z; z &= z - 1) {
      const u32 r = X.rk.rank(canon(P(X.rk.un[64 * w + std::countr_zero(z)])));
      B[r >> 6] |= 1ull << (r & 63);
    }
}

// row-frame bitset recomputed from the RAW endpoint (no symmetry, no representative); counts legality bits != 0
void direct_bits(const Ctx& X, const EnhancedState& x0, const End& e, std::vector<u64>& B, u64& nsig, u64& bad_b) {
  std::vector<Sig> s;
  u64 w = 0;
  sigs_o(X, e.z, 5, s, w);
  nsig += s.size();
  B.assign(NWD, 0);
  PermT P;
  for (const Sig& q : s) {
    uint8_t phi[24];
    for (int i = 0; i < 24; ++i) phi[i] = e.L[q.phi[i]];
    const uint8_t b = uint8_t(x0.parity ^ parity24(phi));
    if (q.b != 0 || b != 0) { ++bad_b; continue; }
    P.set(phi);
    for (u32 g : X.good[q.ci]) {
      const u32 r = X.rk.rank(canon(P(g)));
      B[r >> 6] |= 1ull << (r & 63);
    }
  }
}

std::string decide_r(std::vector<u32>& R, double tmax, u32& core, u64& rounds, std::vector<u64>& removed) {
  if (R.size() < 1024) { core = u32(R.size()); return "PIG"; }
  upc::MaskSet M;
  for (u32 m : R) M.set2(m);
  const auto ps = upc::peel(M, 1, true, tmax);
  core = u32(ps.core);
  rounds = ps.rounds;
  removed = ps.removed_per_round;
  if (ps.core < 1024) return "PEEL";
  return ps.timed_out ? "TIMEOUT" : "CORE_NONEMPTY";
}

void table_selftest(Ctx& X, const std::vector<std::vector<Sig>>& sg, const TabO& T, int th, const std::string& name, std::ostringstream& js) {
  const size_t n5 = sg.size();
  std::mt19937_64 r(20261212);
  std::vector<int> pick;
  for (int i = 0; i < 20; ++i) pick.push_back(int(r() % n5));
  std::atomic<int> sbad{0}, bbad{0}, tbad{0};
  par_for(th, pick.size(), [&](int, u64 i) {
    std::vector<Sig> b;
    u64 lv = 0;
    sigs_brute(X, X.rep4[pick[i]], b, lv);
    if (b.size() != sg[pick[i]].size() || !std::equal(b.begin(), b.end(), sg[pick[i]].begin(),
                                                       [](const Sig& x, const Sig& y) { return std::memcmp(&x, &y, sizeof(Sig)) == 0; })) ++sbad;
    std::vector<u64> B;
    union_of(X, b, B);
    for (u32 w = 0; w < NWD; ++w) bbad += std::popcount(B[w] ^ T.U[pick[i]][w]);
  });
  std::vector<std::pair<int, int>> cs;
  for (int i = 0; i < 20; ++i) cs.push_back({int(r() % n5), int(r() % 48)});
  par_for(th, cs.size(), [&](int, u64 i) {
    const auto [slot, k] = cs[i];
    const EnhancedState y = transform_state(X.rep4[slot], X.p.tr[k]);
    std::vector<Sig> s2;
    u64 w = 0;
    sigs_o(X, y, 5, s2, w);
    std::vector<u64> B;
    union_of(X, s2, B);
    PermT P;
    P.set(X.swi[k]);
    std::vector<u64> TT(NWD, 0);
    for (u32 q = 0; q < NCAN; ++q) if (tst(T.U[slot], q)) { const u32 z = X.rk.rank(canon(P(X.rk.un[q]))); TT[z >> 6] |= 1ull << (z & 63); }
    if (TT != B) ++tbad;
  });
  js << ",\"selftest_" << name << "\":{\"bruteforce_classes\":20,\"signature_set_mismatches\":" << sbad.load() << ",\"U5_bit_mismatches\":"
     << bbad.load() << ",\"transport_cases\":20,\"transport_mismatches\":" << tbad.load() << "}";
  require(sbad == 0 && bbad == 0 && tbad == 0, "U5 self-test failed (" + name + ")");
}

// path-end transport / legality self-test (see header): sides, rows and ends per (row, side) as given
void path_selftest(Ctx& X, const TabO& T, std::vector<std::unique_ptr<WorkerO>>& W, const std::vector<u64>& ids, int th,
                   const std::vector<int>& sides, int nrows, int per, size_t node_cap, const std::string& name, std::ostringstream& js) {
  std::atomic<u64> cases{0}, mism{0}, badb{0}, nsig{0}, bits{0};
  const int nr = std::min<int>(nrows, ids.size());
  par_for(th, u64(nr) * sides.size(), [&](int t, u64 q) {
    const u64 id = ids[q / sides.size()];
    const int side = sides[q % sides.size()];
    const EnhancedState x0 = X.p.index->representative(id);
    std::vector<End> ends;
    u64 pn = 0, ml = 0;
    if (!enumerate(X, *W[t], x0, 11, side, node_cap, ends, pn, ml)) return;
    std::mt19937_64 r(id * 31 + side + 7);
    for (int j = 0; j < per && !ends.empty(); ++j) {
      const End& e = ends[r() % ends.size()];
      std::vector<u64> A, B;
      u64 ns = 0, bb = 0;
      direct_bits(X, x0, e, A, ns, bb);
      transported(X, T, e.h, B);
      ++cases;
      nsig += ns;
      badb += bb;
      u64 c = 0, d = 0;
      for (u32 w = 0; w < NWD; ++w) { c += std::popcount(A[w] ^ B[w]); d += std::popcount(A[w]); }
      bits += d;
      if (c) ++mism;
    }
  });
  js << ",\"path_selftest_" << name << "\":{\"sides\":[";
  for (size_t i = 0; i < sides.size(); ++i) js << (i ? "," : "") << sides[i];
  js << "],\"rows\":" << nr << ",\"cases\":" << cases.load() << ",\"signatures\":" << nsig.load() << ",\"legality_bit_nonzero\":" << badb.load()
     << ",\"bitset_mismatches\":" << mism.load() << ",\"covered_bits_checked\":" << bits.load() << "}";
  require(cases > 0 && mism == 0 && badb == 0, "path transport / legality self-test failed (" + name + ")");
}

std::vector<u64> sample_rows(const Ctx& X, int n11, u64 seed) {
  std::mt19937_64 rng(seed);
  std::unordered_set<u64> s;
  while (int(s.size()) < n11) { const u64 id = rng() % NCLS; if (X.depth(id) == 11) s.insert(id); }
  std::vector<u64> ids(s.begin(), s.end());
  std::sort(ids.begin(), ids.end());
  return ids;
}

// ------------------------------------------------------------------------------------------------ C1 geometry
void run_geom(Ctx& X, int th, const std::vector<u64>& ids, u64 seed, size_t node_cap, const std::string& rowsfile, std::ostringstream& js) {
  std::vector<std::unique_ptr<WorkerO>> W;
  for (int t = 0; t < th; ++t) W.emplace_back(new WorkerO(X, seed * 1000003 + t));
  std::ofstream rj(rowsfile);
  std::mutex mu;
  const int NS = 7;
  std::vector<std::array<double, 24>> stat(ids.size());
  std::atomic<int> caps{0};
  const double p0 = now();
  par_for(th, ids.size(), [&](int t, u64 q) {
    const u64 id = ids[q];
    const EnhancedState x0 = X.p.index->representative(id);
    require(fast_dense_id(*X.p.index, x0) == id, "row rep");
    int nmv[3] = {0, 0, 0};
    std::set<u64> ncl[3];
    for (int m = 0; m < NM; ++m) {
      const u64 nid = fast_dense_id(*X.p.index, X.mv(x0, m));
      const int d = X.depth(nid);
      require(d >= 10 && d <= 12, "neighbour depth outside 10..12");
      ++nmv[d - 10];
      ncl[d - 10].insert(nid);
    }
    // (i) descent; s = 0..6 one sideways step
    std::set<HitKey> H[NS + 1];
    std::set<int> Sl[NS + 1];
    double ems[NS + 1];
    u64 ml[NS + 1];
    bool ok = true;
    for (int p = 0; p <= NS; ++p) {
      const int side = p - 1;
      std::vector<End> ends;
      u64 pn = 0;
      ml[p] = 0;
      const double c0 = now();
      if (!enumerate(X, *W[t], x0, 11, side, node_cap, ends, pn, ml[p])) ok = false;
      ems[p] = 1000 * (now() - c0);
      for (const End& e : ends) { H[p].insert(key_of_hit(e.h)); Sl[p].insert(e.h.slot); }
    }
    if (!ok) ++caps;
    std::set<HitKey> H12;
    std::set<int> S12;
    for (int p = 1; p <= NS; ++p) { H12.insert(H[p].begin(), H[p].end()); S12.insert(Sl[p].begin(), Sl[p].end()); }
    auto newh = [&](const std::set<HitKey>& a) { u64 c = 0; for (const auto& k : a) c += !H[0].count(k); return c; };
    auto news = [&](const std::set<int>& a) { u64 c = 0; for (int k : a) c += !Sl[0].count(k); return c; };
    std::set<int> s_ii_iii(Sl[1]);
    s_ii_iii.insert(Sl[2].begin(), Sl[2].end());
    std::set<int> s_all(Sl[0]);
    s_all.insert(S12.begin(), S12.end());
    auto& S = stat[q];
    S = {double(nmv[0]), double(nmv[1]), double(nmv[2]), double(ncl[0].size()), double(ncl[1].size()), double(ncl[2].size()),
         double(Sl[0].size()), double(H[0].size()), double(Sl[1].size()), double(H[1].size()), double(Sl[2].size()), double(H[2].size()),
         double(S12.size()), double(H12.size()), double(news(Sl[1])), double(news(Sl[2])), double(news(S12)), double(newh(H12)),
         double(s_all.size()), ems[0], 0, 0, 0, 0};
    for (int p = 1; p <= NS; ++p) S[20] += ems[p];
    S[21] = double(ml[1]);
    S[22] = double(ml[2]);
    S[23] = ok;
    std::lock_guard<std::mutex> lk(mu);
    rj << "{\"id\":" << id << ",\"parity\":" << int(x0.parity) << ",\"nb_moves\":{\"10\":" << nmv[0] << ",\"11\":" << nmv[1] << ",\"12\":" << nmv[2]
       << "},\"nb_classes\":{\"10\":" << ncl[0].size() << ",\"11\":" << ncl[1].size() << ",\"12\":" << ncl[2].size() << "},\"slots\":[";
    for (int p = 0; p <= NS; ++p) rj << (p ? "," : "") << Sl[p].size();
    rj << "],\"hits\":[";
    for (int p = 0; p <= NS; ++p) rj << (p ? "," : "") << H[p].size();
    rj << "],\"slots_12\":" << S12.size() << ",\"hits_12\":" << H12.size() << ",\"new_slots_ii\":" << S[14] << ",\"new_slots_iii\":" << S[15]
       << ",\"new_slots_12\":" << S[16] << ",\"new_hits_12\":" << S[17] << ",\"slots_11_or_12\":" << s_all.size() << ",\"enum_ms_11\":" << ems[0]
       << ",\"enum_ms_12\":" << S[20] << ",\"ok\":" << (ok ? "true" : "false") << "}\n";
  });
  const double pw = now() - p0;
  const char* nm[] = {"nb_moves_d10", "nb_moves_d11", "nb_moves_d12", "nb_classes_d10", "nb_classes_d11", "nb_classes_d12",
                      "i_slots", "i_hits", "ii_slots", "ii_hits", "iii_slots", "iii_hits", "all12_slots", "all12_hits",
                      "ii_new_slots_vs_i", "iii_new_slots_vs_i", "all12_new_slots_vs_i", "all12_new_hits_vs_i", "slots_11_or_12",
                      "enum_ms_11", "enum_ms_12_all_sides", "max_level_nodes_ii", "max_level_nodes_iii"};
  js << ",\"geom\":{\"rows\":" << ids.size() << ",\"node_cap_hit_rows\":" << caps.load() << ",\"wall_s\":" << pw;
  for (int c = 0; c < 23; ++c) {
    std::vector<double> v;
    for (auto& S : stat) v.push_back(S[c]);
    js << ",\"" << nm[c] << "\":" << quant(v);
  }
  js << "}";
}

// ------------------------------------------------------------------------------------------------ C2 combined family
struct Row {
  u64 id = 0;
  uint8_t parity = 0;
  bool ok = true;
  std::vector<u32> R;  // R11 after pass 1, final residual after pass 2
  u32 R11 = 0, Rii = 0, Riii = 0, R12 = 0, core = 0;
  u64 hits11 = 0, hits12[7] = {0, 0, 0, 0, 0, 0, 0}, rounds = 0;
  std::vector<u64> removed;
  std::string v = "-";
  double ms1 = 0, ms2_enum = 0, ms2_filter = 0, peel_ms = 0;
  u32 best_removed = 0;
  End best;
};

void build_table(Ctx& X, const std::vector<std::vector<Sig>>& sg, const std::string& root, int g, TabO& T, int th, const std::string& name,
                 std::ostringstream& js) {
  std::ostringstream tj;
  build_tab(X, sg, root, g, T, th, tj);
  js << ",\"table_" << name << "\":{\"root\":\"" << root << "/d" << g << "\"" << tj.str() << "}";
  table_selftest(X, sg, T, th, name, js);
}

void write_u32(const std::string& p, std::vector<u32> v) {
  std::sort(v.begin(), v.end());
  std::ofstream f(p, std::ios::binary);
  f.write((const char*)v.data(), v.size() * 4);
  require(bool(f), "write " + p);
}

void run_comb(Ctx& X, const std::vector<std::vector<Sig>>& sg, const std::string& r6, const std::string& r5, int th, const std::vector<u64>& ids,
              u64 seed, double tpeel, size_t node_cap, int n_phys, const std::string& physdir, const std::string& rowsfile, std::ostringstream& js) {
  std::vector<Row> rows(ids.size());
  std::vector<std::unique_ptr<WorkerO>> W;
  for (int t = 0; t < th; ++t) W.emplace_back(new WorkerO(X, seed * 1000003 + t));
  double w1 = 0, w2 = 0;
  const char* pe = std::getenv("E26_PASS");
  const char* rf = std::getenv("E26_R11");
  const int pass = pe ? std::atoi(pe) : 0;
  require((pass == 1 || pass == 2) && rf, "comb needs E26_PASS=1|2 and E26_R11=<file> (the two 9.2 GB tables run in separate processes)");
  js << ",\"pass\":" << pass << ",\"r11_file\":\"" << rf << "\"";
  if (pass == 1) {  // pass 1: U_11 over SwitchSafe_6_full
    TabO T;
    build_table(X, sg, r6, 6, T, th, "SS6full", js);
    path_selftest(X, T, W, ids, th, {-1}, 10, 5, node_cap, "11move_SS6full", js);
    const double p0 = now();
    par_for(th, ids.size(), [&](int t, u64 q) {
      Row& r = rows[q];
      r.id = ids[q];
      const EnhancedState x0 = X.p.index->representative(r.id);
      require(fast_dense_id(*X.p.index, x0) == r.id, "row rep");
      r.parity = x0.parity;
      const double c0 = now();
      std::vector<End> ends;
      u64 pn = 0, ml = 0;
      if (!enumerate(X, *W[t], x0, 11, -1, node_cap, ends, pn, ml)) { r.ok = false; r.v = "ENUM_CAP"; return; }
      std::stable_sort(ends.begin(), ends.end(), [&](const End& a, const End& b) { return T.pop[a.h.slot] > T.pop[b.h.slot]; });
      W[t]->seed(T, ends[0].h, r.R);
      for (size_t i = 1; i < ends.size(); ++i) W[t]->filter(T, ends[i].h, r.R);
      r.R.shrink_to_fit();  // R is seeded with ~1.3M masks; keep only the residual (1,000 rows are held in memory)
      r.hits11 = ends.size();
      r.R11 = u32(r.R.size());
      r.ms1 = 1000 * (now() - c0);
    });
    w1 = now() - p0;
    std::ofstream f(rf, std::ios::binary);
    f.write("E26R11v1", 8);
    const u64 n = rows.size();
    f.write((const char*)&n, 8);
    std::vector<double> v11, ms;
    u64 pig11 = 0, cap = 0;
    for (const Row& r : rows) {
      const uint8_t ok = r.ok;
      const u32 m = u32(r.R.size());
      f.write((const char*)&r.id, 8); f.write((const char*)&r.hits11, 8); f.write((const char*)&r.ms1, 8); f.write((const char*)&ok, 1);
      f.write((const char*)&m, 4); f.write((const char*)r.R.data(), 4 * u64(m));
      if (!r.ok) { ++cap; continue; }
      v11.push_back(r.R11); ms.push_back(r.ms1); pig11 += r.R11 < 1024;
    }
    require(bool(f), "write R11 file");
    js << ",\"pass1\":{\"rows\":" << n << ",\"ENUM_CAP\":" << cap << ",\"PIG_11only\":" << pig11 << ",\"R11\":" << quant(v11)
       << ",\"ms_pass1\":" << quant(ms) << ",\"wall_pass1_s\":" << w1 << "}";
    return;
  }
  {  // read pass 1
    std::ifstream f(rf, std::ios::binary);
    char mg[8];
    u64 n = 0;
    f.read(mg, 8); f.read((char*)&n, 8);
    require(bool(f) && std::string(mg, 8) == "E26R11v1" && n == rows.size(), "R11 file header");
    for (u64 q = 0; q < n; ++q) {
      Row& r = rows[q];
      uint8_t ok = 0;
      u32 m = 0;
      f.read((char*)&r.id, 8); f.read((char*)&r.hits11, 8); f.read((char*)&r.ms1, 8); f.read((char*)&ok, 1); f.read((char*)&m, 4);
      r.R.resize(m);
      f.read((char*)r.R.data(), 4 * u64(m));
      require(bool(f) && r.id == ids[q], "R11 file row order differs from the sample");
      r.ok = ok;
      if (!ok) r.v = "ENUM_CAP";
      r.R11 = m;
      r.parity = X.p.index->representative(r.id).parity;
    }
    f.peek();
    require(f.eof(), "R11 file trailing bytes");
  }
  {  // pass 2: U_12 over SS5
    TabO T;
    build_table(X, sg, r5, 5, T, th, "SS5", js);
    path_selftest(X, T, W, ids, th, {0, 1, 2, 3, 4, 5, 6}, 20, 3, node_cap, "12move_SS5", js);
    path_selftest(X, T, W, ids, th, {-1}, 10, 3, node_cap, "11move_SS5", js);
    std::ofstream rj(rowsfile);
    std::mutex mu;
    const double p0 = now();
    par_for(th, ids.size(), [&](int t, u64 q) {
      Row& r = rows[q];
      if (r.ok) {
      if (W[t]->nd.size() > 300000) W[t]->nd.clear();  // bound the per-worker depth cache (memory)
      const EnhancedState x0 = X.p.index->representative(r.id);
      for (int side = 0; side < 7 && r.ok; ++side) {
        const double c0 = now();
        std::vector<End> ends;
        u64 pn = 0, ml = 0;
        if (!enumerate(X, *W[t], x0, 11, side, node_cap, ends, pn, ml)) { r.ok = false; r.v = "ENUM_CAP"; break; }
        const double c1 = now();
        r.ms2_enum += 1000 * (c1 - c0);
        r.hits12[side] = ends.size();
        std::stable_sort(ends.begin(), ends.end(), [&](const End& a, const End& b) { return T.pop[a.h.slot] > T.pop[b.h.slot]; });
        for (const End& e : ends) {
          if (r.R.empty()) break;
          const size_t b = r.R.size();
          W[t]->filter(T, e.h, r.R);
          if (b - r.R.size() > r.best_removed) { r.best_removed = u32(b - r.R.size()); r.best = e; }
        }
        r.ms2_filter += 1000 * (now() - c1);
        if (side == 0) r.Rii = u32(r.R.size());
        if (side == 1) r.Riii = u32(r.R.size());
      }
      if (r.ok) {
        r.R12 = u32(r.R.size());
        std::vector<u32> R = r.R;
        const double c2 = now();
        r.v = decide_r(R, tpeel, r.core, r.rounds, r.removed);
        r.peel_ms = 1000 * (now() - c2);
      }
      }
      std::lock_guard<std::mutex> lk(mu);
      rj << "{\"id\":" << r.id << ",\"parity\":" << int(r.parity) << ",\"hits11\":" << r.hits11 << ",\"hits12\":[";
      for (int s = 0; s < 7; ++s) rj << (s ? "," : "") << r.hits12[s];
      rj << "],\"R11\":" << r.R11 << ",\"R_ii\":" << r.Rii << ",\"R_iii\":" << r.Riii << ",\"R\":" << r.R12 << ",\"v\":\"" << r.v << "\",\"core\":"
         << r.core << ",\"rounds\":" << r.rounds << ",\"best12_removed\":" << r.best_removed << ",\"best12_side\":" << (r.best_removed ? r.best.side : -1)
         << ",\"ms_pass1\":" << r.ms1 << ",\"ms_pass2_enum\":" << r.ms2_enum << ",\"ms_pass2_filter\":" << r.ms2_filter << ",\"peel_ms\":" << r.peel_ms
         << ",\"removed_per_round\":[";
      for (size_t i = 0; i < r.removed.size(); ++i) rj << (i ? "," : "") << r.removed[i];
      rj << "]}" << std::endl;
    });
    w2 = now() - p0;
    // physical-check dumps (serial, sample order)
    int nd = 0;
    std::vector<u64> phys_ids;
    for (Row& r : rows) {
      if (nd >= n_phys) break;
      if (!r.ok || r.best_removed == 0) continue;
      const EnhancedState x0 = X.p.index->representative(r.id);
      const End& e = r.best;
      const EnhancedState y = X.rep4[e.h.slot];
      std::vector<SigW> sw;
      sigs_words(X, y, 5, sw);
      std::ostringstream o;
      o << "{\"id\":" << r.id << ",\"x0\":[" << x0.a << "," << x0.b << "," << x0.c << "," << int(x0.parity) << "],\"side\":" << e.side << ",\"moves7\":[";
      for (int s = 0; s < 7; ++s) o << (s ? "," : "") << int(e.h.u[s]);
      o << "],\"z\":[" << e.z.a << "," << e.z.b << "," << e.z.c << "," << int(e.z.parity) << "],\"k\":" << e.h.k << ",\"slot\":" << e.h.slot
        << ",\"rep5_id\":" << X.d4[e.h.slot] << ",\"rep5\":[" << y.a << "," << y.b << "," << y.c << "," << int(y.parity) << "],\"psi\":[";
      for (int i = 0; i < 24; ++i) o << (i ? "," : "") << int(e.h.psi[i]);
      o << "],\"R11\":" << r.R11 << ",\"removed\":" << r.best_removed << ",\"sigs\":[";
      for (size_t i = 0; i < sw.size(); ++i) {
        o << (i ? "," : "") << "{\"code\":" << kCodes[sw[i].s.ci] << ",\"b\":" << int(sw[i].s.b) << ",\"phi\":[";
        for (int j = 0; j < 24; ++j) o << (j ? "," : "") << int(sw[i].s.phi[j]);
        o << "],\"u\":[";
        for (int j = 0; j < 5; ++j) o << (j ? "," : "") << int(sw[i].w[j]);
        o << "]}";
      }
      o << "]}";
      const std::string base = physdir + "/row_" + std::to_string(r.id);
      std::ofstream(base + ".json") << o.str() << "\n";
      std::vector<u64> B;
      transported(X, T, e.h, B);
      std::vector<u32> cov;
      for (u32 w = 0; w < NWD; ++w) for (u64 z = B[w]; z; z &= z - 1) cov.push_back(X.rk.un[64 * w + std::countr_zero(z)]);
      write_u32(base + ".cov.u32", cov);
      write_u32(base + ".rfin.u32", r.R);
      phys_ids.push_back(r.id);
      ++nd;
    }
    js << ",\"phys_dumps\":[";
    for (size_t i = 0; i < phys_ids.size(); ++i) js << (i ? "," : "") << phys_ids[i];
    js << "]";
  }
  std::vector<double> v11, vii, viii, v12, h11, h12, ms1, ms2, ms12, pm, pk;
  u64 pig = 0, peel = 0, to = 0, ne = 0, cap = 0, pig11 = 0;
  for (const Row& r : rows) {
    if (!r.ok) { ++cap; continue; }
    v11.push_back(r.R11); vii.push_back(r.Rii); viii.push_back(r.Riii); v12.push_back(r.R12);
    h11.push_back(double(r.hits11));
    u64 s = 0;
    for (int i = 0; i < 7; ++i) s += r.hits12[i];
    h12.push_back(double(s));
    ms1.push_back(r.ms1); ms2.push_back(r.ms2_enum + r.ms2_filter); ms12.push_back(r.ms1 + r.ms2_enum + r.ms2_filter);
    pig11 += r.R11 < 1024;
    pig += r.v == "PIG"; peel += r.v == "PEEL"; to += r.v == "TIMEOUT"; ne += r.v == "CORE_NONEMPTY";
    if (r.v != "PIG") pm.push_back(r.peel_ms);
    pk.push_back(r.ms1 + r.ms2_enum + r.ms2_filter + r.peel_ms);
  }
  js << ",\"comb\":{\"rows\":" << rows.size() << ",\"ENUM_CAP\":" << cap << ",\"PIG_11only\":" << pig11 << ",\"PIG\":" << pig << ",\"PEEL\":" << peel
     << ",\"TIMEOUT\":" << to << ",\"CORE_NONEMPTY\":" << ne << ",\"R11\":" << quant(v11) << ",\"R_after_ii\":" << quant(vii)
     << ",\"R_after_iii\":" << quant(viii) << ",\"R_comb\":" << quant(v12) << ",\"hits11\":" << quant(h11) << ",\"hits12\":" << quant(h12)
     << ",\"ms_pass1\":" << quant(ms1) << ",\"ms_pass2\":" << quant(ms2) << ",\"ms_union_pig\":" << quant(ms12) << ",\"peel_ms_nonpig\":" << quant(pm)
     << ",\"ms_per_row_total\":" << quant(pk) << ",\"wall_pass1_s\":" << w1 << ",\"wall_pass2_s\":" << w2 << "}";
}
}  // namespace e26

int main(int argc, char** argv) {
  using namespace e13;
  using namespace o15;
  try {
    std::cout << std::unitbuf;
    require(argc >= 2, "usage: d11_comb geom|comb ...");
    const std::string mode = argv[1];
    const bool geom = mode == "geom";
    require((geom && argc == 10) || (mode == "comb" && argc == 15),
            "usage: d11_comb geom <nib> <sigtab> <symtab> <threads> <n11> <seed> <node_cap> <out.json> | "
            "comb <nib> <ss6_root> <ss5_root> <sigtab> <symtab> <threads> <n11> <seed> <t_peel_s> <node_cap> <n_phys> <physdir> <out.json>");
    const int o = geom ? 0 : 2;  // argument offset of comb (two roots)
    const std::string nibp = argv[2];
    const std::string sigtab = argv[3 + o], symtab = argv[4 + o];
    const int th = std::stoi(argv[5 + o]), n11 = std::stoi(argv[6 + o]);
    const u64 seed = std::stoull(argv[7 + o]);
    const std::string outp = argv[argc - 1];
    const double T0 = now();
    Ctx X(sigtab);
    std::ostringstream js;
    js << "{\"tool\":\"d11_comb " << mode << " (structure of d12_good5_oracle / d11_uncapped_bench)\",\"engine\":\"src/e015/obtm52_u5_bench.cpp before main() (included verbatim)\",";
    build_obtm(X, js);
    load_sym(X, symtab, js);
    verify_fast_dense(X.p, 20000);
    load_nib(X, nibp);
    {
      std::vector<std::vector<u64>> part(th);
      std::vector<std::array<u64, 16>> hist(th);
      for (auto& h : hist) h.fill(0);
      const u64 chunk = 1ull << 26, nch = (NCLS + chunk - 1) / chunk;
      par_for(th, nch, [&](int t, u64 c) {
        const u64 lo = c * chunk, hi = std::min(NCLS, lo + chunk);
        for (u64 id = lo; id < hi; ++id) { const int d = X.depth(id); ++hist[t][d]; if (d == 5) part[t].push_back(id); }
      });
      std::array<u64, 16> H{};
      for (int t = 0; t < th; ++t) { for (int d = 0; d < 16; ++d) H[d] += hist[t][d]; X.d4.insert(X.d4.end(), part[t].begin(), part[t].end()); }
      for (int d = 0; d <= 12; ++d) require(H[d] == kObtm[d], "OBTM nib histogram");
      require(H[13] == 0 && H[14] == 0 && H[15] == 0, "OBTM nib has depth > 12");
      std::sort(X.d4.begin(), X.d4.end());
      require(X.d4.size() == 54523, "depth-5 count");
      js << ",\"obtm_nib_histogram_equal_published\":\"13/13\"";
    }
    const size_t n5 = X.d4.size();
    X.rep4.resize(n5); X.img4.resize(n5);
    std::vector<std::vector<Sig>> sg(geom ? 0 : n5);
    par_for(th, n5, [&](int, u64 i) {
      const EnhancedState y = X.p.index->representative(X.d4[i]);
      require(fast_dense_id(*X.p.index, y) == X.d4[i], "rep round trip");
      X.rep4[i] = y;
      for (int k = 0; k < 48; ++k) X.img4[i][k] = key_of(transform_state(y, X.p.tr[k]));
      if (!geom) { u64 w = 0; sigs_o(X, y, 5, sg[i], w); }
    });
    const std::vector<u64> ids = e26::sample_rows(X, n11, seed);
    js << ",\"rows_seed\":" << seed << ",\"n11\":" << n11 << ",\"rows_first\":" << ids.front() << ",\"rows_last\":" << ids.back();
    if (geom) {
      const size_t node_cap = std::stoull(argv[8]);
      js << ",\"node_cap\":" << node_cap;
      e26::run_geom(X, th, ids, seed, node_cap, outp + ".rows.jsonl", js);
    } else {
      const double tpeel = std::stod(argv[10]);
      const size_t node_cap = std::stoull(argv[11]);
      const int n_phys = std::stoi(argv[12]);
      js << ",\"t_peel_s\":" << tpeel << ",\"node_cap\":" << node_cap << ",\"n_phys\":" << n_phys;
      e26::run_comb(X, sg, argv[3], argv[4], th, ids, seed, tpeel, node_cap, n_phys, argv[13], outp + ".rows.jsonl", js);
    }
    js << ",\"depth11_layer\":" << kObtm[11] << ",\"wall_s\":" << now() - T0 << ",\"status\":\"DONE\"}";
    std::ofstream(outp) << js.str() << "\n";
    std::cout << js.str().substr(0, 3000) << "\n";
    return 0;
  } catch (const std::exception& e) {
    std::cerr << "FATAL " << e.what() << "\n";
    return 1;
  }
}
