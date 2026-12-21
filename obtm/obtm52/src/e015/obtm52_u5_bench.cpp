// E015-B obtm52_u5_bench: OBTM <= 52 compute-floor benchmark (stage-1+2 budget T = 16; OBTM phase-1 depth table from
// r54_bt_bfs obtm; stage 2 over MOVE2 with the E008 Good_g tables).
//
// Reuses the E013 bt10_cert engine (Ctx, Ranker, PermT, signatures phi = L o rho_t at literal targets, symmetry
// transport psi = L_u o W_k^-1, residual seed/filter) with the 36 OBTM literal moves in place of the 54 BT moves, and
// depth-5 classes in place of depth-4 ones (Ctx::d4/rep4/img4 hold the depth-5 list here).  OBTM wing arrays = Byun LM
// (sigtab), required equal to r54 move_edges; move squares and target covariance are re-checked for the 36 moves.
//
//   U5^(g)(y0) = union over ALL OBTM words of length 5 from the depth-5 representative y0 to a literal target of
//               phi(Good_g(c_t)) (exact: DFS with the exact depth table); 54,523 classes, NWD words each.
//   Self-tests (mandatory): 20 classes by brute force over all 36^5 words (no depth table): signature sets and U5^(6)
//   bits must match exactly; 20 random symmetry-transport cases.
//
// Rows (uniform samples of the depth-10 and depth-11 layers; scatter-then-gather: random descending prefixes ending
// at depth 5, hits sorted by |U5|, seed + filter with early exit at |R| < 1024, then unsat_pc peeling directly):
//   depth 10: 10+6 = 5-prefix + U5^(6) (K_max 128);  fallback 11+5 = 6-prefix with one sideways step + U5^(5) (K 256)
//   depth 11: 11+5 = 6-prefix + U5^(5) (K_max 256);  fallback 12+4 = 7-prefix with one sideways step + U5^(4) (K 256)
// Fallbacks start from the peeled core (an exact reduction; or from the partially peeled residual after a timeout,
// still a superset of every uncovered pairing's legal cuts).  Phases build one table at a time (peak RSS ~13 GB).
// Audit dumps (G4SIGS01, for build/e009/indep_pc2_fast) are written for up to n_audit random primary-stage PEEL rows.
// Cost per row = row wall time (rows are single-threaded work: upc::peel's one worker thread while the calling thread
// waits; 10 rows on 10 cores).  Env E15_PHASE_DEADLINE_S (default none): in each of the four row phases, rows not
// started by then are NOT_RUN (counted, excluded from the means, and not passed).  Rows are processed in a seeded random
// order, so the rows that do start form a uniform random subsample.  A gather-only pass (no peeling, no deadline) runs
// first over EVERY sampled row of the phase's depth: |R| after gather, PIG rate and gather cost on the full uniform
// sample, giving a projection lower bound that needs no peeling.
// Usage: obtm52_u5_bench <obtm_nib> <good_root (E008 good: d<g>/)> <sigtab> <symtab> <threads> <n10> <n11> <seed>
//                        <t_peel_s> <n_audit> <auditdir> <out.json>
#define BT10_NO_MAIN
#include "../e013/bt10_cert.cpp"
#include "../e014/unsat_pc.hpp"

#include <ctime>
#include <mutex>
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
#include <unordered_set>
#include <utility>
#include <vector>

namespace o15 {
using namespace e13;
constexpr int NM = 36;
const std::array<u64, 13> kObtm = {4, 9, 41, 406, 4421, 54523, 712560, 9349475, 118573717, 1242871835ull, 4670577531ull, 860329718, 17470};

double tcpu() { timespec ts; clock_gettime(CLOCK_THREAD_CPUTIME_ID, &ts); return ts.tv_sec + 1e-9 * ts.tv_nsec; }

void build_obtm(Ctx& X, std::ostringstream& js) {
  int eq = 0;
  for (int m = 0; m < NM; ++m) {
    Permutation c, w;
    for (int i = 0; i < 24; ++i) c[i] = w[i] = i;
    center_move(c, m);
    move_edges(w, m);
    X.bc[m] = c;
    X.btr.emplace_back(c);
    bool e = true;
    for (int i = 0; i < 24; ++i) { X.bw[m][i] = X.tab.LM[m][i]; e &= X.tab.LM[m][i] == w[i]; }
    eq += e;
    X.bpar[m] = parity_of(w);
    require(parity24(X.bw[m]) == X.bpar[m], "LM parity");
  }
  require(eq == NM, "Byun LM differs from r54 move_edges");
  js << "\"obtm_moves\":36,\"LM_equal_move_edges\":\"36/36\"";
}

void load_sym(Ctx& X, const std::string& symf, std::ostringstream& js) {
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
  js << ",\"sym_centre_equal_r54\":\"48/48\",\"sym_wing_even\":\"48/48\"";
}

void set_good(Ctx& X, const std::string& dir) {
  for (int ci = 0; ci < 6; ++ci) X.good[ci] = load_masks(dir + "/good_masks_code" + std::to_string(kCodes[ci]) + ".txt");
  for (int t = 0; t < 18; ++t) {
    X.Gt[t].clear();
    PermT P;
    P.set(X.tab.rho[t]);
    for (u32 g : X.good[code_index(X.tab.code[t])]) X.Gt[t].push_back(canon(P(g)));
    std::sort(X.Gt[t].begin(), X.Gt[t].end());
    require(std::adjacent_find(X.Gt[t].begin(), X.Gt[t].end()) == X.Gt[t].end(), "G_t duplicate");
  }
}

// move squares (36 moves) and target covariance of G_t (current Good) under all 48 symmetries.  For OBTM the square
// partner is searched with the SAME symmetry first (k2 = k: plain conjugation of the move set), then any k2: a wide
// move equals an outer move times a whole-cube rotation, so several (m2, k2) can close a square and only the k2 = k
// map is required to be a permutation of the 36 moves.
void check_sq_tc(Ctx& X, std::ostringstream& js, int g) {
  int nsq = 0, same = 0;
  for (int k = 0; k < 48; ++k) {
    std::vector<int> img;
    for (int m = 0; m < NM; ++m) {
      int found = -1;
      for (int pass = 0; pass < 2 && found < 0; ++pass)
      for (int m2 = 0; m2 < NM && found < 0; ++m2)
        for (int k2 = 0; k2 < 48; ++k2) {
          if ((pass == 0) != (k2 == k)) continue;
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
    bool bij = true;
    for (int m = 0; m < NM; ++m) bij &= img[m] == m;
    require(bij, "same-symmetry move square map not bijective");
    same += NM;
  }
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
      for (u32 h : X.Gt[t]) { const u32 r2 = X.rk.rank(canon(P(h))); require(gb[t2][r2 >> 6] >> (r2 & 63) & 1, "target covariance fails"); }
      ++ncov;
    }
  }
  js << ",\"move_squares_g" << g << "\":\"" << nsq << "/1728 (closed with k2 = k, bijective per symmetry)\",\"target_covariance_g" << g << "\":\"" << ncov << "/864\"";
}

// signatures of all words of length exactly len from raw y to a literal target (exact depth table)
void sigs_o(const Ctx& X, const EnhancedState& y, int len, std::vector<Sig>& out, u64& words) {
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
    for (int m = 0; m < NM; ++m) {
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

// brute force: every one of the 36^5 words (no depth table, no pruning)
void sigs_brute(const Ctx& X, const EnhancedState& y, std::vector<Sig>& out, u64& leaves) {
  struct Fr { EnhancedState s; uint8_t L[24]; };
  Fr st[6];
  st[0].s = y;
  for (int i = 0; i < 24; ++i) st[0].L[i] = uint8_t(i);
  int mv[6] = {0, 0, 0, 0, 0, 0};
  int lvl = 0;
  mv[0] = 0;
  while (lvl >= 0) {
    if (mv[lvl] == NM) { --lvl; if (lvl >= 0) ++mv[lvl]; continue; }
    const int m = mv[lvl];
    Fr& c = st[lvl + 1];
    c.s = X.mv(st[lvl].s, m);
    for (int i = 0; i < 24; ++i) c.L[i] = st[lvl].L[X.bw[m][i]];
    if (lvl + 1 == 5) {
      ++leaves;
      const int t = X.tab.target_of(raw_encode(c.s));
      if (t >= 0) {
        Sig s;
        std::memset(&s, 0, sizeof s);
        s.ci = uint8_t(code_index(X.tab.code[t]));
        for (int i = 0; i < 24; ++i) s.phi[i] = c.L[X.tab.rho[t][i]];
        s.b = uint8_t(y.parity ^ parity24(s.phi));
        out.push_back(s);
      }
      ++mv[lvl];
    } else {
      ++lvl;
      mv[lvl] = 0;
    }
  }
  std::sort(out.begin(), out.end());
  out.erase(std::unique(out.begin(), out.end()), out.end());
}

struct TabO { int g = 0; std::vector<std::vector<u64>> U; std::vector<u32> pop; double build_s = 0; };

void build_tab(Ctx& X, const std::vector<std::vector<Sig>>& sg, const std::string& root, int g, TabO& T, int th, std::ostringstream& js) {
  set_good(X, root + "/d" + std::to_string(g));
  check_sq_tc(X, js, g);
  const double t0 = now();
  T.g = g;
  T.U.assign(sg.size(), {});
  T.pop.assign(sg.size(), 0);
  par_for(th, sg.size(), [&](int, u64 i) { union_of(X, sg[i], T.U[i]); T.pop[i] = popc(T.U[i]); });
  T.build_s = now() - t0;
  std::vector<u32> p(T.pop);
  std::sort(p.begin(), p.end());
  const size_t n = p.size();
  js << ",\"U5_g" << g << "\":{\"classes\":" << n << ",\"bytes\":" << u64(n) * NWD * 8 << ",\"build_wall_s\":" << T.build_s
     << ",\"good_sizes\":[";
  for (int ci = 0; ci < 6; ++ci) js << (ci ? "," : "") << X.good[ci].size();
  js << "],\"coverage\":{\"min\":" << p[0] << ",\"p10\":" << p[n / 10] << ",\"median\":" << p[n / 2] << ",\"p90\":" << p[n * 9 / 10]
     << ",\"max\":" << p[n - 1] << "},\"residual_median\":" << NCAN - p[n / 2] << ",\"classes_residual_lt_1024\":";
  u64 c = 0;
  for (u32 v : p) c += NCAN - v < 1024;
  js << c << "}";
}

struct HitO { int slot, k, len; uint8_t psi[24]; uint8_t u[8]; };

struct Res {
  u64 id = 0;
  int depth = 0;
  std::string v1 = "-", v2 = "-", final_ = "OPEN";
  u32 R1 = 0, core1 = 0, R2 = 0, core2 = 0;
  u64 hits1 = 0, hits2 = 0;
  double gather1 = 0, peel1 = 0, gather2 = 0, peel2 = 0;
  std::vector<u32> keep;   // core (or partially peeled residual) carried to the fallback
  std::vector<HitO> used;  // primary-stage hits (for audit dumps)
  u32 Rg = 0;              // gather-only pass
  double gms = 0;
  uint8_t parity = 0;
};

struct WorkerO {
  const Ctx& X;
  std::mt19937_64 rng;
  std::unordered_map<Key, std::array<int8_t, NM>, KeyHash> nd;
  std::unordered_set<u64> seen;
  WorkerO(const Ctx& x, u64 s) : X(x), rng(s) {}
  const std::array<int8_t, NM>& ndep(const EnhancedState& z) {
    const Key k = key_of(z);
    auto it = nd.find(k);
    if (it != nd.end()) return it->second;
    std::array<int8_t, NM> a;
    for (int m = 0; m < NM; ++m) a[m] = int8_t(X.depth(fast_dense_id(*X.p.index, X.mv(z, m))));
    if (nd.size() > 2000000) nd.clear();
    return nd.emplace(k, a).first->second;
  }
  // random L-step prefix from depth D ending at depth 5; step `side` (if >= 0) keeps the depth, the others descend
  bool walk(const EnhancedState& x0, int D, int L, int side, HitO& h) {
    EnhancedState z = x0;
    int d = D;
    uint8_t Lw[24];
    for (int i = 0; i < 24; ++i) Lw[i] = uint8_t(i);
    for (int s = 0; s < L; ++s) {
      const int want = s == side ? d : d - 1;
      const auto& a = ndep(z);
      int c[NM], n = 0;
      for (int m = 0; m < NM; ++m) if (a[m] == want) c[n++] = m;
      if (!n) return false;
      const int m = c[rng() % n];
      uint8_t L2[24];
      for (int i = 0; i < 24; ++i) L2[i] = Lw[X.bw[m][i]];
      std::memcpy(Lw, L2, 24);
      z = X.mv(z, m);
      d = want;
      h.u[s] = uint8_t(m);
    }
    require(d == 5, "walk end depth");
    const u64 id = fast_dense_id(*X.p.index, z);
    h.slot = X.slot4(id);
    require(h.slot >= 0, "walk end not in the depth-5 list");
    h.k = find_sym(X, h.slot, z);
    require(h.k >= 0, "no symmetry maps the representative to the raw state");
    h.len = L;
    make_psi(X, Lw, h.k, h.psi);
    u64 hv = 1469598103934665603ull ^ u64(h.slot);
    for (int p = 0; p < 24; ++p) hv = (hv ^ h.psi[p]) * 1099511628211ull;
    return seen.insert(hv).second;
  }
  void seed(const TabO& T, const HitO& h, std::vector<u32>& R) {
    R.clear();
    PermT P;
    P.set(h.psi);
    const auto& B = T.U[h.slot];
    for (u32 w = 0; w < NWD; ++w) {
      u64 z = ~B[w];
      if (w == NWD - 1) z &= (1ull << (NCAN - 64 * (NWD - 1))) - 1;
      for (; z; z &= z - 1) R.push_back(canon(P(X.rk.un[64 * w + std::countr_zero(z)])));
    }
  }
  void filter(const TabO& T, const HitO& h, std::vector<u32>& R) {
    uint8_t pinv[24];
    for (int p = 0; p < 24; ++p) pinv[h.psi[p]] = uint8_t(p);
    PermT P;
    P.set(pinv);
    const auto& B = T.U[h.slot];
    size_t o = 0;
    for (size_t i = 0; i < R.size(); ++i) {
      const u32 r = X.rk.rank(canon(P(R[i])));
      if (!(B[r >> 6] >> (r & 63) & 1)) R[o++] = R[i];
    }
    R.resize(o);
  }
  // gather: up to K distinct random hits; R empty on entry => seeded by the best hit
  void gather(const EnhancedState& x0, int D, int L, bool sideways, int K, const TabO& T, std::vector<u32>& R, bool fresh,
              u64& nh, std::vector<HitO>* used) {
    seen.clear();
    std::vector<HitO> pool;
    for (int att = 0; int(pool.size()) < K && att < 20 * K; ++att) {
      HitO h;
      const int side = sideways ? int(rng() % L) : -1;
      if (walk(x0, D, L, side, h)) pool.push_back(h);
    }
    require(!pool.empty() || !fresh, "no hit");
    std::stable_sort(pool.begin(), pool.end(), [&](const HitO& a, const HitO& b) { return T.pop[a.slot] > T.pop[b.slot]; });
    nh = pool.size();
    size_t i = 0;
    if (fresh) { seed(T, pool[0], R); if (used) used->push_back(pool[0]); i = 1; }
    for (; i < pool.size() && R.size() >= 1024; ++i) {
      const size_t b = R.size();
      filter(T, pool[i], R);
      if (used && R.size() < b) used->push_back(pool[i]);
    }
  }
};

// pigeonhole / peel decision; keep = core or partially peeled residual for a fallback
std::string decide(std::vector<u32>& R, double tmax, u32& core, std::vector<u32>& keep) {
  if (R.size() < 1024) { core = u32(R.size()); return "PIG"; }
  upc::MaskSet M;
  for (u32 m : R) M.set2(m);
  const auto ps = upc::peel(M, 1, true, tmax);
  core = u32(ps.core);
  if (ps.core < 1024) return "PEEL";
  keep = M.canonical_list();
  return ps.timed_out ? "TIMEOUT" : "CORE_NONEMPTY";
}
}  // namespace o15

int main(int argc, char** argv) {
  using namespace e13;
  using namespace o15;
  try {
    std::cout << std::unitbuf;
    require(argc == 13, "usage: see header");
    const std::string nibp = argv[1], root = argv[2], auditdir = argv[11];
    const int th = std::stoi(argv[5]), n10 = std::stoi(argv[6]), n11 = std::stoi(argv[7]), naudit = std::stoi(argv[10]);
    const u64 seed = std::stoull(argv[8]);
    const double tpeel = std::stod(argv[9]);
    const double T0 = now();
    Ctx X(argv[3]);
    std::ostringstream js;
    js << "{\"tool\":\"obtm52_u5_bench\",";
    build_obtm(X, js);
    load_sym(X, argv[4], js);
    verify_fast_dense(X.p, 20000);
    load_nib(X, nibp);
    // exact histogram + depth-5 list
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
    // depth-5 representatives, symmetry images, signatures (DP over the exact table)
    const size_t n5 = X.d4.size();
    X.rep4.resize(n5); X.img4.resize(n5);
    std::vector<std::vector<Sig>> sg(n5);
    std::vector<u64> nw(n5);
    {
      const double t0 = now();
      par_for(th, n5, [&](int, u64 i) {
        const EnhancedState y = X.p.index->representative(X.d4[i]);
        require(fast_dense_id(*X.p.index, y) == X.d4[i], "rep round trip");
        X.rep4[i] = y;
        for (int k = 0; k < 48; ++k) X.img4[i][k] = key_of(transform_state(y, X.p.tr[k]));
        u64 w = 0;
        sigs_o(X, y, 5, sg[i], w);
        nw[i] = w;
      });
      std::vector<u64> ns, ww(nw);
      for (auto& v : sg) ns.push_back(v.size());
      std::sort(ns.begin(), ns.end()); std::sort(ww.begin(), ww.end());
      js << ",\"sigs_dp_wall_s\":" << now() - t0 << ",\"signatures\":{\"median\":" << ns[n5 / 2] << ",\"max\":" << ns.back()
         << "},\"words\":{\"median\":" << ww[n5 / 2] << ",\"max\":" << ww.back() << "}";
    }
    TabO T;
    build_tab(X, sg, root, 6, T, th, js);
    // mandatory self-tests on U5^(6)
    {
      std::mt19937_64 r(20261212);
      std::vector<int> pick;
      for (int i = 0; i < 20; ++i) pick.push_back(int(r() % n5));
      std::atomic<int> sbad{0}, bbad{0};
      std::atomic<u64> leaves{0};
      const double t0 = now();
      par_for(th, pick.size(), [&](int, u64 i) {
        std::vector<Sig> b;
        u64 lv = 0;
        sigs_brute(X, X.rep4[pick[i]], b, lv);
        leaves += lv;
        if (b.size() != sg[pick[i]].size() || !std::equal(b.begin(), b.end(), sg[pick[i]].begin(),
                                                           [](const Sig& x, const Sig& y) { return std::memcmp(&x, &y, sizeof(Sig)) == 0; })) ++sbad;
        std::vector<u64> B;
        union_of(X, b, B);
        for (u32 w = 0; w < NWD; ++w) bbad += std::popcount(B[w] ^ T.U[pick[i]][w]);
      });
      js << ",\"selftest_bruteforce\":{\"classes\":20,\"words_enumerated\":" << leaves.load() << ",\"signature_set_mismatches\":" << sbad.load()
         << ",\"U5_g6_bit_mismatches\":" << bbad.load() << ",\"wall_s\":" << now() - t0 << "}";
      require(sbad == 0 && bbad == 0, "U5 brute-force self-test failed");
      std::atomic<int> tbad{0};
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
      js << ",\"selftest_transport\":{\"cases\":20,\"mismatches\":" << tbad.load() << "}";
      require(tbad == 0, "transport self-test failed");
    }
    // row samples
    std::mt19937_64 rng(seed);
    auto sample = [&](int D, int n) {
      std::unordered_set<u64> s;
      while (int(s.size()) < n) { const u64 id = rng() % NCLS; if (X.depth(id) == D) s.insert(id); }
      std::vector<u64> v(s.begin(), s.end());
      std::sort(v.begin(), v.end());
      return v;
    };
    std::vector<Res> rows;
    for (u64 id : sample(10, n10)) { Res r; r.id = id; r.depth = 10; rows.push_back(r); }
    for (u64 id : sample(11, n11)) { Res r; r.id = id; r.depth = 11; rows.push_back(r); }
    std::vector<std::unique_ptr<WorkerO>> W;
    for (int t = 0; t < th; ++t) W.emplace_back(new WorkerO(X, seed * 1000003 + t));
    std::ofstream rj(std::string(argv[12]) + ".rows.jsonl");
    std::mutex mu;
    auto log = [&](const Res& r, const char* stage) {
      std::lock_guard<std::mutex> lk(mu);
      rj << "{\"stage\":\"" << stage << "\",\"id\":" << r.id << ",\"depth\":" << r.depth << ",\"v1\":\"" << r.v1 << "\",\"R1\":" << r.R1
         << ",\"core1\":" << r.core1 << ",\"hits1\":" << r.hits1 << ",\"v2\":\"" << r.v2 << "\",\"R2\":" << r.R2 << ",\"core2\":" << r.core2
         << ",\"gather1_ms\":" << 1000 * r.gather1 << ",\"peel1_ms\":" << 1000 * r.peel1 << ",\"gather2_ms\":" << 1000 * r.gather2
         << ",\"peel2_ms\":" << 1000 * r.peel2 << "}" << std::endl;
    };
    double dl = 1e30;
    if (const char* e = std::getenv("E15_PHASE_DEADLINE_S")) dl = std::stod(e);
    auto primary = [&](std::vector<size_t> idx, int L, int K, const TabO& Tb) {
      const double p0 = now();
      par_for(th, idx.size(), [&](int t, u64 q) {
        Res& r = rows[idx[q]];
        if (now() - p0 > dl) { r.v1 = "NOT_RUN"; r.final_ = "NOT_RUN"; return; }
        const EnhancedState x0 = X.p.index->representative(r.id);
        require(fast_dense_id(*X.p.index, x0) == r.id, "row rep");
        r.parity = x0.parity;
        W[t]->nd.clear();
        std::vector<u32> R;
        double c0 = now();
        W[t]->gather(x0, r.depth, L, false, K, Tb, R, true, r.hits1, &r.used);
        r.R1 = u32(R.size());
        double c1 = now();
        r.gather1 = c1 - c0;
        r.v1 = decide(R, tpeel, r.core1, r.keep);
        r.peel1 = now() - c1;
        if (r.v1 == "PIG" || r.v1 == "PEEL") r.final_ = r.v1;
        log(r, "primary");
      });
    };
    auto fallback = [&](std::vector<size_t> idx, int L, int K, const TabO& Tb) {
      const double p0 = now();
      par_for(th, idx.size(), [&](int t, u64 q) {
        Res& r = rows[idx[q]];
        if (now() - p0 > dl) { r.v2 = "NOT_RUN"; r.final_ = "OPEN"; r.keep.clear(); return; }
        const EnhancedState x0 = X.p.index->representative(r.id);
        W[t]->nd.clear();
        std::vector<u32> R = r.keep;
        double c0 = now();
        W[t]->gather(x0, r.depth, L, true, K, Tb, R, false, r.hits2, nullptr);
        r.R2 = u32(R.size());
        double c1 = now();
        r.gather2 = c1 - c0;
        std::vector<u32> k2;
        r.v2 = decide(R, tpeel, r.core2, k2);
        r.peel2 = now() - c1;
        r.final_ = (r.v2 == "PIG" || r.v2 == "PEEL") ? "FALLBACK" : "OPEN";
        r.keep.clear();
        log(r, "fallback");
      });
    };
    std::vector<size_t> i10, i11;
    for (size_t i = 0; i < rows.size(); ++i) (rows[i].depth == 10 ? i10 : i11).push_back(i);
    { std::mt19937_64 rs(seed ^ 0x5EEDull); std::shuffle(i10.begin(), i10.end(), rs); std::shuffle(i11.begin(), i11.end(), rs); }
    auto gather_all = [&](const std::vector<size_t>& idx, int L, int K, const TabO& Tb) {
      par_for(th, idx.size(), [&](int t, u64 q) {
        Res& r = rows[idx[q]];
        const EnhancedState x0 = X.p.index->representative(r.id);
        W[t]->nd.clear();
        std::vector<u32> R;
        u64 nh = 0;
        const double c0 = now();
        W[t]->gather(x0, r.depth, L, false, K, Tb, R, true, nh, nullptr);
        r.gms = 1000 * (now() - c0);
        r.Rg = u32(R.size());
      });
    };
    auto gsum = [&](const std::vector<size_t>& idx, u64 layer) {
      std::vector<double> g; std::vector<u32> rr; u64 pig = 0; double m = 0;
      for (size_t i : idx) { g.push_back(rows[i].gms); rr.push_back(rows[i].Rg); pig += rows[i].Rg < 1024; m += rows[i].gms; }
      std::sort(g.begin(), g.end()); std::sort(rr.begin(), rr.end());
      m /= idx.size();
      std::ostringstream o;
      o << "{\"rows\":" << idx.size() << ",\"PIG\":" << pig << ",\"R_min\":" << rr.front() << ",\"R_median\":" << rr[rr.size() / 2]
        << ",\"R_max\":" << rr.back() << ",\"gather_ms_mean\":" << m << ",\"gather_ms_p90\":" << g[g.size() * 9 / 10]
        << ",\"projected_cpu_h_lower_bound_gather_only\":" << m / 1000 * double(layer) / 3600 << "}";
      return o.str();
    };
    std::string g10s, g11s;
    double tb[3] = {T.build_s, 0, 0};
    double ph[4] = {};
    // phase 1: U5^(6): depth-10 primary
    gather_all(i10, 5, 128, T);
    g10s = gsum(i10, kObtm[10]);
    { const double t0 = now(); primary(i10, 5, 128, T); ph[0] = now() - t0; }
    T.U.clear(); T.U.shrink_to_fit();
    // phase 2: U5^(5): depth-10 fallback 11+5, depth-11 primary 11+5
    TabO T5;
    build_tab(X, sg, root, 5, T5, th, js);
    tb[1] = T5.build_s;
    {
      const double t0 = now();
      std::vector<size_t> f10;
      for (size_t i : i10) if (rows[i].final_ == "OPEN") f10.push_back(i);
      fallback(f10, 6, 256, T5);
      ph[1] = now() - t0;
      gather_all(i11, 6, 256, T5);
      g11s = gsum(i11, kObtm[11]);
      const double t1 = now();
      primary(i11, 6, 256, T5);
      ph[2] = now() - t1;
    }
    T5.U.clear(); T5.U.shrink_to_fit();
    // phase 3: U5^(4) only if depth-11 rows remain
    std::vector<size_t> f11;
    for (size_t i : i11) if (rows[i].final_ == "OPEN") f11.push_back(i);
    if (!f11.empty()) {
      TabO T4;
      build_tab(X, sg, root, 4, T4, th, js);
      tb[2] = T4.build_s;
      const double t0 = now();
      fallback(f11, 7, 256, T4);
      ph[3] = now() - t0;
    }
    // audit dumps: up to naudit random primary-stage PEEL rows
    std::vector<size_t> pe;
    for (size_t i = 0; i < rows.size(); ++i) if (rows[i].v1 == "PEEL") pe.push_back(i);
    std::mt19937_64 ra(seed ^ 0xA0D17ull);
    for (size_t i = 0; i < pe.size() && int(i) < naudit; ++i) std::swap(pe[i], pe[i + ra() % (pe.size() - i)]);
    if (int(pe.size()) > naudit) pe.resize(naudit);
    std::ofstream al(auditdir + "/audit.tsv");
    al << "# id\tdepth\tparity\tR_before_peel\tdump\tmaskdir\n";
    u64 badb = 0;
    for (size_t i : pe) {
      const Res& r = rows[i];
      const int g = r.depth == 10 ? 6 : 5;
      const std::string dp = auditdir + "/" + std::to_string(r.id) + ".sig";
      std::vector<std::array<uint8_t, 26>> recs;
      for (const HitO& h : r.used) {
        std::vector<Sig> s;
        u64 w = 0;
        sigs_o(X, X.rep4[h.slot], 5, s, w);
        for (const Sig& q : s) {
          std::array<uint8_t, 26> rc;
          rc[0] = uint8_t(kCodes[q.ci]);
          for (int j = 0; j < 24; ++j) rc[2 + j] = h.psi[q.phi[j]];
          rc[1] = uint8_t(r.parity ^ parity24(&rc[2]));
          badb += rc[1] != 0;
          recs.push_back(rc);
        }
      }
      std::ofstream f(dp, std::ios::binary);
      f.write("G4SIGS01", 8);
      const u64 dn = r.id;
      const uint32_t pp = r.parity, nn = uint32_t(recs.size());
      f.write((const char*)&dn, 8); f.write((const char*)&pp, 4); f.write((const char*)&nn, 4);
      for (auto& rc : recs) f.write((const char*)rc.data(), 26);
      al << r.id << "\t" << r.depth << "\t" << int(r.parity) << "\t" << r.R1 << "\t" << dp << "\t" << root << "/d" << g << "\n";
    }
    // summary
    auto summar = [&](const std::vector<size_t>& idx, int D, u64 layer) {
      u64 pig = 0, peel = 0, fb = 0, open = 0, ne1 = 0, to1 = 0, nr = 0, fbnr = 0;
      std::vector<double> c, g, p;
      for (size_t i : idx) {
        const Res& r = rows[i];
        if (r.final_ == "NOT_RUN") { ++nr; continue; }
        fbnr += r.v2 == "NOT_RUN";
        pig += r.final_ == "PIG"; peel += r.final_ == "PEEL"; fb += r.final_ == "FALLBACK"; open += r.final_ == "OPEN";
        ne1 += r.v1 == "CORE_NONEMPTY"; to1 += r.v1 == "TIMEOUT";
        c.push_back(1000 * (r.gather1 + r.peel1 + r.gather2 + r.peel2));
        g.push_back(1000 * (r.gather1 + r.gather2));
        p.push_back(1000 * (r.peel1 + r.peel2));
      }
      auto st = [](std::vector<double> v) {
        std::sort(v.begin(), v.end());
        double m = 0; for (double x : v) m += x;
        std::ostringstream o;
        o << "{\"mean\":" << m / v.size() << ",\"median\":" << v[v.size() / 2] << ",\"p90\":" << v[v.size() * 9 / 10] << ",\"max\":" << v.back() << "}";
        return o.str();
      };
      double mean = 0; for (double x : c) mean += x; mean /= c.size();
      const double cpuh = mean / 1000 * double(layer) / 3600;
      std::ostringstream o;
      o << "{\"depth\":" << D << ",\"layer\":" << layer << ",\"rows\":" << idx.size() << ",\"PIG\":" << pig << ",\"PEEL\":" << peel
        << ",\"FALLBACK\":" << fb << ",\"OPEN\":" << open << ",\"NOT_RUN\":" << nr << ",\"fallback_NOT_RUN\":" << fbnr << ",\"primary_CORE_NONEMPTY\":" << ne1 << ",\"primary_TIMEOUT\":" << to1
        << ",\"cpu_ms\":" << st(c) << ",\"gather_ms\":" << st(g) << ",\"peel_ms\":" << st(p) << ",\"projected_cpu_h\":" << cpuh << "}";
      return std::make_pair(o.str(), cpuh);
    };
    const auto s10 = summar(i10, 10, kObtm[10]), s11 = summar(i11, 11, kObtm[11]);
    const double tot = s10.second + s11.second;
    js << ",\"rows_seed\":" << seed << ",\"phase_deadline_s\":" << (dl > 1e29 ? -1.0 : dl) << ",\"cost_measure\":\"row wall time (single-threaded row work, 10 rows on 10 cores)\",\"t_peel_s\":" << tpeel << ",\"kmax\":{\"10+6\":128,\"11+5\":256,\"12+4\":256}"
       << ",\"table_build_wall_s\":{\"g6\":" << tb[0] << ",\"g5\":" << tb[1] << ",\"g4\":" << tb[2] << "}"
       << ",\"phase_wall_s\":{\"d10_primary\":" << ph[0] << ",\"d10_fallback\":" << ph[1] << ",\"d11_primary\":" << ph[2] << ",\"d11_fallback\":" << ph[3] << "}"
       << ",\"row_order\":\"seeded shuffle (seed ^ 0x5EED)\",\"gather_pass_depth10\":" << g10s << ",\"gather_pass_depth11\":" << g11s
       << ",\"depth10\":" << s10.first << ",\"depth11\":" << s11.first << ",\"projected_cpu_h_total\":" << tot
       << ",\"projected_wall_days_10core\":" << tot / 10 / 24 << ",\"projected_wall_h_64core\":" << tot / 64
       << ",\"audit\":{\"rows\":" << pe.size() << ",\"list\":\"" << auditdir << "/audit.tsv\",\"nonzero_record_bits\":" << badb << "}"
       << ",\"wall_s\":" << now() - T0 << ",\"status\":\"DONE\"}";
    std::ofstream(argv[12]) << js.str() << "\n";
    std::cout << js.str() << "\n";
    return 0;
  } catch (const std::exception& e) {
    std::cerr << "FATAL " << e.what() << "\n";
    return 1;
  }
}
