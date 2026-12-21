// E032-B2 b16_xmap: exact set equality of the OBTM stage-3 depth-16 cells of two independent BFS programs that use
// different coordinates:
//   E019  build/e019/obtm_s3_bfs (src/e016 lineage, geom.py tables artifacts/E016/geom): cells (e, c) written as sorted
//         uint64 keys e << 15 | c to artifacts/E019/obtm_b16_cells.bin; e = E016 Edge3 class (rep = smallest Edge3 index
//         of the orbit, artifacts/E032/s3tab/rep.u32 rebuilt by build/e016/build_s3_tables), c = geom Center3 index;
//   E032  build/e032/indep_s3_obtm_bfs (E017 coordinates, artifacts/E017/s3coord from cube3d): cells r * 29400 + y,
//         r = E017 class (rep = minimum even-permutation rank of the orbit), y = E017 Center3 index.
// The bridge Phi between the coordinates is FITTED and then VERIFIED EXHAUSTIVELY (no sampling):
//   * edges: Phi(pi) = alpha o pi^(e) o alpha^-1 (e = +1 or -1, both forms tried), alpha a permutation of the 12 edge
//     labels with  alpha o dst_hi[m] o alpha^-1 = A_m  and  alpha o src_lo[m] o alpha^-1 = B_m  (e = +1; for e = -1 the
//     roles of src/dst and inverses as derived below) for all 20 OBTM H3 moves m = 0..19 (geom and E017 use the same
//     move order U U2 U' F F2 F' D D2 D' B B2 B' R2 L2 Uw2 Rw2 Fw2 Dw2 Lw2 Bw2, checked by name on the E017 side).  Since
//     geom moves act as pi -> dst o pi o src and E017 moves as psi -> A o psi o B, these identities are equivalent to
//     Phi(pi . m) = Phi(pi) . m for EVERY even pi (A_12 has trivial centraliser), and Phi(id) = id;
//   * centres: gamma: geom Center3 -> E017 Center3 by BFS from solved -> solved along the 20 moves, then checked on all
//     29,400 x 20 edges (gamma(cm(m, c)) = mv[m][gamma(c)]) and for bijectivity;
//   * symmetries: for every geom symmetry s an E017 symmetry s' with the same inversion flag, mu_s' o alpha =
//     alpha o shinv_s (equivalent to Phi(S_s(pi)) = T_s'(Phi(pi)) for every pi) and gamma(cs(s, c)) = sy[s'][gamma(c)]
//     for all c; s -> s' must be a bijection.
// Hence Phi x gamma is a bijection of raw stage-3 states that commutes with the 20 moves, fixes solved and carries
// symmetry orbits to symmetry orbits: it preserves the stage-3 distance and maps E016 classes onto E017 classes.
// Cell map: (e, c) -> raw (eperm(rep[e]), c) -> (psi, y') = (Phi, gamma) -> E017 class r and S with T_S(rep_r) = psi ->
// cell r * 29400 + sy[S^-1][y'] (the raw state T_S^-1 of the image, a member of the same orbit).  Distinct E019 cells map
// to distinct E017 cells (fixed S per class, gamma and sy bijective; distinct E016 orbits map to distinct E017 orbits),
// both cell sets have one cell per (class, Center3) member of B16, so equality of the sorted image with the independent
// dump is exactly set equality of B16 in E017 coordinates.  Per-class consistency (one E017 class per E016 class,
// equal stabiliser sizes) is also checked.
// Usage: b16_xmap <geomdir> <s3tab> <s3coord> <e019_b16.bin> <indep_b16.u64> <threads> <out.json>
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cinttypes>
#include <cstring>
#include <fstream>
#include <map>
#include <set>
#include <sstream>
#include <thread>

#include "../e016/s3bt.hpp"
// explicit standard headers (E035: no reliance on transitive includes; Linux GCC / Clang)
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <string>
#include <vector>

namespace {
using u64 = uint64_t;
using u32 = uint32_t;
constexpr int NU = 20, NME = 29, NS = 16;
constexpr u32 NPERM = 239500800u, C3 = 29400;
[[noreturn]] void die(const std::string& m) { fprintf(stderr, "FATAL: %s\n", m.c_str()); exit(3); }
double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
int NT = 4;
template <class F> void par_for(u64 n, u64 chunk, F&& f) {
  std::atomic<u64> next{0};
  std::vector<std::thread> th;
  for (int t = 0; t < NT; t++)
    th.emplace_back([&, t] { for (;;) { u64 b = next.fetch_add(chunk); if (b >= n) break; f(b, std::min(n, b + chunk), t); } });
  for (auto& x : th) x.join();
}

// ------------------------------------------------------------------ E017 side (own parser of artifacts/E017/s3coord)
using Perm = std::array<uint8_t, 12>;
struct E17 {
  uint8_t A[NME][12], B[NME][12];
  std::string mname[NME];
  uint8_t mu[NS][12], muinv[NS][12];
  int invflag[NS], sinv[NS];
  u32 c0 = 0;
  std::vector<uint16_t> mv, sy;
} T17;
void load17(const std::string& dir) {
  std::ifstream f(dir + "/s3coord.txt");
  if (!f) die("open s3coord.txt");
  std::string line, tok;
  auto sect = [&](const char* want, int& n) {
    while (std::getline(f, line)) {
      if (line.empty() || line[0] == '#') continue;
      std::istringstream is(line);
      is >> tok >> n;
      if (tok != want) die(std::string("section ") + want);
      return;
    }
    die("eof");
  };
  int n, x;
  sect("MOVES", n);
  if (n != NME) die("MOVES");
  for (int k = 0; k < NME; k++) {
    int idx, minv;
    std::string blk;
    f >> idx >> T17.mname[k] >> blk >> minv;
    for (int i = 0; i < 12; i++) { f >> x; T17.A[k][i] = x; }
    for (int i = 0; i < 12; i++) { f >> x; T17.B[k][i] = x; }
  }
  std::getline(f, line);
  sect("SYMS", n);
  for (int s = 0; s < NS; s++) {
    int idx, k48, det;
    f >> idx >> k48 >> det >> T17.invflag[s] >> T17.sinv[s];
    for (int i = 0; i < 12; i++) { f >> x; T17.mu[s][i] = x; }
    for (int i = 0; i < 12; i++) T17.muinv[s][T17.mu[s][i]] = i;
  }
  std::getline(f, line);
  sect("SYMCOMP", n);
  for (int a = 0; a < NS * NS; a++) f >> x;
  std::getline(f, line);
  sect("CONJ", n);
  for (int a = 0; a < NS * NME; a++) f >> x;
  std::getline(f, line);
  sect("CENTER3", n);
  { std::istringstream is(line); is >> tok >> n >> T17.c0; }
  auto rd = [&](const std::string& nm, std::vector<uint16_t>& v, size_t cnt) {
    v.resize(cnt);
    FILE* g = fopen((dir + "/" + nm).c_str(), "rb");
    if (!g || fread(v.data(), 2, cnt, g) != cnt) die("read " + nm);
    fclose(g);
  };
  rd("c3_move.u16", T17.mv, size_t(NME) * C3);
  rd("c3_sym.u16", T17.sy, size_t(NS) * C3);
}
const u32 FE[10] = {19958400u, 1814400u, 181440u, 20160u, 2520u, 360u, 60u, 12u, 3u, 1u};
inline u32 rank_even(const Perm& p) {
  u32 seen = 0, r = 0;
  for (int i = 0; i < 10; i++) { u32 v = p[i]; r += (v - __builtin_popcount(seen & ((1u << v) - 1))) * FE[i]; seen |= 1u << v; }
  return r;
}
inline void unrank_even(u32 r, Perm& p) {
  u32 unused = 0xFFF, par = 0;
  for (int i = 0; i < 10; i++) {
    u32 d = r / FE[i]; r -= d * FE[i]; par += d;
    u32 m = unused; for (u32 k = 0; k < d; k++) m &= m - 1;
    u32 v = __builtin_ctz(m); p[i] = v; unused &= ~(1u << v);
  }
  u32 a = __builtin_ctz(unused); unused &= unused - 1; u32 b = __builtin_ctz(unused);
  if (par & 1) { p[10] = b; p[11] = a; } else { p[10] = a; p[11] = b; }
}
inline Perm sym17(int s, const Perm& p) {
  Perm src = p, q;
  if (T17.invflag[s]) for (int i = 0; i < 12; i++) src[p[i]] = i;
  for (int i = 0; i < 12; i++) q[i] = T17.mu[s][src[T17.muinv[s][i]]];
  return q;
}
std::vector<u32> cls_of, rep17;
std::vector<uint16_t> stab17;
void classes17() {
  cls_of.assign(NPERM, 0xFFFFFFFFu);
  Perm p;
  for (u32 r = 0; r < NPERM; r++) {
    if (cls_of[r] != 0xFFFFFFFFu) continue;
    const u32 id = rep17.size();
    unrank_even(r, p);
    uint16_t st = 0;
    for (int s = 0; s < NS; s++) {
      const u32 q = rank_even(sym17(s, p));
      if (q < r) die("E017 rep is not the orbit minimum");
      if (q == r) st |= 1 << s;
      if (cls_of[q] == 0xFFFFFFFFu) cls_of[q] = id | u32(s) << 24;
    }
    rep17.push_back(r);
    stab17.push_back(st);
  }
}

// ------------------------------------------------------------------ fitting alpha
using s3bt::Geom;
using s3bt::P12;
Geom G;
// generators as permutations of 12 points: geom side g[k], E017 side h[k]; find all alpha with alpha o g = h o alpha
std::vector<Perm> fit(const std::vector<Perm>& g, const std::vector<Perm>& h) {
  std::vector<Perm> sols;
  int a[12];
  for (int i = 0; i < 12; i++) a[i] = -1;
  std::function<void()> rec = [&]() {
    int x = -1;
    for (int i = 0; i < 12; i++) if (a[i] < 0) { x = i; break; }
    if (x < 0) { Perm r; for (int i = 0; i < 12; i++) r[i] = a[i]; sols.push_back(r); return; }
    for (int v = 0; v < 12; v++) {
      bool used = false;
      for (int i = 0; i < 12; i++) used |= a[i] == v;
      if (used) continue;
      int save[12];
      std::memcpy(save, a, sizeof a);
      a[x] = v;
      bool ok = true, changed = true;
      while (ok && changed) {  // propagate alpha(g(y)) = h(alpha(y))
        changed = false;
        for (size_t k = 0; k < g.size() && ok; k++)
          for (int y = 0; y < 12 && ok; y++) {
            if (a[y] < 0) continue;
            const int gy = g[k][y], want = h[k][a[y]];
            if (a[gy] < 0) {
              for (int i = 0; i < 12; i++) if (a[i] == want) ok = false;
              if (ok) { a[gy] = want; changed = true; }
            } else if (a[gy] != want) ok = false;
          }
      }
      if (ok) rec();
      std::memcpy(a, save, sizeof a);
    }
  };
  rec();
  return sols;
}
Perm inv(const Perm& p) { Perm q; for (int i = 0; i < 12; i++) q[p[i]] = i; return q; }
Perm compose(const Perm& a, const Perm& b) { Perm r; for (int i = 0; i < 12; i++) r[i] = a[b[i]]; return r; }  // a o b
}  // namespace

int main(int argc, char** argv) {
  if (argc != 8 && argc != 9) { fprintf(stderr, "usage: b16_xmap <geomdir> <s3tab> <s3coord> <e019_b16.bin> <indep_b16.u64> <threads> <out.json> [mapped_dump.u64 (dev only)]\n"); return 2; }
  const double t0 = now();
  NT = atoi(argv[6]);
  G.load(argv[1]);
  s3bt::Cls K;
  K.load(argv[2], false);
  load17(argv[3]);
  std::ostringstream js;
  bool ok = true;
  auto chk = [&](const char* k, bool v) { js << ",\"" << k << "\":" << (v ? "true" : "false"); ok &= v; if (!v) fprintf(stderr, "CHECK FAILED %s\n", k); };
  js << "{\"tool\":\"b16_xmap (src/e032/b16_xmap.cpp)\"";
  const char* want[NU] = {"U", "U2", "U'", "F", "F2", "F'", "D", "D2", "D'", "B", "B2", "B'", "R2", "L2", "Uw2", "Rw2", "Fw2", "Dw2", "Lw2", "Bw2"};
  bool names = true;
  for (int m = 0; m < NU; m++) names &= T17.mname[m] == want[m];
  chk("e017_move_names_0_19", names);
  // ---- edges: both forms
  std::vector<Perm> gd, gs, hA, hB;
  for (int m = 0; m < NU; m++) {
    Perm d, s, a, b;
    for (int i = 0; i < 12; i++) { d[i] = G.dst_hi[m][i]; s[i] = G.src_lo[m][i]; a[i] = T17.A[m][i]; b[i] = T17.B[m][i]; }
    gd.push_back(d); gs.push_back(s); hA.push_back(a); hB.push_back(b);
  }
  // form +1: alpha d alpha^-1 = A, alpha s alpha^-1 = B  (generators d and s jointly)
  std::vector<Perm> g1 = gd, h1 = hA;
  g1.insert(g1.end(), gs.begin(), gs.end());
  h1.insert(h1.end(), hB.begin(), hB.end());
  // form -1: Phi(pi) = alpha pi^-1 alpha^-1; Phi(d pi s) = alpha s^-1 pi^-1 d^-1 alpha^-1 = A Phi(pi) B
  //          <=> alpha s^-1 alpha^-1 = A, alpha d^-1 alpha^-1 = B
  std::vector<Perm> g2, h2 = hA;
  for (auto& s : gs) g2.push_back(inv(s));
  for (auto& d : gd) g2.push_back(inv(d));
  h2.insert(h2.end(), hB.begin(), hB.end());
  auto S1 = fit(g1, h1), S2 = fit(g2, h2);
  js << ",\"alpha_solutions_form_plus\":" << S1.size() << ",\"alpha_solutions_form_minus\":" << S2.size();
  int form = 0;
  Perm alpha{};
  if (!S1.empty()) { form = +1; alpha = S1[0]; } else if (!S2.empty()) { form = -1; alpha = S2[0]; }
  chk("alpha_found", form != 0);
  if (!form) { js << ",\"status\":\"FAIL\"}"; std::ofstream(argv[7]) << js.str() << "\n"; return 1; }
  const Perm ainv = inv(alpha);
  auto Phi = [&](const P12& pi) {
    Perm p;
    for (int i = 0; i < 12; i++) p[i] = pi[i];
    if (form < 0) p = inv(p);
    return compose(compose(alpha, p), ainv);
  };
  // direct exhaustive identity check of the generator relations (redundant with the fit, kept explicit)
  {
    bool rel = true;
    for (size_t k = 0; k < (form > 0 ? g1 : g2).size(); k++) {
      const Perm& g = (form > 0 ? g1 : g2)[k];
      const Perm& h = (form > 0 ? h1 : h2)[k];
      rel &= compose(compose(alpha, g), ainv) == h;
    }
    chk("alpha_conjugates_all_40_generator_actions", rel);
  }
  js << ",\"form\":" << form << ",\"alpha\":[";
  for (int i = 0; i < 12; i++) js << (i ? "," : "") << int(alpha[i]);
  js << "]";
  // ---- centres: BFS solved -> solved
  std::vector<int> gam(C3, -1), used(C3, 0);
  gam[0] = int(T17.c0);
  used[T17.c0] = 1;
  std::vector<int> q{0};
  bool cons = true;
  for (size_t i = 0; i < q.size(); i++) {
    const int c = q[i];
    for (int m = 0; m < NU; m++) {
      const int c2 = G.cm(m, c), y2 = T17.mv[size_t(m) * C3 + gam[c]];
      if (gam[c2] < 0) {
        if (used[y2]) { cons = false; continue; }
        gam[c2] = y2; used[y2] = 1; q.push_back(c2);
      } else if (gam[c2] != y2) cons = false;
    }
  }
  chk("gamma_bfs_consistent", cons);
  chk("gamma_total_bijection", q.size() == C3);
  long edge_bad = 0;
  for (int c = 0; c < int(C3); c++)
    for (int m = 0; m < NU; m++) edge_bad += gam[G.cm(m, c)] != int(T17.mv[size_t(m) * C3 + gam[c]]);
  js << ",\"gamma_edges_checked\":" << long(C3) * NU << ",\"gamma_edge_failures\":" << edge_bad;
  chk("gamma_commutes_with_20_moves", edge_bad == 0);
  // ---- symmetries
  int smap[16];
  bool sym_ok = true;
  std::set<int> img;
  for (int s = 0; s < 16; s++) {
    smap[s] = -1;
    Perm shinv;
    for (int e = 0; e < 12; e++) shinv[e] = G.sym_shinv[s][e];
    const Perm lhs = compose(alpha, shinv);
    for (int s2 = 0; s2 < NS && smap[s] < 0; s2++) {
      if (T17.invflag[s2] != G.sym_swap[s]) continue;
      Perm mu;
      for (int i = 0; i < 12; i++) mu[i] = T17.mu[s2][i];
      if (compose(mu, alpha) != lhs) continue;
      bool cc = true;
      for (int c = 0; c < int(C3) && cc; c++) cc = gam[G.cs(s, c)] == int(T17.sy[size_t(s2) * C3 + gam[c]]);
      if (cc) smap[s] = s2;
    }
    sym_ok &= smap[s] >= 0;
    img.insert(smap[s]);
  }
  chk("symmetries_correspond_16", sym_ok && img.size() == 16 && !img.count(-1));
  js << ",\"sym_map_geom_to_e017\":[";
  for (int s = 0; s < 16; s++) js << (s ? "," : "") << smap[s];
  js << "]";
  // random evaluation cross-check of Phi (moves and symmetries on full permutations; the identities above already imply it)
  {
    u64 st = 0x243F6A8885A308D3ull;
    auto rnd = [&] { st ^= st << 13; st ^= st >> 7; st ^= st << 17; return st; };
    long bad = 0;
    for (int it = 0; it < 200000; it++) {
      P12 p = s3bt::eperm(u32(rnd() % s3bt::NRAW / 2));
      const int m = int(rnd() % NU), s = int(rnd() % 16);
      Perm a = Phi(G.move(p, m)), ph = Phi(p), b;
      for (int i = 0; i < 12; i++) b[i] = T17.A[m][ph[T17.B[m][i]]];
      bad += a != b;
      bad += Phi(G.sym(p, s)) != sym17(smap[s], ph);
    }
    js << ",\"phi_random_eval_failures\":" << bad;
    chk("phi_random_eval", bad == 0);
  }
  // ---- E017 classes
  double tc = now();
  classes17();
  js << ",\"e017_classes\":" << rep17.size() << ",\"e016_classes\":" << K.ncls;
  chk("class_counts_14999140", rep17.size() == 14999140u && K.ncls == 14999140u);
  // E016 reps are orbit minima in ascending order (s3bt convention), stabilisers as recorded
  {
    std::atomic<long> bad{0};
    par_for(K.ncls, 1 << 14, [&](u64 b, u64 e, int) {
      long lb = 0;
      for (u64 k = b; k < e; k++) {
        const P12 p = s3bt::eperm(K.rep[k]);
        uint16_t st = 0;
        for (int s = 0; s < 16; s++) {
          const u32 x = s3bt::eidx(G.sym(p, s));
          if (x < K.rep[k]) lb++;
          if (x == K.rep[k]) st |= 1 << s;
        }
        lb += st != K.stab[k];
        if (k && K.rep[k] <= K.rep[k - 1]) lb++;
      }
      bad += lb;
    });
    chk("e016_reps_are_ascending_orbit_minima", bad == 0);
  }
  js << ",\"classes_wall_s\":" << now() - tc;
  // ---- map the E019 cells
  auto readall = [](const char* fn, std::vector<u64>& v) {
    FILE* fp = fopen(fn, "rb");
    if (!fp) die(std::string("open ") + fn);
    fseek(fp, 0, SEEK_END);
    const long n = ftell(fp);
    fseek(fp, 0, SEEK_SET);
    v.resize(n / 8);
    if (fread(v.data(), 8, v.size(), fp) != v.size()) die("read");
    fclose(fp);
  };
  std::vector<u64> E, I;
  readall(argv[4], E);
  readall(argv[5], I);
  js << ",\"e019_cells\":" << E.size() << ",\"indep_cells\":" << I.size();
  chk("e019_sorted_unique", std::adjacent_find(E.begin(), E.end(), [](u64 a, u64 b) { return a >= b; }) == E.end());
  chk("indep_sorted_unique", std::adjacent_find(I.begin(), I.end(), [](u64 a, u64 b) { return a >= b; }) == I.end());
  std::vector<u64> M(E.size());
  std::vector<u32> cmap(K.ncls, 0xFFFFFFFFu);  // E016 class -> E017 class (consistency)
  std::atomic<long> class_conflict{0}, stab_mismatch{0}, raw016{0}, raw017{0};
  par_for(E.size(), 1 << 16, [&](u64 b, u64 e, int) {
    long cc = 0, sm = 0, w6 = 0, w7 = 0;
    u32 last_e = 0xFFFFFFFFu, r = 0, S = 0;
    for (u64 i = b; i < e; i++) {
      const u32 ec = u32(E[i] >> 15);
      const int c = int(E[i] & 32767);
      if (ec != last_e) {
        const Perm psi = Phi(s3bt::eperm(K.rep[ec]));
        const u32 en = cls_of[rank_even(psi)];
        r = en & 0xFFFFFF;
        S = en >> 24;
        last_e = ec;
        const u32 prev = __atomic_exchange_n(&cmap[ec], r, __ATOMIC_RELAXED);
        if (prev != 0xFFFFFFFFu && prev != r) cc++;
        if (__builtin_popcount(K.stab[ec]) != __builtin_popcount(stab17[r])) sm++;
      }
      const int y = T17.sy[size_t(T17.sinv[S]) * C3 + gam[c]];
      M[i] = u64(r) * C3 + y;
      w6 += 16 / __builtin_popcount(K.stab[ec]);
      w7 += 16 / __builtin_popcount(stab17[r]);
    }
    class_conflict += cc; stab_mismatch += sm; raw016 += w6; raw017 += w7;
  });
  chk("one_e017_class_per_e016_class", class_conflict == 0);
  chk("stabiliser_sizes_equal", stab_mismatch == 0);
  js << ",\"e019_raw_weight\":" << raw016 << ",\"mapped_raw_weight\":" << raw017;
  std::sort(M.begin(), M.end());
  const bool uniq = std::adjacent_find(M.begin(), M.end()) == M.end();
  chk("mapped_cells_distinct", uniq);
  if (argc == 9) {  // development aid only: the E019 cells in E017 coordinates (never used as evidence)
    FILE* fo = fopen(argv[8], "wb");
    if (!fo || fwrite(M.data(), 8, M.size(), fo) != M.size()) die("write dump");
    fclose(fo);
  }
  const bool equal = M == I;
  u64 only_e = 0, only_i = 0;
  std::vector<u64> ex;
  {
    size_t i = 0, j = 0;
    while (i < M.size() || j < I.size()) {
      if (j == I.size() || (i < M.size() && M[i] < I[j])) { only_e++; if (ex.size() < 10) ex.push_back(M[i]); i++; }
      else if (i == M.size() || I[j] < M[i]) { only_i++; if (ex.size() < 10) ex.push_back(I[j]); j++; }
      else { i++; j++; }
    }
  }
  js << ",\"only_in_e019_mapped\":" << only_e << ",\"only_in_indep\":" << only_i << ",\"mismatch_examples\":[";
  for (size_t k = 0; k < ex.size(); k++) js << (k ? "," : "") << ex[k];
  js << "]";
  chk("b16_set_equal", equal && only_e == 0 && only_i == 0 && M.size() == 119610148u);
  chk("b16_raw_1909413996", raw016 == 1909413996L && raw017 == 1909413996L);
  js << ",\"wall_s\":" << now() - t0 << ",\"status\":\"" << (ok ? "PASS" : "FAIL") << "\"}";
  std::ofstream(argv[7]) << js.str() << "\n";
  printf("%s\n", js.str().c_str());
  return ok ? 0 : 1;
}
