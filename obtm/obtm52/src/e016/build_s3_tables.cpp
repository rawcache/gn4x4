// E016-0: 16-symmetry Edge3 tables for the BT stage-3 search, plus an s3_core (src/e010) cross-check of the geom.py
// moves, symmetries and coordinate actions.
//   build_s3_tables <geomdir> <outdir> <threads> <n_phys_states> <out.json>
// Writes <outdir>/{meta.txt, cls.u32, csym.u8, rep.u32, stab.u16, trans.u32, edist.u8}.
#include <algorithm>
#include <atomic>
#include <chrono>
#include <map>
#include <random>
#include <thread>
#include <unordered_map>

#include "../e010/s3_core.hpp"
#include "s3bt.hpp"
// explicit standard headers (E035: no reliance on transitive includes; Linux GCC / Clang)
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <string>
#include <vector>

using namespace s3bt;
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
template <class F> static void par(int T, F f) {
  std::vector<std::thread> th; for (int t = 0; t < T; t++) th.emplace_back(f, t); for (auto& x : th) x.join();
}
static void write_bin(const std::string& f, const void* p, size_t n) {
  FILE* fp = fopen(f.c_str(), "wb");
  if (!fp || fwrite(p, 1, n, fp) != n) throw std::runtime_error("write " + f);
  fclose(fp);
}

int main(int argc, char** argv) {
  if (argc != 6) { fprintf(stderr, "usage: build_s3_tables <geomdir> <outdir> <threads> <n_phys> <out.json>\n"); return 2; }
  std::string gdir = argv[1], odir = argv[2]; int T = atoi(argv[3]); long nphys = atol(argv[4]);
  double t0 = now();
  Geom G; G.load(gdir);
  // ---------------- s3_core cross-check ----------------
  s3::Geo S; S.init_classes(); s3::init_rl(S);
  const char* names[NM] = {"U", "U2", "U'", "F", "F2", "F'", "D", "D2", "D'", "B", "B2", "B'", "R2", "L2", "Uw2", "Rw2",
                           "Fw2", "Dw2", "Lw2", "Bw2", "U2 Uw2", "D2 Dw2", "F2 Fw2", "B2 Bw2", "R2 Rw2", "L2 Lw2",
                           "U2 Uw2 D2 Dw2", "F2 Fw2 B2 Bw2", "R2 Rw2 L2 Lw2"};
  int move_mismatch = 0;
  s3::Perm MV[NM];
  for (int m = 0; m < NM; m++) {
    MV[m] = S.word(names[m]);
    for (int j = 0; j < 96; j++) move_mismatch += MV[m][j] != G.move_perm[m][j];
  }
  // symmetries: s3_core rotations fixing the x axis, and their products with the point inversion
  s3::Perm inv_pt;
  for (int j = 0; j < 96; j++) {
    auto [p, n] = S.slots[j];
    inv_pt[j] = (uint8_t)S.idx.at({{-p[0], -p[1], -p[2]}, {-n[0], -n[1], -n[2]}});
  }
  std::vector<s3::Perm> syms;
  for (int r = 0; r < 24; r++) {
    // R-centre sticker (3,1,1)/(1,0,0) must stay on the x axis
    int j = S.idx.at({{3, 1, 1}, {1, 0, 0}}), dst = -1;
    for (int k = 0; k < 96; k++) if (S.rot[r][k] == j) dst = k;
    if (std::abs(S.slots[dst].second[0]) == 1) { syms.push_back(S.rot[r]); syms.push_back(s3::mul(S.rot[r], inv_pt)); }
  }
  int sym_found = 0;
  int geom_to_core[NSYM];
  for (int s = 0; s < NSYM; s++) {
    geom_to_core[s] = -1;
    for (size_t k = 0; k < syms.size(); k++) {
      bool eq = true; for (int j = 0; j < 96; j++) eq &= syms[k][j] == G.sym_perm[s][j];
      if (eq) { geom_to_core[s] = (int)k; sym_found++; }
    }
  }
  // edge index map s3_core -> geom (by edge coordinates)
  int core2geom[12];
  for (int w = 0; w < 24; w++) {
    s3::V3 e = S.wpos[w]; for (int a = 0; a < 3; a++) if (std::abs(e[a]) == 1) e[a] = 0;
    for (int g = 0; g < 12; g++) if (G.edges[g][0] == e[0] && G.edges[g][1] == e[1] && G.edges[g][2] == e[2]) core2geom[S.wedge[w]] = g;
  }
  std::unordered_map<uint32_t, int> c3idx;
  for (int c = 0; c < NC; c++) c3idx[(uint32_t)(G.c3[c][0] << 17 | G.c3[c][1] << 9 | G.c3[c][2] << 1 | G.c3[c][3])] = c;
  auto coord = [&](const s3::Perm& X, P12& pi, int& c) -> bool {
    s3::Coord x; s3::Cubie cb = s3::cubie(S, X);
    if (!s3::e3_coord_any(S, cb, x, S.rl_ok)) return false;
    for (int e = 0; e < 12; e++) pi[core2geom[e]] = (uint8_t)core2geom[x.pi[e]];
    uint8_t ud = x.m[1], fb = x.m[2], rl = x.m[0];
    int a = !(ud & 1), b = !(fb & 1);
    if (a) ud ^= 0xFF; if (b) fb ^= 0xFF; if (a ^ b) rl ^= 0xFF;
    auto it = c3idx.find((uint32_t)(ud << 17 | fb << 9 | rl << 1 | x.bit));
    if (it == c3idx.end()) return false;
    c = it->second; return true;
  };
  std::atomic<long> phys_sym_bad{0}, phys_move_bad{0}, phys_n{0}, phys_out{0};
  par(T, [&](int t) {
    std::mt19937_64 rng(1000 + t);
    long bs = 0, bm = 0, out = 0;
    for (long i = t; i < nphys; i += T) {
      s3::Perm X = s3::ident();
      for (int k = 0; k < 60; k++) X = s3::mul(X, MV[rng() % NM]);
      P12 pi; int c;
      if (!coord(X, pi, c)) { out++; continue; }
      for (int s = 0; s < NSYM; s++) {
        const s3::Perm& sg = syms[geom_to_core[s]];
        s3::Perm Y = s3::mul(s3::mul(s3::inv(sg), X), sg);
        P12 p2; int c2;
        if (!coord(Y, p2, c2) || p2 != G.sym(pi, s) || c2 != G.cs(s, c)) bs++;
      }
      for (int k = 0; k < 4; k++) {
        int m = (int)(rng() % NM);
        P12 p2; int c2;
        if (!coord(s3::mul(X, MV[m]), p2, c2) || p2 != G.move(pi, m) || c2 != G.cm(m, c)) bm++;
      }
    }
    phys_sym_bad += bs; phys_move_bad += bm; phys_out += out;
  });
  phys_n = nphys;
  double t_cross = now() - t0;
  fprintf(stderr, "cross-check: move_mismatch=%d sym_found=%d phys sym_bad=%ld move_bad=%ld out=%ld (%.1fs)\n", move_mismatch,
          sym_found, phys_sym_bad.load(), phys_move_bad.load(), phys_out.load(), t_cross);
  bool cross_ok = move_mismatch == 0 && sym_found == 16 && phys_sym_bad == 0 && phys_move_bad == 0 && phys_out == 0;
  if (!cross_ok) { fprintf(stderr, "CROSS-CHECK FAILED\n"); return 1; }
  // ---------------- Edge3 classes ----------------
  double t1 = now();
  std::vector<uint32_t> cls(NRAW, 0xFFFFFFFFu);
  std::vector<uint8_t> csym(NRAW, 0xFF);
  std::vector<uint32_t> rep;
  std::vector<uint16_t> stab;
  for (uint32_t i = 0; i < NRAW; i++) {
    if (cls[i] != 0xFFFFFFFFu) continue;
    uint32_t id = (uint32_t)rep.size();
    P12 p = eperm(i);
    uint16_t st = 0;
    for (int s = 0; s < NSYM; s++) {
      uint32_t j = eidx(G.sym(p, s));
      if (j < i) { fprintf(stderr, "orbit image below its first element\n"); return 1; }
      if (cls[j] == 0xFFFFFFFFu) { cls[j] = id; csym[j] = (uint8_t)s; }
      else if (cls[j] != id) { fprintf(stderr, "orbit overlap\n"); return 1; }
      if (j == i) st |= (uint16_t)(1u << s);
    }
    rep.push_back(i); stab.push_back(st);
  }
  uint32_t ncls = (uint32_t)rep.size();
  long sdist[17] = {}; long double rawsum = 0;
  for (uint32_t k = 0; k < ncls; k++) { int z = __builtin_popcount(stab[k]); sdist[z]++; rawsum += 16.0L / z; }
  double t_cls = now() - t1;
  fprintf(stderr, "classes=%u stab 1/2/4/8/16 = %ld/%ld/%ld/%ld/%ld (%.1fs)\n", ncls, sdist[1], sdist[2], sdist[4], sdist[8],
          sdist[16], t_cls);
  // ---------------- transitions ----------------
  double t2 = now();
  std::vector<uint32_t> trans((size_t)ncls * NM);
  std::atomic<long> tr_bad{0}, eq_bad{0};
  par(T, [&](int t) {
    std::mt19937_64 rng(77 + t); long bad = 0;
    for (uint32_t k = t; k < ncls; k += T) {
      P12 p = eperm(rep[k]);
      for (int m = 0; m < NM; m++) {
        uint32_t j = eidx(G.move(p, m));
        uint32_t d = cls[j]; int s1 = csym[j];
        trans[(size_t)k * NM + m] = d << 4 | (uint32_t)s1;
        // equivariance through a random other representative: S_t(rep).conj[t][m] = S_{s1*t}(rep_dst)
        int tt = (int)(rng() % NSYM);
        P12 q = G.move(G.sym(p, tt), G.conj[tt][m]);
        if (cls[eidx(q)] != d || q != G.sym(eperm(rep[d]), G.sym_mul[s1][tt]) || G.sym(eperm(rep[d]), s1) != G.move(p, m)) bad++;
      }
    }
    tr_bad += bad;
  });
  // 1,000,000 random raw (edge, move, sym) equivariance triples
  par(T, [&](int t) {
    std::mt19937_64 rng(555 + t); long bad = 0;
    for (int i = t; i < 1000000; i += T) {
      P12 p = eperm((uint32_t)(rng() % NRAW)); int m = (int)(rng() % NM), s = (int)(rng() % NSYM);
      if (G.sym(G.move(p, m), s) != G.move(G.sym(p, s), G.conj[s][m])) bad++;
      if (G.move(G.move(p, m), G.move_inv[m]) != p) bad++;
    }
    eq_bad += bad;
  });
  double t_tr = now() - t2;
  fprintf(stderr, "transitions: class-level violations=%ld raw-triple violations=%ld (%.1fs)\n", tr_bad.load(), eq_bad.load(), t_tr);
  // ---------------- Edge3_BT class distance ----------------
  std::vector<uint8_t> edist(ncls, 255);
  uint32_t c0 = cls[eidx(P12{0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11})];
  edist[c0] = 0;
  std::vector<long> eh{1};
  for (int d = 0;; d++) {
    std::atomic<long> cnt{0};
    par(T, [&](int t) {
      long n = 0;
      for (uint32_t k = t; k < ncls; k += T) if (edist[k] == 255) {
        for (int m = 0; m < NM; m++) if (edist[trans[(size_t)k * NM + m] >> 4] == d) { edist[k] = (uint8_t)(d + 101); n++; break; }
      }
      cnt += n;
    });
    for (auto& v : edist) if (v == d + 101) v = (uint8_t)(d + 1);
    if (!cnt) break;
    eh.push_back(cnt);
  }
  long eraw_by_depth[32] = {};
  for (uint32_t k = 0; k < ncls; k++) eraw_by_depth[edist[k]] += 16 / __builtin_popcount(stab[k]);
  // ---------------- write ----------------
  std::string md = "mkdir -p '" + odir + "'"; if (system(md.c_str())) return 1;
  { FILE* fp = fopen((odir + "/meta.txt").c_str(), "w"); fprintf(fp, "%u\n", ncls); fclose(fp); }
  write_bin(odir + "/cls.u32", cls.data(), cls.size() * 4);
  write_bin(odir + "/csym.u8", csym.data(), csym.size());
  write_bin(odir + "/rep.u32", rep.data(), rep.size() * 4);
  write_bin(odir + "/stab.u16", stab.data(), stab.size() * 2);
  write_bin(odir + "/trans.u32", trans.data(), trans.size() * 4);
  write_bin(odir + "/edist.u8", edist.data(), edist.size());
  bool ok = ncls == 14999140u && sdist[1] == 14939278 && sdist[2] == 58290 && sdist[4] == 1450 && sdist[8] == 110 &&
            sdist[16] == 12 && tr_bad == 0 && eq_bad == 0 && (long long)rawsum == 239500800LL;
  FILE* jf = fopen(argv[5], "w");
  fprintf(jf, "{\n \"s3_core_cross_check\": {\"move_perm_mismatches\": %d, \"geom_syms_found_in_s3_core\": %d, "
              "\"physical_states\": %ld, \"physical_sym_checks\": %ld, \"physical_sym_violations\": %ld, "
              "\"physical_move_checks\": %ld, \"physical_move_violations\": %ld, \"states_outside_E3\": %ld},\n",
          move_mismatch, sym_found, nphys, nphys * 16, phys_sym_bad.load(), nphys * 4, phys_move_bad.load(), phys_out.load());
  fprintf(jf, " \"edge3_raw\": %u,\n \"edge3_classes\": %u,\n \"stabilizer_size_distribution\": {\"1\": %ld, \"2\": %ld, \"4\": %ld, "
              "\"8\": %ld, \"16\": %ld},\n \"raw_sum_16_over_stab\": %.0Lf,\n \"raw_sum_times_center3\": %.0Lf,\n",
          NRAW, ncls, sdist[1], sdist[2], sdist[4], sdist[8], sdist[16], rawsum, rawsum * NC);
  fprintf(jf, " \"class_transition_checks\": %ld,\n \"class_transition_violations\": %ld,\n \"raw_triple_checks\": 2000000,\n"
              " \"raw_triple_violations\": %ld,\n",
          (long)ncls * NM, tr_bad.load(), eq_bad.load());
  fprintf(jf, " \"edge3_bt_class_depth_hist\": [");
  for (size_t i = 0; i < eh.size(); i++) fprintf(jf, "%s%ld", i ? ", " : "", eh[i]);
  fprintf(jf, "],\n \"edge3_bt_raw_depth_hist\": [");
  for (size_t i = 0; i < eh.size(); i++) fprintf(jf, "%s%ld", i ? ", " : "", eraw_by_depth[i]);
  fprintf(jf, "],\n \"seconds\": {\"cross_check\": %.1f, \"classes\": %.1f, \"transitions\": %.1f, \"total\": %.1f},\n",
          t_cross, t_cls, t_tr, now() - t0);
  fprintf(jf, " \"status\": \"%s\"\n}\n", ok ? "PASS" : "FAIL");
  fclose(jf);
  fprintf(stderr, "status %s\n", ok ? "PASS" : "FAIL");
  return ok ? 0 : 1;
}
