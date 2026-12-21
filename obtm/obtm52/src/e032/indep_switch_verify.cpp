// E032-C indep_switch_verify: second, independent implementation of the switch_stream verdicts (SAFE / SWITCH_SAFE /
// UNSAFE_UNDISCHARGED) of src/e023/switch_stream.cpp, written from the specification (scripts/e022_switch_prep.py record
// formats, scripts/e022_switch_audit.py SwitchShift statement), sharing no solver code with switch_stream,
// switch_safegood or fast_safegood.
//
// What is different (by design):
//   * B16 is NOT the E019 cell file and NOT its neighbour mask nbmask.u32: membership is tested against the depth-16
//     cells of the independent E017-coordinate BFS (build/e032/indep_s3_obtm_bfs, artifacts/E032/indep_b16_cells.u64)
//     by canonicalisation in E017 coordinates (rank -> class map -> symmetry -> per-class cell list, exact binary
//     search).  A geom raw stage-3 state (pi, c) enters E017 coordinates through the bridge verified exhaustively by
//     src/e032/b16_xmap.cpp (psi = pi^-1, Center3 by the bijection gamma rebuilt and re-checked here on all 588,000
//     move edges).  Neighbours Y.g are computed by applying the E017 move g (A_g o psi o B_g, mv[g]) - no nbmask.
//   * No Bloom filters, no pre-intersected chunks, no randomised visiting order: every set is an exact sorted array of
//     this file's own key (rank_even(pi) << 15 | c), visited in increasing order.
//   * The failure sets F[code][g] = {Y in B16 with centre code `code` : Y.g in B16} are built by enumerating every raw
//     state of B16 (all 16 symmetric images of every independent cell, de-duplicated per class) and testing Y.g.
//   * The SwitchShift discharge is implemented from the audit statement in its "beta" form: bit_2 = bit_1 ^ kpar_1 ^
//     kpar_2 ^ par(beta), beta(i) = HIGH edge of the Y_1 pair holding src(HIGH_i) (switch_stream uses the "alpha" form;
//     both are computed here and par(alpha) = par(beta) is asserted, psi_1, psi_2 being even); the pairing of Y_2 is
//     obtained by conjugating the full Y_1 pairing involution by the position map, then read on both LOW and HIGH sides.
// Definitions (scan record = mask M of code c, base end code e, words w_1..w_k given as maps Y_1 -> Y_i of the E3 state
// at the end of the base word; flips(w_i) = the H3 half turns that merge into w_i's final syllable):
//   word i FAILS at Y_i  iff  Y_i in B16 and Y_i.g in B16 for every g in flips(w_i);
//   Y_1 is a SURVIVOR    iff  every word fails (Y_1 ranges over the whole end-code slice of E3; a survivor has Y_1 in
//                             F_1 = intersection of F[e][g] over flips(w_1), so only F_1 is enumerated);
//   a survivor is DISCHARGED iff some other legal cut M2 != M1 of the same physical pairing (M1 xor an even, nonempty
//                             set of the 12 pairs, pair 11 fixed, canonical) is in the switch table (Good_<=b(c), depth
//                             >= 1) and its base word's SwitchShifted end state Y_2 escapes: Y_2 not in F[code(Y_2)][g]
//                             for some flip g of M2's base word;
//   SAFE = no survivor; SWITCH_SAFE = >= 1 survivor, all discharged; UNSAFE_UNDISCHARGED = some survivor is not.
// Every mask of the scan file with k_eff >= keff_min (optionally restricted to a list) gets a verdict and a survivor
// count (complete for SAFE / SWITCH_SAFE; for UNDISCHARGED the count up to the first undischarged survivor is NOT
// compared).  Comparison with a reference verdict file (switch_stream .tsv): verdict equal for every mask, survivor
// count equal for SAFE / SWITCH_SAFE.  Reference SWITCH witnesses (.w.tsv) are replayed: Y_1 must be a survivor of its
// mask, M2 = M1 xor pairs(subset), and this file's SwitchShift must give exactly (pi2_index, c3_2) and escape via the
// recorded flip.
// Usage: indep_switch_verify <s3coord> <geomdir> <c3code.txt> <indep_b16.u64> <scan.txt> <switch.txt> <threads>
//                            <keff_min> <mask_list|-> <ref_verdicts.tsv|-> <ref_witness.tsv|-> <out.json> <out.tsv>
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cinttypes>
#include <cstring>
#include <fstream>
#include <map>
#include <mutex>
#include <set>
#include <sstream>
#include <thread>
#include <unordered_map>

#include "../e016/s3bt.hpp"
// explicit standard headers (E035: no reliance on transitive includes; Linux GCC / Clang)
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <iterator>
#include <memory>
#include <string>
#include <utility>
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
using Perm = std::array<uint8_t, 12>;

// ------------------------------------------------------------ E017 coordinates (own parser)
struct E17 {
  uint8_t A[NME][12], B[NME][12];
  std::string mname[NME];
  uint8_t mu[NS][12], muinv[NS][12];
  int invflag[NS], sinv[NS];
  u32 c0 = 0;
  std::vector<uint16_t> mv, sy;
} T;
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
  for (int k = 0; k < NME; k++) {
    int idx, minv;
    std::string blk;
    f >> idx >> T.mname[k] >> blk >> minv;
    for (int i = 0; i < 12; i++) { f >> x; T.A[k][i] = x; }
    for (int i = 0; i < 12; i++) { f >> x; T.B[k][i] = x; }
  }
  std::getline(f, line);
  sect("SYMS", n);
  for (int s = 0; s < NS; s++) {
    int idx, k48, det;
    f >> idx >> k48 >> det >> T.invflag[s] >> T.sinv[s];
    for (int i = 0; i < 12; i++) { f >> x; T.mu[s][i] = x; }
    for (int i = 0; i < 12; i++) T.muinv[s][T.mu[s][i]] = i;
  }
  std::getline(f, line);
  sect("SYMCOMP", n);
  for (int a = 0; a < NS * NS; a++) f >> x;
  std::getline(f, line);
  sect("CONJ", n);
  for (int a = 0; a < NS * NME; a++) f >> x;
  std::getline(f, line);
  sect("CENTER3", n);
  { std::istringstream is(line); is >> tok >> n >> T.c0; }
  auto rd = [&](const std::string& nm, std::vector<uint16_t>& v, size_t cnt) {
    v.resize(cnt);
    FILE* g = fopen((dir + "/" + nm).c_str(), "rb");
    if (!g || fread(v.data(), 2, cnt, g) != cnt) die("read " + nm);
    fclose(g);
  };
  rd("c3_move.u16", T.mv, size_t(NME) * C3);
  rd("c3_sym.u16", T.sy, size_t(NS) * C3);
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
inline Perm inv(const Perm& p) { Perm q; for (int i = 0; i < 12; i++) q[p[i]] = i; return q; }
inline int par12(const Perm& p) { int s = 0; bool v[12] = {}; for (int i = 0; i < 12; i++) if (!v[i]) { int j = i, L = 0; while (!v[j]) { v[j] = true; j = p[j]; L++; } s ^= (L + 1) & 1; } return s; }
inline Perm sym17(int s, const Perm& p) {
  Perm src = p, q;
  if (T.invflag[s]) for (int i = 0; i < 12; i++) src[p[i]] = i;
  for (int i = 0; i < 12; i++) q[i] = T.mu[s][src[T.muinv[s][i]]];
  return q;
}
inline Perm move17(int m, const Perm& p) { Perm q; for (int i = 0; i < 12; i++) q[i] = T.A[m][p[T.B[m][i]]]; return q; }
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
      if (q == r) st |= 1 << s;
      if (cls_of[q] == 0xFFFFFFFFu) cls_of[q] = id | u32(s) << 24;
    }
    rep17.push_back(r);
    stab17.push_back(st);
  }
}
// independent B16 (E017 cells, sorted) with per-class offsets
std::vector<u64> B16;
std::vector<u64> OFF;
inline bool member17(const Perm& psi, u32 y) {
  const u32 en = cls_of[rank_even(psi)], r = en & 0xFFFFFF;
  const u64 id = u64(r) * C3 + T.sy[size_t(T.sinv[en >> 24]) * C3 + y];
  const u64* a = B16.data() + OFF[r];
  const u64* b = B16.data() + OFF[r + 1];
  return std::binary_search(a, b, id);
}

// ------------------------------------------------------------ geom side: Center3 raw bits, codes, bridge gamma
s3bt::Geom G;
std::vector<int> gam, gaminv, CODE;
std::unordered_map<u32, int> KIDX;  // (ud | fb << 8 | rl << 16 | bit << 24) -> geom Center3 index
int codeidx[64];
const int CODES[6] = {0, 18, 28, 46, 54, 56};
inline u32 c3raw(int c) { const auto& q = G.c3[c]; return u32(q[2]) | u32(q[0]) << 8 | u32(q[1]) << 16; }  // bits 0-7 rl, 8-15 ud, 16-23 fb
inline int c3bit(int c) { return G.c3[c][3]; }
// K4 normal form of a raw centre bit word (rl | ud << 8 | fb << 16) with the extra bit -> geom index (or -1)
inline int c3norm(u32 out, int bit) {
  int rl = out & 255, ud = out >> 8 & 255, fb = out >> 16 & 255;
  const bool a = !(ud & 1), b = !(fb & 1);
  if (a) ud ^= 0xFF;
  if (b) fb ^= 0xFF;
  if (a != b) rl ^= 0xFF;
  auto it = KIDX.find(u32(ud) | u32(fb) << 8 | u32(rl) << 16 | u32(bit) << 24);
  return it == KIDX.end() ? -1 : it->second;
}

// ------------------------------------------------------------ records
struct Word { int swap, dbit; uint8_t al[12], be[12]; int sigma[24]; std::vector<int> flips; };
struct Mask { int code, b, end_code, k, keff; u32 mask; std::vector<Word> w; };
struct SRec { int code, d, end_code, kpar; u32 mask; std::vector<int> flips; uint8_t sw[24], sc[24], dw[24], dc[24]; };
inline u64 key_of(const Perm& pi, int c) { return u64(rank_even(pi)) << 15 | u64(c); }
inline void dec(u64 k, Perm& pi, int& c) { unrank_even(u32(k >> 15), pi); c = int(k & 32767); }
// word map: Y_1 -> Y_i (spec of the scan record): psi part r[e] = beta[q[alpha[e]]], q = pi or pi^-1 (swap);
// centre part: bit t of the new raw word = bit sigma[t] of the old one, K4 normal form, extra bit ^= dbit
inline bool apply_word(const Word& w, const Perm& p, int c, Perm& r, int& c2) {
  Perm q = p;
  if (w.swap) q = inv(p);
  for (int e = 0; e < 12; e++) r[e] = w.be[q[w.al[e]]];
  const u32 raw = c3raw(c);
  u32 out = 0;
  for (int t = 0; t < 24; t++) out |= (raw >> w.sigma[t] & 1u) << t;
  c2 = c3norm(out, c3bit(c) ^ w.dbit);
  return c2 >= 0;
}

std::vector<std::vector<u64>> F;  // [code index * NU + g]
inline bool inF(int ci, int g, u64 k) { const auto& v = F[ci * NU + g]; return std::binary_search(v.begin(), v.end(), k); }
}  // namespace

int main(int argc, char** argv) {
  if (argc != 14) {
    fprintf(stderr, "usage: indep_switch_verify <s3coord> <geomdir> <c3code.txt> <indep_b16.u64> <scan.txt> <switch.txt> <threads> <keff_min> <mask_list|-> <ref_verdicts.tsv|-> <ref_witness.tsv|-> <out.json> <out.tsv>\n");
    return 2;
  }
  const double t0 = now();
  NT = atoi(argv[7]);
  const int KEFF_MIN = atoi(argv[8]);
  load17(argv[1]);
  G.load(argv[2]);
  std::ostringstream js;
  bool ok = true;
  auto chk = [&](const std::string& k, bool v) { js << ",\"" << k << "\":" << (v ? "true" : "false"); ok &= v; if (!v) fprintf(stderr, "CHECK FAILED %s\n", k.c_str()); };
  js << "{\"tool\":\"indep_switch_verify (src/e032/indep_switch_verify.cpp)\",\"scan\":\"" << argv[5] << "\",\"switch\":\"" << argv[6]
     << "\",\"b16\":\"" << argv[4] << "\",\"keff_min\":" << KEFF_MIN << ",\"mask_list\":\"" << argv[9] << "\"";
  // bridge: psi = pi^-1 must conjugate the 20 geom moves into the E017 moves (pi -> dst o pi o src  <=>  psi -> src^-1 o psi o dst^-1)
  {
    bool rel = true;
    for (int m = 0; m < NU; m++) {
      Perm d, s;
      for (int i = 0; i < 12; i++) { d[i] = G.dst_hi[m][i]; s[i] = G.src_lo[m][i]; }
      const Perm si = inv(s), di = inv(d);
      for (int i = 0; i < 12; i++) rel &= T.A[m][i] == si[i] && T.B[m][i] == di[i];
    }
    chk("bridge_psi_eq_pi_inverse_20_moves", rel);
  }
  gam.assign(C3, -1);
  gaminv.assign(C3, -1);
  {
    std::vector<int> q{0};
    gam[0] = int(T.c0);
    gaminv[T.c0] = 0;
    bool cons = true;
    for (size_t i = 0; i < q.size(); i++)
      for (int m = 0; m < NU; m++) {
        const int c2 = G.cm(m, q[i]), y2 = T.mv[size_t(m) * C3 + gam[q[i]]];
        if (gam[c2] < 0) { if (gaminv[y2] >= 0) cons = false; else { gam[c2] = y2; gaminv[y2] = c2; q.push_back(c2); } }
        else if (gam[c2] != y2) cons = false;
      }
    long bad = 0;
    for (int c = 0; c < int(C3); c++) for (int m = 0; m < NU; m++) bad += gam[G.cm(m, c)] != int(T.mv[size_t(m) * C3 + gam[c]]);
    chk("gamma_bijection_commutes_588000", cons && q.size() == C3 && bad == 0);
  }
  for (int c = 0; c < int(C3); c++) {
    const auto& q = G.c3[c];
    KIDX[u32(q[0]) | u32(q[1]) << 8 | u32(q[2]) << 16 | u32(q[3]) << 24] = c;
  }
  chk("center3_keys_distinct", KIDX.size() == C3);
  {
    std::ifstream in(argv[3]);
    int v;
    while (in >> v) CODE.push_back(v);
  }
  for (int i = 0; i < 64; i++) codeidx[i] = -1;
  for (int i = 0; i < 6; i++) codeidx[CODES[i]] = i;
  {
    bool cok = CODE.size() == C3;
    int cnt[6] = {};
    for (int c = 0; cok && c < int(C3); c++) { cok = CODE[c] >= 0 && CODE[c] < 64 && codeidx[CODE[c]] >= 0; if (cok) cnt[codeidx[CODE[c]]]++; }
    for (int i = 0; cok && i < 6; i++) cok = cnt[i] == 4900;
    chk("c3code_6x4900", cok);
  }
  // ---- independent B16
  classes17();
  chk("e017_classes_14999140", rep17.size() == 14999140u);
  {
    FILE* fp = fopen(argv[4], "rb");
    if (!fp) die("open b16");
    fseek(fp, 0, SEEK_END);
    const long n = ftell(fp);
    fseek(fp, 0, SEEK_SET);
    B16.resize(n / 8);
    if (fread(B16.data(), 8, B16.size(), fp) != B16.size()) die("read b16");
    fclose(fp);
  }
  chk("b16_cells_119610148", B16.size() == 119610148u);
  chk("b16_sorted_unique", std::adjacent_find(B16.begin(), B16.end(), [](u64 a, u64 b) { return a >= b; }) == B16.end());
  OFF.assign(rep17.size() + 1, 0);
  for (u64 x : B16) OFF[x / C3 + 1]++;
  for (size_t r = 0; r < rep17.size(); r++) OFF[r + 1] += OFF[r];
  // ---- records
  std::vector<Mask> MS;
  std::unique_ptr<std::set<u64>> LIST;
  if (std::string(argv[9]) != "-") { LIST = std::make_unique<std::set<u64>>(); std::ifstream in(argv[9]); u64 c, m; while (in >> c >> m) LIST->insert(c << 32 | m); }
  u32 used = 0;
  {
    std::ifstream in(argv[5]);
    if (!in) die("open scan");
    std::string line;
    bool keep = false;
    while (std::getline(in, line)) {
      std::istringstream ss(line);
      std::string tag;
      ss >> tag;
      if (tag == "M") {
        Mask m;
        ss >> m.code >> m.mask >> m.b >> m.end_code >> m.k >> m.keff;
        keep = m.keff >= KEFF_MIN && (!LIST || LIST->count(u64(m.code) << 32 | m.mask));
        if (keep) MS.push_back(m);
      } else if (tag == "W" && keep) {
        Word w;
        std::string a, b, s, f;
        int nf;
        ss >> w.swap >> w.dbit >> a >> b >> s >> nf >> f;
        auto csv = [](const std::string& x) { std::vector<int> v; std::stringstream q(x); std::string t; while (std::getline(q, t, ',')) v.push_back(std::stoi(t)); return v; };
        auto va = csv(a), vb = csv(b), vs = csv(s);
        if (va.size() != 12 || vb.size() != 12 || vs.size() != 24) die("bad W");
        for (int e = 0; e < 12; e++) { w.al[e] = va[e]; w.be[e] = vb[e]; }
        for (int t = 0; t < 24; t++) w.sigma[t] = vs[t];
        if (f != "-") w.flips = csv(f);
        if (int(w.flips.size()) != nf || w.flips.empty()) die("bad flips");
        for (int g : w.flips) { if (g < 0 || g >= NU) die("flip range"); used |= 1u << g; }
        MS.back().w.push_back(std::move(w));
      }
    }
  }
  for (auto& m : MS) if (int(m.w.size()) != m.k || codeidx[m.code] < 0 || codeidx[m.end_code] < 0) die("mask record");
  std::vector<SRec> SR;
  std::vector<std::unordered_map<u32, int>> SIDX(6);
  int W2S[24];
  {
    std::ifstream in(argv[6]);
    if (!in) die("open switch");
    std::string line, tag;
    std::getline(in, line);
    std::istringstream h(line);
    h >> tag;
    if (tag != "#P2POS") die("switch header");
    int P2POS[24];
    for (int i = 0; i < 24; i++) h >> P2POS[i];
    for (int i = 0; i < 24; i++) W2S[P2POS[i]] = i;
    while (std::getline(in, line)) {
      std::istringstream ss(line);
      SRec r;
      int nf;
      std::string f, a, b;
      ss >> tag;
      if (tag != "S") continue;
      ss >> r.code >> r.mask >> r.d >> r.end_code >> nf >> f >> a >> b >> r.kpar;
      auto csv = [](const std::string& x) { std::vector<int> v; std::stringstream q(x); std::string t; while (std::getline(q, t, ',')) v.push_back(std::stoi(t)); return v; };
      r.flips = csv(f);
      auto va = csv(a), vb = csv(b);
      if (int(r.flips.size()) != nf || !nf || va.size() != 24 || vb.size() != 24) die("bad S");
      for (int g : r.flips) used |= 1u << g;
      for (int i = 0; i < 24; i++) { r.sw[i] = va[i]; r.sc[i] = vb[i]; r.dw[va[i]] = i; r.dc[vb[i]] = i; }
      if (codeidx[r.code] < 0 || codeidx[r.end_code] < 0) die("S code");
      SIDX[codeidx[r.code]][r.mask] = int(SR.size());
      SR.push_back(std::move(r));
    }
  }
  js << ",\"masks\":" << MS.size() << ",\"switch_records\":" << SR.size();
  // ---- failure sets from the independent B16
  std::vector<int> gl;
  for (int g = 0; g < NU; g++) if (used >> g & 1) gl.push_back(g);
  F.assign(6 * NU, {});
  {
    const double tb = now();
    std::vector<std::vector<std::vector<u64>>> part(NT, std::vector<std::vector<u64>>(6 * NU));
    std::atomic<u64> raw_total{0};
    std::atomic<long> code_err{0};
    // classes in chunks; per class all raw states of its cells, de-duplicated
    std::vector<u32> cls_list;
    for (size_t r = 0; r < rep17.size(); r++) if (OFF[r + 1] > OFF[r]) cls_list.push_back(u32(r));
    std::atomic<size_t> nx{0};
    std::vector<std::thread> th;
    for (int t = 0; t < NT; t++)
      th.emplace_back([&, t] {
        std::vector<std::pair<u32, u32>> raws;
        u64 rt = 0;
        for (;;) {
          const size_t lo = nx.fetch_add(4096);
          if (lo >= cls_list.size()) break;
          for (size_t q = lo; q < std::min(cls_list.size(), lo + 4096); q++) {
            const u32 r = cls_list[q];
            Perm p0;
            unrank_even(rep17[r], p0);
            Perm img[NS];
            u32 rk[NS];
            for (int s = 0; s < NS; s++) { img[s] = sym17(s, p0); rk[s] = rank_even(img[s]); }
            raws.clear();
            for (u64 i = OFF[r]; i < OFF[r + 1]; i++) {
              const u32 y = u32(B16[i] % C3);
              for (int s = 0; s < NS; s++) raws.push_back({s, T.sy[size_t(s) * C3 + y]});
            }
            // de-duplicate raw states (rank of psi, y)
            std::sort(raws.begin(), raws.end(), [&](auto& a, auto& b) { return std::make_pair(rk[a.first], a.second) < std::make_pair(rk[b.first], b.second); });
            u64 lastk = ~0ull;
            for (auto& pr : raws) {
              const u64 kk = u64(rk[pr.first]) << 15 | pr.second;
              if (kk == lastk) continue;
              lastk = kk;
              rt++;
              const Perm& psi = img[pr.first];
              const int c = gaminv[pr.second];
              const int ci = codeidx[CODE[c]];
              if (ci < 0) { code_err++; continue; }
              const Perm pi = inv(psi);
              const u64 key = key_of(pi, c);
              for (int g : gl)
                if (member17(move17(g, psi), T.mv[size_t(g) * C3 + pr.second])) part[t][ci * NU + g].push_back(key);
            }
          }
        }
        raw_total += rt;
      });
    for (auto& x : th) x.join();
    for (int s = 0; s < 6 * NU; s++) {
      for (int t = 0; t < NT; t++) { F[s].insert(F[s].end(), part[t][s].begin(), part[t][s].end()); std::vector<u64>().swap(part[t][s]); }
      std::sort(F[s].begin(), F[s].end());
      if (std::adjacent_find(F[s].begin(), F[s].end()) != F[s].end()) die("F duplicate");
    }
    u64 fs = 0;
    for (auto& v : F) fs += v.size();
    js << ",\"b16_raw_states_enumerated\":" << raw_total << ",\"flip_gens\":[";
    for (size_t j = 0; j < gl.size(); j++) js << (j ? "," : "") << gl[j];
    js << "],\"failure_set_entries\":" << fs << ",\"failure_set_sizes\":{";
    bool first = true;
    for (int ci = 0; ci < 6; ci++) for (int g : gl) { js << (first ? "" : ",") << "\"" << CODES[ci] << ":" << g << "\":" << F[ci * NU + g].size(); first = false; }
    js << "},\"build_s\":" << now() - tb;
    chk("b16_raw_1909413996", raw_total == 1909413996ull);
    chk("b16_codes_valid", code_err == 0);
  }
  // ---- per-mask verification
  struct Res { int verdict = -1; u64 surv = 0, f1 = 0, tried = 0; };
  std::vector<Res> R(MS.size());
  std::atomic<long> err_shift{0}, err_word{0}, err_alpha_beta{0}, err_rec{0};
  // SwitchShift (beta form); returns: 1 escape, 0 no escape, -1 invalid
  auto shift = [&](const SRec& R1, const SRec& R2, const Perm& pi1, int c1, Perm& pi2, int& c2, int& esc) -> int {
    int S[24], Sinv[24], P1[24], P2[24];
    for (int p = 0; p < 24; p++) { S[p] = R1.dw[R2.sw[p]]; Sinv[S[p]] = p; }
    for (int e = 0; e < 12; e++) { P1[2 * e] = 2 * pi1[e] + 1; P1[2 * pi1[e] + 1] = 2 * e; }
    for (int p = 0; p < 24; p++) P2[p] = Sinv[P1[S[p]]];
    for (int j = 0; j < 12; j++) {
      if (!(P2[2 * j] & 1) || P2[P2[2 * j]] != 2 * j) return -1;  // LOW must pair with a HIGH
      pi2[j] = uint8_t(P2[2 * j] >> 1);
    }
    for (int i = 0; i < 12; i++) if (P2[2 * i + 1] & 1) return -1;
    // alpha / beta of the audit statement
    Perm alpha, beta;
    for (int j = 0; j < 12; j++) { const int s = S[2 * j]; alpha[j] = uint8_t((s & 1) ? (P1[s] >> 1) : (s >> 1)); }
    for (int i = 0; i < 12; i++) { const int s = S[2 * i + 1]; beta[i] = uint8_t((s & 1) ? (s >> 1) : (P1[s] >> 1)); }
    {
      u32 sa = 0, sb = 0;
      for (int k = 0; k < 12; k++) { sa |= 1u << alpha[k]; sb |= 1u << beta[k]; }
      if (sa != 0xFFF || sb != 0xFFF) return -1;
    }
    if (par12(pi2)) return -1;
    if (par12(alpha) != par12(beta)) err_alpha_beta++;
    const u32 raw = c3raw(c1);
    u32 out = 0;
    for (int pp = 0; pp < 24; pp++) {
      const int src = R1.dc[R2.sc[pp]];
      if (src / 8 != pp / 8) return -1;
      out |= (raw >> src & 1u) << pp;
    }
    c2 = c3norm(out, c3bit(c1) ^ R1.kpar ^ R2.kpar ^ par12(beta));
    if (c2 < 0 || CODE[c2] != R2.end_code) return -1;
    const u64 k2 = key_of(pi2, c2);
    const int ci2 = codeidx[CODE[c2]];
    esc = -1;
    for (int g : R2.flips) if (!inF(ci2, g, k2)) { esc = g; break; }
    return esc >= 0 ? 1 : 0;
  };
  auto pairs_mask = [&](const SRec& R1, const Perm& pi1, u32* pm) {
    for (int e = 0; e < 12; e++) pm[e] = (1u << W2S[R1.sw[2 * e]]) | (1u << W2S[R1.sw[2 * pi1[e] + 1]]);
  };
  // discharge: any legal cut M2 != M1 of Y_1's pairing in the switch table whose shifted base end state escapes
  auto discharge = [&](const Mask& m, const SRec& R1, const Perm& pi1, int c1, u64& tried) -> bool {
    u32 pm[12];
    pairs_mask(R1, pi1, pm);
    const int ci = codeidx[m.code];
    for (u32 sb = 1; sb < 2048; sb++) {
      if (__builtin_popcount(sb) & 1) continue;
      u32 h = m.mask;
      for (int e = 0; e < 11; e++) if (sb >> e & 1) h ^= pm[e];
      if (h >> 23 & 1) h ^= 0xFFFFFF;
      auto it = SIDX[ci].find(h);
      if (it == SIDX[ci].end()) continue;
      tried++;
      Perm pi2;
      int c2, esc;
      const int r = shift(R1, SR[it->second], pi1, c1, pi2, c2, esc);
      if (r < 0) { err_shift++; continue; }
      if (r == 1) return true;
    }
    return false;
  };
  std::map<std::pair<int, std::vector<int>>, std::vector<u64>> INTER;
  std::mutex imx;
  auto F1 = [&](int eci, const std::vector<int>& flips) -> const std::vector<u64>& {
    if (flips.size() == 1) return F[eci * NU + flips[0]];
    auto f = flips;
    std::sort(f.begin(), f.end());
    std::lock_guard<std::mutex> g(imx);
    auto& L = INTER[{eci, f}];
    if (L.empty()) {
      L = F[eci * NU + f[0]];
      for (size_t j = 1; j < f.size(); j++) {
        std::vector<u64> x;
        const auto& o = F[eci * NU + f[j]];
        std::set_intersection(L.begin(), L.end(), o.begin(), o.end(), std::back_inserter(x));
        L.swap(x);
      }
      L.push_back(~0ull);  // sentinel so that an empty intersection is cached too
    }
    return L;
  };
  const double ts = now();
  std::atomic<size_t> nm{0};
  std::vector<std::thread> th;
  for (int t = 0; t < NT; t++)
    th.emplace_back([&] {
      for (size_t q; (q = nm++) < MS.size();) {
        const Mask& m = MS[q];
        Res& r = R[q];
        auto it = SIDX[codeidx[m.code]].find(m.mask);
        if (it == SIDX[codeidx[m.code]].end() || SR[it->second].end_code != m.end_code) { err_rec++; continue; }
        const SRec& R1 = SR[it->second];
        const auto& L = F1(codeidx[m.end_code], m.w[0].flips);
        r.verdict = 0;
        for (u64 k1 : L) {
          if (k1 == ~0ull) continue;
          r.f1++;
          Perm pi1;
          int c1;
          dec(k1, pi1, c1);
          bool surv = true;
          for (size_t wi = 1; wi < m.w.size() && surv; wi++) {
            Perm p2;
            int c2;
            if (!apply_word(m.w[wi], pi1, c1, p2, c2)) { err_word++; surv = false; break; }
            const int ci2 = codeidx[CODE[c2]];
            const u64 k2 = key_of(p2, c2);
            for (int g : m.w[wi].flips) if (!inF(ci2, g, k2)) { surv = false; break; }
          }
          if (!surv) continue;
          r.surv++;
          if (!discharge(m, R1, pi1, c1, r.tried)) { r.verdict = 2; break; }
          r.verdict = 1;
        }
      }
    });
  for (auto& x : th) x.join();
  const double scan_s = now() - ts;
  const char* VN[3] = {"SAFE", "SWITCH_SAFE", "UNSAFE_UNDISCHARGED"};
  long cnt[3] = {0, 0, 0};
  u64 surv_total = 0, f1_total = 0;
  {
    FILE* vf = fopen(argv[13], "w");
    fprintf(vf, "code\tmask\tb\tend_code\tk\tk_eff\tverdict\tsurvivors\tf1\tm2_tried\n");
    for (size_t i = 0; i < MS.size(); i++) {
      if (R[i].verdict < 0) continue;
      cnt[R[i].verdict]++;
      surv_total += R[i].surv;
      f1_total += R[i].f1;
      fprintf(vf, "%d\t%u\t%d\t%d\t%d\t%d\t%s\t%" PRIu64 "\t%" PRIu64 "\t%" PRIu64 "\n", MS[i].code, MS[i].mask, MS[i].b, MS[i].end_code, MS[i].k,
              MS[i].keff, VN[R[i].verdict], R[i].surv, R[i].f1, R[i].tried);
    }
    fclose(vf);
  }
  js << ",\"verdicts\":{\"SAFE\":" << cnt[0] << ",\"SWITCH_SAFE\":" << cnt[1] << ",\"UNSAFE_UNDISCHARGED\":" << cnt[2] << "}"
     << ",\"survivors_examined\":" << surv_total << ",\"f1_entries_scanned\":" << f1_total << ",\"scan_wall_s\":" << scan_s
     << ",\"errors\":{\"record\":" << err_rec << ",\"word_map\":" << err_word << ",\"shift_invalid\":" << err_shift
     << ",\"alpha_beta_parity\":" << err_alpha_beta << "}";
  chk("no_errors", err_rec == 0 && err_word == 0 && err_shift == 0 && err_alpha_beta == 0);
  // ---- reference comparison
  std::map<u64, size_t> idx;
  for (size_t i = 0; i < MS.size(); i++) idx[u64(MS[i].code) << 32 | MS[i].mask] = i;
  if (std::string(argv[10]) != "-") {
    std::stringstream allref;
    { std::stringstream fl(argv[10]); std::string fn; while (std::getline(fl, fn, ',')) { std::ifstream f1(fn); if (!f1) die("open ref " + fn); std::string l; std::getline(f1, l); allref << f1.rdbuf(); } }
    std::istream& in = allref;
    std::string line;
    long cmp = 0, vmis = 0, smis = 0, missing = 0, capref = 0;
    std::vector<std::string> ex;
    std::set<size_t> seen;
    while (std::getline(in, line)) {
      std::istringstream ss(line);
      int code, b, ec, k, keff;
      u32 mask;
      std::string verdict;
      long surv;
      ss >> code >> mask >> b >> ec >> k >> keff >> verdict >> surv;
      auto it = idx.find(u64(code) << 32 | mask);
      if (it == idx.end()) continue;  // not in this run
      if (verdict == "UNSAFE_CAP") { capref++; continue; }  // a capped reference verdict decides nothing
      seen.insert(it->second);
      cmp++;
      const Res& r = R[it->second];
      if (r.verdict < 0 || verdict != VN[r.verdict]) { vmis++; if (ex.size() < 10) ex.push_back(std::to_string(code) + ":" + std::to_string(mask) + " ref " + verdict + " indep " + (r.verdict < 0 ? "ERR" : VN[r.verdict])); }
      else if (r.verdict < 2 && long(r.surv) != surv) { smis++; if (ex.size() < 10) ex.push_back(std::to_string(code) + ":" + std::to_string(mask) + " survivors ref " + std::to_string(surv) + " indep " + std::to_string(r.surv)); }
    }
    missing = long(MS.size()) - long(seen.size());
    js << ",\"reference\":{\"file\":\"" << argv[10] << "\",\"compared\":" << cmp << ",\"verdict_mismatches\":" << vmis
       << ",\"survivor_count_mismatches_safe_switch\":" << smis << ",\"masks_without_reference\":" << missing << ",\"capped_reference_lines_skipped\":" << capref << ",\"examples\":[";
    for (size_t i = 0; i < ex.size(); i++) js << (i ? "," : "") << "\"" << ex[i] << "\"";
    js << "]}";
    chk("reference_verdicts_equal", vmis == 0 && smis == 0 && missing == 0 && cmp >= long(MS.size()));
  }
  if (std::string(argv[11]) != "-") {
    std::stringstream allw;
    { std::stringstream fl(argv[11]); std::string fn; while (std::getline(fl, fn, ',')) { std::ifstream f1(fn); if (!f1) die("open witness " + fn); std::string l; std::getline(f1, l); allw << f1.rdbuf(); } }
    std::istream& in = allw;
    std::string line;
    long n = 0, good = 0, nu = 0, goodu = 0;
    std::vector<std::string> ex;
    while (std::getline(in, line)) {
      std::istringstream ss(line);
      int code;
      u32 mask;
      std::string kind;
      ss >> code >> mask >> kind;
      auto it = idx.find(u64(code) << 32 | mask);
      if (it == idx.end()) continue;
      if (kind == "UNDISCHARGED") {  // the recorded survivor must be a survivor that no legal cut discharges
        u64 pi1i, c1;
        ss >> pi1i >> c1;
        nu++;
        const Mask& m = MS[it->second];
        const SRec& R1 = SR[SIDX[codeidx[m.code]].at(m.mask)];
        const s3bt::P12 g1 = s3bt::eperm(u32(pi1i));
        Perm pi1;
        for (int e = 0; e < 12; e++) pi1[e] = g1[e];
        bool surv = CODE[c1] == m.end_code;
        for (int g : m.w[0].flips) surv = surv && inF(codeidx[m.end_code], g, key_of(pi1, int(c1)));
        for (size_t wi = 1; wi < m.w.size() && surv; wi++) {
          Perm p2;
          int cc;
          if (!apply_word(m.w[wi], pi1, int(c1), p2, cc)) { surv = false; break; }
          for (int g : m.w[wi].flips) if (!inF(codeidx[CODE[cc]], g, key_of(p2, cc))) { surv = false; break; }
        }
        u64 tr = 0;
        const bool okw = surv && !discharge(m, R1, pi1, int(c1), tr);
        goodu += okw;
        if (!okw && ex.size() < 5) ex.push_back("U " + std::to_string(code) + ":" + std::to_string(mask) + ":" + std::to_string(pi1i));
        continue;
      }
      if (kind != "SWITCH") continue;
      u64 pi1i, c1, m2, sbs, escf, pi2i, c2r;
      ss >> pi1i >> c1 >> m2 >> sbs >> escf >> pi2i >> c2r;
      n++;
      const Mask& m = MS[it->second];
      const SRec& R1 = SR[SIDX[codeidx[m.code]].at(m.mask)];
      const s3bt::P12 g1 = s3bt::eperm(u32(pi1i));
      Perm pi1;
      for (int e = 0; e < 12; e++) pi1[e] = g1[e];
      // Y_1 must be a survivor
      bool surv = CODE[c1] == m.end_code;
      for (int g : m.w[0].flips) surv = surv && inF(codeidx[m.end_code], g, key_of(pi1, int(c1)));
      for (size_t wi = 1; wi < m.w.size() && surv; wi++) {
        Perm p2;
        int cc;
        if (!apply_word(m.w[wi], pi1, int(c1), p2, cc)) { surv = false; break; }
        for (int g : m.w[wi].flips) if (!inF(codeidx[CODE[cc]], g, key_of(p2, cc))) { surv = false; break; }
      }
      u32 pm[12];
      pairs_mask(R1, pi1, pm);
      u32 h = m.mask;
      for (int e = 0; e < 11; e++) if (sbs >> e & 1) h ^= pm[e];
      if (h >> 23 & 1) h ^= 0xFFFFFF;
      bool okw = surv && h == u32(m2) && SIDX[codeidx[m.code]].count(h);
      if (okw) {
        Perm pi2;
        int cc, esc;
        const int r = shift(R1, SR[SIDX[codeidx[m.code]].at(h)], pi1, int(c1), pi2, cc, esc);
        const s3bt::P12 g2 = s3bt::eperm(u32(pi2i));
        bool same = true;
        for (int e = 0; e < 12; e++) same &= g2[e] == pi2[e];
        okw = r == 1 && same && cc == int(c2r) && !inF(codeidx[CODE[cc]], int(escf), key_of(pi2, cc));
      }
      good += okw;
      if (!okw && ex.size() < 5) ex.push_back(std::to_string(code) + ":" + std::to_string(mask) + ":" + std::to_string(pi1i));
    }
    js << ",\"witness_replay\":{\"file\":\"" << argv[11] << "\",\"switch_checked\":" << n << ",\"switch_reproduced\":" << good
       << ",\"undischarged_checked\":" << nu << ",\"undischarged_reproduced\":" << goodu << ",\"failures\":[";
    for (size_t i = 0; i < ex.size(); i++) js << (i ? "," : "") << "\"" << ex[i] << "\"";
    js << "]}";
    chk("witnesses_reproduced", n == good && nu == goodu);
  }
  js << ",\"threads\":" << NT << ",\"wall_s\":" << now() - t0 << ",\"status\":\"" << (ok ? "PASS" : "FAIL") << "\"}";
  std::ofstream(argv[12]) << js.str() << "\n";
  fprintf(stderr, "%s\n", js.str().c_str());
  return ok ? 0 : 1;
}
