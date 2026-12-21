// E023-B switch_stream: switch_safegood (src/e022, scan logic and SwitchShift discharge verbatim) with streaming discharge.
//   switch_stream <geomdir> <tabdir> <b16.bin> <nbmask.u32> <c3code.txt> <scan.txt> <switch.txt> <threads> <cap>
//                 <keff_min> <mask_list|-> <out.json> <verdicts.tsv> <witness.tsv>
// Inputs as switch_safegood (scripts/e022_switch_prep.py).  Per mask, F_1 is visited in switch_safegood's order; every
// survivor (Y_1 in F_1 with Y_1 h_i in F_i for every word i >= 2) is discharged at once (no buffer, O(1) memory per
// mask) with switch_safegood's SwitchShift discharge: for the physical start X = Y_1 . H(M1)^-1 (frame F0) some legal
// cut M2 != M1 of P(X) in Good_<=7(c) (the switch table) whose shifted state Y_2 escapes F(base word of M2).
// Verdicts:
//   SAFE                  no survivor;
//   SWITCH_SAFE           every survivor discharged (all of F_1 visited);
//   UNSAFE_UNDISCHARGED   the first survivor without an escaping M2 ends the mask;
//   UNSAFE_CAP            more than <cap> survivors (all discharged so far); the mask is left undecided.
// Differences to switch_safegood: survivors are not collected (only counted); a mask with more than 256 survivors is
// scanned on (cap = 65,536 in E023); witness.tsv keeps the first 4 SWITCH witnesses per mask and the UNDISCHARGED one.
// Self-test (scripts/e023_stream_selftest.py): on E022's SAFE / SWITCH_SAFE masks verdicts and survivor counts must
// equal switch_safegood's; on its UNSAFE_CAP masks the count must exceed 256.
#include <algorithm>
#include <atomic>
#include <chrono>
#include <fstream>
#include <map>
#include <memory>
#include <numeric>
#include <set>
#include <sstream>
#include <thread>
#include <unordered_map>

#include "../e016/s3bt.hpp"
// explicit standard headers (E035: no reliance on transitive includes; Linux GCC / Clang)
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iterator>
#include <string>
#include <utility>
#include <vector>

using namespace s3bt;
using u64 = uint64_t;
using u32 = uint32_t;
static int T = 10;
template <class F> static void par(F f) { std::vector<std::thread> th; for (int t = 0; t < T; t++) th.emplace_back(f, t); for (auto& x : th) x.join(); }
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static const int NMU = 20;
static const int CODES[6] = {0, 18, 28, 46, 54, 56};

struct Word { int swap, dbit; uint8_t alpha[12], beta[12]; int sigma[24]; std::vector<int> flips; const uint16_t* cmap = nullptr; };
struct Mask { int code, b, end_code, keff = 0; uint32_t mask; std::vector<Word> w; };
struct SRec { int code, d, end_code, kpar; uint32_t mask; std::vector<int> flips; uint8_t sw[24], dw[24], sc[24], dc[24]; };

static inline u64 splitmix(u64 x) { x += 0x9E3779B97F4A7C15ull; x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ull; x = (x ^ (x >> 27)) * 0x94D049BB133111EBull; return x ^ (x >> 31); }
static constexpr int BW = 21;  // 2^21 words = 16 MiB
struct Set {
  std::vector<u64> keys, bloom;
  void build() {
    std::sort(keys.begin(), keys.end());
    keys.erase(std::unique(keys.begin(), keys.end()), keys.end());
    bloom.assign((size_t)1 << BW, 0);
    for (u64 k : keys) { u64 h = splitmix(k); bloom[h >> (64 - BW)] |= (1ull << (h & 63)) | (1ull << ((h >> 6) & 63)) | (1ull << ((h >> 12) & 63)) | (1ull << ((h >> 18) & 63)); }
  }
  inline bool maybe(u64 k) const {
    const u64 h = splitmix(k), m = (1ull << (h & 63)) | (1ull << ((h >> 6) & 63)) | (1ull << ((h >> 12) & 63)) | (1ull << ((h >> 18) & 63));
    return (bloom[h >> (64 - BW)] & m) == m;
  }
  inline bool exact(u64 k) const { return std::binary_search(keys.begin(), keys.end(), k); }
};
static inline u64 pack48(const P12& p) { u64 x = 0; for (int e = 0; e < 12; e++) x |= (u64)p[e] << (4 * e); return x; }
static inline P12 unpack48(u64 x) { P12 p; for (int e = 0; e < 12; e++) p[e] = (uint8_t)((x >> (4 * e)) & 15); return p; }
static inline P12 apply_pi(const Word& w, const P12& p) {
  P12 q = p, r;
  if (w.swap) for (int e = 0; e < 12; e++) q[p[e]] = (uint8_t)e;
  for (int e = 0; e < 12; e++) r[e] = w.beta[q[w.alpha[e]]];
  return r;
}

int main(int argc, char** argv) {
  if (argc != 15) { fprintf(stderr, "usage: switch_stream <geomdir> <tabdir> <b16.bin> <nbmask.u32> <c3code.txt> <scan.txt> <switch.txt> <threads> <cap> <keff_min> <mask_list|-> <out.json> <verdicts.tsv> <witness.tsv>\n"); return 2; }
  T = atoi(argv[8]);
  const int CAP = atoi(argv[9]), KEFF_MIN = atoi(argv[10]);
  const double t0 = now();
  Geom G; Cls K;
  G.load(argv[1]); K.load(argv[2], false);
  std::vector<u64> B; std::vector<u32> NB;
  auto readall = [](const char* f, auto& v) { FILE* fp = fopen(f, "rb"); if (!fp) { perror(f); exit(3); } fseek(fp, 0, SEEK_END); long n = ftell(fp); fseek(fp, 0, SEEK_SET);
    v.resize(n / sizeof(v[0])); if (fread(v.data(), 1, n, fp) != (size_t)n) { perror("read"); exit(3); } fclose(fp); };
  readall(argv[3], B); readall(argv[4], NB);
  if (B.size() != NB.size() || B.size() != 119610148u) { fprintf(stderr, "b16 / nbmask size\n"); return 1; }
  int CINV[NSYM][NMU];
  for (int t = 0; t < NSYM; t++) for (int m = 0; m < NMU; m++) CINV[t][G.conj[t][m]] = m;
  std::vector<int> CODE;
  { std::ifstream in(argv[5]); int v; while (in >> v) CODE.push_back(v); if (CODE.size() != (size_t)NC) { fprintf(stderr, "c3code size\n"); return 1; } }
  int codeidx[64]; for (int i = 0; i < 64; i++) codeidx[i] = -1; for (int i = 0; i < 6; i++) codeidx[CODES[i]] = i;
  std::vector<uint16_t> CLOC(NC); std::vector<std::vector<uint16_t>> GLOB(6);
  for (int c = 0; c < NC; c++) { int ci = codeidx[CODE[c]]; if (ci < 0) { fprintf(stderr, "bad code\n"); return 1; } CLOC[c] = (uint16_t)GLOB[ci].size(); GLOB[ci].push_back((uint16_t)c); }
  for (int ci = 0; ci < 6; ci++) if (GLOB[ci].size() != 4900) { fprintf(stderr, "slice size\n"); return 1; }
  std::vector<uint16_t> kidx((size_t)1 << 25, 0xFFFF);
  for (int c = 0; c < NC; c++) { auto& q = G.c3[c]; kidx[(size_t)q[0] | (size_t)q[1] << 8 | (size_t)q[2] << 16 | (size_t)q[3] << 24] = (uint16_t)c; }
  // masks
  std::vector<Mask> MS; long domain_exit = 0;
  std::map<std::array<int, 26>, std::unique_ptr<std::vector<uint16_t>>> CMAPS;
  uint32_t used = 0;
  std::unique_ptr<std::set<u64>> LIST;
  if (std::string(argv[11]) != "-") { LIST = std::make_unique<std::set<u64>>(); std::ifstream in(argv[11]); u64 c, m; while (in >> c >> m) LIST->insert(c << 32 | m); }
  bool keep = false;
  { std::ifstream in(argv[6]); std::string line;
    while (std::getline(in, line)) {
      std::istringstream ss(line); std::string tag; ss >> tag;
      if (tag == "M") { Mask m; int k; ss >> m.code >> m.mask >> m.b >> m.end_code >> k >> m.keff;
        keep = m.keff >= KEFF_MIN && (!LIST || LIST->count(((u64)m.code << 32) | m.mask));
        if (keep) MS.push_back(m); }
      else if (tag == "W" && keep) {
        Word w; std::string a, b, s, f; int nf; ss >> w.swap >> w.dbit >> a >> b >> s >> nf >> f;
        auto csv = [](const std::string& x, auto* out, int n) { std::stringstream q(x); std::string t; int i = 0; while (std::getline(q, t, ',')) { if (i >= n) return false; out[i++] = std::stoi(t); } return i == n; };
        int al[12], be[12]; if (!csv(a, al, 12) || !csv(b, be, 12) || !csv(s, w.sigma, 24)) { fprintf(stderr, "bad W line\n"); return 1; }
        for (int e = 0; e < 12; e++) { w.alpha[e] = (uint8_t)al[e]; w.beta[e] = (uint8_t)be[e]; }
        if (f != "-") { std::stringstream q(f); std::string t; while (std::getline(q, t, ',')) { int g = std::stoi(t); w.flips.push_back(g); used |= 1u << g; } }
        if ((int)w.flips.size() != nf || w.flips.empty()) { fprintf(stderr, "bad flips\n"); return 1; }
        // Center3 map of the word on the base slice (indexed by c_local of the mask's end code; value = global Center3
        // index), shared by every word with the same (sigma, dbit, end code)
        const int eci = codeidx[MS.back().end_code];
        if (eci < 0) { fprintf(stderr, "bad end code\n"); return 1; }
        std::array<int, 26> ck; for (int t = 0; t < 24; t++) ck[t] = w.sigma[t]; ck[24] = w.dbit; ck[25] = eci;
        auto& slot = CMAPS[ck];
        if (!slot) {
          slot = std::make_unique<std::vector<uint16_t>>(4900);
          for (int cl = 0; cl < 4900; cl++) {
            const int c = GLOB[eci][cl];
            auto& q = G.c3[c]; uint32_t raw = (uint32_t)q[2] | (uint32_t)q[0] << 8 | (uint32_t)q[1] << 16, out = 0;  // axis 0 = rl, 1 = ud, 2 = fb
            for (int t = 0; t < 24; t++) out |= (raw >> w.sigma[t] & 1) << t;
            int rl = out & 255, ud = out >> 8 & 255, fb = out >> 16 & 255; bool aa = !(ud & 1), bb = !(fb & 1);
            if (aa) ud ^= 0xFF; if (bb) fb ^= 0xFF; if (aa ^ bb) rl ^= 0xFF;
            (*slot)[cl] = kidx[(size_t)ud | (size_t)fb << 8 | (size_t)rl << 16 | (size_t)(q[3] ^ w.dbit) << 24];
          }
        }
        w.cmap = slot->data();
        MS.back().w.push_back(std::move(w));
      }
    } }
  // switch table
  std::vector<SRec> SR; std::vector<std::unordered_map<uint32_t, int>> SIDX(6); int W2S[24];
  { std::ifstream in(argv[7]); std::string line, tag; int P2POS[24];
    std::getline(in, line); { std::istringstream ss(line); ss >> tag; if (tag != "#P2POS") { fprintf(stderr, "switch header\n"); return 1; } for (int i = 0; i < 24; i++) ss >> P2POS[i]; }
    for (int i = 0; i < 24; i++) W2S[P2POS[i]] = i;
    while (std::getline(in, line)) {
      std::istringstream ss(line); SRec r; int nf; std::string f, a, b; ss >> tag >> r.code >> r.mask >> r.d >> r.end_code >> nf >> f >> a >> b >> r.kpar;
      if (tag != "S") continue;
      { std::stringstream q(f); std::string t; while (std::getline(q, t, ',')) { int g = std::stoi(t); r.flips.push_back(g); used |= 1u << g; } }
      int sw[24], sc[24]; auto csv = [](const std::string& x, int* out) { std::stringstream q(x); std::string t; int i = 0; while (std::getline(q, t, ',') && i < 24) out[i++] = std::stoi(t); return i == 24; };
      if ((int)r.flips.size() != nf || !nf || !csv(a, sw) || !csv(b, sc)) { fprintf(stderr, "bad S line\n"); return 1; }
      for (int i = 0; i < 24; i++) { r.sw[i] = (uint8_t)sw[i]; r.sc[i] = (uint8_t)sc[i]; r.dw[sw[i]] = (uint8_t)i; r.dc[sc[i]] = (uint8_t)i; }
      const int ci = codeidx[r.code]; if (ci < 0) { fprintf(stderr, "bad S code\n"); return 1; }
      SIDX[ci][r.mask] = (int)SR.size(); SR.push_back(std::move(r));
    } }
  for (auto& m : MS) if (!SIDX[codeidx[m.code]].count(m.mask)) { fprintf(stderr, "scanned mask without switch record\n"); return 1; }
  for (auto& m : MS) for (auto& w : m.w) for (int cl = 0; cl < 4900; cl++) if (w.cmap[cl] == 0xFFFF) domain_exit++;
  if (domain_exit) { fprintf(stderr, "Center3 map leaves the domain on the slice (%ld)\n", domain_exit); return 1; }
  const double t_load = now() - t0;
  // ---- expand the failure sets F[code][g] for every g used as a flip
  std::vector<int> gl; for (int g = 0; g < NMU; g++) if (used >> g & 1) gl.push_back(g);
  const int NG = (int)gl.size(); int gpos[NMU]; for (int g = 0; g < NMU; g++) gpos[g] = -1; for (int i = 0; i < NG; i++) gpos[gl[i]] = i;
  uint32_t anyt = 0; for (int t = 0; t < NSYM; t++) for (int g : gl) anyt |= 1u << CINV[t][g];
  std::vector<std::vector<std::vector<u64>>> part(T, std::vector<std::vector<u64>>(6 * NG));
  { std::atomic<size_t> nx{0};
    par([&](int th) {
      auto& out = part[th];
      for (size_t lo; (lo = nx.fetch_add(1 << 16)) < B.size();) for (size_t i = lo; i < std::min(B.size(), lo + (1 << 16)); i++) {
        const uint32_t nb = NB[i]; if (!(nb & anyt)) continue;
        const uint32_t e = (uint32_t)(B[i] >> 15); const int c = (int)(B[i] & 32767);
        const P12 rep = eperm(K.rep[e]);
        u64 seen[16]; int ns = 0;
        for (int t = 0; t < NSYM; t++) {
          const int c2 = G.cs(t, c);
          // key61 is unique only inside one code's slice (c_local), so the per-cell de-duplication uses (code, key61)
          const int ci = codeidx[CODE[c2]];
          const u64 k = pack48(G.sym(rep, t)) << 13 | CLOC[c2], kk = k | (u64)ci << 61;
          bool dup = false; for (int q = 0; q < ns; q++) dup |= seen[q] == kk;
          if (dup) continue;
          seen[ns++] = kk;
          for (int j = 0; j < NG; j++) if (nb >> CINV[t][gl[j]] & 1) out[ci * NG + j].push_back(k);
        }
      }
    }); }
  std::vector<Set> F(6 * NG); std::vector<size_t> predup(6 * NG, 0);
  for (int s = 0; s < 6 * NG; s++) { for (int th = 0; th < T; th++) { F[s].keys.insert(F[s].keys.end(), part[th][s].begin(), part[th][s].end()); std::vector<u64>().swap(part[th][s]); } predup[s] = F[s].keys.size(); }
  std::vector<u64>().swap(B); std::vector<u32>().swap(NB);  // the B16 cells are not needed after the expansion
  { std::atomic<int> nx{0}; par([&](int) { for (int s; (s = nx++) < 6 * NG;) F[s].build(); }); }
  std::vector<u64> gsum(NG, 0); size_t bytes = 0;
  for (int s = 0; s < 6 * NG; s++) { gsum[s % NG] += F[s].keys.size(); bytes += F[s].keys.size() * 8 + F[s].bloom.size() * 8; }
  const double t_build = now() - t0 - t_load;
  fprintf(stderr, "failure sets: %d gens x 6 codes, %.2f GiB, %.0fs; gens", NG, bytes / 1073741824.0, t_build);
  for (int j = 0; j < NG; j++) fprintf(stderr, " %d:%llu", gl[j], (unsigned long long)gsum[j]);
  fprintf(stderr, "\n");
  // ---- exact multi-flip intersections F_1 = cap_g F[code][g] for every (base end code, word-1 flip set), computed once
  std::map<std::pair<int, std::vector<int>>, std::vector<u64>> INTER;
  for (auto& m : MS) if (m.w[0].flips.size() > 1) { auto f = m.w[0].flips; std::sort(f.begin(), f.end()); INTER[{codeidx[m.end_code], f}]; }
  { std::vector<std::pair<const std::pair<int, std::vector<int>>, std::vector<u64>>*> todo; for (auto& kv : INTER) todo.push_back(&kv);
    std::atomic<size_t> nx{0};
    par([&](int) { for (size_t q; (q = nx++) < todo.size();) {
      const int ec = todo[q]->first.first; const auto& f = todo[q]->first.second; auto& L = todo[q]->second;
      L = F[ec * NG + gpos[f[0]]].keys;
      for (size_t j = 1; j < f.size(); j++) { const auto& o = F[ec * NG + gpos[f[j]]].keys; std::vector<u64> x;
        std::set_intersection(L.begin(), L.end(), o.begin(), o.end(), std::back_inserter(x)); L.swap(x); }
    } }); }
  fprintf(stderr, "multi-flip intersections: %zu, %zu Center3 maps\n", INTER.size(), CMAPS.size());
  // ---- streaming scan + discharge (status: 0 SAFE, 1 SWITCH_SAFE, 2 UNSAFE_UNDISCHARGED, 3 UNSAFE_CAP)
  struct Res { int status = 0; long nsurv = 0, scanned = 0, tests = 0, bloom_hits = 0, exact = 0, tried = 0, in_good = 0; u64 wit = 0; int nwit = 0; std::string wl; };
  std::vector<Res> R(MS.size());
  std::atomic<long> dom_err{0}, code_err{0}, odd_err{0}, base_err{0}, n_surv{0}, n_dis{0};
  std::vector<std::atomic<long>> first_hist(1025); for (auto& x : first_hist) x = 0;
  constexpr int WMAX = 4;
  // discharge one survivor k1 of mask m (switch_safegood's loop body, verbatim logic); appends a SWITCH witness line
  // to o.wl while o.nwit < WMAX; returns true iff some legal cut M2 escapes.
  auto discharge = [&](const Mask& m, const SRec& R1, u64 k1, Res& o) -> bool {
    n_surv++;
    const P12 pi1 = unpack48(k1 >> 13);
    const int c1 = GLOB[codeidx[m.end_code]][k1 & 8191];
    const auto& q1 = G.c3[c1];
    const int ud = q1[0], fb = q1[1], rl = q1[2], bit1 = q1[3];
    const int ci = codeidx[m.code];
    int inv1[12]; for (int e = 0; e < 12; e++) inv1[pi1[e]] = e;
    uint32_t pm[12];
    for (int e = 0; e < 12; e++) pm[e] = (1u << W2S[R1.sw[2 * e]]) | (1u << W2S[R1.sw[2 * pi1[e] + 1]]);
    int nth = 0;
    for (uint32_t sb = 1; sb < 2048; sb++) {  // even subsets of the 12 pairs with pair 11 untouched
      if (__builtin_popcount(sb) & 1) continue;
      uint32_t h = m.mask; for (int e = 0; e < 12; e++) if (sb >> e & 1) h ^= pm[e];
      if (h >> 23 & 1) h ^= 0xFFFFFF;
      o.tried++; nth++;
      auto it = SIDX[ci].find(h); if (it == SIDX[ci].end()) continue;
      o.in_good++;
      const SRec& R2 = SR[it->second];
      P12 pi2; int alpha[12]; bool ok = true;
      for (int j = 0; j < 12 && ok; j++) {
        const int s_ = R1.dw[R2.sw[2 * j]];
        int i, part;
        if (!(s_ & 1)) { i = s_ >> 1; part = 2 * pi1[i] + 1; } else { i = inv1[s_ >> 1]; part = 2 * i; }
        alpha[j] = i;
        const int t = R2.dw[R1.sw[part]];
        if (!(t & 1)) ok = false; else pi2[j] = (uint8_t)(t >> 1);
      }
      int seen = 0; for (int j = 0; j < 12 && ok; j++) seen |= 1 << alpha[j];
      if (!ok || seen != 4095) { dom_err++; continue; }
      int pa = 0; { bool v[12] = {}; for (int j = 0; j < 12; j++) if (!v[j]) { int x = j, L = 0; while (!v[x]) { v[x] = true; x = alpha[x]; L++; } pa ^= (L - 1) & 1; } }
      const uint32_t raw = (uint32_t)rl | (uint32_t)ud << 8 | (uint32_t)fb << 16; uint32_t out = 0;
      for (int pp = 0; pp < 24 && ok; pp++) { const int sc_ = R1.dc[R2.sc[pp]]; if (sc_ / 8 != pp / 8) ok = false; out |= (raw >> sc_ & 1) << pp; }
      if (!ok) { dom_err++; continue; }
      int rl2 = out & 255, ud2 = out >> 8 & 255, fb2 = out >> 16 & 255; const bool aa = !(ud2 & 1), bb = !(fb2 & 1);
      if (aa) ud2 ^= 0xFF; if (bb) fb2 ^= 0xFF; if (aa ^ bb) rl2 ^= 0xFF;
      const int bit2 = bit1 ^ R1.kpar ^ R2.kpar ^ pa;
      const uint16_t c2 = kidx[(size_t)ud2 | (size_t)fb2 << 8 | (size_t)rl2 << 16 | (size_t)bit2 << 24];
      if (c2 == 0xFFFF) { dom_err++; continue; }
      if (CODE[c2] != R2.end_code) { code_err++; continue; }
      if (parity12(pi2)) { odd_err++; continue; }
      const u64 key2 = pack48(pi2) << 13 | CLOC[c2]; const int ci2 = codeidx[CODE[c2]];
      int esc = -1;
      for (int g : R2.flips) { const Set& FS = F[ci2 * NG + gpos[g]]; if (!FS.maybe(key2) || !FS.exact(key2)) { esc = g; break; } }
      if (esc >= 0) {
        n_dis++; first_hist[std::min(nth, 1024)]++;
        if (o.nwit < WMAX) {
          std::ostringstream ws;
          ws << m.code << "\t" << m.mask << "\tSWITCH\t" << eidx(pi1) << "\t" << c1 << "\t" << R2.mask << "\t" << sb << "\t" << esc
             << "\t" << eidx(pi2) << "\t" << c2 << "\n";
          o.wl += ws.str(); o.nwit++;
        }
        return true;
      }
    }
    std::ostringstream ws;
    ws << m.code << "\t" << m.mask << "\tUNDISCHARGED\t" << eidx(pi1) << "\t" << c1 << "\t-\t-\t-\t-\t-\n";
    o.wl += ws.str();
    return false;
  };
  std::vector<int> order(MS.size()); for (size_t i = 0; i < MS.size(); i++) order[i] = (int)i;
  std::atomic<int> nm{0};
  const double ts = now();
  par([&](int) {
    for (int q; (q = nm++) < (int)MS.size();) {
      Mask& m = MS[order[q]]; Res& r = R[order[q]];
      const int ec = codeidx[m.end_code];
      const SRec& R1 = SR[SIDX[codeidx[m.code]].at(m.mask)];
      if (R1.end_code != m.end_code) { base_err++; r.status = 2; continue; }
      bool stop = false;
      // returns false when the mask is decided by this survivor (UNDISCHARGED or CAP)
      auto on_survivor = [&](u64 k1) {
        if (r.nsurv == 0) r.wit = k1;
        r.nsurv++;
        if (r.nsurv > CAP) { r.status = 3; stop = true; return; }
        if (!discharge(m, R1, k1, r)) { r.status = 2; stop = true; return; }
        r.status = 1;
      };
      // F_1 = intersection over the flips of word 1 (exact arrays)
      const std::vector<u64>* Lp;
      { const Word& w1 = m.w[0];
        if (w1.flips.size() > 1) { auto f = w1.flips; std::sort(f.begin(), f.end()); Lp = &INTER.at({ec, f}); }
        else Lp = &F[ec * NG + gpos[w1.flips[0]]].keys; }
      const std::vector<u64>& LL = *Lp;
      const size_t n = LL.size();
      r.status = 0;
      if (m.w.size() == 1) { size_t i = 0; for (; i < n && !stop; i++) on_survivor(LL[i]); r.scanned = (long)i; continue; }
      constexpr size_t CH = 512;
      const size_t nch = (n + CH - 1) / CH;
      u64 P = 0x9E3779B97F4A7C15ull % (nch ? nch : 1); if (nch) { while (std::gcd(P, (u64)nch) != 1) P++; }
      long tests = 0, hits = 0, ex = 0, visited = 0;
      u64 KA[CH], HA[CH]; const Set* SA[CH]; int CA[CH];
      const Word& w2 = m.w[1];
      for (size_t j = 0; j < nch && !stop; j++) {
        const size_t ch = (size_t)((j * P + 12345) % nch), lo = ch * CH, hi = std::min(n, lo + CH);
        for (size_t i = lo; i < hi; i++) {
          const u64 k1 = LL[i];
          const int c = (int)(k1 & 8191); CA[i - lo] = c;
          const int c2 = w2.cmap[c];
          const u64 k = pack48(apply_pi(w2, unpack48(k1 >> 13))) << 13 | CLOC[c2];
          const Set* s = &F[codeidx[CODE[c2]] * NG + gpos[w2.flips[0]]];
          const u64 h = splitmix(k);
          KA[i - lo] = k; HA[i - lo] = h; SA[i - lo] = s;
          __builtin_prefetch(&s->bloom[h >> (64 - BW)]);
        }
        size_t i = lo;
        for (; i < hi && !stop; i++) {
          const u64 h = HA[i - lo], mm = (1ull << (h & 63)) | (1ull << ((h >> 6) & 63)) | (1ull << ((h >> 12) & 63)) | (1ull << ((h >> 18) & 63));
          tests++;
          if ((SA[i - lo]->bloom[h >> (64 - BW)] & mm) != mm) continue;
          const u64 k1 = LL[i]; const P12 pi = unpack48(k1 >> 13); const int c = CA[i - lo];
          bool surv = true;
          for (size_t wi = 1; wi < m.w.size() && surv; wi++) {
            const Word& w = m.w[wi];
            const int c2 = w.cmap[c]; const int ci = codeidx[CODE[c2]];
            const u64 k = wi == 1 ? KA[i - lo] : (pack48(apply_pi(w, pi)) << 13 | CLOC[c2]);
            if (wi > 1) tests++;
            for (int g : w.flips) if (!F[ci * NG + gpos[g]].maybe(k)) { surv = false; break; }
            if (!surv) break;
            hits++;
            for (int g : w.flips) { ex++; if (!F[ci * NG + gpos[g]].exact(k)) { surv = false; break; } }
          }
          if (surv) on_survivor(k1);
        }
        visited += (long)(i - lo);
      }
      r.scanned = visited;
      r.tests = tests; r.bloom_hits = hits; r.exact = ex;
    }
  });
  const double t_scan = now() - ts, t_switch = 0.0;
  long cnt[4] = {0, 0, 0, 0}; long tests = 0, hits = 0, ex = 0;
  std::map<int, std::array<long, 4>> bycode, bykeff;
  long surv_hist[18] = {0};  // pow2 bins: 1, 2-3, ..., 2^16-2^17-1
  FILE* vf = fopen(argv[13], "w");
  FILE* wf = fopen(argv[14], "w");
  fprintf(vf, "code\tmask\tb\tend_code\tk\tk_eff\tverdict\tsurvivors\tscanned\tm2_tried\tm2_in_good\twitness_pi_index\twitness_c3\n");
  fprintf(wf, "code\tmask\tkind\tpi1_index\tc3_1\tm2\tpair_subset\tescape_flip\tpi2_index\tc3_2\n");
  const char* VN[4] = {"SAFE", "SWITCH_SAFE", "UNSAFE_UNDISCHARGED", "UNSAFE_CAP"};
  for (size_t i = 0; i < MS.size(); i++) {
    auto& m = MS[i]; auto& r = R[i]; auto& o = R[i];
    const int st = r.status;
    cnt[st]++; bycode[m.code][st]++; bykeff[std::min(m.keff, 16)][st]++; tests += r.tests; hits += r.bloom_hits; ex += r.exact;
    if (r.nsurv > 0) { long ns = r.nsurv, b = 0; while ((1L << (b + 1)) <= ns && b < 17) b++; surv_hist[b]++; }
    unsigned long long wpi = 0, wc = 0;
    if (r.nsurv > 0) { wpi = eidx(unpack48(r.wit >> 13)); wc = GLOB[codeidx[m.end_code]][r.wit & 8191]; }
    fprintf(vf, "%d\t%u\t%d\t%d\t%zu\t%d\t%s\t%ld\t%ld\t%ld\t%ld\t%llu\t%llu\n", m.code, m.mask, m.b, m.end_code, m.w.size(), m.keff, VN[st],
            r.nsurv, r.scanned, o.tried, o.in_good, wpi, wc);
    if (!o.wl.empty()) fputs(o.wl.c_str(), wf);
  }
  fclose(vf); fclose(wf);
  FILE* jf = fopen(argv[12], "w");
  fprintf(jf, "{\n \"tool\": \"switch_stream\",\n \"masks\": %zu,\n \"cap\": %d,\n \"keff_min\": %d,\n \"mask_list\": \"%s\",\n \"verdicts\": {\"SAFE\": %ld, \"SWITCH_SAFE\": %ld, \"UNSAFE_UNDISCHARGED\": %ld, \"UNSAFE_CAP\": %ld},\n \"by_code\": {",
          MS.size(), CAP, KEFF_MIN, argv[11], cnt[0], cnt[1], cnt[2], cnt[3]);
  bool first = true;
  for (auto& kv : bycode) { fprintf(jf, "%s\"%d\": [%ld, %ld, %ld, %ld]", first ? "" : ", ", kv.first, kv.second[0], kv.second[1], kv.second[2], kv.second[3]); first = false; }
  fprintf(jf, "},\n \"by_keff_capped16\": {"); first = true;
  for (auto& kv : bykeff) { fprintf(jf, "%s\"%d\": [%ld, %ld, %ld, %ld]", first ? "" : ", ", kv.first, kv.second[0], kv.second[1], kv.second[2], kv.second[3]); first = false; }
  fprintf(jf, "},\n \"verdict_order\": [\"SAFE\", \"SWITCH_SAFE\", \"UNSAFE_UNDISCHARGED\", \"UNSAFE_CAP\"],\n \"survivor_count_hist_pow2_bins\": [");
  for (int b = 0; b < 18; b++) fprintf(jf, "%s%ld", b ? ", " : "", surv_hist[b]);
  long fh_n = 0, fh_sum = 0, fh_max = 0; for (int k = 0; k <= 1024; k++) { long v = first_hist[k]; fh_n += v; fh_sum += v * k; if (v) fh_max = k; }
  fprintf(jf, "],\n \"survivors_examined\": %ld,\n \"survivors_discharged\": %ld,\n \"cuts_tried_until_escape_mean\": %.2f,\n \"cuts_tried_until_escape_max\": %ld,\n",
          (long)n_surv, (long)n_dis, fh_n ? (double)fh_sum / fh_n : 0.0, fh_max);
  fprintf(jf, " \"errors\": {\"domain_exit\": %ld, \"end_code_mismatch\": %ld, \"odd_pi2\": %ld, \"base_record_mismatch\": %ld},\n", (long)dom_err, (long)code_err, (long)odd_err, (long)base_err);
  fprintf(jf, " \"flip_gens\": [");
  for (int j = 0; j < NG; j++) fprintf(jf, "%s%d", j ? ", " : "", gl[j]);
  fprintf(jf, "],\n \"per_code_sizes\": [");
  for (int s2 = 0; s2 < 6 * NG; s2++) fprintf(jf, "%s%zu", s2 ? ", " : "", F[s2].keys.size());
  fprintf(jf, "],\n \"switch_records\": %zu,\n \"set_bytes\": %zu,\n \"membership_tests\": %ld,\n \"bloom_pass\": %ld,\n \"exact_lookups\": %ld,\n \"load_s\": %.1f,\n \"build_s\": %.1f,\n \"scan_wall_s\": %.1f,\n \"switch_wall_s\": %.1f,\n \"threads\": %d,\n \"status\": \"%s\"\n}\n",
          SR.size(), bytes, tests, hits, ex, t_load, t_build, t_scan, t_switch, T, (dom_err || code_err || odd_err || base_err) ? "ERROR" : "DONE");
  fclose(jf);
  fprintf(stderr, "done: %zu masks: SAFE %ld SWITCH_SAFE %ld UNDISCHARGED %ld CAP %ld; errors %ld/%ld/%ld/%ld; scan %.1fs switch %.1fs\n", MS.size(), cnt[0], cnt[1], cnt[2], cnt[3],
          (long)dom_err, (long)code_err, (long)odd_err, (long)base_err, t_scan, t_switch);
  return (dom_err || code_err || odd_err || base_err) ? 1 : 0;
}
