// E022 indep_peel: an independent implementation of double-exchange core peeling for uncovered-pairing problems.
// Written from the rule statement only; shares no code with src/e014/unsat_pc.hpp or its callers.
//
// Masks: 24-bit wing-slot sets, balanced (12 bits), canonical = bit 23 clear (a mask and its complement are one cut).
// R = canonical balanced masks NOT in the family F.  For h in R (S = its 12 slots, T = the other 12), the edge (i,j)
// joins S[i] to T[j]; edges (i,j),(k,l) with i != k, j != l are compatible iff h ^ {S[i],S[k],T[j],T[l]} is in R.
// Per mask, starting from all 144 edges: (1) drop (i,j) if some row k != i has no live edge compatible with it;
// (2) drop (i,j) if the live edges compatible with it have no perfect matching of rows != i onto columns != j; repeat
// to a fixpoint; h stays only if the live edges still contain a perfect matching.  Masks are re-examined in Jacobi
// rounds (snapshot of R per round) whenever a double-exchange neighbour was removed.  Core < 1,024 => UNSAT_PC.
//
//   selftest <bt_good7dir> <e012_good_bt> <e012_int_d6> <e012_pcdir> <threads> <mutation 0..5> <out.json>
//   prove <famfile>[,<famfile>...] (union) <threads> <out.json> <core_out|->
#include <algorithm>
#include <atomic>
#include <bit>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>
// explicit standard headers (E035: no reliance on transitive includes; Linux GCC / Clang)
#include <cstddef>
#include <exception>
#include <iterator>

namespace ip {
using u16 = uint16_t;
using u32 = uint32_t;
using u64 = uint64_t;
constexpr u32 ALL24 = 0xFFFFFFu;
constexpr u32 NCAN = 1352078;  // C(23,12)
int MUT = 0;                   // test-only mutations (selftest only)

[[noreturn]] void fail(const std::string& m) { throw std::runtime_error(m); }

// Combinadic ranker: a 12-subset p1<...<p12 of {0..22} has rank sum_k C(p_k, k).  Byte tables: contribution of the
// set bits of byte m given c lower set bits.
struct Ranker {
  u64 C[24][14]{};
  u32 T[3][256][13]{};
  Ranker() {
    for (int n = 0; n < 24; ++n) {
      C[n][0] = 1;
      for (int k = 1; k < 14; ++k) C[n][k] = n == 0 ? 0 : C[n - 1][k - 1] + C[n - 1][k];
    }
    for (int m = 0; m < 3; ++m)
      for (int b = 0; b < 256; ++b)
        for (int c = 0; c < 13; ++c) {
          u64 s = 0;
          int k = c;
          for (int t = 0; t < 8; ++t)
            if (b >> t & 1) {
              ++k;
              const int kk = MUT == 2 ? k - 1 : k;
              if (kk <= 13) s += C[8 * m + t][kk];
            }
          T[m][b][c] = u32(s);
        }
  }
  u32 rank(u32 h) const {
    const u32 b0 = h & 255, b1 = h >> 8 & 255, b2 = h >> 16 & 255;
    const int c1 = std::popcount(b0), c2 = c1 + std::popcount(b1);
    return (T[0][b0][0] + T[1][b1][c1] + T[2][b2][c2 > 12 ? 12 : c2]) % NCAN;
  }
  u32 unrank(u32 r) const {
    u32 h = 0;
    int p = 22;
    for (int k = 12; k >= 1; --k) {
      while (C[p][k] > r) --p;
      h |= 1u << p;
      r -= u32(C[p][k]);
      --p;
    }
    return h;
  }
};
const Ranker* RK = nullptr;

inline u32 canon(u32 h) { return (h >> 23 & 1) ? h ^ ALL24 : h; }
inline u32 idx_of(u32 x) { return RK->rank(MUT == 1 ? (x & 0x7FFFFFu) : canon(x)); }

// perfect matching of the rows in rowset (bit i) onto distinct columns, adjacency adj[i] (Kuhn augmenting paths)
bool kuhn_try(int i, const u16* adj, int* owner, u16& seen) {
  for (u16 a = adj[i] & ~seen; a; a &= a - 1) {
    const int j = std::countr_zero(a);
    seen |= u16(1u << j);
    if (owner[j] < 0 || kuhn_try(owner[j], adj, owner, seen)) { owner[j] = i; return true; }
  }
  return false;
}
bool has_pm(u16 rowset, const u16* adj) {
  int owner[12];
  std::fill(owner, owner + 12, -1);
  for (u16 r = rowset; r; r &= r - 1) {
    u16 seen = 0;
    if (!kuhn_try(std::countr_zero(r), adj, owner, seen)) return false;
  }
  return true;
}

bool survives(u32 h, const std::vector<uint8_t>& alive) {
  int S[12], Tt[12], ns = 0, nt = 0;
  for (int b = 0; b < 24; ++b) (h >> b & 1 ? S[ns++] : Tt[nt++]) = b;
  static thread_local u16 comp[12][12][12];
  std::memset(comp, 0, sizeof comp);
  for (int i = 0; i < 12; ++i)
    for (int k = i + 1; k < 12; ++k) {
      const u32 hs = h ^ (1u << S[i]) ^ (1u << S[k]);
      for (int j = 0; j < 12; ++j)
        for (int l = j + 1; l < 12; ++l) {
          if (!alive[idx_of(hs ^ (1u << Tt[j]) ^ (1u << Tt[l]))]) continue;
          comp[i][j][k] |= u16(1u << l); comp[k][l][i] |= u16(1u << j);  // (i,j)-(k,l)
          comp[i][l][k] |= u16(1u << j); comp[k][j][i] |= u16(1u << l);  // (i,l)-(k,j): same four slots
        }
    }
  u16 live[12];
  std::fill(live, live + 12, u16(0xFFF));
  for (bool changed = true; changed;) {
    changed = false;
    for (int i = 0; i < 12; ++i)
      for (u16 a = live[i]; a; a &= a - 1) {
        const int j = std::countr_zero(a);
        u16 adj[12];
        bool ok = true;
        for (int k = 0; k < 12 && ok; ++k) {
          adj[k] = k == i ? 0 : u16(comp[i][j][k] & live[k]);
          if (k != i && !adj[k]) ok = false;
          if (MUT == 3 && k == i && !(comp[i][j][k] & live[k])) ok = false;
        }
        if (ok) ok = has_pm(u16(0xFFF & ~(1u << i)), adj);
        if (!ok) { live[i] &= u16(~(1u << j)); changed = true; }
      }
  }
  return has_pm(0xFFF, live);
}

struct PeelStats { u64 initial = 0, core = 0, checks = 0; int rounds = 0; bool early = false; std::vector<u64> removed; double wall = 0; };

// alive[r] = 1 iff the canonical mask of rank r is in R; peeled in place to the core
PeelStats peel(std::vector<uint8_t>& alive, unsigned th) {
  const auto t0 = std::chrono::steady_clock::now();
  PeelStats st;
  std::vector<u32> dirty;
  for (u32 r = 0; r < NCAN; ++r) if (alive[r]) dirty.push_back(r);
  st.initial = st.core = dirty.size();
  const u32 unsat_at = MUT == 5 ? 1100 : 1024;
  while (!dirty.empty()) {
    if (st.core < unsat_at) { st.early = true; break; }
    ++st.rounds;
    std::vector<std::vector<u32>> rem(th);
    std::atomic<size_t> next{0};
    std::vector<std::thread> pool;
    for (unsigned t = 0; t < th; ++t)
      pool.emplace_back([&, t] {
        for (size_t q; (q = next.fetch_add(256)) < dirty.size();)
          for (size_t e = q; e < std::min(dirty.size(), q + 256); ++e)
            if (alive[dirty[e]] && !survives(RK->unrank(dirty[e]), alive)) rem[t].push_back(dirty[e]);
      });
    for (auto& p : pool) p.join();
    st.checks += dirty.size();
    std::vector<u32> gone;
    for (auto& v : rem) gone.insert(gone.end(), v.begin(), v.end());
    std::vector<uint8_t> mark(NCAN, 0);
    for (u32 r : gone) alive[r] = 0;
    dirty.clear();
    for (u32 r : gone) {
      const u32 h = RK->unrank(r);
      int S[12], Tt[12], ns = 0, nt = 0;
      for (int b = 0; b < 24; ++b) (h >> b & 1 ? S[ns++] : Tt[nt++]) = b;
      for (int i = 0; i < 12; ++i)
        for (int k = i + 1; k < 12; ++k)
          for (int j = 0; j < 12; ++j)
            for (int l = j + 1; l < 12; ++l) {
              const u32 x = idx_of(h ^ (1u << S[i]) ^ (1u << S[k]) ^ (1u << Tt[j]) ^ (1u << Tt[l]));
              if (MUT == 4 && alive[x]) { alive[x] = 0; continue; }
              if (alive[x] && !mark[x]) { mark[x] = 1; dirty.push_back(x); }
            }
    }
    st.removed.push_back(gone.size());
    st.core = 0;
    for (u32 r = 0; r < NCAN; ++r) st.core += alive[r];
  }
  st.wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  return st;
}

std::vector<u32> load_family(const std::string& path) {
  std::ifstream f(path);
  if (!f) fail("missing " + path);
  std::vector<u32> v;
  for (std::string s; std::getline(f, s);) {
    if (s.empty() || s[0] == '#') continue;
    const u32 h = u32(std::stoul(s, nullptr, 16));
    if (h > ALL24 || std::popcount(h) != 12) fail("bad mask " + s + " in " + path);
    v.push_back(canon(h));
  }
  std::sort(v.begin(), v.end());
  v.erase(std::unique(v.begin(), v.end()), v.end());
  return v;
}
std::vector<u32> intersect(std::vector<u32> a, const std::vector<u32>& b) {
  std::vector<u32> r;
  std::set_intersection(a.begin(), a.end(), b.begin(), b.end(), std::back_inserter(r));
  return r;
}
std::vector<uint8_t> residual(const std::vector<u32>& fam) {
  std::vector<uint8_t> a(NCAN, 1);
  for (u32 h : fam) a[RK->rank(h)] = 0;  // ranker of the unmutated canonical mask
  return a;
}

// legal cuts of a pairing Q (Q[Q[v]] = v): pairs (A_i < B_i), q = parity of crossing pairs; choice g (bit i = take
// B_i) is legal for bit b iff q ^ |g| = b (mod 2); 2,048 choices -> 1,024 canonical cuts
std::vector<u32> legal_cuts(const int* Q, int b) {
  int A[12], B[12], n = 0;
  for (int v = 0; v < 24; ++v) if (v < Q[v]) { A[n] = v; B[n] = Q[v]; ++n; }
  if (n != 12) fail("not a pairing");
  int q = 0;
  for (int i = 0; i < 12; ++i)
    for (int k = 0; k < 12; ++k) if (A[i] < A[k] && A[k] < B[i] && B[i] < B[k]) q ^= 1;
  std::vector<u32> r;
  for (u32 g = 0; g < 4096; ++g) {
    if (((std::popcount(g) & 1) ^ q) != b) continue;
    u32 h = 0;
    for (int i = 0; i < 12; ++i) h |= 1u << (g >> i & 1 ? B[i] : A[i]);
    r.push_back(canon(h));
  }
  std::sort(r.begin(), r.end());
  r.erase(std::unique(r.begin(), r.end()), r.end());
  if (r.size() != 1024) fail("legal cut count != 1024");
  return r;
}

std::string stats_json(const PeelStats& s) {
  std::ostringstream o;
  o << "{\"initial_residual\":" << s.initial << ",\"core\":" << s.core << ",\"rounds\":" << s.rounds
    << ",\"mask_checks\":" << s.checks << ",\"early_stop_lt_1024\":" << (s.early ? "true" : "false") << ",\"removed_per_round\":[";
  for (size_t i = 0; i < s.removed.size(); ++i) o << (i ? "," : "") << s.removed[i];
  o << "],\"wall_s\":" << s.wall << "}";
  return o.str();
}

void read_witness(const std::string& path, int* Q) {
  std::ifstream f(path);
  if (!f) fail("missing " + path);
  std::stringstream ss; ss << f.rdbuf();
  const std::string s = ss.str();
  const size_t p = s.find("\"witness\":[");
  if (p == std::string::npos) fail("no witness in " + path);
  size_t e = p + 11;
  for (int i = 0; i < 24; ++i) {
    size_t used = 0;
    Q[i] = std::stoi(s.substr(e), &used);
    e += used + 1;
  }
  for (int i = 0; i < 24; ++i) if (Q[i] < 0 || Q[i] > 23 || Q[i] == i || Q[Q[i]] != i) fail("witness not a pairing");
}

const int kCodes[6] = {0, 18, 28, 46, 54, 56};

int selftest(char** a, std::ostringstream& js) {
  const std::string d7 = a[0], e12 = a[1], int6 = a[2], pcd = a[3];
  const unsigned th = std::stoi(a[4]);
  int cases = 0, passed = 0, false_unsat = 0;
  bool first = true;
  js << "{\"tool\":\"indep_peel selftest\",\"mutation\":" << MUT << ",\"cases\":[";
  auto record = [&](const std::string& name, const PeelStats& st, bool ok, bool fu) {
    js << (first ? "" : ",") << "{\"case\":\"" << name << "\",\"peel\":" << stats_json(st) << ",\"ok\":" << (ok ? "true" : "false") << "}";
    first = false; ++cases; passed += ok; false_unsat += fu;
    std::fprintf(stderr, "%s ok=%d core=%llu\n", name.c_str(), int(ok), (unsigned long long)st.core);
    return ok;
  };
  const bool stop_first = MUT != 0;  // a mutation is rejected at its first failing case
  std::mt19937_64 rng(20261214);
  for (int c : kCodes) {  // planted: Good_7^BT(c) minus the bit-0 legal cuts of a random pairing
    std::vector<int> perm(24);
    for (int i = 0; i < 24; ++i) perm[i] = i;
    std::shuffle(perm.begin(), perm.end(), rng);
    int Q[24];
    for (int i = 0; i < 24; i += 2) { Q[perm[i]] = perm[i + 1]; Q[perm[i + 1]] = perm[i]; }
    const auto cuts = legal_cuts(Q, 0);
    std::vector<u32> fam = load_family(d7 + "/good_masks_code" + std::to_string(c) + ".txt"), keep;
    std::set_difference(fam.begin(), fam.end(), cuts.begin(), cuts.end(), std::back_inserter(keep));
    auto R = residual(keep);
    const auto st = peel(R, th);
    bool kept = true;
    for (u32 h : cuts) kept &= R[RK->rank(h)] != 0;
    const bool ok = kept && st.core == 1024 && !st.early;
    if (!record("planted_c" + std::to_string(c), st, ok, !kept || st.early) && stop_first) goto done;
  }
  for (int b : {5, 6})
    for (int ci = 0; ci <= 6; ++ci) {  // the 14 E012 SAT witnesses (bit 0) must keep every cut in the core
      const std::string tag = ci == 6 ? "int6" : "c" + std::to_string(kCodes[ci]);
      int Q[24];
      read_witness(pcd + "/b" + std::to_string(b) + "_" + tag + "_p0.json", Q);
      std::vector<u32> fam;
      if (ci < 6) fam = load_family(e12 + "/d" + std::to_string(b) + "/good_masks_code" + std::to_string(kCodes[ci]) + ".txt");
      else if (b == 6) fam = load_family(int6 + "/good_masks_code0.txt");
      else {
        fam = load_family(e12 + "/d5/good_masks_code0.txt");
        for (int c : kCodes) fam = intersect(fam, load_family(e12 + "/d5/good_masks_code" + std::to_string(c) + ".txt"));
      }
      const auto cuts = legal_cuts(Q, 0);
      bool outside = true;
      for (u32 h : cuts) outside &= !std::binary_search(fam.begin(), fam.end(), h);
      auto R = residual(fam);
      const auto st = peel(R, th);
      bool kept = true;
      for (u32 h : cuts) kept &= R[RK->rank(h)] != 0;
      const bool ok = outside && kept && !st.early && st.core >= 1024;
      if (!record("e012_b" + std::to_string(b) + "_" + tag, st, ok, !kept || st.early) && stop_first) goto done;
    }
  {  // full cover: every canonical mask in F -> R empty, UNSAT
    std::vector<uint8_t> R(NCAN, 0);
    const auto st = peel(R, th);
    if (!record("full_cover", st, st.core == 0, false) && stop_first) goto done;
  }
  {  // empty family: R = everything, nothing can be peeled
    std::vector<uint8_t> R(NCAN, 1);
    const auto st = peel(R, th);
    record("empty_family", st, st.core == NCAN && st.rounds == 1, st.core < NCAN);
  }
done:
  const bool pass = cases == 22 && passed == 22 && false_unsat == 0;
  js << "],\"n_cases\":" << cases << ",\"passed\":" << passed << ",\"false_unsat\":" << false_unsat
     << ",\"status\":\"" << (pass ? "PASS" : "FAIL") << "\"}";
  return 0;
}

int prove(char** a, std::ostringstream& js) {
  std::vector<u32> fam;
  std::stringstream ss(a[0]);
  std::string files = a[0];
  for (std::string p; std::getline(ss, p, ',');) {
    auto f = load_family(p);
    fam.insert(fam.end(), f.begin(), f.end());
  }
  std::sort(fam.begin(), fam.end());
  fam.erase(std::unique(fam.begin(), fam.end()), fam.end());
  const unsigned th = std::stoi(a[1]);
  auto R = residual(fam);
  const auto st = peel(R, th);
  const std::string core_out = a[3];
  if (core_out != "-") {
    std::ofstream o(core_out);
    o << "# indep_peel core (canonical hex masks, ascending)\n";
    char buf[16];
    std::vector<u32> core;
    for (u32 r = 0; r < NCAN; ++r) if (R[r]) core.push_back(RK->unrank(r));
    std::sort(core.begin(), core.end());
    for (u32 h : core) { std::snprintf(buf, sizeof buf, "%06x\n", h); o << buf; }
  }
  js << "{\"tool\":\"indep_peel prove\",\"family_files\":\"" << files << "\",\"family_size\":" << fam.size()
     << ",\"peel\":" << stats_json(st) << ",\"verdict\":\"" << (st.core < 1024 ? "UNSAT_PC" : "CORE_NONEMPTY") << "\"}";
  return 0;
}
}  // namespace ip

int main(int argc, char** argv) {
  using namespace ip;
  std::ostringstream js;
  std::string outp;
  try {
    const std::string cmd = argc > 1 ? argv[1] : "";
    if (cmd == "selftest" && argc == 9) MUT = std::stoi(argv[7]);
    static Ranker rk;
    RK = &rk;
    if (MUT == 0) {  // ranker sanity: rank/unrank are inverse bijections on all C(23,12) masks
      for (u32 r = 0; r < NCAN; r += 1) {
        const u32 h = rk.unrank(r);
        if (std::popcount(h) != 12 || (h >> 23) || rk.rank(h) != r) fail("ranker not a bijection");
      }
    }
    if (cmd == "selftest" && argc == 9) { selftest(argv + 2, js); outp = argv[8]; }
    else if (cmd == "prove" && argc == 6) { prove(argv + 2, js); outp = argv[4]; }
    else { std::fprintf(stderr, "usage: see header\n"); return 2; }
  } catch (const std::exception& e) {
    std::fprintf(stderr, "ERROR %s\n", e.what());
    return 1;
  }
  std::ofstream(outp) << js.str() << "\n";
  std::printf("%s\n", js.str().substr(0, 400).c_str());
  return 0;
}
