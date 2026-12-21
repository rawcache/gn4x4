// E030-A2 bset_indep_enum: generalisation of src/e029/b46_indep_enum.cpp (E029-C1; same method and code, any family
// file, named options, optional single-parity output).  Original header follows.
// E029-C1 b46_indep_enum: an independent exact enumerator of B(F, s) = { wing pairings P of the 24 wing slots : no
// legal cut of P with legality bit s lies in the mask family F (closed under complement) }, both bits in ONE pass.
// Shares no code with src/e007/e007.cpp, src/e027/enum_bset.cpp or src/e028/enum_bset_fast.cpp (self-contained: no
// include beyond the C++ standard library; no r54, no G4 engine).
//
// Conventions (E007 / E027 definitions, re-implemented): a pairing is 12 pairs (lo < hi); a cut picks one end of every
// pair; its legality bit is cr(P) ^ (number of pairs cut at their hi end mod 2), cr(P) = parity of the number of
// crossing pairs (lo1 < lo2 < hi1 < hi2).  Rank of a pairing: repeatedly pair the lowest free slot i with its mate,
// digit = number of free slots below the mate other than i, radices 23, 21, ..., 1 (the format of
// artifacts/E028/b46_p<s>.u64).
//
// Method (different from E007's ballot-set search): every pairing P has exactly two "base cuts" g:
//   pi = 0: g = the set of lo ends (23 not in g);
//   pi = 1: g = the lo ends with the pair of slot 23 flipped (23 in g; 23 is the larger end of its pair).
// The legal cuts of bit s are exactly the cuts at an even number of pair flips from the base of pi = cr(P) ^ s.  So
// B(F, s) = { P : for pi = cr(P) ^ s, base g_pi(P) and all its even-flip cuts avoid F }.  The tool enumerates every
// 12-subset g of the 24 slots that is a base for some pairing (pi = 0: ballot sets; pi = 1: 23 in g and some exchange
// of 23 with an outside slot gives a ballot set) and, if g avoids F, every perfect matching of g with its complement
// whose pairs respect the base rule (pi = 0: every g-end is the smaller end; pi = 1: the same except the pair of 23)
// such that every two chosen pairs (e1, e2) keep g ^ e1 ^ e2 outside F (2-flip constraint: forward checking with
// 144-edge compatibility bitsets, most-constrained g-slot first).  At a complete matching the bit s = cr(P) ^ pi is
// computed and ALL 2,048 even-flip cuts are checked against F (Gray code); survivors are the members of B(F, s).
// Every (P, s) is generated exactly once (from the base pi = cr(P) ^ s); the result for both s comes out of one pass.
//
//   bset_indep_enum run --family F --threads T --out J [--prefix P] [--parity s] [--pilot N --seed S]
//       all base cuts (or, with --pilot, a uniform sample of N base cuts with a full-run CPU projection); writes
//       <P>_p<s>.u64 (only bit s with --parity s: leaves of the other bit skip the 2,048-cut test and are counted)
//       (with --pilot and --prefix: the sampled pairings go to <P>_sample_p<s>.u64)
//   bset_indep_enum selftest --seed S --threads T --bt-good7 F --out J
//       planted k = 0..3 for s = 0 and 1: F = all balanced 12-subsets minus every bit-s legal cut of k random pairings;
//       B(F, s) must be exactly the planted pairings and B(F, 1 - s) empty (k = 0: the full union, nothing);
//       BT Good_7(0) (E014 / E027): B must be empty for both bits.
#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <ctime>
#include <fstream>
#include <iostream>
#include <map>
#include <mutex>
#include <random>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>
// explicit standard headers (E035: no reliance on transitive includes; Linux GCC / Clang)
#include <cmath>
#include <cstddef>
#include <exception>
#include <utility>

namespace c30 {
int g_only = -1;  // --parity: only this legality bit is completed
using u32 = uint32_t;
using u64 = uint64_t;
constexpr u32 ALL = 0xFFFFFFu;

[[noreturn]] void die(const std::string& m) { throw std::runtime_error(m); }
void need(bool c, const std::string& m) { if (!c) die(m); }
double wnow() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
double cnow() { timespec ts; clock_gettime(CLOCK_THREAD_CPUTIME_ID, &ts); return ts.tv_sec + 1e-9 * ts.tv_nsec; }

struct Family {  // membership over all 2^24 masks; a mask and its complement together
  std::vector<u64> w;
  size_t lines = 0;
  Family() : w(1u << 18, 0) {}
  void add(u32 m) { for (u32 x : {m, m ^ ALL}) w[x >> 6] |= 1ull << (x & 63); }
  void del(u32 m) { for (u32 x : {m, m ^ ALL}) w[x >> 6] &= ~(1ull << (x & 63)); }
  bool has(u32 m) const { return w[m >> 6] >> (m & 63) & 1; }
};
void read_family(const std::string& p, Family& F) {
  for (const char* bad : {"byun", "sigtab", "third_party"}) need(p.find(bad) == std::string::npos, "refusing a byun / sigtab / third_party path");
  std::ifstream f(p);
  need(bool(f), "family file " + p);
  std::string s;
  while (std::getline(f, s)) {
    if (s.empty() || s[0] == '#') continue;
    const unsigned long v = std::stoul(s, nullptr, 16);
    need(v <= ALL && std::popcount(u32(v)) == 12, "family mask is not a 12-subset of 24");
    F.add(u32(v));
    ++F.lines;
  }
}

using Mate = std::array<uint8_t, 24>;
int crossing(const Mate& M) {
  int lo[12], hi[12], n = 0, c = 0;
  for (int x = 0; x < 24; ++x) if (M[x] > x) { lo[n] = x; hi[n] = M[x]; ++n; }
  for (int i = 0; i < 12; ++i)
    for (int j = 0; j < 12; ++j) c += lo[i] < lo[j] && lo[j] < hi[i] && hi[i] < hi[j];
  return c & 1;
}
u64 rank_of(const Mate& M) {
  u32 freem = ALL;
  u64 r = 0;
  for (int k = 0; k < 12; ++k) {
    const int i = std::countr_zero(freem);
    const u32 below = freem & ((1u << M[i]) - 1) & ~(1u << i);
    r = r * u64(23 - 2 * k) + u64(std::popcount(below));
    freem &= ~((1u << i) | (1u << M[i]));
  }
  return r;
}

bool ballot(u32 g) {  // g = set of smaller ends of some pairing with every pair (a in g, b not in g, a < b)
  int h = 0;
  for (int x = 0; x < 24; ++x) { h += (g >> x & 1) ? 1 : -1; if (h < 0) return false; }
  return h == 0;
}
struct Base { u32 g; uint8_t pi; };
std::vector<Base> all_bases() {
  std::vector<Base> v;
  for (u32 g = (1u << 12) - 1; g <= ALL;) {
    if (!(g >> 23 & 1)) { if (ballot(g)) v.push_back({g, 0}); }
    else {
      bool ok = false;
      for (int b = 0; b < 23 && !ok; ++b) if (!(g >> b & 1)) ok = ballot((g & ~(1u << 23)) | (1u << b));
      if (ok) v.push_back({g, 1});
    }
    const u32 c = g & (0u - g), r = g + c;  // next 12-subset (Gosper)
    if (r > ALL || r == 0) break;
    g = (((r ^ g) >> 2) / c) | r;
  }
  return v;
}

struct Set3 {
  u64 w[3] = {0, 0, 0};
  void set(int i) { w[i >> 6] |= 1ull << (i & 63); }
  bool any() const { return (w[0] | w[1] | w[2]) != 0; }
  int count() const { return std::popcount(w[0]) + std::popcount(w[1]) + std::popcount(w[2]); }
  Set3 operator&(const Set3& o) const { Set3 r; for (int k = 0; k < 3; ++k) r.w[k] = w[k] & o.w[k]; return r; }
};

struct Found { u64 rank; int s; Mate M; };

// one base cut: all pairings generated from it whose bit-s legal cuts (s = cr ^ pi) all avoid F
struct Search {
  const Family& F;
  u32 g = 0;
  int pi = 0;
  int ne = 0;
  uint8_t ea[144], eb[144];
  u32 em[144];
  Set3 from[24], compat[144];
  int pick[12];
  u64 nodes = 0, skipped = 0;
  std::vector<Found>* out = nullptr;
  explicit Search(const Family& f) : F(f) {}

  void leaf(int depth) {
    Mate M;
    M.fill(255);
    u32 flips[12];
    for (int i = 0; i < depth; ++i) { const int e = pick[i]; M[ea[e]] = eb[e]; M[eb[e]] = ea[e]; flips[i] = em[e]; }
    const int s = crossing(M) ^ pi;
    if (g_only >= 0 && s != g_only) { ++skipped; return; }
    // every even-flip cut of the base avoids F (Gray code over the 12 pairs)
    u32 h = g;
    int par = 0;
    for (u32 t = 1; t < 4096; ++t) {
      h ^= flips[std::countr_zero(t)];
      par ^= 1;
      if (par == 0 && F.has(h)) return;
    }
    out->push_back({rank_of(M), s, M});
  }
  void dfs(const Set3& allowed, u32 open, int depth) {
    ++nodes;
    if (!open) { leaf(depth); return; }
    int best = -1, bc = 1 << 20;
    for (u32 x = open; x; x &= x - 1) {
      const int a = std::countr_zero(x);
      const int c = (allowed & from[a]).count();
      if (c < bc) { bc = c; best = a; if (c == 0) return; }
    }
    const Set3 dom = allowed & from[best];
    for (int k = 0; k < 3; ++k)
      for (u64 y = dom.w[k]; y; y &= y - 1) {
        const int e = 64 * k + std::countr_zero(y);
        pick[depth] = e;
        dfs(allowed & compat[e], open & ~(1u << best), depth + 1);
      }
  }
  void run(Base b, std::vector<Found>& o) {
    out = &o;
    g = b.g;
    pi = b.pi;
    if (F.has(g)) return;  // the base itself (0 flips) is a legal cut of its bit
    ne = 0;
    for (auto& f : from) f = Set3{};
    for (int a = 0; a < 24; ++a) {
      if (!(g >> a & 1)) continue;
      for (int c = 0; c < 24; ++c) {
        if (g >> c & 1) continue;
        const bool ok = (pi == 1 && a == 23) ? true : a < c;
        if (!ok) continue;
        ea[ne] = uint8_t(a); eb[ne] = uint8_t(c); em[ne] = (1u << a) | (1u << c);
        from[a].set(ne);
        ++ne;
      }
    }
    for (int e = 0; e < ne; ++e) {
      compat[e] = Set3{};
      for (int f = 0; f < ne; ++f) {
        if (ea[f] == ea[e] || eb[f] == eb[e]) continue;
        if (!F.has(g ^ em[e] ^ em[f])) compat[e].set(f);
      }
    }
    Set3 all;
    for (int e = 0; e < ne; ++e) all.set(e);
    dfs(all, g, 0);
  }
};

struct Result { std::vector<Found> found; u64 nodes = 0, bases = 0, bases_open = 0, skipped = 0; std::vector<double> cpu; std::vector<u32> per; };

Result enumerate(const Family& F, const std::vector<Base>& B, const std::vector<size_t>& idx, int th) {
  Result R;
  R.cpu.assign(idx.size(), 0);
  R.per.assign(idx.size(), 0);
  std::atomic<size_t> next{0};
  std::atomic<u64> nodes{0}, open{0}, skipped{0};
  std::mutex mu;
  std::vector<std::thread> pool;
  for (int t = 0; t < th; ++t)
    pool.emplace_back([&] {
      Search S(F);
      std::vector<Found> loc;
      for (size_t q; (q = next++) < idx.size();) {
        const double c0 = cnow();
        const size_t before = loc.size();
        const u64 n0 = S.nodes;
        S.run(B[idx[q]], loc);
        open += S.nodes != n0;
        R.cpu[q] = cnow() - c0;
        R.per[q] = u32(loc.size() - before);
      }
      nodes += S.nodes;
      skipped += S.skipped;
      std::lock_guard<std::mutex> lk(mu);
      R.found.insert(R.found.end(), loc.begin(), loc.end());
    });
  for (auto& p : pool) p.join();
  R.nodes = nodes;
  R.skipped = skipped;
  R.bases = idx.size();
  R.bases_open = open;
  return R;
}

// independent re-check of one found pairing: all 4,096 cuts by explicit end choice, the bit-s ones must avoid F
bool recheck(const Family& F, const Mate& M, int s) {
  int lo[12], hi[12], n = 0;
  for (int x = 0; x < 24; ++x) { if (M[x] == 255 || M[M[x]] != x || M[x] == x) return false; if (M[x] > x) { lo[n] = x; hi[n] = M[x]; ++n; } }
  if (n != 12) return false;
  const int cr = crossing(M);
  for (u32 c = 0; c < 4096; ++c) {
    if ((cr ^ (std::popcount(c) & 1)) != s) continue;
    u32 m = 0;
    for (int i = 0; i < 12; ++i) m |= 1u << ((c >> i & 1) ? hi[i] : lo[i]);
    if (F.has(m)) return false;
  }
  return true;
}

std::vector<u64> ranks(const std::vector<Found>& v, int s) {
  std::vector<u64> r;
  for (const Found& f : v) if (f.s == s) r.push_back(f.rank);
  std::sort(r.begin(), r.end());
  return r;
}

Mate random_pairing(std::mt19937_64& rng) {
  std::array<int, 24> p;
  for (int i = 0; i < 24; ++i) p[i] = i;
  std::shuffle(p.begin(), p.end(), rng);
  Mate M;
  for (int i = 0; i < 12; ++i) { M[p[2 * i]] = uint8_t(p[2 * i + 1]); M[p[2 * i + 1]] = uint8_t(p[2 * i]); }
  return M;
}
std::vector<u32> legal_cuts(const Mate& M, int s) {
  int lo[12], hi[12], n = 0;
  for (int x = 0; x < 24; ++x) if (M[x] > x) { lo[n] = x; hi[n] = M[x]; ++n; }
  const int cr = crossing(M);
  std::vector<u32> v;
  for (u32 c = 0; c < 4096; ++c) {
    if ((cr ^ (std::popcount(c) & 1)) != s) continue;
    u32 m = 0;
    for (int i = 0; i < 12; ++i) m |= 1u << ((c >> i & 1) ? hi[i] : lo[i]);
    v.push_back(m);
  }
  return v;
}
}  // namespace c29

int main(int argc, char** argv) {
  using namespace c30;
  try {
    std::cout << std::unitbuf;
    need(argc >= 2, "usage: bset_indep_enum run|selftest --key value ...");
    std::string mode = argv[1];
    std::map<std::string, std::string> opt;
    for (int a = 2; a < argc; a += 2) {
      const std::string k = argv[a];
      need(k.rfind("--", 0) == 0 && a + 1 < argc, "options are --key value pairs");
      opt[k.substr(2)] = argv[a + 1];
    }
    for (auto& kv : opt) need(kv.second.find("byun") == std::string::npos && kv.second.find("sigtab") == std::string::npos && kv.second.find("third_party") == std::string::npos, "refusing a byun / sigtab / third_party path");
    auto O = [&](const std::string& k) { need(opt.count(k) > 0, "missing --" + k); return opt[k]; };
    if (mode == "run" && opt.count("pilot")) mode = "sample";
    if (opt.count("parity")) { g_only = std::stoi(opt["parity"]); need(g_only == 0 || g_only == 1, "--parity 0|1"); }
    const double T0 = wnow();
    const std::vector<Base> B = all_bases();
    u64 nb0 = 0;
    for (const Base& b : B) nb0 += b.pi == 0;
    need(nb0 == 208012, "pi = 0 bases are not the Catalan(12) = 208,012 ballot sets");
    std::ostringstream js;
    js << "{\"tool\":\"bset_indep_enum " << mode << " (src/e030/bset_indep_enum.cpp = E029 b46_indep_enum generalised; self-contained, no E007/E027/E028 code)\",\"bases\":" << B.size()
       << ",\"bases_pi0\":" << nb0 << ",\"bases_pi1\":" << B.size() - nb0;
    if (mode == "sample" || mode == "run") {
      Family F;
      read_family(O("family"), F);
      const int th = std::stoi(O("threads"));
      std::vector<size_t> idx;
      if (mode == "sample") {
        const size_t n = std::stoull(O("pilot"));
        std::mt19937_64 rng(std::stoull(O("seed")));
        std::vector<size_t> all(B.size());
        for (size_t i = 0; i < all.size(); ++i) all[i] = i;
        for (size_t i = 0; i < n; ++i) { const size_t j = i + rng() % (all.size() - i); std::swap(all[i], all[j]); idx.push_back(all[i]); }
        js << ",\"n\":" << n << ",\"seed\":" << O("seed");
      } else {
        for (size_t i = 0; i < B.size(); ++i) idx.push_back(i);
      }
      js << ",\"family\":\"" << O("family") << "\",\"family_masks\":" << F.lines << ",\"threads\":" << th << ",\"parity_only\":" << g_only;
      const double w0 = wnow();
      Result R = enumerate(F, B, idx, th);
      const double wall = wnow() - w0;
      double cpu = 0;
      for (double c : R.cpu) cpu += c;
      u64 bad = 0;
      std::set<std::pair<int, u64>> uniq;
      for (const Found& f : R.found) { bad += !recheck(F, f.M, f.s) || rank_of(f.M) != f.rank; uniq.insert({f.s, f.rank}); }
      const auto r0 = ranks(R.found, 0), r1 = ranks(R.found, 1);
      js << ",\"search_nodes\":" << R.nodes << ",\"bases_searched\":" << R.bases << ",\"bases_open\":" << R.bases_open << ",\"pairings\":[" << r0.size() << ","
         << r1.size() << "],\"distinct\":" << (uniq.size() == R.found.size() ? "true" : "false") << ",\"recheck_failures\":" << bad << ",\"wall_s\":" << wall
         << ",\"thread_cpu_s\":" << cpu << ",\"leaves_skipped_other_bit\":" << R.skipped;
      if (mode == "sample") {
        double m = 0, m2 = 0;
        for (double c : R.cpu) { m += c; m2 += c * c; }
        m /= R.cpu.size();
        const double sd = std::sqrt(std::max(0.0, m2 / R.cpu.size() - m * m));
        js << ",\"cpu_per_base_mean_s\":" << m << ",\"cpu_per_base_sd_s\":" << sd << ",\"projected_full_cpu_s\":" << m * B.size()
           << ",\"projected_full_cpu_s_ci95\":[" << (m - 1.96 * sd / std::sqrt(double(R.cpu.size()))) * B.size() << ","
           << (m + 1.96 * sd / std::sqrt(double(R.cpu.size()))) * B.size() << "],\"note\":\"one pass gives both bits\"";
        u64 f0 = 0, f1 = 0;
        for (const Found& f : R.found) (f.s ? f1 : f0) += 1;
        js << ",\"estimate_B\":[" << double(f0) / R.bases * B.size() << "," << double(f1) / R.bases * B.size() << "]";
        if (opt.count("prefix"))  // the sampled pairings (sorted ranks per bit), e.g. for an inclusion test against another family's exact set
          for (int s = 0; s < 2; ++s) {
            const std::string p = O("prefix") + "_sample_p" + std::to_string(s) + ".u64";
            const auto& r = s ? r1 : r0;
            std::ofstream f(p, std::ios::binary);
            f.write(reinterpret_cast<const char*>(r.data()), std::streamsize(8 * r.size()));
            js << ",\"sample_file_p" << s << "\":\"" << p << "\"";
          }
      } else {
        for (int s = 0; s < 2; ++s) {
          if (g_only >= 0 && s != g_only) continue;
          const std::string p = O("prefix") + "_p" + std::to_string(s) + ".u64";
          const auto& r = s ? r1 : r0;
          std::ofstream f(p, std::ios::binary);
          f.write(reinterpret_cast<const char*>(r.data()), std::streamsize(8 * r.size()));
          js << ",\"file_p" << s << "\":\"" << p << "\"";
        }
      }
      js << ",\"status\":\"" << (bad == 0 && uniq.size() == R.found.size() ? "DONE" : "FAIL") << "\"";
    } else if (mode == "selftest") {
      need(g_only < 0, "selftest runs both bits");
      std::mt19937_64 rng(std::stoull(O("seed")));
      const int th = std::stoi(O("threads"));
      std::vector<size_t> idx(B.size());
      for (size_t i = 0; i < idx.size(); ++i) idx[i] = i;
      int pass = 0, cases = 0;
      js << ",\"planted\":[";
      for (int s = 0; s < 2; ++s)
        for (int k = 0; k <= 3; ++k) {
          Family F;
          for (u32 g = (1u << 12) - 1; g <= ALL;) {
            F.add(g);
            const u32 c = g & (0u - g), r = g + c;
            if (r > ALL || r == 0) break;
            g = (((r ^ g) >> 2) / c) | r;
          }
          std::vector<u64> want;
          for (int i = 0; i < k; ++i) {
            const Mate M = random_pairing(rng);
            for (u32 m : legal_cuts(M, s)) F.del(m);
            want.push_back(rank_of(M));
          }
          std::sort(want.begin(), want.end());
          want.erase(std::unique(want.begin(), want.end()), want.end());
          const Result R = enumerate(F, B, idx, th);
          const auto got = ranks(R.found, s), other = ranks(R.found, 1 - s);
          const bool ok = got == want && other.empty();
          pass += ok;
          ++cases;
          js << (cases > 1 ? "," : "") << "{\"s\":" << s << ",\"k\":" << k << ",\"planted\":" << want.size() << ",\"found_s\":" << got.size()
             << ",\"found_other_bit\":" << other.size() << ",\"exact\":" << (ok ? "true" : "false") << ",\"nodes\":" << R.nodes << "}";
        }
      js << "]";
      Family G;
      read_family(O("bt-good7"), G);
      const double w0 = wnow();
      const Result R = enumerate(G, B, idx, th);
      const bool bt_ok = R.found.empty();
      js << ",\"bt_good7_code0\":{\"family\":\"" << O("bt-good7") << "\",\"masks\":" << G.lines << ",\"pairings\":[" << ranks(R.found, 0).size() << ","
         << ranks(R.found, 1).size() << "],\"nodes\":" << R.nodes << ",\"wall_s\":" << wnow() - w0 << ",\"ok\":" << (bt_ok ? "true" : "false") << "}";
      js << ",\"planted_exact\":\"" << pass << "/" << cases << "\",\"status\":\"" << (pass == cases && bt_ok ? "PASS" : "FAIL") << "\"";
    } else {
      die("mode");
    }
    js << ",\"wall_total_s\":" << wnow() - T0 << "}";
    const std::string outp = O("out");
    std::ofstream(outp) << js.str() << "\n";
    std::cout << js.str() << "\n";
    return 0;
  } catch (const std::exception& e) {
    std::cerr << "FATAL " << e.what() << "\n";
    return 1;
  }
}
