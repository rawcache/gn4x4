// E032-A1 po13c_nosigtab: the PO-13c nib descent / depth-1 coverage check (src/e024/po13c_nib_check.cpp, checks 1-4
// unchanged) re-run with NO Byun sigtab.bin input, mirroring the BT precedent src/e017/verify_bt10_nosigtab.cpp.
//   * The only target / move-edge table accepted is G4's clean-room table G4OBTM1 (artifacts/E028/obtm_clean_targets.bin,
//     scripts/e028_gen_obtm_targets.py: derived on cube3d and anchored to r54 through the pinned source text only).
//     The loader (E007 SigTab) reads the magic; this tool requires G4OBTM1 (tab.g4clean) and refuses every argument
//     input path (nib, table, symtab) that contains "sigtab" (any case).  The caller pins the table's sha256 (scripts/e032_sigtab_free.py).
//   * The E015 engine (build/e020/obtm52_engine.inc, verbatim) still requires LM[m] = r54 move_edges for all 36 moves
//     and the 48 symmetry centre arrays = r54 (results/E013/sym_tables.txt).  The descent check itself uses only r54
//     moves (centre ChunkTransforms + move_edges parity), the dense index and the nib: the sigtab of E024 entered only
//     through that LM equality check, which now runs against G4OBTM1.
//   5. (new, sigtab-free) TARGETS: each of the 18 G4OBTM1 literal targets decodes to a state of a depth-0 class of the
//      nib, the 18 targets cover exactly the 4 depth-0 classes, and the 18 raw ids are distinct.
// Usage: po13c_nosigtab <obtm_nib> <g4obtm1_table> <symtab> <threads> <dmax> <samples_per_depth> <seed> <out.json>
// Exit status (E035 audit hardening): 0 = PASS; 2 = FAIL (any count / histogram / descent / target mismatch; status
// "FAIL" in <out.json>); 1 = FATAL input error (missing, empty, truncated or padded nib, a target table that is not
// exactly 1,470 bytes of G4OBTM1 with permutation rows, even rho, parity-0 distinct targets, bad arguments; <out.json>
// is still written with status "FAIL" and a reason).  The file sizes and the table are checked before the nib is read.
#include "../../build/e020/obtm52_engine.inc"

#include <algorithm>
#include <array>
#include <atomic>
#include <cctype>
#include <chrono>
#include <cstdint>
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
#include <cstddef>
#include <exception>
#include <utility>

using namespace e13;
using namespace o15;

namespace {
struct Bits {
  std::vector<std::atomic<u64>> w;
  explicit Bits(u64 n) : w((n + 63) / 64) { for (auto& x : w) x.store(0, std::memory_order_relaxed); }
  bool get(u64 i) const { return (w[i >> 6].load(std::memory_order_relaxed) >> (i & 63)) & 1; }
  void set(u64 i) { w[i >> 6].fetch_or(1ull << (i & 63), std::memory_order_relaxed); }
};

template <class F>
void par(int T, u64 n, u64 grain, F f) {  // f(tid, s, e) over [0, n) in dynamic chunks
  std::atomic<u64> next{0};
  std::vector<std::thread> th;
  for (int t = 0; t < T; ++t)
    th.emplace_back([&, t] {
      for (;;) {
        const u64 s = next.fetch_add(grain);
        if (s >= n) break;
        f(t, s, std::min(n, s + grain));
      }
    });
  for (auto& x : th) x.join();
}

std::string g_out;  // set once the argument paths passed the refusal check
std::string jesc(const std::string& s) {
  std::string o;
  for (const char ch : s) {
    if (ch == '"' || ch == '\\') { o += '\\'; o += ch; }
    else if ((unsigned char)ch < 0x20) o += ' ';
    else o += ch;
  }
  return o;
}
std::streamoff file_size(const std::string& p) {
  std::ifstream f(p, std::ios::binary | std::ios::ate);
  return f ? std::streamoff(f.tellg()) : std::streamoff(-1);
}
}  // namespace

int main(int argc, char** argv) {
  try {
    require(argc == 9, "usage: po13c_nosigtab <obtm_nib> <g4obtm1_table> <symtab> <threads> <dmax> <samples> <seed> <out.json>");
    for (int a = 1; a <= 3; ++a) {  // the three input tables (nib, target table, symmetry table)
      std::string s = argv[a];
      std::transform(s.begin(), s.end(), s.begin(), [](unsigned char ch) { return char(std::tolower(ch)); });
      require(s.find("sigtab") == std::string::npos, "sigtab inputs are refused by po13c_nosigtab");
    }
    g_out = argv[8];
    const int T = std::stoi(argv[4]), dmax = std::stoi(argv[5]), nsamp = std::stoi(argv[6]);
    const u64 seed = std::stoull(argv[7]);
    require(dmax >= 2 && dmax <= 12, "dmax");
    require(T >= 1 && T <= 1024, "threads");
    require(nsamp >= 0, "samples");
    // input sizes before any work: nib = ceil(NCLS / 2) bytes; G4OBTM1 = 8 + 36*24 + 4 + 18*(8+1+24) = 1,470 bytes
    {
      const std::streamoff nb = file_size(argv[1]), tb = file_size(argv[2]), sb = file_size(argv[3]);
      require(nb >= 0, std::string("cannot open nib ") + argv[1]);
      require(nb == std::streamoff((NCLS + 1) / 2), "nib size " + std::to_string(nb) + " != " + std::to_string((NCLS + 1) / 2) + " bytes (empty, truncated or padded nib)");
      require(tb >= 0, std::string("cannot open target table ") + argv[2]);
      require(tb == 1470, "target table size " + std::to_string(tb) + " != 1470 bytes (truncated or trailing bytes)");
      require(sb > 0, std::string("missing or empty symmetry table ") + argv[3]);
    }
    Ctx X(argv[2]);
    require(X.tab.g4clean, "the target table is not G4's clean table (magic G4OBTM1)");
    {  // value ranges of the target records (the E007 loader checks LM rows only)
      std::set<u64> distinct;
      for (int t = 0; t < 18; ++t) {
        uint32_t m = 0;
        for (int i = 0; i < 24; ++i) { require(X.tab.rho[t][i] < 24, "target table: rho entry out of range"); m |= 1u << X.tab.rho[t][i]; }
        require(m == 0xFFFFFFu, "target table: rho not a permutation of 0..23");
        require(parity24(X.tab.rho[t]) == 0, "target table: rho is odd");
        const int c = X.tab.code[t];
        require(c == 0 || c == 18 || c == 28 || c == 46 || c == 54 || c == 56, "target table: code outside {0,18,28,46,54,56}");
        require((X.tab.traw[t] & 1) == 0, "target table: target parity bit set (targets are raw_encode(a, b, c, 0))");
        distinct.insert(X.tab.traw[t]);
      }
      require(distinct.size() == 18, "target table: raw target ids not distinct");
    }
    std::ostringstream js;
    js << "{\"tool\":\"po13c_nosigtab\",\"target_table_magic\":\"G4OBTM1\",\"sigtab_opened\":false,";
    build_obtm(X, js);
    load_sym(X, argv[3], js);
    verify_fast_dense(X.p, 20000);
    load_nib(X, argv[1]);
    // 5. targets: 18 distinct raw ids, each in a depth-0 class; together exactly the depth-0 classes
    std::set<u64> tcls, traw_set;
    int t_depth0 = 0;
    for (int t = 0; t < 18; ++t) {
      traw_set.insert(X.tab.traw[t]);
      const u64 id = fast_dense_id(*X.p.index, raw_decode(X.tab.traw[t]));
      t_depth0 += X.depth(id) == 0;
      tcls.insert(id);
    }
    const std::vector<std::pair<u64, std::string>> cert = {
        {12, "d1_z0"}, {16, "d1_z1"}, {27295, "d1_z2"}, {27307, "d1_z3"}, {27311, "d1_z4"},
        {362340839, "d1_z5"}, {362340847, "d1_z6"}, {362340857, "d1_z7"}, {362340861, "d1_z8"}};
    auto nb = [&](u64 id, u64* out) {
      const EnhancedState r = X.p.index->representative(id);
      for (int m = 0; m < NM; ++m) out[m] = fast_dense_id(*X.p.index, X.mv(r, m));
    };
    const auto t_all = std::chrono::steady_clock::now();
    // 1-2. layer counts and the depth-0 / depth-1 ids
    const u64 CH = 65536, NC = (NCLS + CH - 1) / CH;
    std::vector<std::array<uint32_t, 16>> cL(NC);
    std::mutex mu;
    std::vector<u64> d0, d1;
    par(T, NC, 16, [&](int, u64 s, u64 e) {
      for (u64 c = s; c < e; ++c) {
        std::array<uint32_t, 16> a{};
        const u64 s0 = c * CH, e0 = std::min<u64>(NCLS, s0 + CH);
        for (u64 i = s0; i < e0; ++i) {
          const int d = X.depth(i);
          a[d & 15]++;
          if (d <= 1) { std::lock_guard<std::mutex> g(mu); (d ? d1 : d0).push_back(i); }
        }
        cL[c] = a;
      }
    });
    std::array<u64, 16> lay{};
    for (u64 c = 0; c < NC; ++c) for (int d = 0; d < 16; ++d) lay[d] += cL[c][d];
    bool layers_ok = true;
    for (int d = 0; d < 13; ++d) layers_ok &= lay[d] == kObtm[d];
    u64 out_of_range = 0;
    for (int d = 13; d < 16; ++d) out_of_range += lay[d];
    std::sort(d0.begin(), d0.end());
    std::sort(d1.begin(), d1.end());
    std::vector<u64> missing, extra;
    for (auto& [id, tag] : cert) if (!std::binary_search(d1.begin(), d1.end(), id)) missing.push_back(id);
    for (u64 id : d1)
      if (std::find_if(cert.begin(), cert.end(), [&](auto& p) { return p.first == id; }) == cert.end()) extra.push_back(id);
    // depth-0 classes: neighbours at depth 1 (which certified classes); depth-1 classes: a depth-0 neighbour
    std::ostringstream d0js;
    u64 d0_without_d1 = 0, d1_without_d0 = 0;
    d0js << "[";
    for (size_t q = 0; q < d0.size(); ++q) {
      u64 n[NM];
      nb(d0[q], n);
      std::set<u64> up;
      for (int m = 0; m < NM; ++m) if (X.depth(n[m]) == 1) up.insert(n[m]);
      d0_without_d1 += up.empty();
      d0js << (q ? "," : "") << "{\"id\":" << d0[q] << ",\"depth1_neighbours\":[";
      size_t k = 0;
      for (u64 u : up) d0js << (k++ ? "," : "") << u;
      d0js << "]}";
    }
    d0js << "]";
    for (u64 z : d1) {
      u64 n[NM];
      nb(z, n);
      bool ok = false;
      for (int m = 0; m < NM; ++m) ok |= X.depth(n[m]) == 0;
      d1_without_d0 += !ok;
    }
    // 3. forward marking from every class at depth 0..dmax-1
    Bits M(NCLS);
    std::vector<std::array<u64, 3>> tc(T, {0, 0, 0});  // processed, marks, lipschitz violations
    const auto t_mark = std::chrono::steady_clock::now();
    par(T, NCLS, 1 << 16, [&](int t, u64 s, u64 e) {
      for (u64 i = s; i < e; ++i) {
        const int d = X.depth(i);
        if (d >= dmax) continue;
        ++tc[t][0];
        u64 n[NM];
        nb(i, n);
        for (int m = 0; m < NM; ++m) {
          const int dn = X.depth(n[m]);
          if (dn == d + 1) { M.set(n[m]); ++tc[t][1]; }
          else if (dn > d + 1) ++tc[t][2];
        }
      }
    });
    const double mark_wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_mark).count();
    u64 processed = 0, lip = 0;
    for (auto& a : tc) { processed += a[0]; lip += a[2]; }
    std::vector<std::vector<u64>> miss_t(T, std::vector<u64>(13, 0));
    par(T, NCLS, 1 << 16, [&](int t, u64 s, u64 e) {
      for (u64 i = s; i < e; ++i) {
        const int d = X.depth(i);
        if (d >= 1 && d <= dmax && !M.get(i)) ++miss_t[t][d];
      }
    });
    std::vector<u64> miss(13, 0);
    for (auto& v : miss_t) for (int d = 0; d < 13; ++d) miss[d] += v[d];
    u64 miss_tot = 0;
    for (int d = 1; d <= dmax; ++d) miss_tot += miss[d];
    // 4. spot check: neighbour-by-neighbour descent from random classes of each depth 2..dmax
    auto pick = [&](int d, u64 r) -> u64 {  // returns NCLS if the layer is shorter than published (then FAIL)
      u64 c = 0;
      while (c < NC && r >= cL[c][d]) { r -= cL[c][d]; ++c; }
      if (c >= NC) return NCLS;
      for (u64 i = c * CH; i < std::min<u64>(NCLS, (c + 1) * CH); ++i) if (X.depth(i) == d && r-- == 0) return i;
      return NCLS;
    };
    std::mt19937_64 rng(seed);
    u64 sp_tot = 0, sp_ok = 0;
    std::vector<std::array<u64, 2>> sp(dmax + 1, {0, 0});
    std::map<std::string, u64> land;
    std::ostringstream exjs;
    exjs << "[";
    int nex = 0;
    for (int d = 2; d <= dmax; ++d)
      for (int s = 0; s < nsamp; ++s) {
        const u64 id = pick(d, rng() % kObtm[d]);
        u64 cur = id;
        std::vector<int> path;
        bool ok = id < NCLS && X.depth(id) == d;
        for (int step = d; ok && step > 1; --step) {
          u64 n[NM];
          nb(cur, n);
          int mv = -1;
          for (int m = 0; m < NM && mv < 0; ++m) if (X.depth(n[m]) == step - 1) mv = m;
          if (mv < 0) { ok = false; break; }
          // re-validate the step from the representative
          const u64 again = fast_dense_id(*X.p.index, X.mv(X.p.index->representative(cur), mv));
          ok = again == n[mv];
          path.push_back(mv);
          cur = n[mv];
        }
        auto it = std::find_if(cert.begin(), cert.end(), [&](auto& p) { return p.first == cur; });
        ok = ok && int(path.size()) == d - 1 && it != cert.end();
        ++sp_tot; ++sp[d][0];
        if (ok) { ++sp_ok; ++sp[d][1]; land[it->second]++; }
        if (nex < 9 && d == dmax) {
          exjs << (nex++ ? "," : "") << "{\"id\":" << id << ",\"depth\":" << d << ",\"moves\":[";
          for (size_t k = 0; k < path.size(); ++k) exjs << (k ? "," : "") << path[k];
          exjs << "],\"end\":" << cur << "}";
        }
      }
    exjs << "]";
    const double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_all).count();
    u64 classes_1_dmax = 0;
    for (int d = 1; d <= dmax; ++d) classes_1_dmax += kObtm[d];
    js << ",\"dmax\":" << dmax << ",\"threads\":" << T << ",\"depth_counts\":[";
    for (int d = 0; d < 13; ++d) js << (d ? "," : "") << lay[d];
    js << "],\"depth_counts_equal_kObtm\":" << (layers_ok ? "true" : "false") << ",\"nib_values_out_of_range\":" << out_of_range
       << ",\"depth0_ids\":[";
    for (size_t q = 0; q < d0.size(); ++q) js << (q ? "," : "") << d0[q];
    js << "],\"depth1_ids\":[";
    for (size_t q = 0; q < d1.size(); ++q) js << (q ? "," : "") << d1[q];
    js << "],\"certified_depth1\":{";
    for (size_t q = 0; q < cert.size(); ++q) js << (q ? "," : "") << "\"" << cert[q].second << "\":" << cert[q].first;
    js << "},\"d1_missing\":[";
    for (size_t q = 0; q < missing.size(); ++q) js << (q ? "," : "") << missing[q];
    js << "],\"d1_extra\":[";
    for (size_t q = 0; q < extra.size(); ++q) js << (q ? "," : "") << extra[q];
    js << "],\"d1_ids_matched\":" << ((missing.empty() && extra.empty() && d1.size() == 9) ? "true" : "false")
       << ",\"depth0\":" << d0js.str() << ",\"depth0_without_depth1_neighbour\":" << d0_without_d1
       << ",\"depth1_without_depth0_neighbour\":" << d1_without_d0 << ",\"marked_from_classes\":" << processed
       << ",\"lipschitz_violations\":" << lip << ",\"missing_descent_by_depth\":{";
    for (int d = 1; d <= dmax; ++d) js << (d > 1 ? "," : "") << "\"" << d << "\":" << miss[d];
    js << "},\"missing_descent_total\":" << miss_tot << ",\"classes_depth1_to_dmax\":" << classes_1_dmax
       << ",\"spot_check_total\":" << sp_tot << ",\"spot_check_passed\":" << sp_ok << ",\"spot_check_by_depth\":{";
    for (int d = 2; d <= dmax; ++d) js << (d > 2 ? "," : "") << "\"" << d << "\":[" << sp[d][0] << "," << sp[d][1] << "]";
    js << "},\"spot_check_landing\":{";
    {
      size_t k = 0;
      for (auto& [t, c] : land) js << (k++ ? "," : "") << "\"" << t << "\":" << c;
    }
    js << "},\"spot_examples\":" << exjs.str() << ",\"mark_wall_s\":" << mark_wall << ",\"wall_s\":" << wall;
    const bool targets_ok = t_depth0 == 18 && traw_set.size() == 18 && tcls == std::set<u64>(d0.begin(), d0.end());
    js << ",\"targets_depth0\":\"" << t_depth0 << "/18\",\"targets_distinct_raw\":" << traw_set.size()
       << ",\"target_classes\":[";
    {
      size_t k = 0;
      for (u64 c : tcls) js << (k++ ? "," : "") << c;
    }
    js << "],\"target_classes_equal_depth0_layer\":" << (targets_ok ? "true" : "false");
    const bool pass = targets_ok && layers_ok && out_of_range == 0 && missing.empty() && extra.empty() && d0.size() == 4 && d1.size() == 9 &&
                      d0_without_d1 == 0 && d1_without_d0 == 0 && miss_tot == 0 && lip == 0 && sp_ok == sp_tot;
    js << ",\"status\":\"" << (pass ? "PASS" : "FAIL") << "\"";
    if (!pass) {
      std::string why;
      if (!layers_ok || out_of_range) why += "nib layer histogram differs from the published counts; ";
      if (!targets_ok) why += "targets are not exactly the depth-0 layer; ";
      if (!missing.empty() || !extra.empty() || d0.size() != 4 || d1.size() != 9) why += "depth-0 / depth-1 ids differ; ";
      if (d0_without_d1 || d1_without_d0) why += "depth-0 / depth-1 adjacency; ";
      if (miss_tot) why += std::to_string(miss_tot) + " classes without a descent; ";
      if (lip) why += std::to_string(lip) + " Lipschitz violations; ";
      if (sp_ok != sp_tot) why += "spot check " + std::to_string(sp_ok) + "/" + std::to_string(sp_tot) + "; ";
      js << ",\"reason\":\"" << jesc(why) << "\"";
    }
    js << "}";
    std::ofstream(argv[8]) << js.str() << "\n";
    std::cout << js.str() << "\n";
    return pass ? 0 : 2;
  } catch (const std::exception& e) {
    std::cerr << "FATAL " << e.what() << "\n";
    if (!g_out.empty()) std::ofstream(g_out) << "{\"tool\":\"po13c_nosigtab\",\"status\":\"FAIL\",\"reason\":\"FATAL: " << jesc(e.what()) << "\"}\n";
    return 1;
  }
}
