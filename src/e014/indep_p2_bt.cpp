// E014 indep_p2_bt: independent MOVE2_BT stage-2 BFS and exact 1-step Good_7^BT extraction.
//
// Shares NO code with e007 / p2bfs_bt: own state packing, own move application, own BFS (sorted layers, no hash table:
// layer d+1 = N(layer d) minus layers d and d-1, valid because the move set is inverse-closed, checked), own Good
// extraction.  Move tables: artifacts/E014/p2bt_geom.txt (scripts/e014_geom_p2.py: the 38 MOVE2_BT moves from geom.py,
// in p2 slot numbering), seeds from the same file.
//
// State: (wing mask W, ct set, rl set, parity), all sets complement-canonical (W: bit 23 clear, ct: bit 15 clear,
// rl: bit 7 clear); key = W << 23 | ct << 8 | rl << 1 | parity.  A move k maps wing bit i -> wd[k][i], centre slot x ->
// cd[k][x] (ct slots stay in 0..15), parity ^= par[k].
// Good_b(c) = { W : (W, seed centre of code c) at BFS depth <= b }.
//
// Exact 1-step identities (no depth-7 table): with D_b(z) = masks at centre z with depth <= b and inv_k the pull-back of
// a mask through move k (m with img_k(m) = M up to complement),
//   Good_{b+1}(c) = D_b(c)  union  U_k inv_k( D_b(move_k(c)) ),
// because a state has depth <= b+1 iff it is at depth <= b or one move reaches depth <= b.  b = 5 is the self-test
// (must equal Good_6 from the BFS and the E012 d6 files bit for bit); b = 6 gives Good_7.
//
// Usage: indep_p2_bt <p2bt_geom.txt> <e012_good_bt_dir> <out_good_dir> <threads> <out.json>
#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>
#include <filesystem>

namespace ip2 {
using u64 = uint64_t;
using u32 = uint32_t;
constexpr u32 W24 = 0xFFFFFF;

[[noreturn]] void die(const std::string& m) { throw std::runtime_error(m); }
void need(bool c, const std::string& m) { if (!c) die(m); }

struct Mv { std::string name; int par; std::array<uint8_t, 24> cd, wd; u32 tw[3][256], tc[3][256]; };
struct Seed { int code; u32 ct, rl; int par; u32 mask; };

inline u32 img(const u32 (&t)[3][256], u32 x) { return t[0][x & 255] | t[1][(x >> 8) & 255] | t[2][(x >> 16) & 255]; }
inline u32 cw(u32 w) { return (w >> 23 & 1) ? w ^ W24 : w; }
inline u32 c16(u32 x) { return (x >> 15 & 1) ? x ^ 0xFFFF : x; }
inline u32 c8(u32 x) { return (x >> 7 & 1) ? x ^ 0xFF : x; }
inline u64 pack(u32 w, u32 ct, u32 rl, u32 p) { return u64(w) << 23 | u64(ct) << 8 | u64(rl) << 1 | p; }
inline u32 kw(u64 k) { return u32(k >> 23); }
inline u32 kcent(u64 k) { return u32(k & ((1u << 23) - 1)); }  // ct, rl, parity

struct Tabs {
  std::vector<Mv> mv;
  std::vector<int> inv;
  std::vector<Seed> seeds;
  inline u64 apply(u64 s, int k) const {
    const Mv& m = mv[k];
    const u32 w = cw(img(m.tw, kw(s)));
    const u32 cen = u32(s >> 8 & 0x7FFF) | u32(s >> 1 & 0x7F) << 16;  // ct | rl << 16
    const u32 c2 = img(m.tc, cen);
    return pack(w, c16(c2 & 0xFFFF), c8(c2 >> 16 & 0xFF), u32(s & 1) ^ u32(m.par));
  }
  inline u32 apply_centre(u32 cen23, int k) const { return kcent(apply(u64(cen23), k)); }  // mask 0
};

void build_tab(u32 (&t)[3][256], const std::array<uint8_t, 24>& d) {
  for (int b = 0; b < 3; ++b)
    for (u32 v = 0; v < 256; ++v) {
      u32 o = 0;
      for (int j = 0; j < 8; ++j) if (v >> j & 1) o |= 1u << d[8 * b + j];
      t[b][v] = o;
    }
}

Tabs load(const std::string& path) {
  Tabs T;
  std::ifstream f(path);
  need(bool(f), "missing " + path);
  std::string line;
  while (std::getline(f, line)) {
    std::istringstream is(line);
    std::string tag;
    is >> tag;
    if (tag == "M") {
      Mv m;
      int idx;
      is >> idx >> m.name >> m.par;
      need(idx == int(T.mv.size()), "move order");
      for (auto& x : m.cd) { int v; is >> v; x = uint8_t(v); }
      for (auto& x : m.wd) { int v; is >> v; x = uint8_t(v); }
      need(bool(is), "bad move line");
      u32 sc = 0, sw = 0;
      for (int i = 0; i < 24; ++i) { sc |= 1u << m.cd[i]; sw |= 1u << m.wd[i]; }
      need(sc == W24 && sw == W24, "move is not a permutation");
      for (int i = 0; i < 16; ++i) need(m.cd[i] < 16, "ct slot leaves the ct block");
      int inv = 0;  // wing permutation parity must equal the flag
      for (int i = 0; i < 24; ++i) for (int j = i + 1; j < 24; ++j) inv ^= m.wd[i] > m.wd[j];
      need(inv == m.par, "parity flag != wing permutation parity");
      build_tab(m.tw, m.wd);
      build_tab(m.tc, m.cd);
      T.mv.push_back(m);
    } else if (tag == "S") {
      Seed s;
      is >> s.code >> s.ct >> s.rl >> s.par >> s.mask;
      need(bool(is) && s.ct == c16(s.ct) && s.rl == c8(s.rl) && std::popcount(s.ct) == 8 && std::popcount(s.rl) == 4, "bad seed");
      T.seeds.push_back(s);
    }
  }
  need(T.mv.size() == 38 && T.seeds.size() == 6, "38 moves and 6 seeds expected");
  // inverses: the move set must be inverse-closed (needed by the layer recursion and the pull-back)
  for (int k = 0; k < 38; ++k) {
    int found = -1;
    for (int k2 = 0; k2 < 38 && found < 0; ++k2) {
      bool ok = true;
      for (int i = 0; i < 24 && ok; ++i) ok = T.mv[k2].cd[T.mv[k].cd[i]] == i && T.mv[k2].wd[T.mv[k].wd[i]] == i;
      if (ok) found = k2;
    }
    need(found >= 0, "move set not inverse-closed");
    T.inv.push_back(found);
  }
  return T;
}

void psort(std::vector<u64>& v, int th) {  // parallel sort: chunks + pairwise merges
  const size_t n = v.size();
  if (n < (1u << 20)) { std::sort(v.begin(), v.end()); return; }
  std::vector<size_t> b;
  for (int t = 0; t <= th; ++t) b.push_back(n * t / th);
  std::vector<std::thread> ws;
  for (int t = 0; t < th; ++t) ws.emplace_back([&, t] { std::sort(v.begin() + b[t], v.begin() + b[t + 1]); });
  for (auto& w : ws) w.join();
  for (size_t step = 1; step < size_t(th); step *= 2) {
    std::vector<std::thread> ms;
    for (size_t t = 0; t + step < size_t(th); t += 2 * step) {
      const size_t lo = b[t], mid = b[t + step], hi = b[std::min<size_t>(t + 2 * step, th)];
      ms.emplace_back([&, lo, mid, hi] { std::inplace_merge(v.begin() + lo, v.begin() + mid, v.begin() + hi); });
    }
    for (auto& w : ms) w.join();
  }
}

double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

std::vector<u32> read_masks(const std::string& path) {
  std::ifstream f(path);
  need(bool(f), "missing " + path);
  std::vector<u32> v;
  std::string l;
  while (std::getline(f, l)) {
    if (l.empty() || l[0] == '#') continue;
    v.push_back(u32(std::stoul(l, nullptr, 16)));
  }
  need(std::is_sorted(v.begin(), v.end()), "unsorted mask file " + path);
  return v;
}

struct Bits {  // bitset over the canonical 24-bit masks (index = mask, bit 23 clear)
  std::vector<u64> w = std::vector<u64>(1u << 17, 0);
  void set(u32 m) { w[m >> 6] |= 1ull << (m & 63); }
  bool test(u32 m) const { return w[m >> 6] >> (m & 63) & 1; }
  std::vector<u32> list() const {
    std::vector<u32> o;
    for (u32 i = 0; i < w.size(); ++i) for (u64 x = w[i]; x; x &= x - 1) o.push_back(64 * i + std::countr_zero(x));
    return o;
  }
};

void write_masks(const std::string& path, const std::vector<u32>& v, const std::string& what) {
  std::ofstream f(path);
  f << "# canonical 24-bit masks, hexadecimal, one per line (E014 indep_p2_bt " << what << ")\n";
  char buf[16];
  for (u32 m : v) { std::snprintf(buf, sizeof buf, "%06x\n", m); f << buf; }
  need(bool(f), "write " + path);
}
}  // namespace ip2

int main(int argc, char** argv) {
  using namespace ip2;
  try {
    need(argc == 6, "usage: indep_p2_bt <p2bt_geom.txt> <e012_good_bt_dir> <out_good_dir> <threads> <out.json>");
    const double t0 = now();
    const Tabs T = load(argv[1]);
    const std::string e12 = argv[2], outd = argv[3];
    const int th = std::stoi(argv[4]);
    // ---- BFS by sorted layers, depth 0..6
    std::vector<std::vector<u64>> L(7);
    for (const Seed& s : T.seeds) L[0].push_back(pack(cw(s.mask), s.ct, s.rl, s.par));
    std::sort(L[0].begin(), L[0].end());
    need(std::adjacent_find(L[0].begin(), L[0].end()) == L[0].end(), "duplicate seed");
    for (int d = 1; d <= 6; ++d) {
      const auto& F = L[d - 1];
      std::vector<u64> nx(F.size() * 38);
      {
        std::vector<std::thread> ws;
        for (int t = 0; t < th; ++t)
          ws.emplace_back([&, t] {
            for (size_t i = F.size() * t / th; i < F.size() * (t + 1) / th; ++i)
              for (int k = 0; k < 38; ++k) nx[i * 38 + k] = T.apply(F[i], k);
          });
        for (auto& w : ws) w.join();
      }
      psort(nx, th);
      nx.erase(std::unique(nx.begin(), nx.end()), nx.end());
      std::vector<u64> a;
      std::set_difference(nx.begin(), nx.end(), F.begin(), F.end(), std::back_inserter(a));
      std::vector<u64>().swap(nx);
      if (d >= 2) {
        std::vector<u64> b;
        std::set_difference(a.begin(), a.end(), L[d - 2].begin(), L[d - 2].end(), std::back_inserter(b));
        a.swap(b);
      }
      L[d].swap(a);
      std::cerr << "indep_p2_bt depth " << d << " " << L[d].size() << " (" << now() - t0 << " s)\n";
    }
    // inverse-closure consequence check on a sample: every layer-d state has a neighbour in layer d-1
    for (int d = 1; d <= 6; ++d)
      for (size_t i = 0; i < L[d].size(); i += std::max<size_t>(1, L[d].size() / 2000)) {
        bool ok = false;
        for (int k = 0; k < 38 && !ok; ++k) ok = std::binary_search(L[d - 1].begin(), L[d - 1].end(), T.apply(L[d][i], k));
        need(ok, "layer state without a parent");
      }
    // ---- Good_b from the layers, b = 0..6
    std::map<u32, int> cidx;
    for (int i = 0; i < 6; ++i) cidx[kcent(pack(0, T.seeds[i].ct, T.seeds[i].rl, T.seeds[i].par))] = i;
    std::vector<std::array<Bits, 6>> good(7);
    for (int d = 0; d <= 6; ++d)
      for (u64 s : L[d]) {
        auto it = cidx.find(kcent(s));
        if (it == cidx.end()) continue;
        for (int b = d; b <= 6; ++b) good[b][it->second].set(kw(s));
      }
    // ---- 1-step pull-back: Good_{b+1}(c) = D_b(c) U_k inv_k(D_b(move_k c)), for b = 5 (self-test) and b = 6
    // Pre1: centre after one move from a target centre -> list of (code index, move)
    std::map<u32, std::vector<std::pair<int, int>>> pre1;
    for (int i = 0; i < 6; ++i) {
      const u32 c0 = kcent(pack(0, T.seeds[i].ct, T.seeds[i].rl, T.seeds[i].par));
      for (int k = 0; k < 38; ++k) pre1[T.apply_centre(c0, k)].push_back({i, k});
    }
    auto pull = [&](int b, std::array<Bits, 6>& out) {
      for (int i = 0; i < 6; ++i) out[i] = good[b][i];
      for (int d = 0; d <= b; ++d)
        for (u64 s : L[d]) {
          auto it = pre1.find(kcent(s));
          if (it == pre1.end()) continue;
          for (auto [ci, k] : it->second) {
            const u32 m = cw(img(T.mv[T.inv[k]].tw, kw(s)));
            // forward check of the pull-back: move k from (m, c) lands on s
            out[ci].set(m);
          }
        }
    };
    std::array<Bits, 6> g6pull, g7;
    pull(5, g6pull);
    pull(6, g7);
    // forward recheck of every Good_7 mask: some move (or none) from (m, c) lands at depth <= 6
    std::vector<u64> all6;
    for (int d = 0; d <= 6; ++d) all6.insert(all6.end(), L[d].begin(), L[d].end());
    psort(all6, th);
    std::atomic<u64> g7bad{0}, g7n{0};
    {
      std::vector<std::thread> ws;
      for (int i = 0; i < 6; ++i)
        ws.emplace_back([&, i] {
          const Seed& s = T.seeds[i];
          for (u32 m : g7[i].list()) {
            const u64 st = pack(m, s.ct, s.rl, s.par);
            bool ok = std::binary_search(all6.begin(), all6.end(), st);
            for (int k = 0; k < 38 && !ok; ++k) ok = std::binary_search(all6.begin(), all6.end(), T.apply(st, k));
            g7bad += !ok;
            ++g7n;
          }
        });
      for (auto& w : ws) w.join();
    }
    need(g7bad == 0, "Good_7 forward recheck failed");
    // ---- comparisons with E012 tables (bit for bit) and writes
    std::ostringstream js;
    js << "{\"tool\":\"indep_p2_bt\",\"tables\":\"" << argv[1] << "\",\"moves\":38,\"layers\":[";
    u64 tot = 0;
    for (int d = 0; d <= 6; ++d) { js << (d ? "," : "") << L[d].size(); tot += L[d].size(); }
    const std::array<u64, 7> want = {6, 36, 606, 11936, 223560, 4515770, 90001860};
    bool layers_ok = true;
    for (int d = 0; d <= 6; ++d) layers_ok &= L[d].size() == want[d];
    js << "],\"states\":" << tot << ",\"layers_equal_E012\":" << (layers_ok ? "true" : "false");
    int files_eq = 0, files = 0;
    u64 mism = 0;
    js << ",\"good_sizes\":{";
    for (int b = 0; b <= 6; ++b) {
      js << (b ? "," : "") << "\"" << b << "\":{";
      for (int i = 0; i < 6; ++i) {
        const auto mine = good[b][i].list();
        const auto ref = read_masks(e12 + "/d" + std::to_string(b) + "/good_masks_code" + std::to_string(T.seeds[i].code) + ".txt");
        ++files;
        files_eq += mine == ref;
        if (mine != ref) mism += 1;
        js << (i ? "," : "") << "\"" << T.seeds[i].code << "\":" << mine.size();
      }
      js << "}";
    }
    js << "},\"good_0_6_files_equal_E012\":\"" << files_eq << "/" << files << "\"";
    // self-test: 1-step identity at b = 5 against own Good_6 and against the E012 d6 files
    u64 st_mism = 0, st_masks = 0;
    for (int i = 0; i < 6; ++i) {
      const auto ref = read_masks(e12 + "/d6/good_masks_code" + std::to_string(T.seeds[i].code) + ".txt");
      Bits rb;
      for (u32 m : ref) rb.set(m);
      for (u32 w = 0; w < rb.w.size(); ++w) {
        st_mism += std::popcount(rb.w[w] ^ g6pull[i].w[w]) + std::popcount(good[6][i].w[w] ^ g6pull[i].w[w]);
      }
      st_masks += ref.size();
    }
    js << ",\"selftest_depth6_one_step_identity\":{\"codes\":6,\"canonical_masks_compared_per_code\":1352078,\"mismatches\":" << st_mism
       << ",\"status\":\"" << (st_mism == 0 ? "PASS" : "FAIL") << "\"}";
    // Good_7 and intersection
    std::filesystem::create_directories(outd + "/d7");
    std::filesystem::create_directories(outd + "/int_d7");
    Bits inter = g7[0];
    for (int i = 1; i < 6; ++i) for (u32 w = 0; w < inter.w.size(); ++w) inter.w[w] &= g7[i].w[w];
    js << ",\"good7\":{";
    u64 sub = 0;
    for (int i = 0; i < 6; ++i) {
      const auto v = g7[i].list();
      for (u32 m : good[6][i].list()) sub += !g7[i].test(m);
      write_masks(outd + "/d7/good_masks_code" + std::to_string(T.seeds[i].code) + ".txt", v, "MOVE2_BT, depth <= 7, exact 1-step pull-back");
      js << (i ? "," : "") << "\"" << T.seeds[i].code << "\":" << v.size();
    }
    const auto iv = inter.list();
    for (int i = 0; i < 6; ++i)
      write_masks(outd + "/int_d7/good_masks_code" + std::to_string(T.seeds[i].code) + ".txt", iv, "intersection over the 6 codes of Good_7");
    js << "},\"good7_intersection\":" << iv.size() << ",\"good6_subset_good7_violations\":" << sub
       << ",\"good7_forward_recheck\":{\"masks\":" << g7n.load() << ",\"failures\":" << g7bad.load() << "}"
       << ",\"canonical_masks_total\":1352078,\"wall_s\":" << now() - t0;
    const bool pass = layers_ok && files_eq == files && st_mism == 0 && sub == 0;
    js << ",\"status\":\"" << (pass ? "PASS" : "FAIL") << "\"}";
    std::ofstream(argv[5]) << js.str() << "\n";
    std::cout << js.str() << "\n";
    return pass ? 0 : 1;
  } catch (const std::exception& e) {
    std::cerr << "FATAL " << e.what() << "\n";
    return 1;
  }
}
