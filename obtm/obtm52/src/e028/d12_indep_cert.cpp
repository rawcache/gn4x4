// E028-C2 d12_indep_cert: an independent, sigtab-free re-verification of depth-12 rows (12 + 5 with SS5).
// Shares NO code with build/e025/d12_good5_oracle (src/e015 / e013 / e007 engines are not included).  Built only from:
//   * r54 (third_party, read-only, compiled): EnhancedState, literal_move (36 OBTM moves), DenseFullOrbitIndex dense_id,
//     representative, raw_encode, move_edges;
//   * build/e022/indep_peel's peeler (src/e022/indep_peel.cpp before main(), included verbatim: namespace ip);
//   * G4's clean target table (magic G4OBTM1, scripts/e028_gen_obtm_targets.py), parsed here; any other table refused;
//   * the OBTM depth nib (artifacts/E015/obtm_r54_depth.nib; its 13-layer histogram is re-counted here) and the SS5
//     family files (artifacts/E026/ss5/d5/good_masks_code<c>.txt).
// Per row x0 (a depth-12 class): layered BFS over strictly descending literal moves (each distinct (state, wing label
// L) kept once per level; L' = L o LM[m]) down to depth 0; at a depth-0 state the literal target t is found by its raw
// id; signature phi = L o rho_t, code c_t, bit b = parity(x0) ^ parity(phi); signatures with b = 0 cover the canonical
// row-frame masks phi(g), g in SS5(c_t).  R = canonical balanced masks not covered; PIG iff |R| < 1,024, else
// ip::peel (indep_peel's double-exchange core peeling): PEEL iff the core is < 1,024, else CORE_NONEMPTY.  A level
// above the node cap gives ENUM_CAP (UNKNOWN, never a verdict).
//
//   d12_indep_cert <nib> <ss5_d5_dir> <clean_tab> <ids_file> <threads> <node_cap> <out.json>
#define ENHANCED_DENSE_BFS_MT_NO_MAIN
#include "enhanced_dense_bfs_mt.cpp"
#include "../../build/e028/indep_peel.inc"

#include <map>
#include <mutex>
#include <unordered_map>
// explicit standard headers (E035: no reliance on transitive includes; Linux GCC / Clang)
#include <array>
#include <atomic>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <exception>
#include <fstream>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <unordered_set>
#include <utility>
#include <vector>

namespace c28 {
using u8 = uint8_t;
using u32 = uint32_t;
using u64 = uint64_t;
using L24 = std::array<u8, 24>;
const u64 kLayer[13] = {4, 9, 41, 406, 4421, 54523, 712560, 9349475, 118573717, 1242871835ull, 4670577531ull, 860329718ull, 17470};
const int kCode[6] = {0, 18, 28, 46, 54, 56};

[[noreturn]] void die(const std::string& m) { throw std::runtime_error(m); }
void need(bool c, const std::string& m) { if (!c) die(m); }
double tnow() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
int perm_parity(const u8* p) {
  bool seen[24] = {};
  int cyc = 0;
  for (int i = 0; i < 24; ++i) {
    if (seen[i]) continue;
    ++cyc;
    for (int j = i; !seen[j]; j = p[j]) seen[j] = true;
  }
  return (24 - cyc) & 1;
}

struct Table {  // G4OBTM1: LM[36][24], u32 n = 18, n x (u64 raw, u8 code, u8 rho[24])
  u8 LM[36][24];
  u64 raw[18];
  int code[18];
  u8 rho[18][24];
  explicit Table(const std::string& p) {
    need(p.find("byun") == std::string::npos && p.find("sigtab") == std::string::npos, "refusing a sigtab / byun path");
    std::ifstream f(p, std::ios::binary);
    char mg[8];
    f.read(mg, 8);
    need(bool(f) && std::memcmp(mg, "G4OBTM1\0", 8) == 0, "not a G4OBTM1 table");
    f.read(reinterpret_cast<char*>(LM), sizeof LM);
    u32 n = 0;
    f.read(reinterpret_cast<char*>(&n), 4);
    need(n == 18, "18 targets");
    for (int t = 0; t < 18; ++t) {
      u8 c;
      f.read(reinterpret_cast<char*>(&raw[t]), 8);
      f.read(reinterpret_cast<char*>(&c), 1);
      f.read(reinterpret_cast<char*>(rho[t]), 24);
      code[t] = c;
    }
    need(bool(f), "table read");
    f.peek();
    need(f.eof(), "table trailing bytes");
  }
  int target_of(u64 r) const { for (int t = 0; t < 18; ++t) if (raw[t] == r) return t; return -1; }
};

struct Key {
  u32 a, b, c;
  u8 p;
  bool operator==(const Key& o) const { return a == o.a && b == o.b && c == o.c && p == o.p; }
};
struct KeyH { size_t operator()(const Key& k) const { return (u64(k.a) * 0x9E3779B97F4A7C15ull) ^ (u64(k.b) << 17) ^ (u64(k.c) << 5) ^ k.p; } };
struct LH { size_t operator()(const L24& l) const { u64 h = 1469598103934665603ull; for (u8 x : l) h = (h ^ x) * 1099511628211ull; return size_t(h); } };

struct Ctx {
  std::array<Permutation, 48> sym;
  std::vector<ChunkTransform> tr;
  std::unique_ptr<AOrbitIndex> ai;
  std::unique_ptr<DenseFullOrbitIndex> idx;
  LiteralMoves mv;
  std::unique_ptr<u8[]> nib;
  u64 ncls = 0;
  int depth(u64 id) const { return (nib[id >> 1] >> ((id & 1) << 2)) & 15; }
};

struct Out {
  u64 id = 0;
  int parity = 0;
  std::string v;
  u64 R = 0, sigs = 0, sigs_b1 = 0, covered = 0, core = 0, rounds = 0;
  std::vector<u64> level;
  double ms = 0, peel_ms = 0;
};

// wing-mask image under phi (bit j -> bit phi[j]) via three byte tables
struct MaskMap {
  u32 T[3][256];
  explicit MaskMap(const u8* phi) {
    for (int k = 0; k < 3; ++k)
      for (int v = 0; v < 256; ++v) {
        u32 r = 0;
        for (int j = 0; j < 8; ++j) if (v >> j & 1) r |= 1u << phi[8 * k + j];
        T[k][v] = r;
      }
  }
  u32 operator()(u32 m) const { return T[0][m & 255] | T[1][m >> 8 & 255] | T[2][m >> 16 & 255]; }
};

Out row(const Ctx& X, const Table& tab, const std::array<std::vector<u32>, 6>& F, u64 id, size_t cap) {
  Out o;
  o.id = id;
  const double t0 = tnow();
  const EnhancedState x0 = X.idx->representative(id);
  need(X.idx->dense_id(x0) == id && X.depth(id) == 12, "row is not a depth-12 class");
  o.parity = x0.parity;
  using Level = std::unordered_map<Key, std::pair<EnhancedState, std::unordered_set<L24, LH>>, KeyH>;
  Level cur;
  L24 I;
  for (int i = 0; i < 24; ++i) I[i] = u8(i);
  cur[{x0.a, x0.b, x0.c, x0.parity}] = {x0, {I}};
  o.level.push_back(1);
  for (int d = 12; d > 0; --d) {
    Level nxt;
    u64 nn = 0;
    for (auto& kv : cur) {
      const EnhancedState& s = kv.second.first;
      for (int m = 0; m < 36; ++m) {
        const EnhancedState z = X.mv.literal_move(s, m);
        if (X.depth(X.idx->dense_id(z)) != d - 1) continue;
        auto& slot = nxt[{z.a, z.b, z.c, z.parity}];
        slot.first = z;
        for (const L24& L : kv.second.second) {
          L24 L2;
          for (int i = 0; i < 24; ++i) L2[i] = L[tab.LM[m][i]];
          nn += slot.second.insert(L2).second;
        }
      }
    }
    o.level.push_back(nn);
    if (nn > cap) { o.v = "ENUM_CAP"; o.ms = 1000 * (tnow() - t0); return o; }
    cur.swap(nxt);
  }
  std::set<std::pair<int, L24>> sig;
  for (auto& kv : cur) {
    const int t = tab.target_of(raw_encode(kv.second.first));
    need(t >= 0, "depth-0 state is not a literal target");
    for (const L24& L : kv.second.second) {
      L24 phi;
      for (int i = 0; i < 24; ++i) phi[i] = L[tab.rho[t][i]];
      if ((x0.parity ^ perm_parity(phi.data())) != 0) { ++o.sigs_b1; continue; }
      int ci = -1;
      for (int k = 0; k < 6; ++k) if (kCode[k] == tab.code[t]) ci = k;
      need(ci >= 0, "target code");
      sig.insert({ci, phi});
    }
  }
  o.sigs = sig.size();
  std::vector<uint8_t> alive(ip::NCAN, 1);
  for (const auto& s : sig) {
    const MaskMap P(s.second.data());
    for (u32 g : F[s.first]) {
      const u32 h = P(g);
      alive[ip::RK->rank(ip::canon(h))] = 0;
    }
  }
  for (u32 r = 0; r < ip::NCAN; ++r) o.R += alive[r];
  o.covered = ip::NCAN - o.R;
  if (o.R < 1024) o.v = "PIG";
  else {
    const double p0 = tnow();
    const auto st = ip::peel(alive, 1);
    o.peel_ms = 1000 * (tnow() - p0);
    o.core = st.core;
    o.rounds = st.rounds;
    o.v = st.core < 1024 ? "PEEL" : "CORE_NONEMPTY";
  }
  o.ms = 1000 * (tnow() - t0);
  return o;
}
}  // namespace c28

int main(int argc, char** argv) {
  using namespace c28;
  try {
    need(argc == 8, "usage: d12_indep_cert <nib> <ss5_d5_dir> <clean_tab> <ids_file> <threads> <node_cap> <out.json>");
    const double T0 = tnow();
    const std::string nibp = argv[1], d5 = argv[2], tabp = argv[3], idsp = argv[4], outp = argv[7];
    const int th = std::stoi(argv[5]);
    const size_t cap = std::stoull(argv[6]);
    static ip::Ranker rk;
    ip::RK = &rk;
    for (u32 r = 0; r < ip::NCAN; r += 13) need(rk.rank(rk.unrank(r)) == r, "ranker");
    const Table tab(tabp);
    Ctx X;
    X.sym = enumerate_symmetries();
    for (const auto& s : X.sym) X.tr.emplace_back(s);
    X.ai = std::make_unique<AOrbitIndex>(X.sym, X.tr);
    X.idx = std::make_unique<DenseFullOrbitIndex>(X.tr, *X.ai);
    X.ncls = X.idx->total_orbits;
    std::ostringstream js;
    js << "{\"tool\":\"d12_indep_cert (src/e028/d12_indep_cert.cpp: r54 + indep_peel peeler + clean G4OBTM1 table; no G4 OBTM engine code)\"";
    // LM must be r54's literal wing action, every move; LM parity / permutation checks
    int lm_eq = 0;
    for (int m = 0; m < 36; ++m) {
      Permutation w;
      for (int i = 0; i < 24; ++i) w[i] = u8(i);
      move_edges(w, m);
      bool e = true;
      u32 seen = 0;
      for (int i = 0; i < 24; ++i) { e &= tab.LM[m][i] == w[i]; seen |= 1u << tab.LM[m][i]; }
      need(seen == 0xFFFFFFu, "LM not a permutation");
      lm_eq += e;
    }
    need(lm_eq == 36, "LM differs from r54 move_edges");
    // every target raw id decodes to a depth-0 state of the nib (checked after the nib load) and has an even rho
    for (int t = 0; t < 18; ++t) need(perm_parity(tab.rho[t]) == 0, "odd rho");
    X.nib.reset(new u8[(X.ncls + 1) / 2]);
    {
      std::ifstream f(nibp, std::ios::binary);
      f.read(reinterpret_cast<char*>(X.nib.get()), std::streamsize((X.ncls + 1) / 2));
      need(bool(f) && f.gcount() == std::streamsize((X.ncls + 1) / 2), "nib read");
      f.peek();
      need(f.eof(), "nib size");
    }
    {
      std::vector<std::array<u64, 16>> H(th);
      for (auto& h : H) h.fill(0);
      std::vector<std::thread> pool;
      for (int t = 0; t < th; ++t)
        pool.emplace_back([&, t] {
          const u64 lo = X.ncls * u64(t) / th, hi = X.ncls * u64(t + 1) / th;
          for (u64 i = lo; i < hi; ++i) ++H[t][X.depth(i)];
        });
      for (auto& p : pool) p.join();
      for (int d = 0; d < 16; ++d) {
        u64 s = 0;
        for (int t = 0; t < th; ++t) s += H[t][d];
        need(s == (d <= 12 ? kLayer[d] : 0), "nib layer histogram differs from the published counts");
      }
    }
    for (int t = 0; t < 18; ++t) {
      const EnhancedState s = raw_decode(tab.raw[t]);
      need(raw_encode(s) == tab.raw[t] && X.depth(X.idx->dense_id(s)) == 0, "target is not a depth-0 state");
    }
    js << ",\"LM_equal_r54_move_edges\":\"36/36\",\"targets_depth0\":\"18/18\",\"rho_even\":\"18/18\",\"nib_histogram_equal_published\":\"13/13\"";
    std::array<std::vector<u32>, 6> F;
    js << ",\"ss5_sizes\":[";
    for (int k = 0; k < 6; ++k) {
      F[k] = ip::load_family(d5 + "/good_masks_code" + std::to_string(kCode[k]) + ".txt");
      js << (k ? "," : "") << F[k].size();
    }
    js << "]";
    std::vector<u64> ids;
    {
      std::ifstream f(idsp);
      need(bool(f), "ids file");
      for (u64 x; f >> x;) ids.push_back(x);
    }
    js << ",\"rows\":" << ids.size() << ",\"threads\":" << th << ",\"node_cap\":" << cap << ",\"setup_s\":" << tnow() - T0;
    std::vector<Out> outs(ids.size());
    std::atomic<size_t> next{0};
    std::mutex mu;
    std::ofstream rj(outp + ".rows.jsonl");
    std::vector<std::thread> pool;
    const double w0 = tnow();
    for (int t = 0; t < th; ++t)
      pool.emplace_back([&] {
        for (size_t q; (q = next++) < ids.size();) {
          Out o = row(X, tab, F, ids[q], cap);
          std::lock_guard<std::mutex> lk(mu);
          rj << "{\"id\":" << o.id << ",\"parity\":" << o.parity << ",\"v\":\"" << o.v << "\",\"R\":" << o.R << ",\"sigs\":" << o.sigs
             << ",\"sigs_b1\":" << o.sigs_b1 << ",\"core\":" << o.core << ",\"rounds\":" << o.rounds << ",\"ms\":" << o.ms << ",\"peel_ms\":" << o.peel_ms
             << ",\"level_nodes\":[";
          for (size_t i = 0; i < o.level.size(); ++i) rj << (i ? "," : "") << o.level[i];
          rj << "]}" << std::endl;
          outs[q] = o;
        }
      });
    for (auto& p : pool) p.join();
    std::map<std::string, u64> cnt;
    for (const auto& o : outs) ++cnt[o.v];
    js << ",\"counts\":{";
    bool first = true;
    for (auto& kv : cnt) { js << (first ? "" : ",") << "\"" << kv.first << "\":" << kv.second; first = false; }
    js << "},\"wall_rows_s\":" << tnow() - w0 << ",\"wall_s\":" << tnow() - T0 << ",\"status\":\"DONE\"}";
    std::ofstream(outp) << js.str() << "\n";
    std::printf("%s\n", js.str().c_str());
    return 0;
  } catch (const std::exception& e) {
    std::fprintf(stderr, "FATAL %s\n", e.what());
    return 1;
  }
}
