// E012 verify_bt_bellman: independent full-quotient Bellman verification of the 4-bit BT phase-1 depth table.
// Shares ONLY the pinned r54 orbit indexing (full_orbit_index.cpp: 48 symmetries, A-orbit index, dense class index,
// ranking).  The 54 BT move tables are read from results/E012/bt_moves_r54_geom.txt, which scripts/e012_bt_verify.py
// derives from geom.py sticker geometry through the E007 centre bijection (not from r54 centre_move, and not from
// r54_bt_bfs).  For every class x (all 6,902,491,710):
//   (1) d(x) != 15 (visited);  (2) d(x) == 0 iff x is one of the 4 target classes (18 raw targets);
//   (3) d(x) > 0  =>  some BT neighbour y has d(y) == d(x) - 1   (upper bound: d_BT(x) <= d(x));
//   (4) every BT neighbour y has d(y) >= d(x) - 1                 (with an inverse-closed move set: |d(x)-d(y)| <= 1
//       on every edge, hence d(x) <= d_BT(x)).
// (1)-(4) make the table the exact BT distance; (1)-(3) alone prove D_1^BT <= max d.
// Usage: verify_bt_bellman <table.nib> <moves.txt> <threads> <out.json> [--mutate <seed> <k>]
#define main full_orbit_index_main_unused
#include "full_orbit_index.cpp"
#undef main

#include <atomic>
#include <fstream>
#include <memory>
#include <set>
#include <sstream>
#include <thread>

namespace vb {
using u64 = uint64_t;
using u32 = uint32_t;
constexpr u64 NCLS = 6902491710ull;
constexpr int NM = 54;

struct Ctx {
  std::array<Permutation, 48> sym;
  std::vector<ChunkTransform> tr;
  std::unique_ptr<AOrbitIndex> A;
  std::unique_ptr<DenseFullOrbitIndex> I;
  int par[NM];
  uint8_t dest[NM][24];
  std::vector<uint16_t> rk16, unB;
  std::vector<uint8_t> rk8, unC;
  std::set<u64> targets;
  std::unique_ptr<uint8_t[]> nib;
  int d(u64 id) const { return (nib[id >> 1] >> ((id & 1) * 4)) & 15; }
};

u32 apply(const uint8_t* dst, u32 mask) { u32 r = 0; for (; mask; mask &= mask - 1) r |= 1u << dst[std::countr_zero(mask)]; return r; }

void load_moves(Ctx& C, const std::string& path) {
  std::ifstream f(path);
  for (int m = 0; m < NM; ++m) {
    f >> C.par[m];
    u32 seen = 0;
    for (int x = 0; x < 24; ++x) { int v; f >> v; require(v >= 0 && v < 24, "dest range"); C.dest[m][x] = v; seen |= 1u << v; }
    require(seen == kFull24, "move not a permutation");
  }
  require(bool(f), "moves file short");
  // inverse closure (exact) and conjugation closure under the 48 r54 symmetries (as slot maps, equal parity)
  std::array<std::array<uint8_t, 24>, 48> sd;
  for (int s = 0; s < 48; ++s) for (int p = 0; p < 24; ++p) sd[s][C.sym[s][p]] = p;
  for (int m = 0; m < NM; ++m) {
    bool inv = false;
    for (int k = 0; k < NM && !inv; ++k) {
      bool e = C.par[k] == C.par[m];
      for (int x = 0; x < 24 && e; ++x) e = C.dest[k][C.dest[m][x]] == x;
      inv = e;
    }
    require(inv, "move set not inverse-closed");
    for (int s = 0; s < 48; ++s) {
      bool ok = false;
      for (int k = 0; k < NM && !ok; ++k) {
        if (C.par[k] != C.par[m]) continue;
        for (int t = 0; t < 48 && !ok; ++t) {
          bool e = true;
          for (int x = 0; x < 24 && e; ++x) e = C.dest[m][sd[s][x]] == sd[t][C.dest[k][x]];
          ok = e;
        }
      }
      require(ok, "move set not closed under symmetry conjugation");
    }
  }
}

struct Result {
  u64 hist[16] = {}, unvisited = 0, zero_not_target = 0, target_not_zero = 0, no_down = 0, gap = 0, edges = 0;
  std::vector<u64> bad;
};

void check_orbit(const Ctx& C, int o, Result& R) {
  const u64 lo = C.I->offsets[o], n = C.I->offsets[o + 1] - lo;
  const OrbitBlock& B = C.I->blocks[o];
  const u32 a = C.A->representatives[o];
  int Out[16], In[8];
  for (int p = 0, i = 0, j = 0; p < 24; ++p) (a >> p & 1) ? (void)(In[i++] = p) : (void)(Out[j++] = p);
  std::vector<u32> pk(n);
  std::vector<uint8_t> dx(n), down(n, 0);
  for (u64 l = 0; l < n; ++l) {
    const u32 t = B.nontrivial ? B.local_select(u32(l)) : u32(l);
    pk[l] = (((t >> 1) / kC) << 7) | (((t >> 1) % kC) << 1) | (t & 1);
    dx[l] = C.d(lo + l);
  }
  uint16_t mb[6435];
  uint8_t mc[35];
  for (int m = 0; m < NM; ++m) {
    const u32 ma = apply(C.dest[m], a);
    const u32 rk = rank_mask(ma, 24, 8);
    const int o2 = C.A->orbit_by_rank[rk];
    const ChunkTransform& Ts = C.tr[C.A->symmetry_to_rep[rk]];
    const u32 a2 = C.A->representatives[o2];
    require(Ts(ma) == a2, "normalisation");
    int idx2[24];
    for (int p = 0, i = 0, j = 0; p < 24; ++p) idx2[p] = (a2 >> p & 1) ? i++ : j++;
    uint8_t bp[16], cp[8];
    for (int k = 0; k < 16; ++k) { const u32 q = Ts(1u << C.dest[m][Out[k]]); require(!(q & a2), "b"); bp[k] = idx2[std::countr_zero(q)]; }
    for (int k = 0; k < 8; ++k) { const u32 q = Ts(1u << C.dest[m][In[k]]); require(q & a2, "c"); cp[k] = idx2[std::countr_zero(q)]; }
    for (u32 r = 0; r < 6435; ++r) { u32 v = 0; for (u32 x = C.unB[r]; x; x &= x - 1) v |= 1u << bp[std::countr_zero(x)]; mb[r] = C.rk16[v]; }
    for (u32 r = 0; r < 35; ++r) { u32 v = 0; for (u32 x = C.unC[r]; x; x &= x - 1) v |= 1u << cp[std::countr_zero(x)]; mc[r] = C.rk8[v]; }
    const OrbitBlock& B2 = C.I->blocks[o2];
    const u64 base = C.I->offsets[o2];
    for (u64 l = 0; l < n; ++l) {
      const u32 p = pk[l];
      const u32 t2 = ((u32(mb[p >> 7]) * kC + mc[(p >> 1) & 63]) << 1) | ((p ^ C.par[m]) & 1);
      const u64 y = base + (B2.nontrivial ? B2.local_rank(B2.canonical_tail(t2)) : t2);
      const int dy = C.d(y), d0 = dx[l];
      if (dy + 1 == d0) down[l] = 1;
      if (dy + 1 < d0) { ++R.gap; if (R.bad.size() < 64) R.bad.push_back(lo + l); }
    }
    R.edges += n;
  }
  for (u64 l = 0; l < n; ++l) {
    const int d0 = dx[l];
    ++R.hist[d0];
    const bool tgt = C.targets.count(lo + l);
    if (d0 == 15) { ++R.unvisited; if (R.bad.size() < 64) R.bad.push_back(lo + l); continue; }
    if (tgt && d0 != 0) ++R.target_not_zero;
    if (d0 == 0 && !tgt) { ++R.zero_not_target; if (R.bad.size() < 64) R.bad.push_back(lo + l); }
    if (d0 > 0 && !down[l]) { ++R.no_down; if (R.bad.size() < 64) R.bad.push_back(lo + l); }
  }
}
}  // namespace vb

int main(int argc, char** argv) {
  using namespace vb;
  try {
    require(argc == 5 || argc == 8, "usage: verify_bt_bellman <table.nib> <moves.txt> <threads> <out.json> [--mutate seed k]");
    const auto t0 = std::chrono::steady_clock::now();
    Ctx C;
    C.sym = enumerate_symmetries();
    for (auto& s : C.sym) C.tr.emplace_back(s);
    C.A = std::make_unique<AOrbitIndex>(C.sym, C.tr);
    C.I = std::make_unique<DenseFullOrbitIndex>(C.tr, *C.A);
    require(C.I->total_orbits == NCLS, "class count");
    load_moves(C, argv[2]);
    C.rk16.assign(65536, 0xFFFF); C.rk8.assign(256, 0xFF); C.unB.resize(6435); C.unC.resize(35);
    for (u32 v = 0; v < 65536; ++v) if (std::popcount(v) == 8) { C.rk16[v] = relative_rank(0xFFFF, v, 8); if (C.rk16[v] < 6435) C.unB[C.rk16[v]] = v; }
    for (u32 v = 0; v < 256; ++v) if (std::popcount(v) == 4) { C.rk8[v] = relative_rank(0xFF, v, 4); if (C.rk8[v] < 35) C.unC[C.rk8[v]] = v; }
    for (int blk = 0; blk < 3; ++blk) {  // the 18 raw phase-1 targets (r54 definition) -> dense classes
      const u32 a = 0xFFu << (8 * blk);
      const auto in = selected_positions(a), out = selected_positions(kFull24 ^ a);
      for (u32 cr : {0u, 9u, 14u, 23u, 27u, 28u}) C.targets.insert(C.I->dense_id({a, relative_unrank(0, out, 8), relative_unrank(cr, in, 4), 0}));
    }
    require(C.targets.size() == 4, "target classes != 4");
    C.nib.reset(new uint8_t[(NCLS + 1) / 2]);
    { std::ifstream f(argv[1], std::ios::binary); f.read((char*)C.nib.get(), (NCLS + 1) / 2); require(bool(f) && f.peek() == EOF, "table size"); }
    const unsigned th = std::stoi(argv[3]);
    std::vector<int> orbits;
    std::vector<std::pair<u64, int>> muts;
    if (argc == 8) {  // mutation test: change k random nibbles by +-1, check only the orbits that contain them
      std::mt19937_64 rng(std::stoull(argv[6]));
      const int k = std::stoi(argv[7]);
      for (int i = 0; i < k; ++i) {
        const u64 id = rng() % NCLS;
        const int d0 = C.d(id), d1 = (d0 == 0 || i % 2 == 0) ? d0 + 1 : d0 - 1;
        uint8_t& b = C.nib[id >> 1];
        b = (id & 1) ? uint8_t((b & 0x0F) | (d1 << 4)) : uint8_t((b & 0xF0) | d1);
        muts.push_back({id, d0});
        orbits.push_back(int(std::upper_bound(C.I->offsets.begin(), C.I->offsets.end(), id) - C.I->offsets.begin() - 1));
      }
      std::sort(orbits.begin(), orbits.end());
      orbits.erase(std::unique(orbits.begin(), orbits.end()), orbits.end());
    } else {
      for (int o = 0; o < kAOrbits; ++o) orbits.push_back(o);
    }
    std::vector<Result> R(th);
    std::atomic<size_t> next{0};
    std::vector<std::thread> ws;
    auto work = [&](unsigned t) { for (size_t i; (i = next.fetch_add(1)) < orbits.size();) check_orbit(C, orbits[i], R[t]); };
    for (unsigned t = 1; t < th; ++t) ws.emplace_back(work, t);
    work(0);
    for (auto& w : ws) w.join();
    Result S;
    for (auto& r : R) {
      for (int i = 0; i < 16; ++i) S.hist[i] += r.hist[i];
      S.unvisited += r.unvisited; S.zero_not_target += r.zero_not_target; S.target_not_zero += r.target_not_zero;
      S.no_down += r.no_down; S.gap += r.gap; S.edges += r.edges;
      S.bad.insert(S.bad.end(), r.bad.begin(), r.bad.end());
    }
    u64 tot = 0;
    int maxd = 0;
    for (int i = 0; i < 16; ++i) { tot += S.hist[i]; if (S.hist[i] && i < 15) maxd = i; }
    const bool full = argc == 5;
    const bool pass = S.unvisited == 0 && S.zero_not_target == 0 && S.target_not_zero == 0 && S.no_down == 0 && S.gap == 0 &&
                      (!full || (tot == NCLS && S.hist[0] == 4));
    std::ostringstream js;
    js << "{\"tool\":\"verify_bt_bellman\",\"table\":\"" << argv[1] << "\",\"moves\":\"" << argv[2] << "\",\"mode\":\""
       << (full ? "full" : "mutation") << "\",\"orbits_checked\":" << orbits.size() << ",\"classes_checked\":" << tot
       << ",\"edges_checked\":" << S.edges << ",\"histogram\":[";
    for (int i = 0; i <= maxd; ++i) js << (i ? "," : "") << S.hist[i];
    js << "],\"max_depth\":" << maxd << ",\"depth0\":" << S.hist[0] << ",\"unvisited\":" << S.unvisited
       << ",\"zero_not_target\":" << S.zero_not_target << ",\"target_not_zero\":" << S.target_not_zero
       << ",\"no_descending_neighbour\":" << S.no_down << ",\"edge_gap_gt1\":" << S.gap;
    if (!full) {
      int caught = 0;
      std::set<u64> bad(S.bad.begin(), S.bad.end());
      js << ",\"mutations\":[";
      for (size_t i = 0; i < muts.size(); ++i) {
        const bool c = bad.count(muts[i].first);
        caught += c;
        js << (i ? "," : "") << "{\"id\":" << muts[i].first << ",\"from\":" << muts[i].second << ",\"to\":" << C.d(muts[i].first)
           << ",\"caught_at_mutated_class\":" << (c ? "true" : "false") << "}";
      }
      js << "],\"caught\":" << caught << ",\"mutations_total\":" << muts.size();
    } else {
      js << ",\"status\":\"" << (pass ? "PASS" : "FAIL") << "\"";
    }
    js << ",\"wall_s\":" << std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() << "}";
    std::ofstream(argv[4]) << js.str() << "\n";
    std::cout << js.str() << "\n";
    return full ? (pass ? 0 : 1) : 0;
  } catch (const std::exception& e) {
    std::cerr << "ERROR " << e.what() << "\n";
    return 2;
  }
}
