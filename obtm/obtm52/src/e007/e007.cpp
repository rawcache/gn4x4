// E007 tool: exact partial phase-1 ball, all-shortest-word signature DP for depth-12 rows, pulled-back good-mask
// unions (residual counts), phase-2 good-mask BFS, and cut-legality transport checks.
//
// Shared (read-only, pinned) dependencies: r54 enhanced_dense_bfs_mt.cpp / full_orbit_index.cpp (phase-1 coordinate,
// dense symmetry-class index, literal 36-move action) and Byun's sigtab.bin (wing-label move tables LM, the 18 literal
// targets with centre code and finish relabelling rho).  Everything else (BFS driver, DP, unions, phase-2 BFS port,
// matching/cut semantics) is written here.
//
// Conventions (as in Byun chk11.cpp): word w = m1..mk applied left to right with literal_move; L = LM[m1]o...oLM[mk]
// (L'[i] = L[LM[m][i]]); at literal target t the signature is phi[i] = L[rho_t[i]], code c_t, bit b = par ^ parity(phi).
// A matching P in the row frame is covered by signature s at budget k iff Q' = phi^-1(P) has a cut legal for s.b whose
// canonical mask is in Good_k(c).  A cut mask m of Q' corresponds to the row-frame mask phi(m) (bit j -> bit phi[j]).
#define ENHANCED_DENSE_BFS_MT_NO_MAIN
#include "enhanced_dense_bfs_mt.cpp"

#include <cstring>
#include <fstream>
#include <map>
#include <random>
#include <sstream>
#include <unordered_set>
#include <functional>
#include <pthread.h>
#ifdef __APPLE__
#include <sys/qos.h>  // macOS only: QoS class hint for the bench workers (no-op elsewhere)
#endif
#include <mutex>
#include <atomic>
// explicit standard headers (E035: no reliance on transitive includes; Linux GCC / Clang)
#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <iostream>
#include <memory>
#include <set>
#include <string>
#include <thread>
#include <utility>
#include <vector>

namespace e7 {
using P24 = std::array<uint8_t, 24>;
constexpr uint32_t FULL = (1u << 24) - 1;
constexpr std::array<uint64_t, 13> kHist = {4, 9, 41, 406, 4421, 54523, 712560, 9349475, 118573717,
                                            1242871835, 4670577531ull, 860329718, 17470};
const int kCodes[6] = {0, 18, 28, 46, 54, 56};

int parity24(const uint8_t* p) {
  bool seen[24] = {};
  int cyc = 0;
  for (int i = 0; i < 24; ++i)
    if (!seen[i]) { ++cyc; for (int j = i; !seen[j]; j = p[j]) seen[j] = true; }
  return (24 - cyc) & 1;
}

struct SigTab {
  uint8_t LM[36][24];
  uint64_t traw[18];
  uint8_t code[18], rho[18][24];
  bool g4clean = false;  // true iff the file is G4's clean-room table (scripts/e028_gen_obtm_targets.py, magic G4OBTM1)
  explicit SigTab(const std::string& path) {
    std::ifstream f(path, std::ios::binary);
    char magic[8] = {};
    f.read(magic, 8);
    g4clean = std::memcmp(magic, "G4OBTM1", 8) == 0;  // includes the trailing NUL
    require(g4clean || std::memcmp(magic, "SIGTAB1", 7) == 0, "sigtab magic");
    f.read(reinterpret_cast<char*>(LM), sizeof LM);
    uint32_t n = 0;
    f.read(reinterpret_cast<char*>(&n), 4);
    require(n == 18, "18 targets");
    for (int i = 0; i < 18; ++i) {
      uint8_t rec[25];
      f.read(reinterpret_cast<char*>(&traw[i]), 8);
      f.read(reinterpret_cast<char*>(rec), 25);
      code[i] = rec[0];
      std::memcpy(rho[i], rec + 1, 24);
    }
    require(bool(f), "sigtab read");
    for (int m = 0; m < 36; ++m) {
      uint32_t s = 0;
      for (int i = 0; i < 24; ++i) s |= 1u << LM[m][i];
      require(s == FULL, "LM not a permutation");
    }
  }
  int target_of(uint64_t raw) const {
    for (int i = 0; i < 18; ++i) if (traw[i] == raw) return i;
    return -1;
  }
};

// Good-mask family file: canonical 24-bit masks (min(h, ~h)), hex, '#' comments.
std::vector<uint32_t> load_masks(const std::string& path) {
  std::ifstream f(path);
  require(bool(f), "mask file missing: " + path);
  std::vector<uint32_t> v;
  std::string l;
  while (std::getline(f, l)) {
    if (l.empty() || l[0] == '#') continue;
    const uint32_t m = std::stoul(l, nullptr, 16);
    require(std::popcount(m) == 12 && m == std::min(m, m ^ FULL), "mask not canonical balanced");
    v.push_back(m);
  }
  std::sort(v.begin(), v.end());
  require(std::adjacent_find(v.begin(), v.end()) == v.end(), "duplicate mask");
  return v;
}

struct Families {  // fam[budget][code index]
  std::map<int, std::array<std::vector<uint32_t>, 6>> fam;
  void load(int budget, const std::string& dir) {
    for (int ci = 0; ci < 6; ++ci)
      fam[budget][ci] = load_masks(dir + "/good_masks_code" + std::to_string(kCodes[ci]) + ".txt");
  }
};
int code_index(int c) {
  for (int i = 0; i < 6; ++i) if (kCodes[i] == c) return i;
  fail("unknown centre code");
  return -1;
}

// ---------------------------------------------------------------- phase-1 machinery
struct P1 {
  std::array<Permutation, 48> symmetries;
  std::vector<ChunkTransform> tr;
  std::unique_ptr<AOrbitIndex> a_index;
  std::unique_ptr<DenseFullOrbitIndex> index;
  LiteralMoves moves;
  std::unique_ptr<DenseMoveEngine> engine;
  P1() {
    symmetries = enumerate_symmetries();
    for (const auto& s : symmetries) tr.emplace_back(s);
    a_index = std::make_unique<AOrbitIndex>(symmetries, tr);
    index = std::make_unique<DenseFullOrbitIndex>(tr, *a_index);
    engine = std::make_unique<DenseMoveEngine>(*index, moves, symmetries, tr);
    engine->verify(200);
  }
};

struct Ball {  // exact phase-1 ball: layer[d] sorted dense ids for d < D; member bitset for d <= D
  int D = 0;
  std::vector<std::vector<uint64_t>> layer;
  std::vector<uint64_t> words;  // membership bitset for depth <= D
  bool in_ball(uint64_t id) const { return (words[id >> 6] >> (id & 63)) & 1; }
  // exact test d(id) == d, valid for d <= D under the caller's lower bound d(id) >= d
  std::vector<uint64_t> ids;  // all classes with depth < D, sorted
  std::vector<uint8_t> dep;
  void finalize() {
    std::vector<std::pair<uint64_t, uint8_t>> v;
    for (int d = 0; d < D; ++d) for (uint64_t id : layer[d]) v.push_back({id, uint8_t(d)});
    std::sort(v.begin(), v.end());
    for (auto& [id, d] : v) { ids.push_back(id); dep.push_back(d); }
  }
  int depth_of(uint64_t id) const {  // exact depth if <= D, else -1 (meaning > D)
    if (!in_ball(id)) return -1;
    const auto it = std::lower_bound(ids.begin(), ids.end(), id);
    if (it != ids.end() && *it == id) return dep[it - ids.begin()];
    return D;
  }
};

Ball build_ball(P1& p, int D, unsigned threads) {
  Ball B;
  B.D = D;
  const uint64_t N = p.index->total_orbits;
  require(N == 6902491710ull, "class count");
  auto member = std::make_unique<AtomicDenseBitset>(N, threads);
  auto cur = std::make_unique<AtomicDenseBitset>(N, threads);
  auto nxt = std::make_unique<AtomicDenseBitset>(N, threads);
  for (uint64_t t : targets(*p.index, false)) { member->insert(t); cur->set_unique(t); }
  for (int depth = 0; depth <= D; ++depth) {
    if (depth == D) {  // count only (avoid materialising the largest layer)
      std::vector<uint64_t> cnt(threads, 0);
      parallel_ranges(threads, cur->words(), [&](unsigned th, size_t b, size_t e) {
        for (size_t w = b; w < e; ++w) cnt[th] += std::popcount(cur->load_word(w));
      });
      uint64_t total = 0;
      for (auto c : cnt) total += c;
      require(total == kHist[depth], "phase-1 layer count differs from published histogram at depth " +
                                         std::to_string(depth));
      std::cerr << "ball depth " << depth << " classes " << total << " PASS\n";
      break;
    }
    // collect layer (sorted by construction)
    std::vector<std::vector<uint64_t>> parts(threads);
    parallel_ranges(threads, cur->words(), [&](unsigned th, size_t b, size_t e) {
      for_word_bits(*cur, b, e, [&](uint64_t id) { parts[th].push_back(id); });
    });
    std::vector<uint64_t> lay;
    for (auto& q : parts) lay.insert(lay.end(), q.begin(), q.end());
    std::sort(lay.begin(), lay.end());
    require(lay.size() == kHist[depth], "phase-1 layer count differs from published histogram at depth " +
                                            std::to_string(depth));
    std::cerr << "ball depth " << depth << " classes " << lay.size() << " PASS\n";
    if (depth == D) break;
    B.layer.push_back(std::move(lay));
    parallel_ranges(threads, cur->words(), [&](unsigned, size_t b, size_t e) {
      for_word_bits(*cur, b, e, [&](uint64_t id) {
        const DecodedDense src = p.engine->decode(id);
        for (int m = 0; m < 36; ++m) {
          const uint64_t ch = p.engine->moved(src, m);
          if (member->insert(ch)) nxt->set_unique(ch);
        }
      });
    });
    cur->clear(threads);
    cur.swap(nxt);
  }
  cur.reset();
  nxt.reset();
  B.words.resize(member->words());
  for (size_t w = 0; w < B.words.size(); ++w) B.words[w] = member->load_word(w);
  member.reset();
  B.finalize();
  return B;
}

// Persisted ball: header "G4BALL01", u32 D, u64 nwords, u64 nids, then words, ids, dep.  Load re-checks the published
// layer counts (per-depth id counts and total popcount) so a corrupted file is rejected.
void save_ball(const Ball& B, const std::string& path) {
  std::ofstream f(path + ".tmp", std::ios::binary);
  f.write("G4BALL01", 8);
  const uint32_t D = B.D;
  const uint64_t nw = B.words.size(), ni = B.ids.size();
  f.write((const char*)&D, 4); f.write((const char*)&nw, 8); f.write((const char*)&ni, 8);
  f.write((const char*)B.words.data(), nw * 8);
  f.write((const char*)B.ids.data(), ni * 8);
  f.write((const char*)B.dep.data(), ni);
  require(bool(f), "ball write");
  f.close();
  std::rename((path + ".tmp").c_str(), path.c_str());
}
Ball load_ball(const std::string& path) {
  Ball B;
  std::ifstream f(path, std::ios::binary);
  char m[8];
  f.read(m, 8);
  require(std::memcmp(m, "G4BALL01", 8) == 0, "ball magic");
  uint32_t D; uint64_t nw, ni;
  f.read((char*)&D, 4); f.read((char*)&nw, 8); f.read((char*)&ni, 8);
  B.D = D;
  B.words.resize(nw); B.ids.resize(ni); B.dep.resize(ni);
  f.read((char*)B.words.data(), nw * 8);
  f.read((char*)B.ids.data(), ni * 8);
  f.read((char*)B.dep.data(), ni);
  require(bool(f), "ball read");
  uint64_t tot = 0, cnt[16] = {};
  for (uint64_t w : B.words) tot += std::popcount(w);
  for (uint8_t d : B.dep) ++cnt[d];
  uint64_t exp = 0;
  for (int d = 0; d <= int(D); ++d) exp += kHist[d];
  require(tot == exp, "ball popcount != published cumulative histogram");
  for (int d = 0; d < int(D); ++d) require(cnt[d] == kHist[d], "ball layer count mismatch");
  require(std::is_sorted(B.ids.begin(), B.ids.end()), "ball ids unsorted");
  for (uint64_t id : B.ids) require(B.in_ball(id), "ball id not in bitset");
  std::cerr << "ball loaded D=" << D << " members " << tot << " PASS\n";
  return B;
}

// Allocation-free equivalent of r54 DenseFullOrbitIndex::dense_id (same ranking conventions); verified against the
// r54 function on random literal states at start-up (verify_fast_dense) and the program aborts on any disagreement.
inline uint32_t rel_rank_fast(uint32_t container, uint32_t selected, int k) {
  uint32_t v = 0;
  int j = 0;
  for (uint32_t c = container; c; c &= c - 1, ++j) if (selected >> std::countr_zero(c) & 1) v |= 1u << j;
  const int n = 2 * k;
  const bool ref = v >> (n - 1) & 1;
  uint32_t rank = 0;
  int rem = k;
  for (int idx = n - 2; idx >= 0; --idx) if (bool(v >> idx & 1) != ref) rank += kChoose[idx][rem--];
  return rank;
}
inline uint64_t fast_dense_id(const DenseFullOrbitIndex& I, const EnhancedState& raw) {
  uint32_t a_rank = 0;
  int rem = 8;
  for (int pos = 23; pos >= 0; --pos) if (raw.a >> pos & 1) a_rank += kChoose[pos][rem--];
  const uint16_t orbit = I.a_index.orbit_by_rank[a_rank];
  const auto& T = I.transforms[I.a_index.symmetry_to_rep[a_rank]];
  const uint32_t na = T(raw.a), nb = T(raw.b), nc = T(raw.c);
  const uint32_t br = rel_rank_fast(kFull24 ^ na, nb, 8), cr = rel_rank_fast(na, nc, 4);
  const uint32_t tail = ((br * kC + cr) << 1) | raw.parity;
  const OrbitBlock& block = I.blocks[orbit];
  return I.offsets[orbit] + block.local_rank(block.canonical_tail(tail));
}
void verify_fast_dense(P1& p, int samples) {
  std::mt19937_64 rng(0x6537);
  EnhancedState x = p.index->representative(rng() % p.index->total_orbits);
  for (int i = 0; i < samples; ++i) {
    x = p.moves.literal_move(x, rng() % 36);
    if (i % 1000 == 0) x = p.index->representative(rng() % p.index->total_orbits);
    require(fast_dense_id(*p.index, x) == p.index->dense_id(x), "fast_dense_id disagrees with r54 dense_id");
  }
  std::cerr << "fast_dense_id == r54 dense_id on " << samples << " states PASS\n";
}

// ---------------------------------------------------------------- signature DP for one row
struct Node {
  uint32_t a, b, c;
  uint8_t par;
  uint8_t L[24];
  bool operator<(const Node& o) const { return std::memcmp(this, &o, sizeof(Node)) < 0; }
  bool operator==(const Node& o) const { return std::memcmp(this, &o, sizeof(Node)) == 0; }
};
static_assert(sizeof(Node) == 40);

struct Sig {
  uint8_t ci, b;
  uint8_t phi[24];
  bool operator<(const Sig& o) const { return std::memcmp(this, &o, sizeof(Sig)) < 0; }
  bool operator==(const Sig& o) const { return std::memcmp(this, &o, sizeof(Sig)) == 0; }
};

struct RowResult {
  bool ok = false;
  std::string why;
  std::vector<uint64_t> level_sizes;
  std::vector<Sig> sigs;
  int parity = 0;
  uint64_t words_checked = 0;
};

// All distinct (state, L) end nodes over ALL literal words of length exactly K from the representative of class dn
// that end at a literal target.  A child at step s is kept iff d(child) <= K - s; the test is exact when K - s <= D
// (computed ball) and skipped otherwise, so the enumeration is complete without assuming d(dn).
RowResult row_signatures(P1& p, const Ball& B, const SigTab& tab, uint64_t dn, int K, uint64_t level_cap) {
  RowResult R;
  const EnhancedState x = p.index->representative(dn);
  require(p.index->dense_id(x) == dn, "representative round trip");
  R.parity = x.parity;
  std::vector<Node> cur(1);
  Node& n0 = cur[0];
  std::memset(&n0, 0, sizeof n0);
  n0.a = x.a; n0.b = x.b; n0.c = x.c; n0.par = x.parity;
  for (int i = 0; i < 24; ++i) n0.L[i] = i;
  R.level_sizes.push_back(1);
  for (int step = 1; step <= K; ++step) {
    const int rem = K - step;  // child must satisfy d(child) <= rem
    std::vector<Node> nxt;
    nxt.reserve(std::min<size_t>(cur.size() * 8, size_t(1) << 22));
    // nodes are sorted, so equal phase-1 states (a,b,c,par) are contiguous: test each (state, move) once
    for (size_t g0 = 0; g0 < cur.size();) {
      size_t g1 = g0 + 1;
      while (g1 < cur.size() && std::memcmp(&cur[g1], &cur[g0], 13) == 0) ++g1;
      const EnhancedState y{cur[g0].a, cur[g0].b, cur[g0].c, cur[g0].par};
      for (int m = 0; m < 36; ++m) {
        const EnhancedState z = p.moves.literal_move(y, m);
        if (rem <= B.D) {
          ++R.words_checked;
          const uint64_t id = fast_dense_id(*p.index, z);
          const int dd = B.depth_of(id);
          if (dd < 0 || dd > rem) continue;
        }
        for (size_t g = g0; g < g1; ++g) {
          Node ch;
          std::memset(&ch, 0, sizeof ch);
          ch.a = z.a; ch.b = z.b; ch.c = z.c; ch.par = z.parity;
          for (int i = 0; i < 24; ++i) ch.L[i] = cur[g].L[tab.LM[m][i]];
          nxt.push_back(ch);
        }
      }
      g0 = g1;
      if (nxt.size() > 3 * level_cap) { R.why = "pre-dedup level cap exceeded at step " + std::to_string(step); return R; }
    }
    std::sort(nxt.begin(), nxt.end());
    nxt.erase(std::unique(nxt.begin(), nxt.end()), nxt.end());
    R.level_sizes.push_back(nxt.size());
    if (nxt.size() > level_cap) { R.why = "level cap exceeded at step " + std::to_string(step); return R; }
    if (nxt.empty()) { R.why = "no shortest continuation at step " + std::to_string(step); return R; }
    cur.swap(nxt);
  }
  for (const Node& nd : cur) {
    const EnhancedState y{nd.a, nd.b, nd.c, nd.par};
    const int t = tab.target_of(raw_encode(y));
    require(t >= 0, "word does not end at a literal target");
    Sig s;
    std::memset(&s, 0, sizeof s);
    s.ci = code_index(tab.code[t]);
    for (int i = 0; i < 24; ++i) s.phi[i] = nd.L[tab.rho[t][i]];
    s.b = R.parity ^ parity24(s.phi);
    R.sigs.push_back(s);
  }
  std::sort(R.sigs.begin(), R.sigs.end());
  R.sigs.erase(std::unique(R.sigs.begin(), R.sigs.end()), R.sigs.end());
  R.ok = true;
  return R;
}

// ---------------------------------------------------------------- unions
struct Union {
  std::vector<uint64_t> bits = std::vector<uint64_t>((1u << 24) / 64, 0);
  void set(uint32_t h) { bits[h >> 6] |= 1ull << (h & 63); bits[(h ^ FULL) >> 6] |= 1ull << ((h ^ FULL) & 63); }
  bool test(uint32_t h) const { return (bits[h >> 6] >> (h & 63)) & 1; }
};
const std::vector<uint32_t>& canonical_balanced() {
  static std::vector<uint32_t> v = [] {
    std::vector<uint32_t> r;
    for (uint32_t h = 0; h < (1u << 23); ++h) if (std::popcount(h) == 12) r.push_back(h);  // bit 23 clear = canonical
    require(r.size() == 1352078, "canonical balanced count");
    return r;
  }();
  return v;
}
void add_sig(Union& U, const Sig& s, const std::vector<uint32_t>& fam) {
  uint32_t T[3][256];
  for (int k = 0; k < 3; ++k) {
    T[k][0] = 0;
    for (int v = 1; v < 256; ++v) T[k][v] = T[k][v & (v - 1)] | (1u << s.phi[8 * k + std::countr_zero(unsigned(v))]);
  }
  for (uint32_t g : fam) U.set(T[0][g & 255] | T[1][(g >> 8) & 255] | T[2][g >> 16]);
}
uint64_t residual_count(const Union& U, std::vector<uint32_t>* out = nullptr) {
  uint64_t r = 0;
  for (uint32_t h : canonical_balanced())
    if (!U.test(h)) { ++r; if (out) out->push_back(h); }
  return r;
}

// ---------------------------------------------------------------- matching / cut semantics (chk11 conventions)
P24 relabel(const uint8_t* phi, const P24& P) {  // out[phi[i]] = phi[P[i]]
  P24 o{};
  for (int i = 0; i < 24; ++i) o[phi[i]] = phi[P[i]];
  return o;
}
// all cuts of matching Q with f == b (f = crossing parity ^ #larger ends), as canonical masks
std::vector<uint32_t> legal_cuts(const P24& Q, int b) {
  int A[12], Bv[12], k = 0;
  for (int v = 0; v < 24; ++v) if (v < Q[v]) { A[k] = v; Bv[k] = Q[v]; ++k; }
  int q = 0;
  for (int i = 0; i < 12; ++i)
    for (int j = i + 1; j < 12; ++j)
      q ^= int((A[i] < A[j] && A[j] < Bv[i] && Bv[i] < Bv[j]) || (A[j] < A[i] && A[i] < Bv[j] && Bv[j] < Bv[i]));
  std::vector<uint32_t> r;
  for (uint32_t g = 0; g < 4096; ++g) {
    if ((q ^ (std::popcount(g) & 1)) != b) continue;
    uint32_t h = 0;
    for (int i = 0; i < 12; ++i) h |= 1u << ((g >> i & 1) ? Bv[i] : A[i]);
    r.push_back(std::min(h, h ^ FULL));
  }
  std::sort(r.begin(), r.end());
  r.erase(std::unique(r.begin(), r.end()), r.end());
  return r;
}
P24 random_matching(std::mt19937_64& rng) {
  std::array<int, 24> v;
  for (int i = 0; i < 24; ++i) v[i] = i;
  std::shuffle(v.begin(), v.end(), rng);
  P24 m{};
  for (int i = 0; i < 24; i += 2) { m[v[i]] = v[i + 1]; m[v[i + 1]] = v[i]; }
  return m;
}
// chk11-semantics coverage of P by signature s with family fam
bool covered_chk11(const P24& P, const Sig& s, const std::unordered_set<uint32_t>& fam) {
  uint8_t inv[24];
  for (int i = 0; i < 24; ++i) inv[s.phi[i]] = i;
  const P24 Q = relabel(inv, P);
  for (uint32_t h : legal_cuts(Q, s.b)) if (fam.count(h)) return true;
  return false;
}

// ---------------------------------------------------------------- phase-2 BFS (port of r54 phase2_bfs.py)
namespace p2 {
const int MOVE2[23] = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 19, 21, 22, 23, 25};
const int PMV[36] = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
                     0, 0, 0, 1, 0, 1, 0, 0, 0, 0, 0, 0, 1, 0, 1, 0, 0, 0};
const std::vector<std::vector<std::array<int, 4>>> EC = {
    {{0, 1, 2, 3}, {12, 13, 14, 15}},
    {{11, 15, 10, 19}, {23, 3, 22, 7}},
    {{0, 11, 6, 8}, {12, 23, 18, 20}},
    {{4, 5, 6, 7}, {16, 17, 18, 19}},
    {{1, 20, 5, 21}, {13, 8, 17, 9}},
    {{2, 9, 4, 10}, {14, 21, 16, 22}},
    {{0, 1, 2, 3}, {12, 13, 14, 15}, {9, 22, 11, 20}},
    {{11, 15, 10, 19}, {23, 3, 22, 7}, {2, 16, 6, 12}},
    {{0, 11, 6, 8}, {12, 23, 18, 20}, {3, 19, 5, 13}},
    {{4, 5, 6, 7}, {16, 17, 18, 19}, {8, 23, 10, 21}},
    {{1, 20, 5, 21}, {13, 8, 17, 9}, {14, 0, 18, 4}},
    {{2, 9, 4, 10}, {14, 21, 16, 22}, {7, 15, 1, 17}}};
template <class A>
void cyc(A& a, std::array<int, 4> q, int key) {
  auto x0 = a[q[0]], x1 = a[q[1]], x2 = a[q[2]], x3 = a[q[3]];
  if (key == 0) { a[q[0]] = x3; a[q[1]] = x0; a[q[2]] = x1; a[q[3]] = x2; }
  else if (key == 1) { a[q[0]] = x2; a[q[1]] = x3; a[q[2]] = x0; a[q[3]] = x1; }
  else { a[q[0]] = x1; a[q[1]] = x2; a[q[2]] = x3; a[q[3]] = x0; }
}
uint64_t Cb[25][25];
void initC() {
  for (int i = 0; i < 25; ++i) { Cb[i][0] = Cb[i][i] = 1; }
  for (int i = 1; i < 25; ++i) for (int j = 1; j < i; ++j) Cb[i][j] = Cb[i - 1][j] + Cb[i - 1][j - 1];
}
std::vector<int> unrank(uint64_t idx, int n, int k) {
  std::vector<int> r(n, 0);
  int rr = k;
  for (int i = n - 2; i >= 0; --i)
    if (rr > 0 && idx >= Cb[i][rr]) { idx -= Cb[i][rr]; r[i] = 1; --rr; }
  require(idx == 0 && rr == 0, "p2 unrank");
  return r;
}
uint64_t rank_rel(const std::vector<int>& a, int k) {
  uint64_t idx = 0;
  int rr = k;
  for (int i = int(a.size()) - 2; i >= 0; --i)
    if (a[i] != a.back()) { idx += Cb[i][rr]; --rr; }
  require(rr == 0, "p2 rank");
  return idx;
}
uint32_t center_move(uint32_t center, int move) {
  uint32_t ct_index = center / 70, rl_code = center % 70;
  int parity = rl_code & 1;
  uint32_t rl_index = rl_code >> 1;
  auto ct = unrank(ct_index, 16, 8);
  auto rl = unrank(rl_index, 8, 4);
  parity ^= PMV[move];
  const int key = move % 3, axis = move / 3;
  switch (axis) {
    case 0: cyc(ct, {0, 1, 2, 3}, key); break;
    case 1: cyc(rl, {0, 1, 2, 3}, key); break;
    case 2: cyc(ct, {8, 9, 10, 11}, key); break;
    case 3: cyc(ct, {4, 5, 6, 7}, key); break;
    case 4: cyc(rl, {4, 5, 6, 7}, key); break;
    case 5: cyc(ct, {12, 13, 14, 15}, key); break;
    case 6: cyc(ct, {0, 1, 2, 3}, key); cyc(rl, {0, 5, 4, 1}, key); cyc(ct, {8, 9, 12, 13}, key); break;
    case 7: cyc(rl, {0, 1, 2, 3}, key); cyc(ct, {1, 15, 5, 9}, key); cyc(ct, {2, 12, 6, 10}, key); break;
    case 8: cyc(ct, {8, 9, 10, 11}, key); cyc(rl, {0, 3, 6, 5}, key); cyc(ct, {3, 2, 5, 4}, key); break;
    case 9: cyc(ct, {4, 5, 6, 7}, key); cyc(rl, {3, 2, 7, 6}, key); cyc(ct, {11, 10, 15, 14}, key); break;
    case 10: cyc(rl, {4, 5, 6, 7}, key); cyc(ct, {0, 8, 4, 14}, key); cyc(ct, {3, 11, 7, 13}, key); break;
    case 11: cyc(ct, {12, 13, 14, 15}, key); cyc(rl, {1, 4, 7, 2}, key); cyc(ct, {1, 0, 7, 6}, key); break;
    default: fail("axis");
  }
  return uint32_t(rank_rel(ct, 8) * 70 + rank_rel(rl, 4) * 2 + parity);
}
uint32_t edge_move_raw(uint32_t mask, int move) {
  std::array<int, 24> bits;
  for (int i = 0; i < 24; ++i) bits[i] = mask >> i & 1;
  for (auto& q : EC[move / 3]) cyc(bits, q, move % 3);
  uint32_t r = 0;
  for (int i = 0; i < 24; ++i) r |= uint32_t(bits[i]) << i;
  return r;
}
// returns good[b][ci] = sorted canonical masks with (mask, code) within b moves, b = 0..maxd
std::vector<std::array<std::vector<uint32_t>, 6>> bfs(int maxd) {
  initC();
  uint8_t img[23][24];
  for (int mi = 0; mi < 23; ++mi)
    for (int i = 0; i < 24; ++i) {
      const uint32_t r = edge_move_raw(1u << i, MOVE2[mi]);
      require(std::popcount(r) == 1, "p2 basis not permutation");
      img[mi][i] = std::countr_zero(r);
    }
  std::vector<std::array<uint32_t, 23>> ct_tab(6435), rl_tab(70);
  for (uint32_t c = 0; c < 6435; ++c) for (int mi = 0; mi < 23; ++mi) ct_tab[c][mi] = center_move(c * 70, MOVE2[mi]) / 70;
  for (uint32_t c = 0; c < 70; ++c) for (int mi = 0; mi < 23; ++mi) rl_tab[c][mi] = center_move(c, MOVE2[mi]) % 70;
  auto mv = [&](uint32_t mask, int mi) {
    uint32_t o = 0;
    for (uint32_t x = mask; x; x &= x - 1) o |= 1u << img[mi][std::countr_zero(x)];
    return std::min(o, o ^ FULL);
  };
  const uint32_t solved = std::min(0xFFF000u, 0xFFF000u ^ FULL);
  std::unordered_set<uint64_t> seen;
  std::vector<uint64_t> frontier;
  for (int c : kCodes) { const uint64_t s = (uint64_t(solved) << 19) | c; seen.insert(s); frontier.push_back(s); }
  std::vector<std::array<std::vector<uint32_t>, 6>> good(maxd + 1);
  auto record = [&](int d) {
    for (uint64_t s : seen) {
      const uint32_t c = s & ((1u << 19) - 1);
      for (int ci = 0; ci < 6; ++ci) if (uint32_t(kCodes[ci]) == c) good[d][ci].push_back(uint32_t(s >> 19));
    }
    for (auto& v : good[d]) std::sort(v.begin(), v.end());
  };
  record(0);
  for (int d = 1; d <= maxd; ++d) {
    std::vector<uint64_t> nx;
    for (uint64_t s : frontier) {
      const uint32_t mask = s >> 19, c = s & ((1u << 19) - 1);
      for (int mi = 0; mi < 23; ++mi) {
        const uint32_t cc = ct_tab[c / 70][mi] * 70 + rl_tab[c % 70][mi];
        const uint64_t ch = (uint64_t(mv(mask, mi)) << 19) | cc;
        if (seen.insert(ch).second) nx.push_back(ch);
      }
    }
    frontier.swap(nx);
    std::cerr << "p2 depth " << d << " new " << frontier.size() << " seen " << seen.size() << "\n";
    record(d);
  }
  return good;
}
}  // namespace p2
}  // namespace e7

namespace e7 {
std::string transport_check(const RowResult& R, Families& F, int budget, int samples, uint64_t dn, bool& pass) {
      std::mt19937_64 rng(20261214);
      long same = 0, flipped = 0, other = 0;
      for (int k = 0; k < samples; ++k) {
        const P24 P = random_matching(rng);
        const Sig& s = R.sigs[rng() % R.sigs.size()];
        uint8_t inv[24];
        for (int q = 0; q < 24; ++q) inv[s.phi[q]] = q;
        const P24 Q = relabel(inv, P);
        std::vector<uint32_t> mapped;
        for (uint32_t m : legal_cuts(Q, s.b)) {
          uint32_t h = 0;
          for (int j = 0; j < 24; ++j) if (m >> j & 1) h |= 1u << s.phi[j];
          mapped.push_back(std::min(h, h ^ FULL));
        }
        std::sort(mapped.begin(), mapped.end());
        require(mapped.size() == 1024, "legal canonical cut count != 1024");
        if (mapped == legal_cuts(P, R.parity)) ++same;
        else if (mapped == legal_cuts(P, R.parity ^ 1)) ++flipped;
        else ++other;
      }
      // coverage equivalence on random matchings (chk11 semantics vs union semantics), subset of signatures
      Union U;
      const size_t nsig = std::min<size_t>(R.sigs.size(), 64);
      std::array<std::unordered_set<uint32_t>, 6> fs;
      for (int ci = 0; ci < 6; ++ci) fs[ci] = std::unordered_set<uint32_t>(F.fam[budget][ci].begin(), F.fam[budget][ci].end());
      for (size_t k = 0; k < nsig; ++k) add_sig(U, R.sigs[k], F.fam[budget][R.sigs[k].ci]);
      long agree = 0, disagree = 0, cov = 0;
      for (int k = 0; k < samples; ++k) {
        const P24 P = random_matching(rng);
        bool a = false;
        for (size_t j = 0; j < nsig && !a; ++j) a = covered_chk11(P, R.sigs[j], fs[R.sigs[j].ci]);
        bool b = false;
        for (uint32_t h : legal_cuts(P, R.parity)) if (U.test(h)) { b = true; break; }
        (a == b ? agree : disagree)++;
        cov += a;
      }
      std::ostringstream os;
      os << "TRANSPORT dn " << dn << " signatures " << R.sigs.size() << " samples " << samples
                << " same " << same << " flipped " << flipped << " other " << other
                << " | coverage(" << nsig << " sigs) agree " << agree << " disagree " << disagree
                << " covered " << cov << "\n";
      os << ((other == 0 && flipped == 0 && disagree == 0) ? "TRANSPORT PASS" : "TRANSPORT FAIL") << "\n";
      pass = (other == 0 && flipped == 0 && disagree == 0);
      return os.str();
}
}  // namespace e7

namespace e7 {
// ---------------------------------------------------------------- exact uncovered-matching search ("PC search")
// Decides whether some perfect matching P of the 24 wing slots has ALL its legal canonical cuts (f(P,H) = par, 1,024
// canonical masks) outside the covered union U.  Completeness: for P with pairs (a_i < b_i), the all-minima cut
// lambda(P) = {a_i} and lambda2(P) = lambda(P) with the pair of vertex 0 flipped differ by one flip, so exactly one of
// them is legal (case A: q(P) == par, case B: q(P) != par).  lambda(P) is a ballot set containing 0 (Catalan(12) =
// 208,012 of them).  For each ballot set S and case we DFS over partners b_i > a_i (b_i not in S) and keep only
// partial matchings whose 2-flip legal cuts h0 ^ e_i ^ e_j are all uncovered (necessary), then verify all 2,048 legal
// cuts (h0 ^ even flips) at the leaf.  Each P is generated exactly once (S = lambda(P), case fixed by parity).
struct PCResult {
  int status = 0;  // 0 UNSAT (complete, no uncovered matching), 1 SAT, 2 UNKNOWN (node limit)
  uint64_t solutions = 0, nodes = 0, starts = 0;
  bool capped = false;
  std::vector<P24> wit;
};
const char* pc_name(int s) { return s == 0 ? "UNSAT" : s == 1 ? "SAT" : "UNKNOWN"; }

const std::vector<uint32_t>& ballot_sets() {
  static std::vector<uint32_t> v = [] {
    std::vector<uint32_t> out;
    std::function<void(int, int, int, uint32_t)> gen = [&](int pos, int ns, int nt, uint32_t S) {
      if (pos == 24) { out.push_back(S); return; }
      if (ns < 12) gen(pos + 1, ns + 1, nt, S | (1u << pos));
      if (nt < ns) gen(pos + 1, ns, nt + 1, S);
    };
    gen(0, 0, 0, 0);
    require(out.size() == 208012, "ballot set count != Catalan(12)");
    return out;
  }();
  return v;
}

int crossing_parity(const P24& P) {  // chk11 convention
  int A[12], Bv[12], k = 0;
  for (int v = 0; v < 24; ++v) if (v < P[v]) { A[k] = v; Bv[k] = P[v]; ++k; }
  int q = 0;
  for (int i = 0; i < 12; ++i)
    for (int j = i + 1; j < 12; ++j)
      q ^= int((A[i] < A[j] && A[j] < Bv[i] && Bv[i] < Bv[j]) || (A[j] < A[i] && A[i] < Bv[j] && Bv[j] < Bv[i]));
  return q;
}

PCResult pc_search(const Union& U, int par, uint64_t node_limit, uint64_t sol_cap, size_t keep = 16) {
  // DFS with forward checking: dom[a] = partners b (> a, outside the start set, unused) such that the 2-flip cut
  // h0 ^ e ^ {a,b} is uncovered for every assigned pair e.  Most-constrained unassigned minimum first.
  PCResult r;
  auto unc = [&](uint32_t h) { return !U.test(h); };
  uint32_t h0 = 0;
  int cs = 0;
  bool abort = false;
  int mate[24];
  std::vector<int> mins;
  std::function<void(uint32_t*, uint32_t, uint32_t, std::vector<uint32_t>&)> dfs =
      [&](uint32_t* dom, uint32_t unassigned, uint32_t used, std::vector<uint32_t>& em) {
        if (abort) return;
        if (++r.nodes > node_limit) { abort = true; return; }
        if (!unassigned) {
          P24 P{};
          for (int v = 0; v < 24; ++v) P[v] = mate[v];
          if ((crossing_parity(P) ^ cs) != par) return;
          uint32_t h = h0;
          int pc = 0;
          for (uint32_t g = 1; g < 4096; ++g) {
            h ^= em[std::countr_zero(g)];
            pc ^= 1;
            if (pc == 0 && !unc(h)) return;
          }
          ++r.solutions;
          if (r.wit.size() < keep) r.wit.push_back(P);
          if (r.solutions >= sol_cap) { r.capped = true; abort = true; }
          return;
        }
        int best = -1, bc = 99;
        for (uint32_t x = unassigned; x; x &= x - 1) {
          const int a = std::countr_zero(x);
          const int c = std::popcount(dom[a] & ~used);
          if (c < bc) { bc = c; best = a; }
        }
        if (bc == 0) return;
        const int a = best;
        for (uint32_t y = dom[a] & ~used; y; y &= y - 1) {
          const int bv = std::countr_zero(y);
          const uint32_t e = (1u << a) | (1u << bv);
          const uint32_t used2 = used | (1u << bv), un2 = unassigned & ~(1u << a);
          uint32_t nd[24];
          bool dead = false;
          for (uint32_t x = un2; x && !dead; x &= x - 1) {
            const int a2 = std::countr_zero(x);
            uint32_t d = 0;
            for (uint32_t z = dom[a2] & ~used2; z; z &= z - 1) {
              const int b2 = std::countr_zero(z);
              if (unc(h0 ^ e ^ (1u << a2) ^ (1u << b2))) d |= 1u << b2;
            }
            nd[a2] = d;
            dead = (d == 0);
          }
          if (dead) continue;
          mate[a] = bv; mate[bv] = a;
          em.push_back(e);
          dfs(nd, un2, used2, em);
          em.pop_back();
          if (abort) return;
        }
      };
  for (uint32_t S : ballot_sets()) {
    const uint32_t T = FULL ^ S;
    for (cs = 0; cs < 2 && !abort; ++cs) {
      for (int b0 = (cs == 0 ? 0 : 1); b0 < 24 && !abort; ++b0) {
        if (cs == 1 && (S >> b0 & 1)) continue;
        uint32_t dom[24] = {};
        uint32_t unassigned = S, used = 0;
        std::vector<uint32_t> em;
        if (cs == 0) {
          h0 = S;
          if (!unc(h0)) break;
          for (uint32_t x = S; x; x &= x - 1) {
            const int a = std::countr_zero(x);
            dom[a] = T & ~((2u << a) - 1);
          }
        } else {
          h0 = S ^ 1u ^ (1u << b0);
          if (!unc(h0)) continue;
          const uint32_t e0 = 1u | (1u << b0);
          mate[0] = b0; mate[b0] = 0;
          em.push_back(e0);
          unassigned = S & ~1u;
          used = 1u << b0;
          bool dead = false;
          for (uint32_t x = unassigned; x && !dead; x &= x - 1) {
            const int a = std::countr_zero(x);
            uint32_t d = 0;
            for (uint32_t z = T & ~used & ~((2u << a) - 1); z; z &= z - 1) {
              const int b2 = std::countr_zero(z);
              if (unc(h0 ^ e0 ^ (1u << a) ^ (1u << b2))) d |= 1u << b2;
            }
            dom[a] = d;
            dead = (d == 0);
          }
          if (dead) { ++r.starts; continue; }
        }
        ++r.starts;
        dfs(dom, unassigned, used, em);
        if (cs == 0) break;
      }
    }
    if (abort) break;
  }
  r.status = r.solutions ? 1 : (abort ? 2 : 0);
  for (const P24& P : r.wit)
    for (uint32_t h : legal_cuts(P, par)) require(!U.test(h), "PC witness has a covered legal cut");
  return r;
}

std::string pc_json(const PCResult& r) {
  std::ostringstream o;
  o << "{\"status\":\"" << pc_name(r.status) << "\",\"solutions\":" << r.solutions << ",\"capped\":"
    << (r.capped ? "true" : "false") << ",\"nodes\":" << r.nodes << ",\"starts\":" << r.starts << ",\"witness\":";
  if (r.wit.empty()) o << "null";
  else { o << "["; for (int i = 0; i < 24; ++i) o << (i ? "," : "") << int(r.wit[0][i]); o << "]"; }
  o << "}";
  return o.str();
}

void uncover(Union& U, const P24& P, int par) {  // clear all legal cuts of P (for planted tests)
  for (uint32_t h : legal_cuts(P, par)) {
    U.bits[h >> 6] &= ~(1ull << (h & 63));
    const uint32_t c = h ^ FULL;
    U.bits[c >> 6] &= ~(1ull << (c & 63));
  }
}
void fill_all(Union& U) { for (uint32_t h : canonical_balanced()) U.set(h); }

int pctest() {
  std::mt19937_64 rng(20261214);
  int fails = 0;
  auto check = [&](const char* name, bool ok) { std::cout << (ok ? "PASS " : "FAIL ") << name << "\n"; fails += !ok; };
  for (int par = 0; par < 2; ++par) {
    const P24 P1 = random_matching(rng), P2 = random_matching(rng), P3 = random_matching(rng);
    Union full; fill_all(full);
    PCResult r0 = pc_search(full, par, 1ull << 40, 1000);
    check(("full union UNSAT par" + std::to_string(par)).c_str(), r0.status == 0);
    Union u1 = full; uncover(u1, P1, par);
    PCResult r1 = pc_search(u1, par, 1ull << 40, 1000);
    check(("planted P1 found exactly once par" + std::to_string(par)).c_str(), r1.status == 1 && r1.solutions == 1 && r1.wit[0] == P1);
    Union u1n = u1; u1n.set(legal_cuts(P1, par)[517]);  // cover one legal cut -> P1 no longer uncovered
    check(("near miss (one legal cut covered) UNSAT par" + std::to_string(par)).c_str(), pc_search(u1n, par, 1ull << 40, 1000).status == 0);
    Union u1w = full; uncover(u1w, P1, par ^ 1);  // wrong-parity cuts uncovered only
    check(("wrong-parity plant not reported par" + std::to_string(par)).c_str(), pc_search(u1w, par, 1ull << 40, 1000).status == 0);
    // two splits fail separately (different pairings) but their union covers everything
    Union s1 = full; uncover(s1, P1, par);
    Union s2 = full; uncover(s2, P2, par);
    Union s12 = s1; for (size_t w = 0; w < s12.bits.size(); ++w) s12.bits[w] |= s2.bits[w];
    check(("split1 SAT, split2 SAT, union UNSAT par" + std::to_string(par)).c_str(),
          pc_search(s1, par, 1ull << 40, 10).status == 1 && pc_search(s2, par, 1ull << 40, 10).status == 1 &&
              pc_search(s12, par, 1ull << 40, 10).status == 0);
    // a common surviving pairing
    Union c1 = full; uncover(c1, P1, par); uncover(c1, P3, par);
    Union c2 = full; uncover(c2, P2, par); uncover(c2, P3, par);
    Union c12 = c1; for (size_t w = 0; w < c12.bits.size(); ++w) c12.bits[w] |= c2.bits[w];
    PCResult rc = pc_search(c12, par, 1ull << 40, 10);
    check(("common pairing survives union par" + std::to_string(par)).c_str(), rc.status == 1 && rc.solutions == 1 && rc.wit[0] == P3);
    // node limit yields UNKNOWN, never UNSAT
    Union e; PCResult rl = pc_search(e, par, 1000, 1ull << 62);
    check(("node limit on empty union -> SAT or UNKNOWN, not UNSAT par" + std::to_string(par)).c_str(), rl.status != 0);
  }
  std::cout << (fails ? "PCTEST FAIL" : "PCTEST PASS") << "\n";
  return fails ? 1 : 0;
}
}  // namespace e7

using namespace e7;

int main(int argc, char** argv) {
  try {
    require(argc >= 2, "usage: e007 <cmd> ...");
    const std::string cmd = argv[1];
    if (cmd == "p2bfs") {  // e007 p2bfs <maxd> <outdir>
      const int maxd = std::stoi(argv[2]);
      const std::string out = argv[3];
      auto good = p2::bfs(maxd);
      for (int d = 0; d <= maxd; ++d)
        for (int ci = 0; ci < 6; ++ci) {
          std::ofstream f(out + "/good_d" + std::to_string(d) + "_code" + std::to_string(kCodes[ci]) + ".txt");
          f << "# canonical 24-bit masks, hexadecimal, one per line (E007 p2bfs, depth <= " << d << ")\n";
          char buf[16];
          for (uint32_t m : good[d][ci]) { std::snprintf(buf, sizeof buf, "%06x\n", m); f << buf; }
          std::cout << "P2 d " << d << " code " << kCodes[ci] << " masks " << good[d][ci].size() << "\n";
        }
      return 0;
    }
    if (cmd == "pctest") return pctest();
    if (cmd == "dumpmoves") {  // e007 dumpmoves <sigtab>: JSON {centre: [36][24], wing: [36][24]} (r54 centre_move, Byun LM)
      const SigTab tab(argv[2]);
      std::cout << "{\"centre\":[";
      for (int m = 0; m < 36; ++m) {
        Permutation c{};
        for (int i = 0; i < 24; ++i) c[i] = i;
        center_move(c, m);
        std::cout << (m ? "," : "") << "[";
        for (int i = 0; i < 24; ++i) std::cout << (i ? "," : "") << int(c[i]);
        std::cout << "]";
      }
      std::cout << "],\"wing\":[";
      for (int m = 0; m < 36; ++m) {
        std::cout << (m ? "," : "") << "[";
        for (int i = 0; i < 24; ++i) std::cout << (i ? "," : "") << int(tab.LM[m][i]);
        std::cout << "]";
      }
      std::cout << "]}\n";
      return 0;
    }
    if (cmd == "ballsave") {  // e007 ballsave <D> <threads> <path>
      P1 p;
      Ball B = build_ball(p, std::stoi(argv[2]), std::stoul(argv[3]));
      save_ball(B, argv[4]);
      Ball L = load_ball(argv[4]);
      require(L.words == B.words && L.ids == B.ids && L.dep == B.dep, "ball reload mismatch");
      std::cout << "BALLSAVE D=" << B.D << " words " << B.words.size() << " ids " << B.ids.size() << " PASS\n";
      return 0;
    }
    if (cmd == "cover") {
      // e007 cover <sigtab> <D> <threads> <maskroot> <splits k:b,...> <pc_node_limit> <sol_cap> <level_cap>
      //            -- <rows_file> <out_jsonl>
      // For each row: for each split in order, all words of length k to a literal target (complete DP), union of
      // pulled-back Good_b families; per-split and cumulative residual + exact PC search.  Stops at cumulative UNSAT.
      const SigTab tab(argv[2]);
      const unsigned threads = std::stoul(argv[4]);
      const std::string root = argv[5];
      std::vector<std::vector<std::pair<int, int>>> runs;
      {
        std::stringstream rs(argv[6]);
        std::string run;
        while (std::getline(rs, run, ';')) {
          runs.emplace_back();
          std::stringstream ss(run);
          std::string tok;
          while (std::getline(ss, tok, ',')) runs.back().push_back({std::stoi(tok.substr(0, tok.find(':'))), std::stoi(tok.substr(tok.find(':') + 1))});
        }
      }
      const uint64_t node_limit = std::stoull(argv[7]), sol_cap = std::stoull(argv[8]), level_cap = std::stoull(argv[9]);
      require(std::string(argv[10]) == "--", "cover: expected --");
      const std::string rows_file = argv[11], out_file = argv[12];
      Families F;
      for (auto& splits : runs) for (auto [k, b] : splits) if (!F.fam.count(b)) F.load(b, root + "/d" + std::to_string(b));
      std::vector<uint64_t> rows;
      {
        std::ifstream rf(rows_file);
        std::string line;
        while (std::getline(rf, line)) if (!line.empty() && line[0] != '#') rows.push_back(std::stoull(line));
      }
      P1 p;
      verify_fast_dense(p, 300000);
      const auto t1 = std::chrono::steady_clock::now();
      const std::string dspec = argv[3];
      Ball B = (dspec.find('/') != std::string::npos) ? load_ball(dspec) : build_ball(p, std::stoi(dspec), threads);
      std::cerr << "ball_s " << seconds(t1, std::chrono::steady_clock::now()) << "\n";
      std::ofstream of(out_file, std::ios::app);
      std::mutex mu;
      std::atomic<size_t> next{0};
      auto worker = [&]() {
#ifdef __APPLE__
        pthread_set_qos_class_self_np(QOS_CLASS_USER_INTERACTIVE, 0);  // prefer performance cores (macOS hint only)
#endif
        for (size_t idx; (idx = next.fetch_add(1)) < rows.size();) {
          const uint64_t dn = rows[idx];
          const auto r0 = std::chrono::steady_clock::now();
          std::ostringstream js;
          js << "{\"dn\":" << dn << ",\"runs\":[";
          for (size_t ri = 0; ri < runs.size(); ++ri) {
          const auto& splits = runs[ri];
          js << (ri ? "," : "") << "{\"splits\":[";
          Union cum;
          std::string final_status = "UNKNOWN";
          int par = -1;
          bool first = true;
          int split_idx = 0;
          for (auto [k, b] : splits) {
            const auto s0 = std::chrono::steady_clock::now();
            RowResult R = row_signatures(p, B, tab, dn, k, level_cap);
            par = R.parity;
            js << (first ? "" : ",") << "{\"k\":" << k << ",\"b\":" << b << ",\"ok\":" << (R.ok ? "true" : "false")
               << ",\"why\":\"" << R.why << "\",\"levels\":[";
            first = false;
            for (size_t q = 0; q < R.level_sizes.size(); ++q) js << (q ? "," : "") << R.level_sizes[q];
            js << "],\"end_nodes\":" << (R.level_sizes.empty() ? 0 : R.level_sizes.back())
               << ",\"signatures\":" << R.sigs.size() << ",\"dense_queries\":" << R.words_checked
               << ",\"dp_s\":" << seconds(s0, std::chrono::steady_clock::now());
            if (!R.ok) {  // incomplete split: cumulative status cannot become a decisive negative
              js << ",\"complete\":false}";
              final_status = "UNKNOWN_INCOMPLETE_SPLIT";
              break;
            }
            const bool firstsplit = (split_idx++ == 0);
            if (const char* st = std::getenv("E7_SIG_STRIDE")) {  // test-only thinning (mutation / SAT cross-checks)
              const size_t stride = std::stoul(st);
              std::vector<Sig> keep;
              for (size_t q = 0; q < R.sigs.size(); q += stride) keep.push_back(R.sigs[q]);
              R.sigs.swap(keep);
              js << ",\"sig_stride\":" << stride;
            }
            if (const char* dd = std::getenv("E7_DUMP_DIR")) {  // signature dump for the independent checker
              std::ofstream df(std::string(dd) + "/" + std::to_string(dn) + "_k" + std::to_string(k) + ".sig", std::ios::binary);
              df.write("G4SIGS01", 8);
              const uint32_t pp = par, nn = R.sigs.size();
              df.write((const char*)&dn, 8); df.write((const char*)&pp, 4); df.write((const char*)&nn, 4);
              for (const Sig& sg : R.sigs) {
                const uint8_t code = kCodes[sg.ci], bb = sg.b;
                df.write((const char*)&code, 1); df.write((const char*)&bb, 1); df.write((const char*)sg.phi, 24);
              }
            }
            Union us;
            for (const Sig& sg : R.sigs) add_sig(us, sg, F.fam[b][sg.ci]);
            if (firstsplit) cum = us;
            else for (size_t w = 0; w < cum.bits.size(); ++w) cum.bits[w] |= us.bits[w];
            const uint64_t rs = residual_count(us), rc = firstsplit ? rs : residual_count(cum);
            const double union_s = seconds(s0, std::chrono::steady_clock::now());
            const auto p0 = std::chrono::steady_clock::now();
            PCResult ps = pc_search(us, par, node_limit, sol_cap);
            PCResult pcum = firstsplit ? ps : pc_search(cum, par, node_limit, sol_cap);
            js << ",\"complete\":true,\"dp_union_s\":" << union_s << ",\"residual_split\":" << rs << ",\"pc_split\":" << pc_json(ps)
               << ",\"residual_cum\":" << rc << ",\"pc_cum\":" << pc_json(pcum)
               << ",\"pc_s\":" << seconds(p0, std::chrono::steady_clock::now()) << "}";
            if (pcum.status == 0) { final_status = "COVERED"; break; }
            final_status = pcum.status == 1 ? "UNCOVERED_IN_SCOPE" : "UNKNOWN_PC_LIMIT";
          }
          js << "],\"parity\":" << par << ",\"status\":\"" << final_status << "\"}";
          }
          js << "],\"row_s\":" << seconds(r0, std::chrono::steady_clock::now()) << "}";
          std::lock_guard<std::mutex> lk(mu);
          of << js.str() << "\n";
          of.flush();
          std::cout << js.str().substr(0, 400) << std::endl;
        }
      };
      std::vector<std::thread> pool;
      for (unsigned t = 0; t < threads; ++t) pool.emplace_back(worker);
      for (auto& t : pool) t.join();
      return 0;
    }

    if (cmd == "lmcheck") {  // e007 lmcheck <sigtab>: Byun LM tables vs r54 move_edges (literal wing cycles)
      const SigTab tab(argv[2]);
      int eq = 0, inv = 0, none = 0;
      LiteralMoves lm;
      for (int m = 0; m < 36; ++m) {
        Permutation E{};
        for (int i = 0; i < 24; ++i) E[i] = i;
        move_edges(E, m);
        Permutation I{};
        for (int i = 0; i < 24; ++i) I[E[i]] = i;
        bool e = true, iv = true;
        for (int i = 0; i < 24; ++i) { e &= tab.LM[m][i] == E[i]; iv &= tab.LM[m][i] == I[i]; }
        eq += e; inv += iv; none += !(e || iv);
        require(parity24(tab.LM[m]) == lm.parity[m], "LM parity differs from r54 literal parity");
      }
      std::cout << "LMCHECK equal " << eq << " inverse " << inv << " neither " << none << " parity_match 36\n";
      return none == 0 ? 0 : 1;
    }
    if (cmd == "rows") {
      // e007 rows <sigtab> <D> <threads> <budget:dir>... -- <rows_file> <out_jsonl> [level_cap]
      const SigTab tab(argv[2]);
      const int D = std::stoi(argv[3]);
      const unsigned threads = std::stoul(argv[4]);
      Families F;
      int i = 5;
      std::vector<int> budgets;
      for (; i < argc && std::string(argv[i]) != "--"; ++i) {
        const std::string a = argv[i];
        const auto colon = a.find(':');
        const int b = std::stoi(a.substr(0, colon));
        F.load(b, a.substr(colon + 1));
        budgets.push_back(b);
      }
      require(i + 2 < argc, "rows: missing -- rows out");
      const std::string rows_file = argv[i + 1], out_file = argv[i + 2];
      const uint64_t cap = (i + 3 < argc) ? std::stoull(argv[i + 3]) : 40000000ull;
      const auto t0 = std::chrono::steady_clock::now();
      P1 p;
      // literal targets of sigtab == r54 literal targets
      {
        std::set<uint64_t> raw;
        for (int blk = 0; blk < 3; ++blk) {
          uint32_t a = 0;
          for (int q = blk * 8; q < blk * 8 + 8; ++q) a |= 1u << q;
          const auto inside = selected_positions(a), outside = selected_positions(kFull24 ^ a);
          const uint32_t b = relative_unrank(0, outside, 8);
          for (int cr : kTargetRanks) raw.insert(raw_encode(EnhancedState{a, b, relative_unrank(cr, inside, 4), 0}));
        }
        std::set<uint64_t> raw2(tab.traw, tab.traw + 18);
        require(raw == raw2, "sigtab targets differ from r54 literal targets");
        std::cerr << "targets: sigtab 18 == r54 18 PASS\n";
      }
      const auto t1 = std::chrono::steady_clock::now();
      Ball B = build_ball(p, D, threads);
      const auto t2 = std::chrono::steady_clock::now();
      std::cerr << "setup_s " << seconds(t0, t1) << " ball_s " << seconds(t1, t2) << "\n";
      std::ifstream rf(rows_file);
      std::ofstream of(out_file, std::ios::app);
      std::string line;
      while (std::getline(rf, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream in(line);
        uint64_t dn;
        in >> dn;
        const auto r0 = std::chrono::steady_clock::now();
        RowResult R = row_signatures(p, B, tab, dn, 12, cap);
        const auto r1 = std::chrono::steady_clock::now();
        std::ostringstream js;
        js << "{\"dn\":" << dn << ",\"ok\":" << (R.ok ? "true" : "false") << ",\"why\":\"" << R.why
           << "\",\"parity\":" << R.parity << ",\"levels\":[";
        for (size_t k = 0; k < R.level_sizes.size(); ++k) js << (k ? "," : "") << R.level_sizes[k];
        js << "],\"dense_queries\":" << R.words_checked << ",\"signatures\":" << R.sigs.size()
           << ",\"dp_s\":" << seconds(r0, r1);
        if (R.ok) {
          std::vector<int> bs = budgets;
          std::sort(bs.begin(), bs.end());
          for (int b : bs) {
            const auto u0 = std::chrono::steady_clock::now();
            Union U;
            for (const Sig& s : R.sigs) add_sig(U, s, F.fam[b][s.ci]);
            const uint64_t res = residual_count(U);
            js << ",\"residual_b" << b << "\":" << res << ",\"union_s_b" << b << "\":"
               << seconds(u0, std::chrono::steady_clock::now());
          }
        }
        if (R.ok && std::getenv("E7_TRANSPORT")) {
          bool pass = false;
          const std::string tr = transport_check(R, F, std::stoi(std::getenv("E7_TRANSPORT_B")), std::stoi(std::getenv("E7_TRANSPORT")), dn, pass);
          std::cerr << tr;
          js << ",\"transport\":\"" << (pass ? "PASS" : "FAIL") << "\"";
        }
        js << "}";
        of << js.str() << "\n";
        of.flush();
        std::cout << js.str() << std::endl;
      }
      return 0;
    }
    if (cmd == "transport") {
      // e007 transport <sigtab> <D> <threads> <budget> <maskdir> <dn> <samples>: check that for each sampled (P, s)
      // the s-frame legal cuts map by phi onto the row-frame legal cuts with b_row = parity(row), and that
      // chk11-semantics coverage equals union-semantics coverage on random matchings.
      const SigTab tab(argv[2]);
      const int D = std::stoi(argv[3]);
      const unsigned threads = std::stoul(argv[4]);
      const int budget = std::stoi(argv[5]);
      Families F;
      F.load(budget, argv[6]);
      const uint64_t dn = std::stoull(argv[7]);
      const int samples = std::stoi(argv[8]);
      P1 p;
      Ball B = build_ball(p, D, threads);
      RowResult R = row_signatures(p, B, tab, dn, 12, 40000000ull);
      require(R.ok, "row failed: " + R.why);
      bool pass = false;
      std::cout << transport_check(R, F, budget, samples, dn, pass);
      return pass ? 0 : 1;
    }
    fail("unknown command");
  } catch (const std::exception& e) {
    std::fprintf(stderr, "fatal: %s\n", e.what());
    return 2;
  }
  return 0;
}
