// E020-A p2_obtm36: exact pruned stage-2 BFS for OBTM (27 rotation-reduced moves: 18 outer + Uw, Rw, Fw) and the
// MOVE2 control run, over abstract states (canonical wing mask, full centre state, wing parity) in TPR p2 numbering.
//
// Tables: artifacts/E020/p2_tables.txt (scripts/e020_p2_tables.py, every entry re-derived from the geom model).
// Centre state = (A = slots holding the R/L pair, B = slots holding the U/D pair (canonical w.r.t. the 16 non-A
// slots), C = slots holding R (canonical w.r.t. A), p = wing parity); with A = R/L slots it is E019's (ct, rl, p).
// Phase-1 ball: exact OBTM phase-1 distance d1 <= 3 by BFS from the 18 literal targets (the 24 rotations of the 6
// canonical seed centre states; the count must be 18 and the layer counts must equal E015's raw layers
// 18 / 69 / 1065 / 14568).  Outside the ball d1 >= 4.
// Seeds: obtm27 = T.Rot (6 canonical seeds (0xFFF, ct0, rl_c, 0) under the 24 rotations, 18 states); move2 = T.
// Layer t (exact distance t from the seeds) keeps only states with d1 <= min(t, B - t): every state on a shortest path
// to a stage-2 start (d1 = 0) within B moves satisfies this, so the kept layers are exact (pruning loses nothing).
// Good_t(c) = masks M with (M, canonical code-c start centre state, p = 0) in layer t (canonical frame; d(.,T.Rot) is
// rotation invariant, which is checked exhaustively: every layer at every literal target equals the rotation image of
// the canonical code's layer).
// Usage:
//   p2_obtm36 bfs   <tables> <move2|obtm27> <B> <threads> <good_out_dir|-> <e008_good_root|-> <out.json>
//   p2_obtm36 words <tables> <move2|obtm27> <B> <threads> <masks.txt> <cap_words> <cap_distinct> <words_out.txt> <out.json>
// masks.txt: "code mask" per line (mask = canonical TPR mask, decimal).  words_out: "M code mask d nwords ndistinct
// capped" then per distinct-product word "W end_code end_rot m1,m2,..." (move indices of the tables' 27 moves).
#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <map>
#include <mutex>
#include <set>
#include <sstream>
#include <string>
#include <thread>
#include <tuple>
#include <unordered_set>
#include <vector>
// explicit standard headers (E035: no reliance on transitive includes; Linux GCC / Clang)
#include <cstddef>
#include <iterator>
#include <utility>

using u64 = uint64_t;
using u32 = uint32_t;
static constexpr u32 FULL = 0xFFFFFF, NCAN = 1352078, NWD = (NCAN + 63) / 64;
static int TH = 10;
static void req(bool c, const std::string& m) {
  if (!c) { fprintf(stderr, "FAIL: %s\n", m.c_str()); exit(1); }
}
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
template <class F> static void par_for(u64 n, F f) {
  std::atomic<u64> nx{0};
  std::vector<std::thread> th;
  for (int t = 0; t < TH; t++) th.emplace_back([&, t] { for (u64 i; (i = nx.fetch_add(1)) < n;) f(t, i); });
  for (auto& x : th) x.join();
}

struct PermT {  // mask image: bit j -> bit d[j]
  u32 T[3][256];
  void set(const uint8_t* d) {
    for (int k = 0; k < 3; k++) {
      T[k][0] = 0;
      for (int v = 1; v < 256; v++) T[k][v] = T[k][v & (v - 1)] | (1u << d[8 * k + std::countr_zero(unsigned(v))]);
    }
  }
  inline u32 operator()(u32 h) const { return T[0][h & 255] | T[1][(h >> 8) & 255] | T[2][h >> 16]; }
};
struct Ranker {  // canonical balanced masks (bit 23 clear, popcount 12) <-> [0, NCAN)
  u32 off[2048];
  uint16_t lr[4096];
  std::vector<u32> un;
  Ranker() {
    int cnt[13] = {};
    for (u32 lo = 0; lo < 4096; ++lo) lr[lo] = uint16_t(cnt[std::popcount(lo)]++);
    u32 acc = 0;
    for (u32 hi = 0; hi < 2048; ++hi) { off[hi] = acc; acc += cnt[12 - std::popcount(hi)]; }
    req(acc == NCAN, "ranker count");
    un.resize(NCAN);
    for (u32 hi = 0; hi < 2048; ++hi)
      for (u32 lo = 0; lo < 4096; ++lo)
        if (std::popcount(hi) + std::popcount(lo) == 12) un[off[hi] + lr[lo]] = hi << 12 | lo;
    for (u32 r = 0; r < NCAN; r++) req(rank(un[r]) == r, "ranker round trip");
  }
  inline u32 rank(u32 h) const { return off[h >> 12] + lr[h & 4095]; }
};
static inline u32 canon(u32 h) { return (h >> 23) ? h ^ FULL : h; }

struct Move { std::string name; int m2 = -1, par = 0, inv = -1; uint8_t cd[24], wd[24]; PermT C, W; std::array<uint8_t, 96> g{}; };
struct Rot { uint8_t cd[24], wd[24]; PermT C, W; };
struct Seed { int code; u32 A, B, C; };
struct CS {
  u32 A, B, C, p;
  bool operator<(const CS& o) const { return std::tie(A, B, C, p) < std::tie(o.A, o.B, o.C, o.p); }
  bool operator==(const CS& o) const { return A == o.A && B == o.B && C == o.C && p == o.p; }
};
static CS cnorm(u32 A, u32 B, u32 C, u32 p) {
  const u32 nA = FULL & ~A;
  return {A, std::min(B, nA ^ B), std::min(C, A ^ C), p};
}
static CS capply(const CS& s, const PermT& P, u32 par) { return cnorm(P(s.A), P(s.B), P(s.C), s.p ^ par); }

static std::vector<Move> MV;
static std::vector<Rot> ROT;
static std::vector<Seed> SEEDS;
static std::vector<int> MS;  // stage-2 move subset (indices into MV)
static Ranker* RK;
static std::vector<CS> BALL;
static std::map<CS, int> BIDX;
static std::vector<int> D1, DIDX;
static std::vector<std::array<int, 27>> BNEXT;
static int ND = 0, B = 7;
static int S0[6];  // ball index of the canonical start centre state of each code

static std::vector<int> csv(const std::string& s) {
  std::vector<int> v;
  std::stringstream q(s);
  std::string t;
  while (std::getline(q, t, ',')) v.push_back(std::stoi(t));
  return v;
}
static void load_tables(const std::string& path) {
  std::ifstream f(path);
  req(bool(f), "tables");
  std::string line;
  while (std::getline(f, line)) {
    if (line.empty() || line[0] == '#') continue;
    std::istringstream ss(line);
    std::string tag;
    ss >> tag;
    if (tag == "MOVE") {
      Move m;
      std::string a, b;
      ss >> m.name >> m.m2 >> m.par >> m.inv >> a >> b;
      auto ca = csv(a), cb = csv(b);
      req(ca.size() == 24 && cb.size() == 24, "MOVE row");
      for (int i = 0; i < 24; i++) { m.cd[i] = uint8_t(ca[i]); m.wd[i] = uint8_t(cb[i]); }
      m.C.set(m.cd);
      m.W.set(m.wd);
      MV.push_back(m);
    } else if (tag == "ROT") {
      Rot r;
      int k;
      std::string a, b;
      ss >> k >> a >> b;
      auto ca = csv(a), cb = csv(b);
      req(ca.size() == 24 && cb.size() == 24 && k == (int)ROT.size(), "ROT row");
      for (int i = 0; i < 24; i++) { r.cd[i] = uint8_t(ca[i]); r.wd[i] = uint8_t(cb[i]); }
      r.C.set(r.cd);
      r.W.set(r.wd);
      ROT.push_back(r);
    } else if (tag == "SEED") {
      Seed s;
      ss >> s.code >> s.A >> s.B >> s.C;
      SEEDS.push_back(s);
    } else if (tag == "GEOM") {
      std::string nm, a;
      ss >> nm >> a;
      auto v = csv(a);
      req(v.size() == 96, "GEOM row");
      for (auto& m : MV)
        if (m.name == nm)
          for (int i = 0; i < 96; i++) m.g[i] = uint8_t(v[i]);
    }
  }
  req(MV.size() == 27 && ROT.size() == 24 && SEEDS.size() == 6, "table counts");
  for (int i = 0; i < 24; i++) req(ROT[0].cd[i] == i && ROT[0].wd[i] == i, "ROT 0 is not the identity");
  for (auto& m : MV) {
    req(m.inv >= 0 && m.inv < 27 && MV[m.inv].inv == (int)(&m - &MV[0]), "inverse table");
    std::array<int, 96> chk{};
    for (int i = 0; i < 96; i++) chk[m.g[i]]++;
    for (int i = 0; i < 96; i++) req(chk[i] == 1, "GEOM not a permutation: " + m.name);
  }
}

static CS seed_cs(int ci) { return cnorm(SEEDS[ci].A, SEEDS[ci].B, SEEDS[ci].C, 0); }

static std::array<u64, 4> build_ball() {
  std::vector<int> fr;
  for (int ci = 0; ci < 6; ci++)
    for (int k = 0; k < 24; k++) {
      CS s = capply(seed_cs(ci), ROT[k].C, 0);
      if (!BIDX.count(s)) { BIDX[s] = (int)BALL.size(); fr.push_back((int)BALL.size()); BALL.push_back(s); D1.push_back(0); }
    }
  std::array<u64, 4> cnt{};
  cnt[0] = fr.size();
  for (int d = 1; d <= 3; d++) {
    std::vector<int> nx;
    for (int i : fr)
      for (int m = 0; m < 27; m++) {
        CS s = capply(BALL[i], MV[m].C, MV[m].par);
        if (!BIDX.count(s)) { BIDX[s] = (int)BALL.size(); nx.push_back((int)BALL.size()); BALL.push_back(s); D1.push_back(d); }
      }
    cnt[d] = nx.size();
    fr.swap(nx);
  }
  req(BALL.size() < 16384, "ball index exceeds 14 bits");
  BNEXT.resize(BALL.size());
  for (size_t i = 0; i < BALL.size(); i++)
    for (int m = 0; m < 27; m++) {
      auto it = BIDX.find(capply(BALL[i], MV[m].C, MV[m].par));
      BNEXT[i][m] = it == BIDX.end() ? -1 : it->second;
    }
  DIDX.assign(BALL.size(), -1);
  for (size_t i = 0; i < BALL.size(); i++)
    if (D1[i] <= 2) DIDX[i] = ND++;
  for (int ci = 0; ci < 6; ci++) {
    auto it = BIDX.find(seed_cs(ci));
    req(it != BIDX.end() && D1[it->second] == 0, "canonical start not a literal target");
    S0[ci] = it->second;
  }
  return cnt;
}

struct Layer { bool dense = false; std::vector<u64> sp, bits; };
static std::vector<Layer> L;
static inline int lim(int t) { return std::min(t, B - t); }
static inline bool inL(int t, u32 idx, u32 r) {
  if (t < 0 || t > B || D1[idx] > lim(t)) return false;
  const Layer& l = L[t];
  if (l.dense) {
    const int d = DIDX[idx];
    return d >= 0 && (l.bits[(u64)d * NWD + (r >> 6)] >> (r & 63) & 1);
  }
  return std::binary_search(l.sp.begin(), l.sp.end(), (u64)idx << 21 | r);
}
static std::map<u64, std::pair<int, int>> SEEDINFO;  // layer-0 key -> (code index, rotation) of first producer

static void bfs(bool rotseeds, std::ostringstream& js) {
  L.assign(B + 1, Layer());
  for (int t = 0; t <= B; t++) L[t].dense = t >= 3 && B - t <= 2;
  for (int ci = 0; ci < 6; ci++)
    for (int k = 0; k < (rotseeds ? 24 : 1); k++) {
      const u32 w = canon(ROT[k].W(0xFFF));
      const int idx = BIDX.at(capply(seed_cs(ci), ROT[k].C, 0));
      const u64 key = (u64)idx << 21 | RK->rank(w);
      if (!SEEDINFO.count(key)) SEEDINFO[key] = {ci, k};
      L[0].sp.push_back(key);
    }
  std::sort(L[0].sp.begin(), L[0].sp.end());
  L[0].sp.erase(std::unique(L[0].sp.begin(), L[0].sp.end()), L[0].sp.end());
  js << ",\"seeds\":" << L[0].sp.size() << ",\"layers\":[";
  for (int t = 0; t < B; t++) {
    const double t0 = now();
    Layer &S = L[t], &D = L[t + 1];
    const int lt1 = lim(t + 1);
    if (!D.dense) {
      std::vector<std::vector<u64>> loc(TH);
      const u64 nch = (S.sp.size() + 4095) / 4096;
      par_for(nch, [&](int th, u64 c) {
        for (u64 i = c * 4096; i < std::min<u64>(S.sp.size(), c * 4096 + 4096); i++) {
          const u32 idx = u32(S.sp[i] >> 21), r = u32(S.sp[i] & 0x1FFFFF), M = RK->un[r];
          for (int m : MS) {
            const int i2 = BNEXT[idx][m];
            if (i2 < 0 || D1[i2] > lt1) continue;
            loc[th].push_back((u64)i2 << 21 | RK->rank(canon(MV[m].W(M))));
          }
        }
      });
      std::vector<u64> all;
      for (auto& v : loc) { all.insert(all.end(), v.begin(), v.end()); std::vector<u64>().swap(v); }
      std::sort(all.begin(), all.end());
      all.erase(std::unique(all.begin(), all.end()), all.end());
      std::vector<u64> a2;
      std::set_difference(all.begin(), all.end(), S.sp.begin(), S.sp.end(), std::back_inserter(a2));
      if (t > 0) {
        all.clear();
        std::set_difference(a2.begin(), a2.end(), L[t - 1].sp.begin(), L[t - 1].sp.end(), std::back_inserter(all));
        D.sp.swap(all);
      } else {
        D.sp.swap(a2);
      }
    } else if (!S.dense) {
      D.bits.assign((u64)ND * NWD, 0);
      const u64 nch = (S.sp.size() + 4095) / 4096;
      par_for(nch, [&](int, u64 c) {
        for (u64 i = c * 4096; i < std::min<u64>(S.sp.size(), c * 4096 + 4096); i++) {
          const u32 idx = u32(S.sp[i] >> 21), r = u32(S.sp[i] & 0x1FFFFF), M = RK->un[r];
          for (int m : MS) {
            const int i2 = BNEXT[idx][m];
            if (i2 < 0 || D1[i2] > lt1) continue;
            const u32 r2 = RK->rank(canon(MV[m].W(M)));
            __atomic_fetch_or(&D.bits[(u64)DIDX[i2] * NWD + (r2 >> 6)], 1ull << (r2 & 63), __ATOMIC_RELAXED);
          }
        }
      });
      for (int q = 0; q < 2; q++) {
        if (t - q < 0) continue;
        for (u64 k : L[t - q].sp) {
          const u32 idx = u32(k >> 21), r = u32(k & 0x1FFFFF);
          if (D1[idx] <= lt1) D.bits[(u64)DIDX[idx] * NWD + (r >> 6)] &= ~(1ull << (r & 63));
        }
      }
    } else {
      std::vector<int> rows;
      for (size_t i = 0; i < BALL.size(); i++)
        if (D1[i] <= lt1) rows.push_back((int)i);
      // exclusion: states already in layers t or t-1
      std::vector<u64> E((u64)rows.size() * NWD, 0);
      for (size_t q = 0; q < rows.size(); q++) {
        const int d = DIDX[rows[q]];
        for (int tt = t - 1; tt <= t; tt++) {
          if (tt < 0 || D1[rows[q]] > lim(tt)) continue;
          if (L[tt].dense)
            for (u32 w = 0; w < NWD; w++) E[q * NWD + w] |= L[tt].bits[(u64)d * NWD + w];
        }
      }
      for (int tt = t - 1; tt <= t; tt++)
        if (tt >= 0 && !L[tt].dense)
          for (u64 k : L[tt].sp) {
            const u32 idx = u32(k >> 21), r = u32(k & 0x1FFFFF);
            auto it = std::lower_bound(rows.begin(), rows.end(), (int)idx);
            if (it != rows.end() && *it == (int)idx) E[(u64)(it - rows.begin()) * NWD + (r >> 6)] |= 1ull << (r & 63);
          }
      D.bits.assign((u64)ND * NWD, 0);
      par_for((u64)rows.size() * NWD, [&](int, u64 job) {
        const u64 q = job / NWD, w = job % NWD;
        const u32 idx2 = (u32)rows[q];
        u64 out = 0;
        for (u32 b = 0; b < 64; b++) {
          const u32 r = u32(w * 64 + b);
          if (r >= NCAN) break;
          if (E[q * NWD + w] >> b & 1) continue;
          const u32 M2 = RK->un[r];
          for (int m : MS) {
            const int i1 = BNEXT[idx2][m];
            if (i1 < 0 || D1[i1] > lim(t)) continue;
            if (inL(t, (u32)i1, RK->rank(canon(MV[m].W(M2))))) { out |= 1ull << b; break; }
          }
        }
        D.bits[(u64)DIDX[idx2] * NWD + w] = out;
      });
    }
    // stats
    u64 tot = 0;
    std::array<u64, 4> byd{};
    if (D.dense) {
      for (size_t i = 0; i < BALL.size(); i++) {
        if (DIDX[i] < 0) continue;
        u64 c = 0;
        for (u32 w = 0; w < NWD; w++) c += std::popcount(D.bits[(u64)DIDX[i] * NWD + w]);
        tot += c;
        byd[D1[i]] += c;
      }
    } else {
      tot = D.sp.size();
      for (u64 k : D.sp) byd[D1[k >> 21]]++;
    }
    js << (t ? "," : "") << "{\"t\":" << t + 1 << ",\"d1_max\":" << lt1 << ",\"dense\":" << (D.dense ? "true" : "false")
       << ",\"states\":" << tot << ",\"by_d1\":[" << byd[0] << "," << byd[1] << "," << byd[2] << "," << byd[3]
       << "],\"wall_s\":" << now() - t0 << "}";
    fprintf(stderr, "layer %d: %llu states (d1<=%d, %s) %.1fs\n", t + 1, (unsigned long long)tot, lt1, D.dense ? "dense" : "sparse", now() - t0);
  }
  js << "]";
}

static std::vector<u32> layer_masks(int t, int idx) {
  std::vector<u32> out;
  if (D1[idx] > lim(t)) return out;
  const Layer& l = L[t];
  if (l.dense) {
    const int d = DIDX[idx];
    for (u32 w = 0; w < NWD; w++)
      for (u64 x = l.bits[(u64)d * NWD + w]; x; x &= x - 1) out.push_back(RK->un[w * 64 + std::countr_zero(x)]);
  } else {
    auto lo = std::lower_bound(l.sp.begin(), l.sp.end(), (u64)idx << 21);
    for (auto it = lo; it != l.sp.end() && (*it >> 21) == (u64)idx; ++it) out.push_back(RK->un[*it & 0x1FFFFF]);
  }
  std::sort(out.begin(), out.end());
  return out;
}

static std::vector<u32> load_hex(const std::string& p) {
  std::ifstream f(p);
  req(bool(f), "missing " + p);
  std::vector<u32> v;
  std::string l;
  while (std::getline(f, l))
    if (!l.empty() && l[0] != '#') v.push_back((u32)std::stoul(l, nullptr, 16));
  std::sort(v.begin(), v.end());
  return v;
}
static const int CODES[6] = {0, 18, 28, 46, 54, 56};

int main(int argc, char** argv) {
  req(argc >= 3, "usage");
  const std::string cmd = argv[1];
  load_tables(argv[2]);
  const std::string mode = argv[3];
  B = atoi(argv[4]);
  TH = atoi(argv[5]);
  req(mode == "move2" || mode == "obtm27", "mode");
  req(B >= 3 && B <= 8, "B");
  for (int m = 0; m < 27; m++)
    if (mode == "obtm27" || MV[m].m2 >= 0) MS.push_back(m);
  const double t0 = now();
  Ranker rk;
  RK = &rk;
  std::ostringstream js;
  js << "{\"tool\":\"p2_obtm36\",\"cmd\":\"" << cmd << "\",\"mode\":\"" << mode << "\",\"B\":" << B << ",\"moves\":" << MS.size();
  auto bc = build_ball();
  const std::array<u64, 4> e15 = {18, 69, 1065, 14568};
  js << ",\"phase1_ball_raw\":[" << bc[0] << "," << bc[1] << "," << bc[2] << "," << bc[3] << "],\"phase1_ball_equals_E015_raw_layers\":"
     << (bc == e15 ? "true" : "false");
  req(bc == e15, "phase-1 ball counts differ from E015 raw layers");
  bfs(mode == "obtm27", js);
  if (mode == "obtm27") req(L[0].sp.size() == 18, "T.Rot is not 18 states");
  // Good_t(c), exact layers and cumulative
  std::array<std::vector<std::vector<u32>>, 6> layer;  // [ci][t]
  for (int ci = 0; ci < 6; ci++)
    for (int t = 0; t <= B; t++) layer[ci].push_back(layer_masks(t, S0[ci]));
  js << ",\"good_exact\":{";
  for (int ci = 0; ci < 6; ci++) {
    js << (ci ? "," : "") << "\"" << CODES[ci] << "\":[";
    for (int t = 0; t <= B; t++) js << (t ? "," : "") << layer[ci][t].size();
    js << "]";
  }
  js << "}";
  if (mode == "obtm27") {  // rotation covariance of every layer at every literal target
    u64 checks = 0, fails = 0;
    for (int t = 0; t <= B; t++)
      for (int ci = 0; ci < 6; ci++)
        for (int k = 0; k < 24; k++) {
          const int idx = BIDX.at(capply(seed_cs(ci), ROT[k].C, 0));
          const auto other = layer_masks(t, idx);
          if (other.size() != layer[ci][t].size()) { fails++; continue; }
          std::vector<u32> img;
          for (u32 M : layer[ci][t]) img.push_back(canon(ROT[k].W(M)));
          std::sort(img.begin(), img.end());
          checks += img.size();
          fails += img != other;
        }
    js << ",\"rotation_covariance\":{\"mask_checks\":" << checks << ",\"failures\":" << fails << "}";
    req(fails == 0, "rotation covariance");
  }
  if (cmd == "bfs") {
    const std::string gdir = argv[6], e008 = argv[7];
    if (gdir != "-") {
      for (int b = 0; b <= B; b++) {
        const std::string d = gdir + "/d" + std::to_string(b);
        req(system(("mkdir -p " + d).c_str()) == 0, "mkdir");
        for (int ci = 0; ci < 6; ci++) {
          std::vector<u32> cum;
          for (int t = 0; t <= b; t++) cum.insert(cum.end(), layer[ci][t].begin(), layer[ci][t].end());
          std::sort(cum.begin(), cum.end());
          req(std::adjacent_find(cum.begin(), cum.end()) == cum.end(), "duplicate across layers");
          FILE* f = fopen((d + "/good_masks_code" + std::to_string(CODES[ci]) + ".txt").c_str(), "w");
          fprintf(f, "# E020 Good_%d^%s(%d): canonical TPR wing masks (hex), %zu masks\n", b, mode.c_str(), CODES[ci], cum.size());
          for (u32 m : cum) fprintf(f, "%06x\n", m);
          fclose(f);
        }
      }
    }
    if (e008 != "-") {  // exact comparison with the E008 MOVE2 tables d0..d6
      int files = 0, equal = 0;
      u64 only_here = 0, only_e008 = 0;
      for (int b = 0; b <= std::min(B, 6); b++)
        for (int ci = 0; ci < 6; ci++) {
          std::vector<u32> cum;
          for (int t = 0; t <= b; t++) cum.insert(cum.end(), layer[ci][t].begin(), layer[ci][t].end());
          std::sort(cum.begin(), cum.end());
          auto ref = load_hex(e008 + "/d" + std::to_string(b) + "/good_masks_code" + std::to_string(CODES[ci]) + ".txt");
          files++;
          equal += cum == ref;
          std::vector<u32> x;
          std::set_difference(cum.begin(), cum.end(), ref.begin(), ref.end(), std::back_inserter(x));
          only_here += x.size();
          x.clear();
          std::set_difference(ref.begin(), ref.end(), cum.begin(), cum.end(), std::back_inserter(x));
          only_e008 += x.size();
        }
      js << ",\"e008_compare\":{\"files\":" << files << ",\"equal\":" << equal << ",\"masks_only_here\":" << only_here
         << ",\"masks_only_e008\":" << only_e008 << "}";
    }
  } else if (cmd == "words") {
    const std::string mf = argv[6];
    const long capw = atol(argv[7]), capd = atol(argv[8]);
    std::vector<std::pair<int, u32>> todo;
    {
      std::ifstream f(mf);
      req(bool(f), "masks file");
      int c;
      u32 m;
      while (f >> c >> m) {
        int ci = -1;
        for (int i = 0; i < 6; i++)
          if (CODES[i] == c) ci = i;
        req(ci >= 0 && m == canon(m) && std::popcount(m) == 12, "bad mask line");
        todo.push_back({ci, m});
      }
    }
    std::vector<std::string> out(todo.size());
    std::atomic<long> notfound{0}, capped{0};
    par_for(todo.size(), [&](int, u64 q) {
      const int ci = todo[q].first;
      const u32 M = todo[q].second, r0 = RK->rank(M);
      int d = -1;
      for (int t = 0; t <= B; t++)
        if (inL(t, (u32)S0[ci], r0)) { d = t; break; }
      std::ostringstream o;
      if (d < 0) { notfound++; o << "M " << CODES[ci] << " " << M << " -1 0 0 0\n"; out[q] = o.str(); return; }
      struct Fr { u32 idx, r; int j, m; };
      std::vector<uint8_t> w(d);
      std::set<std::array<uint8_t, 96>> prods;
      std::vector<std::string> words;
      long nw = 0;
      bool cap = false;
      // iterative DFS
      std::vector<std::vector<std::pair<u32, u32>>> kids(d + 1);
      std::vector<int> pos(d + 1, 0);
      std::vector<std::pair<u32, u32>> st(d + 1);
      std::vector<std::vector<int>> kmv(d + 1);
      auto expand = [&](int j) {
        kids[j].clear();
        kmv[j].clear();
        pos[j] = 0;
        const u32 idx = st[j].first, Mj = RK->un[st[j].second];
        for (int m : MS) {
          const int i2 = BNEXT[idx][m];
          if (i2 < 0) continue;
          const u32 r2 = RK->rank(canon(MV[m].W(Mj)));
          if (inL(d - j - 1, (u32)i2, r2)) { kids[j].push_back({(u32)i2, r2}); kmv[j].push_back(m); }
        }
      };
      st[0] = {(u32)S0[ci], r0};
      int j = 0;
      if (d == 0) {
        o << "M " << CODES[ci] << " " << M << " 0 1 0 0\n";
        out[q] = o.str();
        return;
      }
      expand(0);
      while (j >= 0) {
        if (pos[j] >= (int)kids[j].size()) { j--; continue; }
        const int k = pos[j]++;
        w[j] = (uint8_t)kmv[j][k];
        st[j + 1] = kids[j][k];
        if (j + 1 == d) {
          nw++;
          std::array<uint8_t, 96> P;
          for (int i = 0; i < 96; i++) P[i] = (uint8_t)i;
          for (int i = 0; i < d; i++) {
            std::array<uint8_t, 96> Q;
            for (int s = 0; s < 96; s++) Q[s] = P[MV[w[i]].g[s]];
            P = Q;
          }
          if ((long)prods.size() < capd && prods.insert(P).second) {
            const u64 key = (u64)st[d].first << 21 | st[d].second;
            auto it = SEEDINFO.find(key);
            std::ostringstream ws;
            ws << "W " << (it == SEEDINFO.end() ? -1 : CODES[it->second.first]) << " " << (it == SEEDINFO.end() ? -1 : it->second.second) << " ";
            for (int i = 0; i < d; i++) ws << (i ? "," : "") << int(w[i]);
            words.push_back(ws.str());
          }
          if (nw >= capw) { cap = true; break; }
          continue;
        }
        j++;
        expand(j);
      }
      if (cap) capped++;
      o << "M " << CODES[ci] << " " << M << " " << d << " " << nw << " " << words.size() << " " << (cap ? 1 : 0) << "\n";
      for (auto& s : words) o << s << "\n";
      out[q] = o.str();
    });
    FILE* f = fopen(argv[9], "w");
    for (auto& s : out) fputs(s.c_str(), f);
    fclose(f);
    js << ",\"word_masks\":" << todo.size() << ",\"not_found\":" << notfound << ",\"capped\":" << capped;
  }
  js << ",\"wall_s\":" << now() - t0 << ",\"status\":\"PASS\"}";
  const char* jp = cmd == "bfs" ? argv[8] : argv[10];
  FILE* jf = fopen(jp, "w");
  fputs(js.str().c_str(), jf);
  fputc('\n', jf);
  fclose(jf);
  fprintf(stderr, "done %.1fs\n", now() - t0);
  return 0;
}
