// E017-B verify_bt10_nosigtab: the E013 independent BT depth-10 certificate verifier (src/e013/verify_bt10_certs.cpp,
// unchanged logic) with every geom.py / Byun sigtab.bin input replaced by cube3d-derived tables:
//   * BT centre tables, BT wing tables and the 48 symmetries' centre/wing tables: artifacts/E017/cube3d_tables/r54/
//     {bt_moves_r54_cube3d,bt_wing_cube3d,sym_tables_cube3d}.txt (scripts/e017_cube3d_audit.py, anchored to r54 slot
//     numbering through the pinned r54 cycle definitions only);
//   * the 18 literal targets (raw id, centre code, rho_t): artifacts/E017/cube3d_tables/r54/targets_cube3d.txt, built
//     on cube3d (own raw encoding; frame rotation chosen on cube3d; its Good_6 image equals sigtab's for every
//     code-matching frame, results/E017/sigtab_free_audit.json).  No sigtab.bin is opened: any argument naming
//     "sigtab" is refused, and every table argument must lie under artifacts/E017/cube3d_tables/.
// Good_6^BT (artifacts/E012/good_bt/d6, reproduced bit for bit by E014's independent indep_p2_bt), the depth table
// bt_r54_depth.nib, the max-layer id list and bt10_certs.bin are read as in E013 (sha256 pinned by the caller).
// Usage: verify_bt10_nosigtab <nib> <maxids> <certs.bin> <good6dir> <targets_cube3d.txt> <bt_moves_r54_cube3d.txt>
//                             <bt_wing_cube3d.txt> <sym_tables_cube3d.txt> <threads> <out.json> [--mutations]
#define main full_orbit_index_main_unused
#include "full_orbit_index.cpp"
#undef main

#include <cstring>
#include <map>
#include <memory>

#include <atomic>
#include <chrono>
#include <fstream>
#include <iostream>
#include <random>
#include <sstream>
#include <thread>

namespace vb {
using u64 = uint64_t;
using u32 = uint32_t;
constexpr u64 NC = 6902491710ull;
constexpr u32 NR = 1352078;  // C(23, 12)
constexpr u32 W24 = 0xFFFFFF;
constexpr u32 NWB = (NR + 63) / 64;

void die(const std::string& s) { std::cerr << "VERIFY FAIL: " << s << "\n"; std::exit(3); }
void need(bool c, const std::string& s) { if (!c) die(s); }

std::vector<std::vector<long long>> rows(const std::string& p) {
  std::ifstream f(p);
  need(bool(f), "open " + p);
  std::vector<std::vector<long long>> r;
  std::string l;
  while (std::getline(f, l)) {
    if (l.empty() || l[0] == '#') continue;
    std::istringstream is(l);
    std::vector<long long> v;
    long long x;
    while (is >> x) v.push_back(x);
    r.push_back(v);
  }
  return r;
}

// combinadic rank of a canonical mask (bit 23 clear, popcount 12): sum over set bits p_0 < ... < p_11 of C(p_i, i+1)
struct Comb {
  u32 T[3][256][13];
  Comb() {
    u64 Cb[25][25] = {};
    for (int n = 0; n < 25; ++n) { Cb[n][0] = 1; for (int k = 1; k <= n; ++k) Cb[n][k] = Cb[n - 1][k - 1] + (k <= n - 1 ? Cb[n - 1][k] : 0); }
    for (int byte = 0; byte < 3; ++byte)
      for (int v = 0; v < 256; ++v)
        for (int lowc = 0; lowc <= 12; ++lowc) {
          u64 s = 0;
          int idx = lowc;
          for (int j = 0; j < 8; ++j)
            if (v >> j & 1) { ++idx; s += (idx <= 24) ? Cb[8 * byte + j][idx] : 0; }
          T[byte][v][lowc] = u32(s);
        }
  }
  inline u32 rank(u32 h) const {
    const u32 b0 = h & 255, b1 = (h >> 8) & 255, b2 = h >> 16;
    const int c0 = std::popcount(b0), c1 = c0 + std::popcount(b1);
    return T[0][b0][0] + T[1][b1][c0] + T[2][b2][c1];
  }
};

struct Img {  // mask image: bit j -> bit A[j]
  u32 t[3][256];
  void set(const uint8_t* A) {
    for (int k = 0; k < 3; ++k)
      for (int v = 0; v < 256; ++v) {
        u32 r = 0;
        for (int j = 0; j < 8; ++j) if (v >> j & 1) r |= 1u << A[8 * k + j];
        t[k][v] = r;
      }
  }
  inline u32 operator()(u32 h) const { return t[0][h & 255] | t[1][(h >> 8) & 255] | t[2][h >> 16]; }
};
inline u32 cn(u32 h) { return (h & 0x800000u) ? (h ^ W24) : h; }

struct St { u32 a, b, c; uint8_t p; };
inline u32 by_dest(const uint8_t* d, u32 m) { u32 r = 0; for (; m; m &= m - 1) r |= 1u << d[std::countr_zero(m)]; return r; }
inline u32 by_src(const uint8_t* s, u32 m) { u32 r = 0; for (int q = 0; q < 24; ++q) r |= ((m >> s[q]) & 1u) << q; return r; }
struct K4 { u32 a, b, c, p; bool operator==(const K4& o) const { return a == o.a && b == o.b && c == o.c && p == o.p; } };
inline K4 kk(const St& s) { const u32 o = W24 ^ s.a; return {s.a, std::min(s.b, o ^ s.b), std::min(s.c, s.a ^ s.c), s.p}; }

struct V {
  std::unique_ptr<uint8_t[]> nib;
  std::array<Permutation, 48> syms;
  std::vector<ChunkTransform> tr;
  std::unique_ptr<AOrbitIndex> A;
  std::unique_ptr<DenseFullOrbitIndex> I;
  uint8_t cd[54][24], wsrc[54][24], mp[54];          // centre dest, wing source, parity
  uint8_t sc[48][24], sw[48][24], swinv[48][24];     // symmetry centre source, wing source
  u64 traw[18];
  int tcode[18];
  uint8_t rho[18][24];
  std::map<int, std::vector<u32>> good;
  Comb cb;
  std::vector<u32> un;  // own unrank table: un[cb.rank(m)] = m
  std::vector<u64> d4, d10;
  std::vector<St> rep4;
  std::vector<std::array<K4, 48>> img4;
  std::vector<std::vector<u64>> U;
  std::vector<u32> upop;
  inline int dep(u64 id) const { return (nib[id >> 1] >> ((id & 1) << 2)) & 15; }
  inline St mv(const St& s, int m) const { return {by_dest(cd[m], s.a), by_dest(cd[m], s.b), by_dest(cd[m], s.c), uint8_t(s.p ^ mp[m])}; }
  inline St sy(const St& s, int k) const { return {by_src(sc[k], s.a), by_src(sc[k], s.b), by_src(sc[k], s.c), s.p}; }
  inline u64 id_of(const St& s) const { return I->dense_id(EnhancedState{s.a, s.b, s.c, s.p}); }
  int slot(u64 id) const { auto it = std::lower_bound(d4.begin(), d4.end(), id); return (it != d4.end() && *it == id) ? int(it - d4.begin()) : -1; }
};

template <class F>
void pfor(int th, u64 n, F f) {
  std::atomic<u64> nx{0};
  std::vector<std::thread> T;
  for (int t = 0; t < th; ++t) T.emplace_back([&, t] { for (u64 i; (i = nx.fetch_add(1)) < n;) f(t, i); });
  for (auto& x : T) x.join();
}

int parity(const uint8_t* p) {
  int c = 0;
  bool s[24] = {};
  for (int i = 0; i < 24; ++i) if (!s[i]) { ++c; for (int j = i; !s[j]; j = p[j]) s[j] = true; }
  return (24 - c) & 1;
}

void load(V& X, char** a, std::ostringstream& js) {
  // a: nib maxids certs good6 targets_cube3d bt_moves_cube3d bt_wing_cube3d sym_tables_cube3d
  X.syms = enumerate_symmetries();
  for (auto& s : X.syms) X.tr.emplace_back(s);
  X.A = std::make_unique<AOrbitIndex>(X.syms, X.tr);
  X.I = std::make_unique<DenseFullOrbitIndex>(X.tr, *X.A);
  need(X.I->total_orbits == NC, "class count");
  auto g = rows(a[5]);
  need(g.size() == 54, "54 geom moves");
  auto w = rows(a[6]);
  need(w.size() == 54, "54 wing rows");
  for (int m = 0; m < 54; ++m) {
    need(g[m].size() == 25 && w[m].size() == 50 && w[m][0] == m, "move row shape");
    X.mp[m] = uint8_t(g[m][0]);
    need(w[m][1] == g[m][0], "parity files disagree");
    for (int i = 0; i < 24; ++i) { X.cd[m][i] = uint8_t(g[m][1 + i]); X.wsrc[m][i] = uint8_t(w[m][26 + i]); }
    for (int i = 0; i < 24; ++i) need(X.cd[m][w[m][2 + i]] == i, "centre source/dest files disagree");
    need(parity(X.wsrc[m]) == X.mp[m], "wing parity");
  }
  auto s = rows(a[7]);
  need(s.size() == 48, "48 syms");
  for (int k = 0; k < 48; ++k) {
    for (int i = 0; i < 24; ++i) { X.sc[k][i] = uint8_t(s[k][2 + i]); X.sw[k][i] = uint8_t(s[k][26 + i]); }
    for (int i = 0; i < 24; ++i) { need(X.sc[k][i] == X.syms[k][i], "sym centre != r54"); X.swinv[k][X.sw[k][i]] = uint8_t(i); }
    need(parity(X.sw[k]) == 0, "odd sym");
  }
  {  // cube3d targets: "t raw code rho[24]" text rows (no sigtab.bin)
    for (int i = 4; i <= 7; ++i) {
      const std::string p = a[i];
      need(p.find("sigtab") == std::string::npos, "sigtab input refused");
      need(p.find("artifacts/E017/cube3d_tables/") != std::string::npos, "table must be cube3d-derived");
    }
    std::ifstream f(a[4]);
    need(bool(f), "targets file");
    std::string l;
    int t = 0;
    while (std::getline(f, l)) {
      if (l.empty() || l[0] == '#') continue;
      std::istringstream is(l);
      long long tt, raw, code;
      is >> tt >> raw >> code;
      need(tt == t && t < 18, "target order");
      X.traw[t] = u64(raw);
      X.tcode[t] = uint8_t(code);
      for (int q = 0; q < 24; ++q) { int v; is >> v; need(v >= 0 && v < 24, "rho range"); X.rho[t][q] = uint8_t(v); }
      need(bool(is), "target row");
      need(parity(X.rho[t]) == 0, "odd rho");
      ++t;
    }
    need(t == 18, "18 targets");
  }
  for (int c : {0, 18, 28, 46, 54, 56}) {
    std::ifstream f(std::string(a[3]) + "/good_masks_code" + std::to_string(c) + ".txt");
    need(bool(f), "good file");
    std::string l;
    auto& v = X.good[c];
    while (std::getline(f, l)) {
      if (l.empty() || l[0] == '#') continue;
      const u32 h = u32(std::stoul(l, nullptr, 16));
      need(std::popcount(h) == 12 && !(h & 0x800000u), "good mask not canonical");
      v.push_back(h);
    }
    std::sort(v.begin(), v.end());
    need(std::adjacent_find(v.begin(), v.end()) == v.end(), "dup good");
  }
  // move squares (centres via dest maps converted to source arrays, wings) and target covariance
  uint8_t csrc[54][24];
  for (int m = 0; m < 54; ++m) for (int i = 0; i < 24; ++i) csrc[m][X.cd[m][i]] = uint8_t(i);
  int nsq = 0;
  for (int k = 0; k < 48; ++k) {
    std::vector<int> seen(54, 0);
    for (int m = 0; m < 54; ++m) {
      int hit = -1;
      for (int m2 = 0; m2 < 54 && hit < 0; ++m2) {
        if (X.mp[m2] != X.mp[m]) continue;
        for (int k2 = 0; k2 < 48; ++k2) {
          bool ok = true;
          for (int q = 0; q < 24 && ok; ++q) ok = X.sc[k][csrc[m][q]] == csrc[m2][X.sc[k2][q]] && X.sw[k][X.wsrc[m][q]] == X.wsrc[m2][X.sw[k2][q]];
          if (ok) { hit = m2; break; }
        }
      }
      need(hit >= 0, "square");
      seen[hit]++;
      ++nsq;
    }
    for (int m = 0; m < 54; ++m) need(seen[m] == 1, "square bijection");
  }
  std::vector<std::vector<u32>> G(18);
  for (int t = 0; t < 18; ++t) {
    Img P;
    P.set(X.rho[t]);
    for (u32 h : X.good[X.tcode[t]]) G[t].push_back(cn(P(h)));
    std::sort(G[t].begin(), G[t].end());
  }
  int ncv = 0;
  for (int k = 0; k < 48; ++k)
    for (int t2 = 0; t2 < 18; ++t2) {
      const EnhancedState e = raw_decode(X.traw[t2]);
      const St im = X.sy(St{e.a, e.b, e.c, e.parity}, k);
      const u64 r = raw_encode(EnhancedState{im.a, im.b, im.c, im.p});
      int t = -1;
      for (int q = 0; q < 18; ++q) if (X.traw[q] == r) t = q;
      need(t >= 0, "target image");
      Img P;
      P.set(X.sw[k]);
      std::vector<u32> v;
      for (u32 h : G[t]) v.push_back(cn(P(h)));
      std::sort(v.begin(), v.end());
      need(v == G[t2], "target covariance");
      ++ncv;
    }
  js << "\"move_squares\":" << nsq << ",\"target_covariance\":" << ncv;
}

void scan(V& X, int th, const std::string& maxids, std::ostringstream& js) {
  std::ifstream f("/dev/null");
  std::vector<std::vector<u64>> p4(th), p10(th);
  const u64 ch = 1ull << 26, n = (NC + ch - 1) / ch;
  std::vector<u64> cnt16(16 * th, 0);
  pfor(th, n, [&](int t, u64 c) {
    for (u64 id = c * ch, e = std::min(NC, id + ch); id < e; ++id) {
      const int d = X.dep(id);
      ++cnt16[16 * t + d];
      if (d == 4) p4[t].push_back(id);
      if (d == 10) p10[t].push_back(id);
    }
  });
  for (int t = 0; t < th; ++t) { X.d4.insert(X.d4.end(), p4[t].begin(), p4[t].end()); X.d10.insert(X.d10.end(), p10[t].begin(), p10[t].end()); }
  std::sort(X.d4.begin(), X.d4.end());
  std::sort(X.d10.begin(), X.d10.end());
  u64 unv = 0, above = 0;
  for (int t = 0; t < th; ++t) { unv += cnt16[16 * t + 15]; for (int d = 11; d < 15; ++d) above += cnt16[16 * t + d]; }
  need(unv == 0 && above == 0, "nib has unvisited or depth > 10 entries");
  std::ifstream m(maxids, std::ios::binary | std::ios::ate);
  const u64 nm = u64(m.tellg()) / 8;
  m.seekg(0);
  std::vector<u64> mx(nm);
  m.read(reinterpret_cast<char*>(mx.data()), nm * 8);
  need(mx == X.d10, "maxids file != scanned depth-10 set");
  js << ",\"depth4_classes\":" << X.d4.size() << ",\"depth10_classes\":" << X.d10.size() << ",\"maxids_equal_scan\":true";
}

void rebuild_u4(V& X, int th, std::ostringstream& js) {
  X.un.assign(NR, 0xFFFFFFFFu);
  for (u32 hi = 0; hi < (1u << 11); ++hi)
    for (u32 lo = 0; lo < 4096; ++lo)
      if (std::popcount(hi) + std::popcount(lo) == 12) {
        const u32 m = hi << 12 | lo, r = X.cb.rank(m);
        need(r < NR && X.un[r] == 0xFFFFFFFFu, "combinadic rank not a bijection");
        X.un[r] = m;
      }
  const size_t n = X.d4.size();
  X.rep4.resize(n); X.img4.resize(n); X.U.resize(n); X.upop.resize(n);
  std::atomic<u64> words{0}, edges{0};
  pfor(th, n, [&](int, u64 i) {
    const EnhancedState e = X.I->representative(X.d4[i]);
    const St y{e.a, e.b, e.c, e.parity};
    X.rep4[i] = y;
    for (int k = 0; k < 48; ++k) X.img4[i][k] = kk(X.sy(y, k));
    std::vector<u64>& B = X.U[i];
    B.assign(NWB, 0);
    struct Fr { St s; uint8_t L[24]; int r; };
    std::vector<Fr> stack;
    Fr f0{y, {}, 4};
    for (int q = 0; q < 24; ++q) f0.L[q] = uint8_t(q);
    stack.push_back(f0);
    u64 nw = 0, ne = 0;
    while (!stack.empty()) {
      const Fr f = stack.back();
      stack.pop_back();
      if (f.r == 0) {
        const u64 r = raw_encode(EnhancedState{f.s.a, f.s.b, f.s.c, f.s.p});
        int t = -1;
        for (int q = 0; q < 18; ++q) if (X.traw[q] == r) t = q;
        need(t >= 0, "4-word end is not a literal target");
        uint8_t phi[24];
        for (int q = 0; q < 24; ++q) phi[q] = f.L[X.rho[t][q]];
        need((y.p ^ parity(phi)) == 0, "legality bit 1");
        Img P;
        P.set(phi);
        for (u32 h : X.good[X.tcode[t]]) { const u32 rr = X.cb.rank(cn(P(h))); B[rr >> 6] |= 1ull << (rr & 63); }
        ++nw;
        continue;
      }
      for (int m = 0; m < 54; ++m) {
        const St z = X.mv(f.s, m);
        if (X.dep(X.id_of(z)) != f.r - 1) continue;
        ++ne;
        Fr g{z, {}, f.r - 1};
        for (int q = 0; q < 24; ++q) g.L[q] = f.L[X.wsrc[m][q]];
        stack.push_back(g);
      }
    }
    need(nw > 0, "depth-4 class without a 4-word");
    u32 c = 0;
    for (u64 x : B) c += std::popcount(x);
    X.upop[i] = c;
    words += nw;
    edges += ne;
  });
  u64 tot = 0;
  for (u32 c : X.upop) tot += c;
  js << ",\"u4_rebuild\":{\"classes\":" << n << ",\"words\":" << words.load() << ",\"descending_edges_checked\":" << edges.load()
     << ",\"coverage_total\":" << tot << "}";
}

struct Rec { u64 id; uint8_t tag, nh; u32 R; std::vector<std::array<uint8_t, 6>> w; };

// recompute the residual of a record; returns "" if it verifies, else the reason
std::string check(const V& X, const Rec& r, std::vector<u32>& R) {
  const auto& UU = X.U;
  if (X.dep(r.id) != 10) return "row not depth 10";
  if (r.nh == 0) return "no prefixes";
  const EnhancedState e = X.I->representative(r.id);
  const St x0{e.a, e.b, e.c, e.parity};
  R.clear();
  for (int h = 0; h < r.nh; ++h) {
    St y = x0;
    uint8_t L[24];
    for (int q = 0; q < 24; ++q) L[q] = uint8_t(q);
    for (int s = 0; s < 6; ++s) {
      const int m = r.w[h][s];
      if (m >= 54) return "bad move index";
      y = X.mv(y, m);
      uint8_t L2[24];
      for (int q = 0; q < 24; ++q) L2[q] = L[X.wsrc[m][q]];
      std::memcpy(L, L2, 24);
    }
    const u64 id = X.id_of(y);
    if (X.dep(id) != 4) return "prefix end not depth 4";
    const int sl = X.slot(id);
    if (sl < 0) return "depth-4 slot";
    const K4 ky = kk(y);
    int k = -1;
    for (int q = 0; q < 48 && k < 0; ++q) if (X.img4[sl][q] == ky) k = q;
    if (k < 0) return "no symmetry";
    uint8_t psi[24], pinv[24];
    for (int q = 0; q < 24; ++q) psi[q] = L[X.swinv[k][q]];
    for (int q = 0; q < 24; ++q) pinv[psi[q]] = uint8_t(q);
    const auto& B = UU[sl];
    if (h == 0) {  // all canonical masks not in U4, mapped into the row frame
      Img P;
      P.set(psi);
      for (u32 wd = 0; wd < NWB; ++wd) {
        u64 zb = ~B[wd];
        if (wd == NWB - 1) zb &= (1ull << (NR - 64 * (NWB - 1))) - 1;
        for (; zb; zb &= zb - 1) R.push_back(cn(P(X.un[64 * wd + std::countr_zero(zb)])));
      }
    } else {
      Img P;
      P.set(pinv);
      size_t o = 0;
      for (size_t i = 0; i < R.size(); ++i) { const u32 rr = X.cb.rank(cn(P(R[i]))); if (!(B[rr >> 6] >> (rr & 63) & 1)) R[o++] = R[i]; }
      R.resize(o);
    }
  }
  if (R.size() != r.R) return "residual size differs from record";
  if ((r.tag == 1 || r.tag == 2) && R.size() > 1023) return "pigeonhole tag with |R| > 1023";
  if (r.tag == 0) return "OPEN row";
  return "";
}

std::vector<Rec> read_certs(const std::string& p) {
  std::ifstream f(p, std::ios::binary);
  char mg[8];
  f.read(mg, 8);
  need(std::memcmp(mg, "G4BT10C1", 8) == 0, "cert magic");
  u64 n = 0;
  f.read(reinterpret_cast<char*>(&n), 8);
  need(bool(f) && n == 2113678, "unexpected BT50 certificate count");
  std::vector<Rec> v(n);
  for (auto& r : v) {
    f.read(reinterpret_cast<char*>(&r.id), 8);
    f.read(reinterpret_cast<char*>(&r.tag), 1);
    f.read(reinterpret_cast<char*>(&r.nh), 1);
    f.read(reinterpret_cast<char*>(&r.R), 4);
    need(bool(f) && r.tag == 1 && r.nh > 0 && r.nh <= 32 && r.R <= 1023, "expected a BT50 PIG10 record");
    r.w.resize(r.nh);
    for (auto& w : r.w) f.read(reinterpret_cast<char*>(w.data()), 6);
  }
  need(bool(f), "cert read");
  f.peek();
  need(f.eof(), "trailing bytes in cert file");
  return v;
}
}  // namespace vb

int main(int argc, char** argv) {
  using namespace vb;
  std::cout << std::unitbuf;
  if (argc < 11) { std::cerr << "usage: see header\n"; return 2; }
  for (int i = 1; i <= 8; ++i)  // refuse any sigtab input before a single file is opened
    if (std::string(argv[i]).find("sigtab") != std::string::npos) { std::cerr << "sigtab input refused\n"; return 3; }
  for (int i = 5; i <= 8; ++i)
    if (std::string(argv[i]).find("artifacts/E017/cube3d_tables/") == std::string::npos) {
      std::cerr << "table must be cube3d-derived\n"; return 3;
    }
  const int th = std::stoi(argv[9]);
  const bool mut = argc > 11 && std::string(argv[11]) == "--mutations";
  const auto T0 = std::chrono::steady_clock::now();
  V X;
  std::ostringstream js;
  js << "{\"tool\":\"verify_bt10_nosigtab\",";
  char* a[8] = {argv[1], argv[2], argv[3], argv[4], argv[5], argv[6], argv[7], argv[8]};
  load(X, a, js);
  X.nib.reset(new uint8_t[(NC + 1) / 2]);
  {
    std::ifstream f(argv[1], std::ios::binary);
    f.read(reinterpret_cast<char*>(X.nib.get()), (NC + 1) / 2);
    need(bool(f), "nib");
  }
  scan(X, th, argv[2], js);
  rebuild_u4(X, th, js);
  std::vector<Rec> C = read_certs(argv[3]);
  // ids exactly once and equal to the depth-10 set
  std::vector<u64> ids;
  for (auto& r : C) ids.push_back(r.id);
  std::sort(ids.begin(), ids.end());
  const bool dup = std::adjacent_find(ids.begin(), ids.end()) != ids.end();
  const bool seteq = ids == X.d10;
  js << ",\"records\":" << C.size() << ",\"duplicate_ids\":" << (dup ? "true" : "false") << ",\"ids_equal_depth10_set\":" << (seteq ? "true" : "false");
  std::atomic<u64> okc{0}, bad{0}, hits{0};
  std::vector<u64> tagc(4, 0);
  for (auto& r : C) ++tagc[std::min<int>(r.tag, 3)];
  std::vector<std::string> why(C.size());
  std::vector<std::vector<u32>> Rb(th);
  std::atomic<u64> maxR{0};
  pfor(th, C.size(), [&](int t, u64 i) {
    why[i] = check(X, C[i], Rb[t]);
    hits += C[i].nh;
    if (why[i].empty()) { ++okc; u64 m = maxR.load(); while (Rb[t].size() > m && !maxR.compare_exchange_weak(m, Rb[t].size())) {} }
    else ++bad;
  });
  js << ",\"tags\":{\"OPEN\":" << tagc[0] << ",\"PIG10\":" << tagc[1] << ",\"PIG10_DEEP\":" << tagc[2] << ",\"UNSAT_PC10\":" << tagc[3]
     << "},\"pigeonhole_rows_verified\":" << okc.load() << ",\"rows_rejected\":" << bad.load() << ",\"prefixes_replayed\":" << hits.load()
     << ",\"max_residual\":" << maxR.load();
  js << ",\"first_failures\":[";
  int shown = 0;
  for (size_t i = 0; i < C.size() && shown < 10; ++i)
    if (!why[i].empty()) { js << (shown ? "," : "") << "{\"id\":" << C[i].id << ",\"why\":\"" << why[i] << "\"}"; ++shown; }
  js << "]";
  bool mutation_ok = !mut;
  if (mut) {  // 10 mutations, each must be rejected
    bool eligible = false;
    for (const auto& r : C) if (r.nh >= 3) eligible = true;
    need(eligible && !bad && seteq && !dup, "invalid input for mutation tests");
    std::mt19937_64 rng(20261214);
    std::vector<u32> R;
    int rej = 0;
    std::ostringstream mj;
    for (int t = 0; t < 10; ++t) {
      Rec r = C[rng() % C.size()];
      while (r.tag != 1 || r.nh < 3) r = C[rng() % C.size()];
      std::string kind, res;
      if (t < 2) {
        kind = "corrupted_prefix_move";
        const int h = int(rng() % r.nh), s = int(rng() % 6);
        r.w[h][s] = uint8_t((r.w[h][s] + 1 + rng() % 53) % 54);
        res = check(X, r, R);
      } else if (t < 4) {
        kind = "truncated_prefix_list";
        r.w.pop_back(); --r.nh;
        res = check(X, r, R);
      } else if (t < 6) {
        kind = "swapped_dense_id";
        const Rec& o = C[rng() % C.size()];
        r.id = o.id != r.id ? o.id : r.id + 1;
        res = check(X, r, R);
      } else if (t < 8) {
        kind = "fake_final_R";
        r.R = r.R ? r.R - 1 : 1;
        res = check(X, r, R);
      } else {
        kind = "altered_mask_bit";  // clear one U4 bit (in place, restored) so that this row's residual changes
        const EnhancedState e = X.I->representative(r.id);
        St y{e.a, e.b, e.c, e.parity};
        for (int s = 0; s < 6; ++s) y = X.mv(y, r.w[0][s]);
        const int sl = X.slot(X.id_of(y));
        bool done = false;
        for (u32 tries = 0; tries < 4000 && !done; ++tries) {
          const u32 rr = u32(rng() % NR);
          u64& wd = X.U[sl][rr >> 6];
          if (!(wd >> (rr & 63) & 1)) continue;
          wd &= ~(1ull << (rr & 63));
          if (!check(X, r, R).empty()) done = true;
          wd |= 1ull << (rr & 63);
        }
        res = done ? "mutated table changes the residual" : "";
      }
      const bool rejected = !res.empty();
      rej += rejected;
      mj << (t ? "," : "") << "{\"kind\":\"" << kind << "\",\"rejected\":" << (rejected ? "true" : "false") << ",\"reason\":\"" << res << "\"}";
    }
    mutation_ok = (rej == 10);
    js << ",\"mutations\":{\"rejected\":" << rej << ",\"of\":10,\"cases\":[" << mj.str() << "]}";
  }
  const bool pass = !dup && seteq && bad == 0 && tagc[1] == C.size() && okc == C.size() && maxR <= 1023 && mutation_ok;
  const double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - T0).count();
  js << ",\"wall_s\":" << wall << ",\"status\":\"" << (pass ? "PASS" : "FAIL") << "\"}";
  std::ofstream(argv[10]) << js.str() << "\n";
  std::cout << js.str() << "\n";
  return pass ? 0 : 1;
}
