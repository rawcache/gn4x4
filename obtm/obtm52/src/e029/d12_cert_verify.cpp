// E029-C2 d12_cert_verify: independent checker of the depth-12 peel certificates of src/e029/d12_peel_cert.cpp.
// Shares NO code with build/e025/d12_good5_oracle, src/e014/unsat_pc.hpp, src/e022/indep_peel.cpp, the E026/E027/E028
// engines or the producer.  Uses only r54 (third_party, read-only, compiled: EnhancedState, literal_move, move_edges,
// DenseFullOrbitIndex, raw_encode), G4's clean target table (G4OBTM1; LM must equal r54 move_edges), the raw SS5 mask
// files (artifacts/E026/ss5/d5) and the OBTM depth nib (layer histogram re-counted; the depth-12 classes are read off it).
//
// Per certificate row (id, verdict, |R|, rounds): x0 = representative(id) must be a depth-12 class.  Residual rebuilt
// here: all 12-move strictly descending literal-move paths (levels as sorted, de-duplicated (state, wing label) records,
// L' = L o LM[m]); at depth 0 the literal target t, phi = L o rho_t, code c_t; phi with parity(x0) ^ parity(phi) = 0
// cover phi(g), g in SS5(c_t); R = canonical balanced masks (bit 23 clear) not covered; |R| must equal the certificate.
// PIG: |R| < 1,024.  PEEL: per round the listed masks give the round's removals (kind 1: the list; kind 0: alive minus
// the list, the list must be alive); every removed mask must be alive and must FAIL this file's double-exchange test
// against the round-start residual (S = its 12 slots, T = the rest; edge (i, j) = S[i] - T[j]; edges (i, j), (k, l),
// i != k, j != l, compatible iff the double exchange h ^ {S[i], S[k], T[j], T[l]} is alive; an edge stays only while
// every other row has a compatible live edge and its compatible live edges carry a perfect matching of the other rows
// onto the other columns; the mask survives iff the live edges still carry a perfect matching).  Accepted iff the final
// alive count is < 1,024.  Soundness: a legal cut of an uncovered pairing always passes the test (its own matching), so
// it is never removed; an uncovered pairing would keep 1,024 alive canonical cuts.
//
//   d12_cert_verify check  <nib> <ss5_d5_dir> <clean_tab> <threads> <out.json> <cert>...
//   d12_cert_verify census <nib> <out.json> <cert>...          depth-12 classes of the nib vs certificate ids
//   d12_cert_verify mutate <nib> <ss5_d5_dir> <clean_tab> <threads> <out.json> <cert>   (5 mutation kinds)
// Exit status (E035 audit hardening): 0 = PASS; 2 = verification FAIL (status "FAIL" and a "reason" in <out.json>:
// a rejected / missing / extra / duplicate certificate, a count or histogram mismatch); 1 = FATAL input error (missing,
// unreadable, empty, truncated or malformed file, bad magic, trailing bytes, out-of-range id or value; <out.json> is
// still written with status "FAIL" where the output path is known).  The certificate files, the target table and the
// SS5 family files are read and validated BEFORE the 3.4 GB nib is loaded, so malformed inputs fail fast.
#define ENHANCED_DENSE_BFS_MT_NO_MAIN
#include "enhanced_dense_bfs_mt.cpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <exception>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <mutex>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>
// explicit standard headers (E035: no reliance on transitive includes; Linux GCC / Clang)
#include <bit>
#include <cstddef>
#include <iterator>
#include <utility>

namespace v12 {
using u8 = uint8_t;
using u16 = uint16_t;
using u32 = uint32_t;
using u64 = uint64_t;
constexpr u32 M24 = 0xFFFFFFu;
const u64 kLayers[13] = {4, 9, 41, 406, 4421, 54523, 712560, 9349475, 118573717, 1242871835ull, 4670577531ull, 860329718ull, 17470};
const int kCodes6[6] = {0, 18, 28, 46, 54, 56};
// number of OBTM classes = sum of the 13 layers = the dense index size (checked against the index when it is built);
// used to range-check certificate ids before the (slow) index is built
constexpr u64 kClasses = 6902491710ull;

[[noreturn]] void die(const std::string& m) { throw std::runtime_error(m); }
void need(bool c, const std::string& m) { if (!c) die(m); }
double wt() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
double ct() { timespec ts; clock_gettime(CLOCK_THREAD_CPUTIME_ID, &ts); return ts.tv_sec + 1e-9 * ts.tv_nsec; }
int odd(const u8* p) {
  u8 q[24];
  std::memcpy(q, p, 24);
  int s = 0;
  for (int i = 0; i < 24; ++i) while (q[i] != i) { std::swap(q[i], q[q[i]]); s ^= 1; }
  return s;
}

struct Tab {
  u8 LM[36][24];
  u64 raw[18];
  int code[18];
  u8 rho[18][24];
  explicit Tab(const std::string& p) {
    need(p.find("byun") == std::string::npos && p.find("sigtab") == std::string::npos && p.find("third_party") == std::string::npos, "refusing table path");
    std::ifstream f(p, std::ios::binary);
    need(bool(f), "cannot open target table " + p);
    char mg[8];
    f.read(mg, 8);
    need(bool(f) && std::memcmp(mg, "G4OBTM1\0", 8) == 0, "not a G4OBTM1 table (bad magic or empty file): " + p);
    f.read(reinterpret_cast<char*>(LM), sizeof LM);
    u32 n = 0;
    f.read(reinterpret_cast<char*>(&n), 4);
    need(bool(f), "truncated target table");
    need(n == 18, "18 targets");
    for (int t = 0; t < 18; ++t) {
      u8 c;
      f.read(reinterpret_cast<char*>(&raw[t]), 8);
      f.read(reinterpret_cast<char*>(&c), 1);
      f.read(reinterpret_cast<char*>(rho[t]), 24);
      code[t] = c;
    }
    need(bool(f), "table read (truncated target table)");
    f.peek();
    need(f.eof(), "target table trailing bytes");
    // value ranges (validated before any use: odd() below loops forever on a non-permutation)
    auto perm = [](const u8* q) { u32 s = 0; for (int i = 0; i < 24; ++i) { if (q[i] >= 24) return false; s |= 1u << q[i]; } return s == M24; };
    for (int m = 0; m < 36; ++m) need(perm(LM[m]), "target table: LM row not a permutation of 0..23");
    std::set<u64> distinct;
    for (int t = 0; t < 18; ++t) {
      need(perm(rho[t]), "target table: rho not a permutation of 0..23");
      bool known = false;
      for (int k = 0; k < 6; ++k) known |= kCodes6[k] == code[t];
      need(known, "target table: code outside {0,18,28,46,54,56}");
      // the literal targets are raw_encode(a, b, c, parity 0) by construction (scripts/e028_gen_obtm_targets.py); the
      // parity bit is bit 0 of the raw id (tail = (b, c rank) << 1 | parity, kTail even)
      need((raw[t] & 1) == 0, "target table: target parity bit set");
      distinct.insert(raw[t]);
    }
    need(distinct.size() == 18, "target table: raw target ids not distinct");
  }
  int find(u64 r) const { for (int t = 0; t < 18; ++t) if (raw[t] == r) return t; return -1; }
};

struct Bits {  // 2^24 bits
  std::vector<u64> w = std::vector<u64>(1u << 18, 0);
  bool get(u32 x) const { return w[x >> 6] >> (x & 63) & 1; }
  void on(u32 x) { w[x >> 6] |= 1ull << (x & 63); }
  void off(u32 x) { w[x >> 6] &= ~(1ull << (x & 63)); }
  void on2(u32 x) { on(x); on(x ^ M24); }
  void off2(u32 x) { off(x); off(x ^ M24); }
};

struct World {
  std::array<Permutation, 48> sym;
  std::vector<ChunkTransform> tr;
  std::unique_ptr<AOrbitIndex> ai;
  std::unique_ptr<DenseFullOrbitIndex> idx;
  LiteralMoves mv;
  std::unique_ptr<u8[]> nib;
  u64 ncls = 0;
  std::vector<u32> canon;  // all canonical balanced masks
  int depth(u64 id) const { return (nib[id >> 1] >> ((id & 1) << 2)) & 15; }
};

// index first (no nib: certificate ids are range-checked against it before the nib is read), then the nib
void build_index(World& W) {
  W.sym = enumerate_symmetries();
  for (const auto& s : W.sym) W.tr.emplace_back(s);
  W.ai = std::make_unique<AOrbitIndex>(W.sym, W.tr);
  W.idx = std::make_unique<DenseFullOrbitIndex>(W.tr, *W.ai);
  W.ncls = W.idx->total_orbits;
  need(W.ncls == kClasses, "dense index size differs from the sum of the published layers");
}
// cheap pre-check of the nib (exists, regular size) so that a missing / empty / truncated nib fails before any work
void precheck_nib(const std::string& nibp) {
  std::ifstream f(nibp, std::ios::binary | std::ios::ate);
  need(bool(f), "cannot open nib " + nibp);
  const std::streamoff n = f.tellg();
  need(n == std::streamoff((kClasses + 1) / 2), "nib size " + std::to_string(n) + " != " + std::to_string((kClasses + 1) / 2) + " bytes (missing, empty, truncated or padded nib)");
}
void load_nib(World& W, const std::string& nibp) {
  W.nib.reset(new u8[(W.ncls + 1) / 2]);
  std::ifstream f(nibp, std::ios::binary);
  f.read(reinterpret_cast<char*>(W.nib.get()), std::streamsize((W.ncls + 1) / 2));
  need(bool(f) && f.gcount() == std::streamsize((W.ncls + 1) / 2), "nib read");
  f.peek();
  need(f.eof(), "nib size");
  for (u32 x = 0; x < (1u << 23); ++x) if (std::popcount(x) == 12) W.canon.push_back(x);
  need(W.canon.size() == 1352078, "C(23,12) canonical masks");
}

std::vector<u64> depth12_ids(const World& W, int th, std::array<u64, 16>& H) {
  std::vector<std::vector<u64>> part(th);
  std::vector<std::array<u64, 16>> h(th);
  std::vector<std::thread> pool;
  for (int t = 0; t < th; ++t)
    pool.emplace_back([&, t] {
      h[t].fill(0);
      const u64 lo = W.ncls * u64(t) / th, hi = W.ncls * u64(t + 1) / th;
      for (u64 i = lo; i < hi; ++i) { const int d = W.depth(i); ++h[t][d]; if (d == 12) part[t].push_back(i); }
    });
  for (auto& p : pool) p.join();
  H.fill(0);
  std::vector<u64> v;
  for (int t = 0; t < th; ++t) { for (int d = 0; d < 16; ++d) H[d] += h[t][d]; v.insert(v.end(), part[t].begin(), part[t].end()); }
  std::sort(v.begin(), v.end());
  return v;
}

struct Fams { std::array<std::vector<u32>, 6> F; };
// expected |SS5(code)| for codes 0, 18, 28, 46, 54, 56 (artifacts/E026/ss5/d5; recorded in every E029 run as ss5_sizes)
const size_t kSS5Size[6] = {2616, 2234, 2456, 3454, 2456, 2234};
std::vector<u32> read_masks(const std::string& p) {
  std::ifstream f(p);
  need(bool(f), "family file " + p);
  std::vector<u32> v;
  for (std::string s; std::getline(f, s);) {
    if (!s.empty() && s.back() == '\r') s.pop_back();
    if (s.empty() || s[0] == '#') continue;
    size_t used = 0;
    unsigned long x = 0;
    try { x = std::stoul(s, &used, 16); } catch (const std::exception&) { die("family mask not hexadecimal in " + p); }
    need(used == s.size(), "family mask line has trailing characters in " + p);
    need(x <= M24 && std::popcount(u32(x)) == 12, "family mask");
    v.push_back(u32(x));
  }
  std::vector<u32> u = v;
  std::sort(u.begin(), u.end());
  need(std::adjacent_find(u.begin(), u.end()) == u.end(), "duplicate family mask in " + p);
  return v;
}

// residual of a depth-12 row; returns the signature list too (for the SS5 mutation)
struct Rec { u32 a, b, c; u8 p; u8 L[24]; };
bool rec_less(const Rec& x, const Rec& y) { return std::memcmp(&x, &y, sizeof(Rec)) < 0; }
bool rec_eq(const Rec& x, const Rec& y) { return std::memcmp(&x, &y, sizeof(Rec)) == 0; }

bool rebuild(const World& W, const Tab& T, const Fams& Fm, u64 id, Bits& alive, std::vector<u32>& R, std::vector<std::pair<int, std::array<u8, 24>>>& sigs,
             std::string& why) {
  const EnhancedState x0 = W.idx->representative(id);
  if (W.idx->dense_id(x0) != id || W.depth(id) != 12) { why = "REJECT_NOT_DEPTH12"; return false; }
  std::vector<Rec> cur(1);
  std::memset(&cur[0], 0, sizeof(Rec));
  cur[0].a = x0.a; cur[0].b = x0.b; cur[0].c = x0.c; cur[0].p = x0.parity;
  for (int i = 0; i < 24; ++i) cur[0].L[i] = u8(i);
  for (int d = 12; d > 0; --d) {
    std::vector<Rec> nx;
    int dm[36], nd = 0;  // descending moves of the current state (records are sorted: equal states are adjacent)
    EnhancedState dz[36];
    for (size_t i = 0; i < cur.size(); ++i) {
      if (i == 0 || std::memcmp(&cur[i], &cur[i - 1], offsetof(Rec, L)) != 0) {
        const EnhancedState s{cur[i].a, cur[i].b, cur[i].c, cur[i].p};
        nd = 0;
        for (int m = 0; m < 36; ++m) {
          const EnhancedState z = W.mv.literal_move(s, m);
          if (W.depth(W.idx->dense_id(z)) == d - 1) { dm[nd] = m; dz[nd] = z; ++nd; }
        }
      }
      for (int q = 0; q < nd; ++q) {
        const int m = dm[q];
        const EnhancedState z = dz[q];
        Rec r;
        std::memset(&r, 0, sizeof r);
        r.a = z.a; r.b = z.b; r.c = z.c; r.p = z.parity;
        for (int k = 0; k < 24; ++k) r.L[k] = cur[i].L[T.LM[m][k]];
        nx.push_back(r);
      }
    }
    std::sort(nx.begin(), nx.end(), rec_less);
    nx.erase(std::unique(nx.begin(), nx.end(), rec_eq), nx.end());
    if (nx.size() > 50000000) { why = "ENUM_CAP"; return false; }
    cur.swap(nx);
  }
  std::set<std::pair<int, std::array<u8, 24>>> S;
  for (const Rec& r : cur) {
    const int t = T.find(raw_encode(EnhancedState{r.a, r.b, r.c, r.p}));
    if (t < 0) { why = "REJECT_DEPTH0_NOT_TARGET"; return false; }
    std::array<u8, 24> phi;
    for (int k = 0; k < 24; ++k) phi[k] = r.L[T.rho[t][k]];
    if ((x0.parity ^ odd(phi.data())) != 0) continue;
    int ci = -1;
    for (int k = 0; k < 6; ++k) if (kCodes6[k] == T.code[t]) ci = k;
    if (ci < 0) { why = "REJECT_CODE"; return false; }
    S.insert({ci, phi});
  }
  sigs.assign(S.begin(), S.end());
  Bits cov;
  for (const auto& s : sigs) {
    u32 tb[3][256];
    for (int k = 0; k < 3; ++k)
      for (int v = 0; v < 256; ++v) { u32 m = 0; for (int j = 0; j < 8; ++j) if (v >> j & 1) m |= 1u << s.second[8 * k + j]; tb[k][v] = m; }
    for (u32 g : Fm.F[s.first]) cov.on2(tb[0][g & 255] | tb[1][g >> 8 & 255] | tb[2][g >> 16]);
  }
  R.clear();
  for (u32 h : W.canon) if (!cov.get(h)) { R.push_back(h); alive.on2(h); }
  return true;
}

// perfect matching of the rows in rmask onto columns, adjacency adj (rows -> 12-bit column sets); DFS augmenting paths
bool pm(const u16* adj, u16 rmask) {
  int own[12];
  for (int j = 0; j < 12; ++j) own[j] = -1;
  for (u16 rr = rmask; rr; rr &= rr - 1) {
    const int r0 = std::countr_zero(rr);
    // iterative DFS over alternating paths
    int stk[13], col[13], sp = 0;
    u16 vis = 0;
    stk[0] = r0;
    u16 cand[13];
    cand[0] = adj[r0];
    bool done = false;
    while (sp >= 0 && !done) {
      const u16 avail = cand[sp] & ~vis;
      if (!avail) { --sp; continue; }
      const int j = std::countr_zero(avail);
      vis |= u16(1u << j);
      cand[sp] &= u16(~(1u << j));
      col[sp] = j;
      if (own[j] < 0) {
        for (int k = sp; k >= 0; --k) own[col[k]] = stk[k];
        done = true;
      } else {
        ++sp;
        stk[sp] = own[j];
        cand[sp] = adj[own[j]];
      }
    }
    if (!done) return false;
  }
  return true;
}

// this file's double-exchange test: true iff h (canonical, alive) is NOT removable
bool keeps(const Bits& alive, u32 h) {
  int S[12], T[12], a = 0, b = 0;
  for (int x = 0; x < 24; ++x) { if (h >> x & 1) S[a++] = x; else T[b++] = x; }
  // cm[(i*12+j)][k] = columns l with (i,j)-(k,l) compatible
  static thread_local u16 cm[144][12];
  std::memset(cm, 0, sizeof cm);
  for (int i = 0; i < 12; ++i)
    for (int k = i + 1; k < 12; ++k) {
      const u32 hs = h ^ (1u << S[i]) ^ (1u << S[k]);
      for (int j = 0; j < 12; ++j)
        for (int l = 0; l < 12; ++l) {
          if (l == j) continue;
          if (!alive.get(hs ^ (1u << T[j]) ^ (1u << T[l]))) continue;
          cm[12 * i + j][k] |= u16(1u << l);
          cm[12 * k + l][i] |= u16(1u << j);
        }
    }
  u16 live[12];
  for (int i = 0; i < 12; ++i) live[i] = 0xFFF;
  bool again = true;
  while (again) {
    again = false;
    for (int i = 0; i < 12; ++i) {
      for (u16 jj = live[i]; jj; jj &= jj - 1) {
        const int j = std::countr_zero(jj);
        u16 adj[12];
        bool ok = true;
        for (int k = 0; k < 12; ++k) {
          if (k == i) { adj[k] = 0; continue; }
          adj[k] = u16(cm[12 * i + j][k] & live[k] & ~(1u << j));
          if (!adj[k]) { ok = false; break; }
        }
        if (ok) ok = pm(adj, u16(0xFFF & ~(1u << i)));
        if (!ok) { live[i] &= u16(~(1u << j)); again = true; }
      }
      if (!live[i]) return false;
    }
  }
  return pm(live, 0xFFF);
}

struct CRow { u64 id; int verdict; u32 R; u16 rounds; std::vector<std::pair<u8, std::vector<u32>>> lists; };

// strict framing: the whole file must be a sequence of complete rows (no partial row, no trailing bytes); every
// length field is checked against the bytes left before it is used; ids must be < ncls; verdict in {1, 2}, kind in
// {0, 1}, list values <= 2^24 - 1; an empty file, a bad magic or a file without rows is an error.
std::vector<CRow> read_certs(const std::string& p, u64 ncls) {
  std::ifstream f(p, std::ios::binary | std::ios::ate);
  need(bool(f), "cannot open certificate file: " + p);
  const std::streamoff fsz = f.tellg();
  need(fsz > 0, "empty certificate file: " + p);
  f.seekg(0);
  char mg[8];
  need(fsz >= 8, "truncated certificate file (no magic): " + p);
  f.read(mg, 8);
  need(bool(f) && std::memcmp(mg, "G4D12C1\0", 8) == 0, "not a G4D12C1 certificate file: " + p);
  std::streamoff pos = 8;
  auto rd = [&](void* dst, std::streamoff n, const char* what) {
    need(n <= fsz - pos, "truncated certificate file " + p + " (" + what + " at byte " + std::to_string(pos) + ")");
    f.read(reinterpret_cast<char*>(dst), n);
    need(bool(f) && f.gcount() == n, "read error in certificate file " + p);
    pos += n;
  };
  std::vector<CRow> v;
  while (pos < fsz) {
    CRow c;
    u8 vd;
    rd(&c.id, 8, "row id");
    rd(&vd, 1, "verdict");
    rd(&c.R, 4, "|R|");
    rd(&c.rounds, 2, "rounds");
    need(c.id < ncls, "certificate id " + std::to_string(c.id) + " out of range in " + p);
    need(vd == 1 || vd == 2, "verdict byte " + std::to_string(int(vd)) + " out of range in " + p);
    need(c.R <= 1352078u, "|R| out of range in " + p);
    c.verdict = vd;
    for (int r = 0; r < c.rounds; ++r) {
      u8 kind;
      u32 cnt, nb;
      rd(&kind, 1, "round kind");
      rd(&cnt, 4, "round count");
      rd(&nb, 4, "round byte length");
      need(kind <= 1, "round kind out of range in " + p);
      need(std::streamoff(nb) <= fsz - pos, "truncated certificate file " + p + " (round list of " + std::to_string(nb) + " bytes)");
      std::string buf(nb, '\0');
      rd(buf.data(), nb, "round list");
      std::vector<u32> L;
      u64 prev = 0;
      size_t i = 0;
      while (i < buf.size()) {
        u64 x = 0;
        int sh = 0;
        for (;;) { need(i < buf.size() && sh < 35, "varint"); const u8 c8 = u8(buf[i++]); x |= u64(c8 & 127) << sh; sh += 7; if (!(c8 & 128)) break; }
        prev += x;
        need(prev <= M24, "list value out of range in " + p);
        L.push_back(u32(prev));
      }
      need(L.size() == cnt, "list count");
      c.lists.push_back({kind, std::move(L)});
    }
    v.push_back(std::move(c));
  }
  need(pos == fsz, "trailing bytes in certificate file " + p);
  need(!v.empty(), "certificate file has no rows: " + p);
  return v;
}

struct Out { std::string v; u64 R = 0, tested = 0, core = 0; double ms = 0, ms_rebuild = 0; };

Out check(const World& W, const Tab& T, const Fams& Fm, const CRow& c, int threshold = 1024) {
  Out o;
  const double c0 = ct();
  auto ret = [&](const std::string& v) { o.v = v; o.ms = 1000 * (ct() - c0); return o; };
  Bits alive;
  std::vector<u32> R;
  std::vector<std::pair<int, std::array<u8, 24>>> sigs;
  std::string why;
  if (!rebuild(W, T, Fm, c.id, alive, R, sigs, why)) return ret(why);
  o.ms_rebuild = 1000 * (ct() - c0);
  o.R = R.size();
  if (R.size() != c.R) return ret("REJECT_R_MISMATCH");
  if (c.verdict == 1) { o.core = R.size(); return ret(R.size() < u64(threshold) && c.rounds == 0 ? "CERTIFIED_PIG" : "REJECT_PIG"); }
  if (c.verdict != 2) return ret("REJECT_VERDICT");
  std::vector<u32> cur = R;  // alive canonical, sorted
  for (const auto& rl : c.lists) {
    const std::vector<u32>& L = rl.second;
    for (size_t i = 1; i < L.size(); ++i) if (L[i - 1] >= L[i]) return ret("REJECT_LIST_ORDER");
    std::vector<u32> rem, next;
    if (rl.first == 1) {
      for (u32 h : L) if (!std::binary_search(cur.begin(), cur.end(), h)) return ret("REJECT_REMOVED_NOT_ALIVE");
      rem = L;
      std::set_difference(cur.begin(), cur.end(), L.begin(), L.end(), std::back_inserter(next));
    } else if (rl.first == 0) {
      for (u32 h : L) if (!std::binary_search(cur.begin(), cur.end(), h)) return ret("REJECT_SURVIVOR_NOT_ALIVE");
      std::set_difference(cur.begin(), cur.end(), L.begin(), L.end(), std::back_inserter(rem));
      next = L;
    } else return ret("REJECT_KIND");
    for (u32 h : rem) { ++o.tested; if (keeps(alive, h)) return ret("REJECT_REMOVAL_NOT_JUSTIFIED"); }
    for (u32 h : rem) alive.off2(h);
    cur.swap(next);
  }
  o.core = cur.size();
  return ret(cur.size() < u64(threshold) ? "CERTIFIED_PEEL" : "REJECT_CORE_GE_1024");
}

std::string quant(std::vector<double> v) {
  std::sort(v.begin(), v.end());
  const size_t n = v.size();
  double m = 0;
  for (double x : v) m += x;
  std::ostringstream o;
  o << "{\"n\":" << n << ",\"mean\":" << (n ? m / n : 0) << ",\"median\":" << (n ? v[n / 2] : 0) << ",\"p90\":" << (n ? v[n * 9 / 10] : 0)
    << ",\"max\":" << (n ? v[n - 1] : 0) << "}";
  return o.str();
}
// ---- E035: failure reporting (status "FAIL" + reason in the output JSON, nonzero exit) ----
std::string jesc(const std::string& s) {
  std::string o;
  for (const char ch : s) {
    if (ch == '"' || ch == '\\') { o += '\\'; o += ch; }
    else if (u8(ch) < 0x20) o += ' ';
    else o += ch;
  }
  return o;
}
std::string g_out, g_tool;  // set once the argument paths passed the refusal check
void write_fatal(const std::string& why) {
  if (g_out.empty()) return;
  std::ofstream f(g_out);
  f << "{\"tool\":\"" << jesc(g_tool) << "\",\"status\":\"FAIL\",\"reason\":\"FATAL: " << jesc(why) << "\"}\n";
}
// run f(q) for q < n on th threads; the first exception of any worker is re-thrown on the calling thread
template <class F>
void par_run(int th, size_t n, F f) {
  std::atomic<size_t> next{0};
  std::mutex mu;
  std::exception_ptr err;
  std::vector<std::thread> pool;
  for (int t = 0; t < th; ++t)
    pool.emplace_back([&] {
      try {
        for (size_t q; (q = next++) < n;) f(q);
      } catch (...) {
        std::lock_guard<std::mutex> g(mu);
        if (!err) err = std::current_exception();
        next = n;
      }
    });
  for (auto& p : pool) p.join();
  if (err) std::rethrow_exception(err);
}
}  // namespace v12

int main(int argc, char** argv) {
  using namespace v12;
  try {
    std::cout << std::unitbuf;
    need(argc >= 5, "usage: d12_cert_verify check|census|mutate ...");
    const std::string mode = argv[1];
    for (int a = 2; a < argc; ++a) {
      const std::string s = argv[a];
      need(s.find("byun") == std::string::npos && s.find("sigtab") == std::string::npos && s.find("third_party") == std::string::npos, "refusing a byun / sigtab / third_party path");
    }
    need(mode == "census" || mode == "check" || mode == "mutate" || mode == "dumpsigs", "mode");
    g_tool = "d12_cert_verify " + mode + " (src/e029/d12_cert_verify.cpp)";
    if (mode == "census") g_out = argv[3];
    else {
      need(argc >= 8, "usage: check|mutate <nib> <ss5_d5_dir> <clean_tab> <threads> <out.json> <cert>...");
      g_out = argv[6];
    }
    const double T0 = wt();
    World W;  // the index is built after the inputs are validated (it takes seconds)
    std::ostringstream js;
    js << "{\"tool\":\"d12_cert_verify " << mode << " (src/e029/d12_cert_verify.cpp: r54 + G4OBTM1 + raw SS5 + nib; no oracle / unsat_pc / indep_peel code)\"";
    // a verification failure: the JSON so far + status FAIL + reason, exit 2
    auto fail_out = [&](const std::string& why) {
      js << ",\"status\":\"FAIL\",\"reason\":\"" << jesc(why) << "\",\"wall_s\":" << wt() - T0 << "}";
      std::ofstream(g_out) << js.str() << "\n";
      std::cout << js.str() << "\n";
      std::cerr << "FAIL " << why << "\n";
      return 2;
    };
    if (mode == "census") {
      // certificate files first (framing, id range, duplicates), then the nib
      std::set<u64> cert;
      u64 rows = 0;
      for (int a = 4; a < argc; ++a) for (const CRow& c : read_certs(argv[a], kClasses)) { cert.insert(c.id); ++rows; }
      if (rows != cert.size()) {
        js << ",\"certificate_rows\":" << rows << ",\"distinct_ids\":" << cert.size() << ",\"duplicates\":" << rows - cert.size();
        return fail_out("duplicate certificate ids: " + std::to_string(rows - cert.size()));
      }
      precheck_nib(argv[2]);
      build_index(W);
      load_nib(W, argv[2]);
      std::array<u64, 16> H;
      const std::vector<u64> d12 = depth12_ids(W, 8, H);
      int hist_eq = 0;
      for (int d = 0; d < 16; ++d) hist_eq += d < 13 && H[d] == kLayers[d];
      bool hist_ok = hist_eq == 13;
      for (int d = 13; d < 16; ++d) hist_ok &= H[d] == 0;
      u64 missing = 0, extra = 0;
      for (u64 id : d12) missing += !cert.count(id);
      for (u64 id : cert) extra += !std::binary_search(d12.begin(), d12.end(), id);
      js << ",\"nib_histogram_equal_published\":\"" << hist_eq << "/13\",\"depth12_classes\":" << d12.size() << ",\"certificate_rows\":" << rows << ",\"distinct_ids\":"
         << cert.size() << ",\"missing\":" << missing << ",\"extra\":" << extra << ",\"duplicates\":" << rows - cert.size();
      std::string why;
      if (!hist_ok) why = "nib layer histogram differs from the published OBTM counts";
      else if (d12.size() != kLayers[12]) why = "depth-12 class count " + std::to_string(d12.size()) + " != 17470";
      else if (missing) why = std::to_string(missing) + " depth-12 classes without a certificate";
      else if (extra) why = std::to_string(extra) + " certificate ids that are not depth-12 classes";
      else if (rows != kLayers[12]) why = "certificate rows " + std::to_string(rows) + " != 17470";
      if (!why.empty()) return fail_out(why);
      js << ",\"status\":\"PASS\"";
      js << ",\"wall_s\":" << wt() - T0 << "}";
      std::ofstream(argv[3]) << js.str() << "\n";
      std::cout << js.str() << "\n";
      return 0;
    }
    const std::string d5 = argv[3], outp = argv[6];
    const int th = std::stoi(argv[5]);
    need(th >= 1 && th <= 1024, "threads");
    // inputs read and validated before the nib: certificates, target table, SS5 families
    std::vector<CRow> C;
    for (int a = 7; a < argc; ++a) { auto v = read_certs(argv[a], kClasses); C.insert(C.end(), v.begin(), v.end()); }
    u64 dup = 0;
    {
      std::vector<u64> ids;
      for (const CRow& c : C) ids.push_back(c.id);
      std::sort(ids.begin(), ids.end());
      for (size_t i = 1; i < ids.size(); ++i) dup += ids[i] == ids[i - 1];
    }
    if (dup && mode == "check") {
      js << ",\"certificate_rows\":" << C.size() << ",\"duplicates\":" << dup;
      return fail_out("duplicate certificate ids: " + std::to_string(dup));
    }
    const Tab T(argv[4]);
    int lm = 0;
    for (int m = 0; m < 36; ++m) {
      Permutation w;
      for (int i = 0; i < 24; ++i) w[i] = u8(i);
      move_edges(w, m);
      bool e = true;
      for (int i = 0; i < 24; ++i) e &= T.LM[m][i] == w[i];
      lm += e;
    }
    need(lm == 36, "LM differs from r54 move_edges");
    Fams Fm;
    for (int k = 0; k < 6; ++k) {
      Fm.F[k] = read_masks(d5 + "/good_masks_code" + std::to_string(kCodes6[k]) + ".txt");
      need(Fm.F[k].size() == kSS5Size[k], "|SS5(" + std::to_string(kCodes6[k]) + ")| = " + std::to_string(Fm.F[k].size()) + " != " + std::to_string(kSS5Size[k]));
    }
    precheck_nib(argv[2]);
    build_index(W);
    load_nib(W, argv[2]);
    for (int t = 0; t < 18; ++t) need(odd(T.rho[t]) == 0 && W.depth(W.idx->dense_id(raw_decode(T.raw[t]))) == 0, "target table entry");
    js << ",\"LM_equal_r54_move_edges\":\"36/36\",\"targets_depth0\":\"18/18\",\"ss5_sizes\":[";
    for (int k = 0; k < 6; ++k) js << (k ? "," : "") << Fm.F[k].size();
    js << "]";
    js << ",\"certificate_rows\":" << C.size() << ",\"threads\":" << th << ",\"setup_s\":" << wt() - T0;
    auto par = [&](size_t n, auto f) { par_run(th, n, f); };
    const double w0 = wt();
    int rc = 0;
    if (mode == "check") {
      std::vector<Out> O(C.size());
      par(C.size(), [&](size_t q) { O[q] = check(W, T, Fm, C[q]); });
      std::map<std::string, u64> cnt;
      std::vector<double> ms;
      u64 tested = 0;
      std::ofstream rj(outp + ".rows.jsonl");
      for (size_t q = 0; q < C.size(); ++q) {
        ++cnt[O[q].v];
        ms.push_back(O[q].ms);
        tested += O[q].tested;
        rj << "{\"id\":" << C[q].id << ",\"v\":\"" << O[q].v << "\",\"R\":" << O[q].R << ",\"tested\":" << O[q].tested << ",\"core\":" << O[q].core
           << ",\"ms\":" << O[q].ms << ",\"ms_rebuild\":" << O[q].ms_rebuild << "}\n";
      }
      const u64 ok = cnt["CERTIFIED_PIG"] + cnt["CERTIFIED_PEEL"];
      js << ",\"counts\":{";
      bool first = true;
      for (auto& kv : cnt) { if (!kv.second) continue; js << (first ? "" : ",") << "\"" << kv.first << "\":" << kv.second; first = false; }
      const bool pass = ok == C.size() && !C.empty() && dup == 0;
      js << "},\"certified\":" << ok << ",\"masks_tested\":" << tested << ",\"ms_per_row\":" << quant(ms) << ",\"wall_rows_s\":" << wt() - w0
         << ",\"status\":\"" << (pass ? "PASS" : "FAIL") << "\"";
      if (!pass) { js << ",\"reason\":\"" << C.size() - ok << " of " << C.size() << " certificate rows not certified\""; rc = 2; std::cerr << "FAIL " << C.size() - ok << " of " << C.size() << " certificate rows not certified\n"; }
    } else if (mode == "mutate") {
      // pick up to 4 PEEL rows with at least one round and one PIG row if present
      std::vector<size_t> pk;
      for (size_t q = 0; q < C.size() && pk.size() < 4; ++q) if (C[q].verdict == 2 && C[q].rounds > 0) pk.push_back(q);
      need(!pk.empty(), "no PEEL certificate to mutate");
      const char* names[5] = {"corrupted_witness", "omitted_residual_mask", "flipped_ss5_bit", "wrong_class_id", "core_eq_1024"};
      std::vector<std::array<std::string, 5>> res(pk.size());
      std::vector<std::string> base(pk.size());
      par(pk.size(), [&](size_t i) {
        const CRow& c = C[pk[i]];
        base[i] = check(W, T, Fm, c).v;
        // (1) corrupted witness: a covered (non-residual) mask inserted into the first round's list
        {
          CRow m = c;
          Bits al;
          std::vector<u32> R;
          std::vector<std::pair<int, std::array<u8, 24>>> sg;
          std::string why;
          need(rebuild(W, T, Fm, c.id, al, R, sg, why) && !sg.empty() && !R.empty(), "mutate: unmutated row does not rebuild: " + why);
          u32 bad = 0;
          for (u32 h : W.canon) if (!al.get(h)) { bad = h; break; }
          auto& L = m.lists[0].second;
          L.insert(std::lower_bound(L.begin(), L.end(), bad), bad);
          res[i][0] = check(W, T, Fm, m).v;
          // (2) omitted residual mask: the certificate claims |R| - 1
          CRow m2 = c;
          m2.R = c.R - 1;
          res[i][1] = check(W, T, Fm, m2).v;
          // (3) flipped SS5 bit: g = phi^-1(h) for the first signature and the first residual mask, added to SS5(code)
          Fams F2 = Fm;
          const auto& s0 = sg.front();
          u8 inv[24];
          for (int j = 0; j < 24; ++j) inv[s0.second[j]] = u8(j);
          u32 g = 0;
          for (int x = 0; x < 24; ++x) if (R.front() >> x & 1) g |= 1u << inv[x];
          if (g >> 23 & 1) g ^= M24;
          F2.F[s0.first].push_back(g);
          res[i][2] = check(W, T, F2, c).v;
          // (4) wrong class id: another certificate's id
          CRow m4 = c;
          m4.id = C[(pk[i] + 1) % C.size()].id;
          res[i][3] = check(W, T, Fm, m4).v;
          // (5) core == 1,024: the last round's list adjusted so that exactly 1,024 masks stay alive (all removals valid)
          CRow m5 = c;
          std::vector<u32> cur = R;
          for (size_t r = 0; r + 1 < m5.lists.size(); ++r) {
            const auto& rl = m5.lists[r];
            std::vector<u32> nx;
            if (rl.first == 1) std::set_difference(cur.begin(), cur.end(), rl.second.begin(), rl.second.end(), std::back_inserter(nx));
            else nx = rl.second;
            cur.swap(nx);
          }
          auto& last = m5.lists.back();
          std::vector<u32> after;
          if (last.first == 1) std::set_difference(cur.begin(), cur.end(), last.second.begin(), last.second.end(), std::back_inserter(after));
          else after = last.second;
          std::vector<u32> removed;
          std::set_difference(cur.begin(), cur.end(), after.begin(), after.end(), std::back_inserter(removed));
          while (after.size() < 1024 && !removed.empty()) { after.push_back(removed.back()); removed.pop_back(); }
          std::sort(after.begin(), after.end());
          last.first = 0;
          last.second = after;
          res[i][4] = after.size() == 1024 ? check(W, T, Fm, m5).v : std::string("NOT_CONSTRUCTED");
        }
      });
      int rej_all = 0, base_ok = 0;
      for (auto& b : base) base_ok += b == "CERTIFIED_PEEL";
      js << ",\"rows\":" << pk.size() << ",\"unmutated_certified\":" << base_ok << ",\"mutations\":{";
      for (int k = 0; k < 5; ++k) {
        int rej = 0;
        std::map<std::string, int> h;
        for (size_t i = 0; i < pk.size(); ++i) { ++h[res[i][k]]; rej += res[i][k].rfind("REJECT", 0) == 0; }
        rej_all += rej == int(pk.size());
        js << (k ? "," : "") << "\"" << names[k] << "\":{\"rejected\":" << rej << ",\"of\":" << pk.size() << ",\"verdicts\":{";
        bool f = true;
        for (auto& kv : h) { js << (f ? "" : ",") << "\"" << kv.first << "\":" << kv.second; f = false; }
        js << "}}";
      }
      const bool pass = rej_all == 5 && base_ok == int(pk.size());
      js << "},\"mutations_rejected\":\"" << rej_all << "/5\",\"status\":\"" << (pass ? "PASS" : "FAIL") << "\"";
      if (!pass) { js << ",\"reason\":\"a mutation was accepted or an unmutated row was not certified\""; rc = 2; std::cerr << "FAIL mutation test failed\n"; }
    } else if (mode == "dumpsigs") {
      // for the Python re-check (scripts/e029_d12_pycheck.py): per certificate row, the bit-0 signature records
      // (code, phi[24]) this checker's own BFS found; file <out.json>.d/<id>.sigs = "G4SIGS29" u64 id u32 n
      // then n x (u8 code, u8 phi[24]).  The Python side rebuilds F and R from the raw SS5 files itself.
      const std::string dir = outp + ".d";
      need(std::system(("mkdir -p '" + dir + "'").c_str()) == 0, "mkdir");
      std::vector<u64> nsig(C.size()), nR(C.size());
      par(C.size(), [&](size_t q) {
        Bits alive;
        std::vector<u32> R;
        std::vector<std::pair<int, std::array<u8, 24>>> sigs;
        std::string why;
        need(rebuild(W, T, Fm, C[q].id, alive, R, sigs, why), "rebuild failed: " + why);
        std::ofstream f(dir + "/" + std::to_string(C[q].id) + ".sigs", std::ios::binary);
        f.write("G4SIGS29", 8);
        const u64 id = C[q].id;
        const u32 n = u32(sigs.size());
        f.write(reinterpret_cast<const char*>(&id), 8);
        f.write(reinterpret_cast<const char*>(&n), 4);
        for (const auto& s : sigs) {
          const u8 code = u8(kCodes6[s.first]);
          f.write(reinterpret_cast<const char*>(&code), 1);
          f.write(reinterpret_cast<const char*>(s.second.data()), 24);
        }
        need(bool(f), "write " + dir);
        nsig[q] = n; nR[q] = R.size();
      });
      js << ",\"rows\":[";
      for (size_t q = 0; q < C.size(); ++q) js << (q ? "," : "") << "{\"id\":" << C[q].id << ",\"sigs\":" << nsig[q] << ",\"R\":" << nR[q] << "}";
      js << "],\"dir\":\"" << dir << "\",\"status\":\"DONE\"";
    } else die("mode");
    js << ",\"wall_s\":" << wt() - T0 << "}";
    std::ofstream(outp) << js.str() << "\n";
    std::cout << js.str() << "\n";
    return rc;
  } catch (const std::exception& e) {
    std::cerr << "FATAL " << e.what() << "\n";
    v12::write_fatal(e.what());
    return 1;
  }
}
