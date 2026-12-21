// E031 d11_dual_verify_v3 = src/e030/d11_dual_verify_v2.cpp with two hash-mode accelerations (cuts mode unchanged):
//   * family kills (11-move words of the anchor's family) test survivors in index space: tau = (phi [o sigma])^-1 o A,
//     H(tau(P)) = XOR over P's 12 slot pairs of Z_tau[e] (this file's own SplitMix64 keys of the 276 slot pairs); a
//     miss in this file's own 2^25-bit Bloom filter of H over the B-set proves tau(P) is not in it; a hit is decided
//     exactly (relabel, rank, binary search), so every verdict equals d11_dual_verify_v2's;
//   * the per-candidate bit-law check computes the crossing parity of A(P) as the sign of its pair word
//     (lo_1 hi_1 lo_2 hi_2 ..., pairs ordered by lo; the Pfaffian sign identity sign = (-1)^crossings), cross-checked
//     at load against the plain definition on every B-set pairing and on 1,000,000 seeded random matchings.
// Original header follows.
// E030-B2 d11_dual_verify_v2: independent checker of the depth-11 dual-anchor witness-word certificates (G4D11C1)
// written by src/e029/d11_dual_fast.cpp (statuses 1-3, code-46 anchor) and src/e030/d11_dual_v2.cpp (statuses 1-6;
// 4-6 = secondary code-18/56 anchor).  Shares NO code with any producer, the E026/E027/E028 engines, e007 or unsat_pc:
// no descent, no search, no depth table, no symmetry table, no witness table.  Built only from
//   * r54 (third_party, read-only, compiled): EnhancedState, LiteralMoves::literal_move (36 OBTM moves), move_edges,
//     DenseFullOrbitIndex::representative / dense_id, raw_encode;
//   * G4's clean target table (magic G4OBTM1; LM must equal r54 move_edges for all 36 moves), parsed here;
//   * B(46, 0) and B(18, 0) (sorted pairing ranks; every pairing re-checked here: no legal bit-0 cut in SS6_complete);
//   * SS6_complete (d6) and SS5 (d5) family files, parsed here;
//   * sigma (24 integers, --sigma file), used only for code-56 anchors / hash kills: ACCEPTED ONLY IF the verifier
//     checks here that sigma is an even permutation and sigma(SS6_complete(18)) = SS6_complete(56) as sets (bit j of a
//     mask -> bit sigma[j]).  Then a code-56 word phi covers exactly what the code-18 relabelling phi o sigma covers, and
//     B(56, 0) = sigma(B(18, 0)); soundness does not depend on where sigma came from.
// Per certificate row (id, status, words): x0 = representative(id) (dense_id round trip); every word is replayed from x0
// with literal moves, wing labels L' = L o LM[m]; the end state must be a literal target t; phi = L o rho_t, code c_t,
// full legality bit parity(x0) ^ parity(phi) = 0; an 11-move word covers with SS6_complete(c_t), a 12-move word with
// SS5(c_t).  Word 0 = anchor: an 11-move code-46 word (statuses 1-3) or an 11-move code-18/56 word (statuses 4-6).
// Candidates Q = A(P), P in B(family, 0), A = phi_anchor (o sigma for code 56); each candidate's anchor-image cut is
// checked to be a legal row cut of bit par(x0) (bit law).  Kill tests per word:
//   --mode cuts : killed iff some legal row cut h of (Q, par(x0)) has phi^-1(h) in the word's family (Gray-code walk
//                 over the 4,096 cut choices; direct, no B-set lookup);
//   --mode hash : 11-move words of the anchor's family (code 46; or code 18 / 56): killed iff the pull-back
//                 (phi o [sigma])^-1(Q) is NOT in B(family, 0) (sorted-vector binary search); all other words as cuts.
// VERIFIED iff no candidate survives.  Status consistency is also checked (1/4: only anchor-family 11-move words;
// 2/5: no 12-move word; 3/6: some 12-move word).
//
//   d11_dual_verify_v2 check|mutate --mode hash|cuts --tab T --b46 F --d6 D --d5 D --cert C --threads N --out J
//                      [--b18 F --sigma F] [--trials N] [--dump-phis F (check: per certificate x0 and each word's replayed code / phi)]
//     mutate: 5 kinds on the first N certificates (drop the last word, corrupt a move, flip the parity bit, anchor word
//     from another row, wrong class id); every mutated certificate must be rejected.
// Exit status (E035 audit hardening): 0 = PASS; 3 = verification FAIL (status "FAIL" and a "reason" in --out: a
// rejected or duplicate certificate, a mutation accepted); 1 = FATAL input error (missing, unreadable, empty,
// truncated or malformed file, bad magic, trailing bytes, out-of-range id / status / move, a family or B-set whose size
// differs from the recorded one; --out is still written with status "FAIL" where the path is known).  The target
// table and the certificate file are validated before the families and B-sets are loaded.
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
#include <exception>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <mutex>
#include <random>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>
// explicit standard headers (E035: no reliance on transitive includes; Linux GCC / Clang)
#include <bit>
#include <cstddef>
#include <utility>

namespace v30 {
using u8 = uint8_t;
using u16 = uint16_t;
using u32 = uint32_t;
using u64 = uint64_t;
using Mate = std::array<u8, 24>;
const int kCode[6] = {0, 18, 28, 46, 54, 56};
// number of OBTM classes (the dense index size, checked when the index is built); certificate ids are range-checked
// against it before the (slow) index is built
constexpr u64 kClasses = 6902491710ull;
constexpr int C18 = 1, C46 = 3, C56 = 5;

[[noreturn]] void die(const std::string& m) { throw std::runtime_error(m); }
void need(bool c, const std::string& m) { if (!c) die(m); }
double tnow() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
int sign_of(const u8* p) {
  u8 q[24];
  std::memcpy(q, p, 24);
  int s = 0;
  for (int i = 0; i < 24; ++i)
    while (q[i] != i) { std::swap(q[i], q[q[i]]); s ^= 1; }
  return s;
}
void refuse(const std::string& p) {
  need(p.find("byun") == std::string::npos && p.find("sigtab") == std::string::npos && p.find("third_party") == std::string::npos,
       "refusing a sigtab / byun / third_party data path");
}

struct Targets {  // G4OBTM1: LM[36][24], u32 n = 18, n x (u64 raw, u8 code, u8 rho[24])
  u8 LM[36][24];
  u64 raw[18];
  int code[18];
  u8 rho[18][24];
  explicit Targets(const std::string& p) {
    std::ifstream f(p, std::ios::binary);
    need(bool(f), "cannot open target table " + p);
    char mg[8];
    f.read(mg, 8);
    need(bool(f) && std::memcmp(mg, "G4OBTM1\0", 8) == 0, "not a G4OBTM1 table (bad magic or empty file): " + p);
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
    // value ranges, validated before any use (sign_of loops forever on a non-permutation)
    auto perm = [](const u8* q) { u32 s = 0; for (int i = 0; i < 24; ++i) { if (q[i] >= 24) return false; s |= 1u << q[i]; } return s == 0xFFFFFFu; };
    for (int m = 0; m < 36; ++m) need(perm(LM[m]), "target table: LM row not a permutation of 0..23");
    std::set<u64> distinct;
    for (int t = 0; t < 18; ++t) {
      need(perm(rho[t]), "target table: rho not a permutation of 0..23");
      bool known = false;
      for (int k = 0; k < 6; ++k) known |= kCode[k] == code[t];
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

struct Fam {  // 2^24-bit membership, a mask and its complement
  std::vector<u64> bits;
  std::vector<u32> raw;
  Fam() : bits(1u << 18, 0) {}
  void put(u32 h) { raw.push_back(h); for (u32 x : {h, h ^ 0xFFFFFFu}) bits[x >> 6] |= 1ull << (x & 63); }
  bool in(u32 h) const { return bits[h >> 6] >> (h & 63) & 1; }
  u64 count() const { u64 n = 0; for (u64 w : bits) n += std::popcount(w); return n; }
};
// expected |SS6_complete(code)| (artifacts/E027/ss6_complete/d6) and |SS5(code)| (artifacts/E026/ss5/d5), codes 0, 18, 28,
// 46, 54, 56, and the B-set sizes |B(46, 0)| = 592, |B(18, 0)| = 995,192 (recorded in every E030 / E031 run)
const size_t kSS6Size[6] = {38062, 39920, 34626, 79530, 34626, 39920};
const size_t kSS5Size[6] = {2616, 2234, 2456, 3454, 2456, 2234};
constexpr size_t kB46 = 592, kB18 = 995192;
size_t load_fam(const std::string& p, Fam& F) {
  refuse(p);
  std::ifstream f(p);
  need(bool(f), "family file " + p);
  std::string line;
  size_t n = 0;
  while (std::getline(f, line)) {
    if (!line.empty() && line.back() == '\r') line.pop_back();
    if (line.empty() || line[0] == '#') continue;
    size_t used = 0;
    unsigned long x = 0;
    try { x = std::stoul(line, &used, 16); } catch (const std::exception&) { die("family mask not hexadecimal in " + p); }
    need(used == line.size(), "family mask line has trailing characters in " + p);
    const u32 h = u32(x);
    need(x <= 0xFFFFFFu && std::popcount(h) == 12, "family mask not a 12-subset");
    need(!F.in(h) || std::find(F.raw.begin(), F.raw.end(), h) == F.raw.end(), "duplicate family mask in " + p);
    F.put(h);
    ++n;
  }
  return n;
}

// pairing rank: per round the lowest free slot i is paired with its mate; digit = free slots below the mate other
// than i; radices 23, 21, ..., 1
Mate unrank(u64 r) {
  int dg[12];
  for (int k = 11; k >= 0; --k) { const u64 b = u64(23 - 2 * k); dg[k] = int(r % b); r /= b; }
  need(r == 0, "pairing rank out of range");
  Mate M;
  M.fill(255);
  for (int k = 0; k < 12; ++k) {
    int i = 0;
    while (M[i] != 255) ++i;
    int cnt = dg[k];
    for (int x = 0; x < 24; ++x) {
      if (x == i || M[x] != 255) continue;
      if (cnt-- == 0) { M[i] = u8(x); M[x] = u8(i); break; }
    }
    need(M[i] != 255, "pairing rank digit");
  }
  return M;
}
u64 rank(const Mate& M) {  // same digits as the definition above, with a 24-bit free-slot mask
  u32 fr = 0xFFFFFFu;
  u64 r = 0;
  for (int k = 0; k < 12; ++k) {
    const int i = std::countr_zero(fr);
    const u32 below = fr & ((1u << M[i]) - 1) & ~(1u << i);
    r = r * u64(23 - 2 * k) + u64(std::popcount(below));
    fr &= ~((1u << i) | (1u << M[i]));
  }
  return r;
}
u64 rank_slow(const Mate& M) {  // the plain definition (load-time cross-check of rank)
  bool fr[24];
  for (int x = 0; x < 24; ++x) fr[x] = true;
  u64 r = 0;
  for (int k = 0; k < 12; ++k) {
    int i = 0;
    while (!fr[i]) ++i;
    int d = 0;
    for (int x = 0; x < M[i]; ++x) d += fr[x] && x != i;
    r = r * u64(23 - 2 * k) + u64(d);
    fr[i] = fr[M[i]] = false;
  }
  return r;
}

struct Pairs {
  int lo[12], hi[12], q = 0;
  explicit Pairs(const Mate& M) {
    int n = 0;
    for (int x = 0; x < 24; ++x) {
      need(M[x] < 24 && M[M[x]] == x && M[x] != x, "not a perfect matching");
      if (M[x] > x) { lo[n] = x; hi[n] = M[x]; ++n; }
    }
    need(n == 12, "not a perfect matching");
    for (int i = 0; i < 12; ++i)
      for (int j = 0; j < 12; ++j) q ^= int(lo[i] < lo[j] && lo[j] < hi[i] && hi[i] < hi[j]);
  }
  u32 mask(u32 c) const { u32 m = 0; for (int i = 0; i < 12; ++i) m |= 1u << ((c >> i & 1) ? hi[i] : lo[i]); return m; }
  int bit(u32 c) const { return q ^ (std::popcount(c) & 1); }
};

// does some cut of M with legality bit s pull back by phi (bit j of the pre-image = bit phi[j] of the cut) into F?
// Gray-code walk over the 4,096 cut choices; the pre-image mask is updated by one pair per step.
bool covered(const Mate& M, int s, const u8* phi, const Fam& F) {
  const Pairs p(M);
  u8 inv[24];
  for (int j = 0; j < 24; ++j) inv[phi[j]] = u8(j);
  u32 lb[12], hb[12], g = 0;
  for (int i = 0; i < 12; ++i) { lb[i] = 1u << inv[p.lo[i]]; hb[i] = 1u << inv[p.hi[i]]; g |= lb[i]; }
  int b = p.q;  // bit of choice 0
  if (b == s && F.in(g)) return true;
  for (u32 t = 1; t < 4096; ++t) {
    const int i = std::countr_zero(t);
    g ^= lb[i] ^ hb[i];
    b ^= 1;
    if (b == s && F.in(g)) return true;
  }
  return false;
}

struct Ctx {
  std::array<Permutation, 48> sym;
  std::vector<ChunkTransform> tr;
  std::unique_ptr<AOrbitIndex> ai;
  std::unique_ptr<DenseFullOrbitIndex> idx;
  LiteralMoves mv;
};

struct Cert { u64 id; int status; std::vector<std::vector<u8>> words; };

// strict framing: the whole file must be complete rows (no partial row, no trailing bytes); ids < ncls, status 1..6,
// word length 11 or 12, moves < 36; an empty file, a bad magic or a file without rows is an error
std::vector<Cert> read_certs(const std::string& p, u64 ncls) {
  refuse(p);
  std::ifstream f(p, std::ios::binary | std::ios::ate);
  need(bool(f), "cannot open certificate file: " + p);
  const std::streamoff fsz = f.tellg();
  need(fsz > 0, "empty certificate file: " + p);
  need(fsz >= 8, "truncated certificate file (no magic): " + p);
  f.seekg(0);
  char mg[8];
  f.read(mg, 8);
  need(bool(f) && std::memcmp(mg, "G4D11C1\0", 8) == 0, "not a G4D11C1 certificate file");
  std::streamoff pos = 8;
  auto rd = [&](void* dst, std::streamoff n, const char* what) {
    need(n <= fsz - pos, "truncated certificate file " + p + " (" + what + " at byte " + std::to_string(pos) + ")");
    f.read(reinterpret_cast<char*>(dst), n);
    need(bool(f) && f.gcount() == n, "read error in certificate file " + p);
    pos += n;
  };
  std::vector<Cert> v;
  while (pos < fsz) {
    Cert c;
    u8 st;
    u16 nw;
    rd(&c.id, 8, "row id");
    rd(&st, 1, "status");
    rd(&nw, 2, "word count");
    need(c.id < ncls, "certificate id " + std::to_string(c.id) + " out of range");
    need(st >= 1 && st <= 6, "certificate status " + std::to_string(int(st)) + " out of range");
    c.status = st;
    for (int i = 0; i < nw; ++i) {
      u8 len;
      rd(&len, 1, "word length");
      need(len == 11 || len == 12, "word length");
      std::vector<u8> w(len);
      rd(w.data(), len, "word");
      for (u8 m : w) need(m < 36, "move out of range");
      c.words.push_back(w);
    }
    v.push_back(std::move(c));
  }
  need(pos == fsz, "trailing bytes in certificate file " + p);
  need(!v.empty(), "certificate file has no rows: " + p);
  return v;
}

// slot pairs {u, v}, u != v -> 0..275, and this file's own Zobrist keys (SplitMix64, seed "V31Z")
struct PairIdx {
  int ix[24][24];
  u64 Z[276];
  PairIdx() {
    int n = 0;
    for (int u = 0; u < 24; ++u)
      for (int v = u + 1; v < 24; ++v) { ix[u][v] = ix[v][u] = n++; }
    u64 x = 0x5633315Aull;
    for (int e = 0; e < 276; ++e) {
      x += 0x9E3779B97F4A7C15ull;
      u64 z = x;
      z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
      z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
      Z[e] = z ^ (z >> 31);
    }
  }
};
const PairIdx PI;
inline void bloom_bits(u64 h, u32 (&b)[3]) {
  b[0] = u32(h >> 39);
  b[1] = u32((h >> 7) & 0x1FFFFFFu);
  b[2] = u32(((h ^ (h >> 31)) * 0xD6E8FEB86659FD93ull) >> 39);
}
// crossing parity of a perfect matching as the sign of its pair word (Pfaffian sign identity)
inline int cross_fast(const Mate& M) {
  u8 w[24];
  int n = 0;
  for (int x = 0; x < 24; ++x)
    if (M[x] > x) { w[n++] = u8(x); w[n++] = M[x]; }
  bool seen[24] = {};
  int cyc = 0;
  for (int i = 0; i < 24; ++i) {
    if (seen[i]) continue;
    ++cyc;
    for (int j = i; !seen[j]; j = w[j]) seen[j] = true;
  }
  return (24 - cyc) & 1;
}

// crossing parity of the image A(M) of a matching given as 12 (lo, hi) pairs in any order: the sign of the
// sequence A(lo_1) A(hi_1) ... A(lo_12) A(hi_12) (inversion parity) times one transposition per pair whose image
// ends are out of order (re-ordering whole pairs is even).  Also returns the pairs' image ends.
inline int cross_image(const u8* lh, const u8* A, u8* a, u8* b) {
  u32 seen = 0;
  int inv = 0, flips = 0;
  for (int i = 0; i < 12; ++i) {
    const u32 x = A[lh[2 * i]], y = A[lh[2 * i + 1]];
    inv += std::popcount(seen >> x);
    seen |= 1u << x;
    inv += std::popcount(seen >> y);
    seen |= 1u << y;
    flips += x > y;
    a[i] = u8(x);
    b[i] = u8(y);
  }
  return (inv + flips) & 1;
}

struct BSet {
  std::vector<u64> rk;
  std::vector<std::array<u8, 24>> LH;  // P's pairs as lo_1 hi_1 lo_2 hi_2 ... (ascending lo)
  std::vector<u16> c0;                  // the bit-0 base cut choice (bit i: pair i cut at its hi end)
  std::vector<Mate> P;
  std::vector<u32> m0;  // a bit-0 legal cut of each P (its lowest choice c with bit 0)
  std::vector<std::array<uint16_t, 12>> E;  // the 12 slot-pair indices of each P
  std::vector<u64> bloom;                     // 2^25 bits over H(P)
  bool has(u64 r) const { return std::binary_search(rk.begin(), rk.end(), r); }
  bool maybe(u64 h) const {
    u32 b[3];
    bloom_bits(h, b);
    return (bloom[b[0] >> 6] >> (b[0] & 63) & 1) && (bloom[b[1] >> 6] >> (b[1] & 63) & 1) && (bloom[b[2] >> 6] >> (b[2] & 63) & 1);
  }
};

struct Res { std::string v; u64 cand = 0, alive = 0, words = 0; double ms = 0; std::array<u32, 12> wc{}; std::string dump; };  // wc[6 * (len - 11) + ci]

struct Ver {
  const Ctx& X;
  const Targets& T;
  const BSet& B46;
  const BSet& B18;
  const std::array<Fam, 6>& F6;
  const std::array<Fam, 6>& F5;
  const u8* sigma;  // nullptr if not loaded
  bool hash;

  Res check(const Cert& c, int flip_parity, bool dump = false) const {
    Res r;
    const double t0 = tnow();
    r.words = c.words.size();
    auto fail = [&](const char* why) { r.v = why; r.ms = 1000 * (tnow() - t0); return r; };
    if (c.status < 1 || c.status > 6) return fail("REJECT_STATUS");
    const bool sec = c.status >= 4;
    const EnhancedState x0 = X.idx->representative(c.id);
    if (X.idx->dense_id(x0) != c.id) return fail("REJECT_ID");
    const int par = x0.parity ^ flip_parity;
    if (c.words.empty()) return fail("REJECT_EMPTY");
    struct WPhi { u8 phi[24]; int ci; int len; };
    std::vector<WPhi> ws;
    for (const auto& w : c.words) {
      EnhancedState y = x0;
      u8 L[24];
      for (int i = 0; i < 24; ++i) L[i] = u8(i);
      for (u8 m : w) {
        if (m >= 36) return fail("REJECT_MOVE");
        y = X.mv.literal_move(y, m);
        u8 L2[24];
        for (int i = 0; i < 24; ++i) L2[i] = L[T.LM[m][i]];
        std::memcpy(L, L2, 24);
      }
      const int t = T.find(raw_encode(y));
      if (t < 0) return fail("REJECT_NOT_TARGET");
      WPhi f;
      for (int i = 0; i < 24; ++i) f.phi[i] = L[T.rho[t][i]];
      f.ci = -1;
      for (int k = 0; k < 6; ++k) if (kCode[k] == T.code[t]) f.ci = k;
      if (f.ci < 0) return fail("REJECT_CODE");
      if ((par ^ sign_of(f.phi)) != 0) return fail("REJECT_LEGALITY_BIT");
      f.len = int(w.size());
      ++r.wc[6 * (f.len - 11) + f.ci];
      ws.push_back(f);
      if (dump) {  // --dump-phis: this file's own replay of the word (code, phi) for scripts/e030_d11_phys_replay.py
        std::ostringstream o;
        o << (ws.size() > 1 ? "," : "") << "{\"moves\":[";
        for (size_t i = 0; i < w.size(); ++i) o << (i ? "," : "") << int(w[i]);
        o << "],\"code\":" << kCode[f.ci] << ",\"phi\":[";
        for (int i = 0; i < 24; ++i) o << (i ? "," : "") << int(f.phi[i]);
        o << "]}";
        r.dump += o.str();
      }
    }
    auto in_fam = [&](const WPhi& f) { return f.len == 11 && (sec ? (f.ci == C18 || f.ci == C56) : f.ci == C46); };
    if (!in_fam(ws[0])) return fail("REJECT_ANCHOR_FAMILY");
    {  // status consistency
      bool any12 = false, other11 = false, allfam = true;
      for (size_t i = 1; i < ws.size(); ++i) {
        any12 |= ws[i].len == 12;
        other11 |= ws[i].len == 11 && !in_fam(ws[i]);
        allfam &= in_fam(ws[i]);
      }
      const int k = sec ? c.status - 3 : c.status;
      (void)other11;  // informational: a forced single-code secondary run may kill with the other family code in phase 2
      if ((k == 1 && !allfam) || (k == 2 && any12) || (k == 3 && !any12)) return fail("REJECT_STATUS_WORDS");
    }
    if (sec && sigma == nullptr) return fail("REJECT_NO_SIGMA");
    // effective phi of a family word (code 56 -> phi o sigma)
    auto eff = [&](const WPhi& f, u8* out) {
      for (int j = 0; j < 24; ++j) out[j] = f.ci == C56 ? f.phi[sigma[j]] : f.phi[j];
    };
    u8 A[24];
    eff(ws[0], A);
    if ((par ^ sign_of(A)) != 0) return fail("REJECT_ANCHOR_BIT");
    const BSet& B = sec ? B18 : B46;
    std::vector<u32> S;  // surviving candidates as B-set indices; candidate i is Q = A(P_i)
    S.reserve(B.P.size());
    u32 tb[3][256];  // mask image under A, byte tables
    for (int k = 0; k < 3; ++k)
      for (int v = 0; v < 256; ++v) { u32 m = 0; for (int j = 0; j < 8; ++j) if (v >> j & 1) m |= 1u << A[8 * k + j]; tb[k][v] = m; }
    for (size_t bi = 0; bi < B.P.size(); ++bi) {
      const Mate& P = B.P[bi];
      const u32 m = B.m0[bi];
      const u32 h = tb[0][m & 255] | tb[1][m >> 8 & 255] | tb[2][m >> 16];
      if (hash) {
        u8 a[12], b[12];
        const int cr = cross_image(B.LH[bi].data(), A, a, b);  // crossing parity of A(P)
        const u16 ch = B.c0[bi];
        u32 ncq = 0, mk = 0;
        for (int i = 0; i < 12; ++i) {
          const u32 end = (ch >> i & 1) ? b[i] : a[i];  // image of P's chosen end of pair i
          mk |= 1u << end;
          ncq += end == std::max(a[i], b[i]);           // A(P)'s pair cut at its hi end
        }
        if (mk != h) return fail("REJECT_CUT_IMAGE");
        if ((cr ^ (ncq & 1)) != u32(par)) return fail("REJECT_BIT_LAW");
      } else {
        Mate q;
        for (int j = 0; j < 24; ++j) q[A[j]] = A[P[j]];
        const Pairs pq(q);
        u32 cq = 0;
        for (int i = 0; i < 12; ++i) if (h >> pq.hi[i] & 1) cq |= 1u << i;
        if (pq.mask(cq) != h) return fail("REJECT_CUT_IMAGE");
        if (pq.bit(cq) != par) return fail("REJECT_BIT_LAW");
      }
      S.push_back(u32(bi));
    }
    r.cand = S.size();
    for (size_t wi = 1; wi < ws.size() && !S.empty(); ++wi) {
      size_t k = 0;
      if (hash && in_fam(ws[wi])) {
        u8 e[24], inv[24], tau[24];
        eff(ws[wi], e);
        for (int j = 0; j < 24; ++j) inv[e[j]] = u8(j);
        for (int j = 0; j < 24; ++j) tau[j] = inv[A[j]];  // pull-back of A(P) by the word = tau(P)
        u64 zt[276];
        for (int a = 0; a < 24; ++a)
          for (int b2 = a + 1; b2 < 24; ++b2) zt[PI.ix[a][b2]] = PI.Z[PI.ix[tau[a]][tau[b2]]];
        for (size_t i = 0; i < S.size(); ++i) {
          const auto& ed = B.E[S[i]];
          u64 hz = 0;
          for (int t = 0; t < 12; ++t) hz ^= zt[ed[t]];
          if (!B.maybe(hz)) continue;  // tau(P) is not in the B-set: killed
          const Mate& P = B.P[S[i]];
          Mate p2;
          for (int j = 0; j < 24; ++j) p2[tau[j]] = tau[P[j]];
          if (B.has(rank(p2))) S[k++] = S[i];
        }
      } else {
        const Fam& F = ws[wi].len == 11 ? F6[ws[wi].ci] : F5[ws[wi].ci];
        for (size_t i = 0; i < S.size(); ++i) {
          const Mate& P = B.P[S[i]];
          Mate q;
          for (int j = 0; j < 24; ++j) q[A[j]] = A[P[j]];
          if (!covered(q, par, ws[wi].phi, F)) S[k++] = S[i];
        }
      }
      S.resize(k);
    }
    r.alive = S.size();
    r.v = S.empty() ? "VERIFIED" : "REJECT_SURVIVORS";
    r.ms = 1000 * (tnow() - t0);
    return r;
  }
};

std::string quant(std::vector<double> v) {
  std::sort(v.begin(), v.end());
  const size_t n = v.size();
  double m = 0;
  for (double x : v) m += x;
  std::ostringstream o;
  o << "{\"n\":" << n << ",\"mean\":" << (n ? m / n : 0) << ",\"median\":" << (n ? v[n / 2] : 0) << ",\"p90\":" << (n ? v[n * 9 / 10] : 0)
    << ",\"p99\":" << (n ? v[n * 99 / 100] : 0) << ",\"max\":" << (n ? v[n - 1] : 0) << "}";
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
}  // namespace v30

int main(int argc, char** argv) {
  using namespace v30;
  try {
    std::cout << std::unitbuf;
    need(argc >= 2, "usage: d11_dual_verify_v2 check|mutate --mode hash|cuts --tab --b46 --d6 --d5 --cert --threads --out [--b18 --sigma] [--trials]");
    const std::string cmd = argv[1];
    need(cmd == "check" || cmd == "mutate", "command");
    std::map<std::string, std::string> opt;
    for (int a = 2; a < argc; a += 2) {
      const std::string k = argv[a];
      need(k.rfind("--", 0) == 0 && a + 1 < argc, "options are --key value pairs");
      refuse(argv[a + 1]);
      opt[k.substr(2)] = argv[a + 1];
    }
    auto O = [&](const std::string& k) { need(opt.count(k) > 0, "missing --" + k); return opt[k]; };
    if (opt.count("out")) { g_out = opt["out"]; g_tool = "d11_dual_verify_v3 " + cmd + " (src/e031/d11_dual_verify_v3.cpp)"; }
    const std::string mode = O("mode");
    need(mode == "hash" || mode == "cuts", "--mode hash|cuts");
    const int th = std::stoi(O("threads"));
    need(th >= 1 && th <= 1024, "--threads");
    const std::string outp = O("out");
    const double T0 = tnow();
    const Targets T(O("tab"));
    auto par_run = [&](size_t n, auto f) { v30::par_run(th, n, f); };
    std::ostringstream js;
    js << "{\"tool\":\"d11_dual_verify_v3 " << cmd << " --mode " << mode
       << " (src/e031/d11_dual_verify_v3.cpp: r54 + G4OBTM1 + B(46,0) + B(18,0) + checked sigma + SS6_complete/SS5; no G4 engine code)\"";
    // a verification failure: the JSON so far + status FAIL + reason, exit 3
    auto fail_out = [&](const std::string& why) {
      js << ",\"status\":\"FAIL\",\"reason\":\"" << jesc(why) << "\",\"wall_s\":" << tnow() - T0 << "}";
      std::ofstream(outp) << js.str() << "\n";
      std::cout << js.str() << "\n";
      std::cerr << "FAIL " << why << "\n";
      return 3;
    };
    // the certificate file is read and validated (framing, id range, duplicates) before the index, families, B-sets
    const std::vector<Cert> C = read_certs(O("cert"), kClasses);
    u64 dup = 0;
    {
      std::vector<u64> ids;
      for (const auto& c : C) ids.push_back(c.id);
      std::sort(ids.begin(), ids.end());
      for (size_t i = 1; i < ids.size(); ++i) dup += ids[i] == ids[i - 1];
    }
    if (dup && cmd == "check") {
      js << ",\"certificates\":" << C.size() << ",\"duplicates\":" << dup;
      return fail_out("duplicate certificate ids: " + std::to_string(dup));
    }
    Ctx X;
    X.sym = enumerate_symmetries();
    for (const auto& s : X.sym) X.tr.emplace_back(s);
    X.ai = std::make_unique<AOrbitIndex>(X.sym, X.tr);
    X.idx = std::make_unique<DenseFullOrbitIndex>(X.tr, *X.ai);
    need(X.idx->total_orbits == kClasses, "dense index size differs from the number of OBTM classes");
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
    for (int t = 0; t < 18; ++t) need(sign_of(T.rho[t]) == 0 && raw_encode(raw_decode(T.raw[t])) == T.raw[t], "target table entry");
    std::array<Fam, 6> F6, F5;
    js << ",\"LM_equal_r54_move_edges\":\"36/36\",\"ss6c_sizes\":[";
    for (int k = 0; k < 6; ++k) {
      const size_t n = load_fam(O("d6") + "/good_masks_code" + std::to_string(kCode[k]) + ".txt", F6[k]);
      need(n == kSS6Size[k], "|SS6_complete(" + std::to_string(kCode[k]) + ")| = " + std::to_string(n) + " != " + std::to_string(kSS6Size[k]));
      js << (k ? "," : "") << n;
    }
    js << "],\"ss5_sizes\":[";
    for (int k = 0; k < 6; ++k) {
      const size_t n = load_fam(O("d5") + "/good_masks_code" + std::to_string(kCode[k]) + ".txt", F5[k]);
      need(n == kSS5Size[k], "|SS5(" + std::to_string(kCode[k]) + ")| = " + std::to_string(n) + " != " + std::to_string(kSS5Size[k]));
      js << (k ? "," : "") << n;
    }
    js << "]";
    u8 id[24];
    for (int i = 0; i < 24; ++i) id[i] = u8(i);
    auto load_b = [&](const std::string& p, int ci, BSet& B, const char* name, size_t expect) {
      refuse(p);
      std::ifstream f(p, std::ios::binary | std::ios::ate);
      need(bool(f), std::string(name) + " file");
      const size_t n = size_t(f.tellg());
      need(n % 8 == 0, std::string(name) + " size");
      need(n / 8 == expect, std::string(name) + " has " + std::to_string(n / 8) + " pairings, expected " + std::to_string(expect));
      B.rk.resize(n / 8);
      f.seekg(0);
      f.read(reinterpret_cast<char*>(B.rk.data()), std::streamsize(n));
      need(bool(f) && f.gcount() == std::streamsize(n), std::string(name) + " read");
      B.P.resize(B.rk.size());
      B.m0.resize(B.rk.size());
      B.E.resize(B.rk.size());
      B.LH.resize(B.rk.size());
      B.c0.resize(B.rk.size());
      std::atomic<u64> bad{0};
      for (size_t i = 1; i < B.rk.size(); ++i) need(B.rk[i - 1] < B.rk[i], std::string(name) + " not sorted / unique");
      par_run(B.rk.size(), [&](size_t i) {
        B.P[i] = unrank(B.rk[i]);
        bad += rank(B.P[i]) != B.rk[i] || rank_slow(B.P[i]) != B.rk[i];
        bad += covered(B.P[i], 0, id, F6[ci]);
        const Pairs pp(B.P[i]);
        u32 c0 = 0;
        while (pp.bit(c0) != 0) ++c0;
        B.m0[i] = pp.mask(c0);
        bad += cross_fast(B.P[i]) != pp.q;  // the fast crossing parity equals the definition
        int n = 0;
        for (int x = 0; x < 24; ++x)
          if (B.P[i][x] > x) {
            B.LH[i][2 * n] = u8(x);
            B.LH[i][2 * n + 1] = B.P[i][x];
            B.E[i][n++] = uint16_t(PI.ix[x][B.P[i][x]]);
          }
        B.c0[i] = u16(c0);  // Pairs orders its pairs by lo too: choice bit i refers to the same pair
        bad += pp.mask(c0) != B.m0[i];
      });
      B.bloom.assign(1u << 19, 0);
      for (size_t i = 0; i < B.P.size(); ++i) {
        u64 hz = 0;
        for (int t = 0; t < 12; ++t) hz ^= PI.Z[B.E[i][t]];
        u32 b[3];
        bloom_bits(hz, b);
        for (u32 x : b) B.bloom[x >> 6] |= 1ull << (x & 63);
      }
      need(bad == 0, std::string(name) + " pairing re-check failed (rank round trip or a legal bit-0 cut in the family)");
      js << ",\"" << name << "\":" << B.rk.size() << ",\"" << name << "_recheck\":\"" << B.rk.size() << "/" << B.rk.size() << "\"";
    };
    {  // the fast crossing parity against the definition on 1,000,000 seeded random perfect matchings
      std::vector<u64> badr(th, 0);
      par_run(size_t(th), [&](size_t t) {
        std::mt19937_64 rng(20261228 + t);
        for (size_t k = t; k < 1000000; k += size_t(th)) {
          u8 p[24];
          for (int i = 0; i < 24; ++i) p[i] = u8(i);
          std::shuffle(p, p + 24, rng);
          Mate M;
          for (int i = 0; i < 24; i += 2) { M[p[i]] = p[i + 1]; M[p[i + 1]] = p[i]; }
          badr[t] += cross_fast(M) != Pairs(M).q;
          u8 A[24], lh[24], a[12], b[12];
          for (int i = 0; i < 24; ++i) A[i] = u8(i);
          std::shuffle(A, A + 24, rng);
          int n = 0;
          for (int x = 0; x < 24; ++x) if (M[x] > x) { lh[2 * n] = u8(x); lh[2 * n + 1] = M[x]; ++n; }
          Mate Q;
          for (int j = 0; j < 24; ++j) Q[A[j]] = A[M[j]];
          badr[t] += cross_image(lh, A, a, b) != Pairs(Q).q;
        }
      });
      u64 nb = 0;
      for (u64 b : badr) nb += b;
      need(nb == 0, "fast crossing parity differs from the definition");
      js << ",\"cross_fast_vs_definition_random\":\"1000000/1000000\",\"cross_image_vs_definition_random\":\"1000000/1000000\"";
    }
    BSet B46, B18;
    load_b(O("b46"), C46, B46, "b46_0", kB46);
    u8 sigma[24];
    bool have_sigma = false;
    if (opt.count("b18")) {
      load_b(O("b18"), C18, B18, "b18_0", kB18);
      std::ifstream f(O("sigma"));
      need(bool(f), "cannot open sigma file");
      for (int j = 0; j < 24; ++j) { int x; need(bool(f >> x) && x >= 0 && x < 24, "sigma file"); sigma[j] = u8(x); }
      { std::string rest; need(!(f >> rest), "sigma file has trailing content"); }
      bool perm[24] = {};
      for (int j = 0; j < 24; ++j) { need(!perm[sigma[j]], "sigma not a permutation"); perm[sigma[j]] = true; }
      need(sign_of(sigma) == 0, "sigma is odd");
      // sigma(F18) == F56 as sets (with complements): image of every F18 mask is in F56, and equal counts
      for (u32 g : F6[C18].raw) {
        u32 h = 0;
        for (int j = 0; j < 24; ++j) if (g >> j & 1) h |= 1u << sigma[j];
        need(F6[C56].in(h), "sigma(SS6_complete(18)) not inside SS6_complete(56)");
      }
      need(F6[C18].count() == F6[C56].count(), "|SS6_complete(18)| != |SS6_complete(56)|");
      have_sigma = true;
      js << ",\"sigma\":\"even; sigma(SS6_complete(18)) = SS6_complete(56) (" << F6[C18].count() << " masks with complements)\"";
    }
    std::array<u64, 7> st{};
    for (const auto& c : C) if (c.status >= 0 && c.status <= 6) ++st[c.status];
    js << ",\"certificates\":" << C.size() << ",\"by_status\":[" << st[1] << "," << st[2] << "," << st[3] << "," << st[4] << "," << st[5] << "," << st[6]
       << "],\"threads\":" << th << ",\"setup_s\":" << tnow() - T0;
    const Ver V{X, T, B46, B18, F6, F5, have_sigma ? sigma : nullptr, mode == "hash"};
    const double w0 = tnow();
    bool pass = false;
    if (cmd == "check") {
      std::vector<Res> R(C.size());
      const bool dumpp = opt.count("dump-phis") > 0;
      par_run(C.size(), [&](size_t q) { R[q] = V.check(C[q], 0, dumpp); });
      if (dumpp) {
        std::ofstream df(O("dump-phis"));
        for (size_t q = 0; q < C.size(); ++q) {
          const EnhancedState x0 = X.idx->representative(C[q].id);
          df << "{\"id\":" << C[q].id << ",\"status\":" << C[q].status << ",\"v\":\"" << R[q].v << "\",\"x0\":[" << x0.a << "," << x0.b << ","
             << x0.c << "," << int(x0.parity) << "],\"words\":[" << R[q].dump << "]}\n";
        }
      }
      std::map<std::string, u64> cnt;
      std::vector<double> ms;
      u64 nw = 0, nb = 0;
      std::array<u64, 12> wc{};
      std::ofstream rj(outp + ".rows.jsonl");
      for (size_t q = 0; q < C.size(); ++q) {
        ++cnt[R[q].v];
        if (R[q].v == "VERIFIED") for (int k = 0; k < 12; ++k) wc[k] += R[q].wc[k];
        ms.push_back(R[q].ms);
        nw += R[q].words;
        nb += 11;
        for (const auto& w : C[q].words) nb += 1 + w.size();
        rj << "{\"id\":" << C[q].id << ",\"status\":" << C[q].status << ",\"v\":\"" << R[q].v << "\",\"words\":" << R[q].words << ",\"cand\":" << R[q].cand
           << ",\"alive\":" << R[q].alive << ",\"ms\":" << R[q].ms << "}\n";
      }
      js << ",\"counts\":{";
      bool first = true;
      for (auto& kv : cnt) { js << (first ? "" : ",") << "\"" << kv.first << "\":" << kv.second; first = false; }
      pass = cnt["VERIFIED"] == C.size() && !C.empty() && dup == 0;
      js << "},\"verified_words_by_len_code\":{";
      for (int k = 0; k < 12; ++k) js << (k ? "," : "") << "\"" << 11 + k / 6 << ":" << kCode[k % 6] << "\":" << wc[k];
      js << "},\"words\":" << nw << ",\"cert_bytes\":" << nb << ",\"ms_per_cert\":" << quant(ms) << ",\"wall_rows_s\":" << tnow() - w0
         << ",\"status\":\"" << (pass ? "PASS" : "FAIL") << "\"";
      if (!pass) js << ",\"reason\":\"" << C.size() - cnt["VERIFIED"] << " of " << C.size() << " certificates not VERIFIED\"";
    } else {
      const int nt = std::min<int>(std::stoi(O("trials")), int(C.size()) - 1);
      need(nt >= 1, "need at least 2 certificates");
      const char* names[5] = {"drop_last_word", "corrupt_move", "flip_parity_bit", "anchor_from_other_row", "wrong_class_id"};
      std::vector<std::array<std::string, 5>> R(nt);
      std::vector<int> base(nt);
      par_run(size_t(nt), [&](size_t q) {
        const Cert& c = C[q];
        const Cert& o = C[(q + 1) % C.size()];
        base[q] = V.check(c, 0).v == "VERIFIED";
        Cert m;
        m = c; m.words.pop_back(); R[q][0] = V.check(m, 0).v;
        m = c; { auto& w = m.words.back(); w[w.size() / 2] = u8((w[w.size() / 2] + 1) % 36); } R[q][1] = V.check(m, 0).v;
        R[q][2] = V.check(c, 1).v;
        m = c; m.words[0] = o.words[0]; R[q][3] = V.check(m, 0).v;
        m = c; m.id = o.id; R[q][4] = V.check(m, 0).v;
      });
      int nb = 0, rej_all = 0;
      for (int q = 0; q < nt; ++q) nb += base[q];
      js << ",\"trials\":" << nt << ",\"unmutated_verified\":" << nb << ",\"mutations\":{";
      for (int k = 0; k < 5; ++k) {
        std::map<std::string, int> h;
        int rej = 0;
        for (int q = 0; q < nt; ++q) { ++h[R[q][k]]; rej += R[q][k] != "VERIFIED"; }
        rej_all += rej == nt;
        js << (k ? "," : "") << "\"" << names[k] << "\":{\"rejected\":" << rej << ",\"of\":" << nt << ",\"verdicts\":{";
        bool f = true;
        for (auto& kv : h) { js << (f ? "" : ",") << "\"" << kv.first << "\":" << kv.second; f = false; }
        js << "}}";
      }
      pass = rej_all == 5 && nb == nt;
      js << "},\"mutations_rejected\":\"" << rej_all << "/5\",\"status\":\"" << (pass ? "PASS" : "FAIL") << "\"";
      if (!pass) js << ",\"reason\":\"a mutation was accepted or an unmutated certificate was not VERIFIED\"";
    }
    js << ",\"wall_s\":" << tnow() - T0 << "}";
    std::ofstream(outp) << js.str() << "\n";
    std::cout << js.str() << "\n";
    if (!pass) std::cerr << "FAIL " << (cmd == "check" ? "certificates not VERIFIED" : "mutation test failed") << " (see " << outp << ")\n";
    return pass ? 0 : 3;
  } catch (const std::exception& e) {
    std::cerr << "FATAL " << e.what() << "\n";
    v30::write_fatal(e.what());
    return 1;
  }
}
