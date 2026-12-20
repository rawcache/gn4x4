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
#define ENHANCED_DENSE_BFS_MT_NO_MAIN
#include "enhanced_dense_bfs_mt.cpp"

#include <atomic>
#include <fstream>
#include <map>
#include <mutex>
#include <set>
#include <sstream>
#include <thread>

namespace v12 {
using u8 = uint8_t;
using u16 = uint16_t;
using u32 = uint32_t;
using u64 = uint64_t;
constexpr u32 M24 = 0xFFFFFFu;
const u64 kLayers[13] = {4, 9, 41, 406, 4421, 54523, 712560, 9349475, 118573717, 1242871835ull, 4670577531ull, 860329718ull, 17470};
const int kCodes6[6] = {0, 18, 28, 46, 54, 56};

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

void load_world(World& W, const std::string& nibp) {
  W.sym = enumerate_symmetries();
  for (const auto& s : W.sym) W.tr.emplace_back(s);
  W.ai = std::make_unique<AOrbitIndex>(W.sym, W.tr);
  W.idx = std::make_unique<DenseFullOrbitIndex>(W.tr, *W.ai);
  W.ncls = W.idx->total_orbits;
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
std::vector<u32> read_masks(const std::string& p) {
  std::ifstream f(p);
  need(bool(f), "family file " + p);
  std::vector<u32> v;
  for (std::string s; std::getline(f, s);) {
    if (s.empty() || s[0] == '#') continue;
    const u32 h = u32(std::stoul(s, nullptr, 16));
    need(h <= M24 && std::popcount(h) == 12, "family mask");
    v.push_back(h);
  }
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

std::vector<CRow> read_certs(const std::string& p) {
  std::ifstream f(p, std::ios::binary);
  char mg[8];
  f.read(mg, 8);
  need(bool(f) && std::memcmp(mg, "G4D12C1\0", 8) == 0, "not a G4D12C1 certificate file: " + p);
  std::vector<CRow> v;
  for (;;) {
    CRow c;
    if (!f.read(reinterpret_cast<char*>(&c.id), 8)) break;
    u8 vd;
    f.read(reinterpret_cast<char*>(&vd), 1);
    f.read(reinterpret_cast<char*>(&c.R), 4);
    f.read(reinterpret_cast<char*>(&c.rounds), 2);
    c.verdict = vd;
    for (int r = 0; r < c.rounds; ++r) {
      u8 kind;
      u32 cnt, nb;
      f.read(reinterpret_cast<char*>(&kind), 1);
      f.read(reinterpret_cast<char*>(&cnt), 4);
      f.read(reinterpret_cast<char*>(&nb), 4);
      std::string buf(nb, '\0');
      f.read(buf.data(), nb);
      std::vector<u32> L;
      u32 prev = 0;
      size_t i = 0;
      while (i < buf.size()) {
        u32 x = 0;
        int sh = 0;
        for (;;) { need(i < buf.size() && sh < 35, "varint"); const u8 c8 = u8(buf[i++]); x |= u32(c8 & 127) << sh; sh += 7; if (!(c8 & 128)) break; }
        prev += x;
        L.push_back(prev);
      }
      need(L.size() == cnt, "list count");
      c.lists.push_back({kind, std::move(L)});
    }
    need(bool(f), "truncated certificate");
    v.push_back(std::move(c));
  }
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
    const double T0 = wt();
    World W;
    load_world(W, argv[2]);
    std::ostringstream js;
    js << "{\"tool\":\"d12_cert_verify " << mode << " (src/e029/d12_cert_verify.cpp: r54 + G4OBTM1 + raw SS5 + nib; no oracle / unsat_pc / indep_peel code)\"";
    if (mode == "census") {
      std::array<u64, 16> H;
      const std::vector<u64> d12 = depth12_ids(W, 8, H);
      for (int d = 0; d < 16; ++d) need(H[d] == (d <= 12 ? kLayers[d] : 0), "nib layer histogram");
      std::set<u64> cert;
      u64 rows = 0;
      for (int a = 4; a < argc; ++a) for (const CRow& c : read_certs(argv[a])) { cert.insert(c.id); ++rows; }
      u64 missing = 0, extra = 0;
      for (u64 id : d12) missing += !cert.count(id);
      for (u64 id : cert) extra += !std::binary_search(d12.begin(), d12.end(), id);
      js << ",\"nib_histogram_equal_published\":\"13/13\",\"depth12_classes\":" << d12.size() << ",\"certificate_rows\":" << rows << ",\"distinct_ids\":"
         << cert.size() << ",\"missing\":" << missing << ",\"extra\":" << extra << ",\"duplicates\":" << rows - cert.size();
      js << ",\"wall_s\":" << wt() - T0 << "}";
      std::ofstream(argv[3]) << js.str() << "\n";
      std::cout << js.str() << "\n";
      return 0;
    }
    need(argc >= 8, "usage: check|mutate <nib> <ss5_d5_dir> <clean_tab> <threads> <out.json> <cert>...");
    const std::string d5 = argv[3], outp = argv[6];
    const Tab T(argv[4]);
    const int th = std::stoi(argv[5]);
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
    for (int t = 0; t < 18; ++t) need(odd(T.rho[t]) == 0 && W.depth(W.idx->dense_id(raw_decode(T.raw[t]))) == 0, "target table entry");
    Fams Fm;
    js << ",\"LM_equal_r54_move_edges\":\"36/36\",\"targets_depth0\":\"18/18\",\"ss5_sizes\":[";
    for (int k = 0; k < 6; ++k) { Fm.F[k] = read_masks(d5 + "/good_masks_code" + std::to_string(kCodes6[k]) + ".txt"); js << (k ? "," : "") << Fm.F[k].size(); }
    js << "]";
    std::vector<CRow> C;
    for (int a = 7; a < argc; ++a) { auto v = read_certs(argv[a]); C.insert(C.end(), v.begin(), v.end()); }
    js << ",\"certificate_rows\":" << C.size() << ",\"threads\":" << th << ",\"setup_s\":" << wt() - T0;
    auto par = [&](size_t n, auto f) {
      std::atomic<size_t> next{0};
      std::vector<std::thread> pool;
      for (int t = 0; t < th; ++t) pool.emplace_back([&] { for (size_t q; (q = next++) < n;) f(q); });
      for (auto& p : pool) p.join();
    };
    const double w0 = wt();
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
      js << "},\"certified\":" << ok << ",\"masks_tested\":" << tested << ",\"ms_per_row\":" << quant(ms) << ",\"wall_rows_s\":" << wt() - w0
         << ",\"status\":\"" << (ok == C.size() && !C.empty() ? "PASS" : "FAIL") << "\"";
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
          rebuild(W, T, Fm, c.id, al, R, sg, why);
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
      js << "},\"mutations_rejected\":\"" << rej_all << "/5\",\"status\":\"" << (rej_all == 5 && base_ok == int(pk.size()) ? "PASS" : "FAIL") << "\"";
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
        nsig[q] = n; nR[q] = R.size();
      });
      js << ",\"rows\":[";
      for (size_t q = 0; q < C.size(); ++q) js << (q ? "," : "") << "{\"id\":" << C[q].id << ",\"sigs\":" << nsig[q] << ",\"R\":" << nR[q] << "}";
      js << "],\"dir\":\"" << dir << "\",\"status\":\"DONE\"";
    } else die("mode");
    js << ",\"wall_s\":" << wt() - T0 << "}";
    std::ofstream(outp) << js.str() << "\n";
    std::cout << js.str() << "\n";
    return 0;
  } catch (const std::exception& e) {
    std::cerr << "FATAL " << e.what() << "\n";
    return 1;
  }
}
