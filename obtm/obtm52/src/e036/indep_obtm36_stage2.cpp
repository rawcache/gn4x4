// E036 indep_obtm36_stage2: clean-room second implementation of the OBTM36 stage-2 tables Good_0..7(c) (TCB O4).
//
// Shares no code with src/e020/p2_obtm36.cpp, scripts/e020_p2_tables.py, scripts/e013_phys_verify.py or
// scripts/e012_geom_replay.py, and reads none of their outputs: it does not open artifacts/E020 at all.
// Inputs: the raw TPR stage-2 move data artifacts/E012/p2_moves.json (used ONLY to fix the TPR slot numbering in which
// the masks are written; every move action used by the search is derived from this file's own sticker geometry).
//
// Specification (paper Section 2, "Stage-2 tables"; docs/obtm52_theorem.md):
//   * 4x4x4 lattice positions p in {-3,-1,1,3}^3.  Centre positions: one coordinate +-3, the other two +-1 (24).
//     Wing positions: two coordinates +-3, one +-1 (24).  Axes: x = R(+)/L(-), y = U(+)/D(-), z = F(+)/B(-).
//   * A face turn of face X (axis a, side s) turns the layer {s * p_a = 3} (outer) or {s * p_a >= 1} (wide, Xw) by a
//     quarter turn about the outward normal; the piece at p goes to M p.  The turn direction convention of the TPR data
//     (X = clockwise or counter-clockwise seen from outside) is not assumed: both are tried and exactly one must fit.
//   * Stage-2 alphabet O_b (27 moves): U D R L F B and Uw Rw Fw, each in 3 powers.
//   * Abstract state (A, B, C, p, H): A = centre positions holding the R/L colours, B = positions holding U/D within
//     the 16 others, read up to complement in the 16 (unordered split), C = positions of R within A, up to complement
//     in A, p = wing permutation parity, H = cut mask (12 wing positions) up to complement.  A move maps every set
//     through its position map and adds its wing-permutation parity to p.
//   * Seeds (6 codes c): A = TPR centre slots 16..23, B = slots 0..7, C = rel_unrank((c mod 70) / 2) on the 8 slots
//     16..23 (combinatorial unranking, position 7 never chosen), p = 0, H = TPR wing slots 0..11.  T.Rot = the seeds
//     under the 24 proper rotations (wing-even).  Good_t(c) = cut masks M such that (A_c, B_c, C_c, 0, M) is at exact
//     distance t from T.Rot in the O_b graph, t = 0..7.
//
// Algorithm (deliberately different from E020): exact layered BFS over (centre-state id, mask) from T.Rot with a
// GLOBAL visited set (each state kept at its first layer), using this file's own exactness-preserving pruning: layers
// 0..3 are not pruned; a state of layer j >= 4 is kept only if its centre state is within 7 - j moves of one of the 6
// start centre states (exact centre-graph BFS from the 6 starts, radius 3).  Every state on a shortest path of length
// t <= 7 from T.Rot to a start (A_c, ..., M) has, at distance j from T.Rot, a centre state within t - j <= 7 - j moves
// of that start, so it is kept and the start is first reached at its true distance t.
// The TPR numbering: bijections pi_w, pi_c (TPR slot -> geometric position) with pi(d_TPR[m][x]) = d_geom[m][pi(x)]
// for every TPR move m (wings: all 36 OBTM moves; centres: the 28 whose TPR centre action is physical, i.e. all but the
// eight quarter turns Uw Uw' Fw Fw' Dw Dw' Bw Bw'); found by propagation from every possible image of one root per
// orbit; the number of solutions is reported and must be exactly one for exactly one turn convention; wing parities
// of those 28 moves must equal the TPR parity flags.
//
// Usage: indep_obtm36_stage2 <p2_moves.json> <outdir> <out.json>
//   writes <outdir>/layer<t>/good_exact_code<c>.txt (sorted canonical TPR masks, hex %06x, one per line; canonical =
//   bit 23 clear) for t = 0..7 and the six codes, and a JSON summary.  Exit 0 PASS, 1 FAIL, 2 usage / input error.
#include <algorithm>
#include <array>
#include <bit>
#include <functional>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>
#include <sys/stat.h>
#include <sys/types.h>

namespace {
using u32 = std::uint32_t;
using u64 = std::uint64_t;
constexpr u32 FULL = 0xFFFFFFu;
constexpr int CODES[6] = {0, 18, 28, 46, 54, 56};
constexpr int BUDGET = 7;

[[noreturn]] void bad_input(const std::string& m) { std::fprintf(stderr, "INPUT ERROR: %s\n", m.c_str()); std::exit(2); }
[[noreturn]] void fail(const std::string& m) { std::fprintf(stderr, "FAIL: %s\n", m.c_str()); std::exit(1); }
void need(bool c, const std::string& m) { if (!c) fail(m); }

// ------------------------------------------------------------------------------------------------ minimal JSON reader
struct JV {
  enum K { NUL, NUM, STR, ARR, OBJ, BOOL } k = NUL;
  double num = 0;
  std::string str;
  std::vector<JV> arr;
  std::vector<std::pair<std::string, JV>> obj;
  const JV& at(const std::string& key) const {
    for (auto& kv : obj) if (kv.first == key) return kv.second;
    bad_input("json key missing: " + key);
  }
};
struct JP {
  const std::string& s;
  size_t i = 0;
  explicit JP(const std::string& t) : s(t) {}
  void ws() { while (i < s.size() && (s[i] == ' ' || s[i] == '\n' || s[i] == '\r' || s[i] == '\t')) i++; }
  char peek() { ws(); if (i >= s.size()) bad_input("json truncated"); return s[i]; }
  void eat(char c) { if (peek() != c) bad_input(std::string("json: expected ") + c); i++; }
  std::string str() {
    eat('"');
    std::string o;
    while (i < s.size() && s[i] != '"') {
      if (s[i] == '\\') { i++; if (i >= s.size()) bad_input("json escape"); }
      o += s[i++];
    }
    if (i >= s.size()) bad_input("json string");
    i++;
    return o;
  }
  JV val() {
    JV v;
    char c = peek();
    if (c == '{') {
      v.k = JV::OBJ; i++;
      if (peek() == '}') { i++; return v; }
      for (;;) { std::string key = str(); eat(':'); v.obj.emplace_back(key, val()); if (peek() == ',') { i++; continue; } eat('}'); break; }
    } else if (c == '[') {
      v.k = JV::ARR; i++;
      if (peek() == ']') { i++; return v; }
      for (;;) { v.arr.push_back(val()); if (peek() == ',') { i++; continue; } eat(']'); break; }
    } else if (c == '"') {
      v.k = JV::STR; v.str = str();
    } else if (s.compare(i, 4, "true") == 0) { v.k = JV::BOOL; v.num = 1; i += 4; }
    else if (s.compare(i, 5, "false") == 0) { v.k = JV::BOOL; i += 5; }
    else if (s.compare(i, 4, "null") == 0) { i += 4; }
    else {
      size_t j = i;
      while (j < s.size() && (std::strchr("+-0123456789.eE", s[j]) != nullptr)) j++;
      if (j == i) bad_input("json value");
      v.k = JV::NUM; v.num = std::strtod(s.substr(i, j - i).c_str(), nullptr); i = j;
    }
    return v;
  }
};

// ------------------------------------------------------------------------------------------------ geometry
using V3 = std::array<int, 3>;
using M3 = std::array<std::array<int, 3>, 3>;
V3 mapply(const M3& m, const V3& v) {
  V3 r{};
  for (int a = 0; a < 3; a++) r[a] = m[a][0] * v[0] + m[a][1] * v[1] + m[a][2] * v[2];
  return r;
}
M3 mmul(const M3& a, const M3& b) {
  M3 r{};
  for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) for (int k = 0; k < 3; k++) r[i][j] += a[i][k] * b[k][j];
  return r;
}
M3 eye() { M3 r{}; for (int i = 0; i < 3; i++) r[i][i] = 1; return r; }
// +90 degree (right-handed) rotation about axis a
M3 quarter(int a) {
  M3 r{};
  if (a == 0) r = {{{1, 0, 0}, {0, 0, -1}, {0, 1, 0}}};
  if (a == 1) r = {{{0, 0, 1}, {0, 1, 0}, {-1, 0, 0}}};
  if (a == 2) r = {{{0, -1, 0}, {1, 0, 0}, {0, 0, 1}}};
  return r;
}
M3 rot_power(int a, int q) {  // q quarter turns (mod 4, may be negative) about +axis a
  q = ((q % 4) + 4) % 4;
  M3 r = eye();
  for (int k = 0; k < q; k++) r = mmul(quarter(a), r);
  return r;
}
int det(const M3& m) {
  return m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0]) +
         m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
}

std::vector<V3> CPOS, WPOS;  // my numbering: sorted coordinate triples
int find_pos(const std::vector<V3>& L, const V3& p) {
  auto it = std::lower_bound(L.begin(), L.end(), p);
  if (it == L.end() || *it != p) fail("position lookup");
  return int(it - L.begin());
}
void build_positions() {
  const int c[4] = {-3, -1, 1, 3};
  for (int x : c) for (int y : c) for (int z : c) {
    V3 p{x, y, z};
    int n3 = 0;
    for (int a = 0; a < 3; a++) n3 += (p[a] == 3 || p[a] == -3);
    if (n3 == 1) CPOS.push_back(p);
    if (n3 == 2) WPOS.push_back(p);
  }
  std::sort(CPOS.begin(), CPOS.end());
  std::sort(WPOS.begin(), WPOS.end());
  need(CPOS.size() == 24 && WPOS.size() == 24, "24 centre and 24 wing positions");
}

struct Act {  // position maps (dest: piece at i goes to d[i]) and wing parity
  std::array<int, 24> c{}, w{};
  int par = 0;
};
int perm_parity(const std::array<int, 24>& d) {
  std::array<bool, 24> seen{};
  int par = 0;
  for (int i = 0; i < 24; i++) {
    if (seen[i]) continue;
    int len = 0;
    for (int j = i; !seen[j]; j = d[j]) { seen[j] = true; len++; }
    par ^= (len + 1) & 1;
  }
  return par;
}
Act act_of(const M3& m, int axis, int side, int depth) {  // depth 0: whole cube (rotation); 1: outer; 2: wide
  Act A;
  auto in = [&](const V3& p) { return depth == 0 || side * p[axis] >= (depth == 1 ? 3 : 1); };
  for (int i = 0; i < 24; i++) {
    A.c[i] = in(CPOS[i]) ? find_pos(CPOS, mapply(m, CPOS[i])) : i;
    A.w[i] = in(WPOS[i]) ? find_pos(WPOS, mapply(m, WPOS[i])) : i;
  }
  std::array<int, 24> chk{};
  for (int i = 0; i < 24; i++) { chk[A.c[i]]++; chk[A.w[i]] += 100; }
  for (int i = 0; i < 24; i++) need(chk[i] == 101, "move is not a permutation");
  A.par = perm_parity(A.w);
  return A;
}
struct Face { const char* n; int axis, side; };
constexpr Face FACES[6] = {{"U", 1, 1}, {"D", 1, -1}, {"R", 0, 1}, {"L", 0, -1}, {"F", 2, 1}, {"B", 2, -1}};
// move by name ("R", "Rw2", "U'"); conv = +1: X is clockwise seen from outside (-90 deg about the outward normal)
Act move_by_name(const std::string& nm, int conv) {
  int f = -1;
  for (int k = 0; k < 6; k++) if (nm[0] == FACES[k].n[0]) f = k;
  if (f < 0) bad_input("move name " + nm);
  size_t i = 1;
  int depth = 1;
  if (i < nm.size() && nm[i] == 'w') { depth = 2; i++; }
  int pw = 1;
  if (i < nm.size() && nm[i] == '2') { pw = 2; i++; }
  else if (i < nm.size() && nm[i] == '\'') { pw = 3; i++; }
  if (i != nm.size()) bad_input("move name " + nm);
  const int q = -conv * FACES[f].side * pw;  // quarter turns about +axis
  return act_of(rot_power(FACES[f].axis, q), FACES[f].axis, FACES[f].side, depth);
}

// ------------------------------------------------------------------------------------------------ TPR numbering fit
// all bijections pi (TPR -> geom) with pi(A[m][x]) = G[m][pi(x)]; returns the number of solutions (capped), one in sol
long fit(const std::vector<std::array<int, 24>>& A, const std::vector<std::array<int, 24>>& G, std::array<int, 24>& sol) {
  std::array<int, 24> comp{};
  comp.fill(-1);
  std::vector<std::vector<int>> comps;
  for (int r = 0; r < 24; r++) {  // orbits of the TPR action
    if (comp[r] >= 0) continue;
    std::vector<int> q{r};
    comp[r] = int(comps.size());
    for (size_t k = 0; k < q.size(); k++)
      for (auto& a : A) if (comp[a[q[k]]] < 0) { comp[a[q[k]]] = int(comps.size()); q.push_back(a[q[k]]); }
    comps.push_back(q);
  }
  std::vector<std::vector<std::array<int, 24>>> per;  // per component: the consistent partial maps
  for (auto& cp : comps) {
    std::vector<std::array<int, 24>> ok;
    for (int base = 0; base < 24; base++) {
      std::array<int, 24> pi{};
      pi.fill(-1);
      pi[cp[0]] = base;
      std::vector<int> st{cp[0]};
      bool good = true;
      while (!st.empty() && good) {
        int x = st.back(); st.pop_back();
        for (size_t m = 0; m < A.size() && good; m++) {
          int y = A[m][x], gy = G[m][pi[x]];
          if (pi[y] < 0) { pi[y] = gy; st.push_back(y); }
          else if (pi[y] != gy) good = false;
        }
      }
      if (good) ok.push_back(pi);
    }
    per.push_back(ok);
  }
  long count = 0;
  // combine components (images must be disjoint): small search
  std::array<int, 24> cur{};
  cur.fill(-1);
  std::vector<int> used(24, 0);
  std::function<void(size_t)> rec;
  rec = [&](size_t k) {
    if (count > 1000) return;
    if (k == per.size()) {
      for (size_t m = 0; m < A.size(); m++) for (int x = 0; x < 24; x++) if (cur[A[m][x]] != G[m][cur[x]]) return;
      if (count == 0) sol = cur;
      count++;
      return;
    }
    for (auto& pi : per[k]) {
      bool clash = false;
      for (int x : comps[k]) if (used[pi[x]]) clash = true;
      if (clash) continue;
      for (int x : comps[k]) { cur[x] = pi[x]; used[pi[x]] = 1; }
      rec(k + 1);
      for (int x : comps[k]) { used[pi[x]] = 0; cur[x] = -1; }
    }
  };
  rec(0);
  return count;
}

// ------------------------------------------------------------------------------------------------ abstract states
struct CS {
  u32 A, B, C, p;
  bool operator==(const CS& o) const { return A == o.A && B == o.B && C == o.C && p == o.p; }
};
struct CSH { size_t operator()(const CS& s) const { return std::hash<u64>()((u64(s.A) << 40) ^ (u64(s.B) << 16) ^ (u64(s.C) * 0x9E3779B97F4A7C15ull) ^ s.p); } };
u32 img(const std::array<int, 24>& d, u32 m) { u32 r = 0; for (int i = 0; i < 24; i++) if (m >> i & 1) r |= 1u << d[i]; return r; }
CS norm(u32 A, u32 B, u32 C, u32 p) {
  const u32 rest = FULL & ~A;
  return {A, std::min(B, rest ^ B), std::min(C, A ^ C), p};
}
CS cs_apply(const CS& s, const Act& a) { return norm(img(a.c, s.A), img(a.c, s.B), img(a.c, s.C), s.p ^ u32(a.par)); }
u32 mcanon(u32 h) { return std::min(h, h ^ FULL); }  // this file's canonical cut: the smaller of H and its complement

std::vector<CS> CST;                       // centre-state table
std::unordered_map<CS, int, CSH> CSI;
std::vector<std::array<int, 27>> CNEXT;    // lazily filled transitions (-2 = unknown)
std::vector<Act> MV;                       // the 27 stage-2 moves
int cs_id(const CS& s) {
  auto it = CSI.find(s);
  if (it != CSI.end()) return it->second;
  int id = int(CST.size());
  CST.push_back(s);
  CSI.emplace(s, id);
  std::array<int, 27> nx{};
  nx.fill(-2);
  CNEXT.push_back(nx);
  return id;
}
int cs_next(int id, int m) {
  if (CNEXT[id][m] == -2) { CS t = cs_apply(CST[id], MV[m]); int j = cs_id(t); CNEXT[id][m] = j; }
  return CNEXT[id][m];
}

u64 nCk(int n, int k) { if (k < 0 || k > n) return 0; u64 r = 1; for (int i = 1; i <= k; i++) r = r * u64(n - k + i) / u64(i); return r; }
u32 rel_unrank(u64 rank, int n, int k) {  // positions n-2 .. 0, as specified (position n-1 never chosen)
  u32 sel = 0;
  int rem = k;
  for (int i = n - 2; i >= 0; i--)
    if (rank >= nCk(i, rem)) { rank -= nCk(i, rem); rem--; sel |= 1u << i; }
  need(rank == 0 && rem == 0, "rel_unrank");
  return sel;
}

double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
void mkdir_p(const std::string& d) {
  for (size_t i = 1; i <= d.size(); i++)
    if (i == d.size() || d[i] == '/') ::mkdir(d.substr(0, i).c_str(), 0755);
}
}  // namespace

int main(int argc, char** argv) {
  if (argc != 4) { std::fprintf(stderr, "usage: indep_obtm36_stage2 <p2_moves.json> <outdir> <out.json>\n"); return 2; }
  const double t0 = now();
  std::string text;
  {
    std::ifstream f(argv[1], std::ios::binary);
    if (!f) bad_input("cannot open " + std::string(argv[1]));
    std::stringstream ss; ss << f.rdbuf(); text = ss.str();
  }
  JP jp(text);
  const JV root = jp.val();
  const JV& o36 = root.at("obtm36");
  if (o36.k != JV::ARR || o36.arr.size() != 36) bad_input("obtm36 must list 36 moves");
  std::vector<std::string> names;
  std::vector<std::array<int, 24>> tc, tw;
  std::vector<int> tpar;
  for (auto& mv : o36.arr) {
    names.push_back(mv.at("name").str);
    std::array<int, 24> c{}, w{};
    const JV &jc = mv.at("centre_dest"), &jw = mv.at("wing_dest");
    if (jc.arr.size() != 24 || jw.arr.size() != 24) bad_input("dest arrays must have 24 entries");
    for (int i = 0; i < 24; i++) { c[i] = int(jc.arr[i].num); w[i] = int(jw.arr[i].num); }
    tc.push_back(c); tw.push_back(w);
    tpar.push_back(int(mv.at("pmv_parity").num));
  }
  build_positions();

  // ---- fit the TPR numbering under both turn conventions
  auto nonphys = [&](const std::string& n) {  // quarter turns of Uw, Fw, Dw, Bw: TPR centre action not physical
    return n.size() >= 2 && n[1] == 'w' && std::strchr("UFDB", n[0]) && (n.size() == 2 || n[2] == '\'');
  };
  std::ostringstream fitjs;
  int chosen = 0, n_ok = 0;
  std::array<int, 24> PIW{}, PIC{};
  for (int conv : {+1, -1}) {
    std::vector<std::array<int, 24>> Aw, Gw, Ac, Gc;
    std::vector<Act> g;
    for (auto& n : names) g.push_back(move_by_name(n, conv));
    int par_ok = 0, par_n = 0;
    for (size_t m = 0; m < names.size(); m++) {
      Aw.push_back(tw[m]); Gw.push_back(g[m].w);
      if (!nonphys(names[m])) { Ac.push_back(tc[m]); Gc.push_back(g[m].c); par_n++; par_ok += g[m].par == tpar[m]; }
    }
    std::array<int, 24> sw{}, sc{};
    long nw = fit(Aw, Gw, sw), nc = fit(Ac, Gc, sc);
    fitjs << (conv > 0 ? "" : ",") << "\"" << (conv > 0 ? "clockwise" : "counterclockwise") << "\":{\"wing_bijections\":" << nw
          << ",\"centre_bijections\":" << nc << ",\"centre_moves_used\":" << Ac.size() << ",\"parity_equal\":\"" << par_ok << "/"
          << par_n << "\"}";
    if (nw == 1 && nc == 1 && par_ok == par_n) { n_ok++; chosen = conv; PIW = sw; PIC = sc; }
  }
  need(n_ok == 1, "the TPR numbering must fit exactly one turn convention with unique bijections");

  // ---- the 27 stage-2 moves from geometry (TPR names; convention fixed by the fit)
  const char* RED27[27] = {"U", "U2", "U'", "D", "D2", "D'", "R", "R2", "R'", "L", "L2", "L'", "F", "F2", "F'",
                           "B", "B2", "B'", "Uw", "Uw2", "Uw'", "Rw", "Rw2", "Rw'", "Fw", "Fw2", "Fw'"};
  for (auto n : RED27) MV.push_back(move_by_name(n, chosen));
  // inverse closure
  for (int m = 0; m < 27; m++) {
    int inv = -1;
    for (int k = 0; k < 27; k++) {
      bool id = true;
      for (int i = 0; i < 24; i++) id &= MV[k].c[MV[m].c[i]] == i && MV[k].w[MV[m].w[i]] == i;
      if (id) inv = k;
    }
    need(inv >= 0, "alphabet closed under inverses");
  }
  // ---- 24 proper rotations
  std::vector<M3> R24;
  {
    std::vector<M3> q{eye()};
    for (size_t k = 0; k < q.size(); k++)
      for (int a = 0; a < 3; a++) {
        M3 r = mmul(quarter(a), q[k]);
        if (std::find(q.begin(), q.end(), r) == q.end()) q.push_back(r);
      }
    R24 = q;
  }
  need(R24.size() == 24, "24 rotations");
  std::vector<Act> ROTS;
  int rot_even = 0;
  for (auto& r : R24) { need(det(r) == 1, "proper"); ROTS.push_back(act_of(r, 0, 1, 0)); rot_even += ROTS.back().par == 0; }
  need(rot_even == 24, "rotations are wing-even");

  // ---- seeds, translated from TPR slots to geometric positions
  auto tpr2geo_c = [&](u32 m) { u32 r = 0; for (int x = 0; x < 24; x++) if (m >> x & 1) r |= 1u << PIC[x]; return r; };
  auto tpr2geo_w = [&](u32 m) { u32 r = 0; for (int x = 0; x < 24; x++) if (m >> x & 1) r |= 1u << PIW[x]; return r; };
  auto geo2tpr_w = [&](u32 m) { u32 r = 0; for (int x = 0; x < 24; x++) if (m >> PIW[x] & 1) r |= 1u << x; return r; };
  const u32 A0 = tpr2geo_c(0xFF0000u), B0 = tpr2geo_c(0xFFu), H0 = tpr2geo_w(0xFFFu);
  // geometric sanity of the seed sets: A = the R and L faces, B = the U and D faces
  int a_rl = 0, b_ud = 0;
  for (int i = 0; i < 24; i++) {
    if (A0 >> i & 1) a_rl += (CPOS[i][0] == 3 || CPOS[i][0] == -3);
    if (B0 >> i & 1) b_ud += (CPOS[i][1] == 3 || CPOS[i][1] == -3);
  }
  need(a_rl == 8 && b_ud == 8, "seed A = R/L faces, B = U/D faces");
  // LOW = orbit of the least wing position (-3,-3,-1) under the 20 moves of H3_OBTM; its TPR image must be 0xFFF up to
  // complement (the seed cut)
  const char* H3[20] = {"U", "U2", "U'", "F", "F2", "F'", "D", "D2", "D'", "B", "B2", "B'", "R2", "L2",
                        "Uw2", "Rw2", "Fw2", "Dw2", "Lw2", "Bw2"};
  u32 low = 1u << find_pos(WPOS, V3{-3, -3, -1});
  for (bool grew = true; grew;) {
    grew = false;
    for (auto n : H3) { u32 t = low | img(move_by_name(n, chosen).w, low); if (t != low) { low = t; grew = true; } }
  }
  need(std::popcount(low) == 12, "LOW has 12 positions");
  const u32 low_tpr = geo2tpr_w(low);
  need(std::min(low_tpr, low_tpr ^ FULL) == 0xFFFu, "LOW is the seed cut 0xFFF (up to complement)");

  std::array<int, 6> S0{};
  std::array<u32, 6> CMASK{};
  std::vector<std::pair<int, u32>> trot;  // (centre id, cut) of T.Rot
  for (int ci = 0; ci < 6; ci++) {
    CMASK[ci] = rel_unrank(u64((CODES[ci] % 70) / 2), 8, 4) << 16;
    const CS s = norm(A0, B0, tpr2geo_c(CMASK[ci]), 0);
    S0[ci] = cs_id(s);
    for (auto& r : ROTS) {
      const CS t = cs_apply(s, r);
      const std::pair<int, u32> e{cs_id(t), mcanon(img(r.w, H0))};
      if (std::find(trot.begin(), trot.end(), e) == trot.end()) trot.push_back(e);
    }
  }
  need(trot.size() == 18, "T.Rot has 18 states");
  for (int a = 0; a < 6; a++) for (int b = a + 1; b < 6; b++) need(S0[a] != S0[b], "distinct start centre states");
  // code 0 must be the solved R/L arrangement: R on one full face
  {
    const u32 c0 = tpr2geo_c(CMASK[0]);
    int xp = 0, xm = 0;
    for (int i = 0; i < 24; i++) if (c0 >> i & 1) { xp += CPOS[i][0] == 3; xm += CPOS[i][0] == -3; }
    need((xp == 4 && xm == 0) || (xp == 0 && xm == 4), "code 0 = solved R/L centres");
  }

  // ---- exact centre-graph distance from the 6 starts, radius 3 (this file's pruning)
  std::unordered_map<int, int> dS;
  {
    std::vector<int> fr;
    for (int ci = 0; ci < 6; ci++) { dS[S0[ci]] = 0; fr.push_back(S0[ci]); }
    for (int d = 1; d <= 3; d++) {
      std::vector<int> nx;
      for (int id : fr) for (int m = 0; m < 27; m++) { int j = cs_next(id, m); if (!dS.count(j)) { dS[j] = d; nx.push_back(j); } }
      fr.swap(nx);
    }
  }
  std::array<u64, 4> dS_hist{};
  for (auto& kv : dS) dS_hist[kv.second]++;

  // ---- layered BFS over (centre id, cut) with a global visited set
  auto key = [](int id, u32 h) { return (u64(u32(id)) << 24) | h; };
  std::unordered_set<u64> seen;
  seen.reserve(16u << 20);
  std::vector<u64> layer;
  for (auto& e : trot) { u64 k = key(e.first, e.second); if (seen.insert(k).second) layer.push_back(k); }
  std::array<std::vector<std::vector<u32>>, 6> good;  // good[ci][t] = my-canonical cuts at the start of code ci
  for (auto& g : good) g.assign(BUDGET + 1, {});
  std::ostringstream laj;
  std::vector<u64> layer_sizes;
  for (int t = 0;; t++) {
    // record the starts in this layer
    for (u64 k : layer) {
      const int id = int(k >> 24);
      for (int ci = 0; ci < 6; ci++) if (id == S0[ci]) good[ci][t].push_back(u32(k & FULL));
    }
    layer_sizes.push_back(layer.size());
    std::fprintf(stderr, "layer %d: %zu states (%.1fs)\n", t, layer.size(), now() - t0);
    if (t == BUDGET) break;
    std::vector<u64> next;
    const int t1 = t + 1;
    for (u64 k : layer) {
      const int id = int(k >> 24);
      const u32 h = u32(k & FULL);
      for (int m = 0; m < 27; m++) {
        const int j = cs_next(id, m);
        if (t1 >= 4) {
          auto it = dS.find(j);
          if (it == dS.end() || it->second > BUDGET - t1) continue;
        }
        const u64 k2 = key(j, mcanon(img(MV[m].w, h)));
        if (seen.insert(k2).second) next.push_back(k2);
      }
    }
    layer.swap(next);
  }

  // ---- output in TPR numbering (canonical: bit 23 clear), sorted
  std::ostringstream gj;
  u64 total = 0;
  for (int t = 0; t <= BUDGET; t++) {
    const std::string dir = std::string(argv[2]) + "/layer" + std::to_string(t);
    mkdir_p(dir);
    for (int ci = 0; ci < 6; ci++) {
      std::vector<u32> v;
      for (u32 h : good[ci][t]) { u32 x = geo2tpr_w(h); if (x >> 23 & 1) x ^= FULL; v.push_back(x); }
      std::sort(v.begin(), v.end());
      need(std::adjacent_find(v.begin(), v.end()) == v.end(), "duplicate mask in a layer");
      for (u32 x : v) need(std::popcount(x) == 12 && !(x >> 23 & 1), "canonical balanced mask");
      total += v.size();
      FILE* f = std::fopen((dir + "/good_exact_code" + std::to_string(CODES[ci]) + ".txt").c_str(), "w");
      if (!f) fail("cannot write output");
      for (u32 x : v) std::fprintf(f, "%06x\n", x);
      std::fclose(f);
    }
  }
  std::ostringstream js;
  js << "{\"tool\":\"indep_obtm36_stage2 (src/e036/indep_obtm36_stage2.cpp)\",\"input\":\"" << argv[1] << "\""
     << ",\"tpr_numbering_fit\":{" << fitjs.str() << ",\"chosen\":\"" << (chosen > 0 ? "clockwise" : "counterclockwise") << "\"}"
     << ",\"moves\":27,\"rotations\":24,\"rotations_wing_even\":" << rot_even
     << ",\"seed_A_is_RL_faces\":true,\"seed_B_is_UD_faces\":true,\"LOW_tpr_canonical\":\"0xfff\",\"code0_solved_RL\":true"
     << ",\"seed_C_masks_tpr\":{";
  for (int ci = 0; ci < 6; ci++) js << (ci ? "," : "") << "\"" << CODES[ci] << "\":" << CMASK[ci];
  js << "},\"trot_states\":" << trot.size() << ",\"start_ball_radius3\":[" << dS_hist[0] << "," << dS_hist[1] << "," << dS_hist[2]
     << "," << dS_hist[3] << "],\"centre_states_seen\":" << CST.size() << ",\"bfs_layers\":[";
  for (size_t t = 0; t < layer_sizes.size(); t++) js << (t ? "," : "") << layer_sizes[t];
  js << "],\"visited\":" << seen.size() << ",\"good_exact\":{";
  for (int ci = 0; ci < 6; ci++) {
    js << (ci ? "," : "") << "\"" << CODES[ci] << "\":[";
    for (int t = 0; t <= BUDGET; t++) js << (t ? "," : "") << good[ci][t].size();
    js << "]";
  }
  js << "},\"good_total_masks\":" << total << ",\"wall_s\":" << now() - t0 << ",\"status\":\"PASS\"}\n";
  FILE* f = std::fopen(argv[3], "w");
  if (!f) fail("cannot write json");
  std::fputs(js.str().c_str(), f);
  std::fclose(f);
  std::fputs(js.str().c_str(), stdout);
  return 0;
}
