// E010 Stage-3 core: standalone 4x4x4 sticker engine (own geometry, same slot order as src/geometry/geom.py:
// faces URFDLB, positions lexicographic over {-3,-1,1,3}^3, RIGHT action s*m with (s*m)[j] = s[m[j]]), cubie
// extraction, the Stage-3 coset key and a coordinate engine for E3 moves.
//
// Stage-3 model (docs/e010_s3_spec.md): a state is the coset H'.g of the left action of H' = <outer turns> x {I,x2,y2,z2}
// (relabelling pieces).  Complete invariant (checked by the pinned ball counts 1,3,34,356,3568):
//   * wings: for every position, the position of the partner wing (same home dedge) and the home class of its piece;
//     inside E3 / A24 this is the pairing pi: low edge -> high edge of the partner (12!, even);
//   * centres: colour pattern modulo the colour action of {I,x2,y2,z2} (or of all 24 rotations for the A36 target);
//   * bit = parity(corner perm) XOR parity(dedge-pair perm D).
#pragma once
#include <algorithm>
#include <cstdlib>
#include <array>
#include <cstdint>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
// explicit standard headers (E035: no reliance on transitive includes; Linux GCC / Clang)
#include <cstddef>

namespace s3 {
using V3 = std::array<int, 3>;
inline V3 rot90(int a, V3 v) {
  int x = v[0], y = v[1], z = v[2];
  if (a == 0) return {x, -z, y};
  if (a == 1) return {z, y, -x};
  return {-y, x, z};
}
inline V3 rotq(int a, int q, V3 v) {
  q = ((q % 4) + 4) % 4;
  for (int i = 0; i < q; i++) v = rot90(a, v);
  return v;
}
constexpr int NS = 96;
using Perm = std::array<uint8_t, NS>;
inline Perm ident() { Perm p; for (int i = 0; i < NS; i++) p[i] = (uint8_t)i; return p; }
inline Perm mul(const Perm& a, const Perm& b) { Perm r; for (int j = 0; j < NS; j++) r[j] = a[b[j]]; return r; }
inline Perm inv(const Perm& a) { Perm r; for (int j = 0; j < NS; j++) r[a[j]] = (uint8_t)j; return r; }
template <int N> inline int parity(const std::array<uint8_t, N>& p, int n = N) {
  int par = 0; bool seen[64] = {};
  for (int i = 0; i < n; i++) if (!seen[i]) { int l = 0, j = i; while (!seen[j]) { seen[j] = true; j = p[j]; l++; } par ^= (l + 1) & 1; }
  return par;
}

const char* FACE_ORDER = "URFDLB";
inline void face_axis(char f, int& ax, int& sg) {
  switch (f) { case 'U': ax = 1; sg = 1; break; case 'D': ax = 1; sg = -1; break; case 'R': ax = 0; sg = 1; break;
    case 'L': ax = 0; sg = -1; break; case 'F': ax = 2; sg = 1; break; case 'B': ax = 2; sg = -1; break;
    default: throw std::runtime_error("face"); }
}
// 36 literal OBTM moves: outer U U2 U' R R2 R' F F2 F' D D2 D' L L2 L' B B2 B', then the same with w.
inline std::string move_name(int m) {
  static const char* suf[3] = {"", "2", "'"};
  std::string s(1, FACE_ORDER[(m % 18) / 3]);
  if (m >= 18) s += "w";
  return s + suf[m % 3];
}
inline int move_id(const std::string& s) { for (int m = 0; m < 36; m++) if (move_name(m) == s) return m; return -1; }
// H3 (20): U*, F*, D*, B*, R2, L2, all six wide half turns.  A24 = H3 + R, R', L, L'.
inline bool in_h3(int m) {
  if (m >= 18) return m % 3 == 1;
  char f = FACE_ORDER[m / 3];
  return (f == 'R' || f == 'L') ? m % 3 == 1 : true;
}
inline bool in_a24(int m) { return in_h3(m) || m == move_id("R") || m == move_id("R'") || m == move_id("L") || m == move_id("L'"); }

struct Geo {
  std::vector<std::pair<V3, V3>> slots;
  std::map<std::pair<V3, V3>, int> idx;
  int slot_face[NS];               // face index (URFDLB) of the slot normal = colour of a home label
  V3 wpos[24], cpos[24], kpos[8];  // wing, centre, corner positions
  int wslot[24], cslot[24], kslot[8];
  std::map<V3, int> wof, cof, kof;
  int wpartner[24], wedge[24];     // partner wing position, edge location index
  int caxis[24], crank[24];        // centre axis class (0 x/RL, 1 y/UD, 2 z/FB) and rank inside it (0..7)
  int wclass[24];                  // 0 low, 1 high (orbits under H3), set by init_classes()
  int lowpos[12], highpos[12];     // by edge index
  Perm mv[36], rot[24];
  int rot_face_perm[24][6];
  int rwmap[24][24], rkmap[24][8];      // relabel of wing / corner pieces by left multiplication with rot[r]
  int wsrc[36][24], csrc_m[36][24], ksrc[36][8];  // cubie move tables: piece now at j came from src[j]
  bool rl_ok[256] = {};                 // rl masks of E3 (H3 closure from solved), set by init_classes()
  Geo() {
    const int co[4] = {-3, -1, 1, 3};
    for (int fi = 0; fi < 6; fi++) {
      int ax, sg; face_axis(FACE_ORDER[fi], ax, sg);
      for (int a = 0; a < 4; a++) for (int b = 0; b < 4; b++) for (int c = 0; c < 4; c++) {
        V3 p{co[a], co[b], co[c]};
        if (p[ax] != sg * 3) continue;
        V3 n{0, 0, 0}; n[ax] = sg;
        idx[{p, n}] = (int)slots.size(); slot_face[slots.size()] = fi; slots.push_back({p, n});
      }
    }
    if (slots.size() != NS) throw std::runtime_error("slots");
    std::map<V3, std::vector<int>> by;
    for (int i = 0; i < NS; i++) by[slots[i].first].push_back(i);
    int nw = 0, nc = 0, nk = 0;
    for (auto& [p, sl] : by) {
      int k = (std::abs(p[0]) == 3) + (std::abs(p[1]) == 3) + (std::abs(p[2]) == 3);
      if (k == 3) { kpos[nk] = p; kslot[nk] = sl[0]; kof[p] = nk++; }
      else if (k == 2) { wpos[nw] = p; wslot[nw] = sl[0]; wof[p] = nw++; }
      else { cpos[nc] = p; cslot[nc] = sl[0]; cof[p] = nc++; }
    }
    if (nw != 24 || nc != 24 || nk != 8) throw std::runtime_error("pieces");
    std::map<V3, int> edges;
    for (int w = 0; w < 24; w++) {
      V3 e = wpos[w], q = wpos[w];
      for (int a = 0; a < 3; a++) if (std::abs(q[a]) == 1) { q[a] = -q[a]; e[a] = 0; }
      wpartner[w] = wof.at(q);
      if (!edges.count(e)) { int n = (int)edges.size(); edges[e] = n; }
    }
    for (int w = 0; w < 24; w++) { V3 e = wpos[w]; for (int a = 0; a < 3; a++) if (std::abs(e[a]) == 1) e[a] = 0; wedge[w] = edges.at(e); }
    int cnt[3] = {0, 0, 0};
    for (int c = 0; c < 24; c++) { int a = std::abs(cpos[c][0]) == 3 ? 0 : std::abs(cpos[c][1]) == 3 ? 1 : 2; caxis[c] = a; crank[c] = cnt[a]++; }
    for (int m = 0; m < 36; m++) mv[m] = parse(move_name(m));
    // 24 rotations: closure of x, y
    std::vector<Perm> R{ident()};
    Perm gx = parse("x"), gy = parse("y");
    for (size_t i = 0; i < R.size(); i++) for (const Perm* g : {&gx, &gy}) {
      Perm q = mul(R[i], *g);
      if (std::find(R.begin(), R.end(), q) == R.end()) R.push_back(q);
    }
    if (R.size() != 24) throw std::runtime_error("rotations");
    std::sort(R.begin(), R.end());
    // put identity, x2, y2, z2 first (layout-preserving K4)
    std::vector<Perm> K{ident(), parse("x2"), parse("y2"), parse("z2")};
    std::vector<Perm> rest;
    for (auto& r : R) if (std::find(K.begin(), K.end(), r) == K.end()) rest.push_back(r);
    for (int i = 0; i < 4; i++) rot[i] = K[i];
    for (int i = 0; i < 20; i++) rot[4 + i] = rest[i];
    for (int r = 0; r < 24; r++) for (int f = 0; f < 6; f++) rot_face_perm[r][f] = -1;
    for (int r = 0; r < 24; r++)  // colour relabel: label L -> rot[r][L]
      for (int s = 0; s < NS; s++) {
        int f = slot_face[s], g = slot_face[rot[r][s]];
        if (rot_face_perm[r][f] == -1) rot_face_perm[r][f] = g;
        else if (rot_face_perm[r][f] != g) throw std::runtime_error("rot colour map");
      }
    for (int r = 0; r < 24; r++) {
      for (int p = 0; p < 24; p++) rwmap[r][p] = wof.at(slots[rot[r][wslot[p]]].first);
      for (int p = 0; p < 8; p++) rkmap[r][p] = kof.at(slots[rot[r][kslot[p]]].first);
    }
    for (int m = 0; m < 36; m++) {
      int wd[24], cd[24], kd[8]; dst_maps(mv[m], wd, cd, kd);
      for (int p = 0; p < 24; p++) { wsrc[m][wd[p]] = p; csrc_m[m][cd[p]] = p; }
      for (int p = 0; p < 8; p++) ksrc[m][kd[p]] = p;
    }
  }
  Perm layer_turn(int ax, int layers_mask, int q) const {
    Perm m = ident();
    for (int i = 0; i < NS; i++) {
      V3 p = slots[i].first;
      int li = (p[ax] + 3) / 2;
      if (!((layers_mask >> li) & 1)) continue;
      int j = idx.at({rotq(ax, q, p), rotq(ax, q, slots[i].second)});
      m[j] = (uint8_t)i;  // sticker from slot i goes to slot j
    }
    return m;
  }
  Perm parse(const std::string& t) const {
    size_t k = 0; char f = t[k++];
    bool w = k < t.size() && t[k] == 'w'; if (w) k++;
    std::string suf = t.substr(k);
    int amount = suf == "" ? 1 : suf == "2" ? 2 : suf == "'" ? 3 : -1;
    if (amount < 0) throw std::runtime_error("token " + t);
    int ax, sg, layers;
    if (f == 'x' || f == 'y' || f == 'z') { face_axis(f == 'x' ? 'R' : f == 'y' ? 'U' : 'F', ax, sg); layers = 15; }
    else {
      face_axis(f, ax, sg);
      int depth = w ? 2 : 1; layers = 0;
      for (int d = 0; d < depth; d++) { int c = sg * (3 - 2 * d); layers |= 1 << ((c + 3) / 2); }
    }
    return layer_turn(ax, layers, -sg * amount);
  }
  Perm word(const std::string& s) const {
    Perm e = ident(); size_t i = 0;
    while (i < s.size()) {
      while (i < s.size() && s[i] == ' ') i++;
      size_t j = i; while (j < s.size() && s[j] != ' ') j++;
      if (j > i) e = mul(e, parse(s.substr(i, j - i)));
      i = j;
    }
    return e;
  }
  // destination map of a group element on wing / centre / corner positions: piece at p goes to dst[p]
  void dst_maps(const Perm& m, int wd[24], int cd[24], int kd[8]) const {
    for (int j = 0; j < NS; j++) {
      int i = m[j];  // sticker from slot i goes to slot j
      V3 pi = slots[i].first, pj = slots[j].first;
      if (auto it = wof.find(pi); it != wof.end()) wd[it->second] = wof.at(pj);
      else if (auto it2 = cof.find(pi); it2 != cof.end()) cd[it2->second] = cof.at(pj);
      else kd[kof.at(pi)] = kof.at(pj);
    }
  }
  void init_classes() {  // orbits of wing positions under the H3 moves
    int comp[24]; for (int i = 0; i < 24; i++) comp[i] = i;
    auto find = [&](int x) { while (comp[x] != x) x = comp[x] = comp[comp[x]]; return x; };
    for (int m = 0; m < 36; m++) if (in_h3(m)) {
      int wd[24], cd[24], kd[8]; dst_maps(mv[m], wd, cd, kd);
      for (int p = 0; p < 24; p++) comp[find(p)] = find(wd[p]);
    }
    int r0 = find(0), n0 = 0;
    for (int p = 0; p < 24; p++) { wclass[p] = find(p) == r0 ? 0 : 1; n0 += wclass[p] == 0; }
    for (int p = 0; p < 24; p++) if (find(p) != r0 && find(p) != find(wpartner[0])) throw std::runtime_error("more than 2 wing orbits");
    if (n0 != 12) throw std::runtime_error("wing classes not 12+12");
    for (int p = 0; p < 24; p++) {
      if (wclass[p] == wclass[wpartner[p]]) throw std::runtime_error("partner in same class");
      (wclass[p] ? highpos : lowpos)[wedge[p]] = p;
    }
  }
};

// cubie-level state extracted from a sticker state
struct Cubie {
  std::array<uint8_t, 24> w;  // wing position -> home wing position of the piece there
  std::array<uint8_t, 24> c;  // centre position -> colour (face index URFDLB)
  std::array<uint8_t, 8> k;   // corner position -> home corner index
};
inline Cubie apply(const Geo& G, const Cubie& s, int m) {
  Cubie t;
  for (int j = 0; j < 24; j++) t.w[j] = s.w[G.wsrc[m][j]];
  for (int j = 0; j < 24; j++) t.c[j] = s.c[G.csrc_m[m][j]];
  for (int j = 0; j < 8; j++) t.k[j] = s.k[G.ksrc[m][j]];
  return t;
}
inline Cubie relabel(const Geo& G, const Cubie& s, int r) {
  Cubie t;
  for (int j = 0; j < 24; j++) t.w[j] = (uint8_t)G.rwmap[r][s.w[j]];
  for (int j = 0; j < 24; j++) t.c[j] = (uint8_t)G.rot_face_perm[r][s.c[j]];
  for (int j = 0; j < 8; j++) t.k[j] = (uint8_t)G.rkmap[r][s.k[j]];
  return t;
}
inline Cubie cubie(const Geo& G, const Perm& e) {
  Cubie s;
  for (int p = 0; p < 24; p++) s.w[p] = (uint8_t)G.wof.at(G.slots[e[G.wslot[p]]].first);
  for (int p = 0; p < 24; p++) s.c[p] = (uint8_t)G.slot_face[e[G.cslot[p]]];
  for (int p = 0; p < 8; p++) s.k[p] = (uint8_t)G.kof.at(G.slots[e[G.kslot[p]]].first);
  return s;
}

// ---------------- E3 coordinate (pi, masks, bit) and 54-bit key ----------------
struct Coord { std::array<uint8_t, 12> pi; uint8_t m[3]; uint8_t bit; };  // m[axis] bit r = colour at rank r is the + face
inline uint64_t rank12(const std::array<uint8_t, 12>& p) {
  uint64_t r = 0; uint16_t used = 0;
  for (int i = 0; i < 12; i++) { int c = __builtin_popcount(used & ((1u << p[i]) - 1)); r = r * (12 - i) + (p[i] - c); used |= 1u << p[i]; }
  return r;
}
inline std::array<uint8_t, 12> unrank12(uint64_t r) {
  std::array<uint8_t, 12> d{}, p{};
  for (int i = 11; i >= 0; i--) { d[i] = (uint8_t)(r % (12 - i)); r /= (12 - i); }
  uint16_t used = 0;
  for (int i = 0; i < 12; i++) { int c = d[i]; for (int v = 0; v < 12; v++) if (!(used >> v & 1)) { if (c == 0) { p[i] = (uint8_t)v; used |= 1u << v; break; } c--; } }
  return p;
}
// returns false if the state is outside the E3/A24 class structure (a low position holds a high piece, or a centre of
// one axis class holds a colour of another axis)
inline bool coord_of(const Geo& G, const Cubie& s, Coord& x) {
  int where[24];
  for (int p = 0; p < 24; p++) where[s.w[p]] = p;
  std::array<uint8_t, 12> D{};
  for (int e = 0; e < 12; e++) {
    int l = G.lowpos[e], piece = s.w[l];
    if (G.wclass[piece] != 0) return false;
    int q = where[G.wpartner[piece]];
    if (G.wclass[q] != 1) return false;
    x.pi[e] = (uint8_t)G.wedge[q];
    D[G.wedge[piece]] = (uint8_t)e;  // dedge (home edge of its low piece) -> edge of the low position holding it
  }
  x.m[0] = x.m[1] = x.m[2] = 0;
  for (int c = 0; c < 24; c++) {
    int col = s.c[c], a; int sg; face_axis(FACE_ORDER[col], a, sg);
    if (a != G.caxis[c]) return false;
    if (sg > 0) x.m[a] |= (uint8_t)(1u << G.crank[c]);
  }
  x.bit = (uint8_t)(parity<8>(s.k) ^ parity<12>(D));
  return true;
}
// E3 test for any representative: centres in their axis classes, every partner pair = one low + one high position,
// an even number of low positions holding high-class pieces (fixable by an even H-flip), rl pattern in rl_ok.
inline bool e3_coord_any(const Geo& G, const Cubie& s, Coord& x, const bool* rl_ok) {
  int where[24]; for (int p = 0; p < 24; p++) where[s.w[p]] = p;
  std::array<uint8_t, 12> D{}; int wrong = 0;
  for (int e = 0; e < 12; e++) {
    int l = G.lowpos[e], piece = s.w[l];
    int q = where[G.wpartner[piece]];
    if (G.wclass[q] != 1) return false;
    wrong += G.wclass[piece];
    x.pi[e] = (uint8_t)G.wedge[q];
    int d = G.wedge[piece];  // dedge (home edge) -> edge of the low position of its pair
    D[d] = (uint8_t)e;
  }
  if (wrong & 1) return false;
  x.m[0] = x.m[1] = x.m[2] = 0;
  for (int c = 0; c < 24; c++) {
    int a, sg; face_axis(FACE_ORDER[s.c[c]], a, sg);
    if (a != G.caxis[c]) return false;
    if (sg > 0) x.m[a] |= (uint8_t)(1u << G.crank[c]);
  }
  if (rl_ok && !rl_ok[x.m[0]]) return false;
  x.bit = (uint8_t)(parity<8>(s.k) ^ parity<12>(D));
  return true;
}
inline uint64_t key54(const Coord& x) {
  // K4 colour action: x2 flips (UD,FB), y2 (FB,RL), z2 (UD,RL); choose the element making UD and FB masks contain rank 0
  uint8_t ud = x.m[1], fb = x.m[2], rl = x.m[0];
  int a = !(ud & 1), b = !(fb & 1);
  if (a) ud ^= 0xFF;
  if (b) fb ^= 0xFF;
  if (a ^ b) rl ^= 0xFF;
  return (rank12(x.pi) << 25) | ((uint64_t)ud << 17) | ((uint64_t)fb << 9) | ((uint64_t)rl << 1) | x.bit;
}
// coordinate move tables (valid for moves that keep the class structure: H3 and A24)
struct CMove { uint8_t src_lo[12], dst_hi[12]; uint8_t csrc[3][8]; uint8_t flip; bool ok; bool caxis_ok = true; };
inline CMove cmove(const Geo& G, int m) {
  CMove t{}; t.ok = true;
  int wd[24], cd[24], kd[8]; G.dst_maps(G.mv[m], wd, cd, kd);
  int src[24]; for (int p = 0; p < 24; p++) src[wd[p]] = p;
  for (int p = 0; p < 24; p++) if (G.wclass[wd[p]] != G.wclass[p]) t.ok = false;
  std::array<uint8_t, 12> lo{};
  for (int e = 0; e < 12; e++) {
    t.src_lo[e] = (uint8_t)G.wedge[src[G.lowpos[e]]];   // low piece now at edge e came from edge src_lo[e]
    t.dst_hi[e] = (uint8_t)G.wedge[wd[G.highpos[e]]];   // high piece at edge e goes to edge dst_hi[e]
    lo[e] = (uint8_t)G.wedge[wd[G.lowpos[e]]];
  }
  int csrc[24]; for (int c = 0; c < 24; c++) csrc[cd[c]] = c;
  for (int c = 0; c < 24; c++) {
    if (G.caxis[csrc[c]] != G.caxis[c]) { t.ok = false; t.caxis_ok = false; return t; }
    t.csrc[G.caxis[c]][G.crank[c]] = (uint8_t)G.crank[csrc[c]];
  }
  std::array<uint8_t, 8> k8{}; for (int i = 0; i < 8; i++) k8[i] = (uint8_t)kd[i];
  t.flip = (uint8_t)(parity<8>(k8) ^ parity<12>(lo));
  return t;
}
inline Coord apply(const CMove& t, const Coord& x) {
  Coord y;
  for (int e = 0; e < 12; e++) y.pi[e] = t.dst_hi[x.pi[t.src_lo[e]]];
  for (int a = 0; a < 3; a++) { uint8_t r = 0; for (int i = 0; i < 8; i++) r |= (uint8_t)(((x.m[a] >> t.csrc[a][i]) & 1) << i); y.m[a] = r; }
  y.bit = x.bit ^ t.flip;
  return y;
}

// rl masks of E3 (closure of the solved masks under H3) -> G.rl_ok
inline void init_rl(Geo& G) {
  Coord x0; coord_of(G, cubie(G, ident()), x0);
  std::vector<std::array<uint8_t, 3>> q{{x0.m[0], x0.m[1], x0.m[2]}};
  std::vector<std::array<uint8_t, 3>> seen = q;
  CMove T[36]; for (int m = 0; m < 36; m++) T[m] = cmove(G, m);
  for (size_t i = 0; i < q.size(); i++) for (int m = 0; m < 36; m++) if (in_h3(m)) {
    Coord x = x0; x.m[0] = q[i][0]; x.m[1] = q[i][1]; x.m[2] = q[i][2];
    Coord y = apply(T[m], x); std::array<uint8_t, 3> k{y.m[0], y.m[1], y.m[2]};
    if (std::find(seen.begin(), seen.end(), k) == seen.end()) { seen.push_back(k); q.push_back(k); }
  }
  for (auto& k : seen) G.rl_ok[k[0]] = true;
}
// decode a (normalized) 54-bit key back to a coordinate (normalization is a relabel, so it is a valid coordinate)
inline Coord decode54(uint64_t k) {
  Coord x; x.bit = k & 1; x.m[0] = (k >> 1) & 0xFF; x.m[2] = (k >> 9) & 0xFF; x.m[1] = (k >> 17) & 0xFF;
  x.pi = unrank12(k >> 25); return x;
}
// ---------------- general key (any state; target H x {K4} or H x O) ----------------
struct GKey { uint64_t a, b; bool operator<(const GKey& o) const { return a != o.a ? a < o.a : b < o.b; }
  bool operator==(const GKey& o) const { return a == o.a && b == o.b; } };
inline uint64_t multinom_rank(const std::array<uint8_t, 24>& col) {
  // rank of a sequence with 4 of each of 6 colours (exact, < 3.25e15)
  static uint64_t C[25][25]; static bool init = false;
  if (!init) { for (int n = 0; n < 25; n++) { C[n][0] = 1; for (int k = 1; k <= n; k++) C[n][k] = C[n - 1][k - 1] + (k <= n - 1 ? C[n - 1][k] : 0); } init = true; }
  auto count = [&](int cnt[6], int n) {  // number of arrangements of the remaining multiset of size n
    uint64_t r = 1; int left = n; for (int f = 0; f < 6; f++) { r *= C[left][cnt[f]]; left -= cnt[f]; } return r; };
  int cnt[6] = {4, 4, 4, 4, 4, 4}; uint64_t r = 0;
  for (int i = 0; i < 24; i++) {
    for (int f = 0; f < col[i]; f++) if (cnt[f]) { cnt[f]--; r += count(cnt, 23 - i); cnt[f]++; }
    cnt[col[i]]--;
  }
  return r;
}
// H relabels wings by S12 on dedges with an EVEN number of dedge flips (R/L quarter turns move wings across the
// low/high classes), so the wing invariant is the matching of positions into partner pairs plus the parity of the
// number of pairs whose smaller position holds a high-class piece.
inline GKey gkey_one(const Geo& G, const std::array<uint8_t, 24>& w, const std::array<uint8_t, 24>& col, int kpar) {
  int where[24]; for (int p = 0; p < 24; p++) where[w[p]] = p;
  bool used[24] = {}; uint64_t mrank = 0; int pairidx[24]; int np = 0, s = 0;
  std::array<uint8_t, 12> D{};
  for (int p = 0; p < 24; p++) {
    if (used[p]) continue;
    int q = where[G.wpartner[w[p]]];
    int rem = 0, pos = 0;
    for (int r = p + 1; r < 24; r++) if (!used[r]) { if (r == q) pos = rem; rem++; }
    mrank = mrank * rem + pos;
    s ^= G.wclass[w[p]];
    used[p] = used[q] = true; pairidx[p] = pairidx[q] = np++;
  }
  for (int p = 0; p < 24; p++) if (G.wclass[w[p]] == 0) D[G.wedge[w[p]]] = (uint8_t)pairidx[p];
  int bit = kpar ^ parity<12>(D);
  return {(mrank << 1) | (uint64_t)s, (multinom_rank(col) << 1) | (uint64_t)bit};
}
// nrot = 4: target H x {I,x2,y2,z2}; nrot = 24: target H x O
inline GKey gkey(const Geo& G, const Cubie& s, int nrot) {
  auto& rw = G.rwmap; auto& rk = G.rkmap;
  GKey best{~0ull, ~0ull};
  for (int r = 0; r < nrot; r++) {
    std::array<uint8_t, 24> w, col; std::array<uint8_t, 8> k;
    for (int p = 0; p < 24; p++) w[p] = (uint8_t)rw[r][s.w[p]];
    for (int p = 0; p < 24; p++) col[p] = (uint8_t)G.rot_face_perm[r][s.c[p]];
    for (int p = 0; p < 8; p++) k[p] = (uint8_t)rk[r][s.k[p]];
    GKey g = gkey_one(G, w, col, parity<8>(k));
    if (g < best) best = g;
  }
  return best;
}
}  // namespace s3
