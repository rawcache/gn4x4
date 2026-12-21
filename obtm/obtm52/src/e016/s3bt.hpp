// E016 shared definitions: tables exported from src/geometry/geom.py by scripts/e016_s3_bt_geom.py (geom_tables.txt,
// c3_move.u16, c3_sym.u16), Edge3 actions, even-permutation index and the cell-level move tables.
//
// Raw stage-3 state = (pi, c): pi an even permutation of the 12 edges (geom EDGES order), c a Center3 index (0..29399,
// 0 = solved).  Moves: pi' [e] = dst_hi[m][pi[src_lo[m][e]]], c' = c3_move[m][c].  Symmetry s (conjugation by sigma_s):
// pi' = sh^-1 o pi^(+-1) o sh, c' = c3_sym[s][c];  S_b(S_a(X)) = S_{mul[a][b]}(X),  S_s(X.m) = S_s(X).conj[s][m].
// Edge3 index = rank12(pi) >> 1 (lexicographic ranks 2k, 2k+1 differ by a swap of the last two entries).
// Cell (e, c): e = class of the Edge3 orbit under the 16 symmetries, representing the raw state (rep_e, c).
#pragma once
#include <array>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
// explicit standard headers (E035: no reliance on transitive includes; Linux GCC / Clang)
#include <cstddef>

namespace s3bt {
constexpr int NM = 29, NSYM = 16, NC = 29400, SW = 460;  // SW = 64-bit words per Edge3 slice (29,440 bits)
constexpr uint32_t NRAW = 239500800u;
using P12 = std::array<uint8_t, 12>;

struct Geom {
  int move_perm[NM][96], move_inv[NM], sym_perm[NSYM][96], sym_inv[NSYM], sym_mul[NSYM][NSYM], conj[NSYM][NM];
  int sym_swap[NSYM], sym_sh[NSYM][12], sym_shinv[NSYM][12], src_lo[NM][12], dst_hi[NM][12], edges[12][3];
  std::vector<std::array<int, 4>> c3;
  std::vector<uint16_t> cmove, csym;  // [NM][NC], [NSYM][NC]
  template <class F> static void section(std::istream& in, const char* name, int rows, int cols, F put) {
    std::string tag; int r, c;
    in >> tag >> r >> c;
    if (tag != name || r != rows || c != cols) throw std::runtime_error(std::string("geom_tables.txt section ") + name);
    for (int i = 0; i < rows; i++) for (int j = 0; j < cols; j++) { long long v; in >> v; put(i, j, (int)v); }
  }
  void load(const std::string& dir) {
    std::ifstream in(dir + "/geom_tables.txt");
    if (!in) throw std::runtime_error("open geom_tables.txt");
    section(in, "move_perm", NM, 96, [&](int i, int j, int v) { move_perm[i][j] = v; });
    section(in, "move_inv", 1, NM, [&](int, int j, int v) { move_inv[j] = v; });
    section(in, "sym_perm", NSYM, 96, [&](int i, int j, int v) { sym_perm[i][j] = v; });
    section(in, "sym_inv", 1, NSYM, [&](int, int j, int v) { sym_inv[j] = v; });
    section(in, "sym_mul", NSYM, NSYM, [&](int i, int j, int v) { sym_mul[i][j] = v; });
    section(in, "conj", NSYM, NM, [&](int i, int j, int v) { conj[i][j] = v; });
    section(in, "sym_swap", 1, NSYM, [&](int, int j, int v) { sym_swap[j] = v; });
    section(in, "sym_sh", NSYM, 12, [&](int i, int j, int v) { sym_sh[i][j] = v; });
    section(in, "mv_src_lo", NM, 12, [&](int i, int j, int v) { src_lo[i][j] = v; });
    section(in, "mv_dst_hi", NM, 12, [&](int i, int j, int v) { dst_hi[i][j] = v; });
    section(in, "edges", 12, 3, [&](int i, int j, int v) { edges[i][j] = v; });
    c3.resize(NC);
    section(in, "c3_states", NC, 4, [&](int i, int j, int v) { c3[i][j] = v; });
    for (int s = 0; s < NSYM; s++) for (int e = 0; e < 12; e++) sym_shinv[s][sym_sh[s][e]] = e;
    cmove.resize((size_t)NM * NC); csym.resize((size_t)NSYM * NC);
    read_bin(dir + "/c3_move.u16", cmove.data(), cmove.size() * 2);
    read_bin(dir + "/c3_sym.u16", csym.data(), csym.size() * 2);
  }
  static void read_bin(const std::string& f, void* p, size_t n) {
    FILE* fp = fopen(f.c_str(), "rb");
    if (!fp || fread(p, 1, n, fp) != n) throw std::runtime_error("read " + f);
    fclose(fp);
  }
  P12 move(const P12& p, int m) const { P12 r; for (int e = 0; e < 12; e++) r[e] = (uint8_t)dst_hi[m][p[src_lo[m][e]]]; return r; }
  P12 sym(const P12& p, int s) const {
    P12 q = p, r;
    if (sym_swap[s]) for (int e = 0; e < 12; e++) q[p[e]] = (uint8_t)e;
    for (int e = 0; e < 12; e++) r[e] = (uint8_t)sym_shinv[s][q[sym_sh[s][e]]];
    return r;
  }
  uint16_t cm(int m, int c) const { return cmove[(size_t)m * NC + c]; }
  uint16_t cs(int s, int c) const { return csym[(size_t)s * NC + c]; }
};

inline uint64_t rank12(const P12& p) {
  uint64_t r = 0; uint32_t used = 0;
  for (int i = 0; i < 12; i++) { int c = __builtin_popcount(used & ((1u << p[i]) - 1)); r = r * (12 - i) + (p[i] - c); used |= 1u << p[i]; }
  return r;
}
inline P12 unrank12(uint64_t r) {
  int d[12]; P12 p{};
  for (int i = 11; i >= 0; i--) { d[i] = (int)(r % (12 - i)); r /= (12 - i); }
  uint32_t used = 0;
  for (int i = 0; i < 12; i++) {
    int c = d[i];
    for (int v = 0; v < 12; v++) if (!(used >> v & 1)) { if (c == 0) { p[i] = (uint8_t)v; used |= 1u << v; break; } c--; }
  }
  return p;
}
inline int parity12(const P12& p) {
  int par = 0; bool seen[12] = {};
  for (int i = 0; i < 12; i++) if (!seen[i]) { int l = 0, j = i; while (!seen[j]) { seen[j] = true; j = p[j]; l++; } par ^= (l + 1) & 1; }
  return par;
}
inline uint32_t eidx(const P12& p) { return (uint32_t)(rank12(p) >> 1); }
inline P12 eperm(uint32_t i) { P12 p = unrank12(2ull * i); if (parity12(p)) p = unrank12(2ull * i + 1); return p; }

// sym-reduced tables written by build_s3_tables (artifacts/E016/tmp/s3_tables)
struct Cls {
  uint32_t ncls = 0;
  std::vector<uint32_t> trans;  // [ncls][NM]: (dst_class << 4) | s1, raw rep.m = S_{s1}(rep_dst)
  std::vector<uint16_t> stab;   // [ncls]: bit t set iff S_t(rep) = rep
  std::vector<uint32_t> rep;    // [ncls]: Edge3 index of the representative (smallest index of the orbit)
  void load(const std::string& dir, bool with_trans = true) {
    FILE* fp = fopen((dir + "/meta.txt").c_str(), "r");
    if (!fp || fscanf(fp, "%u", &ncls) != 1) throw std::runtime_error("meta");
    fclose(fp);
    stab.resize(ncls); rep.resize(ncls);
    Geom::read_bin(dir + "/stab.u16", stab.data(), (size_t)ncls * 2);
    Geom::read_bin(dir + "/rep.u32", rep.data(), (size_t)ncls * 4);
    if (with_trans) { trans.resize((size_t)ncls * NM); Geom::read_bin(dir + "/trans.u32", trans.data(), trans.size() * 4); }
  }
};
// cell-level centre maps: cf[m][s][c] = S_{s}^-1 (c3_move[m][c]); ci = inverse permutation of cf
struct CellC {
  std::vector<uint16_t> cf, ci;
  void build(const Geom& G) {
    cf.resize((size_t)NM * NSYM * NC); ci.resize(cf.size());
    for (int m = 0; m < NM; m++) for (int s = 0; s < NSYM; s++) {
      uint16_t* f = &cf[((size_t)m * NSYM + s) * NC]; uint16_t* g = &ci[((size_t)m * NSYM + s) * NC];
      for (int c = 0; c < NC; c++) f[c] = G.cs(G.sym_inv[s], G.cm(m, c));
      for (int c = 0; c < NC; c++) g[f[c]] = (uint16_t)c;
    }
  }
  const uint16_t* fwd(int m, int s) const { return &cf[((size_t)m * NSYM + s) * NC]; }
  const uint16_t* inv(int m, int s) const { return &ci[((size_t)m * NSYM + s) * NC]; }
};
}  // namespace s3bt
