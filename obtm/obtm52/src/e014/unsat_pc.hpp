// E014 unsat_pc: sound polynomial double-exchange core peeling for uncovered-pairing problems.
//
// Setting.  A pairing P of the 24 wing slots (12 pairs) is UNCOVERED by a family F of canonical balanced masks iff every
// one of its legal cuts (one slot from each pair; legal = a fixed parity class of the number of pairs taken "high",
// chk11 convention) has its canonical mask outside F, i.e. in the residual R.  Two legal cuts of P differ by flipping an
// even number of pairs, so for a legal cut h of P and any two pairs {a,b}, {a',b'} of P (a, a' in h; b, b' not in h),
// the double exchange h ^ {a,b,a',b'} is again a legal cut of P.
//
// Peeling rule.  For h in R let S = slots of h, T = the other 12.  A pairing having h as a cut is a perfect matching M
// of S x T.  Edge e = (s_i, t_j); edges e, e' (i != i', j != j') are COMPATIBLE iff the double exchange is in R.  If P is
// uncovered and h is one of its cuts, M is a perfect matching all of whose edge pairs are compatible.  Hence h survives
// only if the 12 x 12 edge graph, after
//   (1) support:  delete e if some row i' != i has no live compatible edge (i', j'), j' != j;
//   (2) matching: delete e if the live edges compatible with e have no perfect matching of (S - s_i) x (T - t_j);
// iterated to a fixpoint, still has a perfect matching.  Otherwise h is not a cut of any uncovered pairing and is
// removed from R.  Removals iterate (Jacobi rounds on dirty masks: the double-exchange neighbours of removed masks).
// Invariant (induction over rounds): every legal cut of every uncovered pairing stays in R, because its matching M is
// never deleted.  So if the peeled core has fewer than 1,024 canonical masks, no uncovered pairing exists (each has
// 1,024 distinct legal canonical cuts): UNSAT.  Otherwise the core is an exact reduction: a pairing is uncovered by F
// iff all its legal cuts lie in the core, so any exact search may run on the core instead of R.
#pragma once
#include <atomic>
#include <bit>
#include <chrono>
#include <cstdint>
#include <thread>
#include <vector>
// explicit standard headers (E035: no reliance on transitive includes; Linux GCC / Clang)
#include <algorithm>
#include <cstddef>

namespace upc {
using u64 = uint64_t;
using u32 = uint32_t;
constexpr u32 FULL24 = 0xFFFFFF;

// alive set over all 2^24 masks; a canonical mask and its complement are kept together
struct MaskSet {
  std::vector<u64> w = std::vector<u64>(1u << 18, 0);
  inline bool test(u32 h) const { return w[h >> 6] >> (h & 63) & 1; }
  inline void set2(u32 h) { w[h >> 6] |= 1ull << (h & 63); const u32 c = h ^ FULL24; w[c >> 6] |= 1ull << (c & 63); }
  inline void clr2(u32 h) { w[h >> 6] &= ~(1ull << (h & 63)); const u32 c = h ^ FULL24; w[c >> 6] &= ~(1ull << (c & 63)); }
  u64 canonical_count() const {  // masks with bit 23 clear and popcount 12
    u64 n = 0;
    for (u32 i = 0; i < (1u << 17); ++i)
      for (u64 x = w[i]; x; x &= x - 1) n += std::popcount(u32(64 * i + std::countr_zero(x))) == 12;
    return n;
  }
  std::vector<u32> canonical_list() const {
    std::vector<u32> v;
    for (u32 i = 0; i < (1u << 17); ++i)
      for (u64 x = w[i]; x; x &= x - 1) { const u32 h = 64 * i + std::countr_zero(x); if (std::popcount(h) == 12) v.push_back(h); }
    return v;
  }
};

// perfect matching of rows (bitmask rows[i] over columns) restricted to row set rmask and column set cmask (same size)
inline bool perfect(const uint16_t* rows, uint16_t rmask, uint16_t cmask) {
  int matchc[12];
  for (int j = 0; j < 12; ++j) matchc[j] = -1;
  for (uint16_t rr = rmask; rr; rr &= rr - 1) {
    const int r0 = std::countr_zero(rr);
    // augmenting path by BFS over rows
    int prev_row[12], via_col[12];
    uint16_t seen_c = 0, seen_r = uint16_t(1u << r0);
    int q[12], qh = 0, qt = 0;
    q[qt++] = r0;
    int endc = -1;
    while (qh < qt && endc < 0) {
      const int r = q[qh++];
      for (uint16_t cc = rows[r] & cmask & ~seen_c; cc; cc &= cc - 1) {
        const int c = std::countr_zero(cc);
        seen_c |= uint16_t(1u << c);
        via_col[c] = r;
        if (matchc[c] < 0) { endc = c; break; }
        const int r2 = matchc[c];
        if (!(seen_r >> r2 & 1)) { seen_r |= uint16_t(1u << r2); prev_row[r2] = c; q[qt++] = r2; }
      }
    }
    if (endc < 0) return false;
    for (int c = endc;;) {  // flip the path
      const int r = via_col[c];
      const int pc = (r == r0) ? -1 : prev_row[r];
      matchc[c] = r;
      if (pc < 0) break;
      c = pc;
    }
  }
  return true;
}

// does canonical mask h survive the double-exchange test against R (alive)?
inline bool survives(const MaskSet& R, u32 h) {
  int s[12], t[12], ns = 0, nt = 0;
  for (int b = 0; b < 24; ++b) { if (h >> b & 1) s[ns++] = b; else t[nt++] = b; }
  if (ns != 12) return false;
  uint16_t comp[144][12];
  for (int i = 0; i < 12; ++i)
    for (int j = 0; j < 12; ++j) {
      const u32 he = h ^ (1u << s[i]) ^ (1u << t[j]);
      uint16_t* cr = comp[12 * i + j];
      for (int i2 = 0; i2 < 12; ++i2) {
        uint16_t m = 0;
        if (i2 != i) {
          const u32 h2 = he ^ (1u << s[i2]);
          for (int j2 = 0; j2 < 12; ++j2) if (j2 != j && R.test(h2 ^ (1u << t[j2]))) m |= uint16_t(1u << j2);
        }
        cr[i2] = m;
      }
    }
  uint16_t row[12];
  for (int i = 0; i < 12; ++i) row[i] = 0xFFF;
  for (bool changed = true; changed;) {
    changed = false;
    for (int i = 0; i < 12; ++i)
      for (uint16_t jj = row[i]; jj; jj &= jj - 1) {
        const int j = std::countr_zero(jj);
        const uint16_t* cr = comp[12 * i + j];
        bool ok = true;
        uint16_t sub[12];
        for (int i2 = 0; i2 < 12 && ok; ++i2) {
          if (i2 == i) continue;
          sub[i2] = cr[i2] & row[i2];
          ok = sub[i2] != 0;
        }
        if (ok) ok = perfect(sub, uint16_t(0xFFF & ~(1u << i)), uint16_t(0xFFF & ~(1u << j)));
        if (!ok) { row[i] &= uint16_t(~(1u << j)); changed = true; }
      }
    for (int i = 0; i < 12; ++i) if (!row[i]) return false;
  }
  return perfect(row, 0xFFF, 0xFFF);
}

struct PeelStats {
  u64 initial = 0, core = 0, rounds = 0, checks = 0;
  std::vector<u64> removed_per_round;
  double wall_s = 0;
  bool early_stop = false;
  bool timed_out = false;  // E015: stopped at max_wall_s; R is then a partially peeled superset of the core (still sound)
};

// peel R in place; early stop once the canonical core is below 1,024 (when stop1024).  E015: max_wall_s > 0 stops the
// peeling at that wall time (timed_out; removals made so far are kept, each one individually sound); default 0 = no limit.
inline PeelStats peel(MaskSet& R, int threads, bool stop1024, double max_wall_s = 0) {
  const auto t0 = std::chrono::steady_clock::now();
  PeelStats st;
  std::vector<u32> work = R.canonical_list();
  st.initial = work.size();
  u64 alive = work.size();
  while (!work.empty()) {
    if (stop1024 && alive < 1024) { st.early_stop = true; break; }
    ++st.rounds;
    std::vector<std::vector<u32>> rem(threads);
    std::atomic<bool> tout{false};
    std::atomic<size_t> next{0};
    std::vector<std::thread> ws;
    for (int t = 0; t < threads; ++t)
      ws.emplace_back([&, t] {
        for (size_t i; (i = next.fetch_add(256)) < work.size();) {
          if (max_wall_s > 0 && std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() > max_wall_s) {
            tout = true;
            break;
          }
          for (size_t q = i; q < std::min(work.size(), i + 256); ++q)
            if (R.test(work[q]) && !survives(R, work[q])) rem[t].push_back(work[q]);
        }
      });
    for (auto& w : ws) w.join();
    st.checks += work.size();
    u64 nrem = 0;
    for (auto& v : rem) for (u32 h : v) { R.clr2(h); ++nrem; }
    st.removed_per_round.push_back(nrem);
    alive -= nrem;
    if (tout) { st.timed_out = true; break; }
    if (!nrem) break;
    // dirty = alive double-exchange neighbours of removed masks (canonical)
    MaskSet dirty;
    for (auto& v : rem)
      for (u32 h : v) {
        int s[12], t[12], ns = 0, nt = 0;
        for (int b = 0; b < 24; ++b) { if (h >> b & 1) s[ns++] = b; else t[nt++] = b; }
        for (int i = 0; i < 12; ++i)
          for (int i2 = i + 1; i2 < 12; ++i2)
            for (int j = 0; j < 12; ++j)
              for (int j2 = j + 1; j2 < 12; ++j2) {
                u32 x = h ^ (1u << s[i]) ^ (1u << s[i2]) ^ (1u << t[j]) ^ (1u << t[j2]);
                if (x >> 23) x ^= FULL24;
                if (R.test(x)) dirty.w[x >> 6] |= 1ull << (x & 63);
              }
      }
    work.clear();
    for (u32 i = 0; i < (1u << 17); ++i)
      for (u64 x = dirty.w[i]; x; x &= x - 1) work.push_back(64 * i + std::countr_zero(x));
  }
  st.core = R.canonical_count();
  st.wall_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  return st;
}
}  // namespace upc
