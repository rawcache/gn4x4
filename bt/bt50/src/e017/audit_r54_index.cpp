// E017-A3 audit_r54_index: exhaustive audit of the pinned r54 dense class index (full_orbit_index.cpp) as a bijection
// between O_h-orbits of raw phase-1 states and [0, 6,902,491,710).
//
// The audit builds its OWN orbit structure from the 48 cube3d centre permutations (artifacts/E017/cube3d_tables/r54/
// sym_tables_cube3d.txt, r54 slot numbering, derived from cube3d.py only), with its own subset transform, its own
// canonical forms (minimum mask value for a; for the tail, b normalised to contain the lowest outside slot and c the
// lowest a slot, then the numerically smallest (b, c) over Stab(a0)), its own combinadic indexing and its own weights.
// The only r54 code used is the audited function itself (DenseFullOrbitIndex::dense_id), plus raw_decode for the 18
// target ids.  Checks:
//   (1) 735,471 8-subsets fall into exactly 15,582 O_h orbits whose sizes sum to 735,471;
//   (2) for every canonical a0 and ALL 450,450 tails (b mod complement, c mod complement, parity), i.e. 7,018,911,900
//       raw states: dense_id is constant on each own Stab(a0)-orbit, in range, and distinct own orbits get distinct
//       ids (bitset, no id hit twice); every id in [0, N) is hit (popcount == N == number of own orbits);
//   (3) sum over own orbits of 48/|Stab| == 331,292,911,950;
//   (4) dense_id(s(x)) == dense_id(x) for all 48 cube3d symmetries s on n random raw states (any a);
//   (5) the 18 literal targets (raw ids from targets_cube3d.txt) map to exactly 4 ids.
// Usage: audit_r54_index <sym_tables_cube3d.txt> <targets_cube3d.txt> <threads> <n_random> <seed> <out.json>
#define main full_orbit_index_main_unused
#include "full_orbit_index.cpp"
#undef main

#include <atomic>
#include <fstream>
#include <mutex>
#include <sstream>
#include <thread>

namespace au {
using u64 = uint64_t;
using u32 = uint32_t;
constexpr u32 FULL = (1u << 24) - 1;
constexpr u64 NIDS = 6902491710ull;

[[noreturn]] void die(const std::string& m) { std::cerr << "FAIL: " << m << "\n"; std::exit(3); }
void need(bool c, const std::string& m) { if (!c) die(m); }

std::array<std::array<uint8_t, 24>, 48> SRC;   // cube3d symmetry k: new slot p takes old slot SRC[k][p]
u32 tr(int k, u32 m) {
  u32 r = 0;
  for (int p = 0; p < 24; ++p) r |= ((m >> SRC[k][p]) & 1u) << p;
  return r;
}

u64 BIN[25][25];
// rank of a k-subset given as a mask over an ordered position list (own combinadic, lexicographic by list index)
u32 sub_rank(u32 mask, const int* pos, int n, int k) {
  u32 r = 0;
  int rem = k;
  for (int i = 0; i < n && rem > 0; ++i) {
    if (mask >> pos[i] & 1u) { --rem; continue; }
    r += BIN[n - i - 1][rem - 1];     // subsets that pick pos[i] here come first
  }
  return r;
}
}  // namespace au

int main(int argc, char** argv) {
  using namespace au;
  try {
    need(argc == 7, "usage: audit_r54_index <sym_tables_cube3d.txt> <targets_cube3d.txt> <threads> <n_random> <seed> <out.json>");
    for (int n = 0; n < 25; ++n) { BIN[n][0] = 1; for (int k = 1; k <= n; ++k) BIN[n][k] = BIN[n - 1][k - 1] + (k <= n - 1 ? BIN[n - 1][k] : 0); }
    auto t0 = std::chrono::steady_clock::now();
    auto secs = [&] { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); };
    {
      std::ifstream f(argv[1]);
      std::string l;
      int k = 0;
      while (std::getline(f, l)) {
        if (l.empty() || l[0] == '#') continue;
        std::istringstream is(l);
        int idx, prop;
        is >> idx >> prop;
        for (int p = 0; p < 24; ++p) { int v; is >> v; SRC[k][p] = uint8_t(v); }
        ++k;
      }
      need(k == 48, "48 cube3d symmetries");
      for (int a = 0; a < 48; ++a) for (int b = a + 1; b < 48; ++b) need(SRC[a] != SRC[b], "distinct symmetries");
    }
    // (1) own a-orbits
    std::vector<u32> amasks;
    for (u32 v = 0xFFu; v < (1u << 24);) {
      amasks.push_back(v);
      const u32 t = v | (v - 1);
      v = (t + 1) | (((~t & -~t) - 1) >> (std::countr_zero(v) + 1));
    }
    need(amasks.size() == 735471, "C(24,8)");
    std::vector<u32> reps;
    u64 orbit_size_sum = 0;
    std::vector<int> stabsz_of_rep;
    for (u32 a : amasks) {
      u32 mn = a;
      for (int k = 0; k < 48; ++k) mn = std::min(mn, tr(k, a));
      if (mn != a) continue;
      std::vector<u32> img;
      int st = 0;
      for (int k = 0; k < 48; ++k) { const u32 x = tr(k, a); img.push_back(x); st += x == a; }
      std::sort(img.begin(), img.end());
      const u64 osz = std::unique(img.begin(), img.end()) - img.begin();
      need(osz * st == 48, "orbit-stabiliser");
      orbit_size_sum += osz;
      reps.push_back(a);
      stabsz_of_rep.push_back(st);
    }
    std::cerr << "a orbits " << reps.size() << " size sum " << orbit_size_sum << " (" << secs() << "s)\n";
    // r54 index under audit
    const auto syms = enumerate_symmetries();
    std::vector<ChunkTransform> tfs;
    for (const auto& s : syms) tfs.emplace_back(s);
    AOrbitIndex A(syms, tfs);
    DenseFullOrbitIndex I(tfs, A);
    need(I.total_orbits == NIDS, "r54 total");
    std::cerr << "r54 index built (" << secs() << "s)\n";
    // (2), (3)
    std::vector<std::atomic<u64>> bits((NIDS + 63) / 64);
    for (auto& w : bits) w.store(0, std::memory_order_relaxed);
    std::atomic<u64> own_orbits{0}, weight{0}, states{0}, dup{0}, out_range{0}, not_const{0};
    std::atomic<size_t> next{0};
    const int T = std::stoi(argv[3]);
    const char* lim = std::getenv("AUDIT_LIMIT_A");  // testing only: audit the first L a-orbits
    const size_t nreps = lim ? std::min(reps.size(), size_t(std::stoul(lim))) : reps.size();
    std::vector<std::thread> th;
    for (int t = 0; t < T; ++t) th.emplace_back([&] {
      std::vector<u64> dense(450450);
      std::vector<u32> bm(6435), cm(35);
      for (size_t i; (i = next++) < nreps;) {
        const u32 a0 = reps[i], out = FULL & ~a0;
        int po[16], pa[8];
        for (int p = 0, x = 0, y = 0; p < 24; ++p) { if (out >> p & 1u) po[x++] = p; else pa[y++] = p; }
        // b: 8-subsets of the outside containing po[0]; c: 4-subsets of a0 containing pa[0]
        {
          int n = 0;
          for (u32 s = 0; s < (1u << 15); ++s) if (std::popcount(s) == 7) {
            u32 m = 1u << po[0];
            for (int j = 0; j < 15; ++j) if (s >> j & 1u) m |= 1u << po[j + 1];
            bm[n++] = m;
          }
          need(n == 6435, "b count");
          std::sort(bm.begin(), bm.end(), [&](u32 x, u32 y) { return sub_rank(x, po + 1, 15, 7) < sub_rank(y, po + 1, 15, 7); });
          n = 0;
          for (u32 s = 0; s < (1u << 7); ++s) if (std::popcount(s) == 3) {
            u32 m = 1u << pa[0];
            for (int j = 0; j < 7; ++j) if (s >> j & 1u) m |= 1u << pa[j + 1];
            cm[n++] = m;
          }
          need(n == 35, "c count");
          std::sort(cm.begin(), cm.end(), [&](u32 x, u32 y) { return sub_rank(x, pa + 1, 7, 3) < sub_rank(y, pa + 1, 7, 3); });
        }
        std::vector<int> stab;
        for (int k = 0; k < 48; ++k) if (tr(k, a0) == a0) stab.push_back(k);
        auto bidx = [&](u32 m) { if (!(m >> po[0] & 1u)) m ^= out; return sub_rank(m & ~(1u << po[0]), po + 1, 15, 7); };
        auto cidx = [&](u32 m) { if (!(m >> pa[0] & 1u)) m ^= a0; return sub_rank(m & ~(1u << pa[0]), pa + 1, 7, 3); };
        u64 lo = 0, lw = 0, ls = 0, ld = 0, lr = 0, lnc = 0;
        for (u32 ib = 0; ib < 6435; ++ib)
          for (u32 ic = 0; ic < 35; ++ic) {
            const u32 b = bm[ib], c = cm[ic];
            if (ic == 0) need(bidx(b) == ib, "own b index round trip");
            if (ib == 0) need(cidx(c) == ic, "own c index round trip");
            u32 best = ib * 35 + ic, fix = 0;
            for (int k : stab) {
              const u32 j = bidx(tr(k, b)) * 35 + cidx(tr(k, c));
              best = std::min(best, j);
              fix += j == ib * 35 + ic;
            }
            for (int par = 0; par < 2; ++par) {
              const u32 tix = (ib * 35 + ic) * 2 + par;
              const u64 d = I.dense_id(EnhancedState{a0, b, c, uint8_t(par)});
              dense[tix] = d;
              ++ls;
              if (d >= NIDS) { ++lr; continue; }
              if (best == ib * 35 + ic) {
                ++lo;
                lw += 48 / fix;
                const u64 old = bits[d >> 6].fetch_or(1ull << (d & 63), std::memory_order_relaxed);
                if (old >> (d & 63) & 1ull) ++ld;
              } else if (dense[best * 2 + par] != d) {
                ++lnc;
              }
            }
          }
        own_orbits += lo; weight += lw; states += ls; dup += ld; out_range += lr; not_const += lnc;
      }
    });
    for (auto& x : th) x.join();
    u64 pop = 0;
    for (auto& w : bits) pop += std::popcount(w.load());
    std::cerr << "states " << states.load() << " own orbits " << own_orbits.load() << " popcount " << pop << " (" << secs() << "s)\n";
    // (4) O_h invariance on random raw states
    std::mt19937_64 rng(std::stoull(argv[5]));
    const long nr = std::stol(argv[4]);
    long inv_bad = 0, inv_checks = 0;
    for (long r = 0; r < nr; ++r) {
      const u64 raw = rng() % kRawCoordinateSize;
      const EnhancedState x = raw_decode(raw);
      const u64 d0 = I.dense_id(x);
      for (int k = 0; k < 48; ++k) {
        const u64 d = I.dense_id(EnhancedState{tr(k, x.a), tr(k, x.b), tr(k, x.c), x.parity});
        inv_bad += d != d0;
        ++inv_checks;
      }
    }
    // (5) literal targets
    std::vector<u64> tids;
    {
      std::ifstream f(argv[2]);
      std::string l;
      while (std::getline(f, l)) {
        if (l.empty() || l[0] == '#') continue;
        std::istringstream is(l);
        u64 t, raw;
        is >> t >> raw;
        tids.push_back(I.dense_id(raw_decode(raw)));
      }
    }
    need(tids.size() == 18, "18 targets");
    std::vector<u64> tset = tids;
    std::sort(tset.begin(), tset.end());
    tset.erase(std::unique(tset.begin(), tset.end()), tset.end());
    const bool ok = reps.size() == 15582 && orbit_size_sum == 735471 && states.load() == 7018911900ull &&
                    own_orbits.load() == NIDS && pop == NIDS && dup.load() == 0 && out_range.load() == 0 &&
                    not_const.load() == 0 && weight.load() == 331292911950ull && inv_bad == 0 && tset.size() == 4;
    std::ostringstream js;
    js << "{\"tool\":\"audit_r54_index\",\"symmetry_source\":\"" << argv[1] << "\",\"a_subsets\":" << amasks.size()
       << ",\"a_orbits\":" << reps.size() << ",\"a_orbit_size_sum\":" << orbit_size_sum
       << ",\"raw_states_enumerated\":" << states.load() << ",\"own_orbits\":" << own_orbits.load()
       << ",\"r54_total_ids\":" << NIDS << ",\"ids_hit_popcount\":" << pop << ",\"ids_hit_twice\":" << dup.load()
       << ",\"ids_out_of_range\":" << out_range.load() << ",\"dense_id_not_constant_on_own_orbit\":" << not_const.load()
       << ",\"sum_48_over_stab\":" << weight.load() << ",\"expected_raw_total\":331292911950"
       << ",\"oh_invariance_states\":" << nr << ",\"oh_invariance_checks\":" << inv_checks
       << ",\"oh_invariance_violations\":" << inv_bad << ",\"target_ids\":[";
    for (size_t i = 0; i < tset.size(); ++i) js << (i ? "," : "") << tset[i];
    js << "],\"targets\":18,\"wall_s\":" << secs() << ",\"status\":\"" << (ok ? "PASS" : "FAIL") << "\"}";
    std::ofstream(argv[6]) << js.str() << "\n";
    std::cout << js.str() << "\n";
    return ok ? 0 : 1;
  } catch (const std::exception& e) {
    std::cerr << "exception: " << e.what() << "\n";
    return 2;
  }
}
