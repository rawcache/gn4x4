// E027-C1 enum_bset: clean-room enumeration of the bad-pairing set B(F, s) = { wing pairings P : no legal cut of P with
// legality bit s (chk11 crossing-parity convention) lies in the canonical mask family F }.
// Engine: G4's own exact uncovered-pairing search (src/e007/e007.cpp pc_search, docs/early_reduction_math.md section 4),
// copied here with three changes only: (1) the 208,012 ballot sets (Catalan(12)) are dealt to <threads> workers by an
// atomic index (each worker owns its DFS state); (2) a wall-time cap and a pairing cap stop the search cleanly; (3) every
// found pairing may be written to a dump file.  Each pairing is generated exactly once (S = lambda(P), case fixed by the
// parity), so the count is EXACT when every ballot set was finished and a LOWER_BOUND otherwise.  Every reported pairing
// is re-checked against all 1,024 of its legal canonical cuts with the independent e007 legal_cuts enumerator.
// No Byun code, table, B-set or witness file is used (Rule 2): the family comes from G4's own mask files.
// Usage:
//   enum_bset run <family_file> <par> <threads> <wall_s> <sol_cap> <out.json> <dump.txt|->
//   enum_bset planted <seed> <par> <threads> <out.json>
//       three synthetic families: all canonical balanced masks minus every parity-<par> legal cut of k = 1, 2, 3 random
//       pairings; the search must return exactly the planted pairings (count and set); plus the full union (0 pairings)
//       and a near miss (one planted cut put back: 0 pairings).
#define main e007_main_unused
#include "../e007/e007.cpp"
#undef main
#include <atomic>
#include <mutex>
#include <thread>
// explicit standard headers (E035: no reliance on transitive includes; Linux GCC / Clang)
#include <algorithm>
#include <bit>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <fstream>
#include <functional>
#include <iostream>
#include <random>
#include <sstream>
#include <string>
#include <vector>

namespace eb {
using namespace e7;

struct Out {
  std::atomic<uint64_t> solutions{0}, nodes{0}, starts{0}, ballots_done{0};
  std::atomic<bool> abort{false}, wall_hit{false}, cap_hit{false};
  std::mutex mu;
  std::vector<P24> wit;  // all found pairings (kept up to keep_all)
  size_t keep_all = 0;
  FILE* dump = nullptr;
};

double wall() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

// one ballot set S, both cases: pc_search's per-S body, verbatim logic, worker-local state
void search_ballot(const Union& U, int par, uint32_t S, Out& o, double t_end, uint64_t sol_cap, uint64_t& nodes) {
  auto unc = [&](uint32_t h) { return !U.test(h); };
  uint32_t h0 = 0;
  int cs = 0;
  int mate[24];
  std::function<void(uint32_t*, uint32_t, uint32_t, std::vector<uint32_t>&)> dfs =
      [&](uint32_t* dom, uint32_t unassigned, uint32_t used, std::vector<uint32_t>& em) {
        if (o.abort) return;
        if ((++nodes & 0xFFFF) == 0 && wall() > t_end) { o.wall_hit = true; o.abort = true; return; }
        if (!unassigned) {
          P24 P{};
          for (int v = 0; v < 24; ++v) P[v] = uint8_t(mate[v]);
          if ((crossing_parity(P) ^ cs) != par) return;
          uint32_t h = h0;
          int pc = 0;
          for (uint32_t g = 1; g < 4096; ++g) {
            h ^= em[std::countr_zero(g)];
            pc ^= 1;
            if (pc == 0 && !unc(h)) return;
          }
          const uint64_t n = ++o.solutions;
          {
            std::lock_guard<std::mutex> lk(o.mu);
            if (o.wit.size() < o.keep_all) o.wit.push_back(P);
            if (o.dump) { for (int v = 0; v < 24; ++v) fprintf(o.dump, "%s%d", v ? "," : "", int(P[v])); fprintf(o.dump, "\n"); }
          }
          if (n >= sol_cap) { o.cap_hit = true; o.abort = true; }
          return;
        }
        int best = -1, bc = 99;
        for (uint32_t x = unassigned; x; x &= x - 1) {
          const int a = std::countr_zero(x);
          const int c = std::popcount(dom[a] & ~used);
          if (c < bc) { bc = c; best = a; }
        }
        if (bc == 0) return;
        const int a = best;
        for (uint32_t y = dom[a] & ~used; y; y &= y - 1) {
          const int bv = std::countr_zero(y);
          const uint32_t e = (1u << a) | (1u << bv);
          const uint32_t used2 = used | (1u << bv), un2 = unassigned & ~(1u << a);
          uint32_t nd[24];
          bool dead = false;
          for (uint32_t x = un2; x && !dead; x &= x - 1) {
            const int a2 = std::countr_zero(x);
            uint32_t d = 0;
            for (uint32_t z = dom[a2] & ~used2; z; z &= z - 1) {
              const int b2 = std::countr_zero(z);
              if (unc(h0 ^ e ^ (1u << a2) ^ (1u << b2))) d |= 1u << b2;
            }
            nd[a2] = d;
            dead = (d == 0);
          }
          if (dead) continue;
          mate[a] = bv; mate[bv] = a;
          em.push_back(e);
          dfs(nd, un2, used2, em);
          em.pop_back();
          if (o.abort) return;
        }
      };
  const uint32_t T = FULL ^ S;
  for (cs = 0; cs < 2 && !o.abort; ++cs) {
    for (int b0 = (cs == 0 ? 0 : 1); b0 < 24 && !o.abort; ++b0) {
      if (cs == 1 && (S >> b0 & 1)) continue;
      uint32_t dom[24] = {};
      uint32_t unassigned = S, used = 0;
      std::vector<uint32_t> em;
      if (cs == 0) {
        h0 = S;
        if (!unc(h0)) break;
        for (uint32_t x = S; x; x &= x - 1) {
          const int a = std::countr_zero(x);
          dom[a] = T & ~((2u << a) - 1);
        }
      } else {
        h0 = S ^ 1u ^ (1u << b0);
        if (!unc(h0)) continue;
        const uint32_t e0 = 1u | (1u << b0);
        mate[0] = b0; mate[b0] = 0;
        em.push_back(e0);
        unassigned = S & ~1u;
        used = 1u << b0;
        bool dead = false;
        for (uint32_t x = unassigned; x && !dead; x &= x - 1) {
          const int a = std::countr_zero(x);
          uint32_t d = 0;
          for (uint32_t z = T & ~used & ~((2u << a) - 1); z; z &= z - 1) {
            const int b2 = std::countr_zero(z);
            if (unc(h0 ^ e0 ^ (1u << a) ^ (1u << b2))) d |= 1u << b2;
          }
          dom[a] = d;
          dead = (d == 0);
        }
        if (dead) { ++o.starts; continue; }
      }
      ++o.starts;
      dfs(dom, unassigned, used, em);
      if (cs == 0) break;
    }
  }
}

struct Run { uint64_t solutions, nodes, starts, ballots_done; bool exact, wall_hit, cap_hit; double wall_s; std::vector<P24> wit; uint64_t verified, bad; };

Run enumerate(const Union& U, int par, int threads, double wall_s, uint64_t sol_cap, size_t keep_all, FILE* dump) {
  const auto& B = ballot_sets();
  Out o;
  o.keep_all = keep_all;
  o.dump = dump;
  std::atomic<size_t> next{0};
  const double t0 = wall(), t_end = t0 + wall_s;
  std::vector<std::thread> th;
  for (int t = 0; t < threads; ++t)
    th.emplace_back([&] {
      uint64_t nodes = 0;
      for (size_t i; !o.abort && (i = next++) < B.size();) {
        search_ballot(U, par, B[i], o, t_end, sol_cap, nodes);
        if (!o.abort) ++o.ballots_done;
      }
      o.nodes += nodes;
    });
  for (auto& x : th) x.join();
  Run r{o.solutions, o.nodes, o.starts, o.ballots_done, false, o.wall_hit, o.cap_hit, wall() - t0, o.wit, 0, 0};
  r.exact = !o.abort && r.ballots_done == B.size();
  for (const P24& P : r.wit) {  // independent re-check: all 1,024 legal canonical cuts outside the family
    const auto cuts = legal_cuts(P, par);
    bool ok = cuts.size() == 1024;
    for (uint32_t h : cuts) ok = ok && !U.test(h);
    (ok ? r.verified : r.bad)++;
  }
  return r;
}

std::string run_json(const Run& r) {
  std::ostringstream o;
  o << "{\"status\":\"" << (r.exact ? "EXACT" : "LOWER_BOUND") << "\",\"pairings\":" << r.solutions << ",\"wall_cap_hit\":"
    << (r.wall_hit ? "true" : "false") << ",\"pairing_cap_hit\":" << (r.cap_hit ? "true" : "false") << ",\"search_nodes\":" << r.nodes
    << ",\"starts\":" << r.starts << ",\"ballot_sets_done\":" << r.ballots_done << ",\"ballot_sets\":208012,\"wall_s\":" << r.wall_s
    << ",\"pairings_rechecked\":" << r.verified << ",\"recheck_failures\":" << r.bad << "}";
  return o.str();
}

Union union_of_family(const std::vector<uint32_t>& fam, uint64_t& bad) {
  Union U;
  bad = 0;
  for (uint32_t h : fam) {
    if (std::popcount(h) != 12 || (h >> 23 & 1)) ++bad;  // canonical balanced masks only
    U.set(h);
  }
  return U;
}

int cmd_run(char** a) {
  const std::string famp = a[0];
  const int par = std::stoi(a[1]), threads = std::stoi(a[2]);
  const double wall_s = std::stod(a[3]);
  const uint64_t cap = std::stoull(a[4]);
  const std::string outp = a[5], dumpp = a[6];
  require(par == 0 || par == 1, "par");
  const std::vector<uint32_t> fam = load_masks(famp);
  uint64_t bad = 0;
  const Union U = union_of_family(fam, bad);
  require(bad == 0, "family file has non-canonical / unbalanced masks");
  FILE* dump = dumpp == "-" ? nullptr : fopen(dumpp.c_str(), "w");
  const Run r = enumerate(U, par, threads, wall_s, cap, 1000000, dump);
  if (dump) fclose(dump);
  require(r.bad == 0, "a reported pairing has a covered legal cut");
  std::ostringstream js;
  js << "{\"tool\":\"enum_bset run (src/e027/enum_bset.cpp; engine src/e007 pc_search)\",\"family\":\"" << famp << "\",\"family_masks\":"
     << fam.size() << ",\"par\":" << par << ",\"threads\":" << threads << ",\"wall_cap_s\":" << wall_s << ",\"pairing_cap\":" << cap
     << ",\"result\":" << run_json(r) << ",\"witness_first\":";
  if (r.wit.empty()) js << "null";
  else { js << "["; for (int v = 0; v < 24; ++v) js << (v ? "," : "") << int(r.wit[0][v]); js << "]"; }
  js << "}";
  std::ofstream(outp) << js.str() << "\n";
  std::cout << js.str() << "\n";
  return 0;
}

int cmd_planted(char** a) {
  const uint64_t seed = std::stoull(a[0]);
  const int par = std::stoi(a[1]), threads = std::stoi(a[2]);
  const std::string outp = a[3];
  std::mt19937_64 rng(seed);
  std::ostringstream js;
  js << "{\"tool\":\"enum_bset planted\",\"seed\":" << seed << ",\"par\":" << par << ",\"cases\":[";
  bool all = true;
  Union full;
  fill_all(full);
  {
    const Run r = enumerate(full, par, threads, 600, 100, 100, nullptr);
    const bool ok = r.exact && r.solutions == 0;
    all = all && ok;
    js << "{\"name\":\"full_union\",\"expect\":0,\"result\":" << run_json(r) << ",\"pass\":" << (ok ? "true" : "false") << "}";
  }
  for (int k = 1; k <= 3; ++k) {
    Union U = full;
    std::vector<P24> plant;
    while (int(plant.size()) < k) {
      const P24 P = random_matching(rng);
      bool dup = false;
      for (const P24& Q : plant) dup = dup || Q == P;
      if (!dup) plant.push_back(P);
    }
    for (const P24& P : plant) uncover(U, P, par);
    const Run r = enumerate(U, par, threads, 600, 1000, 1000, nullptr);
    std::vector<P24> a1 = plant, a2 = r.wit;
    std::sort(a1.begin(), a1.end());
    std::sort(a2.begin(), a2.end());
    const bool ok = r.exact && r.solutions == uint64_t(k) && a1 == a2 && r.bad == 0;
    all = all && ok;
    js << ",{\"name\":\"planted_" << k << "\",\"expect\":" << k << ",\"result\":" << run_json(r) << ",\"witnesses_equal_planted\":"
       << (a1 == a2 ? "true" : "false") << ",\"pass\":" << (ok ? "true" : "false") << "}";
    if (k == 1) {  // near miss: put one legal cut of the planted pairing back -> 0
      Union V = U;
      V.set(legal_cuts(plant[0], par)[rng() % 1024]);
      const Run r2 = enumerate(V, par, threads, 600, 100, 100, nullptr);
      const bool ok2 = r2.exact && r2.solutions == 0;
      all = all && ok2;
      js << ",{\"name\":\"near_miss\",\"expect\":0,\"result\":" << run_json(r2) << ",\"pass\":" << (ok2 ? "true" : "false") << "}";
      // wrong parity: the same family searched with the other bit must not report the planted pairing
      const Run r3 = enumerate(U, par ^ 1, threads, 600, 100, 100, nullptr);
      bool found = false;
      for (const P24& Q : r3.wit) found = found || Q == plant[0];
      const bool ok3 = r3.exact && !found;
      all = all && ok3;
      js << ",{\"name\":\"wrong_parity\",\"expect\":\"planted pairing not reported\",\"result\":" << run_json(r3) << ",\"pass\":"
         << (ok3 ? "true" : "false") << "}";
    }
  }
  js << "],\"status\":\"" << (all ? "PASS" : "FAIL") << "\"}";
  std::ofstream(outp) << js.str() << "\n";
  std::cout << js.str() << "\n";
  return all ? 0 : 1;
}
}  // namespace eb

int main(int argc, char** argv) {
  try {
    std::cout << std::unitbuf;
    const std::string cmd = argc > 1 ? argv[1] : "";
    if (cmd == "run" && argc == 9) return eb::cmd_run(argv + 2);
    if (cmd == "planted" && argc == 6) return eb::cmd_planted(argv + 2);
    std::cerr << "usage: enum_bset run <family_file> <par> <threads> <wall_s> <sol_cap> <out.json> <dump.txt|-> | "
                 "planted <seed> <par> <threads> <out.json>\n";
    return 2;
  } catch (const std::exception& e) {
    std::cerr << "FATAL " << e.what() << "\n";
    return 1;
  }
}
