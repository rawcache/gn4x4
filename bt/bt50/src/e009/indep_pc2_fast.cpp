// E009 indep_pc2_fast: src/e008/indep_pc2.cpp (independent uncovered-pairing checker, version 2) plus a stop-at-first-
// solution mode and machine-readable output.  The search, crossing-parity convention, leaf test and coverage loading are
// unchanged from indep_pc2 (diff against src/e008/indep_pc2.cpp); only control flow on success and reporting differ.
//   --stop-first : halt at the first uncovered pairing P* (status SAT) and print it as JSON with its minimal legal canonical
//                  cut and crossing parity, re-verified by a separate enumeration of all 4,096 cuts.
//   --exhaustive : the indep_pc2 behaviour (count every uncovered pairing up to the node limit).
// A node limit always yields UNKNOWN, never UNSAT.
// Usage: indep_pc2_fast check (--stop-first|--exhaustive) <node_limit> <max_print> <dump> <maskdir> [<dump> <maskdir> ...]
//        indep_pc2_fast selftest <seed>
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <map>
#include <random>
#include <string>
#include <vector>

static const uint32_t ALL = 0xFFFFFFu;
static std::vector<uint8_t> cov(1u << 24, 0);
static uint64_t nodes, limit_nodes, found;
static bool aborted, stop_first, stopped;
static int par_bit, max_print;
static int wit[24];
static bool have_wit;

static inline bool unc(uint32_t h) { return !cov[h]; }

static int cross2(const int* mate) {  // parity of the number of crossing pairs
  int c = 0;
  for (int x = 0; x < 24; ++x) {
    const int y = mate[x];
    if (y < x) continue;
    for (int u = x + 1; u < y; ++u) {
      const int v = mate[u];
      if (v > y) c ^= 1;  // x < u < y < v: each crossing counted once, at the pair with the smaller left end
    }
  }
  return c;
}
static inline int bigs(const int* mate, uint32_t cut) {
  int b = 0;
  for (int x = 0; x < 24; ++x) if (mate[x] > x && (cut >> mate[x] & 1)) b ^= 1;
  return b;
}

static void leaf(uint32_t h0, const int* mate) {
  const int cr = cross2(mate);
  if ((cr ^ bigs(mate, h0)) != par_bit) return;
  int lo[12], hi[12], k = 0;
  for (int x = 0; x < 24; ++x) if (mate[x] > x) { lo[k] = x; hi[k] = mate[x]; ++k; }
  uint32_t mn = ALL;
  for (uint32_t g = 0; g < 4096; ++g) {
    uint32_t cut = 0;
    int big = 0;
    for (int i = 0; i < 12; ++i) {
      if (g >> i & 1) { cut |= 1u << hi[i]; big ^= 1; } else cut |= 1u << lo[i];
    }
    if ((cr ^ big) != par_bit) continue;
    if (!unc(cut)) return;
    const uint32_t c = (cut >> 23 & 1) ? (cut ^ ALL) : cut;
    if (c < mn) mn = c;
  }
  if (mn != h0) return;
  if (++found <= uint64_t(max_print)) {
    std::printf("UNCOVERED_PAIRING");
    for (int x = 0; x < 24; ++x) std::printf(" %d", mate[x]);
    std::printf("\n");
  }
  if (!have_wit) { std::memcpy(wit, mate, sizeof wit); have_wit = true; }
  if (stop_first) stopped = true;
}

// dom[a]: bitmask of admissible partners for member a (unmatched members only); free_in: unmatched members
static void dfs(uint32_t h0, int* mate, uint32_t free_in, const uint32_t* dom) {
  if (aborted || stopped) return;
  if (++nodes > limit_nodes) { aborted = true; return; }
  if (!free_in) { leaf(h0, mate); return; }
  int a = -1, best = 99;
  for (uint32_t z = free_in; z; z &= z - 1) {
    const int x = __builtin_ctz(z), c = __builtin_popcount(dom[x]);
    if (c < best) { best = c; a = x; }
  }
  if (best == 0) return;
  for (uint32_t zb = dom[a]; zb; zb &= zb - 1) {
    const int b = __builtin_ctz(zb);
    const uint32_t e = (1u << a) | (1u << b);
    uint32_t nd[24];
    bool ok = true;
    const uint32_t rest = free_in & ~(1u << a);
    for (uint32_t z = rest; z; z &= z - 1) {
      const int x = __builtin_ctz(z);
      uint32_t d = 0;
      for (uint32_t zy = dom[x] & ~(1u << b); zy; zy &= zy - 1) {
        const int y = __builtin_ctz(zy);
        if (unc(h0 ^ e ^ (1u << x) ^ (1u << y))) d |= 1u << y;
      }
      if (!d) { ok = false; break; }
      nd[x] = d;
    }
    if (!ok) continue;
    mate[a] = b; mate[b] = a;
    dfs(h0, mate, rest, nd);
    if (aborted || stopped) return;
  }
}

static void run_search(uint64_t& residual) {
  nodes = found = 0; aborted = false; stopped = false; have_wit = false;
  std::vector<uint32_t> starts;
  for (uint32_t h = 0; h < (1u << 23); ++h) if (__builtin_popcount(h) == 12 && unc(h)) starts.push_back(h);
  residual = starts.size();
  int mate[24];
  for (uint32_t h0 : starts) {
    uint32_t dom[24];
    const uint32_t out = ALL ^ h0;
    for (int x = 0; x < 24; ++x) dom[x] = out;
    dfs(h0, mate, h0, dom);
    if (aborted || stopped) break;
  }
}

// separate re-verification of a reported pairing: all 4,096 cuts, legality by its own crossing count
static bool recheck(const int* mate, uint32_t& mincut, int& cr_out) {
  int lo[12], hi[12], k = 0;
  for (int x = 0; x < 24; ++x) {
    if (mate[x] < 0 || mate[x] > 23 || mate[mate[x]] != x || mate[x] == x) return false;
    if (mate[x] > x) { lo[k] = x; hi[k] = mate[x]; ++k; }
  }
  if (k != 12) return false;
  int cr = 0;
  for (int i = 0; i < 12; ++i)
    for (int j = 0; j < 12; ++j) if (lo[i] < lo[j] && lo[j] < hi[i] && hi[i] < hi[j]) cr ^= 1;
  cr_out = cr;
  mincut = ALL;
  int nlegal = 0;
  for (uint32_t g = 0; g < 4096; ++g) {
    uint32_t cut = 0;
    for (int i = 0; i < 12; ++i) cut |= 1u << ((g >> i & 1) ? hi[i] : lo[i]);
    if ((cr ^ (__builtin_popcount(g) & 1)) != par_bit) continue;
    ++nlegal;
    if (cov[cut]) return false;
    mincut = std::min(mincut, (cut >> 23 & 1) ? (cut ^ ALL) : cut);
  }
  return nlegal == 2048;
}

static int check(int argc, char** argv) {
  const std::string mode = argv[2];
  if (mode != "--stop-first" && mode != "--exhaustive") { std::fprintf(stderr, "mode must be --stop-first or --exhaustive\n"); return 2; }
  stop_first = mode == "--stop-first";
  ++argv; --argc;  // remaining arguments as in indep_pc2
  limit_nodes = std::stoull(argv[2]);
  max_print = std::stoi(argv[3]);
  long long dn0 = -1;
  int p0 = -1;
  uint64_t nsig = 0;
  for (int i = 4; i + 1 < argc; i += 2) {
    std::ifstream f(argv[i], std::ios::binary);
    char magic[8];
    f.read(magic, 8);
    if (!f || std::memcmp(magic, "G4SIGS01", 8) != 0) { std::fprintf(stderr, "bad dump %s\n", argv[i]); return 2; }
    uint64_t dn; uint32_t par, n;
    f.read((char*)&dn, 8); f.read((char*)&par, 4); f.read((char*)&n, 4);
    if (dn0 >= 0 && (uint64_t(dn0) != dn || p0 != int(par))) { std::fprintf(stderr, "dump class/parity mismatch\n"); return 2; }
    dn0 = (long long)dn; p0 = int(par);
    std::map<int, std::vector<uint32_t>> fam;
    for (int c : {0, 18, 28, 46, 54, 56}) {
      std::ifstream m(std::string(argv[i + 1]) + "/good_masks_code" + std::to_string(c) + ".txt");
      if (!m) { std::fprintf(stderr, "missing masks in %s\n", argv[i + 1]); return 2; }
      std::string l;
      while (std::getline(m, l)) if (!l.empty() && l[0] != '#') fam[c].push_back(uint32_t(std::stoul(l, nullptr, 16)));
    }
    for (uint32_t r = 0; r < n; ++r) {
      uint8_t rec[26];
      f.read((char*)rec, 26);
      if (!f) { std::fprintf(stderr, "short dump\n"); return 2; }
      for (uint32_t g : fam.at(rec[0])) {
        uint32_t h = 0;
        for (int j = 0; j < 24; ++j) if (g >> j & 1) h |= 1u << rec[2 + j];
        cov[h] = 1; cov[h ^ ALL] = 1;
      }
    }
    nsig += n;
  }
  par_bit = p0;
  uint64_t residual;
  run_search(residual);
  const char* st = found ? "SAT" : aborted ? "UNKNOWN" : "UNSAT";
  std::printf("INDEP2 dn %lld parity %d signatures %llu residual %llu uncovered_pairings %llu nodes %llu status %s\n",
              dn0, p0, (unsigned long long)nsig, (unsigned long long)residual, (unsigned long long)found,
              (unsigned long long)nodes, st);
  std::printf("{\"tool\":\"indep_pc2_fast\",\"mode\":\"%s\",\"dn\":%lld,\"parity\":%d,\"signatures\":%llu,\"residual\":%llu,"
              "\"uncovered_pairings_counted\":%llu,\"nodes\":%llu,\"status\":\"%s\"", stop_first ? "stop-first" : "exhaustive",
              dn0, p0, (unsigned long long)nsig, (unsigned long long)residual, (unsigned long long)found, (unsigned long long)nodes, st);
  if (found && have_wit) {
    uint32_t mc; int cr;
    const bool ok = recheck(wit, mc, cr);
    std::printf(",\"pstar\":[");
    for (int x = 0; x < 24; ++x) std::printf("%s%d", x ? "," : "", wit[x]);
    std::printf("],\"pstar_min_legal_canonical_cut\":%u,\"pstar_crossing_parity\":%d,\"pstar_recheck_all_legal_cuts_uncovered\":%s",
                mc, cr, ok ? "true" : "false");
    if (!ok) { std::printf("}\n"); return 3; }
  }
  std::printf("}\n");
  // Proof runs require UNSAT. Preserve JSON for diagnostics.
  return found ? 4 : aborted ? 5 : 0;
}

// self-tests on planted coverage maps
static int selftest(uint64_t seed) {
  std::mt19937_64 rng(seed);
  int fails = 0;
  max_print = 0;
  limit_nodes = 1ull << 40;
  for (int trial = 0; trial < 6; ++trial) {
    int perm[24], P[24];
    for (int i = 0; i < 24; ++i) perm[i] = i;
    std::shuffle(perm, perm + 24, rng);
    for (int i = 0; i < 24; i += 2) { P[perm[i]] = perm[i + 1]; P[perm[i + 1]] = perm[i]; }
    const int par = trial & 1;
    // legal cuts of P under parity par (own enumeration)
    std::vector<uint32_t> legal;
    const int cr = cross2(P);
    int lo[12], hi[12], k = 0;
    for (int x = 0; x < 24; ++x) if (P[x] > x) { lo[k] = x; hi[k] = P[x]; ++k; }
    for (uint32_t g = 0; g < 4096; ++g) {
      uint32_t cut = 0; int big = 0;
      for (int i = 0; i < 12; ++i) { if (g >> i & 1) { cut |= 1u << hi[i]; big ^= 1; } else cut |= 1u << lo[i]; }
      if ((cr ^ big) == par) legal.push_back(cut);
    }
    auto setup = [&](int cover_one) {
      std::fill(cov.begin(), cov.end(), 1);
      for (uint32_t c : legal) { cov[c] = 0; cov[c ^ ALL] = 0; }
      if (cover_one >= 0) { cov[legal[cover_one]] = 1; cov[legal[cover_one] ^ ALL] = 1; }
    };
    uint64_t res;
    stop_first = false;
    setup(-1); par_bit = par; run_search(res);
    const bool planted = found == 1 && have_wit && std::memcmp(wit, P, sizeof P) == 0 && res == 1024 && legal.size() == 2048;
    stop_first = true;
    setup(-1); par_bit = par; run_search(res);
    uint32_t mc; int crr;
    const bool planted_sf = found == 1 && stopped && have_wit && std::memcmp(wit, P, sizeof P) == 0 && recheck(wit, mc, crr);
    stop_first = (trial % 3) == 0;  // near-miss / wrong-parity in both modes
    setup(int(rng() % legal.size())); par_bit = par; run_search(res);
    const bool nearmiss = found == 0 && !aborted;
    setup(-1); par_bit = par ^ 1; run_search(res);
    const bool wrongpar = found == 0 && !aborted;
    std::printf("SELFTEST trial %d parity %d planted_found_once %s planted_stop_first %s near_miss_unsat %s wrong_parity_unsat %s\n",
                trial, par, planted ? "PASS" : "FAIL", planted_sf ? "PASS" : "FAIL", nearmiss ? "PASS" : "FAIL",
                wrongpar ? "PASS" : "FAIL");
    fails += !planted + !planted_sf + !nearmiss + !wrongpar;
  }
  // empty coverage with a small node limit: must not report UNSAT
  std::fill(cov.begin(), cov.end(), 0);
  stop_first = false; par_bit = 0; limit_nodes = 200; uint64_t res;
  run_search(res);
  const bool emp = found > 0 || aborted;
  std::printf("SELFTEST empty_cover_not_unsat %s\n", emp ? "PASS" : "FAIL");
  fails += !emp;
  stop_first = true; limit_nodes = 1ull << 40;
  run_search(res);
  uint32_t mc2; int cr2;
  const bool emp_sf = found == 1 && stopped && recheck(wit, mc2, cr2);
  std::printf("SELFTEST empty_cover_stop_first_sat %s\n", emp_sf ? "PASS" : "FAIL");
  fails += !emp_sf;
  std::printf("INDEP2_FAST_SELFTEST %s\n", fails ? "FAIL" : "PASS");
  return fails ? 1 : 0;
}

int main(int argc, char** argv) {
  if (argc >= 3 && std::string(argv[1]) == "selftest") return selftest(std::stoull(argv[2]));
  if (argc >= 7 && std::string(argv[1]) == "check" && (argc - 5) % 2 == 0) return check(argc, argv);
  std::fprintf(stderr, "usage: indep_pc2_fast check (--stop-first|--exhaustive) <node_limit> <max_print> <dump> <maskdir> [...] | selftest <seed>\n");
  return 2;
}
