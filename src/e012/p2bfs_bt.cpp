// E012 p2bfs_bt: phase-2 good-mask BFS (E007 p2bfs port of r54 phase2_bfs.py, included unchanged) extended to the
// stage-2 BT alphabet MOVE2_BT = MOVE2 (23 OBTM moves) + 15 BT moves that keep the R/L-face centre slots as a set:
//   R axis: [2] (r), [3] (l), [23] (r l^-1) with all powers; U and F axes: half turns of [2], [3], [23].
// Each BT move is a product of p2 literal OBTM moves (centre_move / edge_move_raw), same-axis factors commute.
// State = (canonical 24-bit wing mask, centre coordinate ct*70 + rl*2 + parity), as in p2bfs; BFS from the 6 targets
// (solved mask, code) up to depth maxd.  Good_b(c) = masks m with (m, c) within b moves.
// Checks at start-up: the label-array centre cycles used for the move dump equal e7::p2::center_move on all
// 6435 x 70 coordinates for all 36 moves (exhaustive); mode 'obtm' (23 moves) is the E007 p2bfs alphabet.
// Commands:
//   dumpmoves <out.json>               p2 centre (16 ct + 8 rl slots) and wing dest maps, parity flags, 36 + 38 moves
//   bfs <obtm|bt> <maxd> <threads> <log2cap> <outdir> <summary.json> [<trace_n> <seed> <trace.jsonl>]
#define main e007_main_unused
#include "../e007/e007.cpp"
#undef main

#include <thread>

namespace e12p2 {
using namespace e7;
using u64 = uint64_t;
using u32 = uint32_t;

// label-array transcription of e7::p2::center_move's cycle table (ct slots 0..15, rl slots 16..23)
void center_cycles(std::array<int, 24>& v, int move) {
  std::array<int, 16> ct; std::array<int, 8> rl;
  for (int i = 0; i < 16; ++i) ct[i] = v[i];
  for (int i = 0; i < 8; ++i) rl[i] = v[16 + i];
  const int key = move % 3;
  switch (move / 3) {
    case 0: p2::cyc(ct, {0, 1, 2, 3}, key); break;
    case 1: p2::cyc(rl, {0, 1, 2, 3}, key); break;
    case 2: p2::cyc(ct, {8, 9, 10, 11}, key); break;
    case 3: p2::cyc(ct, {4, 5, 6, 7}, key); break;
    case 4: p2::cyc(rl, {4, 5, 6, 7}, key); break;
    case 5: p2::cyc(ct, {12, 13, 14, 15}, key); break;
    case 6: p2::cyc(ct, {0, 1, 2, 3}, key); p2::cyc(rl, {0, 5, 4, 1}, key); p2::cyc(ct, {8, 9, 12, 13}, key); break;
    case 7: p2::cyc(rl, {0, 1, 2, 3}, key); p2::cyc(ct, {1, 15, 5, 9}, key); p2::cyc(ct, {2, 12, 6, 10}, key); break;
    case 8: p2::cyc(ct, {8, 9, 10, 11}, key); p2::cyc(rl, {0, 3, 6, 5}, key); p2::cyc(ct, {3, 2, 5, 4}, key); break;
    case 9: p2::cyc(ct, {4, 5, 6, 7}, key); p2::cyc(rl, {3, 2, 7, 6}, key); p2::cyc(ct, {11, 10, 15, 14}, key); break;
    case 10: p2::cyc(rl, {4, 5, 6, 7}, key); p2::cyc(ct, {0, 8, 4, 14}, key); p2::cyc(ct, {3, 11, 7, 13}, key); break;
    case 11: p2::cyc(ct, {12, 13, 14, 15}, key); p2::cyc(rl, {1, 4, 7, 2}, key); p2::cyc(ct, {1, 0, 7, 6}, key); break;
    default: fail("axis");
  }
  for (int i = 0; i < 16; ++i) v[i] = ct[i];
  for (int i = 0; i < 8; ++i) v[16 + i] = rl[i];
}

// exhaustive: the label version reproduces center_move on every (ct, rl) coordinate and every move
void check_transcription() {
  p2::initC();
  long bad = 0;
  for (int mv = 0; mv < 36; ++mv) {
    std::array<int, 24> lab;
    for (int i = 0; i < 24; ++i) lab[i] = i;
    center_cycles(lab, mv);  // lab[p] = source slot of the content now at p
    for (u32 cti = 0; cti < 6435; ++cti) {
      const auto ct = p2::unrank(cti, 16, 8);
      for (u32 rli = 0; rli < 35; ++rli) {
        const auto rl = p2::unrank(rli, 8, 4);
        std::vector<int> nct(16), nrl(8);
        for (int p = 0; p < 16; ++p) { const int s = lab[p]; nct[p] = s < 16 ? ct[s] : rl[s - 16]; }
        for (int p = 0; p < 8; ++p) { const int s = lab[16 + p]; nrl[p] = s < 16 ? ct[s] : rl[s - 16]; }
        // slots must stay within their block (ct <-> ct, rl <-> rl) for the stage-2 moves; others are skipped
        bool block_ok = true;
        for (int p = 0; p < 16; ++p) block_ok &= lab[p] < 16;
        if (!block_ok) continue;
        const u32 want = p2::center_move(cti * 70 + rli * 2, mv);
        const u32 got = u32(p2::rank_rel(nct, 8) * 70 + p2::rank_rel(nrl, 4) * 2 + p2::PMV[mv]);
        bad += want != got;
      }
    }
  }
  require(bad == 0, "label-array centre cycles disagree with p2::center_move");
  std::cerr << "centre-cycle transcription == p2::center_move (exhaustive, block-preserving moves) PASS\n";
}

struct P2Move { std::string name; std::vector<int> terms; };  // terms: p2 literal move indices (applied in order)

std::vector<P2Move> moveset(bool bt) {
  std::vector<P2Move> out;
  const char* fam[12] = {"U", "R", "F", "D", "L", "B", "Uw", "Rw", "Fw", "Dw", "Lw", "Bw"};
  const char* suf[3] = {"", "2", "'"};
  for (int m : p2::MOVE2) out.push_back({std::string(fam[m / 3]) + suf[m % 3], {m}});
  if (!bt) return out;
  const char* ax[3] = {"U", "R", "F"};
  const char* blk[6] = {"[1]", "[2]", "[3]", "[4]", "[12]", "[23]"};
  auto term = [](std::vector<int>& t, int family, int power) {
    power = ((power % 4) + 4) % 4;
    if (power) t.push_back(3 * family + power - 1);
  };
  for (int a = 0; a < 3; ++a)
    for (int b : {1, 2, 5})
      for (int e = 1; e <= 3; ++e) {
        if (a != 1 && e != 2) continue;  // U, F axes: half turns only
        std::vector<int> t;
        const int F = a, Fo = a + 3, W = 6 + a, Wo = 9 + a;
        if (b == 1 || b == 5) { term(t, W, e); term(t, F, -e); }
        if (b == 2 || b == 5) { term(t, Wo, -e); term(t, Fo, e); }
        out.push_back({std::string(ax[a]) + blk[b] + std::to_string(e), t});
      }
  require(out.size() == 38, "MOVE2_BT size");
  return out;
}

struct Tables {
  int nm;
  std::vector<P2Move> mv;
  std::vector<std::array<uint8_t, 24>> img;  // wing bit i -> img
  std::vector<u32> ct_tab, rl_tab;           // [6435*nm], [70*nm]
  explicit Tables(bool bt) : mv(moveset(bt)) {
    p2::initC();
    nm = int(mv.size());
    img.resize(nm);
    for (int k = 0; k < nm; ++k)
      for (int i = 0; i < 24; ++i) {
        u32 r = 1u << i;
        for (int t : mv[k].terms) r = p2::edge_move_raw(r, t);
        require(std::popcount(r) == 1, "wing image");
        img[k][i] = std::countr_zero(r);
      }
    ct_tab.resize(6435 * nm); rl_tab.resize(70 * nm);
    for (int k = 0; k < nm; ++k) {
      for (u32 c = 0; c < 6435; ++c) { u32 x = c * 70; for (int t : mv[k].terms) x = p2::center_move(x, t); ct_tab[c * nm + k] = x / 70; }
      for (u32 c = 0; c < 70; ++c) {
        u32 x = c; for (int t : mv[k].terms) x = p2::center_move(x, t);
        rl_tab[c * nm + k] = x % 70;
        // ct component must not depend on rl and vice versa (block-preserving moves)
        u32 y = 6434 * 70 + c; for (int t : mv[k].terms) y = p2::center_move(y, t);
        require(y % 70 == x % 70, "rl action depends on ct");
      }
    }
  }
  inline u64 apply(u64 s, int k) const {
    const u32 mask = u32(s >> 19), c = u32(s & ((1u << 19) - 1));
    u32 o = 0;
    for (u32 x = mask; x; x &= x - 1) o |= 1u << img[k][std::countr_zero(x)];
    o = std::min(o, o ^ FULL);
    return (u64(o) << 19) | (ct_tab[(c / 70) * nm + k] * 70 + rl_tab[(c % 70) * nm + k]);
  }
};

// lock-free open-addressing set: slot = (key + 1) | depth << 56
struct HSet {
  u64 cap, mask;
  std::unique_ptr<std::atomic<u64>[]> s;
  std::atomic<u64> n{0};
  explicit HSet(int lg) : cap(u64(1) << lg), mask(cap - 1), s(new std::atomic<u64>[cap]) {
    for (u64 i = 0; i < cap; ++i) s[i].store(0, std::memory_order_relaxed);
  }
  static u64 h(u64 x) { x += 0x9E3779B97F4A7C15ull; x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ull; x = (x ^ (x >> 27)) * 0x94D049BB133111EBull; return x ^ (x >> 31); }
  bool insert(u64 key, int d) {
    const u64 v = (key + 1) | (u64(d) << 56);
    for (u64 i = h(key) & mask;; i = (i + 1) & mask) {
      u64 cur = s[i].load(std::memory_order_relaxed);
      if (cur == 0) {
        if (s[i].compare_exchange_strong(cur, v, std::memory_order_relaxed)) { n.fetch_add(1, std::memory_order_relaxed); return true; }
      }
      if ((cur & ((u64(1) << 56) - 1)) == key + 1) return false;
    }
  }
  int depth(u64 key) const {
    for (u64 i = h(key) & mask;; i = (i + 1) & mask) {
      const u64 cur = s[i].load(std::memory_order_relaxed);
      if (cur == 0) return -1;
      if ((cur & ((u64(1) << 56) - 1)) == key + 1) return int(cur >> 56);
    }
  }
};

int run_bfs(int argc, char** argv) {
  const bool bt = std::string(argv[2]) == "bt";
  const int maxd = std::stoi(argv[3]);
  const unsigned th = std::stoi(argv[4]);
  const int lg = std::stoi(argv[5]);
  const std::string outdir = argv[6];
  check_transcription();
  Tables T(bt);
  HSet H(lg);
  const u32 solved = std::min(0xFFF000u, 0xFFF000u ^ FULL);
  std::vector<u64> fr;
  for (int c : kCodes) { const u64 s = (u64(solved) << 19) | c; H.insert(s, 0); fr.push_back(s); }
  std::vector<u64> layer = {fr.size()};
  for (int d = 1; d <= maxd; ++d) {
    std::vector<std::vector<u64>> parts(th);
    std::vector<std::thread> ws;
    for (unsigned t = 0; t < th; ++t)
      ws.emplace_back([&, t] {
        for (size_t i = fr.size() * t / th; i < fr.size() * (t + 1) / th; ++i)
          for (int k = 0; k < T.nm; ++k) { const u64 c = T.apply(fr[i], k); if (H.insert(c, d)) parts[t].push_back(c); }
      });
    for (auto& w : ws) w.join();
    fr.clear();
    for (auto& p : parts) { fr.insert(fr.end(), p.begin(), p.end()); std::vector<u64>().swap(p); }
    layer.push_back(fr.size());
    std::cerr << "p2bt depth " << d << " new " << fr.size() << " seen " << H.n.load() << " load " << double(H.n.load()) / H.cap << "\n";
    require(double(H.n.load()) / H.cap < 0.8, "hash table load > 0.8: rerun with larger log2cap (UNKNOWN)");
  }
  std::vector<u64>().swap(fr);
  // Good tables
  std::vector<std::array<std::vector<u32>, 6>> good(maxd + 1);
  std::map<u32, int> code_index_of;
  for (int i = 0; i < 6; ++i) code_index_of[kCodes[i]] = i;
  for (u64 i = 0; i < H.cap; ++i) {
    const u64 v = H.s[i].load(std::memory_order_relaxed);
    if (!v) continue;
    const u64 key = (v & ((u64(1) << 56) - 1)) - 1;
    const int d = int(v >> 56);
    const u32 c = key & ((1u << 19) - 1);
    auto it = code_index_of.find(c);
    if (it == code_index_of.end()) continue;
    for (int b = d; b <= maxd; ++b) good[b][it->second].push_back(u32(key >> 19));
  }
  std::ostringstream js;
  js << "{\"tool\":\"p2bfs_bt\",\"alphabet\":\"" << (bt ? "MOVE2_BT" : "MOVE2") << "\",\"moves\":" << T.nm << ",\"move_names\":[";
  for (int k = 0; k < T.nm; ++k) js << (k ? "," : "") << "\"" << T.mv[k].name << "\"";
  js << "],\"maxd\":" << maxd << ",\"states_seen\":" << H.n.load() << ",\"layers\":[";
  for (size_t d = 0; d < layer.size(); ++d) js << (d ? "," : "") << layer[d];
  js << "],\"good\":{";
  for (int b = 0; b <= maxd; ++b) {
    std::string dir = outdir + "/d" + std::to_string(b);
    std::filesystem::create_directories(dir);
    js << (b ? "," : "") << "\"" << b << "\":{";
    for (int ci = 0; ci < 6; ++ci) {
      auto& v = good[b][ci];
      std::sort(v.begin(), v.end());
      v.erase(std::unique(v.begin(), v.end()), v.end());
      std::ofstream f(dir + "/good_masks_code" + std::to_string(kCodes[ci]) + ".txt");
      f << "# canonical 24-bit masks, hexadecimal, one per line (E012 p2bfs_bt " << (bt ? "MOVE2_BT" : "MOVE2") << ", depth <= " << b << ")\n";
      char buf[16];
      for (u32 m : v) { std::snprintf(buf, sizeof buf, "%06x\n", m); f << buf; }
      js << (ci ? "," : "") << "\"" << kCodes[ci] << "\":" << v.size();
    }
    js << "}";
  }
  js << "}";
  if (argc >= 11) {  // trace words for random code states at the maximal depth
    const int n = std::stoi(argv[8]);
    std::mt19937_64 rng(std::stoull(argv[9]));
    std::vector<std::pair<u32, int>> pool;
    for (int ci = 0; ci < 6; ++ci) {
      std::vector<u32> exact;
      const auto& hi = good[maxd][ci];
      const auto& lo = good[maxd - 1][ci];
      std::set_difference(hi.begin(), hi.end(), lo.begin(), lo.end(), std::back_inserter(exact));
      for (u32 m : exact) pool.push_back({m, kCodes[ci]});
    }
    std::shuffle(pool.begin(), pool.end(), rng);
    if (int(pool.size()) > n) pool.resize(n);
    std::ofstream o(argv[10]);
    for (auto [m, code] : pool) {
      u64 s = (u64(m) << 19) | u32(code);
      const u64 s0 = s;
      int d = H.depth(s);
      require(d == maxd, "trace depth");
      std::vector<int> w;
      while (d > 0) {
        int pick = -1;
        for (int k = 0; k < T.nm && pick < 0; ++k) if (H.depth(T.apply(s, k)) == d - 1) pick = k;
        require(pick >= 0, "no descending p2 move");
        s = T.apply(s, pick); w.push_back(pick); --d;
      }
      auto emit = [&](u64 x) {
        const u32 c = x & ((1u << 19) - 1);
        const auto ct = p2::unrank(c / 70, 16, 8), rl = p2::unrank((c % 70) >> 1, 8, 4);
        u32 ctm = 0, rlm = 0;
        for (int i = 0; i < 16; ++i) ctm |= u32(ct[i]) << i;
        for (int i = 0; i < 8; ++i) rlm |= u32(rl[i]) << i;
        o << "{\"mask\":" << (x >> 19) << ",\"centre\":" << c << ",\"ct_set\":" << ctm << ",\"rl_set\":" << rlm << ",\"parity\":" << (c & 1) << "}";
      };
      o << "{\"start\":"; emit(s0); o << ",\"word\":[";
      for (size_t i = 0; i < w.size(); ++i) o << (i ? "," : "") << "\"" << T.mv[w[i]].name << "\"";
      o << "],\"end\":"; emit(s); o << "}\n";
    }
    js << ",\"traced\":" << pool.size();
  }
  js << "}";
  std::ofstream(argv[7]) << js.str() << "\n";
  std::cout << js.str() << "\n";
  return 0;
}

// ---------------------------------------------------------------- parallel PC search (sharded copy of e7::pc_search)
// Identical search to e7::pc_search (same starts, pruning and leaf test); the ballot-set loop is distributed over threads
// with a shared counter.  status: 0 UNSAT (all starts exhausted, no limit hit), 1 SAT, 2 UNKNOWN (node limit).
PCResult pc_parallel(const Union& U, int par, uint64_t node_limit_per_thread, unsigned th, bool stop_first) {
  const auto& BS = ballot_sets();
  std::atomic<size_t> next{0};
  std::atomic<bool> stop{false};
  std::vector<PCResult> rs(th);
  auto worker = [&](unsigned t) {
    PCResult& r = rs[t];
    auto unc = [&](uint32_t h) { return !U.test(h); };
    uint32_t h0 = 0;
    int cs = 0;
    bool abort = false;
    int mate[24];
    std::function<void(uint32_t*, uint32_t, uint32_t, std::vector<uint32_t>&)> dfs =
        [&](uint32_t* dom, uint32_t unassigned, uint32_t used, std::vector<uint32_t>& em) {
          if (abort) return;
          if (++r.nodes > node_limit_per_thread) { abort = true; return; }
          if ((r.nodes & 0xFFFF) == 0 && stop.load(std::memory_order_relaxed)) { abort = true; return; }
          if (!unassigned) {
            P24 P{};
            for (int v = 0; v < 24; ++v) P[v] = mate[v];
            if ((crossing_parity(P) ^ cs) != par) return;
            uint32_t h = h0;
            int pc = 0;
            for (uint32_t g = 1; g < 4096; ++g) {
              h ^= em[std::countr_zero(g)];
              pc ^= 1;
              if (pc == 0 && !unc(h)) return;
            }
            ++r.solutions;
            if (r.wit.size() < 4) r.wit.push_back(P);
            if (stop_first) { stop.store(true); abort = true; }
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
            if (abort) return;
          }
        };
    for (size_t idx; !abort && (idx = next.fetch_add(1)) < BS.size();) {
      const uint32_t S = BS[idx];
      const uint32_t T = FULL ^ S;
      for (cs = 0; cs < 2 && !abort; ++cs) {
        for (int b0 = (cs == 0 ? 0 : 1); b0 < 24 && !abort; ++b0) {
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
            if (dead) { ++r.starts; continue; }
          }
          ++r.starts;
          dfs(dom, unassigned, used, em);
          if (cs == 0) break;
        }
      }
    }
    r.status = abort ? 2 : 0;
  };
  std::vector<std::thread> ws;
  for (unsigned t = 1; t < th; ++t) ws.emplace_back(worker, t);
  worker(0);
  for (auto& w : ws) w.join();
  PCResult R;
  bool any_abort = false;
  for (auto& r : rs) {
    R.nodes += r.nodes; R.starts += r.starts; R.solutions += r.solutions;
    for (auto& P : r.wit) if (R.wit.size() < 4) R.wit.push_back(P);
    any_abort |= r.status == 2;
  }
  R.status = R.solutions ? 1 : (any_abort || next.load() < BS.size() ? 2 : 0);
  for (const P24& P : R.wit)
    for (uint32_t h : legal_cuts(P, par)) require(!U.test(h), "PC witness has a covered legal cut");
  return R;
}

// pc <maskdir> <codes: csv list, intersection if >1> <par> <threads> <node_limit_per_thread> <out.json>
// pcval: validation of pc_parallel against e7::pc_search and planted instances
int run_pc(int argc, char** argv) {
  const std::string dir = argv[2];
  std::vector<int> codes;
  { std::stringstream ss(argv[3]); std::string x; while (std::getline(ss, x, ',')) codes.push_back(std::stoi(x)); }
  const int par = std::stoi(argv[4]);
  const unsigned th = std::stoi(argv[5]);
  const uint64_t lim = std::stoull(argv[6]);
  std::vector<uint32_t> fam = load_masks(dir + "/good_masks_code" + std::to_string(codes[0]) + ".txt");
  for (size_t i = 1; i < codes.size(); ++i) {
    auto o = load_masks(dir + "/good_masks_code" + std::to_string(codes[i]) + ".txt");
    std::vector<uint32_t> r;
    std::set_intersection(fam.begin(), fam.end(), o.begin(), o.end(), std::back_inserter(r));
    fam.swap(r);
  }
  Union U;
  for (uint32_t g : fam) U.set(g);
  const uint64_t res = residual_count(U);
  const auto t0 = std::chrono::steady_clock::now();
  PCResult r = pc_parallel(U, par, lim, th, true);
  const double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  std::ostringstream js;
  js << "{\"tool\":\"p2bfs_bt pc\",\"maskdir\":\"" << dir << "\",\"codes\":\"" << argv[3] << "\",\"family_size\":" << fam.size()
     << ",\"parity\":" << par << ",\"residual\":" << res << ",\"threads\":" << th << ",\"node_limit_per_thread\":" << lim
     << ",\"wall_s\":" << s << ",\"result\":" << pc_json(r) << "}";
  std::ofstream(argv[7]) << js.str() << "\n";
  std::cout << js.str() << "\n";
  return 0;
}
int run_pcval(int argc, char** argv) {
  // (1) agreement with e7::pc_search on given dirs/codes; (2) planted: uncover a random pairing in a BT family -> SAT
  const std::string dir = argv[2];
  int fails = 0;
  for (int c : kCodes) {
    Union U;
    for (uint32_t g : load_masks(dir + "/good_masks_code" + std::to_string(c) + ".txt")) U.set(g);
    for (int par = 0; par < 2; ++par) {
      PCResult a = pc_search(U, par, 400000000ull, 1);
      PCResult b = pc_parallel(U, par, 400000000ull, 4, true);
      const bool ok = a.status == b.status && a.status != 2;
      fails += !ok;
      std::cout << "PCVAL dir " << dir << " code " << c << " par " << par << " e007 " << pc_name(a.status) << " parallel "
                << pc_name(b.status) << (ok ? " AGREE" : " DISAGREE_OR_UNKNOWN") << "\n";
    }
  }
  {  // full cover -> UNSAT; full cover minus one planted pairing -> exactly that solution, found once
    std::mt19937_64 rng(77);
    for (int par = 0; par < 2; ++par) {
      Union F; fill_all(F);
      PCResult u = pc_parallel(F, par, 1ull << 40, 10, false);
      const P24 P = random_matching(rng);
      Union G; fill_all(G); uncover(G, P, par);
      PCResult g = pc_parallel(G, par, 1ull << 40, 10, false);
      const bool ok = u.status == 0 && g.status == 1 && g.solutions == 1 && g.wit.size() == 1 && g.wit[0] == P;
      fails += !ok;
      std::cout << "PCVAL full_cover par " << par << " " << pc_name(u.status) << " | planted_once " << pc_name(g.status)
                << " solutions " << g.solutions << (ok ? " PASS" : " FAIL") << "\n";
    }
  }
  if (argc > 3) {
    const std::string bdir = argv[3];
    std::mt19937_64 rng(20261212);
    for (int trial = 0; trial < 3; ++trial) {
      const int c = kCodes[trial % 6], par = 0;
      Union U;
      for (uint32_t g : load_masks(bdir + "/good_masks_code" + std::to_string(c) + ".txt")) U.set(g);
      const P24 P = random_matching(rng);
      uncover(U, P, par);
      PCResult b = pc_parallel(U, par, 40000000000ull, 10, true);  // stop at the first uncovered pairing
      bool found = false;
      for (auto& w : b.wit) found |= w == P;
      const bool ok = b.status == 1;
      fails += !ok;
      std::cout << "PCVAL planted code " << c << " status " << pc_name(b.status) << " solutions " << b.solutions
                << " nodes " << b.nodes << " planted_in_first_witnesses " << (found ? "yes" : "no") << (ok ? " PASS" : " FAIL") << "\n";
    }
  }
  std::cout << (fails ? "PCVAL FAIL" : "PCVAL PASS") << "\n";
  return fails ? 1 : 0;
}

void dumpmoves(const std::string& out) {
  check_transcription();
  std::ofstream f(out);
  f << "{";
  for (int pass = 0; pass < 2; ++pass) {
    std::vector<P2Move> mv;
    if (pass == 0) {
      const char* fam[12] = {"U", "R", "F", "D", "L", "B", "Uw", "Rw", "Fw", "Dw", "Lw", "Bw"};
      const char* suf[3] = {"", "2", "'"};
      for (int m = 0; m < 36; ++m) mv.push_back({std::string(fam[m / 3]) + suf[m % 3], {m}});
    } else mv = moveset(true);
    f << (pass ? ",\"move2_bt\":[" : "\"obtm36\":[");
    for (size_t k = 0; k < mv.size(); ++k) {
      std::array<int, 24> lab;
      for (int i = 0; i < 24; ++i) lab[i] = i;
      int par = 0;
      for (int t : mv[k].terms) { center_cycles(lab, t); par ^= p2::PMV[t]; }
      std::array<int, 24> cd, wd;
      for (int p = 0; p < 24; ++p) cd[lab[p]] = p;  // content of slot lab[p] moves to p
      for (int i = 0; i < 24; ++i) { u32 r = 1u << i; for (int t : mv[k].terms) r = p2::edge_move_raw(r, t); wd[i] = std::countr_zero(r); }
      f << (k ? "," : "") << "{\"name\":\"" << mv[k].name << "\",\"pmv_parity\":" << par << ",\"centre_dest\":[";
      for (int p = 0; p < 24; ++p) f << (p ? "," : "") << cd[p];
      f << "],\"wing_dest\":[";
      for (int p = 0; p < 24; ++p) f << (p ? "," : "") << wd[p];
      f << "]}";
    }
    f << "]";
  }
  f << "}\n";
}
// ---------------------------------------------------------------- E014 addition: thin 1-step Good_7^BT extractor
// good7 <threads> <log2cap> <outdir> <summary.json>: the run_bfs loop to depth 6, then for every visited state (M', c')
// whose centre c' is one move k away from a target code c, the mask of T.apply((M', c'), k^-1) is added to Good_7(c)
// (plus Good_6(c)).  Written to <outdir>/d7 for a bit-for-bit comparison with build/e014/indep_p2_bt.
int run_good7(int argc, char** argv) {
  {
    require(argc == 6, "good7 <threads> <log2cap> <outdir> <summary.json>");
    const unsigned th = std::stoi(argv[2]);
    const int lg = std::stoi(argv[3]);
    const std::string outdir = argv[4];
    check_transcription();
    Tables T(true);
    HSet H(lg);
    const u32 solved = std::min(0xFFF000u, 0xFFF000u ^ FULL);
    std::vector<u64> fr;
    for (int c : kCodes) { const u64 s = (u64(solved) << 19) | c; H.insert(s, 0); fr.push_back(s); }
    for (int d = 1; d <= 6; ++d) {  // the run_bfs loop
      std::vector<std::vector<u64>> parts(th);
      std::vector<std::thread> ws;
      for (unsigned t = 0; t < th; ++t)
        ws.emplace_back([&, t] {
          for (size_t i = fr.size() * t / th; i < fr.size() * (t + 1) / th; ++i)
            for (int k = 0; k < T.nm; ++k) { const u64 c = T.apply(fr[i], k); if (H.insert(c, d)) parts[t].push_back(c); }
        });
      for (auto& w : ws) w.join();
      fr.clear();
      for (auto& p : parts) fr.insert(fr.end(), p.begin(), p.end());
      require(double(H.n.load()) / H.cap < 0.8, "hash load");
    }
    std::vector<u64>().swap(fr);
    // inverse move indices, by action on sample states
    std::vector<int> inv(T.nm, -1);
    std::mt19937_64 rng(14);
    for (int k = 0; k < T.nm; ++k)
      for (int k2 = 0; k2 < T.nm && inv[k] < 0; ++k2) {
        bool ok = true;
        for (int r = 0; r < 64 && ok; ++r) {
          const u64 s = (u64(rng() & 0x7FFFFF) << 19) | (rng() % (6435 * 70));
          ok = T.apply(T.apply(s, k), k2) == s;
        }
        if (ok) inv[k] = k2;
      }
    for (int k = 0; k < T.nm; ++k) require(inv[k] >= 0, "no inverse move");
    // Pre1 centres
    std::map<u32, std::vector<std::pair<int, int>>> pre1;
    for (int ci = 0; ci < 6; ++ci)
      for (int k = 0; k < T.nm; ++k) pre1[u32(T.apply(u64(kCodes[ci]), k) & ((1u << 19) - 1))].push_back({ci, k});
    std::vector<std::vector<uint8_t>> g7(6, std::vector<uint8_t>(1u << 24, 0));
    for (u64 i = 0; i < H.cap; ++i) {
      const u64 v = H.s[i].load(std::memory_order_relaxed);
      if (!v) continue;
      const u64 key = (v & ((u64(1) << 56) - 1)) - 1;
      const u32 c = key & ((1u << 19) - 1);
      for (int ci = 0; ci < 6; ++ci) if (u32(kCodes[ci]) == c) g7[ci][key >> 19] = 1;  // Good_6 part
      auto it = pre1.find(c);
      if (it == pre1.end()) continue;
      for (auto [ci, k] : it->second) {
        const u64 back = T.apply(key, inv[k]);
        require((back & ((1u << 19) - 1)) == u32(kCodes[ci]), "pull-back centre");
        g7[ci][back >> 19] = 1;
      }
    }
    std::filesystem::create_directories(outdir + "/d7");
    std::ostringstream js;
    js << "{\"tool\":\"p2bfs_bt good7\",\"states_seen\":" << H.n.load() << ",\"pre1_centres\":" << pre1.size() << ",\"good7\":{";
    for (int ci = 0; ci < 6; ++ci) {
      std::ofstream f(outdir + "/d7/good_masks_code" + std::to_string(kCodes[ci]) + ".txt");
      f << "# canonical 24-bit masks, hexadecimal, one per line (E014 p2bfs_bt good7 MOVE2_BT, depth <= 7)\n";
      u64 n = 0;
      char buf[16];
      for (u32 m = 0; m < (1u << 24); ++m) if (g7[ci][m]) { std::snprintf(buf, sizeof buf, "%06x\n", m); f << buf; ++n; }
      js << (ci ? "," : "") << "\"" << kCodes[ci] << "\":" << n;
    }
    js << "}}";
    std::ofstream(argv[5]) << js.str() << "\n";
    std::cout << js.str() << "\n";
    return 0;
  }
}
}  // namespace e12p2

int main(int argc, char** argv) {
  std::cout << std::unitbuf;
  try {
    require(argc >= 2, "usage: p2bfs_bt dumpmoves|bfs ...");
    const std::string cmd = argv[1];
    if (cmd == "dumpmoves") { e12p2::dumpmoves(argv[2]); return 0; }
    if (cmd == "pc") { require(argc == 8, "pc <maskdir> <codes> <par> <threads> <limit/thread> <out.json>"); return e12p2::run_pc(argc, argv); }
    if (cmd == "pcval") return e12p2::run_pcval(argc, argv);
    if (cmd == "good7") return e12p2::run_good7(argc, argv);
    if (cmd == "bfs") { require(argc == 8 || argc == 11, "bfs <obtm|bt> <maxd> <threads> <log2cap> <outdir> <summary.json> [n seed out]"); return e12p2::run_bfs(argc, argv); }
    fail("unknown command");
  } catch (const std::exception& e) {
    std::cerr << "ERROR " << e.what() << "\n";
    return 1;
  }
}
