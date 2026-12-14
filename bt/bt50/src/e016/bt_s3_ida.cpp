// E016-B: standalone H3_BT stage-3 solver and bitset lookup.
//   bt_s3_ida solve  <geomdir> <tabdir> <ball_radius> <threads> <maxdepth> <in.tsv> <out.tsv> <stats.json>
//   bt_s3_ida lookup <geomdir> <tabdir> <workdir> <f13> <f14> <in.tsv> <out.tsv>
// in.tsv: "id p0 .. p11 c" (raw state: Edge3 permutation in geom EDGES order, Center3 index).
// solve: exact IDA* over raw states with the 29 fixed-frame H3_BT moves.  Heuristic max(exact Edge3_BT distance, exact
// Center3_BT distance), both computed here by their own raw BFS (the Edge3 table is cross-checked against the class
// distances of build_s3_tables).  Perimeter: an exact raw backward ball of radius B built here (sorted keys per depth);
// a node with depth budget <= B is decided by ball lookup.  Same-axis runs are canonical (strictly increasing move index),
// which keeps every shortest word.  No node caps: every bound below the reported depth is exhausted.
// Output: "id depth nodes m1 m2 ..." with moves as indices into the geom move list (fixed frame).
// lookup: raw state -> cell -> label 15 (bit in U.bin, i.e. unvisited after layer 14), 14 (f14), 13 (f13), 12 (none:
// depth <= 12).
#include <fcntl.h>
#include <unistd.h>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <map>
#include <thread>

#include "s3bt.hpp"

using namespace s3bt;
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
static Geom G;
static int AX[NM];

struct Target { std::string id; P12 p; int c; };
static std::vector<Target> read_targets(const std::string& f) {
  std::vector<Target> v; FILE* fp = fopen(f.c_str(), "r"); char id[256];
  if (!fp) throw std::runtime_error("open " + f);
  while (fscanf(fp, "%255s", id) == 1) {
    Target t; t.id = id; int x;
    for (int i = 0; i < 12; i++) { if (fscanf(fp, "%d", &x) != 1) throw std::runtime_error("parse"); t.p[i] = (uint8_t)x; }
    if (fscanf(fp, "%d", &t.c) != 1) throw std::runtime_error("parse c");
    v.push_back(t);
  }
  fclose(fp); return v;
}

static std::vector<uint8_t> ED;  // raw Edge3_BT distance [NRAW]
static std::vector<uint8_t> CD;  // Center3_BT distance [NC]
static std::vector<std::vector<uint64_t>> BALL;  // sorted raw keys (eidx * NC + c) per depth 0..B
static int B;
static inline uint64_t key(const P12& p, int c) { return (uint64_t)eidx(p) * NC + c; }
static int ball_depth(uint64_t k, int maxd) {
  for (int d = 0; d <= maxd && d < (int)BALL.size(); d++) if (std::binary_search(BALL[d].begin(), BALL[d].end(), k)) return d;
  return -1;
}

static void build_edge_dist(int T) {
  ED.assign(NRAW, 255);
  ED[eidx(P12{0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11})] = 0;
  for (int d = 0;; d++) {
    std::atomic<long> n{0};
    std::vector<std::thread> th;
    for (int t = 0; t < T; t++) th.emplace_back([&, t] {
      long k = 0;
      for (uint32_t i = t; i < NRAW; i += T) if (ED[i] == d) {
        P12 p = eperm(i);
        for (int m = 0; m < NM; m++) { uint32_t j = eidx(G.move(p, m)); if (ED[j] == 255) { __atomic_store_n(&ED[j], (uint8_t)(d + 1), __ATOMIC_RELAXED); k++; } }
      }
      n += k;
    });
    for (auto& x : th) x.join();
    if (!n) break;
  }
}
static void build_center_dist() {
  CD.assign(NC, 255); CD[0] = 0;
  for (int d = 0;; d++) {
    bool any = false;
    for (int c = 0; c < NC; c++) if (CD[c] == d) for (int m = 0; m < NM; m++) if (CD[G.cm(m, c)] == 255) { CD[G.cm(m, c)] = (uint8_t)(d + 1); any = true; }
    if (!any) break;
  }
}
static void build_ball(int T) {
  BALL.clear(); BALL.push_back({0});
  for (int d = 0; d < B; d++) {
    const auto& cur = BALL[d];
    std::vector<std::vector<uint64_t>> part(T);
    std::vector<std::thread> th;
    for (int t = 0; t < T; t++) th.emplace_back([&, t] {
      auto& o = part[t];
      for (size_t i = cur.size() * t / T; i < cur.size() * (t + 1) / T; i++) {
        uint64_t k = cur[i]; P12 p = eperm((uint32_t)(k / NC)); int c = (int)(k % NC);
        for (int m = 0; m < NM; m++) o.push_back(key(G.move(p, m), G.cm(m, c)));
      }
      std::sort(o.begin(), o.end()); o.erase(std::unique(o.begin(), o.end()), o.end());
    });
    for (auto& x : th) x.join();
    std::vector<uint64_t> all;
    for (auto& v : part) { all.insert(all.end(), v.begin(), v.end()); std::vector<uint64_t>().swap(v); }
    std::sort(all.begin(), all.end()); all.erase(std::unique(all.begin(), all.end()), all.end());
    std::vector<uint64_t> nx; nx.reserve(all.size());
    for (uint64_t k : all) {
      bool seen = std::binary_search(BALL[d].begin(), BALL[d].end(), k) || (d && std::binary_search(BALL[d - 1].begin(), BALL[d - 1].end(), k));
      if (!seen) nx.push_back(k);
    }
    BALL.push_back(std::move(nx));
    fprintf(stderr, "ball depth %d: %zu raw\n", d + 1, BALL.back().size());
  }
}

struct Search {
  long nodes = 0; std::vector<int> path;
  bool dfs(const P12& p, int c, int left, int last) {
    nodes++;
    if (left <= B) {
      int bd = ball_depth(key(p, c), left);
      if (bd < 0) return false;
      // reconstruct the tail inside the ball
      P12 q = p; int cc = c;
      for (int k = bd; k > 0; k--) {
        bool f = false;
        for (int m = 0; m < NM && !f; m++) {
          P12 q2 = G.move(q, m); int c2 = G.cm(m, cc);
          if (std::binary_search(BALL[k - 1].begin(), BALL[k - 1].end(), key(q2, c2))) { path.push_back(m); q = q2; cc = c2; f = true; }
        }
        if (!f) throw std::runtime_error("ball descent");
      }
      return true;
    }
    int h = std::max(ED[eidx(p)], CD[c]);
    if (h > left) return false;
    for (int m = 0; m < NM; m++) {
      if (last >= 0 && AX[m] == AX[last] && m <= last) continue;
      path.push_back(m);
      if (dfs(G.move(p, m), G.cm(m, c), left - 1, m)) return true;
      path.pop_back();
    }
    return false;
  }
};

static int axis_of(int m) {  // 0: R/L (x), 1: U/D (y), 2: F/B (z)
  static const int a[NM] = {1, 1, 1, 2, 2, 2, 1, 1, 1, 2, 2, 2, 0, 0, 1, 0, 2, 1, 0, 2, 1, 1, 2, 2, 0, 0, 1, 2, 0};
  return a[m];
}

int main(int argc, char** argv) {
  if (argc < 2) return 2;
  std::string mode = argv[1];
  if (mode == "solve" && argc == 10) {
    std::string gdir = argv[2], tdir = argv[3]; B = atoi(argv[4]); int T = atoi(argv[5]), maxd = atoi(argv[6]);
    double t0 = now();
    G.load(gdir);
    for (int m = 0; m < NM; m++) AX[m] = axis_of(m);
    // axis table check against the geom permutations: same-axis moves commute, different-axis generators do not all commute
    long ax_bad = 0;
    for (int a = 0; a < NM; a++) for (int b = 0; b < NM; b++) if (AX[a] == AX[b]) {
      bool comm = true; for (int j = 0; j < 96; j++) comm &= G.move_perm[a][G.move_perm[b][j]] == G.move_perm[b][G.move_perm[a][j]];
      ax_bad += !comm;
    }
    build_edge_dist(T);
    double t_ed = now() - t0;
    // cross-check with the class-level distances of build_s3_tables
    std::vector<uint32_t> cls(NRAW); std::vector<uint8_t> edc;
    { Cls K; K.load(tdir, false); edc.resize(K.ncls); Geom::read_bin(tdir + "/edist.u8", edc.data(), edc.size()); }
    Geom::read_bin(tdir + "/cls.u32", cls.data(), (size_t)NRAW * 4);
    long ed_bad = 0; long eh[32] = {};
    for (uint32_t i = 0; i < NRAW; i++) { ed_bad += ED[i] != edc[cls[i]]; eh[ED[i] < 32 ? ED[i] : 31]++; }
    std::vector<uint32_t>().swap(cls);
    build_center_dist();
    build_ball(T);
    double t_build = now() - t0;
    auto tg = read_targets(argv[7]);
    std::vector<int> depth(tg.size(), -1); std::vector<long> nodes(tg.size(), 0); std::vector<std::vector<int>> words(tg.size());
    std::atomic<size_t> next{0};
    std::vector<std::thread> th;
    for (int t = 0; t < T; t++) th.emplace_back([&] {
      for (size_t i; (i = next++) < tg.size();) {
        Search S; int h0 = std::max(ED[eidx(tg[i].p)], CD[tg[i].c]);
        for (int L = h0; L <= maxd; L++) { S.path.clear(); if (S.dfs(tg[i].p, tg[i].c, L, -1)) { depth[i] = L; break; } }
        nodes[i] = S.nodes; words[i] = S.path;
      }
    });
    for (auto& x : th) x.join();
    FILE* f = fopen(argv[8], "w");
    long solved = 0, len_ok = 0;
    for (size_t i = 0; i < tg.size(); i++) {
      fprintf(f, "%s %d %ld", tg[i].id.c_str(), depth[i], nodes[i]);
      for (int m : words[i]) fprintf(f, " %d", m);
      fprintf(f, "\n");
      solved += depth[i] >= 0; len_ok += depth[i] >= 0 && (int)words[i].size() == depth[i];
    }
    fclose(f);
    FILE* js = fopen(argv[9], "w");
    fprintf(js, "{\"targets\": %zu, \"solved\": %ld, \"word_length_equals_depth\": %ld, \"ball_radius\": %d, \"maxdepth\": %d,\n"
                " \"same_axis_commutation_violations\": %ld, \"edge3_raw_table_vs_class_table_mismatches\": %ld,\n \"edge3_bt_raw_depth_hist\": [",
            tg.size(), solved, len_ok, B, maxd, ax_bad, ed_bad);
    int last = 31; while (last > 0 && !eh[last]) last--;
    for (int d = 0; d <= last; d++) fprintf(js, "%s%ld", d ? ", " : "", eh[d]);
    fprintf(js, "],\n \"ball_raw_per_depth\": [");
    for (size_t d = 0; d < BALL.size(); d++) fprintf(js, "%s%zu", d ? ", " : "", BALL[d].size());
    fprintf(js, "],\n \"seconds\": {\"edge_table\": %.1f, \"tables_and_ball\": %.1f, \"total\": %.1f}}\n", t_ed, t_build, now() - t0);
    fclose(js);
    return (solved == (long)tg.size() && len_ok == solved && ed_bad == 0 && ax_bad == 0) ? 0 : 1;
  }
  if (mode == "lookup" && argc == 9) {
    std::string gdir = argv[2], tdir = argv[3], wdir = argv[4];
    G.load(gdir);
    std::vector<uint32_t> cls(NRAW); std::vector<uint8_t> csym(NRAW);
    Geom::read_bin(tdir + "/cls.u32", cls.data(), (size_t)NRAW * 4);
    Geom::read_bin(tdir + "/csym.u8", csym.data(), NRAW);
    int fu = open((wdir + "/U.bin").c_str(), O_RDONLY), f13 = open((wdir + "/" + argv[5]).c_str(), O_RDONLY),
        f14 = open((wdir + "/" + argv[6]).c_str(), O_RDONLY);
    if (fu < 0 || f13 < 0 || f14 < 0) { perror("open"); return 3; }
    auto bit = [&](int fd, uint32_t e, int c) {
      uint64_t w; if (pread(fd, &w, 8, (off_t)e * SW * 8 + (c >> 6) * 8) != 8) { perror("pread"); exit(3); }
      return (int)((w >> (c & 63)) & 1);
    };
    auto tg = read_targets(argv[7]);
    FILE* f = fopen(argv[8], "w");
    for (auto& t : tg) {
      uint32_t i = eidx(t.p); uint32_t e = cls[i]; int s = csym[i];
      int c = G.cs(G.sym_inv[s], t.c);
      int lab = bit(fu, e, c) ? 15 : bit(f14, e, c) ? 14 : bit(f13, e, c) ? 13 : 12;
      fprintf(f, "%s %u %d %d\n", t.id.c_str(), e, c, lab);
    }
    fclose(f);
    return 0;
  }
  fprintf(stderr, "usage: bt_s3_ida solve <geomdir> <tabdir> <B> <threads> <maxdepth> <in.tsv> <out.tsv> <stats.json>\n"
                  "       bt_s3_ida lookup <geomdir> <tabdir> <workdir> <f13> <f14> <in.tsv> <out.tsv>\n");
  return 2;
}
