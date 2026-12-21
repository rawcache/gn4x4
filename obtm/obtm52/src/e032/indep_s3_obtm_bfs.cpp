// E032-B independent exhaustive BFS of the 4x4x4 OBTM stage-3 coordinate space (H3_OBTM, 20 moves), every layer.
//
// Mirror of src/e017/indep_s3_bt_bfs.cpp (the E017-C zero-shared-code BT stage-3 BFS), which was written from the
// coordinate specification only (no code from src/e010, e012, e013, e016).  This file keeps that code; the changes are
// the move set (table moves 0..19 of the E017 tables = U U2 U' F F2 F' D D2 D' B B2 B' R2 L2 Uw2 Rw2 Fw2 Dw2 Lw2 Bw2,
// the OBTM H3 set of E019; closure of 0..19 under inverses and the 16 symmetries is checked at start-up), the expected
// layer counts (17 layers 0..16: Chen 2015 cells / Rokicki 2015 raw states as exported by scripts/e019_published.py
// into artifacts/E019/published_counts.txt, the reference E019 was checked against), the terminal layer (depth 16 =
// every cell still unvisited after depth 15; each must have a neighbour in depth 15, checked by the same independent
// descent checker as every other disk layer), the shard count (--shards, to bound RSS) and a dump of the depth-16 cells
// (E017 cell ids r * 29400 + c, sorted) for the B16 set-equality check against artifacts/E019/obtm_b16_cells.bin
// (src/e032/b16_xmap.cpp).  It shares no code with src/e016 or src/e019.  Tables: scripts/e017_s3_coord.py
// (cube3d-derived, physically verified) = artifacts/E017/s3coord.
//
//   raw state   (psi, c): psi an even permutation of the 12 edges (psi = lw^-1 o hw), c in Center3 (29,400 values)
//   move m      (psi, c) -> (A_m o psi o B_m, mv[m][c])
//   symmetry S  T_S(psi) = mu_S o psi^(+-1) o mu_S^-1, T_S(c) = sy[S][c]   (right action: T_{S1 S2} = T_S2 o T_S1)
//   class       orbit of psi under the 16 symmetries; rep = minimum rank; cls_of[rank] = class | S<<24, T_S(rep)=psi
//   cell        (class, c), standing for the raw state (rep, c); raw weight 16/|Stab(rep)|
//   cell move   (r, c)*m = (r', T_{S^-1}(mv[m][c])) with nb[r][m] = (r', S); targets closed under Stab(r')
//
// Layout and passes as in E017: depths 0..disk_from-1 as sorted uint64 cell lists in RAM; deeper layers in three
// row bitsets on disk (U = unvisited, X/Y = ping-pong frontiers), one row per class (460 words, 3,680 bytes), split into
// --shards shards of 512-row-aligned class ranges, uncached I/O on macOS, "for target shard t: for source shard s" passes.
//
// Usage:  indep_s3_obtm_bfs --tables DIR --out JSON [--workdir DIR] [--threads N] [--max-depth D(16)] [--shards K]
//                           [--disk-from D0] [--pull-from P] [--b16-out FILE] [--window W] [--keep-files] ...
#include <algorithm>
#include <array>
#include <atomic>
#include <cerrno>
#include <chrono>
#include <cinttypes>
#include <cstdarg>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fcntl.h>
#include <fstream>
#include <functional>
#include <map>
#include <memory>
#include <mutex>
#include <set>
#include <sstream>
#include <string>
#include <sys/resource.h>
#include <sys/stat.h>
#include <thread>
#include <unistd.h>
#include <vector>
#ifdef __APPLE__
#include <mach/mach.h>
#include <sys/mount.h>
#else
#include <sys/statvfs.h>
#endif
// explicit standard headers (E035: no reliance on transitive includes; Linux GCC / Clang)
#include <cstddef>
#include <utility>

namespace {

constexpr uint32_t NPERM = 239500800u;  // 12!/2
constexpr int NM = 29, NS = 16;  // table rows (the E017 BT H3 tables); moves 0..NU-1 are used
constexpr int NU = 20;               // OBTM H3 = table moves 0..19: U U2 U' F F2 F' D D2 D' B B2 B' R2 L2 Uw2 Rw2 Fw2 Dw2 Lw2 Bw2
constexpr uint32_t NC = 29400;
constexpr int RW = 460;                      // 64-bit words per row (29,440 bits)
constexpr uint64_t RB = uint64_t(RW) * 8;    // 3,680 bytes per row
constexpr uint64_t ROW_ALIGN = 512;          // 512 rows = 1,884,160 bytes = 115 pages of 16 KiB
constexpr uint64_t PAGE = 16384;
constexpr uint32_t EXP_CLASSES = 14999140u;
constexpr int MAXD = 16;

// OBTM stage 3 (20 H3 moves): Chen 2015 cell counts and Rokicki 2015 raw counts, layers 0..16
// (artifacts/E019/published_counts.txt; also results/E019/obtm_stage3_exact.json published_cells / published_raw)
const uint64_t BYUN_CELLS[17] = {1ull, 2ull, 11ull, 85ull, 547ull, 3757ull, 29154ull, 249155ull, 2287529ull, 21385620ull,
                                 197829833ull, 1788075646ull, 14489430468ull, 86675095891ull, 242701855493ull,
                                 94978862660ull, 119610148ull};
const uint64_t BYUN_RAW[17] = {1ull, 3ull, 34ull, 356ull, 3568ull, 34223ull, 331445ull, 3279289ull, 32869934ull,
                               322793264ull, 3071165269ull, 28175871844ull, 230035097211ull, 1381997542963ull,
                               3877591153596ull, 1518183963004ull, 1909413996ull};
const uint64_t TOTAL_CELLS = 440974716000ull, TOTAL_RAW = 7041323520000ull;

double now() {
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}
double T0 = 0;

[[noreturn]] void die(const std::string& msg) {
    fprintf(stderr, "FATAL: %s\n", msg.c_str());
    fflush(stderr);
    exit(3);
}
void say(const char* fmt, ...) __attribute__((format(printf, 1, 2)));
void say(const char* fmt, ...) {
    va_list ap;
    va_start(ap, fmt);
    fprintf(stderr, "[%8.1fs] ", now() - T0);
    vfprintf(stderr, fmt, ap);
    fprintf(stderr, "\n");
    fflush(stderr);
    va_end(ap);
}
uint64_t peak_rss() {
    struct rusage ru;
    getrusage(RUSAGE_SELF, &ru);
#ifdef __APPLE__
    return uint64_t(ru.ru_maxrss);  // bytes on macOS
#else
    return uint64_t(ru.ru_maxrss) * 1024;  // KiB on Linux
#endif
}

#ifdef __APPLE__
uint64_t cur_rss() {
    mach_task_basic_info_data_t info;
    mach_msg_type_number_t cnt = MACH_TASK_BASIC_INFO_COUNT;
    if (task_info(mach_task_self(), MACH_TASK_BASIC_INFO, (task_info_t)&info, &cnt) != KERN_SUCCESS) return 0;
    return info.resident_size;
}
#else
uint64_t cur_rss() {  // Linux: VmRSS of /proc/self/status (0 where /proc is absent)
    FILE* f = fopen("/proc/self/status", "r");
    if (!f) return 0;
    char line[256];
    uint64_t kb = 0;
    while (fgets(line, sizeof line, f))
        if (strncmp(line, "VmRSS:", 6) == 0) { kb = strtoull(line + 6, nullptr, 10); break; }
    fclose(f);
    return kb * 1024;
}
#endif

// uncached bitset I/O: F_NOCACHE on macOS; elsewhere an advisory posix_fadvise (the page cache is not bypassed)
int nocache(int f) {
#ifdef __APPLE__
    return fcntl(f, F_NOCACHE, 1);
#else
    (void)posix_fadvise(f, 0, 0, POSIX_FADV_DONTNEED);
    return 0;
#endif
}

// free bytes for the unprivileged user in dir: statfs on macOS (unchanged), statvfs elsewhere
bool free_bytes(const std::string& dir, uint64_t& avail) {
#ifdef __APPLE__
    struct statfs sf;
    if (statfs(dir.c_str(), &sf) != 0) return false;
    avail = uint64_t(sf.f_bavail) * sf.f_bsize;
#else
    struct statvfs sf;
    if (statvfs(dir.c_str(), &sf) != 0) return false;
    avail = uint64_t(sf.f_bavail) * sf.f_frsize;
#endif
    return true;
}

int NT = 4;
template <class F>
void par_for(uint64_t n, uint64_t chunk, F&& f) {
    std::atomic<uint64_t> next{0};
    std::vector<std::thread> th;
    for (int t = 0; t < NT; t++)
        th.emplace_back([&, t] {
            for (;;) {
                uint64_t b = next.fetch_add(chunk);
                if (b >= n) break;
                f(b, std::min(n, b + chunk), t);
            }
        });
    for (auto& x : th) x.join();
}

// ------------------------------------------------------------------------------------------------------- tables
struct Tables {
    uint8_t A[NM][12], B[NM][12];
    int minv[NM];
    std::string mname[NM];
    uint8_t mu[NS][12], muinv[NS][12];
    int invflag[NS], sinv[NS], k48[NS];
    int comp[NS][NS], conj[NS][NM];
    int ident = -1;
    uint32_t c0 = 0;
    std::vector<uint16_t> mv, sy;  // [m*NC + c], [S*NC + c]
    std::vector<std::array<int, 4>> keys;
};
Tables TB;

void load_tables(const std::string& dir) {
    std::ifstream f(dir + "/s3coord.txt");
    if (!f) die("cannot open " + dir + "/s3coord.txt");
    std::string line, tok;
    auto next_section = [&](const char* want, int& n) {
        while (std::getline(f, line)) {
            if (line.empty() || line[0] == '#') continue;
            std::istringstream is(line);
            is >> tok >> n;
            if (tok != want) die(std::string("expected section ") + want + " got " + tok);
            return;
        }
        die("eof");
    };
    int n;
    next_section("MOVES", n);
    if (n != NM) die("MOVES count");
    for (int k = 0; k < NM; k++) {
        int idx;
        std::string blk;
        f >> idx >> TB.mname[k] >> blk >> TB.minv[k];
        if (idx != k) die("move index");
        for (int i = 0; i < 12; i++) { int x; f >> x; TB.A[k][i] = x; }
        for (int i = 0; i < 12; i++) { int x; f >> x; TB.B[k][i] = x; }
    }
    std::getline(f, line);
    next_section("SYMS", n);
    if (n != NS) die("SYMS count");
    for (int s = 0; s < NS; s++) {
        int idx, det;
        f >> idx >> TB.k48[s] >> det >> TB.invflag[s] >> TB.sinv[s];
        if (idx != s) die("sym index");
        for (int i = 0; i < 12; i++) { int x; f >> x; TB.mu[s][i] = x; }
        for (int i = 0; i < 12; i++) TB.muinv[s][TB.mu[s][i]] = i;
        bool id = !TB.invflag[s];
        for (int i = 0; i < 12; i++) id = id && TB.mu[s][i] == i;
        if (id) TB.ident = s;
    }
    std::getline(f, line);
    next_section("SYMCOMP", n);
    for (int a = 0; a < NS; a++) for (int b = 0; b < NS; b++) f >> TB.comp[a][b];
    std::getline(f, line);
    next_section("CONJ", n);
    for (int s = 0; s < NS; s++) for (int k = 0; k < NM; k++) f >> TB.conj[s][k];
    std::getline(f, line);
    next_section("CENTER3", n);
    if (uint32_t(n) != NC) die("CENTER3 size");
    {
        std::istringstream is(line);
        is >> tok >> n >> TB.c0;
        if (!is || TB.c0 >= NC) die("CENTER3 solved index");
    }
    auto rd = [&](const std::string& name, std::vector<uint16_t>& v, size_t cnt) {
        v.resize(cnt);
        FILE* g = fopen((dir + "/" + name).c_str(), "rb");
        if (!g) die("open " + name);
        if (fread(v.data(), 2, cnt, g) != cnt) die("short " + name);
        uint8_t extra;
        if (fread(&extra, 1, 1, g) != 0) die("long " + name);
        fclose(g);
        for (auto x : v) if (x >= NC) die("bad entry in " + name);
    };
    rd("c3_move.u16", TB.mv, size_t(NM) * NC);
    rd("c3_sym.u16", TB.sy, size_t(NS) * NC);
    std::ifstream kf(dir + "/c3_keys.tsv");
    while (std::getline(kf, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream is(line);
        int c;
        std::array<int, 4> k;
        is >> c >> k[0] >> k[1] >> k[2] >> k[3];
        if (c != int(TB.keys.size())) die("keys order");
        TB.keys.push_back(k);
    }
    if (TB.keys.size() != NC) die("keys count");
    if (TB.ident < 0) die("no identity symmetry");
}

// ------------------------------------------------------------------------------------------------ permutations
using Perm = std::array<uint8_t, 12>;
const uint32_t FE[10] = {19958400u, 1814400u, 181440u, 20160u, 2520u, 360u, 60u, 12u, 3u, 1u};  // (11-i)!/2

inline uint32_t rank_even(const Perm& p) {
    uint32_t seen = 0, r = 0;
    for (int i = 0; i < 10; i++) {
        uint32_t v = p[i];
        r += (v - __builtin_popcount(seen & ((1u << v) - 1))) * FE[i];
        seen |= 1u << v;
    }
    return r;
}
inline void unrank_even(uint32_t r, Perm& p) {
    uint32_t unused = 0xFFF, par = 0;
    for (int i = 0; i < 10; i++) {
        uint32_t d = r / FE[i];
        r -= d * FE[i];
        par += d;
        uint32_t m = unused;
        for (uint32_t k = 0; k < d; k++) m &= m - 1;
        uint32_t v = __builtin_ctz(m);
        p[i] = v;
        unused &= ~(1u << v);
    }
    uint32_t a = __builtin_ctz(unused);
    unused &= unused - 1;
    uint32_t b = __builtin_ctz(unused);
    if (par & 1) { p[10] = b; p[11] = a; } else { p[10] = a; p[11] = b; }
}
inline Perm apply_move(int m, const Perm& p) {
    Perm q;
    for (int i = 0; i < 12; i++) q[i] = TB.A[m][p[TB.B[m][i]]];
    return q;
}
inline Perm apply_sym(int s, const Perm& p) {
    Perm src = p, q;
    if (TB.invflag[s]) for (int i = 0; i < 12; i++) src[p[i]] = i;
    for (int i = 0; i < 12; i++) q[i] = TB.mu[s][src[TB.muinv[s][i]]];
    return q;
}
int parity_cycles(const Perm& p) {
    int seen = 0, par = 0;
    for (int i = 0; i < 12; i++) {
        if (seen >> i & 1) continue;
        int len = 0;
        for (int j = i; !(seen >> j & 1); j = p[j]) { seen |= 1 << j; len++; }
        par ^= (len + 1) & 1;
    }
    return par;
}

// ---------------------------------------------------------------------------------------------- class tables
std::vector<uint32_t> cls_of;  // NPERM: class | S<<24 with T_S(rep[class]) = psi
std::vector<uint32_t> rep;     // class -> rank of representative (minimum rank of the orbit)
std::vector<uint16_t> stabm;   // class -> mask of symmetries fixing rep
std::vector<uint32_t> nb;      // class*NM + m -> class' | S<<24 with A_m rep B_m = T_S(rep[class'])
uint32_t NCLS = 0;
inline int stab_size(uint32_t c) { return __builtin_popcount(stabm[c]); }
inline uint64_t weight(uint32_t c) { return 16u / stab_size(c); }

std::map<std::string, std::string> AUD;  // flat audit entries (already JSON-encoded values)
bool ALL_OK = true;
void audit(const std::string& k, const std::string& v) { AUD[k] = v; }
void check(const std::string& k, bool ok) {
    AUD["check_" + k] = ok ? "true" : "false";
    if (!ok) { ALL_OK = false; say("CHECK FAILED: %s", k.c_str()); }
}

void selftest(const std::string& dir) {
    double t = now();
    // exhaustive bijectivity of the ranking
    std::atomic<uint64_t> bad{0}, odd{0};
    par_for(NPERM, 1 << 20, [&](uint64_t b, uint64_t e, int) {
        uint64_t lb = 0, lo = 0;
        Perm p;
        for (uint64_t r = b; r < e; r++) {
            unrank_even(uint32_t(r), p);
            uint32_t m = 0;
            for (int i = 0; i < 12; i++) m |= 1u << p[i];
            if (m != 0xFFF || rank_even(p) != r) lb++;
            if ((r & 63) == 0 && parity_cycles(p)) lo++;
        }
        bad += lb;
        odd += lo;
    });
    check("rank_bijection_exhaustive", bad == 0);
    check("unrank_even_parity_sampled", odd == 0);
    audit("rank_roundtrip_checked", std::to_string(NPERM));
    // random permutations: rank of even perms in range, odd perms detected by cycle parity
    uint64_t rs = 12345;
    auto rnd = [&]() { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs; };
    int badr = 0;
    for (int it = 0; it < 200000; it++) {
        Perm p;
        for (int i = 0; i < 12; i++) p[i] = i;
        for (int i = 11; i > 0; i--) std::swap(p[i], p[rnd() % (i + 1)]);
        if (parity_cycles(p)) std::swap(p[0], p[1]);
        Perm q;
        uint32_t r = rank_even(p);
        unrank_even(r, q);
        if (r >= NPERM || q != p) badr++;
    }
    check("rank_random_even_roundtrip", badr == 0);
    // physical test vectors from the generator
    std::ifstream f(dir + "/psi_vectors.txt");
    std::string line;
    uint64_t nv = 0, bv = 0;
    while (std::getline(f, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream is(line);
        std::string kind;
        int idx;
        Perm p, img;
        is >> kind >> idx;
        for (int i = 0; i < 12; i++) { int x; is >> x; p[i] = x; }
        for (int i = 0; i < 12; i++) { int x; is >> x; img[i] = x; }
        Perm got = kind == "M" ? apply_move(idx, p) : apply_sym(idx, p);
        nv++;
        if (got != img) bv++;
    }
    audit("psi_vectors_checked", std::to_string(nv));
    check("psi_vectors_physical", nv >= 2000 * 45 && bv == 0);
    // Center3 tables: permutations with consistent inverses; symmetry right action; equivariance
    bool okc = true;
    for (int m = 0; m < NM; m++)
        for (uint32_t c = 0; c < NC; c++) okc = okc && TB.mv[TB.minv[m] * NC + TB.mv[m * NC + c]] == c;
    for (int s = 0; s < NS; s++)
        for (uint32_t c = 0; c < NC; c++) okc = okc && TB.sy[TB.sinv[s] * NC + TB.sy[s * NC + c]] == c;
    for (int a = 0; a < NS; a++)
        for (int b = 0; b < NS; b++)
            for (uint32_t c = 0; c < NC; c += 13)
                okc = okc && TB.sy[TB.comp[a][b] * NC + c] == TB.sy[b * NC + TB.sy[a * NC + c]];
    for (int s = 0; s < NS; s++)
        for (int m = 0; m < NM; m++)
            for (uint32_t c = 0; c < NC; c++)
                okc = okc && TB.sy[s * NC + TB.mv[m * NC + c]] == TB.mv[TB.conj[s][m] * NC + TB.sy[s * NC + c]];
    check("center3_tables_consistent", okc);
    // psi level: move inverses, symmetry right action, equivariance (random)
    int bp = 0;
    for (int it = 0; it < 100000; it++) {
        Perm p;
        unrank_even(uint32_t(rnd() % NPERM), p);
        int m = rnd() % NM, s = rnd() % NS, s2 = rnd() % NS;
        if (apply_move(TB.minv[m], apply_move(m, p)) != p) bp++;
        if (apply_sym(TB.comp[s][s2], p) != apply_sym(s2, apply_sym(s, p))) bp++;
        if (apply_sym(s, apply_move(m, p)) != apply_move(TB.conj[s][m], apply_sym(s, p))) bp++;
        if (apply_sym(TB.sinv[s], apply_sym(s, p)) != p) bp++;
        if (parity_cycles(apply_move(m, p)) || parity_cycles(apply_sym(s, p))) bp++;
    }
    check("psi_formulas_group_consistent", bp == 0);
    // the OBTM H3 subset 0..NU-1 is closed under inverses and under conjugation by the 16 symmetries
    bool clo = true;
    for (int m = 0; m < NU; m++) {
        clo = clo && TB.minv[m] >= 0 && TB.minv[m] < NU;
        for (int s = 0; s < NS; s++) clo = clo && TB.conj[s][m] >= 0 && TB.conj[s][m] < NU;
    }
    const char* want[NU] = {"U", "U2", "U'", "F", "F2", "F'", "D", "D2", "D'", "B", "B2", "B'", "R2", "L2", "Uw2", "Rw2",
                            "Fw2", "Dw2", "Lw2", "Bw2"};
    for (int m = 0; m < NU; m++) clo = clo && TB.mname[m] == want[m];
    check("obtm_h3_subset_closed_and_named", clo);
    say("selftest done (%.1fs)", now() - t);
}

void build_classes() {
    double t = now();
    cls_of.assign(NPERM, 0xFFFFFFFFu);
    rep.clear();
    stabm.clear();
    rep.reserve(EXP_CLASSES);
    stabm.reserve(EXP_CLASSES);
    Perm p;
    for (uint32_t r = 0; r < NPERM; r++) {
        if (cls_of[r] != 0xFFFFFFFFu) continue;
        uint32_t id = rep.size();
        if (id >= (1u << 24)) die("too many classes");
        unrank_even(r, p);
        uint16_t st = 0;
        for (int s = 0; s < NS; s++) {
            uint32_t q = rank_even(apply_sym(s, p));
            if (q < r) die("rep is not the orbit minimum");
            if (q == r) st |= 1 << s;
            if (cls_of[q] == 0xFFFFFFFFu) cls_of[q] = id | uint32_t(s) << 24;
        }
        rep.push_back(r);
        stabm.push_back(st);
    }
    NCLS = rep.size();
    uint64_t hist[17] = {0}, rawsum = 0;
    for (uint32_t c = 0; c < NCLS; c++) { hist[stab_size(c)]++; rawsum += weight(c); }
    audit("classes", std::to_string(NCLS));
    audit("stab_hist", "{\"1\": " + std::to_string(hist[1]) + ", \"2\": " + std::to_string(hist[2]) + ", \"4\": " +
                           std::to_string(hist[4]) + ", \"8\": " + std::to_string(hist[8]) + ", \"16\": " +
                           std::to_string(hist[16]) + "}");
    check("classes_14999140", NCLS == EXP_CLASSES);
    check("stab_hist_expected", hist[1] == 14939278 && hist[2] == 58290 && hist[4] == 1450 && hist[8] == 110 &&
                                    hist[16] == 12);
    check("orbit_sum_equals_even_perms", rawsum == NPERM);
    check("identity_is_class0_full_stab", rep[0] == 0 && stabm[0] == 0xFFFF);
    // independent re-check of the class map on a sample: T_S(rep) == psi
    int bad = 0;
    for (uint32_t r = 0; r < NPERM; r += 997) {
        uint32_t e = cls_of[r];
        Perm q;
        unrank_even(rep[e & 0xFFFFFF], q);
        if (rank_even(apply_sym(e >> 24, q)) != r) bad++;
    }
    check("class_map_sample", bad == 0);
    say("classes %u built (%.1fs)", NCLS, now() - t);
    t = now();
    nb.assign(size_t(NCLS) * NU, 0);
    par_for(NCLS, 4096, [&](uint64_t b, uint64_t e, int) {
        Perm p;
        for (uint64_t c = b; c < e; c++) {
            unrank_even(rep[c], p);
            for (int m = 0; m < NU; m++) nb[c * NU + m] = cls_of[rank_even(apply_move(m, p))];
        }
    });
    say("neighbour table built (%.1fs)", now() - t);
}

// ------------------------------------------------------------------------------------------------- RAM phase
using Cells = std::vector<uint64_t>;
inline uint32_t cell_cls(uint64_t id) { return uint32_t(id / NC); }
inline uint32_t cell_c(uint64_t id) { return uint32_t(id % NC); }
inline const uint16_t* MV(int m) { return &TB.mv[size_t(m) * NC]; }
inline const uint16_t* SY(int s) { return &TB.sy[size_t(s) * NC]; }

// parallel sort of a[0..n) using tmp[0..n); returns the buffer holding the sorted data (a or tmp)
uint64_t* psort(uint64_t* a, size_t n, uint64_t* tmp) {
    size_t parts = std::max(1, NT);
    if (n < (1u << 16)) { std::sort(a, a + n); return a; }
    std::vector<size_t> cut(parts + 1);
    for (size_t i = 0; i <= parts; i++) cut[i] = n * i / parts;
    {
        std::vector<std::thread> th;
        for (size_t i = 0; i < parts; i++) th.emplace_back([&, i] { std::sort(a + cut[i], a + cut[i + 1]); });
        for (auto& x : th) x.join();
    }
    uint64_t *src = a, *dst = tmp;
    while (cut.size() > 2) {
        std::vector<size_t> nc;
        std::vector<std::thread> th;
        for (size_t i = 0; i + 1 < cut.size(); i += 2) {
            if (i + 2 < cut.size()) {
                size_t b = cut[i], m = cut[i + 1], e = cut[i + 2];
                th.emplace_back([=] { std::merge(src + b, src + m, src + m, src + e, dst + b); });
            } else {
                size_t b = cut[i], e = cut[i + 1];
                th.emplace_back([=] { std::copy(src + b, src + e, dst + b); });
            }
            nc.push_back(cut[i]);
        }
        nc.push_back(n);
        for (auto& x : th) x.join();
        std::swap(src, dst);
        cut = nc;
    }
    return src;
}

// expand layer L (depth d) -> layer d+1 = N(L) \ (L u Lprev), with exact stabiliser closure of every target.
// Candidates are generated in passes over target-class bucket ranges balanced by a histogram, sorted, deduplicated
// and appended (passes are in increasing class order, so the result is sorted).
Cells ram_expand(const Cells& L, const Cells& Lprev, uint64_t& closure_pushes) {
    constexpr uint32_t NBK = 4096;
    const uint64_t budget = 48ull << 20;  // candidate entries per pass (384 MB, plus as much for the merge buffer)
    auto bucket = [&](uint32_t r2) { return uint32_t(uint64_t(r2) * NBK / NCLS); };
    std::vector<std::vector<uint64_t>> h(NT, std::vector<uint64_t>(NBK, 0));
    std::atomic<uint64_t> cp{0};
    par_for(L.size(), 1 << 14, [&](uint64_t b, uint64_t e, int t) {
        uint64_t extra = 0;
        for (uint64_t i = b; i < e; i++) {
            uint32_t r = cell_cls(L[i]);
            for (int m = 0; m < NU; m++) {
                uint32_t r2 = nb[uint64_t(r) * NU + m] & 0xFFFFFF;
                int k = __builtin_popcount(stabm[r2]);
                h[t][bucket(r2)] += k > 1 ? k : 1;
                if (k > 1) extra += k - 1;
            }
        }
        cp += extra;
    });
    std::vector<uint64_t> H(NBK, 0);
    uint64_t total = 0;
    for (auto& v : h) for (uint32_t b = 0; b < NBK; b++) { H[b] += v[b]; total += v[b]; }
    std::vector<uint32_t> pb{0};
    uint64_t acc = 0, maxp = 1;
    for (uint32_t b = 0; b < NBK; b++) {
        if (acc > 0 && acc + H[b] > budget) { pb.push_back(b); maxp = std::max(maxp, acc); acc = 0; }
        acc += H[b];
    }
    pb.push_back(NBK);
    maxp = std::max(maxp, acc);
    std::unique_ptr<uint64_t[]> va(new uint64_t[maxp]), vt(new uint64_t[maxp]);
    Cells out;
    out.reserve(total);  // virtual upper bound; only the pages actually written become resident
    for (size_t p = 0; p + 1 < pb.size(); p++) {
        const uint32_t blo = pb[p], bhi = pb[p + 1];
        std::atomic<uint64_t> cur{0};
        par_for(L.size(), 1 << 14, [&](uint64_t b, uint64_t e, int) {
            uint64_t lb[4096];
            size_t k = 0;
            auto flush = [&] { uint64_t at = cur.fetch_add(k); memcpy(va.get() + at, lb, k * 8); k = 0; };
            for (uint64_t i = b; i < e; i++) {
                uint32_t r = cell_cls(L[i]), x = cell_c(L[i]);
                for (int m = 0; m < NU; m++) {
                    uint32_t en = nb[uint64_t(r) * NU + m], r2 = en & 0xFFFFFF;
                    uint32_t bk = bucket(r2);
                    if (bk < blo || bk >= bhi) continue;
                    if (k + NS > 4096) flush();
                    uint32_t y = SY(TB.sinv[en >> 24])[MV(m)[x]];
                    uint64_t base = uint64_t(r2) * NC;
                    uint16_t st = stabm[r2];
                    if (__builtin_popcount(st) > 1) {
                        for (int s = 0; s < NS; s++) if (st >> s & 1) lb[k++] = base + SY(s)[y];
                    } else {
                        lb[k++] = base + y;
                    }
                }
            }
            flush();
        });
        size_t n = cur;
        if (n > maxp) die("ram_expand pass overflow");
        uint64_t* v = psort(va.get(), n, vt.get());
        n = std::unique(v, v + n) - v;
        const uint64_t lo = (uint64_t(blo) * NCLS + NBK - 1) / NBK * NC, hi = (uint64_t(bhi) * NCLS + NBK - 1) / NBK * NC;
        auto sub = [&](const Cells& S) {  // in-place v \ S (both sorted)
            auto j = std::lower_bound(S.begin(), S.end(), lo), z = std::lower_bound(S.begin(), S.end(), hi);
            size_t k = 0;
            for (size_t i = 0; i < n; i++) {
                while (j != z && *j < v[i]) ++j;
                if (j != z && *j == v[i]) continue;
                v[k++] = v[i];
            }
            n = k;
        };
        sub(L);
        sub(Lprev);
        if (n && (v[0] < lo || v[n - 1] >= hi)) die("ram_expand pass range");
        out.insert(out.end(), v, v + n);
        if (getenv("INDEP_DEBUG_RSS"))
            say("  pass %zu/%zu: %zu new, rss %.2f GiB", p + 1, pb.size() - 1, n, cur_rss() / 1073741824.0);
    }
    closure_pushes = cp;
    return out;
}

struct Descent {
    uint64_t checked = 0, failures = 0;
    std::vector<uint64_t> failing;  // first failing cells (row-local ids converted to cell ids)
};

// independent checker (rank path + conjugated-move identity): every cell of T has a neighbour in Lprev
Descent ram_descent(const Cells& T, const Cells& Lprev) {
    Descent D;
    D.checked = T.size();
    std::atomic<uint64_t> fails{0};
    std::mutex mx;
    par_for(T.size(), 1 << 12, [&](uint64_t b, uint64_t e, int) {
        uint64_t i = b;
        if (i > 0) while (i < T.size() && cell_cls(T[i]) == cell_cls(T[b - 1])) i++;
        std::vector<uint8_t> pend;
        uint64_t lf = 0;
        while (i < e && i < T.size()) {
            uint32_t r = cell_cls(T[i]);
            uint64_t j = i;
            while (j < T.size() && cell_cls(T[j]) == r) j++;
            pend.assign(j - i, 1);
            uint64_t left = j - i;
            Perm p;
            unrank_even(rep[r], p);
            for (int m = 0; m < NU && left; m++) {
                uint32_t en = cls_of[rank_even(apply_move(m, p))], r2 = en & 0xFFFFFF;
                int Si = TB.sinv[en >> 24];
                auto lo = std::lower_bound(Lprev.begin(), Lprev.end(), uint64_t(r2) * NC);
                auto hi = std::lower_bound(lo, Lprev.end(), uint64_t(r2 + 1) * NC);
                if (lo == hi) continue;
                const uint16_t* mvc = MV(TB.conj[Si][m]);
                const uint16_t* syi = SY(Si);
                for (uint64_t k = i; k < j; k++) {
                    if (!pend[k - i]) continue;
                    uint32_t y = mvc[syi[cell_c(T[k])]];
                    if (std::binary_search(lo, hi, uint64_t(r2) * NC + y)) { pend[k - i] = 0; left--; }
                }
            }
            if (left) {
                lf += left;
                std::lock_guard<std::mutex> g(mx);
                for (uint64_t k = i; k < j; k++)
                    if (pend[k - i] && D.failing.size() < 64) D.failing.push_back(T[k]);
            }
            i = j;
        }
        fails += lf;
    });
    D.failures = fails;
    std::sort(D.failing.begin(), D.failing.end());
    return D;
}

uint64_t raw_of(const Cells& L) {
    uint64_t s = 0;
    for (auto id : L) s += weight(cell_cls(id));
    return s;
}

// ------------------------------------------------------------------------------------------------- disk phase
struct LayerRec {
    int depth;
    explicit LayerRec(int d) : depth(d) {}
    uint64_t cells = 0, raw = 0;
    bool match = false;
    uint64_t dchecked = 0, dfail = 0;
    double wall = 0, compute = -1;
    std::string method;
    int64_t closure_added = -1;
};
std::vector<LayerRec> LAYERS;

struct Disk {
    std::string dir;
    bool win = false;
    std::vector<uint32_t> wcls;  // row -> class (window mode)
    std::vector<int32_t> wrow;   // class -> row or -1 (window mode)
    uint64_t nrows = 0, rps = 0;
    int nsh = 0;
    int fd[3][64];
    bool prefetch = true;
    uint64_t* buf[4] = {nullptr, nullptr, nullptr, nullptr};
    uint64_t shard_bytes = 0;
    std::vector<std::vector<uint32_t>> nontriv;  // per shard: local rows with |Stab| > 1

    inline uint32_t cls_of_row(uint64_t row) const { return win ? wcls[row] : uint32_t(row); }
    inline int64_t row_of_cls(uint32_t c) const { return win ? int64_t(wrow[c]) : int64_t(c); }
    uint64_t begin(int s) const { return uint64_t(s) * rps; }
    uint64_t rows(int s) const { return std::min(rps, nrows - begin(s)); }
    uint64_t io_bytes(int s) const { return ((rows(s) + ROW_ALIGN - 1) / ROW_ALIGN) * ROW_ALIGN * RB; }
    int shard_of(uint64_t row) const { return int(row / rps); }

    std::string fname(int set, int s) const {
        static const char* nm[3] = {"U", "X", "Y"};
        char b[64];
        snprintf(b, sizeof b, "/indep_%s.s%02d", nm[set], s);
        return dir + b;
    }
    bool opened = false;
    void open_all() {
        opened = true;
        mkdir(dir.c_str(), 0755);
        for (int set = 0; set < 3; set++)
            for (int s = 0; s < nsh; s++) {
                int f = open(fname(set, s).c_str(), O_RDWR | O_CREAT | O_TRUNC, 0644);
                if (f < 0) die("open " + fname(set, s) + ": " + strerror(errno));
                if (nocache(f) != 0) die("uncached open (fcntl)");
                if (ftruncate(f, off_t(rps * RB)) != 0) die("ftruncate");
                fd[set][s] = f;
            }
        shard_bytes = rps * RB;
        alloc_bufs(2);
    }
    void alloc_bufs(int n) {  // buf[0], buf[1]: target-side shards; buf[2], buf[3]: source shards (double buffer)
        for (int i = 0; i < n; i++) {
            if (buf[i]) continue;
            void* p = nullptr;
            if (posix_memalign(&p, PAGE, shard_bytes) != 0) die("posix_memalign");
            buf[i] = (uint64_t*)p;
        }
    }
    void close_all(bool remove_files) {
        if (!opened) return;
        opened = false;
        for (int set = 0; set < 3; set++)
            for (int s = 0; s < nsh; s++) {
                close(fd[set][s]);
                if (remove_files) unlink(fname(set, s).c_str());
            }
        for (auto& b : buf) { free(b); b = nullptr; }
    }
    double io_s = 0;
    uint64_t io_read = 0, io_written = 0;
    // page-aligned sequential transfer of one shard by IOQ concurrent pread/pwrite streams (64 MiB requests)
    static constexpr int IOQ = 4;
    void xfer(int set, int s, char* p, bool write) {
        const uint64_t n = io_bytes(s), pages = n / PAGE;
        std::atomic<int> err{0};
        std::vector<std::thread> th;
        for (int k = 0; k < IOQ; k++)
            th.emplace_back([&, k] {
                uint64_t off = pages * k / IOQ * PAGE, hi = pages * (k + 1) / IOQ * PAGE;
                while (off < hi) {
                    size_t len = std::min<uint64_t>(hi - off, 64ull << 20);
                    ssize_t r = write ? pwrite(fd[set][s], p + off, len, off_t(off)) : pread(fd[set][s], p + off, len, off_t(off));
                    if (r <= 0) { err = errno ? errno : -1; return; }
                    off += uint64_t(r);
                }
            });
        for (auto& x : th) x.join();
        const int e = err.load();
        if (e) die(std::string(write ? "pwrite " : "pread ") + fname(set, s) + ": " + strerror(e > 0 ? e : EIO));
    }
    void rd(int set, int s, uint64_t* b) {
        double t = now();
        xfer(set, s, (char*)b, false);
        io_read += io_bytes(s);
        io_s += now() - t;
    }
    void wr(int set, int s, const uint64_t* b) {
        double t = now();
        xfer(set, s, (char*)b, true);
        io_written += io_bytes(s);
        io_s += now() - t;
    }
    bool read_bit(int set, uint64_t row, uint32_t c) {  // single-bit random read (page aligned)
        int s = shard_of(row);
        uint64_t off = (row - begin(s)) * RB + c / 64 * 8, a = off / PAGE * PAGE;
        alignas(16384) static uint64_t pg[PAGE / 8];
        if (pread(fd[set][s], pg, PAGE, off_t(a)) != ssize_t(PAGE)) die("pread bit");
        return pg[(off - a) / 8] >> (c % 64) & 1;
    }
    // stream source shards in the given order (double-buffered when prefetch is on)
    void for_sources(int set, const std::vector<int>& order, const std::function<void(int, const uint64_t*)>& fn) {
        if (!prefetch) {
            for (int s : order) { rd(set, s, buf[2]); fn(s, buf[2]); }
            return;
        }
        rd(set, order[0], buf[2]);
        for (size_t i = 0; i < order.size(); i++) {
            std::thread th;
            if (i + 1 < order.size()) th = std::thread([&, i] { rd(set, order[i + 1], buf[2 + ((i + 1) & 1)]); });
            fn(order[i], buf[2 + (i & 1)]);
            if (th.joinable()) th.join();
        }
    }
};
Disk DK;

inline uint64_t* rowp(uint64_t* b, uint64_t lr) { return b + lr * RW; }
inline const uint64_t* rowp(const uint64_t* b, uint64_t lr) { return b + lr * RW; }
inline uint64_t popc_row(const uint64_t* r) {
    uint64_t s = 0;
    for (int w = 0; w < RW; w++) s += __builtin_popcountll(r[w]);
    return s;
}
inline bool row_zero(const uint64_t* r) {
    for (int w = 0; w < RW; w++) if (r[w]) return false;
    return true;
}
inline bool getb(const uint64_t* r, uint32_t c) { return r[c >> 6] >> (c & 63) & 1; }
inline void setb(uint64_t* r, uint32_t c) { r[c >> 6] |= 1ull << (c & 63); }
inline void clrb(uint64_t* r, uint32_t c) { r[c >> 6] &= ~(1ull << (c & 63)); }

// close a row under the stabiliser of its class; returns bits added
uint64_t close_row(uint64_t* r, uint16_t st) {
    uint64_t tmp[RW];
    memcpy(tmp, r, RB);
    uint64_t before = popc_row(r);
    for (int w = 0; w < RW; w++)
        for (uint64_t x = tmp[w]; x; x &= x - 1) {
            uint32_t c = w * 64 + __builtin_ctzll(x);
            for (int s = 0; s < NS; s++) if (st >> s & 1) setb(r, SY(s)[c]);
        }
    return popc_row(r) - before;
}

struct StepOut {
    uint64_t cells = 0, raw = 0, closure_added = 0, ucount = 0;
    std::vector<uint64_t> usample;  // (row, c) of unvisited cells after the step: row*NC + c
};

// compute layer d+1 into set `dst` from layer d in set `src`, updating U (set 0)
StepOut disk_step(int src, int dst, bool pull) {
    StepOut R;
    std::atomic<uint64_t> closure_add{0};
    std::atomic<int> outside{0};
    for (int t = 0; t < DK.nsh; t++) {
        uint64_t* U = DK.buf[0];
        uint64_t* N = DK.buf[1];
        const uint64_t tb = DK.begin(t), tn = DK.rows(t);
        DK.rd(0, t, U);
        memset(N, 0, DK.io_bytes(t));
        std::vector<int> order;
        for (int s = 0; s < DK.nsh; s++) order.push_back(s);
        if (!pull) {
            // PUSH: for every frontier cell of source shard s, mark its neighbours that fall in target shard t.
            struct Job { uint32_t src, dst; uint16_t m, S; };
            const int NOWN = 4 * NT;  // target-row ranges ("owners"); more owners than threads for load balance
            std::vector<std::vector<std::vector<Job>>> jobs(NT, std::vector<std::vector<Job>>(NOWN));
            DK.for_sources(src, order, [&](int s, const uint64_t* F) {
                const uint64_t sb = DK.begin(s), sn = DK.rows(s);
                for (auto& a : jobs) for (auto& b : a) b.clear();
                par_for(sn, 2048, [&](uint64_t b, uint64_t e, int th) {
                    for (uint64_t lr = b; lr < e; lr++) {
                        if (row_zero(rowp(F, lr))) continue;
                        uint32_t c = DK.cls_of_row(sb + lr);
                        for (int m = 0; m < NU; m++) {
                            uint32_t en = nb[uint64_t(c) * NU + m];
                            int64_t row2 = DK.row_of_cls(en & 0xFFFFFF);
                            if (row2 < 0) { outside++; continue; }
                            if (uint64_t(row2) < tb || uint64_t(row2) >= tb + tn) continue;
                            uint32_t dl = uint32_t(row2 - tb);
                            jobs[th][uint64_t(dl) * NOWN / tn].push_back({uint32_t(lr), dl, uint16_t(m), uint16_t(en >> 24)});
                        }
                    }
                });
                par_for(NOWN, 1, [&](uint64_t ow, uint64_t, int) {
                    for (int p = 0; p < NT; p++)
                        for (const Job& j : jobs[p][ow]) {
                            const uint64_t* fr = rowp(F, j.src);
                            uint64_t* nr = rowp(N, j.dst);
                            const uint16_t* mvm = MV(j.m);
                            const uint16_t* sym = SY(TB.sinv[j.S]);
                            for (int w = 0; w < RW; w++)
                                for (uint64_t x = fr[w]; x; x &= x - 1) setb(nr, sym[mvm[w * 64 + __builtin_ctzll(x)]]);
                        }
                });
            });
            // exact stabiliser closure of the marked set (INDEP_DEBUG_NO_CLOSURE: negative test only, must FAIL)
            static const bool no_closure = getenv("INDEP_DEBUG_NO_CLOSURE") != nullptr;
            if (no_closure) audit("debug_no_closure", "true");
            if (!no_closure) par_for(DK.nontriv[t].size(), 256, [&](uint64_t b, uint64_t e, int) {
                uint64_t a = 0;
                for (uint64_t i = b; i < e; i++) {
                    uint32_t lr = DK.nontriv[t][i];
                    a += close_row(rowp(N, lr), stabm[DK.cls_of_row(tb + lr)]);
                }
                closure_add += a;
            });
            // keep only unvisited cells
            par_for(tn, 4096, [&](uint64_t b, uint64_t e, int) {
                for (uint64_t lr = b; lr < e; lr++) {
                    uint64_t* nr = rowp(N, lr);
                    const uint64_t* ur = rowp(U, lr);
                    for (int w = 0; w < RW; w++) nr[w] &= ur[w];
                }
            });
        } else {
            // PULL: an unvisited cell of target shard t joins iff some neighbour is in the frontier
            DK.for_sources(src, order, [&](int s, const uint64_t* F) {
                const uint64_t sb = DK.begin(s), sn = DK.rows(s);
                par_for(tn, 512, [&](uint64_t b, uint64_t e, int) {
                    uint64_t rem[RW];
                    for (uint64_t lr = b; lr < e; lr++) {
                        const uint64_t* ur = rowp(U, lr);
                        uint64_t* nr = rowp(N, lr);
                        uint64_t left = 0;
                        for (int w = 0; w < RW; w++) { rem[w] = ur[w] & ~nr[w]; left += __builtin_popcountll(rem[w]); }
                        if (!left) continue;
                        uint32_t c = DK.cls_of_row(tb + lr);
                        for (int m = 0; m < NU && left; m++) {
                            uint32_t en = nb[uint64_t(c) * NU + m];
                            int64_t row2 = DK.row_of_cls(en & 0xFFFFFF);
                            if (row2 < 0 || uint64_t(row2) < sb || uint64_t(row2) >= sb + sn) continue;
                            const uint64_t* fr = rowp(F, uint64_t(row2) - sb);
                            const uint16_t* mvm = MV(m);
                            const uint16_t* sym = SY(TB.sinv[en >> 24]);
                            for (int w = 0; w < RW; w++) {
                                uint64_t hit = 0;  // branchless: collect hits of this word
                                for (uint64_t x = rem[w]; x; x &= x - 1) {
                                    uint32_t bitpos = __builtin_ctzll(x);
                                    uint32_t y = sym[mvm[w * 64 + bitpos]];
                                    hit |= (fr[y >> 6] >> (y & 63) & 1) << bitpos;
                                }
                                rem[w] &= ~hit;
                                nr[w] |= hit;
                                left -= __builtin_popcountll(hit);
                            }
                        }
                    }
                });
            });
            // stabiliser closure (pull results are closed already: count what closure would add, expected 0)
            par_for(DK.nontriv[t].size(), 256, [&](uint64_t b, uint64_t e, int) {
                uint64_t a = 0;
                for (uint64_t i = b; i < e; i++) {
                    uint32_t lr = DK.nontriv[t][i];
                    a += close_row(rowp(N, lr), stabm[DK.cls_of_row(tb + lr)]);
                    uint64_t* nr = rowp(N, lr);
                    const uint64_t* ur = rowp(U, lr);
                    for (int w = 0; w < RW; w++) nr[w] &= ur[w];
                }
                closure_add += a;
            });
        }
        // count, update U, record a sample of the remaining unvisited cells
        std::atomic<uint64_t> cells{0}, raw{0}, ucnt{0};
        std::atomic<bool> sample_full{R.usample.size() >= 256};
        std::mutex mx;
        par_for(tn, 4096, [&](uint64_t b, uint64_t e, int) {
            uint64_t lc = 0, lr_ = 0, lu = 0;
            for (uint64_t lr = b; lr < e; lr++) {
                uint64_t* nr = rowp(N, lr);
                uint64_t* ur = rowp(U, lr);
                uint64_t pc = 0, pu = 0;
                for (int w = 0; w < RW; w++) {
                    pc += __builtin_popcountll(nr[w]);
                    ur[w] &= ~nr[w];
                    pu += __builtin_popcountll(ur[w]);
                }
                lc += pc;
                lr_ += pc * weight(DK.cls_of_row(tb + lr));
                lu += pu;
                if (pu && !sample_full.load(std::memory_order_relaxed)) {
                    std::lock_guard<std::mutex> g(mx);
                    for (int w = 0; w < RW && R.usample.size() < 256; w++)
                        for (uint64_t x = ur[w]; x && R.usample.size() < 256; x &= x - 1)
                            R.usample.push_back((tb + lr) * NC + w * 64 + __builtin_ctzll(x));
                    if (R.usample.size() >= 256) sample_full = true;
                }
            }
            cells += lc;
            raw += lr_;
            ucnt += lu;
        });
        R.cells += cells;
        R.raw += raw;
        R.ucount += ucnt;
        DK.wr(dst, t, N);
        DK.wr(0, t, U);
        say("  shard %2d/%d: +%" PRIu64 " cells (io %.0fs, read %.1f GB)", t + 1, DK.nsh, uint64_t(cells), DK.io_s,
             DK.io_read / 1e9);
    }
    if (outside) die("push target outside the row window (window too small?)");
    R.closure_added = closure_add;
    std::sort(R.usample.begin(), R.usample.end());
    return R;
}

// Independent descent checker: every cell of layer d (set cur) has an H3 neighbour in layer d-1 (set prev).
// Neighbours via the rank path (unrank rep, A o psi o B, rank, cls_of) and the conjugated-move identity
// T_{S^-1}(mv[m][x]) = mv[conj[S^-1][m]][sy[S^-1][x]].  Optional mutation: extra cells inserted into layer d.
Descent disk_descent(int prev, int cur, const std::vector<uint64_t>& mut_cells, Descent* mut_out,
                     uint64_t* overlap_out, std::vector<uint64_t>* sample_out) {
    Descent D;
    std::mutex mx;
    uint64_t overlap = 0;
    for (int t = 0; t < DK.nsh; t++) {
        uint64_t* P = DK.buf[0];  // pending bits of layer d (target shard t)
        const uint64_t tb = DK.begin(t), tn = DK.rows(t);
        DK.rd(cur, t, P);
        // mutated rows (copies with inserted cells)
        std::map<uint32_t, std::vector<uint64_t>> mrows;
        uint64_t mut_inserted = 0;
        for (uint64_t id : mut_cells) {
            uint64_t row = id / NC;
            if (DK.shard_of(row) != t) continue;
            uint32_t lr = uint32_t(row - tb);
            auto it = mrows.find(lr);
            if (it == mrows.end()) it = mrows.emplace(lr, std::vector<uint64_t>(rowp(P, lr), rowp(P, lr) + RW)).first;
            if (!getb(it->second.data(), id % NC)) mut_inserted++;
            setb(it->second.data(), uint32_t(id % NC));
        }
        if (mut_out) mut_out->checked += mut_inserted;
        std::atomic<uint64_t> chk{0};
        par_for(tn, 4096, [&](uint64_t b, uint64_t e, int) {
            uint64_t a = 0;
            for (uint64_t lr = b; lr < e; lr++) a += popc_row(rowp(P, lr));
            chk += a;
        });
        D.checked += chk;
        if (sample_out && sample_out->size() < 5)
            for (uint64_t lr = 0; lr < tn && sample_out->size() < 5; lr++)
                for (int w = 0; w < RW && sample_out->size() < 5; w++)
                    if (P[lr * RW + w]) { sample_out->push_back((tb + lr) * NC + w * 64 + __builtin_ctzll(P[lr * RW + w])); break; }
        // neighbour cache for target rows (rank path)
        std::vector<uint32_t> nbx(tn * NU, 0xFFFFFFFFu);
        par_for(tn, 2048, [&](uint64_t b, uint64_t e, int) {
            Perm p;
            for (uint64_t lr = b; lr < e; lr++) {
                if (row_zero(rowp(P, lr)) && !mrows.count(uint32_t(lr))) continue;
                unrank_even(rep[DK.cls_of_row(tb + lr)], p);
                for (int m = 0; m < NU; m++) nbx[lr * NU + m] = cls_of[rank_even(apply_move(m, p))];
            }
        });
        std::vector<int> order;
        for (int j = 0; j < DK.nsh; j++) order.push_back((t + j) % DK.nsh);  // own shard first (overlap check)
        auto check_row = [&](uint64_t lr, uint64_t* pend, const uint64_t* F, uint64_t sb, uint64_t sn) {
            for (int m = 0; m < NU; m++) {
                uint32_t en = nbx[lr * NU + m];
                int64_t row2 = DK.row_of_cls(en & 0xFFFFFF);
                if (row2 < 0 || uint64_t(row2) < sb || uint64_t(row2) >= sb + sn) continue;
                const uint64_t* fr = rowp(F, uint64_t(row2) - sb);
                int Si = TB.sinv[en >> 24];
                const uint16_t* mvc = MV(TB.conj[Si][m]);
                const uint16_t* syi = SY(Si);
                bool any = false;
                for (int w = 0; w < RW; w++) {
                    uint64_t hit = 0;
                    for (uint64_t x = pend[w]; x; x &= x - 1) {
                        uint32_t bp = __builtin_ctzll(x);
                        uint32_t y = mvc[syi[w * 64 + bp]];
                        hit |= (fr[y >> 6] >> (y & 63) & 1) << bp;
                        any = true;
                    }
                    pend[w] &= ~hit;
                }
                if (!any) return;
            }
        };
        DK.for_sources(prev, order, [&](int s, const uint64_t* F) {
            const uint64_t sb = DK.begin(s), sn = DK.rows(s);
            if (s == t) {  // layers d and d-1 must be disjoint
                std::atomic<uint64_t> ov{0};
                par_for(tn, 4096, [&](uint64_t b, uint64_t e, int) {
                    uint64_t a = 0;
                    for (uint64_t lr = b; lr < e; lr++)
                        for (int w = 0; w < RW; w++) a += __builtin_popcountll(P[lr * RW + w] & F[lr * RW + w]);
                    ov += a;
                });
                overlap += ov;
            }
            par_for(tn, 512, [&](uint64_t b, uint64_t e, int) {
                for (uint64_t lr = b; lr < e; lr++)
                    if (!row_zero(rowp(P, lr))) check_row(lr, rowp(P, lr), F, sb, sn);
            });
            for (auto& kv : mrows) check_row(kv.first, kv.second.data(), F, sb, sn);
        });
        std::atomic<uint64_t> fl{0};
        par_for(tn, 4096, [&](uint64_t b, uint64_t e, int) {
            uint64_t a = 0;
            for (uint64_t lr = b; lr < e; lr++) {
                uint64_t pc = popc_row(rowp(P, lr));
                a += pc;
                if (pc) {
                    std::lock_guard<std::mutex> g(mx);
                    for (int w = 0; w < RW; w++)
                        for (uint64_t x = P[lr * RW + w]; x && D.failing.size() < 64; x &= x - 1)
                            D.failing.push_back((tb + lr) * NC + w * 64 + __builtin_ctzll(x));
                }
            }
            fl += a;
        });
        D.failures += fl;
        if (mut_out)
            for (auto& kv : mrows)
                for (int w = 0; w < RW; w++)
                    for (uint64_t x = kv.second[w]; x; x &= x - 1) {
                        mut_out->failures++;
                        mut_out->failing.push_back((tb + kv.first) * NC + w * 64 + __builtin_ctzll(x));
                    }
        say("  descent shard %2d/%d (io %.0fs)", t + 1, DK.nsh, DK.io_s);
    }
    if (overlap_out) *overlap_out = overlap;
    std::sort(D.failing.begin(), D.failing.end());
    if (mut_out) std::sort(mut_out->failing.begin(), mut_out->failing.end());
    return D;
}

// Kernel micro-benchmark (no disk): synthetic frontier F (bit density pf) and unvisited U (density pu) on R rows;
// real nb/mv/sy tables, target/source rows folded into [0,R) (same access pattern, synthetic membership).
void bench(uint64_t R, double pf, double pu) {
    std::vector<uint64_t> F(R * RW), U(R * RW), N(R * RW, 0);
    par_for(R, 1024, [&](uint64_t b, uint64_t e, int) {
        uint64_t st = 0x9E3779B97F4A7C15ull * (b + 1);
        auto rnd = [&] { st ^= st << 13; st ^= st >> 7; st ^= st << 17; return st; };
        const uint64_t tf = uint64_t(pf * 18446744073709551615.0), tu = uint64_t(pu * 18446744073709551615.0);
        for (uint64_t r = b; r < e; r++)
            for (uint32_t c = 0; c < NC; c++) {
                if (rnd() < tf) setb(&F[r * RW], c);
                if (rnd() < tu) setb(&U[r * RW], c);
            }
    });
    // push: every frontier bit scattered by all 29 moves (owner-partitioned by target row, as in disk_step)
    double t = now();
    std::atomic<uint64_t> ops{0};
    par_for(NT, 1, [&](uint64_t ow, uint64_t, int) {
        uint64_t lo = R * ow / NT, hi = R * (ow + 1) / NT, k = 0;
        for (uint64_t r = 0; r < R; r++) {
            const uint64_t* fr = &F[r * RW];
            for (int m = 0; m < NU; m++) {
                uint32_t en = nb[r * NU + m];
                uint64_t r2 = (en & 0xFFFFFF) % R;
                if (r2 < lo || r2 >= hi) continue;
                uint64_t* nr = &N[r2 * RW];
                const uint16_t* mvm = MV(m);
                const uint16_t* sym = SY(TB.sinv[en >> 24]);
                for (int w = 0; w < RW; w++)
                    for (uint64_t x = fr[w]; x; x &= x - 1) { setb(nr, sym[mvm[w * 64 + __builtin_ctzll(x)]]); k++; }
            }
        }
        ops += k;
    });
    double tp = now() - t;
    // pull: unvisited bits gather-checked against F until a hit
    std::fill(N.begin(), N.end(), 0);
    t = now();
    std::atomic<uint64_t> checks{0}, cells{0}, hits{0};
    par_for(R, 512, [&](uint64_t b, uint64_t e, int) {
        uint64_t rem[RW], k = 0, c0 = 0, h = 0;
        for (uint64_t r = b; r < e; r++) {
            uint64_t left = 0;
            for (int w = 0; w < RW; w++) { rem[w] = U[r * RW + w]; left += __builtin_popcountll(rem[w]); }
            c0 += left;
            for (int m = 0; m < NU && left; m++) {
                uint32_t en = nb[r * NU + m];
                const uint64_t* fr = &F[((en & 0xFFFFFF) % R) * RW];
                const uint16_t* mvm = MV(m);
                const uint16_t* sym = SY(TB.sinv[en >> 24]);
                for (int w = 0; w < RW; w++) {
                    uint64_t hit = 0;
                    for (uint64_t x = rem[w]; x; x &= x - 1) {
                        uint32_t bp = __builtin_ctzll(x);
                        uint32_t y = sym[mvm[w * 64 + bp]];
                        hit |= (fr[y >> 6] >> (y & 63) & 1) << bp;
                        k++;
                    }
                    rem[w] &= ~hit;
                    N[r * RW + w] |= hit;
                    left -= __builtin_popcountll(hit);
                    h += __builtin_popcountll(hit);
                }
            }
        }
        checks += k;
        cells += c0;
        hits += h;
    });
    double tl = now() - t;
    say("bench R=%" PRIu64 " pf=%.3f pu=%.3f threads=%d: push %" PRIu64 " scatters in %.2fs = %.2f ns/op/thread; "
        "pull %" PRIu64 " cells, %" PRIu64 " checks (%.2f/cell), %" PRIu64 " hits in %.2fs = %.2f ns/check/thread",
        R, pf, pu, NT, uint64_t(ops), tp, tp * 1e9 * NT / std::max<uint64_t>(1, ops), uint64_t(cells), uint64_t(checks),
        double(checks) / std::max<uint64_t>(1, cells), uint64_t(hits), tl, tl * 1e9 * NT / std::max<uint64_t>(1, checks));
    audit("bench", "{\"rows\": " + std::to_string(R) + ", \"push_ns_per_op_thread\": " +
                       std::to_string(tp * 1e9 * NT / std::max<uint64_t>(1, ops)) + ", \"pull_ns_per_check_thread\": " +
                       std::to_string(tl * 1e9 * NT / std::max<uint64_t>(1, checks)) + "}");
}

// ------------------------------------------------------------------------------------------------------ output
std::string perm_json(const Perm& p) {
    std::string s = "[";
    for (int i = 0; i < 12; i++) s += (i ? ", " : "") + std::to_string(p[i]);
    return s + "]";
}
std::string key_json(uint32_t c) {
    auto& k = TB.keys[c];
    return "[" + std::to_string(k[0]) + ", " + std::to_string(k[1]) + ", " + std::to_string(k[2]) + ", " +
           std::to_string(k[3]) + "]";
}
std::string cells_json(const std::vector<uint64_t>& v) {
    std::string s = "[";
    for (size_t i = 0; i < v.size(); i++) s += (i ? ", " : "") + std::to_string(v[i]);
    return s + "]";
}

struct Cfg {
    std::string tables, out, workdir = "artifacts/E017/tmp";
    int max_depth = 16, disk_from = 10, pull_from = 13, window = -1, shards = 16;
    std::string b16_out;
    bool prefetch = true, keep = false, selftest_only = false, space_check = true, plan_only = false;
    uint64_t bench_rows = 0, iobench_bytes = 0;
    double bench_pf = 0.05, bench_pu = 0.6;
} CFG;

std::string EXTRA;  // additional JSON members (already formatted, each starting with ",\n")

void write_json(const std::string& status) {
    std::ostringstream o;
    o << "{\n \"program\": \"src/e032/indep_s3_obtm_bfs.cpp\",\n \"status\": \"" << status << "\",\n";
    o << " \"config\": {\"tables\": \"" << CFG.tables << "\", \"workdir\": \"" << CFG.workdir
      << "\", \"threads\": " << NT << ", \"max_depth\": " << CFG.max_depth << ", \"disk_from\": " << CFG.disk_from
      << ", \"pull_from\": " << CFG.pull_from << ", \"window\": " << CFG.window
      << ", \"prefetch\": " << (CFG.prefetch ? "true" : "false") << ", \"shards\": " << CFG.shards
      << ", \"b16_out\": \"" << CFG.b16_out << "\"},\n";
    o << " \"audit\": {";
    bool first = true;
    for (auto& kv : AUD) { o << (first ? "\n  " : ",\n  ") << "\"" << kv.first << "\": " << kv.second; first = false; }
    o << "\n },\n \"layers\": [";
    uint64_t tc = 0, tr = 0;
    for (size_t i = 0; i < LAYERS.size(); i++) {
        auto& L = LAYERS[i];
        tc += L.cells;
        tr += L.raw;
        char b[1024];
        snprintf(b, sizeof b,
                 "%s\n  {\"depth\": %d, \"cells\": %" PRIu64 ", \"raw\": %" PRIu64 ", \"byun_cells\": %" PRIu64
                 ", \"byun_raw\": %" PRIu64 ", \"match\": %s, \"descent_checked\": %" PRIu64
                 ", \"descent_failures\": %" PRIu64 ", \"wall_s\": %.1f, \"compute_s\": %.1f, \"method\": \"%s\", \"%s\": %" PRId64 "}",
                 i ? "," : "", L.depth, L.cells, L.raw, BYUN_CELLS[L.depth], BYUN_RAW[L.depth], L.match ? "true" : "false",
                 L.dchecked, L.dfail, L.wall, L.compute < 0 ? L.wall : L.compute, L.method.c_str(),
                 L.method == "ram-push" ? "closure_pushes" : "closure_added", L.closure_added);
        o << b;
    }
    o << "\n ],\n \"totals\": {\"cells\": " << tc << ", \"raw\": " << tr << ", \"expected_cells\": " << TOTAL_CELLS
      << ", \"expected_raw\": " << TOTAL_RAW << ", \"complete\": "
      << ((LAYERS.size() == 17 && tc == TOTAL_CELLS && tr == TOTAL_RAW) ? "true" : "false") << "}";
    o << EXTRA;
    o << ",\n \"peak_rss_bytes\": " << peak_rss() << ",\n \"wall_s\": " << now() - T0 << "\n}\n";
    std::string tmp = CFG.out + ".tmp";
    FILE* f = fopen(tmp.c_str(), "w");
    if (!f) die("cannot write " + tmp);
    fputs(o.str().c_str(), f);
    fclose(f);
    rename(tmp.c_str(), CFG.out.c_str());
}

[[noreturn]] void fail(const std::string& why) {
    say("FAIL: %s", why.c_str());
    audit("fail_reason", "\"" + why + "\"");
    write_json("FAIL");
    DK.close_all(!CFG.keep);  // bitset files are removed unless --keep-files
    exit(2);
}

bool record_layer(LayerRec L) {
    L.match = L.cells == BYUN_CELLS[L.depth] && L.raw == BYUN_RAW[L.depth];
    LAYERS.push_back(L);
    say("depth %2d: cells %" PRIu64 " raw %" PRIu64 " %s | descent %" PRIu64 "/%" PRIu64 " fail %" PRIu64
         " | %.1fs | rss %.2f GiB", L.depth, L.cells, L.raw, L.match ? "MATCH" : "MISMATCH", L.dchecked, L.cells,
         L.dfail, L.wall, peak_rss() / 1073741824.0);
    write_json("RUNNING");
    if (!L.match) fail("layer " + std::to_string(L.depth) + " count mismatch");
    if (L.dchecked != L.cells || L.dfail != 0) fail("layer " + std::to_string(L.depth) + " descent check failed");
    return true;
}

void usage() {
    fprintf(stderr,
            "indep_s3_obtm_bfs --tables DIR --out JSON [--workdir DIR] [--threads N] [--max-depth D(16)] [--shards K(16)]\n"
            "                [--disk-from D0(10)] [--pull-from P(13)] [--b16-out FILE] [--window W] [--no-prefetch] [--keep-files]\n"
            "                [--selftest-only] [--no-space-check] [--plan-only]\n"
            "  max-depth < disk-from: RAM-only run.  --window W: smoke mode, disk rows restricted to classes within\n"
            "  class-graph distance W of the solved class (requires max-depth <= W < 16).\n");
    exit(1);
}

}  // namespace

int main(int argc, char** argv) {
    T0 = now();
    for (int i = 1; i < argc; i++) {
        std::string a = argv[i];
        auto val = [&]() -> std::string { if (i + 1 >= argc) usage(); return argv[++i]; };
        if (a == "--tables") CFG.tables = val();
        else if (a == "--out") CFG.out = val();
        else if (a == "--workdir") CFG.workdir = val();
        else if (a == "--threads") NT = std::stoi(val());
        else if (a == "--max-depth") CFG.max_depth = std::stoi(val());
        else if (a == "--disk-from") CFG.disk_from = std::stoi(val());
        else if (a == "--pull-from") CFG.pull_from = std::stoi(val());
        else if (a == "--shards") CFG.shards = std::stoi(val());
        else if (a == "--b16-out") CFG.b16_out = val();
        else if (a == "--window") CFG.window = std::stoi(val());
        else if (a == "--no-prefetch") CFG.prefetch = false;
        else if (a == "--keep-files") CFG.keep = true;
        else if (a == "--selftest-only") CFG.selftest_only = true;
        else if (a == "--no-space-check") CFG.space_check = false;
        else if (a == "--plan-only") CFG.plan_only = true;
        else if (a == "--iobench") CFG.iobench_bytes = std::stoull(val());
        else if (a == "--bench") { CFG.bench_rows = std::stoull(val()); CFG.bench_pf = std::stod(val()); CFG.bench_pu = std::stod(val()); }
        else usage();
    }
    if (CFG.tables.empty() || CFG.out.empty() || NT < 1 || NT > 64 || CFG.max_depth < 0 || CFG.max_depth > MAXD ||
        CFG.disk_from < 1)
        usage();
    if (CFG.window >= 0 && (CFG.max_depth > CFG.window || CFG.window >= 16)) usage();
    const bool use_disk = CFG.max_depth >= CFG.disk_from;
    const bool full = use_disk && CFG.window < 0;
    if (full && CFG.max_depth != 16) { fprintf(stderr, "full disk mode requires --max-depth 16\n"); usage(); }
    if (full && CFG.b16_out.empty()) { fprintf(stderr, "full disk mode requires --b16-out\n"); usage(); }

    load_tables(CFG.tables);
    say("tables loaded: identity sym %d, c0 %u", TB.ident, TB.c0);
    selftest(CFG.tables);
    if (!ALL_OK) fail("selftest");
    if (CFG.selftest_only) { write_json("PASS"); return 0; }
    if (CFG.iobench_bytes) {  // uncached sequential write + 3 reads of one file in the workdir, then delete
        mkdir(CFG.workdir.c_str(), 0755);
        std::string fn = CFG.workdir + "/indep_iobench.bin";
        uint64_t n = CFG.iobench_bytes / PAGE * PAGE;
        void* p = nullptr;
        if (posix_memalign(&p, PAGE, n) != 0) die("alloc");
        memset(p, 0x5A, n);
        int f = open(fn.c_str(), O_RDWR | O_CREAT | O_TRUNC, 0644);
        if (f < 0 || nocache(f) != 0) die("iobench open");
        double t = now();
        for (uint64_t off = 0; off < n;) { ssize_t r = pwrite(f, (char*)p + off, std::min<uint64_t>(n - off, 256ull << 20), off_t(off)); if (r <= 0) die("w"); off += r; }
        fsync(f);
        double tw = now() - t, tr[3];
        for (int k = 0; k < 3; k++) {
            t = now();
            for (uint64_t off = 0; off < n;) { ssize_t r = pread(f, (char*)p + off, std::min<uint64_t>(n - off, 256ull << 20), off_t(off)); if (r <= 0) die("r"); off += r; }
            tr[k] = now() - t;
        }
        for (int nth : {2, 4, 8}) {
            t = now();
            std::vector<std::thread> th;
            for (int k = 0; k < nth; k++)
                th.emplace_back([&, k] {
                    uint64_t lo = n / PAGE * k / nth * PAGE, hi = n / PAGE * (k + 1) / nth * PAGE;
                    for (uint64_t off = lo; off < hi;) { ssize_t r = pread(f, (char*)p + off, std::min<uint64_t>(hi - off, 64ull << 20), off_t(off)); if (r <= 0) die("r"); off += r; }
                });
            for (auto& x : th) x.join();
            say("iobench parallel read with %d threads: %.2f GB/s", nth, n / 1e9 / (now() - t));
        }
        close(f);
        unlink(fn.c_str());
        say("iobench %.2f GB: write %.2f GB/s, reads %.2f %.2f %.2f GB/s", n / 1e9, n / 1e9 / tw, n / 1e9 / tr[0],
            n / 1e9 / tr[1], n / 1e9 / tr[2]);
        audit("iobench", "{\"bytes\": " + std::to_string(n) + ", \"write_GBps\": " + std::to_string(n / 1e9 / tw) +
                             ", \"read_GBps\": " + std::to_string(n / 1e9 / tr[1]) + "}");
        write_json("BENCH");
        return 0;
    }
    if (CFG.bench_rows) {
        build_classes();
        bench(CFG.bench_rows, CFG.bench_pf, CFG.bench_pu);
        write_json("BENCH");
        return 0;
    }
    build_classes();
    if (!ALL_OK) fail("class tables");
    if (TB.keys[TB.c0] != std::array<int, 4>{51, 85, 240, 0}) fail("solved Center3 key");

    // ---------------------------------------------------------------------------------------- RAM layers
    const int ram_last = use_disk ? CFG.disk_from - 1 : CFG.max_depth;
    std::vector<Cells> RL;
    {
        double t = now();
        Cells L0;
        for (int s = 0; s < NS; s++) if (stabm[0] >> s & 1) L0.push_back(SY(s)[TB.c0]);
        std::sort(L0.begin(), L0.end());
        L0.erase(std::unique(L0.begin(), L0.end()), L0.end());
        LayerRec R(0);
        R.cells = L0.size();
        R.raw = raw_of(L0);
        R.dchecked = R.cells;  // depth 0: nothing to descend to (the solved cell itself)
        R.wall = now() - t;
        R.method = "ram-seed";
        RL.push_back(std::move(L0));
        record_layer(R);
    }
    for (int d = 1; d <= ram_last; d++) {
        double t = now();
        uint64_t cp = 0;
        Cells L = ram_expand(RL[d - 1], d >= 2 ? RL[d - 2] : Cells(), cp);
        LayerRec R(d);
        R.cells = L.size();
        R.raw = raw_of(L);
        R.method = "ram-push";
        R.closure_added = int64_t(cp);  // closure pushes (candidates generated by stabiliser closure)
        if (getenv("INDEP_DEBUG_RSS")) say("  expanded, rss %.2f GiB", cur_rss() / 1073741824.0);
        Descent D = ram_descent(L, RL[d - 1]);
        R.dchecked = D.checked;
        R.dfail = D.failures;
        R.wall = now() - t;
        RL.push_back(std::move(L));
        record_layer(R);
    }
    // RAM-only mutation test on the last RAM layer: insert 5 cells of depth last+1 (neighbours of the last layer that
    // are in neither of the last two layers), and remove 5 cells
    auto ram_mutation = [&](int d) {
        const Cells& L = RL[d];
        const Cells& Lp = RL[d - 1];
        std::set<uint64_t> ins;
        for (size_t i = 0; i < L.size() && ins.size() < 5; i += std::max<size_t>(1, L.size() / 97)) {
            uint32_t r = cell_cls(L[i]), x = cell_c(L[i]);
            for (int m = 0; m < NU && ins.size() < 5; m++) {
                uint32_t en = nb[uint64_t(r) * NU + m], r2 = en & 0xFFFFFF;
                uint64_t id = uint64_t(r2) * NC + SY(TB.sinv[en >> 24])[MV(m)[x]];
                if (!std::binary_search(L.begin(), L.end(), id) && !std::binary_search(Lp.begin(), Lp.end(), id) &&
                    (d < 2 || !std::binary_search(RL[d - 2].begin(), RL[d - 2].end(), id))) {
                    ins.insert(id);
                    break;
                }
            }
        }
        // the checker re-run on every class (row) touched by the mutation, with mutated content
        Cells T;
        std::set<uint32_t> rows;
        for (auto id : ins) rows.insert(cell_cls(id));
        for (uint32_t r : rows) {
            auto lo = std::lower_bound(L.begin(), L.end(), uint64_t(r) * NC);
            auto hi = std::lower_bound(L.begin(), L.end(), uint64_t(r + 1) * NC);
            T.insert(T.end(), lo, hi);
        }
        for (auto id : ins) T.push_back(id);
        std::sort(T.begin(), T.end());
        Descent D = ram_descent(T, Lp);
        std::vector<uint64_t> iv(ins.begin(), ins.end());
        bool caught = D.failures == ins.size() && D.failing == iv;
        uint64_t mut_cells = L.size() + ins.size(), mut_raw = raw_of(L);
        for (auto id : ins) mut_raw += weight(cell_cls(id));
        bool acc = mut_cells != BYUN_CELLS[d] && mut_raw != BYUN_RAW[d];
        // removal variant: 5 cells removed from the layer -> accounting
        uint64_t rem_cells = L.size() - 5;
        bool acc2 = rem_cells != BYUN_CELLS[d];
        std::ostringstream o;
        o << ",\n \"mutation\": {\"layer\": " << d << ", \"insert_cells\": " << cells_json(iv)
          << ", \"inserted\": " << ins.size() << ", \"descent_rows_rechecked\": " << rows.size()
          << ", \"descent_cells_rechecked\": " << T.size() << ", \"descent_failures\": " << D.failures
          << ", \"failing_cells\": " << cells_json(D.failing) << ", \"caught_by_descent\": " << (caught ? "true" : "false")
          << ", \"mutated_cells\": " << mut_cells << ", \"caught_by_accounting\": " << (acc ? "true" : "false")
          << ", \"remove5_cells\": " << rem_cells << ", \"remove5_caught_by_accounting\": " << (acc2 ? "true" : "false")
          << ", \"caught\": \"" << (caught ? ins.size() : 0) << "/" << ins.size() << "\"}";
        EXTRA += o.str();
        check("mutation_caught_5_of_5", caught && ins.size() == 5 && acc && acc2);
    };
    if (!use_disk) {
        if (CFG.max_depth >= 2) ram_mutation(CFG.max_depth);
        if (!ALL_OK) fail("mutation test");
        write_json("PASS");
        say("PASS (RAM-only, depths 0..%d), peak RSS %.2f GiB", CFG.max_depth, peak_rss() / 1073741824.0);
        return 0;
    }

    // --------------------------------------------------------------------------------------- disk layers
    DK.dir = CFG.workdir;
    DK.prefetch = CFG.prefetch;
    if (CFG.window >= 0) {
        // class-graph BFS: window = classes within distance W of class 0 (contains every cell of depth <= W)
        std::vector<int8_t> dist(NCLS, -1);
        std::vector<uint32_t> fr{0}, nx;
        dist[0] = 0;
        for (int d = 0; d < CFG.window; d++) {
            nx.clear();
            for (uint32_t c : fr)
                for (int m = 0; m < NU; m++) {
                    uint32_t c2 = nb[uint64_t(c) * NU + m] & 0xFFFFFF;
                    if (dist[c2] < 0) { dist[c2] = d + 1; nx.push_back(c2); }
                }
            fr.swap(nx);
        }
        DK.win = true;
        DK.wrow.assign(NCLS, -1);
        for (uint32_t c = 0; c < NCLS; c++)
            if (dist[c] >= 0) { DK.wrow[c] = int32_t(DK.wcls.size()); DK.wcls.push_back(c); }
        DK.nrows = DK.wcls.size();
        audit("window_classes", std::to_string(DK.nrows));
    } else {
        DK.nrows = NCLS;
    }
    if (CFG.shards < 1 || CFG.shards > 64) usage();
    DK.rps = ((DK.nrows + CFG.shards - 1) / CFG.shards + ROW_ALIGN - 1) / ROW_ALIGN * ROW_ALIGN;
    DK.nsh = int((DK.nrows + DK.rps - 1) / DK.rps);
    const uint64_t disk_need = 3ull * DK.nsh * DK.rps * RB;
    {
        mkdir(CFG.workdir.c_str(), 0755);
        uint64_t avail = 0;
        if (!free_bytes(CFG.workdir, avail)) die("statfs " + CFG.workdir);
        say("disk: %d shards x %" PRIu64 " rows, 3 bitsets = %.2f GiB, available %.1f GiB", DK.nsh, DK.rps,
             disk_need / 1073741824.0, avail / 1073741824.0);
        if (CFG.plan_only) {
            say("plan only: window classes %" PRIu64 ", disk %.3f GiB", DK.nrows, disk_need / 1073741824.0);
            write_json("PLAN");
            return 0;
        }
        if (CFG.space_check && avail < disk_need + (4ull << 30)) fail("insufficient disk space in workdir");
    }
    audit("disk_shards", std::to_string(DK.nsh));
    audit("disk_rows_per_shard", std::to_string(DK.rps));
    audit("disk_bitset_bytes", std::to_string(DK.nsh * DK.rps * RB));
    audit("disk_peak_bytes", std::to_string(disk_need));
    DK.open_all();
    DK.nontriv.assign(DK.nsh, {});
    for (uint64_t row = 0; row < DK.nrows; row++)
        if (stab_size(DK.cls_of_row(row)) > 1) DK.nontriv[DK.shard_of(row)].push_back(uint32_t(row - DK.begin(DK.shard_of(row))));
    // initialise U (all valid cells minus depths 0..D0-1) and X (= depth D0-1) from the RAM lists
    {
        double t = now();
        uint64_t ucount = 0;
        for (int s = 0; s < DK.nsh; s++) {
            uint64_t* U = DK.buf[0];
            uint64_t* X = DK.buf[1];
            const uint64_t sb = DK.begin(s), sn = DK.rows(s);
            memset(U, 0, DK.io_bytes(s));
            memset(X, 0, DK.io_bytes(s));
            for (uint64_t lr = 0; lr < sn; lr++) {
                uint64_t* r = rowp(U, lr);
                for (int w = 0; w < RW - 1; w++) r[w] = ~0ull;
                r[RW - 1] = (1ull << (NC - 64 * (RW - 1))) - 1;
            }
            const uint64_t lo = uint64_t(DK.cls_of_row(sb)) * NC, hi = uint64_t(DK.cls_of_row(sb + sn - 1) + 1) * NC;
            for (int d = 0; d <= ram_last; d++) {
                auto a = std::lower_bound(RL[d].begin(), RL[d].end(), lo);
                auto z = std::lower_bound(RL[d].begin(), RL[d].end(), hi);
                for (auto it = a; it != z; ++it) {
                    int64_t row = DK.row_of_cls(cell_cls(*it));
                    if (row < 0) fail("RAM cell outside the window");
                    clrb(rowp(U, uint64_t(row) - sb), cell_c(*it));
                    if (d == ram_last) setb(rowp(X, uint64_t(row) - sb), cell_c(*it));
                }
            }
            for (uint64_t lr = 0; lr < sn; lr++) ucount += popc_row(rowp(U, lr));
            DK.wr(0, s, U);
            DK.wr(1, s, X);
        }
        uint64_t vis = 0;
        for (int d = 0; d <= ram_last; d++) vis += RL[d].size();
        check("disk_init_unvisited_count", ucount + vis == DK.nrows * NC);
        say("disk initialised (%.1fs)", now() - t);
    }
    std::vector<Cells>().swap(RL);
    DK.alloc_bufs(DK.prefetch ? 4 : 3);

    int cur = 1, nxt = 2;  // X holds depth ram_last
    const int disk_last = full ? 15 : CFG.max_depth;
    StepOut last_step;
    std::vector<uint64_t> last_layer_sample;
    for (int d = ram_last; d < disk_last; d++) {
        double t = now();
        bool pull = d >= CFG.pull_from;
        say("depth %d -> %d (%s)", d, d + 1, pull ? "pull" : "push");
        StepOut S = disk_step(cur, nxt, pull);
        LayerRec R(d + 1);
        R.cells = S.cells;
        R.raw = S.raw;
        R.method = pull ? "disk-pull" : "disk-push";
        R.closure_added = int64_t(S.closure_added);
        R.compute = now() - t;
        if (!(R.cells == BYUN_CELLS[d + 1] && R.raw == BYUN_RAW[d + 1])) { R.wall = now() - t; record_layer(R); }
        if (pull && S.closure_added != 0) fail("pull result not closed under stabilisers");
        // descent check of layer d+1 (both frontier bitsets exist); mutation on the final disk layer
        std::vector<uint64_t> mut;
        Descent M;
        bool last = d + 1 == disk_last;
        if (last) for (size_t i = 0; i < S.usample.size() && mut.size() < 5; i++) mut.push_back(S.usample[i]);
        uint64_t overlap = 0;
        std::vector<uint64_t> sample;
        Descent D = disk_descent(cur, nxt, mut, last ? &M : nullptr, &overlap, last ? &sample : nullptr);
        if (overlap) fail("layers overlap at depth " + std::to_string(d + 1));
        R.dchecked = D.checked;
        R.dfail = D.failures;
        R.wall = now() - t;
        if (last) {
            std::vector<uint64_t> mv_(mut.begin(), mut.end());
            std::sort(mv_.begin(), mv_.end());
            bool caught = M.checked == mut.size() && M.failures == mut.size() && M.failing == mv_;
            uint64_t mc = S.cells + mut.size();
            bool acc = mc != BYUN_CELLS[d + 1];
            bool acc2 = S.cells - 5 != BYUN_CELLS[d + 1];  // (full run: unvisited would also become 10 != 5)
            std::ostringstream o;
            o << ",\n \"mutation\": {\"layer\": " << d + 1 << ", \"insert_cells_rowc\": " << cells_json(mv_)
              << ", \"inserted\": " << M.checked << ", \"descent_failures\": " << M.failures
              << ", \"failing_cells_rowc\": " << cells_json(M.failing) << ", \"caught_by_descent\": "
              << (caught ? "true" : "false") << ", \"mutated_cells\": " << mc << ", \"caught_by_accounting\": "
              << (acc ? "true" : "false") << ", \"remove5_cells_rowc\": " << cells_json(sample)
              << ", \"remove5_layer_cells\": " << S.cells - 5 << ", \"remove5_unvisited_after\": " << S.ucount + 5
              << ", \"remove5_caught_by_accounting\": " << (acc2 ? "true" : "false") << ", \"caught\": \""
              << (caught ? mut.size() : 0) << "/" << mut.size() << "\"}";
            EXTRA += o.str();
            check("mutation_caught_5_of_5", caught && mut.size() == 5 && acc && acc2 && sample.size() == 5);
        }
        record_layer(R);
        if (last) last_layer_sample = sample;
        std::swap(cur, nxt);
        last_step = S;
        audit("io_read_bytes", std::to_string(DK.io_read));
        audit("io_written_bytes", std::to_string(DK.io_written));
        audit("io_seconds", std::to_string(DK.io_s));
    }

    if (full) {
        // Full run: depth 16 = every cell still unvisited after depth 15 (set 0).  Each must have an H3 neighbour in
        // depth 15 (set cur): the same independent descent checker as for every disk layer (rank path + conjugated-move
        // identity), plus the disjointness check against depth 15.  Then its raw weight, a bit-reader sanity check and
        // the sorted dump of its cell ids (rows ascending, bits ascending).
        double t = now();
        if (last_step.ucount != BYUN_CELLS[16]) fail("unvisited after depth 15 differs from the published depth-16 count");
        uint64_t overlap = 0;
        std::vector<uint64_t> sample16;
        Descent D = disk_descent(cur, 0, {}, nullptr, &overlap, &sample16);
        if (overlap) fail("depth 16 overlaps depth 15");
        const std::string tmpf = CFG.b16_out + ".tmp";
        FILE* fo = fopen(tmpf.c_str(), "wb");
        if (!fo) die("cannot write " + tmpf);
        std::vector<uint64_t> ob;
        ob.reserve(1 << 20);
        uint64_t cells16 = 0, raw16 = 0, prev = 0;
        bool sorted_ok = true;
        auto flush = [&] {
            if (!ob.empty() && fwrite(ob.data(), 8, ob.size(), fo) != ob.size()) die("short write " + tmpf);
            ob.clear();
        };
        for (int s = 0; s < DK.nsh; s++) {
            DK.rd(0, s, DK.buf[0]);
            const uint64_t sb = DK.begin(s), sn = DK.rows(s);
            for (uint64_t lr = 0; lr < sn; lr++) {
                const uint64_t* r = rowp(DK.buf[0], lr);
                const uint32_t cls = DK.cls_of_row(sb + lr);
                uint64_t pc = 0;
                for (int w = 0; w < RW; w++)
                    for (uint64_t x = r[w]; x; x &= x - 1) {
                        const uint64_t id = uint64_t(cls) * NC + w * 64 + __builtin_ctzll(x);
                        if (cells16 + pc && id <= prev) sorted_ok = false;
                        prev = id;
                        ob.push_back(id);
                        pc++;
                        if (ob.size() == (1u << 20)) flush();
                    }
                cells16 += pc;
                raw16 += pc * weight(cls);
            }
        }
        flush();
        if (fclose(fo) != 0) die("close " + tmpf);
        rename(tmpf.c_str(), CFG.b16_out.c_str());
        // single-bit reader sanity: depth-15 sample cells are in cur and not in U; depth-16 sample cells the reverse
        int rb_ok = 0, rb_n = 0;
        for (uint64_t id : last_layer_sample) { rb_n += 2; rb_ok += DK.read_bit(cur, id / NC, id % NC); rb_ok += !DK.read_bit(0, id / NC, id % NC); }
        for (uint64_t id : sample16) { rb_n += 2; rb_ok += DK.read_bit(0, id / NC, id % NC); rb_ok += !DK.read_bit(cur, id / NC, id % NC); }
        check("bit_reader_sanity", rb_ok == rb_n && rb_n == 20);
        check("b16_dump_sorted", sorted_ok);
        check("depth16_cells_published", cells16 == BYUN_CELLS[16]);
        check("depth16_raw_published", raw16 == BYUN_RAW[16]);
        std::ostringstream o;
        o << ",\n \"depth16\": {\"cells\": " << cells16 << ", \"raw\": " << raw16 << ", \"descent_checked\": " << D.checked
          << ", \"descent_failures\": " << D.failures << ", \"failing_cells\": " << cells_json(D.failing)
          << ", \"overlap_with_depth15\": " << overlap << ", \"sample_cells\": " << cells_json(sample16)
          << ", \"dump\": \"" << CFG.b16_out << "\", \"dump_bytes\": " << cells16 * 8
          << ", \"dump_sorted_strict\": " << (sorted_ok ? "true" : "false") << ", \"bit_reader_sanity\": \"" << rb_ok << "/"
          << rb_n << "\", \"unvisited_after_16\": 0}";
        EXTRA += o.str();
        LayerRec R(16);
        R.cells = cells16;
        R.raw = raw16;
        R.method = "remaining-unvisited";
        R.dchecked = D.checked;
        R.dfail = D.failures;
        R.wall = now() - t;
        record_layer(R);
    } else {
        // (smoke) Full run of E017: depth 15 = the remaining unvisited cells; every neighbour must lie in depth 14 (set cur).
        // Smoke run: the same code is exercised on 5 sampled unvisited cells (deeper than max depth), plus a
        // read-back sanity check of the single-bit reader against known members / non-members of the last layer.
        double t = now();
        const bool strict = full;
        std::vector<uint64_t> rem = last_step.usample;
        if (!strict && rem.size() > 5) rem.resize(5);
        if (strict && (last_step.ucount != BYUN_CELLS[15] || last_step.usample.size() != last_step.ucount))
            fail("unvisited after depth 14 is not 5 cells");
        const std::string pfx = strict ? "depth15" : "smoke_unvisited_sample";
        std::ostringstream o;
        o << ",\n \"" << pfx << "_cells\": [";
        uint64_t raw15 = 0, nbtot = 0, nbin = 0, nbout = 0, d15fail = 0;
        std::vector<uint64_t> stabs;
        std::set<std::pair<Perm, uint32_t>> rawset;
        for (size_t i = 0; i < rem.size(); i++) {
            uint64_t id = rem[i];
            uint32_t cls = DK.cls_of_row(id / NC), c = id % NC;
            Perm p;
            unrank_even(rep[cls], p);
            int inl = 0;
            for (int m = 0; m < NU; m++) {
                uint32_t en = cls_of[rank_even(apply_move(m, p))];
                int Si = TB.sinv[en >> 24];
                uint32_t y = MV(TB.conj[Si][m])[SY(Si)[c]];
                int64_t row2 = DK.row_of_cls(en & 0xFFFFFF);
                nbtot++;
                if (row2 < 0) { nbout++; continue; }
                if (DK.read_bit(cur, uint64_t(row2), y)) { inl++; nbin++; }
            }
            if (inl == 0) d15fail++;
            raw15 += weight(cls);
            stabs.push_back(stab_size(cls));
            for (int s = 0; s < NS; s++) rawset.insert({apply_sym(s, p), SY(s)[c]});
            o << (i ? "," : "") << "\n  {\"class\": " << cls << ", \"rep_psi\": " << perm_json(p)
              << ", \"center3\": " << key_json(c) << ", \"stab\": " << stab_size(cls) << ", \"raw\": " << weight(cls)
              << ", \"neighbours_in_layer" << disk_last << "\": " << inl << "}";
        }
        o << "\n ],\n \"" << pfx << "_raw_states\": [";
        size_t k = 0;
        for (auto& pr : rawset) {
            auto& key = TB.keys[pr.second];
            o << (k++ ? "," : "") << "\n  [";
            for (int i = 0; i < 12; i++) o << int(pr.first[i]) << ", ";
            o << key[0] << ", " << key[1] << ", " << key[2] << ", " << key[3] << "]";
        }
        o << "\n ]";
        std::sort(stabs.begin(), stabs.end());
        // single-bit reader sanity: cells known to be in / not in the last layer
        int rb_ok = 0, rb_n = 0;
        for (uint64_t id : last_layer_sample) { rb_n++; rb_ok += DK.read_bit(cur, id / NC, id % NC); }
        for (uint64_t id : rem) { rb_n++; rb_ok += !DK.read_bit(cur, id / NC, id % NC); }
        o << ",\n \"" << pfx << "_checks\": {\"neighbours_checked\": " << nbtot << ", \"neighbours_in_last_layer\": "
          << nbin << ", \"neighbours_outside_window\": " << nbout << ", \"strict_maxima\": "
          << (nbin == nbtot ? "true" : "false") << ", \"stab_sizes\": " << cells_json(stabs)
          << ", \"raw_states_distinct\": " << rawset.size() << ", \"raw_weight_sum\": " << raw15
          << ", \"bit_reader_sanity\": \"" << rb_ok << "/" << rb_n << "\"";
        if (strict) o << ", \"unvisited_after_15\": 0";
        o << "}";
        EXTRA += o.str();
        check("bit_reader_sanity", rb_ok == rb_n && rb_n == 10);
        if (strict) {
            check("depth15_strict_maxima_145", nbtot == 145 && nbin == 145);
            check("depth15_stabs_11222", stabs == std::vector<uint64_t>{1, 1, 2, 2, 2});
            check("depth15_raw_56", rawset.size() == 56 && raw15 == 56);
            LayerRec R(15);
            R.cells = last_step.ucount;
            R.raw = raw15;
            R.method = "remaining-unvisited";
            R.dchecked = last_step.ucount;
            R.dfail = d15fail;
            R.wall = now() - t;
            record_layer(R);
        }  // (smoke: the sample is not stabiliser-closed, so raw_states_distinct need not equal raw_weight_sum)
    }
    DK.close_all(!CFG.keep);
    if (!ALL_OK) fail("checks failed");
    write_json("PASS");
    say("PASS, peak RSS %.2f GiB, io read %.1f GB written %.1f GB in %.0fs", peak_rss() / 1073741824.0,
         DK.io_read / 1e9, DK.io_written / 1e9, DK.io_s);
    return 0;
}
