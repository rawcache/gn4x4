// E024 peel_cert: bt7_pc's double-exchange core peeling (src/e014/unsat_pc.hpp, upc::survives, unchanged) on one
// family file, with an optional peel-order certificate and an optional wall-time cap.
//
//   prove <family.txt> <threads> <max_wall_s|0> <out.json> [--dump-cert <cert.bin>]
//
// Residual R = canonical balanced masks (bit 23 clear, popcount 12; 1,352,078) outside the family.  Rounds are the
// Jacobi rounds of upc::peel: round r checks its work list against R_r (the alive set at the start of the round; R is
// changed only after every thread has finished), removes the masks that do not survive, and the next work list is the
// set of alive double-exchange neighbours of the removed masks.  The removed set of each round is therefore independent
// of the thread count; it is written sorted.  Early stop when fewer than 1,024 canonical masks are alive at the start of
// a round (bt7_pc prove), so |core| < 1,024 => UNSAT_PC.  With max_wall_s > 0 a run that hits the cap is TIMEOUT
// (UNKNOWN; every removal made is individually sound).
//
// Certificate (little-endian):
//   ASCII header line: "E024PEELCERT 2 family_sha256=<64 hex> family_size=<n> initial_residual=<n> rounds=<k>
//                       final_core=<n> early_stop=<0|1>\n"
//   then per round: u32 count, then per removed canonical mask (ascending): u32 mask, u16 nsteps, nsteps x u16 step;
//   then u32 0xFFFFFFFF, u32 core count, the core masks (ascending).
// Elimination witness of a removed mask h (S = its 12 set bits, T = the other 12, edges (i, j) = (S[i], T[j])): an
// ordered list of edge deletions, step = (12 i + j) * 13 + k, starting from all 144 edges live:
//   k < 12  support: no live edge (k, j2), j2 != j, is compatible with (i, j) (h^S[i]^T[j]^S[k]^T[j2] not in R);
//   k = 12  matching: the live edges compatible with (i, j) have no perfect matching of (S - i) x (T - j);
// after the last step the live edge graph has no perfect matching (in particular, an empty row).  Every step is
// checked by the verifier against the current R, so the witness proves that h does not survive.  The witness is
// found by: a direct row kill (each edge of one row fails support against all-live rows: 12 steps) if one exists,
// else the logged survives() deletion order, stopped as soon as the live graph loses its perfect matching.
#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <functional>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

#include "../e014/unsat_pc.hpp"
// explicit standard headers (E035: no reliance on transitive includes; Linux GCC / Clang)
#include <cstddef>
#include <cstdint>
#include <exception>
#include <utility>

namespace {
using upc::u32;
using upc::u64;

[[noreturn]] void die(const std::string& s) { throw std::runtime_error(s); }

// SHA-256 (FIPS 180-4), for the family hash written into the certificate header
struct Sha256 {
  u32 h[8] = {0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19};
  unsigned char buf[64];
  size_t bl = 0;
  u64 len = 0;
  static u32 rotr(u32 x, int n) { return (x >> n) | (x << (32 - n)); }
  void block(const unsigned char* p) {
    static const u32 k[64] = {
        0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5, 0xd807aa98, 0x12835b01,
        0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174, 0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc,
        0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da, 0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147,
        0x06ca6351, 0x14292967, 0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85,
        0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070, 0x19a4c116, 0x1e376c08,
        0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3, 0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208,
        0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2};
    u32 w[64];
    for (int i = 0; i < 16; ++i) w[i] = u32(p[4 * i]) << 24 | u32(p[4 * i + 1]) << 16 | u32(p[4 * i + 2]) << 8 | p[4 * i + 3];
    for (int i = 16; i < 64; ++i) {
      const u32 s0 = rotr(w[i - 15], 7) ^ rotr(w[i - 15], 18) ^ (w[i - 15] >> 3);
      const u32 s1 = rotr(w[i - 2], 17) ^ rotr(w[i - 2], 19) ^ (w[i - 2] >> 10);
      w[i] = w[i - 16] + s0 + w[i - 7] + s1;
    }
    u32 a = h[0], b = h[1], c = h[2], d = h[3], e = h[4], f = h[5], g = h[6], hh = h[7];
    for (int i = 0; i < 64; ++i) {
      const u32 t1 = hh + (rotr(e, 6) ^ rotr(e, 11) ^ rotr(e, 25)) + ((e & f) ^ (~e & g)) + k[i] + w[i];
      const u32 t2 = (rotr(a, 2) ^ rotr(a, 13) ^ rotr(a, 22)) + ((a & b) ^ (a & c) ^ (b & c));
      hh = g; g = f; f = e; e = d + t1; d = c; c = b; b = a; a = t1 + t2;
    }
    h[0] += a; h[1] += b; h[2] += c; h[3] += d; h[4] += e; h[5] += f; h[6] += g; h[7] += hh;
  }
  void add(const unsigned char* p, size_t n) {
    len += n;
    while (n) {
      const size_t t = std::min(n, 64 - bl);
      std::memcpy(buf + bl, p, t);
      bl += t; p += t; n -= t;
      if (bl == 64) { block(buf); bl = 0; }
    }
  }
  std::string hex() {
    const u64 bits = len * 8;
    const unsigned char one = 0x80, zero = 0;
    add(&one, 1);
    while (bl != 56) add(&zero, 1);
    unsigned char lb[8];
    for (int i = 0; i < 8; ++i) lb[i] = (unsigned char)(bits >> (56 - 8 * i));
    add(lb, 8);
    char out[65];
    for (int i = 0; i < 8; ++i) std::snprintf(out + 8 * i, 9, "%08x", h[i]);
    return std::string(out, 64);
  }
};

std::vector<u32> load_family(const std::string& path, std::string& sha) {
  std::ifstream f(path, std::ios::binary);
  if (!f) die("missing family " + path);
  std::stringstream ss;
  ss << f.rdbuf();
  const std::string raw = ss.str();
  Sha256 H;
  H.add(reinterpret_cast<const unsigned char*>(raw.data()), raw.size());
  sha = H.hex();
  std::vector<u32> v;
  std::istringstream is(raw);
  std::string l;
  while (std::getline(is, l)) {
    if (l.empty() || l[0] == '#') continue;
    const u32 m = u32(std::stoul(l, nullptr, 16));
    if (std::popcount(m) != 12 || (m >> 23)) die("family mask not canonical balanced");
    v.push_back(m);
  }
  std::sort(v.begin(), v.end());
  if (std::adjacent_find(v.begin(), v.end()) != v.end()) die("duplicate family mask");
  return v;
}

void put32(std::ofstream& o, u32 x) {
  unsigned char b[4] = {(unsigned char)x, (unsigned char)(x >> 8), (unsigned char)(x >> 16), (unsigned char)(x >> 24)};
  o.write(reinterpret_cast<const char*>(b), 4);
}
void put16(std::ofstream& o, uint16_t x) {
  unsigned char b[2] = {(unsigned char)x, (unsigned char)(x >> 8)};
  o.write(reinterpret_cast<const char*>(b), 2);
}

// elimination witness of h against R (see the header); returns false if h survives (no witness)
bool witness(const upc::MaskSet& R, u32 h, std::vector<uint16_t>& steps) {
  steps.clear();
  int s[12], t[12], ns = 0, nt = 0;
  for (int b = 0; b < 24; ++b) { if (h >> b & 1) s[ns++] = b; else t[nt++] = b; }
  if (ns != 12) return false;
  uint16_t comp[144][12];
  for (int i = 0; i < 12; ++i)
    for (int j = 0; j < 12; ++j) {
      const u32 he = h ^ (1u << s[i]) ^ (1u << t[j]);
      for (int i2 = 0; i2 < 12; ++i2) {
        uint16_t m = 0;
        if (i2 != i) {
          const u32 h2 = he ^ (1u << s[i2]);
          for (int j2 = 0; j2 < 12; ++j2) if (j2 != j && R.test(h2 ^ (1u << t[j2]))) m |= uint16_t(1u << j2);
        }
        comp[12 * i + j][i2] = m;
      }
    }
  // direct row kill
  for (int i = 0; i < 12; ++i) {
    int k[12];
    bool all = true;
    for (int j = 0; j < 12 && all; ++j) {
      k[j] = -1;
      for (int i2 = 0; i2 < 12 && k[j] < 0; ++i2) if (i2 != i && !comp[12 * i + j][i2]) k[j] = i2;
      all = k[j] >= 0;
    }
    if (all) {
      for (int j = 0; j < 12; ++j) steps.push_back(uint16_t((12 * i + j) * 13 + k[j]));
      return true;
    }
  }
  uint16_t row[12];
  for (int i = 0; i < 12; ++i) row[i] = 0xFFF;
  // the verifier's replay rule (same as scripts/e024_verify_peel_cert.py witness_ok), used to self-check pruning
  auto replay = [&](const std::vector<uint16_t>& st) -> bool {
    uint16_t rw[12];
    for (int i = 0; i < 12; ++i) rw[i] = 0xFFF;
    for (uint16_t x : st) {
      const int e = x / 13, k = x % 13, i = e / 12, j = e % 12;
      if (!(rw[i] >> j & 1)) return false;
      const uint16_t* cr = comp[e];
      if (k < 12) {
        if (k == i || (cr[k] & rw[k])) return false;
      } else {
        uint16_t sub[12];
        bool ok = true;
        for (int i2 = 0; i2 < 12 && ok; ++i2) {
          if (i2 == i) continue;
          sub[i2] = cr[i2] & rw[i2];
          ok = sub[i2] != 0;
        }
        if (ok && upc::perfect(sub, uint16_t(0xFFF & ~(1u << i)), uint16_t(0xFFF & ~(1u << j)))) return false;
      }
      rw[i] &= uint16_t(~(1u << j));
    }
    for (int i = 0; i < 12; ++i) if (!rw[i]) return true;
    return !upc::perfect(rw, 0xFFF, 0xFFF);
  };
  // backward pruning: keep only the deletions the final contradiction depends on (empty row, or a Hall violator X
  // with |N(X)| < |X|; a support step needs the earlier deletions of the compatible edges in its row k; a matching
  // step conservatively needs every earlier deletion); falls back to the full log if the pruned list fails replay
  auto finish = [&]() -> bool {
    const size_t n = steps.size();
    std::vector<char> need(n, 0);
    int del_at[144];
    for (int e = 0; e < 144; ++e) del_at[e] = -1;
    for (size_t q = 0; q < n; ++q) del_at[steps[q] / 13] = int(q);
    int er = -1;
    for (int i = 0; i < 12 && er < 0; ++i) if (!row[i]) er = i;
    if (er >= 0) {
      for (int j = 0; j < 12; ++j) need[del_at[12 * er + j]] = 1;
    } else {
      int mc[12], mr[12];
      for (int i = 0; i < 12; ++i) mc[i] = mr[i] = -1;
      std::function<bool(int, uint16_t&)> aug = [&](int r, uint16_t& seen) -> bool {
        for (uint16_t cc = row[r] & ~seen; cc; cc &= cc - 1) {
          const int c = std::countr_zero(cc);
          if (seen >> c & 1) continue;
          seen |= uint16_t(1u << c);
          if (mc[c] < 0 || aug(mc[c], seen)) { mc[c] = r; mr[r] = c; return true; }
        }
        return false;
      };
      for (int r = 0; r < 12; ++r) { uint16_t seen = 0; aug(r, seen); }
      int r0 = -1;
      for (int r = 0; r < 12 && r0 < 0; ++r) if (mr[r] < 0) r0 = r;
      if (r0 < 0) return true;  // cannot happen (dead() said no perfect matching); keep the full log
      uint16_t X = uint16_t(1u << r0), Cs = 0;
      for (bool grow = true; grow;) {
        grow = false;
        for (int x = 0; x < 12; ++x)
          if (X >> x & 1)
            for (uint16_t cc = row[x] & ~Cs; cc; cc &= cc - 1) {
              const int c = std::countr_zero(cc);
              Cs |= uint16_t(1u << c);
              if (mc[c] >= 0 && !(X >> mc[c] & 1)) X |= uint16_t(1u << mc[c]);
              grow = true;
            }
      }
      for (int x = 0; x < 12; ++x)
        if (X >> x & 1)
          for (int c = 0; c < 12; ++c)
            if (!(Cs >> c & 1)) { if (del_at[12 * x + c] < 0) return true; need[del_at[12 * x + c]] = 1; }
    }
    for (size_t q = n; q-- > 0;) {
      if (!need[q]) continue;
      const int e = steps[q] / 13, k = steps[q] % 13;
      if (k < 12) {
        for (int j2 = 0; j2 < 12; ++j2)
          if (comp[e][k] >> j2 & 1) {
            const int d = del_at[12 * k + j2];
            if (d >= 0 && size_t(d) < q) need[d] = 1;
          }
      } else {
        for (size_t p = 0; p < q; ++p) need[p] = 1;
      }
    }
    std::vector<uint16_t> pr;
    for (size_t q = 0; q < n; ++q) if (need[q]) pr.push_back(steps[q]);
    if (replay(pr)) steps.swap(pr);
    else if (!replay(steps)) return false;
    return true;
  };
  auto dead = [&]() {
    for (int i = 0; i < 12; ++i) if (!row[i]) return true;
    return !upc::perfect(row, 0xFFF, 0xFFF);
  };
  // support-only sweeps, then full sweeps; stop as soon as the live graph has no perfect matching
  for (int phase = 0; phase < 2; ++phase)
    for (bool changed = true; changed;) {
      changed = false;
      for (int i = 0; i < 12; ++i)
        for (uint16_t jj = row[i]; jj; jj &= jj - 1) {
          const int j = std::countr_zero(jj);
          const uint16_t* cr = comp[12 * i + j];
          int k = -1;
          uint16_t sub[12];
          for (int i2 = 0; i2 < 12 && k < 0; ++i2) {
            if (i2 == i) continue;
            sub[i2] = cr[i2] & row[i2];
            if (!sub[i2]) k = i2;
          }
          if (k < 0 && phase == 1 && !upc::perfect(sub, uint16_t(0xFFF & ~(1u << i)), uint16_t(0xFFF & ~(1u << j)))) k = 12;
          if (k >= 0) {
            row[i] &= uint16_t(~(1u << j));
            changed = true;
            steps.push_back(uint16_t((12 * i + j) * 13 + k));
            if (!row[i] || dead()) return finish();
          }
        }
      if (dead()) return finish();
    }
  return false;
}
}  // namespace

int main(int argc, char** argv) {
  try {
    if (argc < 6 || std::string(argv[1]) != "prove")
      die("usage: peel_cert prove <family.txt> <threads> <max_wall_s|0> <out.json> [--dump-cert <cert.bin>]");
    const std::string famp = argv[2], outp = argv[5];
    const int T = std::stoi(argv[3]);
    const double max_wall = std::stod(argv[4]);
    std::string certp;
    if (argc == 8 && std::string(argv[6]) == "--dump-cert") certp = argv[7];
    else if (argc != 6) die("bad arguments");
    std::string sha;
    const auto fam = load_family(famp, sha);
    upc::MaskSet in, R;
    for (u32 h : fam) in.set2(h);
    u64 ncanon = 0;
    for (u32 h = 0; h < (1u << 23); ++h)
      if (std::popcount(h) == 12) { ++ncanon; if (!in.test(h)) R.set2(h); }
    if (ncanon != 1352078) die("canonical balanced count");
    // upc::peel with the per-round removed sets recorded
    const auto t0 = std::chrono::steady_clock::now();
    std::vector<u32> work = R.canonical_list();
    const u64 initial = work.size();
    u64 alive = initial, checks = 0;
    bool early = false, tout = false;
    std::vector<std::vector<u32>> rounds;
    std::vector<std::vector<std::vector<uint16_t>>> witnesses;
    std::vector<u64> wsteps;
    u64 wmax = 0;
    while (!work.empty()) {
      if (alive < 1024) { early = true; break; }
      std::vector<std::vector<u32>> rem(T);
      std::atomic<bool> to{false};
      std::atomic<size_t> next{0};
      std::vector<std::thread> ws;
      for (int t = 0; t < T; ++t)
        ws.emplace_back([&, t] {
          for (size_t i; (i = next.fetch_add(256)) < work.size();) {
            if (max_wall > 0 && std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count() > max_wall) {
              to = true;
              break;
            }
            for (size_t q = i; q < std::min(work.size(), i + 256); ++q)
              if (R.test(work[q]) && !upc::survives(R, work[q])) rem[t].push_back(work[q]);
          }
        });
      for (auto& w : ws) w.join();
      checks += work.size();
      std::vector<u32> all;
      for (auto& v : rem) all.insert(all.end(), v.begin(), v.end());
      std::sort(all.begin(), all.end());
      if (!certp.empty() && !all.empty()) {  // witnesses against R_r (the round-start set), in parallel
        std::vector<std::vector<uint16_t>> wv(all.size());
        std::atomic<size_t> nx{0};
        std::atomic<bool> bad{false};
        std::vector<std::thread> wt;
        for (int t = 0; t < T; ++t)
          wt.emplace_back([&] {
            for (size_t q; (q = nx.fetch_add(64)) < all.size();)
              for (size_t z = q; z < std::min(all.size(), q + 64); ++z)
                if (!witness(R, all[z], wv[z])) bad = true;
          });
        for (auto& w : wt) w.join();
        if (bad) die("a removed mask has no elimination witness");
        u64 tot = 0, direct = 0, mx = 0;
        for (auto& w : wv) { tot += w.size(); direct += w.size() == 12 && (w[0] % 13) < 12; mx = std::max<u64>(mx, w.size()); }
        wsteps.push_back(tot); wmax = std::max(wmax, mx);
        witnesses.push_back(std::move(wv));
      }
      for (u32 h : all) R.clr2(h);
      alive -= all.size();
      if (to) { tout = true; if (!all.empty()) rounds.push_back(all); break; }
      if (all.empty()) break;
      upc::MaskSet dirty;
      for (u32 h : all) {
        int s[12], t[12], ns = 0, nt = 0;
        for (int b = 0; b < 24; ++b) { if (h >> b & 1) s[ns++] = b; else t[nt++] = b; }
        for (int i = 0; i < 12; ++i)
          for (int i2 = i + 1; i2 < 12; ++i2)
            for (int j = 0; j < 12; ++j)
              for (int j2 = j + 1; j2 < 12; ++j2) {
                u32 x = h ^ (1u << s[i]) ^ (1u << s[i2]) ^ (1u << t[j]) ^ (1u << t[j2]);
                if (x >> 23) x ^= upc::FULL24;
                if (R.test(x)) dirty.w[x >> 6] |= 1ull << (x & 63);
              }
      }
      rounds.push_back(std::move(all));
      work.clear();
      for (u32 i = 0; i < (1u << 17); ++i)
        for (u64 x = dirty.w[i]; x; x &= x - 1) work.push_back(64 * i + std::countr_zero(x));
    }
    const std::vector<u32> core = R.canonical_list();
    const double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    if (core.size() != alive) die("alive count");
    const char* verdict = tout ? "TIMEOUT" : (core.size() < 1024 ? "UNSAT_PC" : "CORE_NONEMPTY");
    std::ostringstream js;
    js << "{\"tool\":\"peel_cert prove (upc::survives of src/e014/unsat_pc.hpp)\",\"family\":\"" << famp << "\",\"family_sha256\":\""
       << sha << "\",\"family_size\":" << fam.size() << ",\"threads\":" << T << ",\"max_wall_s\":" << max_wall
       << ",\"peel\":{\"initial_residual\":" << initial << ",\"core\":" << core.size() << ",\"rounds\":" << rounds.size()
       << ",\"mask_checks\":" << checks << ",\"early_stop_lt_1024\":" << (early ? "true" : "false")
       << ",\"timed_out\":" << (tout ? "true" : "false") << ",\"removed_per_round\":[";
    for (size_t r = 0; r < rounds.size(); ++r) js << (r ? "," : "") << rounds[r].size();
    js << "],\"wall_s\":" << wall << "},\"verdict\":\"" << verdict << "\"";
    if (!certp.empty()) {
      std::ofstream o(certp, std::ios::binary);
      std::ostringstream hd;
      hd << "E024PEELCERT 2 family_sha256=" << sha << " family_size=" << fam.size() << " initial_residual=" << initial
         << " rounds=" << rounds.size() << " final_core=" << core.size() << " early_stop=" << (early ? 1 : 0) << "\n";
      o << hd.str();
      if (witnesses.size() != rounds.size()) die("witness rounds");
      for (size_t r = 0; r < rounds.size(); ++r) {
        put32(o, u32(rounds[r].size()));
        for (size_t z = 0; z < rounds[r].size(); ++z) {
          put32(o, rounds[r][z]);
          put16(o, uint16_t(witnesses[r][z].size()));
          for (uint16_t st : witnesses[r][z]) put16(o, st);
        }
      }
      put32(o, 0xFFFFFFFFu);
      put32(o, u32(core.size()));
      for (u32 h : core) put32(o, h);
      if (!o) die("cert write");
      js << ",\"cert\":\"" << certp << "\",\"witness_steps_per_round\":[";
      for (size_t r = 0; r < wsteps.size(); ++r) js << (r ? "," : "") << wsteps[r];
      js << "],\"witness_max_steps\":" << wmax;
    }
    js << "}";
    std::ofstream(outp) << js.str() << "\n";
    std::cout << js.str() << "\n";
    return 0;
  } catch (const std::exception& e) {
    std::cerr << "FATAL " << e.what() << "\n";
    return 1;
  }
}
