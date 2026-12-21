// E030-C1 d11_residual_cert: primal (residual) certificate producer for depth-11 OBTM classes that the dual anchors
// cannot close (FALLBACK_RESIDUAL of src/e030/d11_dual_v2.cpp), adapted from src/e029/d12_peel_cert.cpp (E029-C2).
// Coverage (sigtab-free, E028 route: r54 literal moves + the OBTM depth nib + G4's clean G4OBTM1 table):
//   11 + SS6_complete : every 11-move strictly descending path to a literal target, phi = L o rho_t with full bit
//                       parity(x0) ^ parity(phi) = 0, covers phi(g) for g in SS6_complete(code);
//   12 + SS5          : every 12-move path to a literal target (from depth 11 such a path has exactly one sideways step,
//                       a move that keeps the depth, at any of its 12 positions, and 11 descending moves), same bit rule,
//                       covers phi(g) for g in SS5(code).
// Levels: A_d = (state, label) records reached by pure descent, S_d = records whose path used its sideways step;
// S_d = descend(S_{d+1}) u sideways(A_d), for d = 11..0.  R = canonical balanced masks not covered.  PIG iff
// |R| < 1,024, otherwise Jacobi double-exchange peeling with the E014 local rule (src/e014/unsat_pc.hpp), exactly as
// E029-C2.  Certificate "G4D11R1\0", per row: u64 id, u8 verdict (1 PIG, 2 PEEL), u32 |R|, u16 rounds, then per round
// u8 kind, u32 count, u32 nbytes, delta-LEB128 sorted canonical masks (the G4D12C1 row layout).  Independent checker:
// src/e030/d11_residual_verify.cpp.
//
//   d11_residual_cert <nib> <ss6c_d6_dir> <ss5_d5_dir> <clean_tab> <ids_file> <threads> <node_cap> <out.json>
//   (env E30_SIGDUMP=<prefix>: diagnostics, the admitted signature list of each row to <prefix>_<id>.txt)
#include "../../build/e029/d12_indep.inc"
#include "../../src/e014/unsat_pc.hpp"
// explicit standard headers (E035: no reliance on transitive includes; Linux GCC / Clang)
#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <exception>
#include <fstream>
#include <map>
#include <memory>
#include <mutex>
#include <set>
#include <sstream>
#include <string>
#include <thread>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace p30 {
using namespace c28;

void put_varint(std::string& o, u32 v) { while (v >= 128) { o.push_back(char(0x80 | (v & 127))); v >>= 7; } o.push_back(char(v)); }
std::string encode(const std::vector<u32>& s) {  // sorted
  std::string o;
  u32 prev = 0;
  for (u32 x : s) { put_varint(o, x - prev); prev = x; }
  return o;
}

struct PRow {
  u64 id = 0;
  int parity = 0;
  std::string v;
  u64 R = 0, sigs = 0, sigs11 = 0, sigs12 = 0, sigs_b1 = 0, core = 0, rounds = 0, checks = 0;
  std::vector<u64> removed;
  std::string cert;
  double ms = 0, ms_res = 0, ms_peel = 0;
};

std::vector<u32> g_canon;  // all canonical balanced masks (bit 23 clear, 12 bits)

// residual of a depth-11 row id; F[ci] = SS6_complete(code) for 11-move signatures, F[6 + ci] = SS5(code) for 12-move
// signatures; false on ENUM_CAP
bool residual(const Ctx& X, const Table& tab, const std::array<std::vector<u32>, 12>& F, u64 id, size_t cap, PRow& o, upc::MaskSet& R) {
  const EnhancedState x0 = X.idx->representative(id);
  need(X.idx->dense_id(x0) == id && X.depth(id) == 11, "row is not a depth-11 class");
  o.parity = x0.parity;
  using Level = std::unordered_map<Key, std::pair<EnhancedState, std::unordered_set<L24, LH>>, KeyH>;
  Level A, S;
  L24 I;
  for (int i = 0; i < 24; ++i) I[i] = u8(i);
  A[{x0.a, x0.b, x0.c, x0.parity}] = {x0, {I}};
  auto step = [&](const Level& from, Level& to, int dto) {
    u64 nn = 0;
    for (auto& kv : from) {
      const EnhancedState& s = kv.second.first;
      for (int m = 0; m < 36; ++m) {
        const EnhancedState z = X.mv.literal_move(s, m);
        if (X.depth(X.idx->dense_id(z)) != dto) continue;
        auto& slot = to[{z.a, z.b, z.c, z.parity}];
        slot.first = z;
        for (const L24& L : kv.second.second) {
          L24 L2;
          for (int i = 0; i < 24; ++i) L2[i] = L[tab.LM[m][i]];
          nn += slot.second.insert(L2).second;
        }
      }
    }
    return nn;
  };
  for (int d = 11; d >= 0; --d) {
    u64 ns = step(A, S, d);  // the sideways step taken at depth d (into S_d)
    if (d == 0) break;
    Level A2, S2;
    const u64 na = step(A, A2, d - 1);
    ns = step(S, S2, d - 1);
    if (na + ns > cap) return false;
    A.swap(A2);
    S.swap(S2);
  }
  std::set<std::pair<int, L24>> sig;
  for (int fam = 0; fam < 2; ++fam)
    for (auto& kv : fam == 0 ? A : S) {
      const int t = tab.target_of(raw_encode(kv.second.first));
      need(t >= 0, "depth-0 state is not a literal target");
      for (const L24& L : kv.second.second) {
        L24 phi;
        for (int i = 0; i < 24; ++i) phi[i] = L[tab.rho[t][i]];
        if ((x0.parity ^ perm_parity(phi.data())) != 0) { ++o.sigs_b1; continue; }
        int ci = -1;
        for (int k = 0; k < 6; ++k) if (kCode[k] == tab.code[t]) ci = k;
        need(ci >= 0, "target code");
        sig.insert({6 * fam + ci, phi});
      }
    }
  o.sigs = sig.size();
  for (const auto& s : sig) (s.first < 6 ? o.sigs11 : o.sigs12) += 1;
  if (const char* dp = std::getenv("E30_SIGDUMP")) {  // diagnostics: "<fam> <code> phi[24]" per admitted signature
    std::ofstream f(std::string(dp) + "_" + std::to_string(id) + ".txt");
    for (const auto& s : sig) {
      f << (s.first < 6 ? 11 : 12) << " " << kCode[s.first % 6];
      for (int i = 0; i < 24; ++i) f << " " << int(s.second[i]);
      f << "\n";
    }
  }
  upc::MaskSet C;
  for (const auto& s : sig) {
    const MaskMap P(s.second.data());
    for (u32 g : F[s.first]) C.set2(P(g));
  }
  for (u32 h : g_canon) if (!C.test(h)) R.set2(h);
  o.R = 0;
  for (u32 h : g_canon) o.R += R.test(h);
  return true;
}

void peel_cert(PRow& o, upc::MaskSet& R) {
  std::string& c = o.cert;
  c.append(reinterpret_cast<const char*>(&o.id), 8);
  if (o.R < 1024) {
    o.v = "PIG";
    c.push_back(char(1));
    const u32 r32 = u32(o.R);
    c.append(reinterpret_cast<const char*>(&r32), 4);
    const uint16_t z = 0;
    c.append(reinterpret_cast<const char*>(&z), 2);
    o.core = o.R;
    return;
  }
  std::vector<u32> work;
  for (u32 h : g_canon) if (R.test(h)) work.push_back(h);
  u64 alive = work.size();
  std::string body;
  uint16_t rounds = 0;
  while (true) {
    if (alive < 1024) break;
    std::vector<u32> rem;
    for (u32 h : work) if (R.test(h) && !upc::survives(R, h)) rem.push_back(h);
    o.checks += work.size();
    if (rem.empty()) break;
    ++rounds;
    for (u32 h : rem) R.clr2(h);
    alive -= rem.size();
    o.removed.push_back(rem.size());
    std::sort(rem.begin(), rem.end());
    // the shorter of (removed, alive after the round)
    std::vector<u32> list;
    uint8_t kind = 1;
    if (alive < rem.size()) {
      kind = 0;
      for (u32 h : g_canon) if (R.test(h)) list.push_back(h);
    } else {
      list = rem;
    }
    const std::string enc = encode(list);
    body.push_back(char(kind));
    const u32 cnt = u32(list.size()), nb = u32(enc.size());
    body.append(reinterpret_cast<const char*>(&cnt), 4);
    body.append(reinterpret_cast<const char*>(&nb), 4);
    body += enc;
    // dirty = alive double-exchange neighbours of the removed masks
    upc::MaskSet dirty;
    for (u32 h : rem) {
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
    work.clear();
    for (u32 i = 0; i < (1u << 17); ++i)
      for (u64 x = dirty.w[i]; x; x &= x - 1) work.push_back(64 * i + std::countr_zero(x));
  }
  o.rounds = rounds;
  o.core = alive;
  o.v = alive < 1024 ? "PEEL" : "CORE_NONEMPTY";
  c.push_back(char(alive < 1024 ? 2 : 0));
  const u32 r32 = u32(o.R);
  c.append(reinterpret_cast<const char*>(&r32), 4);
  c.append(reinterpret_cast<const char*>(&rounds), 2);
  c += body;
}
}  // namespace p30

int main(int argc, char** argv) {
  using namespace c28;
  using namespace p30;
  try {
    need(argc == 9, "usage: d11_residual_cert <nib> <ss6c_d6_dir> <ss5_d5_dir> <clean_tab> <ids_file> <threads> <node_cap> <out.json>");
    const double T0 = tnow();
    const std::string nibp = argv[1], d6 = argv[2], d5 = argv[3], tabp = argv[4], idsp = argv[5], outp = argv[8];
    const int th = std::stoi(argv[6]);
    const size_t cap = std::stoull(argv[7]);
    for (int a = 1; a < 6; ++a) {
      const std::string s = argv[a];
      need(s.find("byun") == std::string::npos && s.find("sigtab") == std::string::npos && s.find("third_party") == std::string::npos,
           "refusing a byun / sigtab / third_party data path");
    }
    static ip::Ranker rk;
    ip::RK = &rk;
    const Table tab(tabp);
    Ctx X;
    X.sym = enumerate_symmetries();
    for (const auto& s : X.sym) X.tr.emplace_back(s);
    X.ai = std::make_unique<AOrbitIndex>(X.sym, X.tr);
    X.idx = std::make_unique<DenseFullOrbitIndex>(X.tr, *X.ai);
    X.ncls = X.idx->total_orbits;
    int lm_eq = 0;
    for (int m = 0; m < 36; ++m) {
      Permutation w;
      for (int i = 0; i < 24; ++i) w[i] = u8(i);
      move_edges(w, m);
      bool e = true;
      for (int i = 0; i < 24; ++i) e &= tab.LM[m][i] == w[i];
      lm_eq += e;
    }
    need(lm_eq == 36, "LM differs from r54 move_edges");
    X.nib.reset(new u8[(X.ncls + 1) / 2]);
    {
      std::ifstream f(nibp, std::ios::binary);
      f.read(reinterpret_cast<char*>(X.nib.get()), std::streamsize((X.ncls + 1) / 2));
      need(bool(f) && f.gcount() == std::streamsize((X.ncls + 1) / 2), "nib read");
    }
    for (u32 g = (1u << 12) - 1; g < (1u << 23);) {
      g_canon.push_back(g);
      const u32 c = g & (0u - g), r = g + c;
      g = (((r ^ g) >> 2) / c) | r;
    }
    need(g_canon.size() == ip::NCAN, "canonical mask count");
    std::array<std::vector<u32>, 12> F;
    for (int k = 0; k < 6; ++k) {
      F[k] = ip::load_family(d6 + "/good_masks_code" + std::to_string(kCode[k]) + ".txt");
      F[6 + k] = ip::load_family(d5 + "/good_masks_code" + std::to_string(kCode[k]) + ".txt");
    }
    std::vector<u64> ids;
    {
      std::ifstream f(idsp);
      need(bool(f), "ids file");
      for (u64 x; f >> x;) ids.push_back(x);
    }
    std::ostringstream js;
    js << "{\"tool\":\"d11_residual_cert (src/e030/d11_residual_cert.cpp: clean-room 11+SS6_complete u 12+SS5 residual + E014 upc::survives Jacobi peel, per-round witness lists)\""
       << ",\"rows\":" << ids.size() << ",\"threads\":" << th << ",\"node_cap\":" << cap << ",\"setup_s\":" << tnow() - T0;
    std::vector<PRow> outs(ids.size());
    std::atomic<size_t> next{0};
    std::mutex mu;
    std::ofstream rj(outp + ".rows.jsonl");
    std::ofstream cf(outp + ".cert", std::ios::binary);
    cf.write("G4D11R1\0", 8);
    std::vector<std::thread> pool;
    const double w0 = tnow();
    for (int t = 0; t < th; ++t)
      pool.emplace_back([&] {
        for (size_t q; (q = next++) < ids.size();) {
          PRow o;
          o.id = ids[q];
          timespec a0, a1, a2;
          clock_gettime(CLOCK_THREAD_CPUTIME_ID, &a0);
          upc::MaskSet R;
          const bool ok = residual(X, tab, F, o.id, cap, o, R);
          clock_gettime(CLOCK_THREAD_CPUTIME_ID, &a1);
          if (ok) peel_cert(o, R);
          else o.v = "ENUM_CAP";
          clock_gettime(CLOCK_THREAD_CPUTIME_ID, &a2);
          o.ms_res = 1000 * ((a1.tv_sec - a0.tv_sec) + 1e-9 * (a1.tv_nsec - a0.tv_nsec));
          o.ms_peel = 1000 * ((a2.tv_sec - a1.tv_sec) + 1e-9 * (a2.tv_nsec - a1.tv_nsec));
          o.ms = o.ms_res + o.ms_peel;
          std::lock_guard<std::mutex> lk(mu);
          if (o.v == "PIG" || o.v == "PEEL") { cf.write(o.cert.data(), std::streamsize(o.cert.size())); cf.flush(); }  // flushed per row: a guard kill leaves only complete records
          rj << "{\"id\":" << o.id << ",\"parity\":" << o.parity << ",\"v\":\"" << o.v << "\",\"R\":" << o.R << ",\"sigs\":" << o.sigs << ",\"sigs11\":" << o.sigs11 << ",\"sigs12\":" << o.sigs12 << ",\"sigs_b1\":"
             << o.sigs_b1 << ",\"core\":" << o.core << ",\"rounds\":" << o.rounds << ",\"checks\":" << o.checks << ",\"removed_per_round\":[";
          for (size_t i = 0; i < o.removed.size(); ++i) rj << (i ? "," : "") << o.removed[i];
          rj << "],\"cert_bytes\":" << o.cert.size() << ",\"ms\":" << o.ms << ",\"ms_res\":" << o.ms_res << ",\"ms_peel\":" << o.ms_peel << "}" << std::endl;
          outs[q].v = o.v;
        }
      });
    for (auto& p : pool) p.join();
    std::map<std::string, u64> cnt;
    for (const auto& o : outs) ++cnt[o.v];
    js << ",\"counts\":{";
    bool first = true;
    for (auto& kv : cnt) { js << (first ? "" : ",") << "\"" << kv.first << "\":" << kv.second; first = false; }
    js << "},\"wall_rows_s\":" << tnow() - w0 << ",\"wall_s\":" << tnow() - T0 << ",\"status\":\"DONE\"}";
    std::ofstream(outp) << js.str() << "\n";
    std::printf("%s\n", js.str().c_str());
    return 0;
  } catch (const std::exception& e) {
    std::fprintf(stderr, "FATAL %s\n", e.what());
    return 1;
  }
}
