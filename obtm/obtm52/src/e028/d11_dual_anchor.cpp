// E028-B3 d11_dual_anchor: depth-11 closure by the dual (B-set) anchor.
// Engine: src/e026/d11_comb.cpp before main() (build/e027/d11_comb_engine.inc, included verbatim) for the OBTM state,
// the exact depth table (nib), the path enumeration (e26::enumerate) and the raw-endpoint signatures (sigs_o).  The
// 18 literal targets / LM come ONLY from G4's clean table (magic G4OBTM1, scripts/e028_gen_obtm_targets.py); the tool
// refuses any other table.  No sigtab, no Byun code/bsets/witnesses.
//
// Criterion (exact, the one PIG / PEEL certify): a row x0 is CLOSED iff for every wing pairing Q of the row frame and
// every legality bit s, the 1,024 legal cuts C(Q, s) meet the covered set (cuts h with phi^-1(h) in F(code) for some
// signature phi with legality bit b = 0 of an admitted path).  Dual: if phi1 is an 11-move code-46 signature (family
// SS6_complete(46)), every uncovered (Q, s) has phi1^-1(C(Q, s)) = C(P, s1) disjoint from SS6_complete(46), i.e. P in
// B(46, s1); so the candidates are exactly {(phi1(P), bit) : P in B(46, 0) u B(46, 1)}, and the row is CLOSED iff every
// candidate is killed:
//   phase 1  other code-46 11-move signatures phi2: killed iff phi2^-1(Q) (with its bit) is NOT in B(46) (hash lookup);
//   phase 2  11-move signatures of the other codes: killed iff some of the 1,024 cuts g of phi2^-1(Q) lies in
//            SS6_complete(code) (2^24-bit set closed under complement);
//   phase 3  12-move signatures (one sideways step, sides 1, 0, 2..6, family SS5(code), all codes): same 1,024-cut test.
// Status: CLOSED_C46_ONLY / CLOSED_11_MIXED / CLOSED_12_SS5 / OPEN (candidates survive) / FALLBACK_NO_C46 (no 11-move
// code-46 signature) / ENUM_CAP.  Per row it also records the distinct 11-move signatures per code (E028-B1) and, for
// rows without a code-46 11-move signature, the distinct code-46 12-move signatures.
// Self-tests (rows [0, n_self)): every candidate is uncovered by the anchor (1,024-cut test against SS6_complete(46));
// for every candidate x code-46 signature the hash verdict equals the 1,024-cut verdict; a mutated anchor (phi1 with
// two images swapped) must produce covered candidates.  On load every B(46) pairing is re-checked (no legal cut of its
// bit in SS6_complete(46)).
//
//   d11_dual_anchor bench <nib> <ss6c_d6_dir> <ss5_d5_dir> <clean_tab> <symtab> <b46_p0.u64> <b46_p1.u64> <threads>
//                         <n11> <seed> <row_lo> <row_hi> <n_self> <node_cap> <out.json>
//   (rows = e26::sample_rows(n11, seed)[row_lo, row_hi); per-row lines in <out.json>.rows.jsonl)
#include "../../build/e027/d11_comb_engine.inc"

#include <mutex>
// explicit standard headers (E035: no reliance on transitive includes; Linux GCC / Clang)
#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace da {
using namespace e13;
using namespace o15;
using e26::End;
using e26::quant;
using P24 = std::array<uint8_t, 24>;
constexpr u32 F24 = 0xFFFFFFu;

struct Bits24 {  // 2^24-bit set, closed under complement
  std::vector<u64> w;
  Bits24() : w(1u << 18, 0) {}
  void add(u32 h) { w[h >> 6] |= 1ull << (h & 63); h ^= F24; w[h >> 6] |= 1ull << (h & 63); }
  bool has(u32 h) const { return w[h >> 6] >> (h & 63) & 1; }
};

int cross_parity(const P24& Q) {
  int q = 0;
  for (int a = 0; a < 24; ++a) {
    const int b = Q[a];
    if (b < a) continue;
    for (int c = a + 1; c < b; ++c) q ^= int(Q[c] > b);  // pair (c, Q[c]) with a < c < b < Q[c]
  }
  return q;
}
// legality bit of a cut m (one end of every pair) for pairing Q: crossing parity xor parity of #pairs cut at the larger end
int cut_bit(const P24& Q, u32 m) {
  int k = 0;
  for (int a = 0; a < 24; ++a) if (Q[a] > a && (m >> Q[a] & 1)) ++k;
  return cross_parity(Q) ^ (k & 1);
}
// does some legal cut of (Q, s) lie in F?  (Gray code over pairs 1..11; pair 0 at its smaller end: F is complement-closed)
bool meets(const P24& Q, int s, const Bits24& F) {
  int a[12], b[12], n = 0;
  for (int x = 0; x < 24; ++x) if (Q[x] > x) { a[n] = x; b[n] = Q[x]; ++n; }
  const int q = cross_parity(Q);
  u32 m = 0;
  for (int i = 0; i < 12; ++i) m |= 1u << a[i];
  int pc = 0;
  if ((q ^ pc) == s && F.has(m)) return true;
  for (u32 t = 1; t < 2048; ++t) {
    const int i = std::countr_zero(t) + 1;
    m ^= (1u << a[i]) | (1u << b[i]);
    pc ^= 1;
    if ((q ^ pc) == s && F.has(m)) return true;
  }
  return false;
}
u64 prank(const P24& Q) {  // mixed radix 23 * 21 * ... * 1 (< 2^39)
  u32 used = 0;
  u64 r = 0;
  for (int k = 0; k < 12; ++k) {
    const int i = std::countr_one(used);
    const int j = Q[i];
    int idx = 0;
    for (int x = 0; x < j; ++x) if (x != i && !(used >> x & 1)) ++idx;
    r = r * u64(23 - 2 * k) + u64(idx);
    used |= (1u << i) | (1u << j);
  }
  return r;
}
P24 punrank(u64 r) {
  int dig[12];
  for (int k = 11; k >= 0; --k) { const u64 rad = u64(23 - 2 * k); dig[k] = int(r % rad); r /= rad; }
  P24 Q{};
  u32 used = 0;
  for (int k = 0; k < 12; ++k) {
    const int i = std::countr_one(used);
    int idx = dig[k], j = -1;
    for (int x = 0; x < 24; ++x) if (x != i && !(used >> x & 1)) { if (idx == 0) { j = x; break; } --idx; }
    require(j >= 0, "punrank");
    Q[i] = uint8_t(j); Q[j] = uint8_t(i);
    used |= (1u << i) | (1u << j);
  }
  return Q;
}
// pairing image under a slot map A (frame slot j -> slot A[j]) and its inverse
P24 push(const P24& P, const uint8_t* A) { P24 Q{}; for (int j = 0; j < 24; ++j) Q[A[j]] = A[P[j]]; return Q; }
P24 pull(const P24& Q, const uint8_t* A) { P24 P{}; for (int j = 0; j < 24; ++j) P[j] = 0; uint8_t inv[24]; for (int j = 0; j < 24; ++j) inv[A[j]] = uint8_t(j); for (int j = 0; j < 24; ++j) P[j] = inv[Q[A[j]]]; return P; }
u32 mask_img(u32 m, const uint8_t* A) { u32 r = 0; for (int j = 0; j < 24; ++j) if (m >> j & 1) r |= 1u << A[j]; return r; }
u32 mask_pre(u32 m, const uint8_t* A) { u32 r = 0; for (int j = 0; j < 24; ++j) if (m >> A[j] & 1) r |= 1u << j; return r; }
// a legal cut of (P, s): pair 0 at its smaller end, the others at their smaller end, pair 1 flipped if needed
u32 some_cut(const P24& P, int s) {
  int a[12], b[12], n = 0;
  for (int x = 0; x < 24; ++x) if (P[x] > x) { a[n] = x; b[n] = P[x]; ++n; }
  u32 m = 0;
  for (int i = 0; i < 12; ++i) m |= 1u << a[i];
  if (cut_bit(P, m) != s) m ^= (1u << a[1]) | (1u << b[1]);
  require(cut_bit(P, m) == s, "some_cut");
  return m;
}

struct SigR { P24 phi; int ci; int end = -1; };
struct Cand { P24 Q; int s; };

struct DRow {
  u64 id = 0;
  int parity = 0;
  std::string v;
  std::array<u64, 6> n11{};  // distinct 11-move signatures per code (b = 0)
  std::array<u64, 6> n11d{};  // the same from the raw endpoints (self-test rows only)
  u64 n11_all = 0, n11d_all = 0, hits11 = 0, bad_b = 0, n46_12 = 0;
  u64 cand0 = 0, after1 = 0, after2 = 0, after3 = 0, hits12 = 0, sigs12 = 0;
  int exit_side = -1;
  double ms = 0, ms_enum11 = 0, ms_p1 = 0, ms_p2 = 0, ms_p3 = 0, ms_desc = 0, ms_comp = 0, ms_cand = 0;  // E029-A1 profile split
  // self-test counters
  u64 st_cands = 0, st_anchor_covered = 0, st_hash_pairs = 0, st_hash_mismatch = 0, st_mut_covered = 0, st_tab_rows = 0, st_tab_hits = 0, st_tab_mismatch = 0;
};

struct B46 {
  std::vector<u64> v[2];  // sorted ranks per bit
  bool has(const P24& P, int s) const { return std::binary_search(v[s].begin(), v[s].end(), prank(P)); }
};

// signatures of the admitted paths: direct = 5-move words from the RAW endpoint (sigs_o); table (sg != nullptr) = the
// depth-5 witness table of the representative composed with the hit relabelling, phi = psi o phi_rep (self-tested
// against direct on the self-test rows)
void sigs11(const Ctx& X, const EnhancedState& x0, const std::vector<End>& ends, std::map<std::vector<uint8_t>, SigR>& out, u64& bad_b,
            const std::vector<std::vector<Sig>>* sg = nullptr) {
  for (size_t ei = 0; ei < ends.size(); ++ei) {
    const End& e = ends[ei];
    std::vector<Sig> s;
    u64 w = 0;
    if (sg) s = (*sg)[e.h.slot];
    else sigs_o(X, e.z, 5, s, w);
    for (const Sig& q : s) {
      SigR r;
      for (int i = 0; i < 24; ++i) r.phi[i] = sg ? e.h.psi[q.phi[i]] : e.L[q.phi[i]];
      const uint8_t b = uint8_t(x0.parity ^ parity24(r.phi.data()));
      if ((!sg && q.b != 0) || b != 0) { ++bad_b; continue; }
      r.ci = q.ci;
      r.end = int(ei);
      std::vector<uint8_t> k(25);
      k[0] = uint8_t(r.ci);
      std::memcpy(k.data() + 1, r.phi.data(), 24);
      out.emplace(k, r);
    }
  }
}

void run(Ctx& X, const std::vector<std::vector<Sig>>& sg, const std::array<std::vector<u32>, 6>& fam6, const std::array<Bits24, 6>& F6, const std::array<Bits24, 6>& F5, const B46& BS,
         int th, const std::vector<u64>& ids, int n_self, size_t node_cap, const std::string& rowsfile, std::vector<DRow>& rows) {
  std::vector<std::unique_ptr<WorkerO>> W;
  for (int t = 0; t < th; ++t) W.emplace_back(new WorkerO(X, 7 + t));
  rows.assign(ids.size(), DRow{});
  std::ofstream rj(rowsfile);
  std::mutex mu;
  static const int order[7] = {1, 0, 2, 3, 4, 5, 6};
  const int c46 = code_index(46);
  par_for(th, ids.size(), [&](int t, u64 q) {
    DRow& r = rows[q];
    r.id = ids[q];
    const double c0 = tcpu();
    if (W[t]->nd.size() > 300000) W[t]->nd.clear();
    const EnhancedState x0 = X.p.index->representative(r.id);
    r.parity = x0.parity;
    std::vector<End> ends;
    u64 pn = 0, ml = 0;
    bool ok = e26::enumerate(X, *W[t], x0, 11, -1, node_cap, ends, pn, ml);
    r.ms_desc = 1000 * (tcpu() - c0);
    std::map<std::vector<uint8_t>, SigR> S11;
    if (ok) sigs11(X, x0, ends, S11, r.bad_b, &sg);
    r.ms_comp = 1000 * (tcpu() - c0) - r.ms_desc;
    if (ok && int(q) < n_self) {
      // (a) per hit: covered cut set from the witness table == from the raw endpoint (signatures may differ by a
      //     family-preserving target-frame symmetry; the covered masks may not)
      ++r.st_tab_rows;
      for (const End& e : ends) {
        std::vector<End> one{e};
        std::map<std::vector<uint8_t>, SigR> A1, B1;
        u64 bb = 0;
        sigs11(X, x0, one, A1, bb, &sg);
        sigs11(X, x0, one, B1, bb);
        auto cover = [&](const std::map<std::vector<uint8_t>, SigR>& S) {
          std::vector<u32> v;
          for (auto& kv : S) for (u32 g : fam6[kv.second.ci]) v.push_back(canon(mask_img(g, kv.second.phi.data())));
          std::sort(v.begin(), v.end());
          v.erase(std::unique(v.begin(), v.end()), v.end());
          return v;
        };
        ++r.st_tab_hits;
        r.st_tab_mismatch += cover(A1) != cover(B1);
      }
      // (b) direct (raw-endpoint) distinct signatures per code, for E028-B1
      std::map<std::vector<uint8_t>, SigR> D;
      u64 bb = 0;
      sigs11(X, x0, ends, D, bb);
      for (auto& kv : D) ++r.n11d[kv.second.ci];
      r.n11d_all = D.size();
    }
    r.hits11 = ends.size();
    r.ms_enum11 = 1000 * (tcpu() - c0);
    std::vector<const SigR*> s46, sother;
    for (auto& kv : S11) { ++r.n11[kv.second.ci]; (kv.second.ci == c46 ? s46 : sother).push_back(&kv.second); }
    r.n11_all = S11.size();
    if (!ok) r.v = "ENUM_CAP";
    else if (s46.empty()) {
      r.v = "FALLBACK_NO_C46";
      std::set<P24> g46;  // distinct code-46 12-move signatures (all sides)
      for (int side = 0; side < 7 && ok; ++side) {
        std::vector<End> e12;
        if (!e26::enumerate(X, *W[t], x0, 11, side, node_cap, e12, pn, ml)) { ok = false; break; }
        std::map<std::vector<uint8_t>, SigR> S12;
        u64 bb = 0;
        sigs11(X, x0, e12, S12, bb, &sg);
        for (auto& kv : S12) if (kv.second.ci == c46) g46.insert(kv.second.phi);
      }
      if (!ok) r.v = "ENUM_CAP";
      r.n46_12 = g46.size();
    } else {
      const SigR& A = *s46.front();  // anchor: smallest (code, phi) key among code-46 signatures
      std::vector<Cand> C;
      for (int s1 = 0; s1 < 2; ++s1)
        for (u64 rk : BS.v[s1]) {
          const P24 P = punrank(rk);
          Cand c;
          c.Q = push(P, A.phi.data());
          c.s = cut_bit(c.Q, mask_img(some_cut(P, s1), A.phi.data()));
          C.push_back(c);
        }
      r.cand0 = C.size();
      r.ms_cand = 1000 * (tcpu() - c0) - r.ms_enum11;
      static const char* pd = std::getenv("E28_PHYSDIR");
      static const int nphys = std::getenv("E28_NPHYS") ? std::atoi(std::getenv("E28_NPHYS")) : 0;
      if (pd && int(q) < nphys) {  // anchor hit dump for scripts/e028_dual_phys.py (E026-C2 row format, 6 descent moves)
        const End& e = ends[A.end];
        const EnhancedState y = X.rep4[e.h.slot];
        std::vector<e26::SigW> sw;
        e26::sigs_words(X, y, 5, sw);
        std::ostringstream o;
        o << "{\"id\":" << r.id << ",\"x0\":[" << x0.a << "," << x0.b << "," << x0.c << "," << int(x0.parity) << "],\"side\":-1,\"moves6\":[";
        for (int st = 0; st < 6; ++st) o << (st ? "," : "") << int(e.h.u[st]);
        o << "],\"z\":[" << e.z.a << "," << e.z.b << "," << e.z.c << "," << int(e.z.parity) << "],\"k\":" << e.h.k << ",\"slot\":" << e.h.slot
          << ",\"rep5_id\":" << X.d4[e.h.slot] << ",\"rep5\":[" << y.a << "," << y.b << "," << y.c << "," << int(y.parity) << "],\"psi\":[";
        for (int i = 0; i < 24; ++i) o << (i ? "," : "") << int(e.h.psi[i]);
        o << "],\"anchor_code\":46,\"anchor_phi\":[";
        for (int i = 0; i < 24; ++i) o << (i ? "," : "") << int(A.phi[i]);
        o << "],\"family\":\"SS6_complete\",\"sigs\":[";
        for (size_t i = 0; i < sw.size(); ++i) {
          o << (i ? "," : "") << "{\"code\":" << kCodes[sw[i].s.ci] << ",\"b\":" << int(sw[i].s.b) << ",\"phi\":[";
          for (int j = 0; j < 24; ++j) o << (j ? "," : "") << int(sw[i].s.phi[j]);
          o << "],\"u\":[";
          for (int j = 0; j < 5; ++j) o << (j ? "," : "") << int(sw[i].w[j]);
          o << "]}";
        }
        o << "]}";
        const std::string base = std::string(pd) + "/row_" + std::to_string(r.id);
        std::ofstream(base + ".json") << o.str() << "\n";
        std::vector<End> one{e};
        std::map<std::vector<uint8_t>, SigR> S1;
        u64 bb = 0;
        sigs11(X, x0, one, S1, bb, &sg);
        std::vector<u32> cov;
        for (auto& kv : S1) for (u32 g : fam6[kv.second.ci]) cov.push_back(canon(mask_img(g, kv.second.phi.data())));
        std::sort(cov.begin(), cov.end());
        cov.erase(std::unique(cov.begin(), cov.end()), cov.end());
        std::ofstream fc(base + ".cov.u32", std::ios::binary);
        fc.write(reinterpret_cast<const char*>(cov.data()), 4 * cov.size());
        std::vector<u64> cr;
        for (const Cand& c : C) cr.push_back(prank(c.Q) << 1 | u64(c.s));
        std::sort(cr.begin(), cr.end());
        std::ofstream fk(base + ".cand.u64", std::ios::binary);
        fk.write(reinterpret_cast<const char*>(cr.data()), 8 * cr.size());
      }
      const bool self = int(q) < n_self;
      if (self) {
        P24 mut = A.phi;
        std::swap(mut[0], mut[1]);
        for (const Cand& c : C) {
          ++r.st_cands;
          const P24 P = pull(c.Q, A.phi.data());
          const int s1 = cut_bit(P, mask_pre(some_cut(c.Q, c.s), A.phi.data()));
          r.st_anchor_covered += meets(P, s1, F6[c46]);
          const P24 Pm = pull(c.Q, mut.data());
          const int sm = cut_bit(Pm, mask_pre(some_cut(c.Q, c.s), mut.data()));
          r.st_mut_covered += meets(Pm, sm, F6[c46]);
          for (const SigR* g : s46) {
            const P24 P2 = pull(c.Q, g->phi.data());
            const int s2 = cut_bit(P2, mask_pre(some_cut(c.Q, c.s), g->phi.data()));
            ++r.st_hash_pairs;
            r.st_hash_mismatch += BS.has(P2, s2) == meets(P2, s2, F6[c46]);  // in B(46) <=> no cut in F: equal means mismatch
          }
        }
      }
      const double c1 = tcpu();
      // phase 1: other code-46 11-move signatures, hash lookup
      auto kill = [&](const SigR& g, const Bits24* F) {
        size_t k = 0;
        for (size_t i = 0; i < C.size(); ++i) {
          const P24 P2 = pull(C[i].Q, g.phi.data());
          const int s2 = cut_bit(P2, mask_pre(some_cut(C[i].Q, C[i].s), g.phi.data()));
          const bool killed = F ? meets(P2, s2, *F) : !BS.has(P2, s2);
          if (!killed) C[k++] = C[i];
        }
        C.resize(k);
      };
      for (size_t i = 1; i < s46.size() && !C.empty(); ++i) kill(*s46[i], nullptr);
      r.after1 = C.size();
      const double c2 = tcpu();
      r.ms_p1 = 1000 * (c2 - c1);
      for (size_t i = 0; i < sother.size() && !C.empty(); ++i) kill(*sother[i], &F6[sother[i]->ci]);
      r.after2 = C.size();
      const double c3 = tcpu();
      r.ms_p2 = 1000 * (c3 - c2);
      for (int oi = 0; oi < 7 && !C.empty() && ok; ++oi) {
        const int side = order[oi];
        std::vector<End> e12;
        if (!e26::enumerate(X, *W[t], x0, 11, side, node_cap, e12, pn, ml)) { ok = false; break; }
        r.hits12 += e12.size();
        std::map<std::vector<uint8_t>, SigR> S12;
        u64 bb = 0;
        sigs11(X, x0, e12, S12, bb, &sg);
        r.sigs12 += S12.size();
        for (auto& kv : S12) { if (C.empty()) break; kill(kv.second, &F5[kv.second.ci]); }
        if (C.empty()) r.exit_side = side;
      }
      r.after3 = C.size();
      r.ms_p3 = 1000 * (tcpu() - c3);
      if (!ok) r.v = "ENUM_CAP";
      else if (r.after1 == 0) r.v = "CLOSED_C46_ONLY";
      else if (r.after2 == 0) r.v = "CLOSED_11_MIXED";
      else if (r.after3 == 0) r.v = "CLOSED_12_SS5";
      else r.v = "OPEN";
    }
    r.ms = 1000 * (tcpu() - c0);
    std::lock_guard<std::mutex> lk(mu);
    rj << "{\"id\":" << r.id << ",\"parity\":" << r.parity << ",\"v\":\"" << r.v << "\",\"hits11\":" << r.hits11 << ",\"n11\":" << r.n11_all
       << ",\"n11_by_code\":[";
    for (int ci = 0; ci < 6; ++ci) rj << (ci ? "," : "") << r.n11[ci];
    rj << "],\"n46_12\":" << r.n46_12 << ",\"bad_b\":" << r.bad_b << ",\"cand0\":" << r.cand0 << ",\"after1\":" << r.after1 << ",\"after2\":" << r.after2
       << ",\"after3\":" << r.after3 << ",\"hits12\":" << r.hits12 << ",\"sigs12\":" << r.sigs12 << ",\"exit_side\":" << r.exit_side
       << ",\"ms\":" << r.ms << ",\"ms_enum11\":" << r.ms_enum11 << ",\"ms_p1\":" << r.ms_p1 << ",\"ms_p2\":" << r.ms_p2 << ",\"ms_p3\":" << r.ms_p3
       << ",\"ms_desc\":" << r.ms_desc << ",\"ms_comp\":" << r.ms_comp << ",\"ms_cand\":" << r.ms_cand;
    if (int(q) < n_self)
      rj << ",\"selftest\":{\"cands\":" << r.st_cands << ",\"anchor_covered\":" << r.st_anchor_covered << ",\"mutated_anchor_covered\":"
         << r.st_mut_covered << ",\"hash_pairs\":" << r.st_hash_pairs << ",\"hash_mismatch\":" << r.st_hash_mismatch << ",\"table_vs_direct_mismatch\":"
         << r.st_tab_mismatch << ",\"table_hits\":" << r.st_tab_hits << ",\"n11_direct\":" << r.n11d_all << ",\"n11_direct_by_code\":["
         << r.n11d[0] << "," << r.n11d[1] << "," << r.n11d[2] << "," << r.n11d[3] << "," << r.n11d[4] << "," << r.n11d[5] << "]}";
    rj << "}" << std::endl;
  });
}

std::vector<u64> read_u64(const std::string& p) {
  std::ifstream f(p, std::ios::binary | std::ios::ate);
  require(bool(f), "u64 file " + p);
  const auto n = size_t(f.tellg());
  require(n % 8 == 0, "u64 file size");
  std::vector<u64> v(n / 8);
  f.seekg(0);
  f.read(reinterpret_cast<char*>(v.data()), n);
  return v;
}
}  // namespace da

int main(int argc, char** argv) {
  using namespace e13;
  using namespace o15;
  try {
    std::cout << std::unitbuf;
    require(argc == 17 && std::string(argv[1]) == "bench",
            "usage: d11_dual_anchor bench <nib> <ss6c_d6_dir> <ss5_d5_dir> <clean_tab> <symtab> <b46_p0.u64> <b46_p1.u64> <threads> <n11> <seed> "
            "<row_lo> <row_hi> <n_self> <node_cap> <out.json>");
    const std::string nibp = argv[2], d6 = argv[3], d5 = argv[4], tabp = argv[5], symtab = argv[6];
    const int th = std::stoi(argv[9]), n11 = std::stoi(argv[10]);
    const u64 seed = std::stoull(argv[11]);
    const int lo = std::stoi(argv[12]), hi = std::stoi(argv[13]), n_self = std::stoi(argv[14]);
    const size_t node_cap = std::stoull(argv[15]);
    const std::string outp = argv[16];
    require(tabp.find("byun") == std::string::npos && tabp.find("sigtab") == std::string::npos, "refusing a sigtab / byun path");
    const double T0 = now();
    Ctx X(tabp);
    require(X.tab.g4clean, "the target table is not G4's clean table (magic G4OBTM1)");
    std::ostringstream js;
    js << "{\"tool\":\"d11_dual_anchor bench (src/e028/d11_dual_anchor.cpp; engine src/e026/d11_comb.cpp verbatim)\",\"target_table\":\"" << tabp
       << "\",\"target_table_g4clean\":true,";
    build_obtm(X, js);
    load_sym(X, symtab, js);
    set_good(X, d6);
    check_sq_tc(X, js, 6);
    verify_fast_dense(X.p, 20000);
    load_nib(X, nibp);
    {
      std::vector<std::vector<u64>> part(th);
      std::vector<std::array<u64, 16>> hist(th);
      for (auto& h : hist) h.fill(0);
      const u64 chunk = 1ull << 26, nch = (NCLS + chunk - 1) / chunk;
      par_for(th, nch, [&](int t, u64 c) {
        const u64 a = c * chunk, b = std::min(NCLS, a + chunk);
        for (u64 id = a; id < b; ++id) { const int d = X.depth(id); ++hist[t][d]; if (d == 5) part[t].push_back(id); }
      });
      std::array<u64, 16> H{};
      for (int t = 0; t < th; ++t) { for (int d = 0; d < 16; ++d) H[d] += hist[t][d]; X.d4.insert(X.d4.end(), part[t].begin(), part[t].end()); }
      for (int d = 0; d <= 12; ++d) require(H[d] == kObtm[d], "OBTM nib histogram");
      require(H[13] == 0 && H[14] == 0 && H[15] == 0, "OBTM nib has depth > 12");
      std::sort(X.d4.begin(), X.d4.end());
      require(X.d4.size() == 54523, "depth-5 count");
      js << ",\"obtm_nib_histogram_equal_published\":\"13/13\"";
    }
    const size_t n5 = X.d4.size();
    X.rep4.resize(n5); X.img4.resize(n5);
    par_for(th, n5, [&](int, u64 i) {
      const EnhancedState y = X.p.index->representative(X.d4[i]);
      require(fast_dense_id(*X.p.index, y) == X.d4[i], "rep round trip");
      X.rep4[i] = y;
      for (int k = 0; k < 48; ++k) X.img4[i][k] = key_of(transform_state(y, X.p.tr[k]));
    });
    std::vector<std::vector<Sig>> sg(n5);  // depth-5 witness table: the 5-move signatures of every representative
    par_for(th, n5, [&](int, u64 i) { u64 w = 0; sigs_o(X, X.rep4[i], 5, sg[i], w); });
    {
      u64 ns = 0;
      for (const auto& v : sg) ns += v.size();
      js << ",\"witness_table\":{\"reps\":" << n5 << ",\"signatures\":" << ns << "}";
    }
    std::array<da::Bits24, 6> F6, F5;
    std::array<std::vector<u32>, 6> fam6;
    std::array<size_t, 6> n6{}, n5f{};
    for (int ci = 0; ci < 6; ++ci) {
      fam6[ci] = load_masks(d6 + "/good_masks_code" + std::to_string(kCodes[ci]) + ".txt");
      for (u32 g : fam6[ci]) { F6[ci].add(g); ++n6[ci]; }
      for (u32 g : load_masks(d5 + "/good_masks_code" + std::to_string(kCodes[ci]) + ".txt")) { F5[ci].add(g); ++n5f[ci]; }
    }
    da::B46 BS;
    u64 bad = 0;
    for (int s = 0; s < 2; ++s) {
      BS.v[s] = da::read_u64(argv[7 + s]);
      require(std::is_sorted(BS.v[s].begin(), BS.v[s].end()) && std::adjacent_find(BS.v[s].begin(), BS.v[s].end()) == BS.v[s].end(), "B46 file not sorted/unique");
      for (u64 rk : BS.v[s]) {
        const auto P = da::punrank(rk);
        bad += da::prank(P) != rk || da::meets(P, s, F6[code_index(46)]);
      }
    }
    require(bad == 0, "B(46) file pairing has a legal cut in SS6_complete(46)");
    js << ",\"family_sizes_ss6c\":[";
    for (int ci = 0; ci < 6; ++ci) js << (ci ? "," : "") << n6[ci];
    js << "],\"family_sizes_ss5\":[";
    for (int ci = 0; ci < 6; ++ci) js << (ci ? "," : "") << n5f[ci];
    js << "],\"b46\":[" << BS.v[0].size() << "," << BS.v[1].size() << "],\"b46_reload_recheck\":\"" << BS.v[0].size() + BS.v[1].size() << "/"
       << BS.v[0].size() + BS.v[1].size() << "\"";
    const std::vector<u64> all = e26::sample_rows(X, n11, seed);
    require(0 <= lo && lo <= hi && hi <= int(all.size()), "row range");
    const std::vector<u64> ids(all.begin() + lo, all.begin() + hi);
    js << ",\"rows_seed\":" << seed << ",\"n11\":" << n11 << ",\"row_lo\":" << lo << ",\"row_hi\":" << hi << ",\"threads\":" << th << ",\"n_self\":" << n_self
       << ",\"node_cap\":" << node_cap << ",\"setup_wall_s\":" << now() - T0;
    std::vector<da::DRow> rows;
    const double w0 = now();
    da::run(X, sg, fam6, F6, F5, BS, th, ids, n_self, node_cap, outp + ".rows.jsonl", rows);
    const double wall = now() - w0;
    std::map<std::string, u64> cnt;
    std::vector<double> ms;
    u64 stc = 0, sta = 0, stm = 0, sthp = 0, sthm = 0, sttr = 0, sttm = 0;
    for (const auto& r : rows) {
      ++cnt[r.v]; ms.push_back(r.ms); stc += r.st_cands; sta += r.st_anchor_covered; stm += r.st_mut_covered; sthp += r.st_hash_pairs;
      sthm += r.st_hash_mismatch; sttr += r.st_tab_rows; sttm += r.st_tab_mismatch;
    }
    js << ",\"counts\":{";
    bool first = true;
    for (auto& kv : cnt) { js << (first ? "" : ",") << "\"" << kv.first << "\":" << kv.second; first = false; }
    js << "},\"ms_per_row\":" << da::quant(ms) << ",\"wall_rows_s\":" << wall << ",\"selftest\":{\"cands\":" << stc << ",\"anchor_covered\":" << sta
       << ",\"mutated_anchor_covered\":" << stm << ",\"hash_pairs\":" << sthp << ",\"hash_mismatch\":" << sthm << ",\"table_rows\":" << sttr
       << ",\"table_vs_direct_cover_mismatch_hits\":" << sttm << ",\"status\":\"" << ((sta == 0 && sthm == 0 && sttm == 0 && (stc == 0 || stm > 0)) ? "PASS" : "FAIL") << "\"}";
    js << ",\"wall_s\":" << now() - T0 << ",\"status\":\"DONE\"}";
    std::ofstream(outp) << js.str() << "\n";
    std::cout << js.str().substr(0, 3000) << "\n";
    return (sta == 0 && sthm == 0 && sttm == 0) ? 0 : 2;
  } catch (const std::exception& e) {
    std::cerr << "FATAL " << e.what() << "\n";
    return 1;
  }
}
