#!/usr/bin/env python3
"""E036-C (deliverable 4): end-to-end physical boundary test of the OBTM <= 52 stage-1+2 certificates.

A physical regression test, not a proof component.  1,000 random physical 4x4x4 states X in G are built in all 48
symmetry frames of O_h (proper and improper; T_k(X) = H^-1 X g_k, H in {id, mu}) and from all four colour-complement
preimages (K = {id, x, y2, y2.x}, paper F19 / Remark rem:canon: X' = s^-1 X0).  For each X the certified stage-1+2
word is composed exactly as the proof composes it and replayed move by move on the 96-sticker model (geom, and again on
cube3d) starting from X itself; the end must lie in E3 after a free rotation, cost at most 17 OBTM moves, and at cost
exactly 17 its stage-3 key must NOT be in B16 (lookup in the independent E017-coordinate cell list).

Strata and composition (paper Section 4 and Theorem thm:good17):
  depth 0..10  nib-descending OBTM walk from x(X) (d - 1 moves; depth 0: one move up) to a raw state z of one of the 9
               depth-1 classes, k1 with S_k1(rep(z)) = z, X' = T_k1^-1(X U), s in K with s X' in the certified decoding
               (A0, B0, C0, p0); then the closed family A(z) (Prop. prop:d010; E021/E023 families): a legal cut of the
               pairing in A(z), its provenance (U7: shorter layer; S6: SafeGood_6; SW: SwitchSafe_7 / _6 pull-back; SAFE:
               scanned item), prefix u (L = 1..3 moves), stage-2 word (Lemma B1a), flip merge (B1b), SwitchShift (Lemma
               SS, Def. def:safe, B1c).  Cost (d - 1) + 8 = d + 7 (<= 17; = 17 only at depth 10).
  depth 11     Theorem thm:d11.  DUAL rows: the retained production G4D11C1 witness-word certificates
               (artifacts/E031/d11/chunk_*/audit.cert, statuses 1, 2, 4, 5, 6) - the certificate's own words; RESIDUAL
               rows: production G4D11R1 certificates (res.json.cert, PIG and PEEL) whose admitted signatures are
               re-enumerated by build/e031/d11_residual_words (the independent checker's rebuild).  11-move words cover
               with SS6_complete(c) (budget 11 + 6), 12-move words with SS5(c) (12 + 5).
  depth 12     Theorem thm:d12: 12-move words (build/e030/d11_dual_v2 words: one raw word per admitted signature),
               SS5(c), 12 + 5.
  For depths 11 / 12 the solver finds k' with S_k'(rep) = x(X), X' = T_k'^-1(X), s' in K, X0 = s' X'.  Coverage is
  computed PHYSICALLY: for every word and every rotation that makes X0 . u a literal stage-2 start, the stage-2 wing mask
  of each of the 1,024 legal cuts (identical-wing relabellings with an even number of swaps) is read off the sticker
  model (affine in the relabelling, the 13 basis cubes are computed, the chosen cut is re-checked in full with the E020
  start test).  The C++ phi of a signature, when given, is only compared against this.
  Route at a covered cut g of layer l in a family of budget b: l < b: any minimal word (shorter layer, E3 by B1a);
  l = b: the minimal words of g and their flip-merge variants until one ends outside B16 (SAFE); otherwise the switch
  rule: another legal cut M2 of the landed start in Good_<=b(c) (shorter: E3 suffices; layer b: its E020 base word or a
  flip-merge variant must end outside B16) (SWITCH_SAFE).  Stage-2 words: build/e020/p2_obtm36 words (every minimal
  word).  The witness W0 at X0 is carried to X by W -> (W, s') and T_k: every move m becomes (s' H R)^-1 m (s' H R),
  which must be one of the 36 OBTM moves, so the replayed word has the same OBTM cost (rotations are free).
Checks per scramble: X in G (corner twist 0, corner parity = labelled-centre parity), x(X) = S_k(y0), the found frame /
K element reproduce the certified decoding exactly, the walk lands in the claimed classes, the chosen cut's start test,
geom and cube3d replays agree, the end is in E3 (geom e3_key and cube3d key, every E3 rotation recorded), cost <= 17,
B16 status equal in the representative frame and in X's frame (Lemma D), and not in B16 at cost 17.
Also: 500 random states of R n G (paired wings, centres solved up to K4, built freely and kept only if in G and
key = key(solved)) collapse to a legal 3x3x3 (twist 0, flip 0, equal parities); negative controls (corrupted word,
untransported word, wrong K element, planted B16 states, G \\ R contrast states) must be detected; the Python B16 lookup
is validated before use (file SHA-256, sorted cells, class map, move homomorphism of the coordinate against physical
H3 moves, solved and short-word states absent, sampled cells and all their D4h images present, physical states of B16
reached by H3_OBTM words present).

Usage (every step is resumable; the two heavy C++ word dumps are separate guarded commands, printed by prep):
    e036_e2e_physical_test.py prep <workdir> [n_total] [seed]
    e036_e2e_physical_test.py plan <workdir> [workers]                (optional: everything that needs no B16)
    e036_e2e_physical_test.py run  <workdir> <out.json> [workers]
    e036_e2e_physical_test.py exercise <workdir> <out.json> [workers]  (rescue paths on the cost-17 ends; after run)
"""
import collections
import glob
import hashlib
import json
import resource
import multiprocessing as mp
import os
import random
import struct
import subprocess
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import e024_po13c_phys_replay as R24  # noqa: E402  (E021/E022/E024 physical model: geom, cube3d, transport, cuts)

R21, AU, SP, P = R24.R21, R24.AU, R24.SP, R24.P
EW, C, E10, PV = P.EW, P.C, P.E10, P.PV
K3, KK = R21.K3, R21.KK
FULL = 0xFFFFFF
CODES = (0, 18, 28, 46, 54, 56)
A = lambda *p: os.path.join(ROOT, *p)  # noqa: E731
NIB = A("artifacts/E015/obtm_r54_depth.nib")
TAB = A("artifacts/E028/obtm_clean_targets.bin")
SYMT = A("results/E013/sym_tables.txt")
S3DIR = A("artifacts/E017/s3coord")
B16_PATH = A("artifacts/E036/b16/indep_b16_cells.u64")
B16_SHA = "bd02062cc74a50400f574e78fde35ad1e7db37279b4990b084165a6f5c14a5b9"
B16_N = 119610148
NC3 = 29400
NPERM = 239500800
SEED = 20261220036
N_COLLAPSE = 500
CERT = R24.CERT
SWCLS = R24.SWCLS


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def canon(m):
    return min(m, m ^ FULL)


def wjson(p, obj):
    tmp = p + ".tmp"
    with open(tmp, "w") as f:
        json.dump(obj, f, indent=1)
    os.replace(tmp, p)


# ================================================================================================ C++ helper (phase 1)
HELPER_CPP = r'''// E036-C scratch helper for scripts/e036_e2e_physical_test.py (written by the script; this copy is regenerated by it).
// Phase-1 bookkeeping only (no stage-2/3 logic, no certificates): r54 dense index (third_party, read-only, compiled),
// G4's clean target table (G4OBTM1; LM must equal r54 move_edges), the 48 r54 symmetries and the OBTM depth nib read by
// pread (one byte per lookup; the 3.45 GB table is never loaded, so RSS stays small).  Byun's sigtab is refused.
//   e2e_p1 sample  <nib> <g4obtm1> <symtab> <seed> <n0,n1,...,n10> <out.tsv>   random classes per depth (+ rep masks)
//   e2e_p1 walk    <nib> <g4obtm1> <symtab> <seed> <in.tsv> <out.tsv>          nib-descending walks to a depth-1 class
//   e2e_p1 reps    <nib> <g4obtm1> <symtab> <ids.txt> <out.tsv>                representative masks and depth of ids
//   e2e_p1 e017reps <syms.txt> <out.u32>                                       E017 class minimum ranks (D4h, 16 syms)
#include "build/e020/obtm52_engine.inc"

#include <fcntl.h>
#include <unistd.h>

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <vector>

using namespace e13;
using namespace o15;

namespace {
struct Nib {
  int fd = -1;
  u64 lookups = 0;
  explicit Nib(const std::string& p) {
    fd = ::open(p.c_str(), O_RDONLY);
    require(fd >= 0, "open nib");
    const off_t sz = ::lseek(fd, 0, SEEK_END);
    require(u64(sz) == (NCLS + 1) / 2, "nib size");
  }
  int depth(u64 id) {
    uint8_t b = 0;
    require(::pread(fd, &b, 1, off_t(id >> 1)) == 1, "nib pread");
    ++lookups;
    return (b >> ((id & 1) << 2)) & 15;
  }
};

void refuse(int argc, char** argv) {
  for (int a = 2; a < argc; ++a) {
    std::string s = argv[a];
    std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) { return char(std::tolower(c)); });
    require(s.find("sigtab") == std::string::npos && s.find("byun") == std::string::npos, "refusing a sigtab / byun path");
  }
}

struct World {
  Ctx X;
  std::ostringstream js;
  World(const std::string& tab, const std::string& sym) : X(tab) {
    require(X.tab.g4clean, "target table is not G4OBTM1");
    build_obtm(X, js);
    load_sym(X, sym, js);
  }
  u64 id(const EnhancedState& s) const { return fast_dense_id(*X.p.index, s); }
  EnhancedState rep(u64 id) const { return X.p.index->representative(id); }
  int find_sym(const EnhancedState& rep, const EnhancedState& z) const {
    const Key kz = key_of(z);
    for (int k = 0; k < 48; ++k) if (key_of(transform_state(rep, X.p.tr[k])) == kz) return k;
    return -1;
  }
};

std::string st(const EnhancedState& s) {
  std::ostringstream o;
  o << s.a << "\t" << s.b << "\t" << s.c << "\t" << int(s.parity);
  return o.str();
}

int cmd_sample(char** a) {
  Nib N(a[0]);
  World W(a[1], a[2]);
  std::mt19937_64 rng(std::stoull(a[3]));
  std::vector<int> want;
  { std::stringstream ss(a[4]); std::string t; while (std::getline(ss, t, ',')) want.push_back(std::stoi(t)); }
  require(want.size() == 11, "11 counts (depths 0..10)");
  // exact layers 0..5 by expansion from the 18 G4OBTM1 targets (sizes checked against the published histogram)
  std::vector<std::vector<u64>> L(6);
  {
    std::set<u64> s;
    for (int t = 0; t < 18; ++t) {
      const u64 i = W.id(raw_decode(W.X.tab.traw[t]));
      require(N.depth(i) == 0, "target class not at depth 0");
      s.insert(i);
    }
    L[0].assign(s.begin(), s.end());
  }
  for (int d = 1; d <= 5; ++d) {
    std::set<u64> s;
    for (u64 q : L[d - 1]) {
      const EnhancedState r = W.rep(q);
      for (int m = 0; m < NM; ++m) {
        const u64 i = W.id(W.X.mv(r, m));
        if (N.depth(i) == d) s.insert(i);
      }
    }
    L[d].assign(s.begin(), s.end());
  }
  std::ofstream f(a[5]);
  std::ostringstream js;
  js << "{\"layers0_5\":[";
  for (int d = 0; d <= 5; ++d) {
    js << (d ? "," : "") << L[d].size();
    require(L[d].size() == kObtm[d], "layer size differs from the published histogram");
  }
  js << "]";
  u64 draws = 0;
  for (int d = 0; d <= 10; ++d) {
    std::vector<u64> pick;
    if (d <= 5) {
      std::vector<u64> v = L[d];
      std::shuffle(v.begin(), v.end(), rng);
      for (int i = 0; i < want[d]; ++i) pick.push_back(v[i % v.size()]);
    } else {
      std::set<u64> used;
      while (int(pick.size()) < want[d]) {
        const u64 i = rng() % NCLS;
        ++draws;
        if (used.count(i) || N.depth(i) != d) continue;
        used.insert(i);
        pick.push_back(i);
      }
    }
    for (u64 i : pick) {
      const EnhancedState r = W.rep(i);
      require(W.id(r) == i, "rep round trip");
      f << d << "\t" << i << "\t" << st(r) << "\n";
    }
  }
  js << ",\"rejection_draws\":" << draws << ",\"nib_lookups\":" << N.lookups << "}";
  std::cout << js.str() << "\n";
  return 0;
}

int cmd_walk(char** a) {
  Nib N(a[0]);
  World W(a[1], a[2]);
  const u64 seed = std::stoull(a[3]);
  std::ifstream in(a[4]);
  std::ofstream f(a[5]);
  std::string line;
  u64 rows = 0;
  while (std::getline(in, line)) {
    if (line.empty()) continue;
    std::istringstream is(line);
    std::string tag;
    u64 A, B, Cc;
    int p;
    is >> tag >> A >> B >> Cc >> p;
    EnhancedState x{u32(A), u32(B), u32(Cc), uint8_t(p)};
    const u64 id0 = W.id(x);
    const int d0 = N.depth(id0);
    std::mt19937_64 rng(seed ^ (std::hash<std::string>{}(tag) * 0x9E3779B97F4A7C15ull));
    std::vector<int> mv;
    EnhancedState z = x;
    bool ok = true;
    if (d0 == 0) {
      std::vector<int> c;
      for (int m = 0; m < NM; ++m) if (N.depth(W.id(W.X.mv(z, m))) == 1) c.push_back(m);
      if (c.empty()) ok = false;
      else { mv.push_back(c[rng() % c.size()]); z = W.X.mv(z, mv.back()); }
    } else {
      for (int d = d0; d > 1 && ok; --d) {
        std::vector<int> c;
        for (int m = 0; m < NM; ++m) if (N.depth(W.id(W.X.mv(z, m))) == d - 1) c.push_back(m);
        if (c.empty()) { ok = false; break; }
        mv.push_back(c[rng() % c.size()]);
        z = W.X.mv(z, mv.back());
      }
    }
    const u64 eid = W.id(z);
    if (!ok || N.depth(eid) != 1) { f << tag << "\tFAIL\n"; continue; }
    const EnhancedState r = W.rep(eid);
    const int k = W.find_sym(r, z);
    f << tag << "\t" << id0 << "\t" << d0 << "\t";
    if (mv.empty()) f << "-";
    for (size_t i = 0; i < mv.size(); ++i) f << (i ? "," : "") << mv[i];
    f << "\t" << st(z) << "\t" << eid << "\t" << k << "\t" << st(r) << "\n";
    ++rows;
  }
  std::cout << "{\"walk_rows\":" << rows << ",\"nib_lookups\":" << N.lookups << "}\n";
  return 0;
}

int cmd_reps(char** a) {
  Nib N(a[0]);
  World W(a[1], a[2]);
  std::ifstream in(a[3]);
  std::ofstream f(a[4]);
  u64 id, n = 0;
  while (in >> id) {
    const EnhancedState r = W.rep(id);
    require(W.id(r) == id, "rep round trip");
    f << id << "\t" << N.depth(id) << "\t" << st(r) << "\n";
    ++n;
  }
  std::cout << "{\"reps\":" << n << "}\n";
  return 0;
}

// ---- E017 classes: rank_even / sym17 exactly as specified in artifacts/E017/s3coord (s3coord.txt SYMS section)
const u32 FE[10] = {19958400u, 1814400u, 181440u, 20160u, 2520u, 360u, 60u, 12u, 3u, 1u};
using P12 = std::array<uint8_t, 12>;
u32 rank_even(const P12& p) {
  u32 seen = 0, r = 0;
  for (int i = 0; i < 10; i++) { u32 v = p[i]; r += (v - u32(std::popcount(seen & ((1u << v) - 1)))) * FE[i]; seen |= 1u << v; }
  return r;
}
void unrank_even(u32 r, P12& p) {
  u32 unused = 0xFFF, par = 0;
  for (int i = 0; i < 10; i++) {
    u32 d = r / FE[i]; r -= d * FE[i]; par += d;
    u32 m = unused; for (u32 k = 0; k < d; k++) m &= m - 1;
    u32 v = u32(std::countr_zero(m)); p[i] = uint8_t(v); unused &= ~(1u << v);
  }
  u32 x = u32(std::countr_zero(unused)); unused &= unused - 1; u32 y = u32(std::countr_zero(unused));
  if (par & 1) { p[10] = uint8_t(y); p[11] = uint8_t(x); } else { p[10] = uint8_t(x); p[11] = uint8_t(y); }
}

int cmd_e017reps(char** a) {
  std::ifstream in(a[0]);
  int inv[16];
  uint8_t mu[16][12], mui[16][12];
  for (int s = 0; s < 16; ++s) {
    int x;
    in >> inv[s];
    for (int i = 0; i < 12; ++i) { in >> x; mu[s][i] = uint8_t(x); }
    for (int i = 0; i < 12; ++i) mui[s][mu[s][i]] = uint8_t(i);
  }
  require(bool(in), "syms file");
  const u32 NP = 239500800u;
  std::vector<uint64_t> seen((NP + 63) / 64, 0);
  std::vector<u32> reps;
  u64 orbit_sum = 0;
  P12 p, src, q;
  for (u32 r = 0; r < NP; ++r) {
    if (seen[r >> 6] >> (r & 63) & 1) continue;
    unrank_even(r, p);
    std::set<u32> orb;
    for (int s = 0; s < 16; ++s) {
      src = p;
      if (inv[s]) for (int i = 0; i < 12; ++i) src[p[i]] = uint8_t(i);
      for (int i = 0; i < 12; ++i) q[i] = mu[s][src[mui[s][i]]];
      const u32 k = rank_even(q);
      require(k >= r, "orbit below its first rank");
      orb.insert(k);
      seen[k >> 6] |= 1ull << (k & 63);
    }
    orbit_sum += orb.size();
    reps.push_back(r);
  }
  std::ofstream f(a[1], std::ios::binary);
  f.write(reinterpret_cast<const char*>(reps.data()), std::streamsize(4 * reps.size()));
  std::cout << "{\"classes\":" << reps.size() << ",\"orbit_sum\":" << orbit_sum << "}\n";
  return 0;
}
}  // namespace

int main(int argc, char** argv) {
  try {
    refuse(argc, argv);
    const std::string m = argc > 1 ? argv[1] : "";
    if (m == "sample" && argc == 8) return cmd_sample(argv + 2);
    if (m == "walk" && argc == 8) return cmd_walk(argv + 2);
    if (m == "reps" && argc == 7) return cmd_reps(argv + 2);
    if (m == "e017reps" && argc == 4) return cmd_e017reps(argv + 2);
    std::cerr << "usage: see header\n";
    return 2;
  } catch (const std::exception& e) {
    std::cerr << "FATAL " << e.what() << "\n";
    return 1;
  }
}
'''


def helper(wd):
    """the scratch phase-1 helper (source above, written to <wd>/e2e_p1.cpp and compiled once)"""
    src, exe = os.path.join(wd, "e2e_p1.cpp"), os.path.join(wd, "e2e_p1")
    if not os.path.exists(src) or open(src).read() != HELPER_CPP:
        with open(src, "w") as f:
            f.write(HELPER_CPP)
    stamp = exe + ".sha256"
    h = sha256(src)
    if not (os.path.exists(exe) and os.path.exists(stamp) and open(stamp).read().strip() == h):
        cmd = ["c++", "-std=c++20", "-O2", "-pthread", "-I" + ROOT,
               "-I" + A("third_party/4x4x4-obtm-54-research/research/phase1"), "-o", exe, src]
        subprocess.run(cmd, check=True)
        open(stamp, "w").write(h + "\n")
    return exe


def run(cmd):
    r = subprocess.run(cmd, check=True, capture_output=True, text=True)
    return r.stdout


# ================================================================================================ E017 coordinates, B16
class E017:
    """artifacts/E017/s3coord parsed here (rank_even / sym17 / move17 as specified in s3coord.txt)"""
    FE = (19958400, 1814400, 181440, 20160, 2520, 360, 60, 12, 3, 1)

    def __init__(self, d=S3DIR):
        lines = [l.split() for l in open(os.path.join(d, "s3coord.txt")) if l.strip() and not l.startswith("#")]
        i = 0
        self.mname, self.A, self.B = [], [], []
        while lines[i][0] != "MOVES":
            i += 1
        n = int(lines[i][1])
        for t in lines[i + 1:i + 1 + n]:
            self.mname.append(t[1])
            self.A.append([int(x) for x in t[4:16]])
            self.B.append([int(x) for x in t[16:28]])
        while lines[i][0] != "SYMS":
            i += 1
        self.invflag, self.sinv, self.mu, self.muinv = [], [], [], []
        for t in lines[i + 1:i + 17]:
            self.invflag.append(int(t[3]))
            self.sinv.append(int(t[4]))
            mu = [int(x) for x in t[5:17]]
            self.mu.append(mu)
            mi = [0] * 12
            for a, b in enumerate(mu):
                mi[b] = a
            self.muinv.append(mi)
        cl = next(t for t in lines if t[0] == "CENTER3")
        self.c0 = int(cl[2])
        self.c3idx = {}
        self.c3key = [None] * NC3
        for l in open(os.path.join(d, "c3_keys.tsv")):
            if l.startswith("#"):
                continue
            c, ud, fb, rl, bit = map(int, l.split())
            self.c3idx[(ud, fb, rl, bit)] = c
            self.c3key[c] = (ud, fb, rl, bit)
        self.mv = np.fromfile(os.path.join(d, "c3_move.u16"), dtype="<u2").reshape(-1, NC3)
        self.sy = np.fromfile(os.path.join(d, "c3_sym.u16"), dtype="<u2").reshape(16, NC3)

    def rank(self, p):
        seen, r = 0, 0
        for i in range(10):
            v = p[i]
            r += (v - bin(seen & ((1 << v) - 1)).count("1")) * self.FE[i]
            seen |= 1 << v
        return r

    def unrank(self, r):
        unused, par, p = list(range(12)), 0, []
        for i in range(10):
            d, r = divmod(r, self.FE[i])
            par += d
            p.append(unused.pop(d))
        a, b = unused
        return p + ([b, a] if par & 1 else [a, b])

    def sym(self, s, p):
        src = list(p)
        if self.invflag[s]:
            for i in range(12):
                src[p[i]] = i
        mu, mi = self.mu[s], self.muinv[s]
        return [mu[src[mi[i]]] for i in range(12)]

    def move(self, m, p):
        a, b = self.A[m], self.B[m]
        return [a[p[b[i]]] for i in range(12)]


class B16:
    """independent depth-16 cells r * 29400 + y (r = E017 class ordinal = index of its minimum even rank among the
    class minima, y = E017 Center3 index mapped to the class representative's frame), exact binary search"""

    def __init__(self, e17, cells, reps):
        self.e = e17
        self.cells = np.memmap(cells, dtype="<u8", mode="r")
        self.reps = np.fromfile(reps, dtype="<u4")
        self.lookups = 0

    def cell(self, psi, y):
        e = self.e
        imgs = [e.sym(s, psi) for s in range(16)]
        rk = [e.rank(q) for q in imgs]
        R = min(rk)
        rep = imgs[rk.index(R)]
        Q = e.rank(psi)
        s = next(s for s in range(16) if e.rank(e.sym(s, rep)) == Q)
        y2 = int(e.sy[e.sinv[s], y])
        r = int(np.searchsorted(self.reps, R))
        if r >= len(self.reps) or int(self.reps[r]) != R:
            raise RuntimeError("class minimum not in the E017 class list")
        return r * NC3 + y2

    def member_cell(self, c):
        i = int(np.searchsorted(self.cells, np.uint64(c)))
        return i < len(self.cells) and int(self.cells[i]) == c

    def member(self, psi, y):
        self.lookups += 1
        return self.member_cell(self.cell(psi, y))

    def member_key(self, key):
        """key = cube3d key (psi, ud, fb, rl, bit) of an E3 state"""
        return self.member(list(key[0]), self.e.c3idx[key[1:]])


# ================================================================================================ physical context
class Ctx:
    def __init__(self, b16=True):
        SP.init()
        R21.set_tag("d1_z0")  # P.G: X13, el36, rots (tag-independent parts); class data is kept per tag below
        P.DW = R21.DW1
        self.X13 = P.G["X13"]
        AU.G["X13"] = self.X13
        self.el36 = P.G["el36"]
        self.rots = P.G["rots"]
        self.idx36 = {tuple(e): m for m, e in enumerate(self.el36)}
        self.MIR = PV.V.mirror_el()
        self.cal = json.load(open(A("results/E021/depth12_shift_audit.json")))["transport"]["calibration"]["rule"]
        x, y2 = C.parse("x")[0], C.parse("y2")[0]
        self.K = [C.identity, x, y2, C.mul(y2, x)]
        self.K4 = [C.identity] + [C.parse(n)[0] for n in ("x2", "y2", "z2")]
        r54 = json.load(open(A("artifacts/E012/r54_moves.json")))
        names36 = [m["name"] for m in r54["obtm"]]
        beta = json.load(open(A("artifacts/E017/cube3d_tables/beta_geom.json")))["beta_cube3d_to_geom"]
        self.beta, self.binv = beta, [0] * 96
        for j, g in enumerate(beta):
            self.binv[g] = j
        self.el3 = [K3.BT81[R21.CUBE3D36[nm]] for nm in names36]
        self.c3set = set(KK.c3_orbit())
        self.P2 = EW.S.G["P"]
        run21 = json.load(open(A("results/E021/depth12_words_run.json")))
        self.y0 = {c["tag"]: tuple(c["y0"]) for c in run21["classes"] if c["depth"] == 1}
        self.eid = {c["tag"]: c["dense_id"] for c in run21["classes"] if c["depth"] == 1}
        # stage-2 layers (exact) per code from the cumulative E020 Good_<=t files
        self.lay = {}
        for c in CODES:
            cum = [np.array(sorted(P.read_family(A("artifacts/E020/good36/d%d/good_masks_code%d.txt" % (d, c)))), dtype=np.int64)
                   for d in range(8)]
            v = np.full(len(cum[7]), 7, dtype=np.int8)
            for d in range(6, -1, -1):
                v[np.searchsorted(cum[7], cum[d])] = d
            self.lay[c] = (cum[7], v)
        rd = lambda p: np.array(sorted(P.read_family(p)), dtype=np.int64)  # noqa: E731
        self.SS5 = {c: rd(A("artifacts/E026/ss5/d5/good_masks_code%d.txt" % c)) for c in CODES}
        self.SS6 = {c: rd(A("artifacts/E027/ss6_complete/d6/good_masks_code%d.txt" % c)) for c in CODES}
        self.S6 = {c: rd(A("artifacts/E020/safegood6/d6/good_masks_code%d.txt" % c)) for c in CODES}
        self.SW6 = {c: rd(A("artifacts/E022/switchsafe6/d6/good_masks_code%d.txt" % c)) for c in CODES}
        sw7 = set(P.read_family(A("artifacts/E022/switchsafe7/d7_switch_c0/good_masks_code0.txt")))
        switch7, switch6 = set(), {c: set() for c in CODES}
        for row in self._tsv(A("artifacts/E022/switchsafe7/d7_switch_c0/verdicts.tsv")):
            if row["verdict"] == "SWITCH_SAFE":
                switch7.add(int(row["mask"]))
        for b in range(4):
            for row in self._tsv(A("artifacts/E023/stream/cap7_c0_b%d.tsv" % b)):
                if row["verdict"] == "SWITCH_SAFE":
                    sw7.add(int(row["mask"]))
                    switch7.add(int(row["mask"]))
        for c in CODES:
            for row in self._tsv(A("artifacts/E022/switchsafe6/out/c%d.tsv" % c)):
                if row["verdict"] == "SWITCH_SAFE":
                    switch6[c].add(int(row["mask"]))
        self.SW7 = {0: np.array(sorted(sw7), dtype=np.int64)}
        self.SWITCH7 = {0: np.array(sorted(switch7), dtype=np.int64)}
        self.SWITCH6 = {c: np.array(sorted(v), dtype=np.int64) for c, v in switch6.items()}
        self.cls_cache = {}
        self.e17 = E017()
        self.b16 = None
        if b16 and not os.environ.get("E2E_DEV_NO_B16"):
            self.b16 = B16(self.e17, B16_PATH, os.path.join(WD, "e017_reps.u32"))

    @staticmethod
    def _tsv(p):
        with open(p) as f:
            hd = f.readline().rstrip("\n").split("\t")
            for line in f:
                yield dict(zip(hd, line.rstrip("\n").split("\t")))

    @staticmethod
    def isin(arr, x):
        i = int(np.searchsorted(arr, x))
        return i < len(arr) and int(arr[i]) == x

    def layer(self, c, g):
        a, v = self.lay[c]
        i = int(np.searchsorted(a, g))
        return int(v[i]) if i < len(a) and int(a[i]) == g else 99

    def cls(self, tag):
        """depth-1 class data: family A(z) (row frame), U7S6, SafeU1, signatures, SAFE candidates (numpy)"""
        if tag not in self.cls_cache:
            rd = lambda p: np.array(sorted(P.read_family(p)), dtype=np.int64)  # noqa: E731
            fam = rd(os.path.join(R24.E023, "pivot/fam_stream/d1_z2_Asw/good_masks_code0.txt")) if tag == "d1_z2" else None
            if tag == "d1_z6":
                fam = rd(os.path.join(R24.E023, "pivot/fam/d1_z6_Asw/good_masks_code0.txt"))
            sc = os.path.join(R24.E021, "safe_u1", tag, "good_masks_code0.txt")
            u7s6 = rd(os.path.join(R24.E021, "dw/fam/%s_U7S6/good_masks_code0.txt" % tag))
            safeu1 = rd(sc) if os.path.exists(sc) else u7s6
            if fam is None:
                fam = safeu1
            cand = None
            cp = os.path.join(R24.E021, "dw", "cand_%s.bin" % tag)
            if os.path.exists(cp):
                raw = np.fromfile(cp, dtype=np.dtype([("M", "<u4"), ("sid", "<u2"), ("x", "<u2"), ("g", "<u4")]))
                cand = raw[np.argsort(raw["M"], kind="stable")]
            self.cls_cache[tag] = dict(fam=fam, u7s6=u7s6, safeu1=safeu1, sigs=P.read_sigs(tag), cand=cand)
        return self.cls_cache[tag]

    # ---------------------------------------------------------------- geometry helpers
    def to3(self, X):
        b, bi = self.beta, self.binv
        return tuple(bi[X[b[j]]] for j in range(96))

    def raw_masks(self, e):
        """exact (A, B, C, p) of a cube in r54 centre-slot numbering (X13.coord without the complement canonicalisation)"""
        X13 = self.X13
        a = b = c = 0
        for x in range(24):
            col = C.colour(e[X13.CENTSL[x]])
            a |= (col in "RL") << x
            b |= (col in "UD") << x
            c |= (col == "R") << x
        lab = [X13.WHOME[C.slots[e[X13.WSL[i]]][0]] for i in range(24)]
        return (a, b, c, PV.V.parity(lab))

    def frame(self, k):
        cal = self.cal[k]
        H = self.MIR if cal["H"] != "I" else C.identity
        return H, C.inv(H), self.rots[cal["rot"]], cal["H"] != "I"

    def T_fwd(self, k, Xp):
        H, Hi, R, _ = self.frame(k)
        return C.mul(C.mul(C.mul(Hi, Xp), H), R)

    def T_inv(self, k, Z):
        H, Hi, R, _ = self.frame(k)
        return C.mul(C.mul(H, C.mul(Z, C.inv(R))), Hi)

    def Gk(self, k):
        """g_k = H R: a word W at T_k^-1(Z) becomes (g_k^-1 w g_k, ...) at Z (Theorem thm:transport, part 2).  The K
        element s of Remark rem:canon needs no conjugation: X'' = s^-1 X0 is a LEFT multiplication (a colour
        relabelling of the home slots), so X'' . W = s^-1 (X0 . W) and W' = (W, s) only appends the free rotation s."""
        H, _, R, _ = self.frame(k)
        return C.mul(H, R)

    def in_G(self, e):
        inv = C.invariants(e)
        return inv["twist_mod3"] == 0 and inv["corner_parity"] == inv["centre_parity"]

    def find_K(self, Xp, y0):
        """indices si with K[si] . Xp having the exact decoding y0 (F19: exactly one)"""
        return [si for si in range(4) if self.raw_masks(C.mul(self.K[si], Xp)) == tuple(y0)]

    def start_frames(self, Z):
        """(rotation index, code) with Z . R a literal stage-2 start up to the wing mask (centres, A, wing parity)"""
        out = []
        P2 = self.P2
        for ri, r in enumerate(self.rots):
            _, a, ct, rl, par = EW.full_p2(C.mul(Z, r))
            if a == 0xFF0000 and par == 0 and P2.cn(ct, 16) == P2.ct0:
                for c in CODES:
                    if P2.cn(rl, 8) == P2.rl_of_code[c]:
                        out.append((ri, c))
        return out

    def end_eval(self, Y, all_rots=False):
        """E3 / B16 status of a geom end state Y (cube3d key; rotations free)"""
        Y3 = self.to3(Y)
        res = []
        for qi, q in enumerate(KK.ROT_EL):
            Z3 = K3.Cube.mul(Y3, q)
            k = KK.key(Z3)
            if k is None or KK.parity(k[0]) or k[1:] not in self.c3set:
                continue
            res.append((qi, k))
            if not all_rots:
                break
        if not res:
            return None
        st = [bool(self.b16.member_key(k)) if self.b16 else None for _, k in res]
        return dict(rot=res[0][0], key=res[0][1], in_b16=st[0], n_e3_rot=len(res), b16_agree=len(set(st)) == 1,
                    any_b16=any(x for x in st if x))


CTX = None
WD = None


def ctx():
    global CTX
    if CTX is None:
        CTX = Ctx()
    return CTX


# ================================================================================================ prep
def g4d11c1_rows(p):
    b = open(p, "rb").read()
    assert b[:8] == b"G4D11C1\0", p
    pos, out = 8, []
    while pos < len(b):
        i, st, nw = struct.unpack_from("<QBH", b, pos)
        pos += 11
        ws = []
        for _ in range(nw):
            L = b[pos]
            ws.append(list(b[pos + 1:pos + 1 + L]))
            pos += 1 + L
        out.append(dict(id=i, status=st, words=ws))
    assert pos == len(b)
    return out


def g4d11r1_rows(p):
    """rows with their raw bytes (for an exact subset certificate)"""
    b = open(p, "rb").read()
    assert b[:8] == b"G4D11R1\0", p
    pos, out = 8, []
    while pos < len(b):
        s = pos
        i, vd, R, rounds = struct.unpack_from("<QBIH", b, pos)
        pos += 15
        for _ in range(rounds):
            kind, cnt, nb = struct.unpack_from("<BII", b, pos)
            pos += 9 + nb
        out.append(dict(id=i, verdict=vd, R=R, rounds=rounds, raw=b[s:pos]))
    assert pos == len(b)
    return out


def cmd_prep(a):
    global WD
    wd = WD = os.path.abspath(a[0])
    n_total = int(a[1]) if len(a) > 1 else 1000
    seed = int(a[2]) if len(a) > 2 else SEED
    os.makedirs(wd, exist_ok=True)
    t0 = time.time()
    exe = helper(wd)
    rng = random.Random(seed)
    info = dict(seed=seed, n_total=n_total)
    # E017 class minima (for the B16 cell ordinal)
    e17 = E017()
    sf = os.path.join(wd, "e017_syms.txt")
    with open(sf, "w") as f:
        for s in range(16):
            f.write(" ".join(map(str, [e17.invflag[s]] + e17.mu[s])) + "\n")
    rp = os.path.join(wd, "e017_reps.u32")
    if not os.path.exists(rp):
        info["e017reps"] = json.loads(run([exe, "e017reps", sf, rp]))
    else:
        info["e017reps"] = json.load(open(os.path.join(wd, "prep.json")))["e017reps"]
    # stratum sizes (n_total = 1000: d0 12, d1 27, d2..d9 40 each, d10 141, d11 dual 200, d11 residual 100, d12 200)
    f = n_total / 1000.0
    nd = [max(4, round(12 * f)), max(9, round(27 * f))] + [max(2, round(40 * f))] * 8
    n11d, n11r, n12 = max(6, round(200 * f)), max(4, round(100 * f)), max(4, round(200 * f))
    nd.append(n_total - sum(nd) - n11d - n11r - n12)
    sp = os.path.join(wd, "sample.tsv")
    info["sample"] = json.loads(run([exe, "sample", NIB, TAB, SYMT, str(seed), ",".join(map(str, nd)), sp]))
    rows = []
    for l in open(sp):
        d, i, aa, bb, cc, pp = map(int, l.split())
        rows.append(dict(stratum="d%d" % d, depth=d, id=i, y0=[aa, bb, cc, pp]))
    # depth 11 dual rows: production audit certificates of random chunks, stratified by status
    chunks = sorted(glob.glob(A("artifacts/E031/d11/chunk_*")))
    rng.shuffle(chunks)
    pool = collections.defaultdict(list)
    for ch in chunks[:80]:
        for r in g4d11c1_rows(os.path.join(ch, "audit.cert")):
            r["chunk"] = os.path.basename(ch)
            pool[r["status"]].append(r)
    want = {3: 2, 6: 2, 5: max(1, round(18 * f)), 4: max(1, round(30 * f)), 2: max(1, round(30 * f))}
    dual = []
    for st, n in sorted(want.items()):
        rng.shuffle(pool[st])
        dual += pool[st][:n]
    rng.shuffle(pool[1])
    dual += pool[1][:n11d - len(dual)]
    info["d11_dual_pool"] = {str(k): len(v) for k, v in sorted(pool.items())}
    info["d11_dual_chunks_read"] = 80
    for r in dual:
        rows.append(dict(stratum="d11dual", depth=11, id=r["id"], status=r["status"], words=r["words"], chunk=r["chunk"]))
    # depth 11 residual rows: production G4D11R1 certificates (PIG and PEEL), exact subset certificate for the dump
    rpool = {1: [], 2: []}
    for ch in chunks[80:200]:
        for r in g4d11r1_rows(os.path.join(ch, "res.json.cert")):
            r["chunk"] = os.path.basename(ch)
            rpool[r["verdict"]].append(r)
    for v in rpool.values():
        rng.shuffle(v)
    res = rpool[1][:n11r // 2] + rpool[2][:n11r - n11r // 2]
    with open(os.path.join(wd, "d11res_subset.cert"), "wb") as fo:
        fo.write(b"G4D11R1\0")
        for r in res:
            fo.write(r["raw"])
    info["d11_res_pool"] = {"PIG": len(rpool[1]), "PEEL": len(rpool[2])}
    for r in res:
        rows.append(dict(stratum="d11res", depth=11, id=r["id"], verdict="PIG" if r["verdict"] == 1 else "PEEL",
                         R_cert=r["R"], chunk=r["chunk"]))
    # depth 12 ids
    ids12 = set()
    for p in glob.glob(A("artifacts/E029/c2/ids_s[0-9][0-9].txt")):
        ids12 |= {int(x) for x in open(p).read().split()}
    ids12 = sorted(ids12)
    info["d12_id_pool"] = len(ids12)
    pick12 = rng.sample(ids12, n12)
    with open(os.path.join(wd, "d12_ids.txt"), "w") as fo:
        fo.write("".join("%d\n" % i for i in pick12))
    for i in pick12:
        rows.append(dict(stratum="d12", depth=12, id=i))
    # representatives and depths of the depth-11 / 12 ids (helper, nib)
    idf = os.path.join(wd, "reps_ids.txt")
    with open(idf, "w") as fo:
        fo.write("".join("%d\n" % r["id"] for r in rows if r["depth"] >= 11))
    run([exe, "reps", NIB, TAB, SYMT, idf, os.path.join(wd, "reps.tsv")])
    reps = {}
    for l in open(os.path.join(wd, "reps.tsv")):
        i, d, aa, bb, cc, pp = map(int, l.split())
        reps[i] = (d, [aa, bb, cc, pp])
    for r in rows:
        if r["depth"] >= 11:
            d, y0 = reps[r["id"]]
            if d != r["depth"]:
                raise SystemExit("id %d: nib depth %d != %d" % (r["id"], d, r["depth"]))
            r["y0"] = y0
    # frames (all 48 and all 4 K elements, balanced and shuffled), cube seeds
    ks = [i % 48 for i in range(len(rows))]
    ss = [i % 4 for i in range(len(rows))]
    rng.shuffle(ks)
    rng.shuffle(ss)
    for n, r in enumerate(rows):
        r.update(n=n, k=ks[n], si=ss[n], cube_seed=seed * 10000 + n)
    wjson(os.path.join(wd, "scrambles.json"), rows)
    info["strata"] = dict(collections.Counter(r["stratum"] for r in rows))
    info["seconds"] = round(time.time() - t0, 1)
    wjson(os.path.join(wd, "prep.json"), info)
    C11 = ("--nib %s --d6 %s --d5 %s --tab %s --sym %s --b46 %s --node-cap 50000000" %
           (NIB, A("artifacts/E027/ss6_complete/d6"), A("artifacts/E026/ss5/d5"), TAB, SYMT, A("artifacts/E028/b46_p0.u64")))
    print(json.dumps(info))
    print("NEXT (each under the guard, RSS ~3.8 GB):")
    print("  build/e030/d11_dual_v2 words %s --threads 2 --ids %s/d12_ids.txt --out %s/d12_words.json" % (C11, wd, wd))
    print("  build/e031/d11_residual_words dump %s %s %s %s 2 %s/d11res_words.jsonl %s/d11res_subset.cert" %
          (NIB, A("artifacts/E027/ss6_complete/d6"), A("artifacts/E026/ss5/d5"), TAB, wd, wd))
    return 0


# ================================================================================================ per-scramble work
def build_scramble(cx, r):
    """X0 at the certified decoding y0, X' = s^-1 X0, X = T_k(X'); returns (X, X0, checks)"""
    rng = random.Random(r["cube_seed"])
    y0 = tuple(r["y0"])
    X0 = PV.build_cube(cx.X13, y0, rng)
    chk = dict(x0_exact=cx.raw_masks(X0) == y0)
    Xp = C.mul(C.inv(cx.K[r["si"]]), X0)
    X = cx.T_fwd(r["k"], Xp)
    y0c = P.canon_state(y0)
    chk["in_G"] = cx.in_G(X) and cx.in_G(X0)
    chk["coord_is_Sk_y0"] = cx.X13.coord(X)[0] == cx.X13.act(r["k"], y0c)
    chk["K_preimages_distinct"] = len({cx.raw_masks(C.mul(s, Xp)) for s in cx.K}) == 4
    return X, chk


def solver_frame(cx, X, y0, ks=range(48)):
    """k' with S_k'(y0) = x(X), X'' = T_k'^-1(X), s' in K with s' X'' in the exact decoding y0"""
    y0c = P.canon_state(tuple(y0))
    x = cx.X13.coord(X)[0]
    for k in ks:
        if cx.X13.act(k, y0c) != x:
            continue
        Xpp = cx.T_inv(k, X)
        if cx.X13.coord(Xpp)[0] != y0c:
            return None, "transport_coord"
        sis = cx.find_K(Xpp, y0)
        if len(sis) != 1:
            return None, "K_not_unique_%d" % len(sis)
        return dict(k=k, si=sis[0], X0=C.mul(cx.K[sis[0]], Xpp)), None
    return None, "no_symmetry"


def affine_cuts(cx, X0, lab, pos_of, pairs, legal, word, ri):
    """stage-2 wing masks (canonical) of all legal cuts after X0 . u . R_ri: dict h -> g"""
    UR = C.mul(P.U_of(word), cx.rots[ri])
    m0 = EW.full_p2(C.mul(X0, UR))[0]
    dl = []
    for q in range(12):
        Xq = R24.relabel_at(X0, cx.X13, lab, pos_of, pairs, 1 << q)
        dl.append(EW.full_p2(C.mul(Xq, UR))[0] ^ m0)
    hs = np.array(sorted(legal), dtype=np.int64)
    sv = np.array([legal[h] for h in hs], dtype=np.int64)
    m = np.full(len(hs), m0, dtype=np.int64)
    for q in range(12):
        m ^= np.where((sv >> q) & 1, dl[q], 0)
    return hs, np.minimum(m, m ^ FULL)


def plan_scramble(r):
    """transport, coverage and cut choice (no stage-2 words needed); returns the plan record"""
    cx = ctx()
    out = dict(n=r["n"], stratum=r["stratum"], errors=[])
    X, chk = build_scramble(cx, r)
    out["build"] = chk
    if not all(chk.values()):
        out["errors"].append("build")
        return out
    rng = random.Random(r["cube_seed"] + 7)
    X13 = cx.X13
    if r["depth"] <= 10:
        w = r["walk"]
        U = P.U_of(w["moves"])
        Z = C.mul(X, U)
        if X13.coord(Z)[0] != P.canon_state(tuple(w["z"])):
            out["errors"].append("walk_coord")
            return out
        tag = CERT.get(w["eid"])
        if tag is None or P.canon_state(tuple(w["rep"])) != P.canon_state(cx.y0[tag]):
            out["errors"].append("walk_class")
            return out
        fr, err = solver_frame(cx, Z, cx.y0[tag], ks=[w["k"]])
        if err:
            out["errors"].append("d1_" + err)
            return out
        X0 = fr["X0"]
        st, lab = X13.coord(X0)
        pos_of, pairs, legal = R24.legal_cuts(X13, lab)
        if len(legal) != 1024:
            out["errors"].append("legal_not_1024")
            return out
        cd = cx.cls(tag)
        cov = [h for h in sorted(legal) if Ctx.isin(cd["fam"], h)]
        out.update(tag=tag, k1=fr["k"], si1=fr["si"], covered=len(cov))
        if not cov:
            out["errors"].append("closure_violation")
            return out
        provs = {}
        for h in cov:
            pv = provenance(cx, tag, h)
            if pv:
                provs[h] = pv
        if not provs:
            out["errors"].append("no_provenance")
            return out
        hs = sorted(provs)
        full = [h for h in hs if provs[h][0][0] != "U7"]
        if tag in SWCLS:
            sw = [h for h in full if provs[h][0][0] == "SW"]
            pickl = sw if (sw and rng.random() < 0.75) else (full if full and rng.random() < 0.6 else hs)
        else:
            pickl = full if (full and rng.random() < 0.6) else hs
        h0 = rng.choice(pickl)
        kind, sid, L, c, g = provs[h0][0]
        sg = cd["sigs"][sid]
        out.update(cut=h0, s=legal[h0], kind=kind, sid=sid, L=L, code=c, g=g, prefix=sg["u"][0][1],
                   budget=8 - L, cost_pre=len(w["moves"]) + L,
                   alternatives=len(provs[h0]))
        return out
    # depth 11 / 12
    fr, err = solver_frame(cx, X, r["y0"])
    if err:
        out["errors"].append(err)
        return out
    X0 = fr["X0"]
    out.update(k_found=fr["k"], si_found=fr["si"])
    st, lab = X13.coord(X0)
    pos_of, pairs, legal = R24.legal_cuts(X13, lab)
    if len(legal) != 1024:
        out["errors"].append("legal_not_1024")
        return out
    sigs = row_sigs(r)
    hs = np.array(sorted(legal), dtype=np.int64)
    cand = []  # (sig index, rotation or None, code, h, g, budget, word length)
    nphys = 0
    for j, sgn in enumerate(sigs):
        if "phi" in sgn:
            continue
        word = sgn["word"]
        nphys += 1
        for ri, c in cx.start_frames(C.mul(X0, P.U_of(word))):
            fam = cx.SS6[c] if len(word) == 11 else cx.SS5[c]
            hh, gs = affine_cuts(cx, X0, lab, pos_of, pairs, legal, word, ri)
            hit = np.isin(gs, fam)
            cand += [(j, ri, c, h, g, 17 - len(word), len(word)) for h, g in zip(hh[hit].tolist(), gs[hit].tolist())]
    phis = [j for j, sgn in enumerate(sigs) if "phi" in sgn]
    for lo in range(0, len(phis), 2048):
        blk = phis[lo:lo + 2048]
        ph = np.array([sigs[j]["phi"] for j in blk], dtype=np.int64)
        g = np.zeros((len(blk), len(hs)), dtype=np.int64)
        for q in range(24):
            g |= ((hs[None, :] >> ph[:, q:q + 1]) & 1) << q
        g = np.minimum(g, g ^ FULL)
        for c in CODES:
            for ln, fam in ((11, cx.SS6[c]), (12, cx.SS5[c])):
                rows_ = [i for i, j in enumerate(blk) if sigs[j]["code"] == c and len(sigs[j]["word"]) == ln]
                if not rows_:
                    continue
                sub = g[rows_]
                hit = np.isin(sub, fam)
                for i, col in zip(*np.nonzero(hit)):
                    cand.append((blk[rows_[i]], None, c, int(hs[col]), int(sub[i, col]), 17 - ln, ln))
    out.update(n_sigs=len(sigs), n_sigs_physical_coverage=nphys, covered_pairs=len(cand),
               covered_cuts=len({x[3] for x in cand}))
    if not cand:
        out["errors"].append("no_covered_cut")
        return out
    full = [x for x in cand if cx.layer(x[2], x[4]) == x[5]]
    rng.shuffle(cand)
    rng.shuffle(full)
    order = (full + cand) if (full and rng.random() < 0.8) else cand
    chosen = None
    for j, ri, c, h, g, b, ln in order[:64]:
        word = sigs[j]["word"]
        Xs = R24.relabel_at(X0, X13, lab, pos_of, pairs, legal[h])
        Zs = C.mul(Xs, P.U_of(word))
        rr = [ri] if ri is not None else [q for q, c2 in cx.start_frames(Zs) if c2 == c]
        ok = next((q for q in rr if EW.start_ok(C.mul(Zs, cx.rots[q]), g, c)), None)
        if ok is None:
            out.setdefault("phi_not_physical", 0)
            out["phi_not_physical"] += 1
            continue
        chosen = (j, ok, c, h, g, b, ln)
        break
    if chosen is None:
        out["errors"].append("chosen_cut_not_physical")
        return out
    j, ri, c, h, g, b, ln = chosen
    # sampled cross-check of the C++ phi against the physical cut map (random signatures, random legal cuts)
    agree, checked = 0, 0
    for jj in rng.sample(phis, min(6, len(phis))):
        word = sigs[jj]["word"]
        frs = [q for q, c2 in cx.start_frames(C.mul(X0, P.U_of(word))) if c2 == sigs[jj]["code"]]
        if not frs:
            continue
        hh = rng.choice(sorted(legal))
        gph = R21.phi_inv(sigs[jj]["phi"], hh)
        maps = []
        for q in frs:
            a_, g_ = affine_cuts(cx, X0, lab, pos_of, pairs, legal, word, q)
            maps.append(dict(zip(a_.tolist(), g_.tolist()))[hh])
        checked += 1
        agree += gph in maps
    out.update(phi_checked=checked, phi_agree=agree)
    out.update(cut=h, s=legal[h], sig=j, rot=ri, code=c, g=g, budget=b, cost_pre=ln, prefix=sigs[j]["word"],
               kind="W%d" % ln, covered_full_layer=len(full))
    return out


SIGIDX = {}


def row_sigs(r):
    """signatures of a depth-11/12 row: dual = the certificate's words; residual / depth 12 = C++ dumps (read lazily by
    byte offset; the C++ code / phi are used for the coverage search only, the chosen cut is checked physically)"""
    if r["stratum"] == "d11dual":
        return [dict(word=w) for w in r["words"]]
    fn = "d12_words.json.words.jsonl" if r["stratum"] == "d12" else "d11res_words.jsonl"
    off = SIGIDX[fn][r["id"]]
    with open(os.path.join(WD, fn)) as f:
        f.seek(off)
        d = json.loads(f.readline())
    if d["id"] != r["id"] or d["x0"] != r["y0"]:
        raise RuntimeError("signature dump row mismatch")
    if r["stratum"] == "d11res" and (d["R"] != d["R_cert"] or d["R_cert"] != r["R_cert"]):
        raise RuntimeError("residual |R| mismatch")
    return [dict(word=x["word"], code=x["code"], phi=x["phi"]) for x in d["sigs"]]


def provenance(cx, tag, h0):
    """E024 provenance of a covered cut h0 of A(z) (first applicable decides): (kind, sid, L, code, g)"""
    cd = cx.cls(tag)
    sigs = cd["sigs"]
    order = sorted(sigs, key=lambda q: (sigs[q]["L"], q))
    isin = Ctx.isin
    if tag in SWCLS and not isin(cd["safeu1"], h0):
        sw = []
        for sid in order:
            sg = sigs[sid]
            L, c = sg["L"], sg["code"]
            g = R21.phi_inv(sg["phi"], h0)
            lay = cx.layer(c, g)
            if L + lay <= 7:
                sw.append(("U7", sid, L, c, g, False))
            elif L == 1 and c in cx.SW7 and isin(cx.SW7[c], g):
                sw.append(("SW", sid, L, c, g, isin(cx.SWITCH7[c], g)))
            elif L == 2 and isin(cx.SW6[c], g):
                sw.append(("SW", sid, L, c, g, isin(cx.SWITCH6[c], g)))
        sw.sort(key=lambda t: (not t[5], t[2], t[1]))
        return [t[:5] for t in sw]
    out = []
    for sid in order:
        sg = sigs[sid]
        L, c = sg["L"], sg["code"]
        g = R21.phi_inv(sg["phi"], h0)
        if L + cx.layer(c, g) <= 7:
            out.append(("U7", sid, L, c, g))
    for sid in order:
        sg = sigs[sid]
        if sg["L"] == 2:
            g = R21.phi_inv(sg["phi"], h0)
            if isin(cx.S6[sg["code"]], g):
                out.append(("S6", sid, 2, sg["code"], g))
    if not isin(cd["u7s6"], h0) and isin(cd["safeu1"], h0) and cd["cand"] is not None:
        cand = cd["cand"]
        lo, hi = np.searchsorted(cand["M"], h0), np.searchsorted(cand["M"], h0, side="right")
        its = sorted((sigs[int(x["sid"])]["L"], int(x["sid"]), int(x["g"])) for x in cand[lo:hi])[:4]
        for L, sid, g in its:
            out.append(("SAFE", sid, L, sigs[sid]["code"], g))
    return out


def rep_frame_start(cx, r, pl):
    """(X, descent moves, G, Xs = relabelled rep-frame cube, Rj index) of a planned scramble"""
    X, _ = build_scramble(cx, r)
    X13 = cx.X13
    if r["depth"] <= 10:
        w = r["walk"]
        descent = list(w["moves"])
        Z = C.mul(X, P.U_of(descent))
        Xpp = cx.T_inv(w["k"], Z)
        X0 = C.mul(cx.K[pl["si1"]], Xpp)
        G = cx.Gk(w["k"])
    else:
        descent = []
        Xpp = cx.T_inv(pl["k_found"], X)
        X0 = C.mul(cx.K[pl["si_found"]], Xpp)
        G = cx.Gk(pl["k_found"])
    st, lab = X13.coord(X0)
    pos_of, pairs, legal = R24.legal_cuts(X13, lab)
    Xs = R24.relabel_at(X0, X13, lab, pos_of, pairs, pl["s"])
    if any(C.colour(p) != C.colour(q) for p, q in zip(X0, Xs)):
        raise RuntimeError("relabel colours")
    if r["depth"] <= 10:
        stp, labr = X13.coord(Xs)
        if stp != P.canon_state(cx.y0[pl["tag"]]) or P.rowmask(labr) != pl["cut"]:
            raise RuntimeError("relabel coord")
        U = P.U_of(pl["prefix"])
        Rj = next((j for j, R in enumerate(cx.rots) if EW.start_ok(C.mul(C.mul(Xs, U), R), pl["g"], pl["code"])), None)
    else:
        Rj = pl["rot"]
    return X, descent, G, Xs, X0, Rj


def resolve(cx, WD_, Xs, pre, Rj, c, g, b, cost_pre, allow_switch=True, only_word=None):
    """stage-2 route at the planned cut: ('ok', route) | ('need', set of (code, mask)) | ('fail', reason).
    Escape from B16 is required (and the switch rule used) only when the word has length 17."""
    X1 = C.mul(C.mul(Xs, P.U_of(pre)), cx.rots[Rj])
    if not EW.start_ok(X1, g, c):
        return "fail", "start_check"
    lay = cx.layer(c, g)
    if lay > b:
        return "fail", "layer_over_budget"
    rec = WD_.get((c, g))
    if rec is None:
        return "need", {(c, g)}
    if rec["d"] != lay:
        return "fail", "words_layer_mismatch"
    words = [w for _, _, w in rec["words"]]
    if only_word is not None:  # exercise mode: pretend this minimal word were the only one at the cut
        if list(only_word) not in [list(w) for w in words]:
            return "fail", "only_word_not_minimal"
        words = [list(only_word)]
    cost = cost_pre + lay
    if cost > 17:
        return "fail", "cost_over_17"
    base = dict(code=c, g=g, layer=lay, budget=b, nwords=len(words))

    def ev(Xst, v):
        return cx.end_eval(C.mul(Xst, EW.prod([EW.W["el27"][x] for x in v])))

    if lay < b:
        st = ev(X1, words[0])
        if st is None:
            return "fail", "shorter_layer_not_E3"
        return "ok", dict(base, type="shorter_layer", word=words[0], start="own", cost=cost, b16=st["in_b16"])
    nev, first = 0, None
    for wi, w in enumerate(words):
        for v in R24.variants(w):
            st = ev(X1, v)
            nev += 1
            if st is None:
                return "fail", "minimal_word_not_E3"
            first = first or st
            if not st["in_b16"]:
                return "ok", dict(base, type="SAFE_flip_merge" if v != w else "SAFE_own_word", word=v, word_index=wi,
                                  start="own", cost=cost, b16=False, evaluated=nev)
    if cost < 17:  # below the boundary every E3 end is admissible (Good(X, 17) needs no escape)
        return "ok", dict(base, type="full_layer_below_17_in_b16", word=words[0], start="own", cost=cost, b16=True,
                          evaluated=nev)
    if not allow_switch:
        return "fail", "no_escape_switch_disabled"
    # switch rule (Lemma SS / Def. def:safe): another legal cut of the landed start, same code, Good_<=b
    _, lab1, pairs1, legal1 = AU.pairs_and_cuts(X1)
    partners = sorted((cx.layer(c, M2), M2) for M2 in legal1 if M2 != g and cx.layer(c, M2) <= b)
    short = [M2 for l2, M2 in partners if l2 < b]
    if short and (c, short[0]) not in WD_:
        return "need", {(c, short[0])}
    need = set()
    for l2, M2 in partners:
        if (c, M2) not in WD_:
            need.add((c, M2))
            if len(need) >= 48:
                break
            continue
        X2 = AU.relabel(X1, lab1, pairs1, legal1[M2])
        if any(C.colour(p) != C.colour(q) for p, q in zip(X1, X2)) or not EW.start_ok(X2, M2, c):
            return "fail", "switch_relabel"
        rec2 = WD_[(c, M2)]
        if l2 < b:
            v = rec2["words"][0][2]
            st = ev(X2, v)
            if st is None:
                return "fail", "switch_shorter_not_E3"
            return "ok", dict(base, type="SWITCH_partner_shorter", word=v, start="switch", M2=M2, layer2=l2,
                              cost=cost_pre + l2, b16=st["in_b16"], own_evaluated=nev)
        recs2, err = SP.mask_words_f0(rec2)
        if err:
            return "fail", "switch_words_" + err
        bi2 = min(range(len(recs2)), key=lambda i: (-len(recs2[i]["flips"]),
                                                   EW.fsize(recs2[i]["end_code"], recs2[i]["flips"]), i))
        w2 = list(recs2[bi2]["w"])
        for v in R24.variants(w2):
            st = ev(X2, v)
            if st is None:
                return "fail", "switch_base_not_E3"
            if not st["in_b16"]:
                return "ok", dict(base, type="SWITCH_partner_escape", word=v, start="switch", M2=M2, layer2=l2,
                                  flip=v != w2, cost=cost_pre + l2, b16=False, own_evaluated=nev)
    if need:
        return "need", need
    return "fail", "switch_no_rescue"


def final_replay(cx, X, descent, G, rep_elems, frame=True):
    """the composed word in X's frame (descent moves, then every rep-frame element conjugated by G), replayed on geom
    and cube3d from X; returns dict"""
    moves = list(descent)
    Gi = C.inv(G)
    for el in rep_elems:
        t = C.mul(C.mul(Gi, el), G) if frame else el
        m = cx.idx36.get(tuple(t))
        if m is None:
            return dict(ok=False, why="move_not_obtm")
        moves.append(m)
    return replay_moves(cx, X, moves)


def replay_moves(cx, X, moves):
    Y = X
    for m in moves:
        Y = C.mul(Y, cx.el36[m])
    Y3 = cx.to3(X)
    for m in moves:
        Y3 = K3.Cube.mul(Y3, cx.el3[m])
    out = dict(cost=len(moves), moves=moves, cube3d_equal=Y3 == cx.to3(Y))
    st = cx.end_eval(Y, all_rots=True)
    geom_e3 = any(E10.e3_key(C.mul(Y, r)) is not None for r in cx.rots)
    out.update(e3=st is not None, geom_e3=geom_e3)
    if st:
        out.update(in_b16=st["any_b16"], n_e3_rot=st["n_e3_rot"], b16_agree=st["b16_agree"])
    ok = out["cube3d_equal"] and out["e3"] and geom_e3 and out["cost"] <= 17 and st["b16_agree"]
    if ok and out["cost"] == 17 and out["in_b16"]:
        ok = False
    out["ok"] = ok
    return out


WCACHE = {}


def words_from(files):
    for fn in files:
        if fn not in WCACHE:
            WCACHE[fn] = {(m["code"], m["mask"]): m for m in EW.read_words(fn)}
    out = {}
    for fn in files:
        out.update(WCACHE[fn])
    return out


def solve_scramble(args):
    r, pl, wfiles = args
    WD_ = words_from(wfiles)
    cx = ctx()
    res = dict(n=r["n"], stratum=r["stratum"])
    try:
        X, descent, G, Xs, X0, Rj = rep_frame_start(cx, r, pl)
    except RuntimeError as e:
        return "fail", dict(res, why=str(e))
    if Rj is None:
        return "fail", dict(res, why="no_start_rotation")
    status, rt = resolve(cx, WD_, Xs, pl["prefix"], Rj, pl["code"], pl["g"], pl["budget"], pl["cost_pre"])
    if status == "need":
        return "need", rt
    if status == "fail":
        return "fail", dict(res, why=rt)
    R = cx.rots[Rj]
    elems = [cx.el36[m] for m in pl["prefix"]] + [C.mul(C.mul(R, EW.W["el27"][x]), C.inv(R)) for x in rt["word"]]
    fin = final_replay(cx, X, descent, G, elems)
    res.update(route=rt, final={k: v for k, v in fin.items() if k != "moves"}, moves=fin.get("moves"), Rj=Rj)
    res["b16_frame_agree"] = fin.get("in_b16") == rt["b16"] if fin.get("e3") else False
    res["cost_agree"] = fin.get("cost") == rt["cost"]
    res["ok"] = bool(fin.get("ok")) and res["b16_frame_agree"] and res["cost_agree"]
    return "ok", res


# ================================================================================================ controls
def negative_controls(cx, scr, plans, done, rng, n_each=40):
    """corrupted word, untransported word (wrong frame), wrong K element: each must fail the end checks"""
    out = {k: dict(checked=0, detected=0) for k in ("corrupt_move", "untransported_word", "wrong_symmetry")}
    ids = [n for n in sorted(done) if done[n].get("ok")]
    rng.shuffle(ids)
    for n in ids:
        r, pl, rs = scr[n], plans[n], done[n]
        X, descent, G, Xs, X0, Rj = rep_frame_start(cx, r, pl)
        R = cx.rots[rs["Rj"]]
        elems = [cx.el36[m] for m in pl["prefix"]] + [C.mul(C.mul(R, EW.W["el27"][x]), C.inv(R)) for x in rs["route"]["word"]]
        if out["corrupt_move"]["checked"] < n_each:
            mv = list(rs["moves"])
            j = rng.randrange(max(1, len(mv) // 2))
            mv[j] = (mv[j] + 1 + rng.randrange(35)) % 36
            f = replay_moves(cx, X, mv)
            out["corrupt_move"]["checked"] += 1
            out["corrupt_move"]["detected"] += not f["ok"]
        if out["untransported_word"]["checked"] < n_each and tuple(G) != tuple(C.identity):
            f = final_replay(cx, X, descent, G, elems, frame=False)
            out["untransported_word"]["checked"] += 1
            out["untransported_word"]["detected"] += not f["ok"]
        k = r["walk"]["k"] if r["depth"] <= 10 else pl["k_found"]
        k2 = rng.choice([q for q in range(48) if tuple(cx.Gk(q)) != tuple(G)])
        if out["wrong_symmetry"]["checked"] < n_each:
            f = final_replay(cx, X, descent, cx.Gk(k2), elems)
            out["wrong_symmetry"]["checked"] += 1
            out["wrong_symmetry"]["detected"] += not f["ok"]
        if all(v["checked"] >= n_each for v in out.values()):
            break
    return out


def place_random_RG(cx, rng):
    """a labelled state with paired wings and centres solved up to K4, otherwise free (corners: any permutation and
    any twists; edges: any permutation of the 12 twin pairs, either order in each edge; centres: any permutation inside
    each face; then a random K4 rotation)"""
    POS = sorted(C.piece_slots)
    cpos = [p for p in POS if C.piece_kind(p) == "centre"]
    wpos = [p for p in POS if C.piece_kind(p) == "edge"]
    kpos = [p for p in POS if C.piece_kind(p) == "corner"]
    assign = {}
    face = lambda p: next((i, p[i] > 0) for i in range(3) if abs(p[i]) == 3)  # noqa: E731
    byface = collections.defaultdict(list)
    for p in cpos:
        byface[face(p)].append(p)
    for ps in byface.values():
        hs = list(ps)
        rng.shuffle(hs)
        for p, h in zip(ps, hs):
            (Am,) = PV.rots_taking(h, p)
            assign[p] = (h, Am)
    edges, seen = [], set()
    for p in wpos:
        if p not in seen:
            q = E10.partner(p)
            seen |= {p, q}
            edges.append((p, q))
    src = list(edges)
    rng.shuffle(src)
    for (p, q), (h1, h2) in zip(edges, src):
        if rng.random() < 0.5:
            h1, h2 = h2, h1
        for pp, hh in ((p, h1), (q, h2)):
            (Am,) = PV.rots_taking(hh, pp)
            assign[pp] = (hh, Am)
    kh = list(kpos)
    rng.shuffle(kh)
    for p, h in zip(kpos, kh):
        assign[p] = (h, rng.choice(PV.rots_taking(h, p)))
    e = PV.place(assign)
    return C.mul(e, rng.choice(cx.K4))


def collapse_test(cx, n_want, seed):
    rng = random.Random(seed)
    K4_3 = [q for k, q in enumerate(KK.ROT_EL) if all(K3.SYM48[k][i][j] == 0 for i in range(3) for j in range(3) if i != j)]
    res = dict(target=n_want, sampled=0, in_G=0, in_R_and_G=0, legal=0, aligned_by_K4=0, illegal_examples=[],
               contrast_G_not_R_bit1=0, contrast_bit1_illegal=0, contrast_nu_odd=0, seed=seed, K4_rotations=len(K4_3))
    while res["in_R_and_G"] < n_want and res["sampled"] < 200 * n_want:
        e = place_random_RG(cx, rng)
        res["sampled"] += 1
        if not cx.in_G(e):
            continue
        res["in_G"] += 1
        e3 = cx.to3(e)
        k = KK.key(e3)
        if k is None:
            res["contrast_nu_odd"] += 1
            continue
        q = next((q for q in KK.ROT_EL if KK.centres_literal(K3.Cube.mul(e3, q))), None)
        if k != KK.SOLVED:
            if k[0] == KK.SOLVED[0] and k[1:4] == KK.SOLVED[1:4] and k[4] != KK.SOLVED[4] and q is not None:
                res["contrast_G_not_R_bit1"] += 1
                s3 = KK.collapse(K3.Cube.mul(e3, q))
                res["contrast_bit1_illegal"] += s3 is not None and not KK.legal3(s3)[0]
            continue
        res["in_R_and_G"] += 1
        if q is None:
            res["illegal_examples"].append("no_literal_rotation")
            continue
        res["aligned_by_K4"] += any(tuple(q) == tuple(x) for x in K4_3)
        s3 = KK.collapse(K3.Cube.mul(e3, q))
        ok = s3 is not None and KK.legal3(s3)[0]
        res["legal"] += ok
        if not ok and len(res["illegal_examples"]) < 5:
            res["illegal_examples"].append(str(KK.legal3(s3)[1]) if s3 else "collapse_undefined")
    res["status"] = "PASS" if (res["in_R_and_G"] == n_want and res["legal"] == n_want and res["aligned_by_K4"] == n_want
                               and res["contrast_G_not_R_bit1"] > 0
                               and res["contrast_bit1_illegal"] == res["contrast_G_not_R_bit1"]) else "FAIL"
    return res


# ================================================================================================ B16 validation
H3_NAMES = ("U", "U2", "U'", "F", "F2", "F'", "D", "D2", "D'", "B", "B2", "B'", "R2", "L2", "Uw2", "Rw2", "Fw2", "Dw2",
            "Lw2", "Bw2")


def b16_validation(cx, seed):
    b, e = cx.b16, cx.e17
    rng = random.Random(seed)
    out = dict(seed=seed)
    st = os.stat(B16_PATH)
    out["file_bytes"] = st.st_size
    out["file_sha256"] = sha256(B16_PATH)
    out["file_sha256_expected"] = B16_SHA
    out["cells"] = len(b.cells)
    srt = True
    for lo in range(0, len(b.cells), 1 << 24):
        ch = np.asarray(b.cells[lo:min(len(b.cells), lo + (1 << 24) + 1)])
        srt &= bool(np.all(ch[1:] > ch[:-1]))
    out["strictly_sorted"] = srt
    out["max_cell_lt_classes_x_29400"] = int(b.cells[-1]) < len(b.reps) * NC3
    reps = b.reps
    out["e017_classes"] = int(len(reps))
    # class-minimum list spot checks (Python, from s3coord.txt): random ranks' minima are listed; listed ranks are minima
    okm = 0
    for _ in range(1000):
        p = e.unrank(rng.randrange(NPERM))
        R = min(e.rank(e.sym(s, p)) for s in range(16))
        i = int(np.searchsorted(reps, R))
        okm += i < len(reps) and int(reps[i]) == R
    okr = 0
    for _ in range(1000):
        R = int(reps[rng.randrange(len(reps))])
        okr += min(e.rank(e.sym(s, e.unrank(R))) for s in range(16)) == R
    out["class_min_checks"] = "%d/1000 + %d/1000" % (okm, okr)
    # H3_OBTM element names in E017 move order (the 20 first E017 moves are H3_OBTM)
    names = e.mname[:20]
    out["e017_h3_names_match"] = tuple(names) == H3_NAMES
    blk = {}
    for l in open(os.path.join(S3DIR, "s3coord.txt")):
        t = l.split()
        if len(t) > 3 and t[0].isdigit() and len(t) == 28:
            blk[int(t[0])] = t[2]
    H3el = [K3.BT81[blk[m]] for m in range(20)]

    def coord(Y3):
        k = KK.key(Y3)
        return (list(k[0]), e.c3idx[k[1:]]) if k else None
    # move homomorphism: physical H3 move on cube3d vs E017 tables, on random states reached by H3 words
    hom_ok, hom_n = 0, 0
    I3 = tuple(range(96))
    for _ in range(150):
        Y3 = I3
        for _ in range(rng.randrange(0, 30)):
            Y3 = K3.Cube.mul(Y3, H3el[rng.randrange(20)])
        psi, y = coord(Y3)
        for m in range(20):
            p2, y2 = coord(K3.Cube.mul(Y3, H3el[m]))
            hom_n += 1
            hom_ok += p2 == e.move(m, psi) and y2 == int(e.mv[m, y])
    out["move_homomorphism"] = "%d/%d" % (hom_ok, hom_n)
    sp, sy = coord(I3)
    out["solved_coord_ok"] = sp == list(range(12)) and sy == e.c0
    out["solved_in_b16"] = b.member(sp, sy)
    # negatives: physical states of depth <= 15 (H3_OBTM words of length <= 15 from solved)
    neg = 0
    NN = 3000
    for i in range(NN):
        Y3 = I3
        for _ in range(i % 16):
            Y3 = K3.Cube.mul(Y3, H3el[rng.randrange(20)])
        psi, y = coord(Y3)
        neg += b.member(psi, y)
    out["short_word_states_checked"] = NN
    out["short_word_states_in_b16"] = neg
    # positives: random cells of the file and random D4h images of them
    pos, posimg = 0, 0
    for _ in range(2000):
        c = int(b.cells[rng.randrange(len(b.cells))])
        r, y = divmod(c, NC3)
        p = e.unrank(int(reps[r]))
        pos += b.member(p, y)
        s = rng.randrange(16)
        posimg += b.member(e.sym(s, p), int(e.sy[s, y]))
    out["sampled_cells_found"] = "%d/2000" % pos
    out["sampled_cell_images_found"] = "%d/2000" % posimg
    # physical positives: H3_OBTM words found in B16 by coordinate walks, replayed physically
    found, phys_ok, walks, desc_ok = [], 0, 0, 0
    while len(found) < 12 and walks < 400000:
        walks += 1
        psi, y, w = list(range(12)), e.c0, []
        for _ in range(16 + rng.randrange(14)):
            m = rng.randrange(20)
            psi, y = e.move(m, psi), int(e.mv[m, y])
            w.append(m)
        if b.member(psi, y):
            found.append(w)
    planted = []
    for w in found:
        Y3 = I3
        for m in w:
            Y3 = K3.Cube.mul(Y3, H3el[m])
        psi, y = coord(Y3)
        phys_ok += b.member(psi, y)
        nb = [b.member(*coord(K3.Cube.mul(Y3, H3el[m]))) for m in range(20)]
        desc_ok += not all(nb)
        planted.append(Y3)
    out["coordinate_walks"] = walks
    out["physical_b16_states_found"] = len(found)
    out["physical_b16_states_confirmed"] = phys_ok
    out["physical_b16_states_with_non_b16_neighbour"] = desc_ok
    out["status"] = "PASS" if (out["file_sha256"] == B16_SHA and out["cells"] == B16_N and srt and out["e017_classes"] == 14999140
                               and okm == 1000 and okr == 1000 and out["e017_h3_names_match"] and hom_ok == hom_n
                               and out["solved_coord_ok"] and not out["solved_in_b16"] and neg == 0 and pos == 2000
                               and posimg == 2000 and len(found) > 0 and phys_ok == len(found)
                               and desc_ok == len(found)) else "FAIL"
    return out, planted


# ================================================================================================ run
def load_scrambles(wd):
    scr = json.load(open(os.path.join(wd, "scrambles.json")))
    for fn in ("d12_words.json.words.jsonl", "d11res_words.jsonl"):
        idx = {}
        with open(os.path.join(wd, fn), "rb") as f:
            off = 0
            for line in f:
                if not line.startswith(b'{"id":'):
                    raise SystemExit("unexpected dump line in " + fn)
                i = int(line[6:line.index(b",")])
                idx[i] = off
                off += len(line)
        SIGIDX[fn] = idx
    for r in scr:
        if r["stratum"] in ("d12", "d11res") and r["id"] not in SIGIDX["d12_words.json.words.jsonl" if r["stratum"] == "d12"
                                                                       else "d11res_words.jsonl"]:
            raise SystemExit("no signature dump for id %d" % r["id"])
    return scr


def walks(wd, exe, scr):
    """nib-descending walks from the raw coordinate of each built depth-0..10 scramble (helper, pread nib)"""
    wp = os.path.join(wd, "walks.tsv")
    if not os.path.exists(wp):
        cx = ctx()
        inp = os.path.join(wd, "walks_in.tsv")
        with open(inp, "w") as f:
            for r in scr:
                if r["depth"] <= 10:
                    X, _ = build_scramble(cx, r)
                    a, b, c, p = cx.X13.coord(X)[0]
                    f.write("%d\t%d\t%d\t%d\t%d\n" % (r["n"], a, b, c, p))
        run([exe, "walk", NIB, TAB, SYMT, str(SEED), inp, wp + ".tmp"])
        os.replace(wp + ".tmp", wp)
    W = {}
    for l in open(wp):
        t = l.rstrip("\n").split("\t")
        if t[1] == "FAIL":
            W[int(t[0])] = None
            continue
        W[int(t[0])] = dict(id=int(t[1]), depth=int(t[2]), moves=[] if t[3] == "-" else [int(x) for x in t[3].split(",")],
                            z=[int(x) for x in t[4:8]], eid=int(t[8]), k=int(t[9]), rep=[int(x) for x in t[10:14]])
    return W


def p2_words(wd, masks, tag):
    """build/e020/p2_obtm36 words (every minimal OBTM36 word) for the listed (code, mask) pairs"""
    mp_ = os.path.join(wd, "masks_%s.txt" % tag)
    wp = os.path.join(wd, "words_%s.txt" % tag)
    if not os.path.exists(wp):
        with open(mp_, "w") as f:
            f.write("".join("%d %d\n" % cm for cm in sorted(masks)))
        run([A("build/e020/p2_obtm36"), "words", A("artifacts/E020/p2_tables.txt"), "obtm27", "7", "2", mp_, "100000000",
             "100000000", wp + ".tmp", os.path.join(wd, "words_%s.json" % tag)])
        os.replace(wp + ".tmp", wp)
    return wp


def _plan_job(r):
    try:
        return plan_scramble(r)
    except Exception as ex:  # recorded, never a PASS
        return dict(n=r["n"], stratum=r["stratum"], errors=["exception:%r" % ex])


def _solve_job(a):
    try:
        return solve_scramble(a)
    except Exception as ex:
        return "fail", dict(n=a[0]["n"], stratum=a[0]["stratum"], why="exception:%r" % ex)



# ================================================================================================ rescue-path exercise
EX_MAX_ENDS = 3000
EX_PARTNERS = 3


def exercise_scramble(args):
    """for one passed cost-17 scramble: (A) replay every minimal word and flip variant at the planned cut (all must end
    in E3; count B16 ends); (B) for every minimal word that itself ends in B16, re-run the certificate rule as if it
    were the only minimal word (flip merge, else switch partner) and replay the rescue from X; (C) forced SwitchShift:
    up to EX_PARTNERS same-code legal partner cuts of the landed start with Good layer <= budget (largest
    layer first, i.e. cost-17 boundary partners), base word replayed
    from X (E3, cost <= 17 and frame-agreeing B16 status required; B16 status itself only recorded)"""
    r, pl, rs, wfiles = args
    WD_ = words_from(wfiles)
    cx = ctx()
    out = dict(n=r["n"], stratum=r["stratum"])
    X, descent, G, Xs, X0, Rj = rep_frame_start(cx, r, pl)
    Rj = rs["Rj"]
    c, g, b = pl["code"], pl["g"], pl["budget"]
    X1 = C.mul(C.mul(Xs, P.U_of(pl["prefix"])), cx.rots[Rj])
    lay = cx.layer(c, g)
    words = [w for _, _, w in WD_[(c, g)]["words"]]
    R = cx.rots[Rj]

    def elems(word):
        return [cx.el36[m] for m in pl["prefix"]] + [C.mul(C.mul(R, EW.W["el27"][x]), C.inv(R)) for x in word]

    def ev(Xst, v):
        return cx.end_eval(C.mul(Xst, EW.prod([EW.W["el27"][x] for x in v])))

    # (A) all minimal words and flip variants
    n_end = n_e3 = n_b16 = 0
    b16_base = []
    for w in words:
        for v in R24.variants(w):
            if n_end >= EX_MAX_ENDS:
                break
            st = ev(X1, v)
            n_end += 1
            if st is not None:
                n_e3 += 1
                if st["in_b16"]:
                    n_b16 += 1
                    if v == w:
                        b16_base.append(w)
    out.update(layer=lay, n_words=len(words), ends=n_end, ends_e3=n_e3, ends_b16=n_b16,
               ends_capped=n_end >= EX_MAX_ENDS)
    # (B) certificate rescue for each base word that ends in B16
    resc = []
    for w in b16_base:
        st, rt = resolve(cx, WD_, Xs, pl["prefix"], Rj, c, g, b, pl["cost_pre"], only_word=w)
        if st == "need":
            return "need", rt
        if st == "fail":
            resc.append(dict(word=w, type="FAIL:" + rt, ok=False))
            continue
        fin = replay_moves(cx, X, [m for m in descent] + moves_of(cx, G, elems(rt["word"])))
        resc.append(dict(word=w, type=rt["type"], cost=fin.get("cost"), e3=fin.get("e3"), in_b16=fin.get("in_b16"),
                         ok=bool(fin.get("ok")) and fin.get("in_b16") == rt["b16"]))
    out["rescues"] = resc
    # (C) forced SwitchShift partners
    _, lab1, pairs1, legal1 = AU.pairs_and_cuts(X1)
    partners = sorted(((cx.layer(c, M2), M2) for M2 in legal1 if M2 != g and cx.layer(c, M2) <= b),
                      key=lambda t: (-t[0], t[1]))[:EX_PARTNERS]  # boundary (same-layer, cost 17) partners first
    need = {(c, M2) for _, M2 in partners if (c, M2) not in WD_}
    if need:
        return "need", need
    sw = []
    for l2, M2 in partners:
        X2 = AU.relabel(X1, lab1, pairs1, legal1[M2])
        same_colours = all(C.colour(p_) == C.colour(q_) for p_, q_ in zip(X1, X2))
        start = EW.start_ok(X2, M2, c)
        recs2, err = SP.mask_words_f0(WD_[(c, M2)])
        if err or not same_colours or not start:
            sw.append(dict(M2=M2, ok=False, why=err or ("relabel" if not same_colours else "start")))
            continue
        bi2 = min(range(len(recs2)), key=lambda i: (-len(recs2[i]["flips"]),
                                                   EW.fsize(recs2[i]["end_code"], recs2[i]["flips"]), i))
        w2 = list(recs2[bi2]["w"])
        st = ev(X2, w2)
        fin = replay_moves(cx, X, [m for m in descent] + moves_of(cx, G, elems(w2)))
        ok = (st is not None and fin.get("e3") and fin.get("cube3d_equal") and fin.get("cost") <= 17
              and fin.get("b16_agree") and fin.get("in_b16") == st["in_b16"])
        sw.append(dict(M2=M2, layer2=l2, cost=fin.get("cost"), e3=fin.get("e3"), in_b16=fin.get("in_b16"), ok=bool(ok)))
    out["switch_partners"] = sw
    out["ok"] = (n_e3 == n_end and all(x["ok"] for x in resc) and all(x["ok"] for x in sw))
    return "ok", out


def moves_of(cx, G, els):
    Gi = C.inv(G)
    out = []
    for el in els:
        m = cx.idx36.get(tuple(C.mul(C.mul(Gi, el), G)))
        if m is None:
            raise RuntimeError("move_not_obtm")
        out.append(m)
    return out


def _exercise_job(a):
    try:
        return exercise_scramble(a)
    except Exception as ex:
        return "fail", dict(n=a[0]["n"], stratum=a[0]["stratum"], ok=False, why="exception:%r" % ex)


def cmd_exercise(a):
    """rescue-path exercise on every passed cost-17 scramble of a finished run; merged into the run's JSON"""
    global WD
    wd = WD = os.path.abspath(a[0])
    outp = a[1]
    workers = int(a[2]) if len(a) > 2 else 2
    t0, c0 = time.time(), time.process_time()
    if sha256(B16_PATH) != B16_SHA:
        raise SystemExit("B16 cell file SHA-256 differs from the expected value")
    res = json.load(open(outp))
    scr = load_scrambles(wd)
    plans = {d["n"]: d for d in map(json.loads, open(os.path.join(wd, "plans.jsonl")))}
    done = {d["n"]: d for d in map(json.loads, open(os.path.join(wd, "results.jsonl")))}
    W = walks(wd, helper(wd), scr)
    for r in scr:
        if r["depth"] <= 10:
            r["walk"] = W.get(r["n"])
    ids = sorted(n for n, d in done.items() if d.get("ok") and d["final"]["cost"] == 17)
    if os.environ.get("E2E_EX_LIMIT"):  # development smoke test only (status then reflects the subset)
        ids = ids[:int(os.environ["E2E_EX_LIMIT"])]
    wfiles = sorted(glob.glob(os.path.join(wd, "words_r*.txt")) + glob.glob(os.path.join(wd, "words_x*.txt")))
    xp = os.path.join(wd, "exercise.jsonl")
    ex = {}
    if os.path.exists(xp):
        for l in open(xp):
            d = json.loads(l)
            ex[d["n"]] = d
    pending = [n for n in ids if n not in ex]
    rnd = len(glob.glob(os.path.join(wd, "words_x*.txt")))
    mpc = mp.get_context("fork")
    while pending and rnd <= 8:
        more, nxt = set(), []
        with open(xp, "a") as f, mpc.Pool(workers) as pool:
            for (st, d), n in zip(pool.imap(_exercise_job, [(scr[n], plans[n], done[n], list(wfiles)) for n in pending],
                                            chunksize=1), pending):
                if st == "need":
                    more |= set(d)
                    nxt.append(n)
                    continue
                if st == "fail":
                    d["ok"] = False
                ex[n] = d
                f.write(json.dumps(d) + "\n")
                f.flush()
        pending = nxt
        if pending:
            rnd += 1
            wfiles.append(p2_words(wd, more, "x%d" % rnd))
    for n in pending:
        ex[n] = dict(n=n, ok=False, why="words_rounds_exhausted")
    E = [ex[n] for n in ids]
    resc = [x for e in E for x in e.get("rescues", [])]
    sw = [x for e in E for x in e.get("switch_partners", [])]
    summ = dict(
        scope="every passed scramble whose certified end has cost 17 (%d)" % len(ids),
        scrambles=len(E), scrambles_ok=sum(1 for e in E if e.get("ok")),
        failures=dict(collections.Counter(e.get("why", "check") for e in E if not e.get("ok"))),
        minimal_word_and_flip_variant_ends=sum(e.get("ends", 0) for e in E),
        ends_in_E3=sum(e.get("ends_e3", 0) for e in E), ends_in_B16=sum(e.get("ends_b16", 0) for e in E),
        scrambles_with_capped_ends=sum(1 for e in E if e.get("ends_capped")), max_ends_per_scramble=EX_MAX_ENDS,
        minimal_words_ending_in_B16=len(resc),
        rescues_by_type=dict(collections.Counter(x["type"] for x in resc)),
        rescues_replayed_ok=sum(1 for x in resc if x["ok"]),
        forced_switch_partners=len(sw), forced_switch_partners_ok=sum(1 for x in sw if x["ok"]),
        forced_switch_partner_cost_hist={str(k): v for k, v in sorted(collections.Counter(x.get("cost") for x in sw
                                                                                             if x["ok"]).items())},
        forced_switch_partner_ends_in_B16=sum(1 for x in sw if x.get("in_b16")),
        note=("(B) is a counterfactual: the certificate only needs one admissible word per cut; here every minimal word "
              "that ends in B16 is treated as if it were the only one and the flip-merge / switch rule is applied. "
              "(C) exercises SwitchShift transport even when no rescue is needed, so a partner end in B16 is recorded, "
              "not a failure."),
        word_rounds=rnd, wall_s=round(time.time() - t0, 1), cpu_s_parent=round(time.process_time() - c0, 1),
        cpu_s_children=round(sum(resource.getrusage(resource.RUSAGE_CHILDREN)[:2]), 1))
    summ["status"] = "PASS" if (summ["scrambles_ok"] == summ["scrambles"] == len(ids) > 0
                                and summ["ends_in_E3"] == summ["minimal_word_and_flip_variant_ends"]
                                and summ["rescues_replayed_ok"] == len(resc)
                                and summ["forced_switch_partners_ok"] == len(sw)) else "FAIL"
    res["rescue_path_exercise"] = summ
    if summ["status"] != "PASS":
        res["status"] = "FAIL"
    wjson(outp, res)
    print(json.dumps(summ))
    return 0 if summ["status"] == "PASS" else 1


def do_plan(wd, workers):
    """walks + transport + coverage + cut choice for every scramble (checkpointed in plans.jsonl); no B16 needed"""
    exe = helper(wd)
    scr = load_scrambles(wd)
    W = walks(wd, exe, scr)
    for r in scr:
        if r["depth"] <= 10:
            r["walk"] = W.get(r["n"])
    mpc = mp.get_context("fork")
    pp = os.path.join(wd, "plans.jsonl")
    plans = {}
    if os.path.exists(pp):
        for l in open(pp):
            d = json.loads(l)
            plans[d["n"]] = d
    todo = [r for r in scr if r["n"] not in plans]
    if todo:
        with open(pp, "a") as f, mpc.Pool(workers) as pool:
            for d in pool.imap_unordered(_plan_job, [r for r in todo if r.get("walk", True) is not None], chunksize=1):
                plans[d["n"]] = d
                f.write(json.dumps(d) + "\n")
                f.flush()
        for r in todo:
            if r["n"] not in plans:
                plans[r["n"]] = dict(n=r["n"], stratum=r["stratum"], errors=["walk_failed"])
    return scr, plans


def cmd_plan(a):
    global WD
    wd = WD = os.path.abspath(a[0])
    workers = int(a[1]) if len(a) > 1 else 2
    os.environ["E2E_DEV_NO_B16"] = "1"  # planning never looks at B16
    t0 = time.time()
    scr, plans = do_plan(wd, workers)
    errs = collections.Counter(e for p in plans.values() for e in p["errors"])
    print(json.dumps(dict(planned=len(plans), errors=dict(errs), seconds=round(time.time() - t0, 1))))
    return 0


def cmd_run(a):
    global WD
    wd = WD = os.path.abspath(a[0])
    outp = a[1]
    workers = int(a[2]) if len(a) > 2 else 2
    t0, c0 = time.time(), time.process_time()
    prep = json.load(open(os.path.join(wd, "prep.json")))
    dev = bool(os.environ.get("E2E_DEV_NO_B16"))  # development only: no B16 lookups, status forced to FAIL
    if not dev and (not os.path.exists(B16_PATH) or os.path.getsize(B16_PATH) != 8 * B16_N):
        raise SystemExit("B16 cell file not (yet) present / complete: %s" % B16_PATH)
    if not dev and sha256(B16_PATH) != B16_SHA:
        raise SystemExit("B16 cell file SHA-256 differs from the expected value")
    scr, plans = do_plan(wd, workers)
    mpc = mp.get_context("fork")
    # ---- stage-2 words and routes (rounds: own words, then switch partners) - checkpointed
    rp = os.path.join(wd, "results.jsonl")
    done = {}
    if os.path.exists(rp):
        for l in open(rp):
            d = json.loads(l)
            done[d["n"]] = d
    need = {(pl["code"], pl["g"]) for pl in plans.values() if not pl["errors"]}
    wfiles = [p2_words(wd, need, "r1")]
    have = set(words_from(wfiles))
    rounds = 1
    pending = [n for n in sorted(plans) if not plans[n]["errors"] and n not in done]
    while pending and rounds <= 8:
        more = set()
        with open(rp, "a") as f, mpc.Pool(workers) as pool:
            args = [(scr[n], plans[n], list(wfiles)) for n in pending]
            nxt = []
            for (st, d), n in zip(pool.imap(_solve_job, args, chunksize=1), pending):
                if st == "need":
                    more |= set(d)
                    nxt.append(n)
                    continue
                if st == "fail":
                    d["ok"] = False
                done[n] = d
                f.write(json.dumps(d) + "\n")
                f.flush()
        pending = nxt
        if pending:
            rounds += 1
            wfiles.append(p2_words(wd, more - have, "r%d" % rounds))
            have |= set(words_from(wfiles[-1:]))
    for n in pending:
        done[n] = dict(n=n, stratum=scr[n]["stratum"], ok=False, why="words_rounds_exhausted")
    for n, pl in plans.items():
        if pl["errors"] and n not in done:
            done[n] = dict(n=n, stratum=pl["stratum"], ok=False, why="plan:" + ",".join(pl["errors"]))
    # ---- controls, collapse, B16 validation (single process)
    cx = ctx()
    ctrl_rng = random.Random(SEED + 3)
    neg = negative_controls(cx, scr, plans, done, ctrl_rng)
    vb, planted = b16_validation(cx, SEED + 5)
    neg["planted_b16_states"] = dict(checked=len(planted), detected=sum(
        bool(cx.b16.member_key(KK.key(Y3))) for Y3 in planted))
    col = collapse_test(cx, N_COLLAPSE, SEED + 7)
    # ---- summary
    ok = [d for d in done.values() if d.get("ok")]
    strata = collections.Counter(r["stratum"] for r in scr)
    passed = collections.Counter(d["stratum"] for d in ok)
    cost_hist = collections.Counter(d["final"]["cost"] for d in ok)
    c17 = [d for d in ok if d["final"]["cost"] == 17]
    hits17 = sum(1 for d in done.values() if d.get("final", {}).get("cost") == 17 and d["final"].get("in_b16"))
    routes = collections.Counter(d["route"]["type"] for d in ok)
    routes_by = collections.defaultdict(collections.Counter)
    for d in ok:
        routes_by[d["stratum"]][d["route"]["type"]] += 1
    kinds_d1 = collections.Counter(plans[d["n"]].get("kind") for d in ok if scr[d["n"]]["depth"] <= 10)
    frames = collections.Counter(r["k"] for r in scr)
    improper = sum(1 for r in scr if ctx().frame(r["k"])[3])
    Kused = collections.Counter(r["si"] for r in scr)
    fails = collections.Counter(d.get("why", "end_check") for d in done.values() if not d.get("ok"))
    d11d = [scr[d["n"]] for d in ok if d["stratum"] == "d11dual"]
    d11r = [scr[d["n"]] for d in ok if d["stratum"] == "d11res"]
    pl_ok = [plans[d["n"]] for d in ok]
    phi_n = sum(p.get("phi_checked", 0) for p in pl_ok)
    phi_a = sum(p.get("phi_agree", 0) for p in pl_ok)
    cov11 = sorted(p["covered_cuts"] for p in pl_ok if "covered_cuts" in p)
    solver_k_same = sum(1 for d in ok if scr[d["n"]]["depth"] >= 11 and plans[d["n"]]["k_found"] == scr[d["n"]]["k"])
    solver_s_same = sum(1 for d in ok if scr[d["n"]]["depth"] >= 11 and plans[d["n"]]["si_found"] == scr[d["n"]]["si"])
    d1frames = collections.Counter(plans[d["n"]]["k1"] for d in ok if scr[d["n"]]["depth"] <= 10)
    d1K = collections.Counter(plans[d["n"]]["si1"] for d in ok if scr[d["n"]]["depth"] <= 10)
    negok = all(v["detected"] == v["checked"] > 0 for v in neg.values())
    res = dict(
        tool="scripts/e036_e2e_physical_test.py (E036-C deliverable 4; physical regression test, not a proof component)",
        status=None,
        scrambles=len(scr), passed=len(ok), headline="%d/%d PASS" % (len(ok), len(scr)),
        max_stage12_cost=max(cost_hist) if cost_hist else None,
        cost_histogram={str(k): v for k, v in sorted(cost_hist.items())},
        cost17_ends=len(c17), cost17_b16_hits=hits17,
        strata={k: dict(n=strata[k], passed=passed[k]) for k in sorted(strata, key=lambda s: (len(s), s))},
        d11_dual_status_counts={str(k): v for k, v in sorted(collections.Counter(r["status"] for r in d11d).items())},
        d11_residual_verdicts=dict(collections.Counter(r["verdict"] for r in d11r)),
        route_types=dict(routes), route_types_by_stratum={k: dict(v) for k, v in sorted(routes_by.items())},
        depth1_family_provenance=dict(kinds_d1),
        frames=dict(used="%d/48" % len(frames), improper_scrambles=improper, proper_scrambles=len(scr) - improper,
                    per_frame_min=min(frames.values()), depth1_transport_frames_used=len(d1frames),
                    solver_frame_equal_construction_d11_d12=solver_k_same),
        K_elements=dict(used="%d/4" % len(Kused), per_element={str(k): v for k, v in sorted(Kused.items())},
                        depth1_normalisation={str(k): v for k, v in sorted(d1K.items())},
                        solver_K_equal_construction_d11_d12=solver_s_same),
        coverage=dict(cpp_phi_checked=phi_n, cpp_phi_agree_physical=phi_a,
                      covered_cuts_d11_d12=dict(min=cov11[0], median=cov11[len(cov11) // 2], max=cov11[-1]) if cov11 else None,
                      covered_cuts_depth1_families=dict(min=min(p["covered"] for p in pl_ok if "covered" in p),
                                                         max=max(p["covered"] for p in pl_ok if "covered" in p))
                      if any("covered" in p for p in pl_ok) else None),
        failures=dict(fails),
        collapse_R_and_G=col, negative_controls=neg, b16_lookup_validation=vb,
        b16_lookups=cx.b16.lookups,
        seeds=dict(prep=prep["seed"], walks=SEED, controls=SEED + 3, b16_validation=SEED + 5, collapse=SEED + 7,
                   cube_seed_rule="prep_seed * 10000 + n"),
        prep=prep, word_rounds=rounds,
        inputs=dict(b16=os.path.relpath(B16_PATH, ROOT), b16_sha256=vb["file_sha256"], nib=os.path.relpath(NIB, ROOT),
                    g4obtm1=os.path.relpath(TAB, ROOT), symtab=os.path.relpath(SYMT, ROOT), s3coord=os.path.relpath(S3DIR, ROOT),
                    ss5="artifacts/E026/ss5/d5", ss6_complete="artifacts/E027/ss6_complete/d6",
                    good36="artifacts/E020/good36", depth1_families="artifacts/E021, artifacts/E022, artifacts/E023",
                    d11_dual="artifacts/E031/d11/chunk_*/audit.cert", d11_residual="artifacts/E031/d11/chunk_*/res.json.cert",
                    d12_ids="artifacts/E029/c2/ids_s*.txt"),
        wall_s_run=round(time.time() - t0, 1), cpu_s_run_parent=round(time.process_time() - c0, 1),
        cpu_s_run_children=round(sum(resource.getrusage(resource.RUSAGE_CHILDREN)[:2]), 1),
        cpu_note="run step only; prep and the two C++ word dumps are recorded in results/E036/cpu_ledger.tsv (stage E036-C)")
    res["status"] = "PASS" if (len(ok) == len(scr) == prep["n_total"] and hits17 == 0 and res["max_stage12_cost"] <= 17
                               and len(frames) == 48 and len(Kused) == 4 and col["status"] == "PASS"
                               and vb["status"] == "PASS" and negok
                               and neg["planted_b16_states"]["detected"] == neg["planted_b16_states"]["checked"] > 0
                               and all(passed[s] == strata[s] for s in strata)
                               and phi_a == phi_n) else "FAIL"
    wjson(outp, res)
    print(json.dumps({k: res[k] for k in ("headline", "status", "max_stage12_cost", "cost_histogram", "cost17_ends",
                                          "cost17_b16_hits", "route_types", "failures")}))
    return 0 if res["status"] == "PASS" else 1


if __name__ == "__main__":
    if len(sys.argv) >= 3 and sys.argv[1] == "prep":
        sys.exit(cmd_prep(sys.argv[2:]))
    if len(sys.argv) >= 4 and sys.argv[1] == "exercise":
        sys.exit(cmd_exercise(sys.argv[2:]))
    if len(sys.argv) >= 3 and sys.argv[1] == "plan":
        sys.exit(cmd_plan(sys.argv[2:]))
    if len(sys.argv) >= 4 and sys.argv[1] == "run":
        sys.exit(cmd_run(sys.argv[2:]))
    sys.exit(__doc__)
