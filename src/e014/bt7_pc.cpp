// E014 bt7_pc: B_7^BT coverage by double-exchange core peeling (src/e014/unsat_pc.hpp).
//   selftest <good7dir> <e012_good_bt> <e012_int_d6> <e012_pcdir> <threads> <out.json>
//       planted: per code, Good_7(c) minus all legal cuts (bit 0) of a random pairing -> the peeled core must keep all
//       1,024 cuts of the planted pairing (no false UNSAT); E012 witnesses: the 14 uncovered pairings of B_5^BT / B_6^BT
//       (6 codes + intersection, bit 0) must keep all their cuts in the peeled core of their family.
//   prove <maskdir> <code|int> <threads> <out.json> <core_family_dir|->
//       R = canonical balanced masks outside the family; peel; |core| < 1,024 => UNSAT_PC (no uncovered pairing, for
//       either legality bit).  Otherwise the core complement is written as a family (good_masks_code<c>.txt) for the
//       exact parallel search (p2bfs_bt pc), which then decides the same question.
//   planted <good7dir> <code> <seed> <threads> <out.json>   one quick planted case (regression test)
#define main e007_main_unused
#include "../e007/e007.cpp"
#undef main
#include "unsat_pc.hpp"

namespace b7 {
using namespace e7;
using upc::MaskSet;

MaskSet residual_of(const std::vector<uint32_t>& fam) {
  MaskSet in;
  for (uint32_t h : fam) in.set2(h);
  MaskSet R;
  for (uint32_t h : canonical_balanced()) if (!in.test(h)) R.set2(h);
  return R;
}

std::string stats_json(const upc::PeelStats& s) {
  std::ostringstream o;
  o << "{\"initial_residual\":" << s.initial << ",\"core\":" << s.core << ",\"rounds\":" << s.rounds << ",\"mask_checks\":" << s.checks
    << ",\"early_stop_lt_1024\":" << (s.early_stop ? "true" : "false") << ",\"removed_per_round\":[";
  for (size_t i = 0; i < s.removed_per_round.size(); ++i) o << (i ? "," : "") << s.removed_per_round[i];
  o << "],\"wall_s\":" << s.wall_s << "}";
  return o.str();
}

std::vector<uint32_t> fam_of(const std::string& dir, const std::string& which) {
  if (which == "int") {
    std::vector<uint32_t> f = load_masks(dir + "/good_masks_code0.txt");
    for (int c : kCodes) {
      auto o = load_masks(dir + "/good_masks_code" + std::to_string(c) + ".txt");
      std::vector<uint32_t> r;
      std::set_intersection(f.begin(), f.end(), o.begin(), o.end(), std::back_inserter(r));
      f.swap(r);
    }
    return f;
  }
  return load_masks(dir + "/good_masks_code" + which + ".txt");
}

P24 parse_witness(const std::string& path) {
  std::ifstream f(path);
  require(bool(f), "missing " + path);
  std::stringstream ss;
  ss << f.rdbuf();
  const std::string s = ss.str();
  const auto p = s.find("\"witness\":[");
  require(p != std::string::npos, "no witness in " + path);
  std::istringstream is(s.substr(p + 11));
  P24 P{};
  for (int i = 0; i < 24; ++i) { int v; char c; is >> v; P[i] = uint8_t(v); if (i < 23) is >> c; }
  for (int i = 0; i < 24; ++i) require(P[P[i]] == i && P[i] != i, "witness not a pairing");
  return P;
}

// core keeps every legal cut of P (bit par)?  also returns how many of P's cuts lie outside the family
bool kept(const MaskSet& core, const P24& P, int par) {
  for (uint32_t h : legal_cuts(P, par)) if (!core.test(h)) return false;
  return true;
}

int selftest(char** a, std::ostringstream& js) {
  const std::string d7 = a[0], e12 = a[1], int6 = a[2], pcd = a[3];
  const int th = std::stoi(a[4]);
  int fails = 0, n = 0;
  js << "{\"tool\":\"bt7_pc selftest\",\"planted\":[";
  std::mt19937_64 rng(20261214);
  for (int ci = 0; ci < 6; ++ci) {
    auto fam = fam_of(d7, std::to_string(kCodes[ci]));
    const P24 P = random_matching(rng);
    const auto cuts = legal_cuts(P, 0);
    std::vector<uint32_t> f2;
    std::set_difference(fam.begin(), fam.end(), cuts.begin(), cuts.end(), std::back_inserter(f2));
    MaskSet R = residual_of(f2);
    const auto st = upc::peel(R, th, false);
    const bool ok = kept(R, P, 0) && st.core >= 1024;
    fails += !ok; ++n;
    js << (ci ? "," : "") << "{\"family\":\"Good7 code " << kCodes[ci] << " minus planted cuts\",\"planted_cuts_removed\":"
       << (fam.size() - f2.size()) << ",\"peel\":" << stats_json(st) << ",\"verdict\":\"" << (ok ? "CORE_NONEMPTY" : "FALSE_UNSAT") << "\"}";
  }
  js << "],\"e012_witnesses\":[";
  bool first = true;
  for (int b : {5, 6})
    for (int ci = 0; ci <= 6; ++ci) {
      const bool inter = ci == 6;
      const std::string tag = inter ? "int6" : "c" + std::to_string(kCodes[ci]);
      const P24 W = parse_witness(pcd + "/b" + std::to_string(b) + "_" + tag + "_p0.json");
      std::vector<uint32_t> fam;
      if (inter) fam = b == 6 ? fam_of(int6, "0") : fam_of(e12 + "/d5", "int");
      else fam = fam_of(e12 + "/d" + std::to_string(b), std::to_string(kCodes[ci]));
      std::unordered_set<uint32_t> fs(fam.begin(), fam.end());
      bool outside = true;
      for (uint32_t h : legal_cuts(W, 0)) outside &= !fs.count(h);
      MaskSet R = residual_of(fam);
      const auto st = upc::peel(R, th, false);
      const bool ok = outside && kept(R, W, 0) && st.core >= 1024;
      fails += !ok; ++n;
      js << (first ? "" : ",") << "{\"budget\":" << b << ",\"family\":\"" << tag << "\",\"witness_cuts_outside_family\":"
         << (outside ? "true" : "false") << ",\"peel\":" << stats_json(st) << ",\"verdict\":\"" << (ok ? "CORE_NONEMPTY" : "FALSE_UNSAT")
         << "\"}";
      first = false;
      std::cerr << "selftest b" << b << " " << tag << " core " << st.core << " " << (ok ? "ok" : "FAIL") << "\n";
    }
  // trivial cases: full cover -> empty core (UNSAT); empty family -> nothing peeled
  {
    MaskSet R = residual_of(canonical_balanced());
    const auto st = upc::peel(R, th, true);
    const bool ok = st.core == 0;
    fails += !ok; ++n;
    js << "],\"full_cover\":{\"core\":" << st.core << ",\"ok\":" << (ok ? "true" : "false") << "}";
  }
  {
    MaskSet R = residual_of({});
    const auto st = upc::peel(R, th, false);
    const bool ok = st.core == 1352078;
    fails += !ok; ++n;
    js << ",\"empty_family\":{\"core\":" << st.core << ",\"rounds\":" << st.rounds << ",\"ok\":" << (ok ? "true" : "false") << "}";
  }
  js << ",\"cases\":" << n << ",\"false_unsat\":" << fails << ",\"status\":\"" << (fails ? "FAIL" : "PASS") << "\"}";
  return fails ? 1 : 0;
}

int prove(char** a, std::ostringstream& js) {
  const std::string dir = a[0], which = a[1], out = a[4];
  const int th = std::stoi(a[2]);
  const auto fam = fam_of(dir, which);
  MaskSet R = residual_of(fam);
  const auto st = upc::peel(R, th, true);
  const bool unsat = st.core < 1024;
  js << "{\"tool\":\"bt7_pc prove\",\"maskdir\":\"" << dir << "\",\"family\":\"" << which << "\",\"family_size\":" << fam.size()
     << ",\"peel\":" << stats_json(st) << ",\"verdict\":\"" << (unsat ? "UNSAT_PC" : "CORE_NONEMPTY") << "\"";
  if (!unsat && out != "-") {
    std::filesystem::create_directories(out);
    const auto core = R.canonical_list();
    MaskSet cs;
    for (uint32_t h : core) cs.set2(h);
    std::vector<uint32_t> comp;
    for (uint32_t h : canonical_balanced()) if (!cs.test(h)) comp.push_back(h);
    std::sort(comp.begin(), comp.end());
    for (int c : kCodes) {
      std::ofstream f(out + "/good_masks_code" + std::to_string(c) + ".txt");
      f << "# complement of the peeled core (E014 bt7_pc), family " << which << "\n";
      char buf[16];
      for (uint32_t h : comp) { std::snprintf(buf, sizeof buf, "%06x\n", h); f << buf; }
    }
    js << ",\"core_complement_family\":\"" << out << "\"";
  }
  js << "}";
  return 0;
}
int planted(char** a, std::ostringstream& js) {
  auto fam = fam_of(a[0], a[1]);
  std::mt19937_64 rng(std::stoull(a[2]));
  const P24 P = random_matching(rng);
  const auto cuts = legal_cuts(P, 0);
  std::vector<uint32_t> f2;
  std::set_difference(fam.begin(), fam.end(), cuts.begin(), cuts.end(), std::back_inserter(f2));
  MaskSet R = residual_of(f2);
  const auto st = upc::peel(R, std::stoi(a[3]), false);
  const bool ok = kept(R, P, 0) && st.core >= 1024;
  js << "{\"tool\":\"bt7_pc planted\",\"code\":" << a[1] << ",\"peel\":" << stats_json(st) << ",\"verdict\":\""
     << (ok ? "CORE_NONEMPTY" : "FALSE_UNSAT") << "\"}";
  return ok ? 0 : 1;
}
}  // namespace b7

int main(int argc, char** argv) {
  try {
    std::cout << std::unitbuf;
    const std::string cmd = argc > 1 ? argv[1] : "";
    std::ostringstream js;
    int rc;
    std::string outp;
    if (cmd == "selftest" && argc == 8) { rc = b7::selftest(argv + 2, js); outp = argv[7]; }
    else if (cmd == "prove" && argc == 7) { rc = b7::prove(argv + 2, js); outp = argv[5]; }
    else if (cmd == "planted" && argc == 7) { rc = b7::planted(argv + 2, js); outp = argv[6]; }
    else { std::cerr << "usage: see header\n"; return 2; }
    std::ofstream(outp) << js.str() << "\n";
    std::cout << js.str() << "\n";
    return rc;
  } catch (const std::exception& e) {
    std::cerr << "FATAL " << e.what() << "\n";
    return 1;
  }
}
