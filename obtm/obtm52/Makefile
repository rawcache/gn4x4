# Builds every program used by the conditional proof of D4^OBTM <= 52.  Plain C++20: the standard library, pthreads
# and (for the stage-3 searches) the macOS headers <mach/mach.h> and <sys/mount.h>.  Tested with Apple clang on arm64.
# Override CXX / OPT / ARCH if needed, e.g.  make CXX=clang++ ARCH="-march=native".
# Program paths and the generated *.inc prefixes keep the paths of the research repository, because sources include
# them by relative path (each .inc is the part of a source file before its main(), cut by sed).
CXX ?= c++
OPT ?= -O3
ARCH ?= -mcpu=native
CXXFLAGS = -std=c++20 $(OPT) -pthread
R54P1 = third_party/4x4x4-obtm-54-research/research/phase1
ENG = build/e020/obtm52_engine.inc src/e014/unsat_pc.hpp src/e013/bt10_cert.cpp src/e007/e007.cpp

BINS = build/e012/r54_bt_bfs build/e032/po13c_nosigtab \
       build/e020/p2_obtm36 build/e022/indep_peel build/e024/peel_cert \
       build/e027/enum_bset build/e029/b46_indep_enum build/e030/bset_indep_enum \
       build/e031/d11_dual_v3 build/e031/d11_dual_verify_v3 build/e030/d11_residual_cert build/e030/d11_residual_verify \
       build/e029/d12_peel_cert build/e029/d12_cert_verify \
       build/e016/build_s3_tables build/e019/obtm_s3_bfs build/e032/indep_s3_obtm_bfs build/e032/b16_xmap \
       build/e023/switch_stream build/e032/indep_switch_verify

all: $(BINS)

# ---- generated engine prefixes (identical sed rules to the research repository) ----
build/e020/obtm52_engine.inc: src/e015/obtm52_u5_bench.cpp
	@mkdir -p build/e020
	sed '/^int main(int argc, char\*\* argv) {$$/,$$d' src/e015/obtm52_u5_bench.cpp | sed 's|#include "\.\./e0|#include "../../src/e0|' > $@
build/e027/d11_comb_engine.inc: src/e026/d11_comb.cpp
	@mkdir -p build/e027
	sed '/^int main(int argc, char\*\* argv) {$$/,$$d' src/e026/d11_comb.cpp | sed 's|#include "\.\./\.\./build/e020/|#include "../e020/|' > $@
build/e028/indep_peel.inc: src/e022/indep_peel.cpp
	@mkdir -p build/e028
	sed '/^int main(int argc, char\*\* argv) {$$/,$$d' src/e022/indep_peel.cpp > $@
build/e029/dual_anchor.inc: src/e028/d11_dual_anchor.cpp
	@mkdir -p build/e029
	sed '/^int main(int argc, char\*\* argv) {$$/,$$d' src/e028/d11_dual_anchor.cpp > $@
build/e029/d12_indep.inc: src/e028/d12_indep_cert.cpp
	@mkdir -p build/e029
	sed '/^int main(int argc, char\*\* argv) {$$/,$$d' src/e028/d12_indep_cert.cpp > $@

# ---- stage 1: phase-1 table and depths 0..10 ----
build/e012/r54_bt_bfs: src/e012/r54_bt_bfs.cpp
	@mkdir -p build/e012; $(CXX) $(CXXFLAGS) -I$(R54P1) -o $@ $<
build/e032/po13c_nosigtab: src/e032/po13c_nosigtab.cpp $(ENG)
	@mkdir -p build/e032; $(CXX) $(CXXFLAGS) -I$(R54P1) -o $@ $<
# ---- stage 2 tables and peeling ----
build/e020/p2_obtm36: src/e020/p2_obtm36.cpp
	@mkdir -p build/e020; $(CXX) $(CXXFLAGS) $(ARCH) -o $@ $<
build/e022/indep_peel: src/e022/indep_peel.cpp
	@mkdir -p build/e022; $(CXX) $(CXXFLAGS) $(ARCH) -o $@ $<
build/e024/peel_cert: src/e024/peel_cert.cpp src/e014/unsat_pc.hpp
	@mkdir -p build/e024; $(CXX) $(CXXFLAGS) $(ARCH) -o $@ $<
# ---- depth 11: anchor sets, dual certificates, residual certificates ----
build/e027/enum_bset: src/e027/enum_bset.cpp src/e007/e007.cpp
	@mkdir -p build/e027; $(CXX) $(CXXFLAGS) -I$(R54P1) -o $@ $<
build/e029/b46_indep_enum: src/e029/b46_indep_enum.cpp
	@mkdir -p build/e029; $(CXX) $(CXXFLAGS) $(ARCH) -o $@ $<
build/e030/bset_indep_enum: src/e030/bset_indep_enum.cpp
	@mkdir -p build/e030; $(CXX) $(CXXFLAGS) $(ARCH) -o $@ $<
build/e031/d11_dual_v3: src/e031/d11_dual_v3.cpp build/e029/dual_anchor.inc build/e027/d11_comb_engine.inc $(ENG)
	@mkdir -p build/e031; $(CXX) $(CXXFLAGS) -I$(R54P1) -o $@ $<
build/e031/d11_dual_verify_v3: src/e031/d11_dual_verify_v3.cpp
	@mkdir -p build/e031; $(CXX) $(CXXFLAGS) -I$(R54P1) -o $@ $<
build/e030/d11_residual_cert: src/e030/d11_residual_cert.cpp build/e029/d12_indep.inc build/e028/indep_peel.inc src/e014/unsat_pc.hpp
	@mkdir -p build/e030; $(CXX) $(CXXFLAGS) -I$(R54P1) -o $@ $<
build/e030/d11_residual_verify: src/e030/d11_residual_verify.cpp
	@mkdir -p build/e030; $(CXX) $(CXXFLAGS) -I$(R54P1) -o $@ $<
# ---- depth 12 ----
build/e029/d12_peel_cert: src/e029/d12_peel_cert.cpp build/e029/d12_indep.inc build/e028/indep_peel.inc src/e014/unsat_pc.hpp
	@mkdir -p build/e029; $(CXX) $(CXXFLAGS) -I$(R54P1) -o $@ $<
build/e029/d12_cert_verify: src/e029/d12_cert_verify.cpp
	@mkdir -p build/e029; $(CXX) $(CXXFLAGS) -I$(R54P1) -o $@ $<
# ---- stage 3: two searches and the coordinate bridge ----
build/e016/build_s3_tables: src/e016/build_s3_tables.cpp src/e016/s3bt.hpp src/e010/s3_core.hpp
	@mkdir -p build/e016; $(CXX) $(CXXFLAGS) -o $@ $<
build/e019/obtm_s3_bfs: src/e019/obtm_s3_bfs.cpp src/e016/s3bt.hpp
	@mkdir -p build/e019; $(CXX) $(CXXFLAGS) $(ARCH) -o $@ $<
build/e032/indep_s3_obtm_bfs: src/e032/indep_s3_obtm_bfs.cpp
	@mkdir -p build/e032; $(CXX) $(CXXFLAGS) $(ARCH) -o $@ $<
build/e032/b16_xmap: src/e032/b16_xmap.cpp src/e016/s3bt.hpp
	@mkdir -p build/e032; $(CXX) $(CXXFLAGS) $(ARCH) -o $@ $<
# ---- switch-safe families ----
build/e023/switch_stream: src/e023/switch_stream.cpp src/e016/s3bt.hpp
	@mkdir -p build/e023; $(CXX) $(CXXFLAGS) $(ARCH) -o $@ $<
build/e032/indep_switch_verify: src/e032/indep_switch_verify.cpp src/e016/s3bt.hpp
	@mkdir -p build/e032; $(CXX) $(CXXFLAGS) $(ARCH) -o $@ $<

clean:
	rm -rf build out

.PHONY: all clean
