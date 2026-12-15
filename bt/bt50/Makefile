# Builds every program used by the proof of D4^BT <= 50.  Plain C++20, no dependencies beyond the standard library
# and pthreads.  Override CXX / OPT if needed (e.g. make CXX=g++-14 OPT="-O3 -march=native").
CXX ?= c++
OPT ?= -O3
CXXFLAGS = -std=c++20 $(OPT) -pthread
R54 = third_party/4x4x4-obtm-54-research/research/phase1
BINS = build/r54_bt_bfs build/verify_bt_bellman build/audit_r54_index build/p2bfs_bt build/indep_p2_bt \
       build/bt7_pc build/indep_pc2_fast build/bt10_cert build/verify_bt10_nosigtab build/build_s3_tables \
       build/bt_s3_bfs build/bt_s3_ida build/indep_s3_bt_bfs

all: $(BINS)

build/r54_bt_bfs: src/e012/r54_bt_bfs.cpp src/depth_io.hpp
	@mkdir -p build; $(CXX) $(CXXFLAGS) -I$(R54) -o $@ $<
build/verify_bt_bellman: src/e012/verify_bt_bellman.cpp src/depth_io.hpp
	@mkdir -p build; $(CXX) $(CXXFLAGS) -I$(R54) -o $@ $<
build/audit_r54_index: src/e017/audit_r54_index.cpp
	@mkdir -p build; $(CXX) $(CXXFLAGS) -I$(R54) -o $@ $<
build/p2bfs_bt: src/e012/p2bfs_bt.cpp src/e007/e007.cpp
	@mkdir -p build; $(CXX) $(CXXFLAGS) -I$(R54) -o $@ $<
build/indep_p2_bt: src/e014/indep_p2_bt.cpp
	@mkdir -p build; $(CXX) $(CXXFLAGS) -o $@ $<
build/bt7_pc: src/e014/bt7_pc.cpp src/e014/unsat_pc.hpp src/e007/e007.cpp
	@mkdir -p build; $(CXX) $(CXXFLAGS) -I$(R54) -o $@ $<
build/indep_pc2_fast: src/e009/indep_pc2_fast.cpp
	@mkdir -p build; $(CXX) $(CXXFLAGS) -o $@ $<
build/bt10_cert: src/e013/bt10_cert.cpp src/e007/e007.cpp
	@mkdir -p build; $(CXX) $(CXXFLAGS) -I$(R54) -o $@ $<
build/verify_bt10_nosigtab: src/e017/verify_bt10_nosigtab.cpp src/depth_io.hpp
	@mkdir -p build; $(CXX) $(CXXFLAGS) -I$(R54) -o $@ $<
build/build_s3_tables: src/e016/build_s3_tables.cpp src/e016/s3bt.hpp src/e010/s3_core.hpp
	@mkdir -p build; $(CXX) $(CXXFLAGS) -o $@ $<
build/bt_s3_bfs: src/e016/bt_s3_bfs.cpp src/e016/s3bt.hpp
	@mkdir -p build; $(CXX) $(CXXFLAGS) -o $@ $<
build/bt_s3_ida: src/e016/bt_s3_ida.cpp src/e016/s3bt.hpp
	@mkdir -p build; $(CXX) $(CXXFLAGS) -o $@ $<
build/indep_s3_bt_bfs: src/e017/indep_s3_bt_bfs.cpp
	@mkdir -p build; $(CXX) $(CXXFLAGS) -o $@ $<

clean:
	rm -rf build out

.PHONY: all clean
