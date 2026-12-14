// Bounded multithreaded exact BFS benchmark on the dense enhanced quotient.
#pragma push_macro("main")
#undef main
#define main full_orbit_index_standalone_main
#include "full_orbit_index.cpp"
#undef main
#pragma pop_macro("main")

#include <atomic>
#include <exception>
#include <memory>
#include <set>
#include <thread>

namespace {

constexpr std::array<uint64_t, 6> kPublishedRaw = {18, 69, 1065, 14568, 189681, 2537226};
constexpr std::array<uint64_t, 5> kPublishedCanonical = {4, 9, 41, 406, 4421};
constexpr std::array<int, 6> kTargetRanks = {0, 9, 14, 23, 27, 28};

void move_edges(Permutation& values, int move) {
  require(move >= 0 && move < 36, "edge move outside 0..35");
  const int turn = move % 3;
  switch (move / 3) {
    case 0: cycle4(values, 0, 1, 2, 3, turn); cycle4(values, 12, 13, 14, 15, turn); break;
    case 1: cycle4(values, 11, 15, 10, 19, turn); cycle4(values, 23, 3, 22, 7, turn); break;
    case 2: cycle4(values, 0, 11, 6, 8, turn); cycle4(values, 12, 23, 18, 20, turn); break;
    case 3: cycle4(values, 4, 5, 6, 7, turn); cycle4(values, 16, 17, 18, 19, turn); break;
    case 4: cycle4(values, 1, 20, 5, 21, turn); cycle4(values, 13, 8, 17, 9, turn); break;
    case 5: cycle4(values, 2, 9, 4, 10, turn); cycle4(values, 14, 21, 16, 22, turn); break;
    case 6:
      cycle4(values, 0, 1, 2, 3, turn); cycle4(values, 12, 13, 14, 15, turn);
      cycle4(values, 9, 22, 11, 20, turn); break;
    case 7:
      cycle4(values, 11, 15, 10, 19, turn); cycle4(values, 23, 3, 22, 7, turn);
      cycle4(values, 2, 16, 6, 12, turn); break;
    case 8:
      cycle4(values, 0, 11, 6, 8, turn); cycle4(values, 12, 23, 18, 20, turn);
      cycle4(values, 3, 19, 5, 13, turn); break;
    case 9:
      cycle4(values, 4, 5, 6, 7, turn); cycle4(values, 16, 17, 18, 19, turn);
      cycle4(values, 8, 23, 10, 21, turn); break;
    case 10:
      cycle4(values, 1, 20, 5, 21, turn); cycle4(values, 13, 8, 17, 9, turn);
      cycle4(values, 14, 0, 18, 4, turn); break;
    case 11:
      cycle4(values, 2, 9, 4, 10, turn); cycle4(values, 14, 21, 16, 22, turn);
      cycle4(values, 7, 15, 1, 17, turn); break;
    default: fail("unreachable edge move family");
  }
}

uint8_t parity_of(const Permutation& permutation) {
  uint32_t inversions = 0;
  for (int i = 0; i < 24; ++i)
    for (int j = i + 1; j < 24; ++j) inversions += permutation[i] > permutation[j];
  return inversions & 1u;
}

struct LiteralMoves {
  std::array<Permutation, 36> permutations{};
  std::vector<ChunkTransform> transforms;
  std::array<uint8_t, 36> parity{};

  LiteralMoves() {
    transforms.reserve(36);
    for (int move = 0; move < 36; ++move) {
      Permutation centers{}, edges{};
      for (int p = 0; p < 24; ++p) centers[p] = edges[p] = p;
      center_move(centers, move);
      move_edges(edges, move);
      permutations[move] = centers;
      transforms.emplace_back(centers);
      parity[move] = parity_of(edges);
      require(parity[move] == uint8_t(move >= 18 && move % 3 != 1), "wing parity move mismatch");
    }
  }

  EnhancedState literal_move(const EnhancedState& state, int move) const {
    return {transforms[move](state.a), transforms[move](state.b), transforms[move](state.c),
            uint8_t(state.parity ^ parity[move])};
  }
};

struct FastTransition {
  uint16_t destination_orbit = 0;
  uint8_t parity = 0;
  std::array<uint8_t, 24> destination_of_old{};
};

struct DecodedDense {
  uint16_t orbit = 0;
  EnhancedState state;
};

class DenseMoveEngine {
 public:
  DenseMoveEngine(const DenseFullOrbitIndex& index, const LiteralMoves& moves,
                  const std::array<Permutation, 48>& symmetries,
                  const std::vector<ChunkTransform>& symmetry_transforms)
      : index_(index), moves_(moves), transitions_(kAOrbits) {
    for (int source = 0; source < kAOrbits; ++source) {
      const uint32_t source_a = index_.a_index.representatives[source];
      for (int move = 0; move < 36; ++move) {
        FastTransition& transition = transitions_[source][move];
        const uint32_t moved_a = moves_.transforms[move](source_a);
        const uint32_t moved_rank = rank_mask(moved_a, 24, 8);
        transition.destination_orbit = index_.a_index.orbit_by_rank[moved_rank];
        const uint8_t normalize = index_.a_index.symmetry_to_rep[moved_rank];
        transition.parity = moves_.parity[move];
        const Permutation combined = compose(moves_.permutations[move], symmetries[normalize]);
        for (int new_position = 0; new_position < 24; ++new_position) {
          transition.destination_of_old[combined[new_position]] = new_position;
        }
        require(apply_mask(source_a, transition.destination_of_old) ==
                    index_.a_index.representatives[transition.destination_orbit],
                "precomputed A transition does not reach its representative");
        require(symmetry_transforms[normalize](moved_a) ==
                    index_.a_index.representatives[transition.destination_orbit],
                "precomputed A normalization semantic mismatch");
      }
    }
  }

  DecodedDense decode(uint64_t dense) const {
    require(dense < index_.total_orbits, "fast decode dense ID out of range");
    const auto next = std::upper_bound(index_.offsets.begin(), index_.offsets.end(), dense);
    require(next != index_.offsets.begin(), "fast dense block lookup failed");
    const size_t orbit = size_t(next - index_.offsets.begin() - 1);
    require(orbit < kAOrbits, "fast dense orbit overflow");
    const uint32_t local = dense - index_.offsets[orbit];
    const uint32_t tail = index_.blocks[orbit].local_select(local);
    return {uint16_t(orbit), decode_tail(index_.a_index.representatives[orbit], tail)};
  }

  uint64_t moved(const DecodedDense& source, int move) const {
    const FastTransition& transition = transitions_[source.orbit][move];
    const uint32_t destination_a = index_.a_index.representatives[transition.destination_orbit];
    const uint32_t b = apply_mask(source.state.b, transition.destination_of_old);
    const uint32_t c = apply_mask(source.state.c, transition.destination_of_old);
    const uint32_t tail = encode_tail(destination_a, b, c, source.state.parity ^ transition.parity);
    const OrbitBlock& block = index_.blocks[transition.destination_orbit];
    const uint32_t canonical = block.canonical_tail(tail);
    return index_.offsets[transition.destination_orbit] + block.local_rank(canonical);
  }

  void verify(int samples) const {
    std::mt19937_64 random(0x4d544d4f56454348ull);
    std::uniform_int_distribution<uint64_t> distribution(0, index_.total_orbits - 1);
    for (int sample = 0; sample < samples; ++sample) {
      const uint64_t dense = distribution(random);
      const DecodedDense decoded = decode(dense);
      require(index_.dense_id(decoded.state) == dense, "fast decoded representative mismatch");
      for (int move = 0; move < 36; ++move) {
        const uint64_t expected = index_.dense_id(moves_.literal_move(decoded.state, move));
        require(moved(decoded, move) == expected, "precomputed move differs from literal dense move");
      }
    }
  }

  uint64_t storage_bytes() const { return transitions_.size() * sizeof(transitions_[0]); }
  const FastTransition* transition_data() const {
    require(!transitions_.empty(), "empty dense move transition table");
    return transitions_.front().data();
  }
  size_t transition_count() const { return transitions_.size() * transitions_[0].size(); }

 private:
  const DenseFullOrbitIndex& index_;
  const LiteralMoves& moves_;
  std::vector<std::array<FastTransition, 36>> transitions_;

  static uint32_t apply_mask(uint32_t mask, const std::array<uint8_t, 24>& destination) {
    uint32_t result = 0;
    while (mask != 0) {
      const unsigned old = std::countr_zero(mask);
      result |= 1u << destination[old];
      mask &= mask - 1;
    }
    return result;
  }
};

template <class Function>
void parallel_ranges(unsigned threads, size_t size, Function&& function) {
  require(threads > 0, "parallel range requires a thread");
  threads = std::min<unsigned>(threads, std::max<size_t>(1, size));
  std::vector<std::thread> workers;
  std::vector<std::exception_ptr> errors(threads);
  workers.reserve(threads > 0 ? threads - 1 : 0);
  auto invoke = [&](unsigned thread) {
    try {
      const size_t begin = size * thread / threads;
      const size_t end = size * (thread + 1) / threads;
      function(thread, begin, end);
    } catch (...) {
      errors[thread] = std::current_exception();
    }
  };
  for (unsigned thread = 1; thread < threads; ++thread) workers.emplace_back(invoke, thread);
  invoke(0);
  for (auto& worker : workers) worker.join();
  for (const auto& error : errors) if (error) std::rethrow_exception(error);
}

class AtomicDenseBitset {
 public:
  AtomicDenseBitset(uint64_t bits, unsigned threads)
      : bit_count_(bits), word_count_((bits + 63) / 64),
        words_(std::make_unique<std::atomic<uint64_t>[]>(word_count_)) {
    static_assert(std::atomic<uint64_t>::is_always_lock_free);
    clear(threads);
  }

  bool insert(uint64_t index) {
    require(index < bit_count_, "atomic bitset insertion out of range");
    const uint64_t bit = uint64_t{1} << (index & 63);
    return !(words_[index >> 6].fetch_or(bit, std::memory_order_relaxed) & bit);
  }

  void set_unique(uint64_t index) {
    require(insert(index), "duplicate insertion into atomic frontier");
  }

  void clear(unsigned threads) {
    parallel_ranges(threads, word_count_, [&](unsigned, size_t begin, size_t end) {
      for (size_t word = begin; word < end; ++word) words_[word].store(0, std::memory_order_relaxed);
    });
  }

  void swap(AtomicDenseBitset& other) {
    require(bit_count_ == other.bit_count_, "atomic bitset size mismatch");
    words_.swap(other.words_);
  }

  uint64_t load_word(size_t word) const { return words_[word].load(std::memory_order_relaxed); }
  size_t words() const { return word_count_; }
  uint64_t bit_count() const { return bit_count_; }
  uint64_t storage_bytes() const { return word_count_ * sizeof(std::atomic<uint64_t>); }

 private:
  uint64_t bit_count_;
  size_t word_count_;
  std::unique_ptr<std::atomic<uint64_t>[]> words_;
};

struct AtomicWorkspace {
  AtomicDenseBitset visited, current, next;
  unsigned threads;

  AtomicWorkspace(uint64_t states, unsigned count)
      : visited(states, count), current(states, count), next(states, count), threads(count) {}
  void reset() { visited.clear(threads); current.clear(threads); next.clear(threads); }
  uint64_t storage_bytes() const {
    return visited.storage_bytes() + current.storage_bytes() + next.storage_bytes();
  }
};

std::set<uint64_t> targets(const DenseFullOrbitIndex& index, bool code46) {
  std::set<uint64_t> dense, raw;
  for (int block = 0; block < 3; ++block) {
    uint32_t a = 0;
    for (int p = block * 8; p < block * 8 + 8; ++p) a |= 1u << p;
    const auto inside = selected_positions(a), outside = selected_positions(kFull24 ^ a);
    const uint32_t b = relative_unrank(0, outside, 8);
    for (int cr : kTargetRanks) {
      if (code46 && cr != 23) continue;
      const EnhancedState state{a, b, relative_unrank(cr, inside, 4), 0};
      raw.insert(raw_encode(state));
      dense.insert(index.dense_id(state));
    }
  }
  require(raw.size() == (code46 ? 3u : 18u), "MT raw target count mismatch");
  uint64_t weight = 0;
  for (uint64_t id : dense) weight += index.orbit_weight(id);
  require(dense.size() == (code46 ? 1u : 4u) && weight == (code46 ? 3u : 18u),
          "MT quotient target checkpoint mismatch");
  return dense;
}

struct ThreadStats {
  uint64_t count = 0;
  uint64_t raw_weight = 0;
  uint64_t new_states = 0;
  std::array<uint64_t, 49> histogram{};
};

struct BenchmarkResult {
  uint64_t total_moves = 0;
  uint64_t seen = 0;
  double expansion_seconds = 0;
};

template <class Function>
void for_word_bits(const AtomicDenseBitset& bits, size_t begin, size_t end, Function&& function) {
  for (size_t word_index = begin; word_index < end; ++word_index) {
    uint64_t word = bits.load_word(word_index);
    while (word != 0) {
      const unsigned bit = std::countr_zero(word);
      const uint64_t dense = uint64_t(word_index) * 64 + bit;
      require(dense < bits.bit_count(), "atomic frontier padding bit set");
      function(dense);
      word &= word - 1;
    }
  }
}

BenchmarkResult bfs(const std::string& name, const std::set<uint64_t>& initial, int max_depth,
                    const DenseFullOrbitIndex& index, const DenseMoveEngine& engine,
                    AtomicWorkspace& workspace, unsigned threads) {
  workspace.reset();
  uint64_t expected_count = 0;
  for (uint64_t target : initial) {
    require(workspace.visited.insert(target), "duplicate MT visited target");
    workspace.current.set_unique(target);
    ++expected_count;
  }
  BenchmarkResult result;
  result.seen = expected_count;
  std::cout << "bfs_begin target " << name << " depth " << max_depth << " threads " << threads << '\n';
  for (int depth = 0; depth <= max_depth; ++depth) {
    std::vector<ThreadStats> local(threads);
    parallel_ranges(threads, workspace.current.words(), [&](unsigned thread, size_t begin, size_t end) {
      for_word_bits(workspace.current, begin, end, [&](uint64_t dense) {
        const uint8_t weight = index.orbit_weight(dense);
        ++local[thread].count;
        local[thread].raw_weight += weight;
        ++local[thread].histogram[weight];
      });
    });
    ThreadStats layer;
    for (const auto& part : local) {
      layer.count += part.count;
      layer.raw_weight += part.raw_weight;
      for (int weight = 1; weight <= 48; ++weight) layer.histogram[weight] += part.histogram[weight];
    }
    require(layer.count == expected_count, "MT frontier bit count mismatch");
    uint64_t histogram_count = 0, histogram_weight = 0;
    for (int weight = 1; weight <= 48; ++weight) {
      histogram_count += layer.histogram[weight];
      histogram_weight += uint64_t(weight) * layer.histogram[weight];
    }
    require(histogram_count == layer.count && histogram_weight == layer.raw_weight,
            "MT deterministic histogram mismatch");
    if (name == "all" && depth < int(kPublishedRaw.size()))
      require(layer.raw_weight == kPublishedRaw[depth], "MT published raw layer mismatch");
    if (name == "all" && depth < int(kPublishedCanonical.size()))
      require(layer.count == kPublishedCanonical[depth], "MT canonical layer mismatch");
    if (name == "code46" && depth == 0)
      require(layer.count == 1 && layer.raw_weight == 3, "MT code46 target mismatch");
    std::cout << "depth " << depth << " target " << name << " canonical " << layer.count
              << " raw_weight " << layer.raw_weight << " orbit_hist";
    for (int weight = 1; weight <= 48; ++weight)
      if (layer.histogram[weight]) std::cout << ' ' << weight << ':' << layer.histogram[weight];
    std::cout << '\n';
    if (depth == max_depth) break;

    local.assign(threads, ThreadStats{});
    const auto start = std::chrono::steady_clock::now();
    parallel_ranges(threads, workspace.current.words(), [&](unsigned thread, size_t begin, size_t end) {
      for_word_bits(workspace.current, begin, end, [&](uint64_t dense) {
        const DecodedDense source = engine.decode(dense);
        for (int move = 0; move < 36; ++move) {
          const uint64_t child = engine.moved(source, move);
          if (workspace.visited.insert(child)) {
            workspace.next.set_unique(child);
            ++local[thread].new_states;
          }
        }
      });
    });
    const auto finish = std::chrono::steady_clock::now();
    uint64_t new_states = 0;
    for (const auto& part : local) new_states += part.new_states;
    const uint64_t moves = layer.count * 36;
    const double elapsed = seconds(start, finish);
    result.total_moves += moves;
    result.expansion_seconds += elapsed;
    result.seen += new_states;
    std::cout << std::fixed << std::setprecision(6)
              << "expand depth " << depth << " target " << name << " moves " << moves
              << " new_states " << new_states << " seconds " << elapsed
              << " moves_per_second " << moves / elapsed << '\n';
    workspace.current.clear(threads);
    workspace.current.swap(workspace.next);
    expected_count = new_states;
  }
  std::cout << std::fixed << std::setprecision(6)
            << "bfs_end target " << name << " seen " << result.seen
            << " moves " << result.total_moves << " expansion_seconds " << result.expansion_seconds
            << " aggregate_moves_per_second " << result.total_moves / result.expansion_seconds << '\n';
  return result;
}

}  // namespace

#ifndef ENHANCED_DENSE_BFS_MT_NO_MAIN
int main(int argc, char** argv) {
  try {
    unsigned threads = 16;
    int all_depth = 7, code46_depth = 6;
    int move_checks = 1000;
    bool allow_large = false;
    for (int i = 1; i < argc; ++i) {
      const std::string argument = argv[i];
      if (argument == "--threads" && i + 1 < argc) threads = std::stoul(argv[++i]);
      else if (argument == "--all-depth" && i + 1 < argc) all_depth = std::stoi(argv[++i]);
      else if (argument == "--code46-depth" && i + 1 < argc) code46_depth = std::stoi(argv[++i]);
      else if (argument == "--move-checks" && i + 1 < argc) move_checks = std::stoi(argv[++i]);
      else if (argument == "--allow-large") allow_large = true;
      else fail("usage: enhanced_dense_bfs_mt [--threads N] [--all-depth N] [--code46-depth N] [--move-checks N] [--allow-large]");
    }
    require(threads > 0 && threads <= 32 && move_checks > 0, "invalid MT parameter");
    require(all_depth >= 0 && code46_depth >= 0, "negative MT depth");
    if ((all_depth > 7 || code46_depth > 7) && !allow_large)
      fail("depth above 7 requires --allow-large after reviewing the projection");

    const auto setup_start = std::chrono::steady_clock::now();
    const auto symmetries = enumerate_symmetries();
    std::vector<ChunkTransform> symmetry_transforms;
    symmetry_transforms.reserve(48);
    for (const auto& symmetry : symmetries) symmetry_transforms.emplace_back(symmetry);
    AOrbitIndex a_index(symmetries, symmetry_transforms);
    DenseFullOrbitIndex index(symmetry_transforms, a_index);
    LiteralMoves moves;
    DenseMoveEngine engine(index, moves, symmetries, symmetry_transforms);
    engine.verify(move_checks);
    const auto setup_finish = std::chrono::steady_clock::now();
    const auto all_targets = targets(index, false);
    const auto code46_targets = targets(index, true);
    AtomicWorkspace workspace(index.total_orbits, threads);
    const uint64_t available_ram_limit = uint64_t{20} << 30;
    require(workspace.storage_bytes() + engine.storage_bytes() < available_ram_limit,
            "MT workspace exceeds 20 GiB bound");

    std::cout << "threads " << threads << '\n'
              << "hardware_threads " << std::thread::hardware_concurrency() << '\n'
              << "full_orbit_count " << index.total_orbits << '\n'
              << "index_and_move_setup_seconds " << seconds(setup_start, setup_finish) << '\n'
              << "move_crosscheck_states " << move_checks << '\n'
              << "precomputed_a_move_bytes " << engine.storage_bytes() << '\n'
              << "atomic_workspace_bytes " << workspace.storage_bytes() << '\n'
              << "frontier_design atomic_visited_current_next_fixed_dense_bitsets\n";
    const BenchmarkResult all = bfs("all", all_targets, all_depth, index, engine, workspace, threads);
    const BenchmarkResult code46 = bfs("code46", code46_targets, code46_depth, index, engine, workspace, threads);
    const double rate = all.total_moves / all.expansion_seconds;
    const uint64_t move_ceiling = index.total_orbits * 36;
    const double projected_hours = move_ceiling / rate / 3600.0;
    const uint64_t one_bitset = workspace.visited.storage_bytes();
    const uint64_t index_payload = index.bitset_bytes + index.rank_bytes + index.action_bytes +
        a_index.orbit_by_rank.size() * sizeof(uint16_t) + a_index.symmetry_to_rep.size() +
        a_index.representatives.size() * sizeof(uint32_t) + index.offsets.size() * sizeof(uint64_t);
    const uint64_t nibble = (index.total_orbits + 1) / 2;
    std::cout << std::fixed << std::setprecision(6)
              << "projection_basis_moves_per_second " << rate << '\n'
              << "projection_depth12_move_ceiling " << move_ceiling << '\n'
              << "projection_depth12_hours_at_measured_rate " << projected_hours << '\n'
              << "projection_depth12_hours_at_half_measured_throughput " << projected_hours * 2 << '\n'
              << "distribution_bfs_payload_bytes "
              << (3 * one_bitset + index_payload + engine.storage_bytes()) << '\n'
              << "nibble_plus_two_frontiers_payload_bytes "
              << (nibble + 2 * one_bitset + index_payload + engine.storage_bytes()) << '\n'
              << "large_run_precondition_projection_le_6h " << (projected_hours <= 6 ? "yes" : "no") << '\n'
              << "large_run_precondition_ram_lt_20gib yes\n"
              << "large_run_started no\n"
              << "all_depth_reached " << all_depth << '\n'
              << "code46_depth_reached " << code46_depth << '\n'
              << "code46_aggregate_moves_per_second " << code46.total_moves / code46.expansion_seconds << '\n'
              << "status PASS\n";
    return 0;
  } catch (const std::exception& error) {
    std::cerr << "fatal: " << error.what() << '\n';
    return 2;
  }
}
#endif
