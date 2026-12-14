#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <vector>

namespace {

constexpr int kN = 24;
constexpr int kRawA = 735471;       // C(24,8)
constexpr int kAOrbits = 15582;
constexpr int kB = 6435;            // C(16,8)/2
constexpr int kC = 35;              // C(8,4)/2
constexpr uint32_t kTail = uint32_t{kB} * kC * 2;  // 450450
constexpr uint64_t kRawCoordinateSize = uint64_t{kRawA} * kTail;
constexpr uint32_t kFull24 = (1u << 24) - 1;
constexpr uint16_t kNoOrbit = std::numeric_limits<uint16_t>::max();

[[noreturn]] void fail(const std::string& message) { throw std::runtime_error(message); }
void require(bool condition, const std::string& message) { if (!condition) fail(message); }

std::array<std::array<uint32_t, 25>, 25> make_choose() {
  std::array<std::array<uint32_t, 25>, 25> result{};
  for (int n = 0; n < 25; ++n) result[n][0] = result[n][n] = 1;
  for (int n = 1; n < 25; ++n)
    for (int k = 1; k <= n; ++k) result[n][k] = result[n - 1][k] + result[n - 1][k - 1];
  return result;
}
const auto kChoose = make_choose();

template <size_t Size>
void cycle4(std::array<uint8_t, Size>& values, int i, int j, int k, int l, int turn) {
  const uint8_t a = values[i], b = values[j], c = values[k], d = values[l];
  if (turn == 0) {
    values[i] = d; values[j] = a; values[k] = b; values[l] = c;
  } else if (turn == 1) {
    values[i] = c; values[j] = d; values[k] = a; values[l] = b;
  } else if (turn == 2) {
    values[i] = b; values[j] = c; values[k] = d; values[l] = a;
  } else fail("invalid turn key");
}

void center_move(std::array<uint8_t, 24>& values, int move) {
  require(move >= 0 && move < 36, "center move outside 0..35");
  const int turn = move % 3;
  switch (move / 3) {
    case 0: cycle4(values, 0, 1, 2, 3, turn); break;
    case 1: cycle4(values, 16, 17, 18, 19, turn); break;
    case 2: cycle4(values, 8, 9, 10, 11, turn); break;
    case 3: cycle4(values, 4, 5, 6, 7, turn); break;
    case 4: cycle4(values, 20, 21, 22, 23, turn); break;
    case 5: cycle4(values, 12, 13, 14, 15, turn); break;
    case 6:
      cycle4(values, 0, 1, 2, 3, turn);
      cycle4(values, 8, 20, 12, 16, turn);
      cycle4(values, 9, 21, 13, 17, turn);
      break;
    case 7:
      cycle4(values, 16, 17, 18, 19, turn);
      cycle4(values, 1, 15, 5, 9, turn);
      cycle4(values, 2, 12, 6, 10, turn);
      break;
    case 8:
      cycle4(values, 8, 9, 10, 11, turn);
      cycle4(values, 2, 19, 4, 21, turn);
      cycle4(values, 3, 16, 5, 22, turn);
      break;
    case 9:
      cycle4(values, 4, 5, 6, 7, turn);
      cycle4(values, 10, 18, 14, 22, turn);
      cycle4(values, 11, 19, 15, 23, turn);
      break;
    case 10:
      cycle4(values, 20, 21, 22, 23, turn);
      cycle4(values, 0, 8, 4, 14, turn);
      cycle4(values, 3, 11, 7, 13, turn);
      break;
    case 11:
      cycle4(values, 12, 13, 14, 15, turn);
      cycle4(values, 1, 20, 7, 18, turn);
      cycle4(values, 0, 23, 6, 17, turn);
      break;
    default: fail("unreachable center move family");
  }
}

void symmetry_generator(std::array<uint8_t, 24>& values, int generator) {
  if (generator == 0) {
    center_move(values, 19); center_move(values, 28);
  } else if (generator == 1) {
    center_move(values, 21); center_move(values, 32);
  } else if (generator == 2) {
    cycle4(values, 0, 3, 1, 2, 1); cycle4(values, 8, 11, 9, 10, 1);
    cycle4(values, 4, 7, 5, 6, 1); cycle4(values, 12, 15, 13, 14, 1);
    cycle4(values, 16, 19, 21, 22, 1); cycle4(values, 17, 18, 20, 23, 1);
  } else if (generator == 3) {
    center_move(values, 18); center_move(values, 29);
    center_move(values, 24); center_move(values, 35);
  } else fail("invalid symmetry generator");
}

using Permutation = std::array<uint8_t, 24>;

std::array<Permutation, 48> enumerate_symmetries() {
  std::array<Permutation, 48> result{};
  Permutation current{};
  for (int i = 0; i < 24; ++i) current[i] = i;
  for (int symmetry = 0; symmetry < 48; ++symmetry) {
    result[symmetry] = current;
    symmetry_generator(current, 0);
    if (symmetry % 2 == 1) symmetry_generator(current, 1);
    if (symmetry % 8 == 7) symmetry_generator(current, 2);
    if (symmetry % 16 == 15) symmetry_generator(current, 3);
  }
  auto sorted = result;
  std::sort(sorted.begin(), sorted.end());
  require(std::unique(sorted.begin(), sorted.end()) == sorted.end(), "symmetry enumeration is not size 48");
  return result;
}

Permutation compose(const Permutation& first, const Permutation& second) {
  Permutation result{};
  for (int position = 0; position < 24; ++position) result[position] = first[second[position]];
  return result;
}

struct ChunkTransform {
  std::array<uint32_t, 4096> low{};
  std::array<uint32_t, 4096> high{};

  explicit ChunkTransform(const Permutation& permutation) {
    std::array<uint32_t, 24> image_of_old{};
    for (int position = 0; position < 24; ++position) {
      image_of_old[permutation[position]] = 1u << position;
    }
    for (uint32_t value = 1; value < 4096; ++value) {
      const uint32_t bit = value & (~value + 1);
      const int index = std::countr_zero(bit);
      low[value] = low[value ^ bit] | image_of_old[index];
      high[value] = high[value ^ bit] | image_of_old[index + 12];
    }
  }

  uint32_t operator()(uint32_t mask) const {
    return low[mask & 0xfffu] | high[(mask >> 12) & 0xfffu];
  }
};

uint32_t rank_mask(uint32_t mask, int n, int k) {
  require((mask >> n) == 0 && std::popcount(mask) == k, "bad mask rank input");
  uint32_t rank = 0;
  int remaining = k;
  for (int position = n - 1; position >= 0; --position) {
    if ((mask >> position) & 1u) rank += kChoose[position][remaining--];
  }
  require(remaining == 0, "mask rank cardinality mismatch");
  return rank;
}

uint32_t unrank_mask(uint32_t rank, int n, int k) {
  require(rank < kChoose[n][k], "mask rank out of range");
  uint32_t result = 0;
  int remaining = k;
  for (int position = n - 1; position >= 0; --position) {
    if (rank >= kChoose[position][remaining]) {
      rank -= kChoose[position][remaining--];
      result |= 1u << position;
    }
  }
  require(rank == 0 && remaining == 0, "mask unrank failed");
  return result;
}

std::vector<int> selected_positions(uint32_t container) {
  std::vector<int> positions;
  for (int position = 0; position < 24; ++position)
    if ((container >> position) & 1u) positions.push_back(position);
  return positions;
}

uint32_t relative_rank(uint32_t container, uint32_t selected, int k) {
  require((selected & ~container) == 0 && std::popcount(selected) == k, "bad relative selection");
  const std::vector<int> positions = selected_positions(container);
  require(positions.size() == size_t(2 * k), "bad relative container size");
  const bool reference = (selected >> positions.back()) & 1u;
  uint32_t rank = 0;
  int remaining = k;
  for (int index = int(positions.size()) - 2; index >= 0; --index) {
    if (bool((selected >> positions[index]) & 1u) != reference) {
      rank += kChoose[index][remaining--];
    }
  }
  require(remaining == 0, "relative rank cardinality mismatch");
  return rank;
}

uint32_t relative_unrank(uint32_t rank, const std::vector<int>& positions, int k) {
  require(positions.size() == size_t(2 * k) && rank < kChoose[2 * k][k] / 2,
          "relative rank out of range");
  uint32_t selected = 0;
  int remaining = k;
  for (int index = int(positions.size()) - 2; index >= 0; --index) {
    if (rank >= kChoose[index][remaining]) {
      rank -= kChoose[index][remaining--];
      selected |= 1u << positions[index];
    }
  }
  require(rank == 0 && remaining == 0, "relative unrank failed");
  return selected;
}

struct EnhancedState {
  uint32_t a = 0;
  uint32_t b = 0;
  uint32_t c = 0;
  uint8_t parity = 0;
};

void validate(const EnhancedState& state) {
  require(std::popcount(state.a) == 8 && std::popcount(state.b) == 8 &&
              std::popcount(state.c) == 4 && !(state.a & state.b) && !(state.c & ~state.a) &&
              state.parity < 2,
          "invalid enhanced state");
}

uint32_t encode_tail(uint32_t a, uint32_t b, uint32_t c, int parity) {
  EnhancedState state{a, b, c, uint8_t(parity)};
  validate(state);
  const uint32_t br = relative_rank(kFull24 ^ a, b, 8);
  const uint32_t cr = relative_rank(a, c, 4);
  require(br < kB && cr < kC, "tail coordinate overflow");
  return ((br * kC + cr) << 1) | uint32_t(parity);
}

EnhancedState decode_tail(uint32_t a, uint32_t tail) {
  require(std::popcount(a) == 8 && tail < kTail, "tail decode input out of range");
  EnhancedState state;
  state.a = a;
  state.parity = tail & 1u;
  tail >>= 1;
  const uint32_t cr = tail % kC;
  const uint32_t br = tail / kC;
  state.b = relative_unrank(br, selected_positions(kFull24 ^ a), 8);
  state.c = relative_unrank(cr, selected_positions(a), 4);
  validate(state);
  require(encode_tail(state.a, state.b, state.c, state.parity) == ((br * kC + cr) << 1 | state.parity),
          "tail round trip failed");
  return state;
}

uint64_t raw_encode(const EnhancedState& state) {
  validate(state);
  return uint64_t(rank_mask(state.a, 24, 8)) * kTail + encode_tail(state.a, state.b, state.c, state.parity);
}

EnhancedState raw_decode(uint64_t identifier) {
  require(identifier < kRawCoordinateSize, "raw ID out of range");
  const uint32_t ar = identifier / kTail;
  const uint32_t tail = identifier % kTail;
  EnhancedState state = decode_tail(unrank_mask(ar, 24, 8), tail);
  require(raw_encode(state) == identifier, "raw coordinate round trip failed");
  return state;
}

struct AOrbitIndex {
  std::vector<uint32_t> masks_by_rank;
  std::vector<uint16_t> orbit_by_rank;
  std::vector<uint8_t> symmetry_to_rep;
  std::vector<uint32_t> representatives;
  std::vector<uint8_t> weights;
  std::array<uint8_t, 48> inverse{};

  AOrbitIndex(const std::array<Permutation, 48>& permutations,
              const std::vector<ChunkTransform>& transforms)
      : masks_by_rank(kRawA), orbit_by_rank(kRawA, kNoOrbit), symmetry_to_rep(kRawA, 0xffu) {
    Permutation identity{};
    for (int i = 0; i < 24; ++i) identity[i] = i;
    for (int left = 0; left < 48; ++left) {
      int found = -1;
      for (int right = 0; right < 48; ++right) {
        if (compose(permutations[left], permutations[right]) == identity &&
            compose(permutations[right], permutations[left]) == identity) {
          found = right;
          break;
        }
      }
      require(found >= 0, "symmetry inverse absent");
      inverse[left] = found;
    }
    for (int rank = 0; rank < kRawA; ++rank) masks_by_rank[rank] = unrank_mask(rank, 24, 8);

    std::array<uint32_t, 48> image_ranks{};
    for (int rank = 0; rank < kRawA; ++rank) {
      if (orbit_by_rank[rank] != kNoOrbit) continue;
      const uint16_t orbit = representatives.size();
      require(orbit < kAOrbits, "too many A orbits");
      const uint32_t representative = masks_by_rank[rank];
      representatives.push_back(representative);
      for (int symmetry = 0; symmetry < 48; ++symmetry) {
        const uint32_t image = transforms[symmetry](representative);
        const uint32_t image_rank = rank_mask(image, 24, 8);
        image_ranks[symmetry] = image_rank;
        if (orbit_by_rank[image_rank] == kNoOrbit) {
          orbit_by_rank[image_rank] = orbit;
          symmetry_to_rep[image_rank] = inverse[symmetry];
        } else {
          require(orbit_by_rank[image_rank] == orbit, "A orbit collision");
        }
      }
      auto sorted = image_ranks;
      std::sort(sorted.begin(), sorted.end());
      const int weight = std::unique(sorted.begin(), sorted.end()) - sorted.begin();
      require(weight > 0 && 48 % weight == 0, "invalid A orbit weight");
      weights.push_back(weight);
    }
    require(representatives.size() == kAOrbits, "A orbit count is not 15582");
    for (int rank = 0; rank < kRawA; ++rank) {
      require(orbit_by_rank[rank] != kNoOrbit && symmetry_to_rep[rank] < 48,
              "unassigned raw A coordinate");
      const uint16_t orbit = orbit_by_rank[rank];
      require(transforms[symmetry_to_rep[rank]](masks_by_rank[rank]) == representatives[orbit],
              "stored symmetry does not send A to its representative");
    }
  }
};

struct RankBitset {
  static constexpr size_t kWordsPerSuper = 8;
  std::vector<uint64_t> words;
  std::vector<uint32_t> prefix;
  uint32_t count = 0;

  void initialize() {
    require(words.empty(), "representative bitset initialized twice");
    words.assign((kTail + 63) / 64, 0);
  }

  void set(uint32_t index) {
    require(index < kTail, "bitset index out of range");
    words[index >> 6] |= uint64_t{1} << (index & 63);
  }

  bool test(uint32_t index) const {
    require(index < kTail, "bitset test out of range");
    return (words[index >> 6] >> (index & 63)) & 1u;
  }

  void build_rank() {
    const size_t supers = (words.size() + kWordsPerSuper - 1) / kWordsPerSuper;
    prefix.assign(supers + 1, 0);
    uint32_t running = 0;
    for (size_t super = 0; super < supers; ++super) {
      prefix[super] = running;
      const size_t end = std::min(words.size(), (super + 1) * kWordsPerSuper);
      for (size_t word = super * kWordsPerSuper; word < end; ++word) running += std::popcount(words[word]);
    }
    prefix[supers] = running;
    count = running;
  }

  uint32_t rank(uint32_t index) const {
    require(index < kTail && !prefix.empty(), "rank query before index construction");
    const size_t word_index = index >> 6;
    const size_t super = word_index / kWordsPerSuper;
    uint32_t result = prefix[super];
    for (size_t word = super * kWordsPerSuper; word < word_index; ++word) result += std::popcount(words[word]);
    const unsigned offset = index & 63;
    const uint64_t below = offset == 0 ? 0 : (uint64_t{1} << offset) - 1;
    result += std::popcount(words[word_index] & below);
    return result;
  }

  uint32_t select(uint32_t ordinal) const {
    require(ordinal < count && !prefix.empty(), "select ordinal out of range");
    const auto next = std::upper_bound(prefix.begin(), prefix.end(), ordinal);
    require(next != prefix.begin(), "select superblock lookup failed");
    const size_t super = size_t(next - prefix.begin() - 1);
    uint32_t remaining = ordinal - prefix[super];
    const size_t end = std::min(words.size(), (super + 1) * kWordsPerSuper);
    for (size_t word_index = super * kWordsPerSuper; word_index < end; ++word_index) {
      uint64_t word = words[word_index];
      const uint32_t bits = std::popcount(word);
      if (remaining >= bits) {
        remaining -= bits;
        continue;
      }
      while (remaining-- != 0) word &= word - 1;
      const uint32_t result = uint32_t(word_index * 64 + std::countr_zero(word));
      require(result < kTail, "select reached padding bit");
      return result;
    }
    fail("select did not find an indexed bit");
  }
};

struct TailAction {
  std::vector<uint16_t> b;
  std::array<uint8_t, kC> c{};
};

struct OrbitBlock {
  uint8_t a_weight = 0;
  std::vector<uint8_t> stabilizer;
  std::vector<TailAction> actions;
  RankBitset representatives;
  uint32_t orbit_count = 0;
  uint64_t raw_weight_sum = 0;
  bool nontrivial = false;

  uint32_t canonical_tail(uint32_t tail) const {
    require(tail < kTail, "canonical tail input out of range");
    if (!nontrivial) return tail;
    const uint32_t parity = tail & 1u;
    const uint32_t pair = tail >> 1;
    const uint32_t br = pair / kC, cr = pair % kC;
    uint32_t best = std::numeric_limits<uint32_t>::max();
    for (const auto& action : actions) {
      best = std::min(best, uint32_t(action.b[br]) * kC + action.c[cr]);
    }
    return (best << 1) | parity;
  }

  uint8_t tail_orbit_weight(uint32_t tail) const {
    require(tail < kTail, "tail orbit input out of range");
    if (!nontrivial) return 1;
    const uint32_t pair = tail >> 1;
    const uint32_t br = pair / kC, cr = pair % kC;
    std::array<uint32_t, 16> images{};
    require(actions.size() <= images.size(), "unexpectedly large A stabilizer");
    for (size_t i = 0; i < actions.size(); ++i) images[i] = uint32_t(actions[i].b[br]) * kC + actions[i].c[cr];
    std::sort(images.begin(), images.begin() + actions.size());
    return std::unique(images.begin(), images.begin() + actions.size()) - images.begin();
  }

  uint32_t local_rank(uint32_t canonical) const {
    if (!nontrivial) return canonical;
    require(representatives.test(canonical), "canonical tail missing from representative bitset");
    return representatives.rank(canonical);
  }

  uint32_t local_select(uint32_t local) const {
    if (!nontrivial) {
      require(local < kTail, "trivial local tail out of range");
      return local;
    }
    return representatives.select(local);
  }
};

TailAction build_tail_action(uint32_t a, uint8_t symmetry, const ChunkTransform& transform) {
  const std::vector<int> outside = selected_positions(kFull24 ^ a);
  const std::vector<int> inside = selected_positions(a);
  std::vector<uint32_t> b_masks(kB);
  std::array<uint32_t, kC> c_masks{};
  for (int rank = 0; rank < kB; ++rank) b_masks[rank] = relative_unrank(rank, outside, 8);
  for (int rank = 0; rank < kC; ++rank) c_masks[rank] = relative_unrank(rank, inside, 4);

  TailAction action;
  action.b.resize(kB);
  std::vector<uint8_t> seen_b(kB, 0), seen_c(kC, 0);
  for (int rank = 0; rank < kB; ++rank) {
    const uint32_t image_rank = relative_rank(kFull24 ^ a, transform(b_masks[rank]), 8);
    require(image_rank < kB && !seen_b[image_rank], "stabilizer B action is not a permutation");
    seen_b[image_rank] = 1;
    action.b[rank] = image_rank;
  }
  for (int rank = 0; rank < kC; ++rank) {
    const uint32_t image_rank = relative_rank(a, transform(c_masks[rank]), 4);
    require(image_rank < kC && !seen_c[image_rank], "stabilizer C action is not a permutation");
    seen_c[image_rank] = 1;
    action.c[rank] = image_rank;
  }
  (void)symmetry;
  return action;
}

struct DenseFullOrbitIndex {
  const std::vector<ChunkTransform>& transforms;
  const AOrbitIndex& a_index;
  std::vector<OrbitBlock> blocks;
  std::vector<uint64_t> offsets;
  uint64_t total_orbits = 0;
  uint64_t raw_orbit_weight_sum = 0;
  uint64_t tail_coordinates_canonicalized = 0;
  uint64_t bitset_bytes = 0;
  uint64_t rank_bytes = 0;
  uint64_t action_bytes = 0;
  uint64_t burnside_checks = 0;

  DenseFullOrbitIndex(const std::vector<ChunkTransform>& symmetry_transforms,
                      const AOrbitIndex& index)
      : transforms(symmetry_transforms), a_index(index), blocks(kAOrbits), offsets(kAOrbits + 1, 0) {
    for (int orbit = 0; orbit < kAOrbits; ++orbit) {
      OrbitBlock& block = blocks[orbit];
      block.a_weight = a_index.weights[orbit];
      const uint32_t a = a_index.representatives[orbit];
      for (int symmetry = 0; symmetry < 48; ++symmetry) {
        if (transforms[symmetry](a) == a) block.stabilizer.push_back(symmetry);
      }
      require(block.stabilizer.size() == 48u / block.a_weight, "A stabilizer size mismatch");
      block.nontrivial = block.stabilizer.size() > 1;
      if (!block.nontrivial) {
        block.orbit_count = kTail;
        block.raw_weight_sum = uint64_t(block.a_weight) * kTail;
      } else {
        block.representatives.initialize();
        block.actions.reserve(block.stabilizer.size());
        for (uint8_t symmetry : block.stabilizer) {
          block.actions.push_back(build_tail_action(a, symmetry, transforms[symmetry]));
        }
        uint64_t burnside_numerator = 0;
        for (const auto& action : block.actions) {
          uint64_t fixed_b = 0, fixed_c = 0;
          for (int rank = 0; rank < kB; ++rank) fixed_b += action.b[rank] == rank;
          for (int rank = 0; rank < kC; ++rank) fixed_c += action.c[rank] == rank;
          burnside_numerator += fixed_b * fixed_c * 2;  // parity is invariant.
        }

        for (uint32_t tail = 0; tail < kTail; ++tail) {
          const uint32_t representative = block.canonical_tail(tail);
          require(representative <= tail, "tail canonicalizer did not choose a minimum");
          if (representative == tail) {
            block.representatives.set(tail);
            block.raw_weight_sum += uint64_t(block.a_weight) * block.tail_orbit_weight(tail);
          }
        }
        tail_coordinates_canonicalized += kTail;
        block.representatives.build_rank();
        block.orbit_count = block.representatives.count;
        require(burnside_numerator % block.actions.size() == 0, "nonintegral tail Burnside count");
        require(burnside_numerator / block.actions.size() == block.orbit_count,
                "bitset tail-orbit count disagrees with Burnside");
        require(block.raw_weight_sum == uint64_t(block.a_weight) * kTail,
                "tail orbit weights do not cover the raw block");
        ++burnside_checks;
        bitset_bytes += block.representatives.words.size() * sizeof(uint64_t);
        rank_bytes += block.representatives.prefix.size() * sizeof(uint32_t);
        for (const auto& action : block.actions) {
          action_bytes += action.b.size() * sizeof(uint16_t) + action.c.size() * sizeof(uint8_t);
        }
      }
      offsets[orbit + 1] = offsets[orbit] + block.orbit_count;
      raw_orbit_weight_sum += block.raw_weight_sum;
    }
    total_orbits = offsets.back();
  }

  uint64_t dense_id(const EnhancedState& raw) const {
    validate(raw);
    const uint32_t a_rank = rank_mask(raw.a, 24, 8);
    const uint16_t orbit = a_index.orbit_by_rank[a_rank];
    require(orbit < blocks.size(), "raw A orbit lookup failed");
    const uint8_t symmetry = a_index.symmetry_to_rep[a_rank];
    EnhancedState normalized{
        transforms[symmetry](raw.a), transforms[symmetry](raw.b),
        transforms[symmetry](raw.c), raw.parity};
    require(normalized.a == a_index.representatives[orbit], "A normalization failed");
    const OrbitBlock& block = blocks[orbit];
    const uint32_t tail = encode_tail(normalized.a, normalized.b, normalized.c, normalized.parity);
    const uint32_t representative = block.canonical_tail(tail);
    const uint64_t dense = offsets[orbit] + block.local_rank(representative);
    require(dense < offsets[orbit + 1], "dense local rank overflow");
    return dense;
  }

  EnhancedState representative(uint64_t dense) const {
    require(dense < total_orbits, "dense ID out of range");
    const auto next = std::upper_bound(offsets.begin(), offsets.end(), dense);
    require(next != offsets.begin(), "dense block lookup failed");
    const size_t orbit = size_t(next - offsets.begin() - 1);
    require(orbit < blocks.size(), "dense block index overflow");
    const uint32_t local = dense - offsets[orbit];
    const uint32_t tail = blocks[orbit].local_select(local);
    return decode_tail(a_index.representatives[orbit], tail);
  }

  uint8_t orbit_weight(uint64_t dense) const {
    const EnhancedState state = representative(dense);
    const uint16_t orbit = a_index.orbit_by_rank[rank_mask(state.a, 24, 8)];
    const uint32_t tail = encode_tail(state.a, state.b, state.c, state.parity);
    const uint32_t result = uint32_t(blocks[orbit].a_weight) * blocks[orbit].tail_orbit_weight(tail);
    require(result > 0 && 48 % result == 0, "invalid full orbit weight");
    return result;
  }
};

EnhancedState transform_state(const EnhancedState& state, const ChunkTransform& transform) {
  return {transform(state.a), transform(state.b), transform(state.c), state.parity};
}

uint64_t direct_canonical(const EnhancedState& state, const std::vector<ChunkTransform>& transforms) {
  uint64_t best = std::numeric_limits<uint64_t>::max();
  for (const auto& transform : transforms) best = std::min(best, raw_encode(transform_state(state, transform)));
  return best;
}

uint8_t direct_orbit_weight(const EnhancedState& state, const std::vector<ChunkTransform>& transforms) {
  std::array<uint64_t, 48> images{};
  for (int symmetry = 0; symmetry < 48; ++symmetry) images[symmetry] = raw_encode(transform_state(state, transforms[symmetry]));
  std::sort(images.begin(), images.end());
  return std::unique(images.begin(), images.end()) - images.begin();
}

void verify_random_round_trips(const DenseFullOrbitIndex& index,
                               const std::vector<ChunkTransform>& transforms,
                               int samples) {
  std::mt19937_64 random(0x46554c4c4f524249ull);
  std::uniform_int_distribution<uint64_t> raw_distribution(0, kRawCoordinateSize - 1);
  std::uniform_int_distribution<uint64_t> dense_distribution(0, index.total_orbits - 1);
  for (int sample = 0; sample < samples; ++sample) {
    const uint64_t raw_id = raw_distribution(random);
    const EnhancedState raw = raw_decode(raw_id);
    const uint64_t dense = index.dense_id(raw);
    const EnhancedState representative = index.representative(dense);
    require(index.dense_id(representative) == dense, "raw -> dense -> representative round trip failed");
    require(raw_encode(representative) == direct_canonical(raw, transforms),
            "dense representative differs from full 48-image minimum");
    require(index.orbit_weight(dense) == direct_orbit_weight(raw, transforms),
            "indexed orbit weight differs from direct 48-image weight");

    const uint64_t random_dense = dense_distribution(random);
    const EnhancedState dense_representative = index.representative(random_dense);
    require(index.dense_id(dense_representative) == random_dense,
            "dense -> representative -> dense round trip failed");
    require(raw_encode(dense_representative) == direct_canonical(dense_representative, transforms),
            "selected representative is not full-canonical");
    require(index.orbit_weight(random_dense) == direct_orbit_weight(dense_representative, transforms),
            "selected representative orbit weight mismatch");
  }
}

double seconds(std::chrono::steady_clock::time_point start,
               std::chrono::steady_clock::time_point finish) {
  return std::chrono::duration<double>(finish - start).count();
}

}  // namespace

int main(int argc, char** argv) {
  try {
    int samples = 5000;
    for (int i = 1; i < argc; ++i) {
      const std::string argument = argv[i];
      if (argument == "--samples" && i + 1 < argc) samples = std::stoi(argv[++i]);
      else fail("usage: full_orbit_index [--samples N]");
    }
    require(samples > 0, "sample count must be positive");
    require(kTail == 450450 && kRawCoordinateSize == 331292911950ull,
            "enhanced coordinate size checkpoint failed");

    const auto total_start = std::chrono::steady_clock::now();
    const auto permutations = enumerate_symmetries();
    std::vector<ChunkTransform> transforms;
    transforms.reserve(48);
    for (const auto& permutation : permutations) transforms.emplace_back(permutation);
    const auto symmetry_finish = std::chrono::steady_clock::now();

    AOrbitIndex a_index(permutations, transforms);
    const auto a_finish = std::chrono::steady_clock::now();
    std::array<uint32_t, 49> distribution{};
    uint64_t a_raw_weight_sum = 0;
    for (uint8_t weight : a_index.weights) {
      ++distribution[weight];
      a_raw_weight_sum += weight;
    }
    require(distribution[3] == 1 && distribution[6] == 6 && distribution[12] == 28 &&
                distribution[24] == 465 && distribution[48] == 15082,
            "A orbit stabilizer distribution mismatch");
    require(a_raw_weight_sum == kRawA, "A orbit weights do not cover C(24,8)");
    const uint64_t nontrivial = distribution[3] + distribution[6] + distribution[12] + distribution[24];
    require(nontrivial == 500, "nontrivial A stabilizer count is not 500");

    DenseFullOrbitIndex index(transforms, a_index);
    const auto index_finish = std::chrono::steady_clock::now();
    require(index.burnside_checks == 500, "did not Burnside-check all 500 nontrivial tail blocks");
    require(index.tail_coordinates_canonicalized == uint64_t{500} * kTail,
            "did not canonicalize all 450450 tails for each nontrivial A representative");
    require(index.raw_orbit_weight_sum == kRawCoordinateSize,
            "full orbit weights do not cover the raw enhanced coordinate");
    require(index.raw_orbit_weight_sum == a_raw_weight_sum * kTail,
            "raw Burnside-weight sum disagrees with A-weight product");

    verify_random_round_trips(index, transforms, samples);
    const auto verify_finish = std::chrono::steady_clock::now();

    const uint64_t nibble_bytes = (index.total_orbits + 1) / 2;
    const uint64_t compact_index_bytes = index.bitset_bytes + index.rank_bytes + index.action_bytes +
        a_index.orbit_by_rank.size() * sizeof(uint16_t) +
        a_index.symmetry_to_rep.size() * sizeof(uint8_t) +
        a_index.representatives.size() * sizeof(uint32_t) +
        index.offsets.size() * sizeof(uint64_t);

    std::cout << "raw_coordinate_size " << kRawCoordinateSize << '\n'
              << "tail_coordinates " << kTail << '\n'
              << "a_orbits " << a_index.representatives.size() << '\n'
              << "a_weight_3 " << distribution[3] << '\n'
              << "a_weight_6 " << distribution[6] << '\n'
              << "a_weight_12 " << distribution[12] << '\n'
              << "a_weight_24 " << distribution[24] << '\n'
              << "a_weight_48 " << distribution[48] << '\n'
              << "nontrivial_a_stabilizers " << nontrivial << '\n'
              << "tail_coordinates_canonicalized " << index.tail_coordinates_canonicalized << '\n'
              << "tail_burnside_checks " << index.burnside_checks << '\n'
              << "full_orbit_count " << index.total_orbits << '\n'
              << "raw_burnside_weight_sum " << index.raw_orbit_weight_sum << '\n'
              << "nibble_distance_bytes " << nibble_bytes << '\n'
              << std::fixed << std::setprecision(6)
              << "nibble_distance_gib " << double(nibble_bytes) / double(uint64_t{1} << 30) << '\n'
              << "rep_bitset_bytes " << index.bitset_bytes << '\n'
              << "rank_index_bytes " << index.rank_bytes << '\n'
              << "stabilizer_action_bytes " << index.action_bytes << '\n'
              << "compact_index_estimated_bytes " << compact_index_bytes << '\n'
              << "random_raw_round_trips " << samples << '\n'
              << "random_dense_round_trips " << samples << '\n'
              << "symmetry_setup_seconds " << seconds(total_start, symmetry_finish) << '\n'
              << "a_orbit_seconds " << seconds(symmetry_finish, a_finish) << '\n'
              << "tail_index_seconds " << seconds(a_finish, index_finish) << '\n'
              << "round_trip_verify_seconds " << seconds(index_finish, verify_finish) << '\n'
              << "total_seconds " << seconds(total_start, verify_finish) << '\n'
              << "status PASS\n";
    return 0;
  } catch (const std::exception& error) {
    std::cerr << "fatal: " << error.what() << '\n';
    return 2;
  }
}
