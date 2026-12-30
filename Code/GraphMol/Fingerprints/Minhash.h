//
//  Copyright (C) 2023, Riccardo Vianello
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

/*! \file Minhash.h

*/
#include <RDGeneral/export.h>
#ifndef RD_MINHASH_H_2023_06
#define RD_MINHASH_H_2023_06

#include <RDGeneral/Invariant.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <limits>
#include <random>
#include <set>
#include <type_traits>
#include <utility>
#include <vector>

namespace RDKit {
namespace Minhash {

// Hash x with the function identified by the given seed.
//
// The seeded input is mixed using the finalizer of the SplitMix64 generator
// (https://prng.di.unimi.it/splitmix64.c). For any given seed this is a
// bijection of the 64-bit integers: distinct inputs never collide, and all the
// output bits depend on all the input bits.
inline std::uint64_t hash(std::uint64_t x, std::uint64_t seed) {
  x ^= seed;
  x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9;
  x = (x ^ (x >> 27)) * 0x94d049bb133111eb;
  return x ^ (x >> 31);
}

// An immutable sequence of minhash values, together with the seed of the
// generator that produced it.
//
// Only signatures generated from the same seed can be compared. The seed must
// be therefore preserved together with the values when a signature is stored,
// and used to construct the signature again.
template <typename OutputType>
class MinhashSignature {
  static_assert(std::is_unsigned_v<OutputType> && !std::is_same_v<OutputType, bool>,
                "OutputType must be an unsigned integer type");
public:
  using value_type = OutputType;
  using const_iterator = typename std::vector<OutputType>::const_iterator;

  MinhashSignature(std::vector<OutputType> values, int seed)
    : values{std::move(values)}, seed{seed} {}

  template <typename InputIt>
  MinhashSignature(InputIt beginIt, InputIt endIt, int seed)
    : values(beginIt, endIt), seed{seed} {}

  std::size_t size() const { return values.size(); }
  OutputType operator[](std::size_t pos) const { return values[pos]; }
  const_iterator begin() const { return values.begin(); }
  const_iterator end() const { return values.end(); }

  const std::vector<OutputType> & getValues() const { return values; }
  int getSeed() const { return seed; }

  // signatures are equal if they have the same values and the same seed
  bool operator==(const MinhashSignature & other) const {
    return seed == other.seed && values == other.values;
  }
  bool operator!=(const MinhashSignature & other) const {
    return !(*this == other);
  }

private:
  std::vector<OutputType> values;
  int seed;
};

template <typename OutputType>
class MinhashSignatureGenerator {
public:
  using SignatureType = MinhashSignature<OutputType>;

  MinhashSignatureGenerator(std::uint32_t size, int rng_seed=42)
    : seed{rng_seed} {
    PRECONDITION(size, "The signature size must be larger than zero");

    // use the output of the random engine directly: unlike the standard
    // distributions, it's guaranteed to be the same on all platforms
    std::mt19937_64 rng(rng_seed);

    // generate a collection of "size" unique seeds for the hash functions.
    // the seeds are kept in generation order, so that a shorter signature is
    // always a prefix of the longer ones generated from the same rng_seed
    std::set<std::uint64_t> unique;
    seeds.reserve(size);
    while (seeds.size() < size) {
      std::uint64_t hash_seed = rng();
      if (unique.insert(hash_seed).second) {
        seeds.push_back(hash_seed);
      }
    }
  }

  // the length of the generated signatures
  std::uint32_t getSize() const { return static_cast<std::uint32_t>(seeds.size()); }
  // the seed used to generate the collection of hash functions
  int getSeed() const { return seed; }

  // the input elements can be of any integer type. signed values are first
  // converted to the unsigned type of the same size (e.g. the bit ids that
  // SparseBitVect stores as int), so that they produce the same signature as
  // the corresponding unsigned ids.
  //
  // the signature of an empty input has all its elements set to the max value
  // of OutputType
  template <typename InputIt>
  SignatureType operator()(InputIt beginIt, InputIt endIt) const
  {
    using InputType = typename std::iterator_traits<InputIt>::value_type;
    static_assert(std::is_integral_v<InputType> && !std::is_same_v<InputType, bool>,
                  "The input elements must be integers");
    using UnsignedInputType = std::make_unsigned_t<InputType>;

    // visit the input only once, and for each element update the min values of
    // all the hash functions
    std::vector<std::uint64_t> minhashes(
      seeds.size(), std::numeric_limits<std::uint64_t>::max());
    for (InputIt it{beginIt}; it != endIt; ++it) {
      const std::uint64_t x = static_cast<UnsignedInputType>(*it);
      for (std::size_t i = 0; i < seeds.size(); ++i) {
        minhashes[i] = std::min(minhashes[i], hash(x, seeds[i]));
      }
    }

    // only truncate the hashes after selecting the min values, and keep the
    // least significant bits (the most significant ones are biased towards
    // zero by the selection of the min value)
    std::vector<OutputType> values;
    values.reserve(minhashes.size());
    for (const auto minhash : minhashes) {
      values.push_back(static_cast<OutputType>(minhash));
    }
    return SignatureType(std::move(values), seed);
  }

private:
  int seed;
  std::vector<std::uint64_t> seeds;
};

template <typename OutputType>
double TanimotoSimilarity(const MinhashSignature<OutputType> & sign1,
                          const MinhashSignature<OutputType> & sign2)
{
  PRECONDITION(sign1.getSeed() == sign2.getSeed(), "The input signatures must be generated from the same seed");
  PRECONDITION(sign1.size() == sign2.size(), "The input signatures must have the same length");
  PRECONDITION(sign1.size(), "The input signatures can't be empty");

  int same{};

  for (auto it1 = sign1.begin(), it2 = sign2.begin();
       it1 != sign1.end() && it2 != sign2.end();
       ++it1, ++it2
      )
  {
    if (*it1 == *it2) {
      same += 1;
    }
  }

  return static_cast<double>(same)/sign1.size();
}

template <typename T>
std::vector<std::uint32_t> LocalitySensitiveHashKeys(int bands, int rows, const T & signature)
{
  // the band number is stored in the 8 most significant bits of the keys
  PRECONDITION(bands > 0 && bands <= 256, "The number of bands must be in the [1, 256] range");
  PRECONDITION(rows > 0, "The number of rows must be > 0");
  PRECONDITION(
    signature.size() == static_cast<std::size_t>(bands)*rows, "The length of the input signature must equal bands*rows");

  std::vector<std::uint32_t> keys;
  keys.reserve(bands);

  /*
   * compute the hash keys.
   * the rows from each band are first hashed together and then
   * prefixed with the band number to make sure that only the keys
   * from corresponding bands can match.
   */
  auto it = signature.begin();
  for (int band=0; band < bands; ++band) {
    // https://stackoverflow.com/questions/20511347/a-good-hash-function-for-a-vector/72073933#72073933
    uint32_t key = band * 53;
    for (int row=0; row < rows; ++row) {
      uint32_t x = *it++;
      x = ((x >> 16) ^ x) * 0x45d9f3b;
      x = ((x >> 16) ^ x) * 0x45d9f3b;
      x = (x >> 16) ^ x;
      key ^= x + 0x9e3779b9 + (key << 6) + (key >> 2);
    }
    // fold to 24 bits (http://isthe.com/chongo/tech/comp/fnv/#xor-fold)
    key = (key >> 24) ^ (key & (uint32_t)0xffffff);
    // put the band number in the most significant byte
    key |= (uint32_t)band << 24;

    keys.push_back(key);
  }

  return keys;
}

} // namespace Minhash
} // namespace RDKit

#endif
