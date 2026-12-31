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

  \brief Generic Minhash signatures for fingerprints and sets of integer ids

  A Minhash signature is a short, fixed-size summary of a set. The fraction of
  matching elements in two signatures is an estimate of the Tanimoto (Jaccard)
  similarity s of the original sets. For signatures of length n, the standard
  error of the estimate is about sqrt(s*(1-s)/n), i.e. at most 0.03 for n=256.

  Signatures can use 8, 16, 32 or 64 bits per element. Narrower signatures are
  more compact, but distinct elements match by chance with a probability of
  about 1/2^bits: this is only noticeable with 8 bits (about 0.004).

  Use this module to estimate the Tanimoto similarity of existing fingerprints,
  or of any set of integer feature ids. To compute the MHFP fingerprint of a
  molecule, or to work with existing MHFP data, use
  MHFPFingerprints::MHFPEncoder instead. Values produced by the two
  implementations are not comparable, even when generated with the same seed and
  length. Please also note that MHFPEncoder::Distance() estimates
  1 - Tanimoto, while Minhash::TanimotoSimilarity() estimates Tanimoto.

  Example:
  \code
    Minhash::MinhashSignatureGenerator<std::uint32_t> generator(256);
    // fp1 and fp2 are SparseBitVect instances
    auto sig1 = generator(fp1.getBitSet()->begin(), fp1.getBitSet()->end());
    auto sig2 = generator(fp2.getBitSet()->begin(), fp2.getBitSet()->end());
    double similarity = Minhash::TanimotoSimilarity(sig1, sig2);
  \endcode

  References:
  - A. Z. Broder, "On the resemblance and containment of documents", Proceedings
    of Compression and Complexity of SEQUENCES 1997, 21-29 (Minhash signatures)
  - P. Li and A. C. König, "b-Bit Minwise Hashing", Proceedings of WWW 2010,
    671-680 (use of the b least significant bits of the min values)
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

//! Hashes x with the function identified by the given seed
/*!
  The seeded input is mixed using the finalizer of the SplitMix64 generator
  (https://prng.di.unimi.it/splitmix64.c). For any given seed this is a
  bijection of the 64-bit integers: distinct inputs never collide, and all the
  output bits depend on all the input bits.
*/
inline std::uint64_t hash(std::uint64_t x, std::uint64_t seed) {
  x ^= seed;
  x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9;
  x = (x ^ (x >> 27)) * 0x94d049bb133111eb;
  return x ^ (x >> 31);
}

//! An immutable sequence of minhash values, together with the seed of the
//! generator that produced it
/*!
  Only signatures generated from the same seed can be compared. The seed must
  therefore be preserved together with the values when a signature is stored,
  and used to construct the signature again.

  \tparam OutputType the unsigned integer type of the signature elements
*/
template <typename OutputType>
class MinhashSignature {
  static_assert(std::is_unsigned_v<OutputType> &&
                    !std::is_same_v<OutputType, bool>,
                "OutputType must be an unsigned integer type");

 public:
  using value_type = OutputType;
  using const_iterator = typename std::vector<OutputType>::const_iterator;

  //! Constructs a signature from its values
  /*!
    \param values the elements of the signature
    \param seed   the seed of the generator that produced the values
  */
  MinhashSignature(std::vector<OutputType> values, int seed)
      : d_values{std::move(values)}, d_seed{seed} {}

  //! \overload
  /*!
    The values are converted to OutputType: larger values are silently
    truncated.
  */
  template <typename InputIt>
  MinhashSignature(InputIt beginIt, InputIt endIt, int seed)
      : d_values(beginIt, endIt), d_seed{seed} {}

  //! returns the length of the signature
  std::size_t size() const { return d_values.size(); }
  //! returns the element at the given position, without bounds checking
  OutputType operator[](std::size_t pos) const { return d_values[pos]; }
  const_iterator begin() const { return d_values.begin(); }
  const_iterator end() const { return d_values.end(); }

  //! returns the elements of the signature
  const std::vector<OutputType> &getValues() const { return d_values; }
  //! returns the seed of the generator that produced the signature
  int getSeed() const { return d_seed; }

  //! signatures are equal if they have the same values and the same seed
  bool operator==(const MinhashSignature &other) const {
    return d_seed == other.d_seed && d_values == other.d_values;
  }
  bool operator!=(const MinhashSignature &other) const {
    return !(*this == other);
  }

 private:
  std::vector<OutputType> d_values;
  int d_seed;
};

//! Generates Minhash signatures of a given length
/*!
  Generators constructed with the same seed use the same sequence of hash
  functions, on all platforms: their signatures can be compared if they have the
  same length, and a shorter signature is a prefix of the longer ones.

  \tparam OutputType the unsigned integer type of the signature elements
*/
template <typename OutputType>
class MinhashSignatureGenerator {
 public:
  using SignatureType = MinhashSignature<OutputType>;

  //! Constructor
  /*!
    \param size the length of the generated signatures (must be > 0)
    \param seed the seed used to generate the collection of hash functions
  */
  MinhashSignatureGenerator(std::uint32_t size, int seed = 42) : d_seed{seed} {
    PRECONDITION(size, "The signature size must be larger than zero");

    // use the output of the random engine directly: unlike the standard
    // distributions, it's guaranteed to be the same on all platforms
    std::mt19937_64 rng(seed);

    // generate a collection of "size" unique seeds for the hash functions.
    // the seeds are kept in generation order, so that a shorter signature is
    // always a prefix of the longer ones generated from the same seed
    std::set<std::uint64_t> unique;
    d_hashSeeds.reserve(size);
    while (d_hashSeeds.size() < size) {
      std::uint64_t hashSeed = rng();
      if (unique.insert(hashSeed).second) {
        d_hashSeeds.push_back(hashSeed);
      }
    }
  }

  //! returns the length of the generated signatures
  std::uint32_t getSize() const {
    return static_cast<std::uint32_t>(d_hashSeeds.size());
  }
  //! returns the seed used to generate the collection of hash functions
  int getSeed() const { return d_seed; }

  //! Generates the signature of the set of ids in the [beginIt, endIt) range
  /*!
    The ids can be of any integer type. Signed values are first converted to the
    unsigned type of the same size (e.g. the bit ids that SparseBitVect stores
    as int), so that they produce the same signature as the corresponding
    unsigned ids. The order of the ids, and any duplicates, are irrelevant.

    The signature of an empty input has all its elements set to the max value of
    OutputType. The estimated similarity of two empty inputs is therefore 1.
  */
  template <typename InputIt>
  SignatureType operator()(InputIt beginIt, InputIt endIt) const {
    using InputType = typename std::iterator_traits<InputIt>::value_type;
    static_assert(
        std::is_integral_v<InputType> && !std::is_same_v<InputType, bool>,
        "The input elements must be integers");
    using UnsignedInputType = std::make_unsigned_t<InputType>;

    // visit the input only once, and for each element update the min values of
    // all the hash functions
    std::vector<std::uint64_t> minhashes(
        d_hashSeeds.size(), std::numeric_limits<std::uint64_t>::max());
    for (InputIt it{beginIt}; it != endIt; ++it) {
      const std::uint64_t x = static_cast<UnsignedInputType>(*it);
      for (std::size_t i = 0; i < d_hashSeeds.size(); ++i) {
        minhashes[i] = std::min(minhashes[i], hash(x, d_hashSeeds[i]));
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
    return SignatureType(std::move(values), d_seed);
  }

 private:
  int d_seed;
  std::vector<std::uint64_t> d_hashSeeds;
};

//! Estimates the Tanimoto similarity of two sets from their signatures
/*!
  The signatures must have the same length, and must be generated from the same
  seed.

  \returns the fraction of matching elements
*/
template <typename OutputType>
double TanimotoSimilarity(const MinhashSignature<OutputType> &sign1,
                          const MinhashSignature<OutputType> &sign2) {
  PRECONDITION(sign1.getSeed() == sign2.getSeed(),
               "The input signatures must be generated from the same seed");
  PRECONDITION(sign1.size() == sign2.size(),
               "The input signatures must have the same length");
  PRECONDITION(sign1.size(), "The input signatures can't be empty");

  int same{};

  for (auto it1 = sign1.begin(), it2 = sign2.begin();
       it1 != sign1.end() && it2 != sign2.end(); ++it1, ++it2) {
    if (*it1 == *it2) {
      same += 1;
    }
  }

  return static_cast<double>(same) / sign1.size();
}

//! Computes locality-sensitive hash (LSH) keys from a signature
/*!
  The signature is split into bands of consecutive rows, and a key is computed
  from each band. Two signatures are candidate neighbors if they have at least
  one key in common. For sets with Tanimoto similarity s this happens with a
  probability of about 1 - (1 - s^rows)^bands: using more rows makes the search
  more selective, using more bands makes it more sensitive.

  The band number is stored in the 8 most significant bits of the keys, so that
  only the keys from corresponding bands can match. The other 24 bits are a hash
  of the band: occasional false matches are possible, and the candidates should
  be verified.

  The keys don't include any information about the seed of the signature, or the
  number of bands and rows. Only keys computed with the same parameters can be
  compared, but this can't be verified: when the keys are stored, the parameters
  should be preserved too.

  \param bands     the number of bands, in the [1, 256] range
  \param rows      the number of rows in each band (must be > 0)
  \param signature the input signature, its length must equal bands*rows

  \returns a vector with one key for each band
*/
template <typename T>
std::vector<std::uint32_t> LocalitySensitiveHashKeys(int bands, int rows,
                                                     const T &signature) {
  // the band number is stored in the 8 most significant bits of the keys
  PRECONDITION(bands > 0 && bands <= 256,
               "The number of bands must be in the [1, 256] range");
  PRECONDITION(rows > 0, "The number of rows must be > 0");
  PRECONDITION(signature.size() == static_cast<std::size_t>(bands) * rows,
               "The length of the input signature must equal bands*rows");

  std::vector<std::uint32_t> keys;
  keys.reserve(bands);

  /*
   * compute the hash keys.
   * the rows from each band are first hashed together and then
   * prefixed with the band number to make sure that only the keys
   * from corresponding bands can match.
   */
  auto it = signature.begin();
  for (int band = 0; band < bands; ++band) {
    // https://stackoverflow.com/questions/20511347/a-good-hash-function-for-a-vector/72073933#72073933
    uint32_t key = band * 53;
    for (int row = 0; row < rows; ++row) {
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

}  // namespace Minhash
}  // namespace RDKit

#endif
