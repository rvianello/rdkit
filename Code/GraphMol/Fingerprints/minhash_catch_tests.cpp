//
//  Copyright (C) 2023-2026, Riccardo Vianello
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

#include <catch2/catch_all.hpp>

#include <GraphMol/RDKitBase.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/Fingerprints/Minhash.h>
#include <GraphMol/Fingerprints/MorganGenerator.h>
#include <DataStructs/BitOps.h>
#include <DataStructs/SparseBitVect.h>

#include <algorithm>
#include <cstdint>
#include <iterator>
#include <limits>
#include <list>
#include <memory>
#include <set>
#include <sstream>
#include <vector>

using namespace RDKit;
using Catch::Matchers::WithinAbs;

namespace {
std::unique_ptr<SparseBitVect> getSparseFingerprint(const ROMol &mol) {
  std::unique_ptr<FingerprintGenerator<std::uint32_t>> fpGenerator{
      MorganFingerprint::getMorganGenerator<std::uint32_t>(2, false)};
  return std::unique_ptr<SparseBitVect>{fpGenerator->getSparseFingerprint(mol)};
}

template <typename OutputType>
Minhash::MinhashSignature<OutputType> getSignature(
    const Minhash::MinhashSignatureGenerator<OutputType> &generator,
    const SparseBitVect &fp) {
  return generator(fp.getBitSet()->begin(), fp.getBitSet()->end());
}
}  // namespace

TEMPLATE_TEST_CASE("Minhash similarity of molecular fingerprints", "[minhash]",
                   std::uint8_t, std::uint16_t, std::uint32_t) {
  auto mol1 = "O=C(O)CC1CC1"_smiles;
  REQUIRE(mol1);
  auto mol2 = "O=C(O)CC1CCC1"_smiles;
  REQUIRE(mol2);
  auto fp1 = getSparseFingerprint(*mol1);
  REQUIRE(fp1->getNumOnBits() == 16);
  auto fp2 = getSparseFingerprint(*mol2);
  REQUIRE(fp2->getNumOnBits() == 18);
  // the exact value that is estimated by the signatures
  REQUIRE_THAT(TanimotoSimilarity(*fp1, *fp2), WithinAbs(0.789474, 1e-6));

  Minhash::MinhashSignatureGenerator<TestType> generator(256);
  CHECK_THAT(Minhash::TanimotoSimilarity(getSignature(generator, *fp1),
                                         getSignature(generator, *fp2)),
             WithinAbs(0.81640625, 1e-6));
}

TEMPLATE_TEST_CASE("Minhash signature properties", "[minhash]", std::uint8_t,
                   std::uint16_t, std::uint32_t) {
  Minhash::MinhashSignatureGenerator<TestType> generator(256);
  auto similarity = [&](const std::vector<std::uint32_t> &v1,
                        const std::vector<std::uint32_t> &v2) {
    return Minhash::TanimotoSimilarity(generator(v1.begin(), v1.end()),
                                       generator(v2.begin(), v2.end()));
  };

  std::vector<std::uint32_t> input1;
  std::vector<std::uint32_t> input2;
  for (std::uint32_t i = 0; i < 40; ++i) {
    input1.push_back(100 + i);
    input2.push_back(1000 + i);
  }

  SECTION("identical inputs") {
    CHECK(similarity(input1, input1) == 1.0);
    const std::vector<std::uint32_t> reversed(input1.rbegin(), input1.rend());
    CHECK(similarity(input1, reversed) == 1.0);
  }
  SECTION("disjoint inputs") { CHECK(similarity(input1, input2) < 0.05); }
  SECTION("inputs sharing the 0 id are not identical") {
    input1.push_back(0);
    input2.push_back(0);
    // the exact similarity is 1/81
    CHECK(similarity(input1, input2) < 0.05);
  }
  SECTION("a shorter signature is a prefix of a longer one") {
    Minhash::MinhashSignatureGenerator<TestType> shortGenerator(64);
    auto signature = generator(input1.begin(), input1.end());
    auto shortSignature = shortGenerator(input1.begin(), input1.end());
    REQUIRE(shortSignature.size() == 64);
    CHECK(std::equal(shortSignature.begin(), shortSignature.end(),
                     signature.begin()));
  }
  SECTION("empty input") {
    const std::vector<std::uint32_t> empty;
    auto signature = generator(empty.begin(), empty.end());
    REQUIRE(signature.size() == 256);
    CHECK(std::all_of(signature.begin(), signature.end(), [](auto value) {
      return value == std::numeric_limits<TestType>::max();
    }));
    CHECK(similarity(empty, empty) == 1.0);
  }
}

TEST_CASE("Minhash input types", "[minhash]") {
  Minhash::MinhashSignatureGenerator<std::uint32_t> generator(64);

  // the same 32-bit ids, stored using different integer types
  const std::vector<std::uint32_t> ids{7, 0x7fffffff, 0x80000000, 0xfffffff0};
  const auto signature = generator(ids.begin(), ids.end());

  SECTION("signed ids") {
    std::vector<std::int32_t> signedIds;
    for (auto id : ids) {
      signedIds.push_back(static_cast<std::int32_t>(id));
    }
    CHECK(generator(signedIds.begin(), signedIds.end()) == signature);
  }
  SECTION("64-bit ids") {
    const std::vector<std::uint64_t> wideIds(ids.begin(), ids.end());
    CHECK(generator(wideIds.begin(), wideIds.end()) == signature);

    // the most significant bits are not ignored
    const std::vector<std::uint64_t> id1{7};
    const std::vector<std::uint64_t> id2{7 + (std::uint64_t(1) << 32)};
    CHECK(generator(id1.begin(), id1.end()) !=
          generator(id2.begin(), id2.end()));
  }
  SECTION("single-pass input iterators") {
    std::istringstream stream("7 2147483647 2147483648 4294967280");
    CHECK(generator(std::istream_iterator<std::uint32_t>(stream),
                    std::istream_iterator<std::uint32_t>()) == signature);
  }
}

TEST_CASE("Minhash signature construction and seed", "[minhash]") {
  using Generator = Minhash::MinhashSignatureGenerator<std::uint16_t>;
  using Signature = Minhash::MinhashSignature<std::uint16_t>;

  const std::vector<std::uint32_t> input{1, 2, 3};
  Generator generator(64);
  const auto signature = generator(input.begin(), input.end());

  SECTION("accessors") {
    CHECK(generator.getSize() == 64);
    CHECK(generator.getSeed() == 42);
    CHECK(signature.size() == 64);
    CHECK(signature.getSeed() == 42);
    CHECK(Generator(64, -7).getSeed() == -7);
  }
  SECTION("construction from the values and the seed") {
    const Signature fromVector(signature.getValues(), signature.getSeed());
    CHECK(fromVector == signature);
    CHECK(Minhash::TanimotoSimilarity(fromVector, signature) == 1.0);

    const std::list<std::uint16_t> values(signature.begin(), signature.end());
    CHECK(Signature(values.begin(), values.end(), signature.getSeed()) ==
          signature);

    const std::uint16_t *data = signature.getValues().data();
    CHECK(Signature(data, data + signature.size(), signature.getSeed()) ==
          signature);
  }
  SECTION("incompatible signatures") {
    const auto otherSeed = Generator(64, -7)(input.begin(), input.end());
    CHECK(otherSeed.getSeed() == -7);
    CHECK_THROWS_AS(Minhash::TanimotoSimilarity(signature, otherSeed),
                    Invar::Invariant);

    const Signature sameValues(signature.getValues(), 43);
    CHECK(sameValues != signature);
    CHECK_THROWS_AS(Minhash::TanimotoSimilarity(signature, sameValues),
                    Invar::Invariant);

    const auto otherSize = Generator(32)(input.begin(), input.end());
    CHECK_THROWS_AS(Minhash::TanimotoSimilarity(signature, otherSize),
                    Invar::Invariant);
  }
  SECTION("invalid generator size") {
    CHECK_THROWS_AS(Generator(0), Invar::Invariant);
  }
}

TEST_CASE("Minhash::TanimotoSimilarity doesn't interfere with bit vectors",
          "[minhash]") {
  using namespace RDKit::Minhash;

  SparseBitVect fp1(64);
  SparseBitVect fp2(64);
  fp1.setBit(1);
  fp1.setBit(2);
  fp2.setBit(2);
  CHECK_THAT(TanimotoSimilarity(fp1, fp2), WithinAbs(0.5, 1e-6));

  MinhashSignatureGenerator<std::uint32_t> generator(64);
  auto signature = getSignature(generator, fp1);
  CHECK(TanimotoSimilarity(signature, signature) == 1.0);
}

TEST_CASE("Minhash::LocalitySensitiveHashKeys", "[minhash]") {
  SECTION("molecular fingerprints") {
    auto mol1 = "O=C(O)CC1CC1"_smiles;
    REQUIRE(mol1);
    auto mol2 = "O=C(O)CC1CCC1"_smiles;
    REQUIRE(mol2);

    const int bands = 20;
    const int rows = 5;
    Minhash::MinhashSignatureGenerator<std::uint32_t> generator(bands * rows);

    const auto keys1 = Minhash::LocalitySensitiveHashKeys(
        bands, rows, getSignature(generator, *getSparseFingerprint(*mol1)));
    const auto keys2 = Minhash::LocalitySensitiveHashKeys(
        bands, rows, getSignature(generator, *getSparseFingerprint(*mol2)));
    REQUIRE(keys1.size() == bands);
    REQUIRE(keys2.size() == bands);

    const std::set<std::uint32_t> set1(keys1.begin(), keys1.end());
    const std::set<std::uint32_t> set2(keys2.begin(), keys2.end());
    std::vector<std::uint32_t> matching;
    std::set_intersection(set1.begin(), set1.end(), set2.begin(), set2.end(),
                          std::back_inserter(matching));
    CHECK(matching.size() == 10);
  }

  const std::vector<std::uint32_t> input{1, 2, 3};
  Minhash::MinhashSignatureGenerator<std::uint32_t> generator(256);
  const auto signature = generator(input.begin(), input.end());

  SECTION("max number of bands") {
    // the keys have distinct prefixes
    const auto keys = Minhash::LocalitySensitiveHashKeys(256, 1, signature);
    REQUIRE(keys.size() == 256);
    for (std::uint32_t band = 0; band < 256; ++band) {
      CHECK(keys[band] >> 24 == band);
    }
  }
  SECTION("invalid arguments") {
    Minhash::MinhashSignatureGenerator<std::uint32_t> generator257(257);
    const auto signature257 = generator257(input.begin(), input.end());
    CHECK_THROWS_AS(Minhash::LocalitySensitiveHashKeys(257, 1, signature257),
                    Invar::Invariant);
    CHECK_THROWS_AS(Minhash::LocalitySensitiveHashKeys(0, 1, signature),
                    Invar::Invariant);
    CHECK_THROWS_AS(Minhash::LocalitySensitiveHashKeys(1, 0, signature),
                    Invar::Invariant);
    CHECK_THROWS_AS(Minhash::LocalitySensitiveHashKeys(16, 15, signature),
                    Invar::Invariant);
  }
}
