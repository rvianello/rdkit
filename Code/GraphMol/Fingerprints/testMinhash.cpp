//
//  Copyright (C) 2023, Riccardo Vianello
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

#include <RDGeneral/RDLog.h>
#include <GraphMol/RDKitBase.h>
#include <RDGeneral/test.h>
#include <GraphMol/SmilesParse/SmilesParse.h>
#include <GraphMol/Fingerprints/MorganGenerator.h>
#include <GraphMol/Fingerprints/Minhash.h>
#include <DataStructs/BitOps.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iterator>
#include <limits>
#include <list>
#include <memory>
#include <sstream>
#include <vector>

using namespace RDKit;

template <typename OutputType>
double signatureSimilarity(const SparseBitVect & fp1, const SparseBitVect & fp2, std::uint32_t l)
{
  using SignatureGenerator = Minhash::MinhashSignatureGenerator<OutputType>;
  using Signature = Minhash::MinhashSignature<OutputType>;

  SignatureGenerator signatureGenerator(l);
  Signature signature1 = signatureGenerator(fp1.getBitSet()->begin(), fp1.getBitSet()->end());
  Signature signature2 = signatureGenerator(fp2.getBitSet()->begin(), fp2.getBitSet()->end());

  return Minhash::TanimotoSimilarity(signature1, signature2);
}


void testMinhashSignatures()
{
  BOOST_LOG(rdErrorLog) << "-------------------------------------" << std::endl;
  BOOST_LOG(rdErrorLog) << "    Basic MinhashSignature Test" << std::endl;
  {
    auto pFpGenerator = std::unique_ptr<FingerprintGenerator<std::uint32_t>>(
      MorganFingerprint::getMorganGenerator<std::uint32_t>(2, false)
    );

    auto pMol1 = std::unique_ptr<ROMol>(SmilesToMol("O=C(O)CC1CC1"));
    auto pFp1 = std::unique_ptr<SparseBitVect>(pFpGenerator->getSparseFingerprint(*pMol1));
    TEST_ASSERT(pFp1->getNumOnBits() == 16);

    auto pMol2 = std::unique_ptr<ROMol>(SmilesToMol("O=C(O)CC1CCC1"));
    auto pFp2 = std::unique_ptr<SparseBitVect>(pFpGenerator->getSparseFingerprint(*pMol2));
    TEST_ASSERT(pFp2->getNumOnBits() == 18);

    BOOST_LOG(rdErrorLog)
      << "    fingerprint similarity: "
      << TanimotoSimilarity(*pFp1, *pFp2) << std::endl;

    auto sim32 = signatureSimilarity<std::uint32_t>(*pFp1, *pFp2, 256);
    BOOST_LOG(rdErrorLog) << "    signature similarity (32):" << sim32 << std::endl;
    TEST_ASSERT(std::fabs(sim32 - 0.81640625) < 1e-6);

    auto sim16 = signatureSimilarity<std::uint16_t>(*pFp1, *pFp2, 256);
    BOOST_LOG(rdErrorLog) << "    signature similarity (16):" << sim16 << std::endl;
    TEST_ASSERT(std::fabs(sim16 - 0.81640625) < 1e-6);

    auto sim8 = signatureSimilarity<std::uint8_t>(*pFp1, *pFp2, 256);
    BOOST_LOG(rdErrorLog) << "    signature similarity ( 8):" << sim8 << std::endl;
    TEST_ASSERT(std::fabs(sim8 - 0.81640625) < 1e-6);
  }
}

void testLocalitySensitiveHashKeys()
{
  BOOST_LOG(rdErrorLog) << "----------------------------------------" << std::endl;
  BOOST_LOG(rdErrorLog) << "    Basic LocalitySensitiveHashKeys Test" << std::endl;
  {
    auto pFpGenerator = std::unique_ptr<FingerprintGenerator<std::uint32_t>>(
      MorganFingerprint::getMorganGenerator<std::uint32_t>(2, false)
    );

    auto pMol1 = std::unique_ptr<ROMol>(SmilesToMol("O=C(O)CC1CC1"));
    auto pFp1 = std::unique_ptr<SparseBitVect>(pFpGenerator->getSparseFingerprint(*pMol1));

    auto pMol2 = std::unique_ptr<ROMol>(SmilesToMol("O=C(O)CC1CCC1"));
    auto pFp2 = std::unique_ptr<SparseBitVect>(pFpGenerator->getSparseFingerprint(*pMol2));

    auto bands = 20;
    auto rows = 5;
    auto signatureGenerator = Minhash::MinhashSignatureGenerator<std::uint32_t>(bands*rows);

    auto signature1 = signatureGenerator(pFp1->getBitSet()->begin(), pFp1->getBitSet()->end());
    auto keys1 = Minhash::LocalitySensitiveHashKeys(bands, rows, signature1);
    TEST_ASSERT(int(keys1.size()) == bands);

    auto signature2 = signatureGenerator(pFp2->getBitSet()->begin(), pFp2->getBitSet()->end());
    auto keys2 = Minhash::LocalitySensitiveHashKeys(bands, rows, signature2);
    TEST_ASSERT(int(keys2.size()) == bands);

    // count the number of matching hash keys between signature1 and signature2
    auto matching = 0;

    std::sort(keys1.begin(), keys1.end());
    std::sort(keys2.begin(), keys2.end());

    auto it1 = keys1.begin();
    auto it2 = keys2.begin();
    while (it1 != keys1.end() && it2 != keys2.end()) {
      if (*it1 < *it2) {
        ++it1;
      }
      else if (*it1 > *it2) {
        ++it2;
      }
      else {
        ++matching; ++it1; ++it2;
      }
    }

    BOOST_LOG(rdErrorLog) << "Number of matching LSH keys:" << matching << std::endl;
    TEST_ASSERT(matching == 10);
  }
}

void testEmptyInput()
{
  BOOST_LOG(rdErrorLog) << "-------------------------------------" << std::endl;
  BOOST_LOG(rdErrorLog) << "    Minhash of an empty input Test" << std::endl;
  {
    Minhash::MinhashSignatureGenerator<std::uint32_t> signatureGenerator(16);
    const std::vector<std::uint32_t> empty;
    auto signature = signatureGenerator(empty.begin(), empty.end());
    TEST_ASSERT(signature.size() == 16);
    for (auto value : signature) {
      TEST_ASSERT(value == std::numeric_limits<std::uint32_t>::max());
    }
  }
}

void testLocalitySensitiveHashKeysPreconditions()
{
  BOOST_LOG(rdErrorLog) << "----------------------------------------" << std::endl;
  BOOST_LOG(rdErrorLog) << "    LocalitySensitiveHashKeys Preconditions Test" << std::endl;
  {
    const std::vector<std::uint32_t> input{1, 2, 3};

    // the max number of bands is supported, and the keys have distinct prefixes
    Minhash::MinhashSignatureGenerator<std::uint32_t> gen256(256);
    auto signature256 = gen256(input.begin(), input.end());
    auto keys = Minhash::LocalitySensitiveHashKeys(256, 1, signature256);
    TEST_ASSERT(keys.size() == 256);
    for (std::uint32_t band = 0; band < 256; ++band) {
      TEST_ASSERT(keys[band] >> 24 == band);
    }

    auto throws = [](int bands, int rows, const auto & signature) {
      try {
        Minhash::LocalitySensitiveHashKeys(bands, rows, signature);
      } catch (const Invar::Invariant &) {
        return true;
      }
      return false;
    };
    Minhash::MinhashSignatureGenerator<std::uint32_t> gen257(257);
    auto signature257 = gen257(input.begin(), input.end());
    TEST_ASSERT(throws(257, 1, signature257));
    TEST_ASSERT(throws(0, 1, signature256));
    TEST_ASSERT(throws(1, 0, signature256));
    TEST_ASSERT(throws(16, 15, signature256));
  }
}

template <typename OutputType>
void checkSignatureProperties()
{
  Minhash::MinhashSignatureGenerator<OutputType> signatureGenerator(256);
  auto similarity = [&](const std::vector<std::uint32_t> & v1, const std::vector<std::uint32_t> & v2) {
    return Minhash::TanimotoSimilarity(
      signatureGenerator(v1.begin(), v1.end()), signatureGenerator(v2.begin(), v2.end()));
  };

  std::vector<std::uint32_t> input1;
  std::vector<std::uint32_t> input2;
  for (std::uint32_t i = 0; i < 40; ++i) {
    input1.push_back(100 + i);
    input2.push_back(1000 + i);
  }

  // identical inputs, also when the elements are visited in a different order
  const std::vector<std::uint32_t> reversed(input1.rbegin(), input1.rend());
  TEST_ASSERT(similarity(input1, input1) == 1.0);
  TEST_ASSERT(similarity(input1, reversed) == 1.0);

  // disjoint inputs
  TEST_ASSERT(similarity(input1, input2) < 0.05);

  // sharing the 0 element must not make the signatures identical
  // (the exact similarity is 1/81)
  input1.push_back(0);
  input2.push_back(0);
  TEST_ASSERT(similarity(input1, input2) < 0.05);

  // a shorter signature is a prefix of a longer one
  Minhash::MinhashSignatureGenerator<OutputType> shortSignatureGenerator(64);
  auto signature = signatureGenerator(input1.begin(), input1.end());
  auto shortSignature = shortSignatureGenerator(input1.begin(), input1.end());
  TEST_ASSERT(shortSignature.size() == 64);
  TEST_ASSERT(std::equal(shortSignature.begin(), shortSignature.end(), signature.begin()));
}

void testSignatureProperties()
{
  BOOST_LOG(rdErrorLog) << "-------------------------------------" << std::endl;
  BOOST_LOG(rdErrorLog) << "    MinhashSignature Properties Test" << std::endl;
  checkSignatureProperties<std::uint32_t>();
  checkSignatureProperties<std::uint16_t>();
  checkSignatureProperties<std::uint8_t>();
}

void testInputTypes()
{
  BOOST_LOG(rdErrorLog) << "-------------------------------------" << std::endl;
  BOOST_LOG(rdErrorLog) << "    Minhash input types Test" << std::endl;
  {
    Minhash::MinhashSignatureGenerator<std::uint32_t> signatureGenerator(64);

    // the same 32-bit ids, stored using different integer types
    const std::vector<std::uint32_t> ids{7, 0x7fffffff, 0x80000000, 0xfffffff0};
    std::vector<std::int32_t> signedIds;
    for (auto id : ids) {
      signedIds.push_back(static_cast<std::int32_t>(id));
    }
    const std::vector<std::uint64_t> wideIds(ids.begin(), ids.end());

    const auto signature = signatureGenerator(ids.begin(), ids.end());
    TEST_ASSERT(signatureGenerator(signedIds.begin(), signedIds.end()) == signature);
    TEST_ASSERT(signatureGenerator(wideIds.begin(), wideIds.end()) == signature);

    // the most significant bits of 64-bit ids are not ignored
    const std::vector<std::uint64_t> id1{7};
    const std::vector<std::uint64_t> id2{7 + (std::uint64_t(1) << 32)};
    TEST_ASSERT(signatureGenerator(id1.begin(), id1.end()) !=
                signatureGenerator(id2.begin(), id2.end()));

    // single-pass input iterators
    std::istringstream stream("7 2147483647 2147483648 4294967280");
    TEST_ASSERT(signatureGenerator(std::istream_iterator<std::uint32_t>(stream),
                                   std::istream_iterator<std::uint32_t>()) == signature);
  }
}

void testSignatureSeed()
{
  BOOST_LOG(rdErrorLog) << "-------------------------------------" << std::endl;
  BOOST_LOG(rdErrorLog) << "    MinhashSignature seed Test" << std::endl;
  {
    using Generator = Minhash::MinhashSignatureGenerator<std::uint16_t>;
    using Signature = Minhash::MinhashSignature<std::uint16_t>;

    const std::vector<std::uint32_t> input{1, 2, 3};

    Generator defaultGenerator(64);
    TEST_ASSERT(defaultGenerator.getSize() == 64);
    TEST_ASSERT(defaultGenerator.getSeed() == 42);

    Generator otherGenerator(64, -7);
    TEST_ASSERT(otherGenerator.getSeed() == -7);

    const auto signature = defaultGenerator(input.begin(), input.end());
    const auto otherSignature = otherGenerator(input.begin(), input.end());
    TEST_ASSERT(signature.getSeed() == 42);
    TEST_ASSERT(otherSignature.getSeed() == -7);

    // a signature can be constructed again from its values and seed
    const Signature restored(signature.getValues(), signature.getSeed());
    TEST_ASSERT(restored == signature);
    TEST_ASSERT(Minhash::TanimotoSimilarity(restored, signature) == 1.0);

    // or from a pair of iterators, also from a different type of container
    const std::list<std::uint16_t> values(signature.begin(), signature.end());
    TEST_ASSERT(Signature(values.begin(), values.end(), signature.getSeed()) == signature);
    const std::uint16_t * data = signature.getValues().data();
    TEST_ASSERT(Signature(data, data + signature.size(), signature.getSeed()) == signature);

    // the same values with a different seed are a different signature
    const Signature reseeded(signature.getValues(), 43);
    TEST_ASSERT(reseeded != signature);

    // signatures from different seeds, or of different length, can't be compared
    auto throws = [](const Signature & s1, const Signature & s2) {
      try {
        Minhash::TanimotoSimilarity(s1, s2);
      } catch (const Invar::Invariant &) {
        return true;
      }
      return false;
    };
    TEST_ASSERT(throws(signature, otherSignature));
    TEST_ASSERT(throws(signature, reseeded));
    TEST_ASSERT(throws(signature, Generator(32)(input.begin(), input.end())));
  }
}

void testTanimotoSimilarityOverloads()
{
  BOOST_LOG(rdErrorLog) << "-------------------------------------" << std::endl;
  BOOST_LOG(rdErrorLog) << "    TanimotoSimilarity overloads Test" << std::endl;
  {
    // the function for signatures must not hide or replace the one for bit vectors
    using namespace RDKit::Minhash;

    SparseBitVect fp1(64);
    SparseBitVect fp2(64);
    fp1.setBit(1);
    fp1.setBit(2);
    fp2.setBit(2);
    TEST_ASSERT(std::fabs(TanimotoSimilarity(fp1, fp2) - 0.5) < 1e-6);

    MinhashSignatureGenerator<std::uint32_t> signatureGenerator(64);
    auto signature = signatureGenerator(fp1.getBitSet()->begin(), fp1.getBitSet()->end());
    TEST_ASSERT(TanimotoSimilarity(signature, signature) == 1.0);
  }
}


int main(int, char *[])
{
  RDLog::InitLogs();

  testMinhashSignatures();
  testLocalitySensitiveHashKeys();
  testEmptyInput();
  testSignatureProperties();
  testInputTypes();
  testSignatureSeed();
  testTanimotoSimilarityOverloads();
  testLocalitySensitiveHashKeysPreconditions();

  return 0;
}
