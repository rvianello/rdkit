//
//  Copyright (C) 2023-2026, Riccardo Vianello
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

#include <nanobind/nanobind.h>
#include <nanobind/operators.h>
#include <nanobind/stl/vector.h>
#include <GraphMol/Fingerprints/Minhash.h>
#include <DataStructs/SparseBitVect.h>
#include <DataStructs/ExplicitBitVect.h>

#include <cstddef>
#include <cstdint>
#include <limits>
#include <new>
#include <string>
#include <utility>
#include <vector>

namespace nb = nanobind;
using namespace nb::literals;

namespace RDKit {
namespace Minhash {

namespace {
template <typename OutputType>
double similarity(const MinhashSignature<OutputType> &s1,
                  const MinhashSignature<OutputType> &s2) {
  if (s1.getSeed() != s2.getSeed()) {
    throw nb::value_error(
        "The input signatures must be generated from the same seed");
  }
  if (s1.size() != s2.size()) {
    throw nb::value_error("The input signatures must have the same length");
  }
  return TanimotoSimilarity(s1, s2);
}
const char *similarityDocstring =
    R"DOC(Estimates the Tanimoto similarity of two fingerprints from their Minhash signatures.

The signatures must have the same number of bits per element. A ValueError is raised
if they have a different length, or if they were generated from different seeds.
)DOC";

template <typename OutputType>
std::vector<std::uint32_t> lshKeys(int bands, int rows,
                                   const MinhashSignature<OutputType> &s) {
  if (bands <= 0 || bands > 256) {
    throw nb::value_error("The number of bands must be in the [1, 256] range");
  }
  if (rows <= 0) {
    throw nb::value_error("The number of rows must be > 0");
  }
  if (s.size() != static_cast<std::size_t>(bands) * rows) {
    throw nb::value_error(
        "The length of the input signature must equal bands*rows");
  }
  return LocalitySensitiveHashKeys(bands, rows, s);
}
const char *lshKeysDocstring =
    R"DOC(Computes locality-sensitive hash (LSH) keys from a Minhash signature.

The signature is split into bands of consecutive rows, and a key is computed from each
band. Two signatures are candidate neighbors if they have at least one key in common.
For fingerprints with Tanimoto similarity s this happens with a probability of about
1 - (1 - s**rows)**bands. Occasional false matches are possible, and the candidates
should be verified.

Only keys computed with the same seed, bands and rows can be compared. This can't be
verified from the keys: when they are stored, the parameters should be preserved too.

ARGUMENTS:
  - bands: the number of bands, in the [1, 256] range
  - rows: the number of rows in each band
  - s: the input signature, its length must equal bands*rows

RETURNS: a vector with one key for each band
)DOC";

const char *moduleDocstring = R"DOC(Generic Minhash signatures for fingerprints.

A Minhash signature is a short, fixed-size summary of a fingerprint. The fraction of
matching elements in two signatures is an estimate of the Tanimoto similarity s of the
fingerprints. For signatures of length n, the standard error of the estimate is about
sqrt(s*(1-s)/n), i.e. at most 0.03 for n=256.

Signatures can use 8, 16 or 32 bits per element. Narrower signatures are more compact,
but distinct elements match by chance with a probability of about 1/2**bits: this is
only noticeable with 8 bits (about 0.004).

Use this module to estimate the Tanimoto similarity of existing fingerprints. To compute
the MHFP fingerprint of a molecule, or to work with existing MHFP data, use
rdMHFPFingerprint.MHFPEncoder instead. Values produced by the two implementations are not
comparable, even when generated with the same seed and length. Please also note that
MHFPEncoder.Distance estimates 1 - Tanimoto, while TanimotoSimilarity estimates Tanimoto.

>>> from rdkit import Chem
>>> from rdkit.Chem import rdFingerprintGenerator, rdMinhash
>>> fpgen = rdFingerprintGenerator.GetMorganGenerator()
>>> fp1 = fpgen.GetSparseFingerprint(Chem.MolFromSmiles('O=C(O)CC1CCC1'))
>>> fp2 = fpgen.GetSparseFingerprint(Chem.MolFromSmiles('O=C(O)CC1CC1'))
>>> siggen = rdMinhash.MinhashSignatureGenerator32(size=256, seed=42)
>>> sig1, sig2 = siggen(fp1), siggen(fp2)
>>> rdMinhash.TanimotoSimilarity(sig1, sig2)
0.76171875

A signature can be pickled, or constructed again from its values and seed:

>>> rdMinhash.MinhashSignature32(list(sig1), sig1.GetSeed()) == sig1
True
)DOC";

template <typename OutputType>
void initGenerator(MinhashSignatureGenerator<OutputType> *self,
                   std::uint32_t size, int seed) {
  if (!size) {
    throw nb::value_error("The signature size must be larger than zero");
  }
  new (self) MinhashSignatureGenerator<OutputType>(size, seed);
}

template <typename OutputType>
MinhashSignature<OutputType> callSparseBitVect(
    const MinhashSignatureGenerator<OutputType> &gen, const SparseBitVect &fp) {
  return gen(fp.getBitSet()->begin(), fp.getBitSet()->end());
}

template <typename OutputType>
MinhashSignature<OutputType> callExplicitBitVect(
    const MinhashSignatureGenerator<OutputType> &gen,
    const ExplicitBitVect &fp) {
  IntVect v;
  fp.getOnBits(v);
  return gen(v.begin(), v.end());
}

template <typename OutputType>
OutputType signatureGetItem(const MinhashSignature<OutputType> &sig, int pos) {
  const int size = static_cast<int>(sig.size());
  if (pos < 0) {
    pos += size;
  }
  if (pos < 0 || pos >= size) {
    throw nb::index_error("signature index out of range");
  }
  return sig[pos];
}

template <typename OutputType>
OutputType extractSignatureValue(nb::handle obj) {
  // support any type that can be losslessly converted to a python int (e.g.
  // the numpy integers). a TypeError is raised for the other types.
  nb::object index = nb::steal(PyNumber_Index(obj.ptr()));
  if (!index.is_valid()) {
    throw nb::python_error();
  }
  const unsigned long long value = PyLong_AsUnsignedLongLong(index.ptr());
  const bool failed = PyErr_Occurred() != nullptr;
  if (failed && !PyErr_ExceptionMatches(PyExc_OverflowError)) {
    throw nb::python_error();
  }
  if (failed || value > std::numeric_limits<OutputType>::max()) {
    PyErr_Clear();
    const std::string msg =
        "The signature values must be in the [0, " +
        std::to_string(std::numeric_limits<OutputType>::max()) + "] range";
    throw nb::value_error(msg.c_str());
  }
  return static_cast<OutputType>(value);
}

template <typename OutputType>
void initSignature(MinhashSignature<OutputType> *self, nb::object values,
                   int seed) {
  std::vector<OutputType> v;
  // raises a TypeError if values is not iterable
  for (nb::handle value : nb::iter(values)) {
    v.push_back(extractSignatureValue<OutputType>(value));
  }
  if (v.empty()) {
    throw nb::value_error("The signature values can't be empty");
  }
  new (self) MinhashSignature<OutputType>(std::move(v), seed);
}

// equal signatures must have the same hash
template <typename OutputType>
Py_hash_t signatureHash(const MinhashSignature<OutputType> &sig) {
  std::uint64_t result = static_cast<std::uint32_t>(sig.getSeed());
  for (const auto value : sig) {
    result = hash(value, result);
  }
  return static_cast<Py_hash_t>(result);
}

// signatures are pickled as the arguments of their constructor
template <typename OutputType>
nb::tuple signatureReduce(nb::handle self) {
  const auto &sig = nb::cast<const MinhashSignature<OutputType> &>(self);
  nb::list values;
  for (const auto value : sig) {
    values.append(value);
  }
  return nb::make_tuple(self.type(),
                        nb::make_tuple(nb::tuple(values), sig.getSeed()));
}

template <typename OutputType>
void wrapSignature(nb::module_ &m, const char *name) {
  const std::string doc =
      std::to_string(8 * sizeof(OutputType)) + R"DOC(-bit Minhash signature.

An immutable sequence of integers, together with the seed of the generator that
produced it. Signatures are equal if they have the same values and the same seed.
)DOC";
  nb::class_<MinhashSignature<OutputType>>(m, name, doc.c_str())
      .def(
          "__init__", &initSignature<OutputType>, "values"_a, "seed"_a,
          R"DOC(Constructs a signature from its values and the seed of the generator that produced them.

ARGUMENTS:
  - values: an iterable of integers. A ValueError is raised if it is empty, or if
    any of the values doesn't fit in the elements of the signature
  - seed: the seed of the generator that produced the values
)DOC")
      .def(nb::self == nb::self)
      .def(nb::self != nb::self)
      .def("__hash__", &signatureHash<OutputType>)
      .def("__reduce__", &signatureReduce<OutputType>)
      .def("__len__", &MinhashSignature<OutputType>::size)
      .def("__getitem__", &signatureGetItem<OutputType>, "pos"_a)
      .def("GetSeed", &MinhashSignature<OutputType>::getSeed,
           "Returns the seed of the generator that produced the signature");
}

template <typename OutputType>
void wrapGenerator(nb::module_ &m, const char *name) {
  const std::string doc = "Generator of " +
                          std::to_string(8 * sizeof(OutputType)) +
                          R"DOC(-bit Minhash signatures.

Generators constructed with the same seed produce signatures that can be compared if
they have the same length. A shorter signature is a prefix of the longer ones.
)DOC";
  nb::class_<MinhashSignatureGenerator<OutputType>>(m, name, doc.c_str())
      .def("__init__", &initGenerator<OutputType>, "size"_a, "seed"_a = 42,
           R"DOC(Constructor.

ARGUMENTS:
  - size: the length of the generated signatures (must be > 0)
  - seed: the seed used to generate the collection of hash functions
)DOC")
      .def("__call__", &callSparseBitVect<OutputType>, "bfp"_a,
           "Generates the Minhash signature of a sparse fingerprint")
      .def("__call__", &callExplicitBitVect<OutputType>, "bfp"_a,
           "Generates the Minhash signature of a folded fingerprint")
      .def("GetSize", &MinhashSignatureGenerator<OutputType>::getSize,
           "Returns the length of the generated signatures")
      .def(
          "GetSeed", &MinhashSignatureGenerator<OutputType>::getSeed,
          "Returns the seed used to generate the collection of hash functions");
}

template <typename OutputType>
void wrapFunctions(nb::module_ &m) {
  m.def("TanimotoSimilarity", &similarity<OutputType>, "s1"_a, "s2"_a,
        similarityDocstring);
  m.def("LocalitySensitiveHashKeys", &lshKeys<OutputType>, "bands"_a, "rows"_a,
        "s"_a, lshKeysDocstring);
}

}  // namespace

NB_MODULE(rdMinhash, m) {
  m.doc() = moduleDocstring;

  wrapSignature<std::uint32_t>(m, "MinhashSignature32");
  wrapSignature<std::uint16_t>(m, "MinhashSignature16");
  wrapSignature<std::uint8_t>(m, "MinhashSignature8");

  wrapGenerator<std::uint32_t>(m, "MinhashSignatureGenerator32");
  wrapGenerator<std::uint16_t>(m, "MinhashSignatureGenerator16");
  wrapGenerator<std::uint8_t>(m, "MinhashSignatureGenerator8");

  wrapFunctions<std::uint32_t>(m);
  wrapFunctions<std::uint16_t>(m);
  wrapFunctions<std::uint8_t>(m);
}

}  // namespace Minhash
}  // namespace RDKit
