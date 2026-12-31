//
//  Copyright (C) 2023, Riccardo Vianello
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

#include <RDBoost/Wrap.h>
#include <boost/python.hpp>
#include <GraphMol/Fingerprints/Minhash.h>
#include <DataStructs/SparseBitVect.h>
#include <DataStructs/ExplicitBitVect.h>

#include <cstdint>
#include <limits>
#include <string>
#include <utility>
#include <vector>

namespace python = boost::python;

namespace RDKit {
namespace Minhash {

namespace {
template <typename OutputType>
double similarity(const MinhashSignature<OutputType> &s1,
                  const MinhashSignature<OutputType> &s2) {
  if (s1.getSeed() != s2.getSeed()) {
    throw_value_error(
        "The input signatures must be generated from the same seed");
  }
  if (s1.size() != s2.size()) {
    throw_value_error("The input signatures must have the same length");
  }
  return TanimotoSimilarity(s1, s2);
}
const char *similarityDocstring =
    R"DOC(Estimates the Tanimoto similarity of two fingerprints from their Minhash signatures.

The signatures must have the same number of bits per element. A ValueError is raised
if they have a different length, or if they were generated from different seeds.
)DOC";

template <typename OutputType>
std::vector<std::uint32_t> *lshKeys(int bands, int rows,
                                    const MinhashSignature<OutputType> &s) {
  if (bands <= 0 || bands > 256) {
    throw_value_error("The number of bands must be in the [1, 256] range");
  }
  if (rows <= 0) {
    throw_value_error("The number of rows must be > 0");
  }
  if (s.size() != static_cast<std::size_t>(bands) * rows) {
    throw_value_error(
        "The length of the input signature must equal bands*rows");
  }
  std::vector<std::uint32_t> keys = LocalitySensitiveHashKeys(bands, rows, s);
  return new std::vector<std::uint32_t>(std::move(keys));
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
MinhashSignatureGenerator<OutputType> *makeGenerator(std::uint32_t size,
                                                     int seed) {
  if (!size) {
    throw_value_error("The signature size must be larger than zero");
  }
  return new MinhashSignatureGenerator<OutputType>(size, seed);
}

template <typename OutputType>
MinhashSignature<OutputType> *callSparseBitVect(
    const MinhashSignatureGenerator<OutputType> &gen, const SparseBitVect &fp) {
  MinhashSignature<OutputType> signature =
      gen(fp.getBitSet()->begin(), fp.getBitSet()->end());
  return new MinhashSignature<OutputType>(std::move(signature));
}

template <typename OutputType>
MinhashSignature<OutputType> *callExplicitBitVect(
    const MinhashSignatureGenerator<OutputType> &gen,
    const ExplicitBitVect &fp) {
  IntVect v;
  fp.getOnBits(v);
  MinhashSignature<OutputType> signature = gen(v.begin(), v.end());
  return new MinhashSignature<OutputType>(std::move(signature));
}

template <typename OutputType>
OutputType signatureGetItem(const MinhashSignature<OutputType> &sig, int pos) {
  int size = static_cast<int>(sig.size());
  if (pos < 0) {
    pos += size;
    if (pos < 0) {
      throw IndexErrorException(pos);
    }
  }
  if (pos >= size) {
    throw IndexErrorException(pos);
  }
  return sig[pos];
}

template <typename OutputType>
OutputType extractSignatureValue(const python::object &obj) {
  // support any type that can be losslessly converted to a python int (e.g.
  // the numpy integers). a TypeError is raised for the other types.
  python::object index{python::handle<>(PyNumber_Index(obj.ptr()))};
  const unsigned long long value = PyLong_AsUnsignedLongLong(index.ptr());
  const bool failed = PyErr_Occurred() != nullptr;
  if (failed && !PyErr_ExceptionMatches(PyExc_OverflowError)) {
    python::throw_error_already_set();
  }
  if (failed || value > std::numeric_limits<OutputType>::max()) {
    PyErr_Clear();
    throw_value_error("The signature values must be in the [0, " +
                      std::to_string(std::numeric_limits<OutputType>::max()) +
                      "] range");
  }
  return static_cast<OutputType>(value);
}

template <typename OutputType>
MinhashSignature<OutputType> *makeSignature(const python::object &values,
                                            int seed) {
  std::vector<OutputType> v;
  // raises a TypeError if values is not iterable
  python::object iterator{python::handle<>(PyObject_GetIter(values.ptr()))};
  python::stl_input_iterator<python::object> it(iterator);
  python::stl_input_iterator<python::object> end;
  for (; it != end; ++it) {
    v.push_back(extractSignatureValue<OutputType>(*it));
  }
  if (v.empty()) {
    throw_value_error("The signature values can't be empty");
  }
  return new MinhashSignature<OutputType>(std::move(v), seed);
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

template <typename OutputType>
struct SignaturePickleSuite : python::pickle_suite {
  static python::tuple getinitargs(const MinhashSignature<OutputType> &sig) {
    python::list values;
    for (const auto value : sig) {
      values.append(value);
    }
    return python::make_tuple(python::tuple(values), sig.getSeed());
  }
};

template <typename OutputType>
void wrapSignature(const std::string &nm) {
  python::class_<MinhashSignature<OutputType>>(
      nm.c_str(),
      (std::to_string(8 * sizeof(OutputType)) +
       "-bit Minhash signature.\n\n"
       "An immutable sequence of integers, together with the seed of the generator that\n"
       "produced it. Signatures are equal if they have the same values and the same seed.\n")
          .c_str(),
      python::no_init)
      .def(
          "__init__",
          python::make_constructor(
              makeSignature<OutputType>, python::default_call_policies(),
              (python::arg("values"), python::arg("seed"))),
          "Constructs a signature from its values and the seed of the generator that produced them.\n\n"
          "ARGUMENTS:\n"
          "  - values: an iterable of integers. A ValueError is raised if it is empty, or if\n"
          "    any of the values doesn't fit in the elements of the signature\n"
          "  - seed: the seed of the generator that produced the values\n")
      .def(python::self == python::self)
      .def(python::self != python::self)
      .def("__hash__", signatureHash<OutputType>)
      .def_pickle(SignaturePickleSuite<OutputType>())
      .def("__len__", &MinhashSignature<OutputType>::size)
      .def("__getitem__", signatureGetItem<OutputType>, python::arg("pos"))
      .def("GetSeed", &MinhashSignature<OutputType>::getSeed,
           "Returns the seed of the generator that produced the signature");
}

template <typename OutputType>
void wrapGenerator(const std::string &nm) {
  python::class_<MinhashSignatureGenerator<OutputType>>(
      nm.c_str(),
      ("Generator of " + std::to_string(8 * sizeof(OutputType)) +
       "-bit Minhash signatures.\n\n"
       "Generators constructed with the same seed produce signatures that can be compared if\n"
       "they have the same length. A shorter signature is a prefix of the longer ones.\n")
          .c_str(),
      python::no_init)
      .def(
          "__init__",
          python::make_constructor(
              makeGenerator<OutputType>, python::default_call_policies(),
              (python::arg("size"), python::arg("seed") = 42)),
          "Constructor.\n\n"
          "ARGUMENTS:\n"
          "  - size: the length of the generated signatures (must be > 0)\n"
          "  - seed: the seed used to generate the collection of hash functions\n")
      .def("__call__", callSparseBitVect<OutputType>, python::arg("bfp"),
           "Generates the Minhash signature of a sparse fingerprint",
           python::return_value_policy<python::manage_new_object>())
      .def("__call__", callExplicitBitVect<OutputType>, python::arg("bfp"),
           "Generates the Minhash signature of a folded fingerprint",
           python::return_value_policy<python::manage_new_object>())
      .def("GetSize", &MinhashSignatureGenerator<OutputType>::getSize,
           "Returns the length of the generated signatures")
      .def(
          "GetSeed", &MinhashSignatureGenerator<OutputType>::getSeed,
          "Returns the seed used to generate the collection of hash functions");
}

}  // namespace

BOOST_PYTHON_MODULE(rdMinhash) {
  python::scope().attr("__doc__") = moduleDocstring;

  wrapSignature<std::uint32_t>("MinhashSignature32");
  wrapSignature<std::uint16_t>("MinhashSignature16");
  wrapSignature<std::uint8_t>("MinhashSignature8");

  wrapGenerator<std::uint32_t>("MinhashSignatureGenerator32");
  wrapGenerator<std::uint16_t>("MinhashSignatureGenerator16");
  wrapGenerator<std::uint8_t>("MinhashSignatureGenerator8");

  python::def("TanimotoSimilarity", similarity<std::uint32_t>,
              similarityDocstring, (python::arg("s1"), python::arg("s2")));
  python::def("TanimotoSimilarity", similarity<std::uint16_t>,
              similarityDocstring, (python::arg("s1"), python::arg("s2")));
  python::def("TanimotoSimilarity", similarity<std::uint8_t>,
              similarityDocstring, (python::arg("s1"), python::arg("s2")));

  python::def("LocalitySensitiveHashKeys", lshKeys<std::uint32_t>,
              lshKeysDocstring,
              (python::arg("bands"), python::arg("rows"), python::arg("s")),
              python::return_value_policy<python::manage_new_object>());
  python::def("LocalitySensitiveHashKeys", lshKeys<std::uint16_t>,
              lshKeysDocstring,
              (python::arg("bands"), python::arg("rows"), python::arg("s")),
              python::return_value_policy<python::manage_new_object>());
  python::def("LocalitySensitiveHashKeys", lshKeys<std::uint8_t>,
              lshKeysDocstring,
              (python::arg("bands"), python::arg("rows"), python::arg("s")),
              python::return_value_policy<python::manage_new_object>());
}

}  // namespace Minhash
}  // namespace RDKit
