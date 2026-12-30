//
//  2023, Riccardo Vianello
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

#include <string>

namespace python = boost::python;

namespace RDKit {
namespace Minhash {

namespace {
  template <typename OutputType>
  double similarity(const MinhashSignature<OutputType> &s1, const MinhashSignature<OutputType> &s2) {
    if (s1.getSeed() != s2.getSeed()) {
      throw_value_error("The input signatures must be generated from the same seed");
    }
    if (s1.size() != s2.size()) {
      throw_value_error("The input signatures must have the same length");
    }
    return TanimotoSimilarity(s1, s2);
  }
  const char * similarity_docstring = "Estimate the Tanimoto similarity of two fingerprints from their Minhash signatures";

  template <typename OutputType>
  std::vector<std::uint32_t> * lshKeys(int bands, int rows, const MinhashSignature<OutputType> &s) {
    if (bands <= 0 || bands > 256) {
      throw_value_error("The number of bands must be in the [1, 256] range");
    }
    if (rows <= 0) {
      throw_value_error("The number of rows must be > 0");
    }
    if (s.size() != static_cast<std::size_t>(bands)*rows) {
      throw_value_error("The length of the input signature must equal bands*rows");
    }
    std::vector<std::uint32_t> keys = LocalitySensitiveHashKeys(bands, rows, s);
    return new std::vector<std::uint32_t>(std::move(keys));
  }
  const char * lshKeys_docstring = "Compute locality-sensitive hash keys from a Minhash signature";

  template <typename OutputType>
  MinhashSignatureGenerator<OutputType> * makeGenerator(std::uint32_t size, int seed) {
    if (!size) {
      throw_value_error("The signature size must be larger than zero");
    }
    return new MinhashSignatureGenerator<OutputType>(size, seed);
  }

  template <typename OutputType>
  MinhashSignature<OutputType> *
  callSparseBitVect(const MinhashSignatureGenerator<OutputType> &gen, const SparseBitVect &fp) {
    MinhashSignature<OutputType> signature = gen(fp.getBitSet()->begin(), fp.getBitSet()->end());
    return new MinhashSignature<OutputType>(std::move(signature));
  }

  template <typename OutputType>
  MinhashSignature<OutputType> *
  callExplicitBitVect(const MinhashSignatureGenerator<OutputType> &gen, const ExplicitBitVect &fp) {
    IntVect v;
    fp.getOnBits(v);
    MinhashSignature<OutputType> signature = gen(v.begin(), v.end());
    return new MinhashSignature<OutputType>(std::move(signature));
  }

  template <typename OutputType>
  OutputType signatureGetItem(const MinhashSignature<OutputType> & sig, int pos) {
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
  void wrapSignature(const std::string & nm) {
    python::class_<MinhashSignature<OutputType>>(
      nm.c_str(),
      (std::to_string(8*sizeof(OutputType)) + "-bits Minhash signature").c_str(),
      python::no_init)
      .def("__len__", &MinhashSignature<OutputType>::size)
      .def("__getitem__", signatureGetItem<OutputType>, python::arg("pos"))
      .def("GetSeed", &MinhashSignature<OutputType>::getSeed,
            "Returns the seed of the generator that produced the signature")
      ;
  }

  template <typename OutputType>
  void wrapGenerator(const std::string & nm) {
    python::class_<MinhashSignatureGenerator<OutputType>>(
      nm.c_str(),
      ("Generator of " + std::to_string(8*sizeof(OutputType)) + "-bits Minhash signatures").c_str(),
      python::no_init)
      .def("__init__", python::make_constructor(
            makeGenerator<OutputType>, python::default_call_policies(),
            (python::arg("size"), python::arg("seed")=42)))
      .def("__call__", callSparseBitVect<OutputType>,
            python::arg("bfp"),
            "Generates the Minhash signature of a sparse fingerprint",
            python::return_value_policy<python::manage_new_object>())
      .def("__call__", callExplicitBitVect<OutputType>,
            python::arg("bfp"),
            "Generates the Minhash signature of a folded fingerprint",
            python::return_value_policy<python::manage_new_object>())
      .def("GetSize", &MinhashSignatureGenerator<OutputType>::getSize,
            "Returns the length of the generated signatures")
      .def("GetSeed", &MinhashSignatureGenerator<OutputType>::getSeed,
            "Returns the seed used to generate the collection of hash functions")
      ;
  }

}

BOOST_PYTHON_MODULE(rdMinhash) {
  wrapSignature<std::uint32_t>("MinhashSignature32");
  wrapSignature<std::uint16_t>("MinhashSignature16");
  wrapSignature<std::uint8_t>("MinhashSignature8");

  wrapGenerator<std::uint32_t>("MinhashSignatureGenerator32");
  wrapGenerator<std::uint16_t>("MinhashSignatureGenerator16");
  wrapGenerator<std::uint8_t>("MinhashSignatureGenerator8");

  python::def("TanimotoSimilarity", similarity<std::uint32_t>,
    similarity_docstring, (python::arg("s1"), python::arg("s2")));
  python::def("TanimotoSimilarity", similarity<std::uint16_t>,
    similarity_docstring, (python::arg("s1"), python::arg("s2")));
  python::def("TanimotoSimilarity", similarity<std::uint8_t>,
    similarity_docstring, (python::arg("s1"), python::arg("s2")));

  python::def("LocalitySensitiveHashKeys", lshKeys<std::uint32_t>,
    lshKeys_docstring, (python::arg("bands"), python::arg("rows"), python::arg("s")),
    python::return_value_policy<python::manage_new_object>());
  python::def("LocalitySensitiveHashKeys", lshKeys<std::uint16_t>,
    lshKeys_docstring, (python::arg("bands"), python::arg("rows"), python::arg("s")),
    python::return_value_policy<python::manage_new_object>());
  python::def("LocalitySensitiveHashKeys", lshKeys<std::uint8_t>,
    lshKeys_docstring, (python::arg("bands"), python::arg("rows"), python::arg("s")),
    python::return_value_policy<python::manage_new_object>());
}

} // namespace Minhash
} // namespace RDKit
