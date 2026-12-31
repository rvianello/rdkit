import copy
import pickle
import unittest

import numpy as np

from rdkit import Chem
from rdkit import DataStructs
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem import rdMinhash


class TestCase(unittest.TestCase):

  def testMinhashFromSparseFingerprint(self):
    mol1 = Chem.MolFromSmiles('O=C(O)CC1CCC1')
    mol2 = Chem.MolFromSmiles('O=C(O)CC1CC1')

    fpgen = rdFingerprintGenerator.GetMorganGenerator()
    bfp1, bfp2 = (fpgen.GetSparseFingerprint(mol) for mol in (mol1, mol2))

    siggen = rdMinhash.MinhashSignatureGenerator32(256)
    sig1, sig2 = (siggen(bfp) for bfp in (bfp1, bfp2))
    similarity = rdMinhash.TanimotoSimilarity(sig1, sig2)
    self.assertAlmostEqual(similarity, 0.76171875)

    siggen = rdMinhash.MinhashSignatureGenerator16(256)
    sig1, sig2 = (siggen(bfp) for bfp in (bfp1, bfp2))
    similarity = rdMinhash.TanimotoSimilarity(sig1, sig2)
    self.assertAlmostEqual(similarity, 0.76171875)

    siggen = rdMinhash.MinhashSignatureGenerator8(256)
    sig1, sig2 = (siggen(bfp) for bfp in (bfp1, bfp2))
    similarity = rdMinhash.TanimotoSimilarity(sig1, sig2)
    self.assertAlmostEqual(similarity, 0.76171875)

  def testMinhashFromFingerprint(self):
    mol1 = Chem.MolFromSmiles('O=C(O)CC1CCC1')
    mol2 = Chem.MolFromSmiles('O=C(O)CC1CC1')

    fpgen = rdFingerprintGenerator.GetMorganGenerator(fpSize=2048)
    bfp1, bfp2 = (fpgen.GetFingerprint(mol) for mol in (mol1, mol2))

    siggen = rdMinhash.MinhashSignatureGenerator32(256)
    sig1, sig2 = (siggen(bfp) for bfp in (bfp1, bfp2))
    similarity = rdMinhash.TanimotoSimilarity(sig1, sig2)
    self.assertAlmostEqual(similarity, 0.70703125)

    siggen = rdMinhash.MinhashSignatureGenerator16(256)
    sig1, sig2 = (siggen(bfp) for bfp in (bfp1, bfp2))
    similarity = rdMinhash.TanimotoSimilarity(sig1, sig2)
    self.assertAlmostEqual(similarity, 0.70703125)

    siggen = rdMinhash.MinhashSignatureGenerator8(256)
    sig1, sig2 = (siggen(bfp) for bfp in (bfp1, bfp2))
    similarity = rdMinhash.TanimotoSimilarity(sig1, sig2)
    self.assertAlmostEqual(similarity, 0.70703125)

  def testLocalitySensitiveHashKeys(self):
    mol1 = Chem.MolFromSmiles('O=C(O)CC1CC1')
    mol2 = Chem.MolFromSmiles('O=C(O)CC1CCC1')

    fpgen = rdFingerprintGenerator.GetMorganGenerator(2, False)
    bfp1, bfp2 = (fpgen.GetSparseFingerprint(mol) for mol in (mol1, mol2))

    bands = 20
    rows = 5
    siggen = rdMinhash.MinhashSignatureGenerator32(bands*rows)
    sig1, sig2 = (siggen(bfp) for bfp in (bfp1, bfp2))

    keys1, keys2 = [
      rdMinhash.LocalitySensitiveHashKeys(bands, rows, sig)
      for sig in (sig1, sig2)
    ]
    self.assertEqual(len(keys1), bands)
    self.assertEqual(len(keys2), bands)

    matching = set(keys1) & set(keys2)
    self.assertEqual(len(matching), 10)

    # keyword arguments
    keys = rdMinhash.LocalitySensitiveHashKeys(bands=bands, rows=rows, s=sig1)
    self.assertEqual(list(keys), list(keys1))

  def testEmptyFingerprints(self):
    siggen = rdMinhash.MinhashSignatureGenerator32(16)
    for bfp in (DataStructs.SparseBitVect(2048), DataStructs.ExplicitBitVect(2048)):
      self.assertEqual(list(siggen(bfp)), [0xffffffff] * 16)

  def testSignatureProperties(self):
    bfp1, bfp2 = (DataStructs.ExplicitBitVect(2048) for _ in range(2))
    bfp1.SetBitsFromList(list(range(100, 140)))
    bfp2.SetBitsFromList(list(range(1000, 1040)))

    for gentype in (rdMinhash.MinhashSignatureGenerator32, rdMinhash.MinhashSignatureGenerator16,
                    rdMinhash.MinhashSignatureGenerator8):
      siggen = gentype(256)
      # identical and disjoint fingerprints
      self.assertEqual(rdMinhash.TanimotoSimilarity(siggen(bfp1), siggen(bfp1)), 1.0)
      self.assertLess(rdMinhash.TanimotoSimilarity(siggen(bfp1), siggen(bfp2)), 0.05)
      # a shorter signature is a prefix of a longer one
      self.assertEqual(list(gentype(64)(bfp1)), list(siggen(bfp1))[:64])

    # sharing bit 0 must not make the signatures identical
    bfp1.SetBit(0)
    bfp2.SetBit(0)
    for gentype in (rdMinhash.MinhashSignatureGenerator32, rdMinhash.MinhashSignatureGenerator16,
                    rdMinhash.MinhashSignatureGenerator8):
      siggen = gentype(256)
      self.assertLess(rdMinhash.TanimotoSimilarity(siggen(bfp1), siggen(bfp2)), 0.05)

  def testSeed(self):
    bfp = DataStructs.ExplicitBitVect(2048)
    bfp.SetBitsFromList([1, 2, 3])

    siggen1 = rdMinhash.MinhashSignatureGenerator32(64)
    self.assertEqual(siggen1.GetSize(), 64)
    self.assertEqual(siggen1.GetSeed(), 42)
    self.assertEqual(siggen1(bfp).GetSeed(), 42)

    siggen2 = rdMinhash.MinhashSignatureGenerator32(64, 7)
    self.assertEqual(siggen2.GetSeed(), 7)
    self.assertEqual(siggen2(bfp).GetSeed(), 7)

    # signatures generated from different seeds can't be compared
    with self.assertRaisesRegex(ValueError, 'same seed'):
      rdMinhash.TanimotoSimilarity(siggen1(bfp), siggen2(bfp))

  def testLengthMismatch(self):
    bfp = DataStructs.ExplicitBitVect(2048)
    bfp.SetBitsFromList([1, 2, 3])
    sig1, sig2 = (rdMinhash.MinhashSignatureGenerator32(size)(bfp) for size in (64, 32))
    with self.assertRaisesRegex(ValueError, 'same length'):
      rdMinhash.TanimotoSimilarity(sig1, sig2)

  def testInvalidLocalitySensitiveHashKeysArguments(self):
    sig = rdMinhash.MinhashSignatureGenerator32(257)(DataStructs.ExplicitBitVect(2048))
    for bands in (-1, 0, 257):
      with self.assertRaisesRegex(ValueError, 'number of bands'):
        rdMinhash.LocalitySensitiveHashKeys(bands, 1, sig)
    for rows in (-1, 0):
      with self.assertRaisesRegex(ValueError, 'number of rows'):
        rdMinhash.LocalitySensitiveHashKeys(1, rows, sig)
    with self.assertRaisesRegex(ValueError, 'length of the input signature'):
      rdMinhash.LocalitySensitiveHashKeys(16, 16, sig)

  def testGeneratorArguments(self):
    for gentype in (rdMinhash.MinhashSignatureGenerator32, rdMinhash.MinhashSignatureGenerator16,
                    rdMinhash.MinhashSignatureGenerator8):
      with self.assertRaisesRegex(ValueError, 'larger than zero'):
        gentype(0)
      siggen = gentype(size=16, seed=7)
      self.assertEqual(siggen.GetSize(), 16)
      self.assertEqual(siggen.GetSeed(), 7)

  def testSignatureConstructionAndEquality(self):
    bfp = DataStructs.ExplicitBitVect(2048)
    bfp.SetBitsFromList([1, 2, 3])
    for bits in (8, 16, 32):
      sigtype = getattr(rdMinhash, f'MinhashSignature{bits}')
      sig = getattr(rdMinhash, f'MinhashSignatureGenerator{bits}')(64, 7)(bfp)

      for values in (list(sig), tuple(sig), iter(sig), np.array(list(sig), dtype=f'uint{bits}')):
        restored = sigtype(values, 7)
        self.assertEqual(list(restored), list(sig))
        self.assertEqual(restored.GetSeed(), 7)
        self.assertTrue(restored == sig)
        self.assertFalse(restored != sig)
        self.assertEqual(hash(restored), hash(sig))
        self.assertEqual(rdMinhash.TanimotoSimilarity(restored, sig), 1.0)

      # different seed, or different values
      self.assertNotEqual(sigtype(values=list(sig), seed=8), sig)
      self.assertNotEqual(sigtype(list(sig)[:-1], 7), sig)
      # different types
      self.assertFalse(sig == None)
      self.assertFalse(sig == list(sig))

      # the values must be in the supported range
      maxval = 2**bits - 1
      self.assertEqual(list(sigtype([0, maxval], 7)), [0, maxval])
      for value in (-1, maxval + 1, 2**64):
        with self.assertRaisesRegex(ValueError, 'range'):
          sigtype([value], 7)
      with self.assertRaisesRegex(ValueError, 'empty'):
        sigtype([], 7)
      for values in ([1.5], ['1'], [None], None):
        with self.assertRaises(TypeError):
          sigtype(values, 7)

    # signatures of different width are different
    self.assertNotEqual(rdMinhash.MinhashSignature8([1], 7), rdMinhash.MinhashSignature16([1], 7))

  def testSignaturePickling(self):
    bfp = DataStructs.ExplicitBitVect(2048)
    bfp.SetBitsFromList([1, 2, 3])
    for bits in (8, 16, 32):
      sig = getattr(rdMinhash, f'MinhashSignatureGenerator{bits}')(64, -7)(bfp)
      for protocol in range(pickle.HIGHEST_PROTOCOL + 1):
        restored = pickle.loads(pickle.dumps(sig, protocol))
        self.assertIs(type(restored), type(sig))
        self.assertEqual(restored, sig)
        self.assertEqual(restored.GetSeed(), -7)
      self.assertEqual(copy.deepcopy(sig), sig)

  def testNoneArguments(self):
    # Boost.Python.ArgumentError is a subclass of TypeError
    siggen = rdMinhash.MinhashSignatureGenerator32(16)
    with self.assertRaises(TypeError):
      siggen(None)
    sig = siggen(DataStructs.ExplicitBitVect(2048))
    with self.assertRaises(TypeError):
      rdMinhash.TanimotoSimilarity(sig, None)
    with self.assertRaises(TypeError):
      rdMinhash.LocalitySensitiveHashKeys(4, 4, None)


if __name__ == '__main__':

  unittest.main()

