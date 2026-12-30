import unittest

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

