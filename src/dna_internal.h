/* SPDX-License-Identifier: MIT */
#ifndef CRPX_DNA_INTERNAL_H
#define CRPX_DNA_INTERNAL_H
/* Single alphabet for aligned characters and distance kernels. Keeping gap and unknown
   distinct here lets each operation apply its own missing-data policy. Zero is invalid. */
static inline unsigned char
crpx_dna_symbol (unsigned char c)
{
  static const unsigned char masks[256] = {
      ['A']=1, ['a']=1, ['C']=2, ['c']=2, ['G']=4, ['g']=4, ['T']=8, ['t']=8, ['U']=8, ['u']=8,
      ['R']=5, ['r']=5, ['Y']=10,['y']=10,['S']=6, ['s']=6, ['W']=9, ['w']=9, ['K']=12,['k']=12,
      ['M']=3, ['m']=3, ['B']=14,['b']=14,['D']=13,['d']=13,['H']=11,['h']=11,['V']=7, ['v']=7,
      ['N']=15,['n']=15,['X']=15,['x']=15,['-']=16,['?']=32};
  return masks[c];
}
#endif
