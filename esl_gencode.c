/* Genetic code tables for translation, whether canonical or noncanonical.
 * 
 * Table of contents:
 *   1. NCBI genetic code tables, in Easel digital form
 *   2. ESL_GENCODE genetic code object
 *   3. Reading and writing genetic codes in NCBI format
 *   4. DNA->protein digital translation, allowing ambiguity chars
 *   5. Functions for creating/destroying ESL_GENCODE_WORKSTATE
 *   6. Functions for processing ORFs
 *   7. Reading and translating long sequences in windows
 *   8. Debugging/development utilities
 *   9. Unit tests
 *   10. Test driver
 *   11. Examples
 *   
 * To do:  
 *   - Remove dependency on ESL_GETOPTS. Use a configuration params _CFG   
 *     structure instead. (See `msaweight` for example).
 *     [xref SRE:2019/0415-easel-tech-tree-v3]
 */
#include "esl_config.h"

#include <stdlib.h>
#include <stdio.h>
#include <string.h>

#include "easel.h"
#include "esl_alphabet.h"
#include "esl_fileparser.h"
#include "esl_getopts.h"     // problematic. See TO DO note.
#include "esl_regexp.h"
#include "esl_sq.h"
#include "esl_sqio.h"

#include "esl_gencode.h"


/*****************************************************************
 * 1. NCBI genetic code tables, in Easel digital form
 *****************************************************************/

/* 
 * From: http://www.ncbi.nlm.nih.gov/Taxonomy/taxonomyhome.html/index.cgi?chapter=cgencodes
 * NCBI text files are digitized by the esl_gencode_example driver:
 *     make esl_gencode_example
 *     ./esl_gencode_example <file>
 *
 * The NCBI page has useful information about these code tables, references and caveats.
 */

static const ESL_GENCODE esl_transl_tables[] = {
  { 1, "Standard",
  /* AAA AAC AAG AAT ACA ACC ACG ACT AGA AGC AGG AGT ATA ATC ATG ATT CAA CAC CAG CAT CCA CCC CCG CCT CGA CGC CGG CGT CTA CTC CTG CTT GAA GAC GAG GAT GCA GCC GCG GCT GGA GGC GGG GGT GTA GTC GTG GTT TAA TAC TAG TAT TCA TCC TCG TCT TGA TGC TGG TGT TTA TTC TTG TTT */
    {  8, 11,  8, 11, 16, 16, 16, 16, 14, 15, 14, 15,  7,  7, 10,  7, 13,  6, 13,  6, 12, 12, 12, 12, 14, 14, 14, 14,  9,  9,  9,  9,  3,  2,  3,  2,  0,  0,  0,  0,  5,  5,  5,  5, 17, 17, 17, 17, 27, 19, 27, 19, 15, 15, 15, 15, 27,  1, 18,  1,  9,  4,  9,  4 },
    {  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  0 },
  /*   K   N   K   N   T   T   T   T   R   S   R   S   I   I   M   I   Q   H   Q   H   P   P   P   P   R   R   R   R   L   L   L   L   E   D   E   D   A   A   A   A   G   G   G   G   V   V   V   V   *   Y   *   Y   S   S   S   S   *   C   W   C   L   F   L   F */
    NULL, NULL },
  
  { 2, "Vertebrate mitochondrial",
  /* AAA AAC AAG AAT ACA ACC ACG ACT AGA AGC AGG AGT ATA ATC ATG ATT CAA CAC CAG CAT CCA CCC CCG CCT CGA CGC CGG CGT CTA CTC CTG CTT GAA GAC GAG GAT GCA GCC GCG GCT GGA GGC GGG GGT GTA GTC GTG GTT TAA TAC TAG TAT TCA TCC TCG TCT TGA TGC TGG TGT TTA TTC TTG TTT */
    {  8, 11,  8, 11, 16, 16, 16, 16, 27, 15, 27, 15, 10,  7, 10,  7, 13,  6, 13,  6, 12, 12, 12, 12, 14, 14, 14, 14,  9,  9,  9,  9,  3,  2,  3,  2,  0,  0,  0,  0,  5,  5,  5,  5, 17, 17, 17, 17, 27, 19, 27, 19, 15, 15, 15, 15, 18,  1, 18,  1,  9,  4,  9,  4 },
    {  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  1,  1,  1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0 },
  /*   K   N   K   N   T   T   T   T   *   S   *   S   M   I   M   I   Q   H   Q   H   P   P   P   P   R   R   R   R   L   L   L   L   E   D   E   D   A   A   A   A   G   G   G   G   V   V   V   V   *   Y   *   Y   S   S   S   S   W   C   W   C   L   F   L   F */
    NULL, NULL },

  { 3, "Yeast mitochondrial",
  /* AAA AAC AAG AAT ACA ACC ACG ACT AGA AGC AGG AGT ATA ATC ATG ATT CAA CAC CAG CAT CCA CCC CCG CCT CGA CGC CGG CGT CTA CTC CTG CTT GAA GAC GAG GAT GCA GCC GCG GCT GGA GGC GGG GGT GTA GTC GTG GTT TAA TAC TAG TAT TCA TCC TCG TCT TGA TGC TGG TGT TTA TTC TTG TTT */
    {  8, 11,  8, 11, 16, 16, 16, 16, 14, 15, 14, 15, 10,  7, 10,  7, 13,  6, 13,  6, 12, 12, 12, 12, 14, 14, 14, 14, 16, 16, 16, 16,  3,  2,  3,  2,  0,  0,  0,  0,  5,  5,  5,  5, 17, 17, 17, 17, 27, 19, 27, 19, 15, 15, 15, 15, 18,  1, 18,  1,  9,  4,  9,  4 },
    {  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  0,  1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0 },
  /*   K   N   K   N   T   T   T   T   R   S   R   S   M   I   M   I   Q   H   Q   H   P   P   P   P   R   R   R   R   T   T   T   T   E   D   E   D   A   A   A   A   G   G   G   G   V   V   V   V   *   Y   *   Y   S   S   S   S   W   C   W   C   L   F   L   F */
    NULL, NULL },

  { 4, "Mold, protozoan, coelenterate mitochondrial; Mycoplasma/Spiroplasma",
  /* AAA AAC AAG AAT ACA ACC ACG ACT AGA AGC AGG AGT ATA ATC ATG ATT CAA CAC CAG CAT CCA CCC CCG CCT CGA CGC CGG CGT CTA CTC CTG CTT GAA GAC GAG GAT GCA GCC GCG GCT GGA GGC GGG GGT GTA GTC GTG GTT TAA TAC TAG TAT TCA TCC TCG TCT TGA TGC TGG TGT TTA TTC TTG TTT */
    {  8, 11,  8, 11, 16, 16, 16, 16, 14, 15, 14, 15,  7,  7, 10,  7, 13,  6, 13,  6, 12, 12, 12, 12, 14, 14, 14, 14,  9,  9,  9,  9,  3,  2,  3,  2,  0,  0,  0,  0,  5,  5,  5,  5, 17, 17, 17, 17, 27, 19, 27, 19, 15, 15, 15, 15, 18,  1, 18,  1,  9,  4,  9,  4 },
    {  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  1,  1,  1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  0,  1,  0 },
  /*   K   N   K   N   T   T   T   T   R   S   R   S   I   I   M   I   Q   H   Q   H   P   P   P   P   R   R   R   R   L   L   L   L   E   D   E   D   A   A   A   A   G   G   G   G   V   V   V   V   *   Y   *   Y   S   S   S   S   W   C   W   C   L   F   L   F */
    NULL, NULL },

  { 5, "Invertebrate mitochondrial",
  /* AAA AAC AAG AAT ACA ACC ACG ACT AGA AGC AGG AGT ATA ATC ATG ATT CAA CAC CAG CAT CCA CCC CCG CCT CGA CGC CGG CGT CTA CTC CTG CTT GAA GAC GAG GAT GCA GCC GCG GCT GGA GGC GGG GGT GTA GTC GTG GTT TAA TAC TAG TAT TCA TCC TCG TCT TGA TGC TGG TGT TTA TTC TTG TTT */
    {  8, 11,  8, 11, 16, 16, 16, 16, 15, 15, 15, 15, 10,  7, 10,  7, 13,  6, 13,  6, 12, 12, 12, 12, 14, 14, 14, 14,  9,  9,  9,  9,  3,  2,  3,  2,  0,  0,  0,  0,  5,  5,  5,  5, 17, 17, 17, 17, 27, 19, 27, 19, 15, 15, 15, 15, 18,  1, 18,  1,  9,  4,  9,  4 },
    {  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  1,  1,  1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  0 },
  /*   K   N   K   N   T   T   T   T   S   S   S   S   M   I   M   I   Q   H   Q   H   P   P   P   P   R   R   R   R   L   L   L   L   E   D   E   D   A   A   A   A   G   G   G   G   V   V   V   V   *   Y   *   Y   S   S   S   S   W   C   W   C   L   F   L   F */
    NULL, NULL },
  
  { 6, "Ciliate, dasycladacean, Hexamita nuclear",
  /* AAA AAC AAG AAT ACA ACC ACG ACT AGA AGC AGG AGT ATA ATC ATG ATT CAA CAC CAG CAT CCA CCC CCG CCT CGA CGC CGG CGT CTA CTC CTG CTT GAA GAC GAG GAT GCA GCC GCG GCT GGA GGC GGG GGT GTA GTC GTG GTT TAA TAC TAG TAT TCA TCC TCG TCT TGA TGC TGG TGT TTA TTC TTG TTT */
    {  8, 11,  8, 11, 16, 16, 16, 16, 14, 15, 14, 15,  7,  7, 10,  7, 13,  6, 13,  6, 12, 12, 12, 12, 14, 14, 14, 14,  9,  9,  9,  9,  3,  2,  3,  2,  0,  0,  0,  0,  5,  5,  5,  5, 17, 17, 17, 17, 13, 19, 13, 19, 15, 15, 15, 15, 27,  1, 18,  1,  9,  4,  9,  4 },
    {  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0 },
  /*   K   N   K   N   T   T   T   T   R   S   R   S   I   I   M   I   Q   H   Q   H   P   P   P   P   R   R   R   R   L   L   L   L   E   D   E   D   A   A   A   A   G   G   G   G   V   V   V   V   Q   Y   Q   Y   S   S   S   S   *   C   W   C   L   F   L   F */
    NULL, NULL },

  { 9, "Echinoderm and flatworm mitochondrial",
  /* AAA AAC AAG AAT ACA ACC ACG ACT AGA AGC AGG AGT ATA ATC ATG ATT CAA CAC CAG CAT CCA CCC CCG CCT CGA CGC CGG CGT CTA CTC CTG CTT GAA GAC GAG GAT GCA GCC GCG GCT GGA GGC GGG GGT GTA GTC GTG GTT TAA TAC TAG TAT TCA TCC TCG TCT TGA TGC TGG TGT TTA TTC TTG TTT */
    { 11, 11,  8, 11, 16, 16, 16, 16, 15, 15, 15, 15,  7,  7, 10,  7, 13,  6, 13,  6, 12, 12, 12, 12, 14, 14, 14, 14,  9,  9,  9,  9,  3,  2,  3,  2,  0,  0,  0,  0,  5,  5,  5,  5, 17, 17, 17, 17, 27, 19, 27, 19, 15, 15, 15, 15, 18,  1, 18,  1,  9,  4,  9,  4 },
    {  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0 },
  /*   N   N   K   N   T   T   T   T   S   S   S   S   I   I   M   I   Q   H   Q   H   P   P   P   P   R   R   R   R   L   L   L   L   E   D   E   D   A   A   A   A   G   G   G   G   V   V   V   V   *   Y   *   Y   S   S   S   S   W   C   W   C   L   F   L   F */
    NULL, NULL },

  { 10, "Euplotid nuclear",
   /* AAA AAC AAG AAT ACA ACC ACG ACT AGA AGC AGG AGT ATA ATC ATG ATT CAA CAC CAG CAT CCA CCC CCG CCT CGA CGC CGG CGT CTA CTC CTG CTT GAA GAC GAG GAT GCA GCC GCG GCT GGA GGC GGG GGT GTA GTC GTG GTT TAA TAC TAG TAT TCA TCC TCG TCT TGA TGC TGG TGT TTA TTC TTG TTT */
    {  8, 11,  8, 11, 16, 16, 16, 16, 14, 15, 14, 15,  7,  7, 10,  7, 13,  6, 13,  6, 12, 12, 12, 12, 14, 14, 14, 14,  9,  9,  9,  9,  3,  2,  3,  2,  0,  0,  0,  0,  5,  5,  5,  5, 17, 17, 17, 17, 27, 19, 27, 19, 15, 15, 15, 15,  1,  1, 18,  1,  9,  4,  9,  4 },
    {  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0 },
  /*   K   N   K   N   T   T   T   T   R   S   R   S   I   I   M   I   Q   H   Q   H   P   P   P   P   R   R   R   R   L   L   L   L   E   D   E   D   A   A   A   A   G   G   G   G   V   V   V   V   *   Y   *   Y   S   S   S   S   C   C   W   C   L   F   L   F */
    NULL, NULL },

  { 11, "Bacterial, archaeal; and plant plastid",
  /* AAA AAC AAG AAT ACA ACC ACG ACT AGA AGC AGG AGT ATA ATC ATG ATT CAA CAC CAG CAT CCA CCC CCG CCT CGA CGC CGG CGT CTA CTC CTG CTT GAA GAC GAG GAT GCA GCC GCG GCT GGA GGC GGG GGT GTA GTC GTG GTT TAA TAC TAG TAT TCA TCC TCG TCT TGA TGC TGG TGT TTA TTC TTG TTT */
    {  8, 11,  8, 11, 16, 16, 16, 16, 14, 15, 14, 15,  7,  7, 10,  7, 13,  6, 13,  6, 12, 12, 12, 12, 14, 14, 14, 14,  9,  9,  9,  9,  3,  2,  3,  2,  0,  0,  0,  0,  5,  5,  5,  5, 17, 17, 17, 17, 27, 19, 27, 19, 15, 15, 15, 15, 27,  1, 18,  1,  9,  4,  9,  4 },
    {  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  1,  1,  1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  0 },
  /*   K   N   K   N   T   T   T   T   R   S   R   S   I   I   M   I   Q   H   Q   H   P   P   P   P   R   R   R   R   L   L   L   L   E   D   E   D   A   A   A   A   G   G   G   G   V   V   V   V   *   Y   *   Y   S   S   S   S   *   C   W   C   L   F   L   F */
    NULL, NULL },

  { 12, "Alternative yeast", 
  /* AAA AAC AAG AAT ACA ACC ACG ACT AGA AGC AGG AGT ATA ATC ATG ATT CAA CAC CAG CAT CCA CCC CCG CCT CGA CGC CGG CGT CTA CTC CTG CTT GAA GAC GAG GAT GCA GCC GCG GCT GGA GGC GGG GGT GTA GTC GTG GTT TAA TAC TAG TAT TCA TCC TCG TCT TGA TGC TGG TGT TTA TTC TTG TTT */
    {  8, 11,  8, 11, 16, 16, 16, 16, 14, 15, 14, 15,  7,  7, 10,  7, 13,  6, 13,  6, 12, 12, 12, 12, 14, 14, 14, 14,  9,  9, 15,  9,  3,  2,  3,  2,  0,  0,  0,  0,  5,  5,  5,  5, 17, 17, 17, 17, 27, 19, 27, 19, 15, 15, 15, 15, 27,  1, 18,  1,  9,  4,  9,  4 },
    {  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0 },
  /*   K   N   K   N   T   T   T   T   R   S   R   S   I   I   M   I   Q   H   Q   H   P   P   P   P   R   R   R   R   L   L   S   L   E   D   E   D   A   A   A   A   G   G   G   G   V   V   V   V   *   Y   *   Y   S   S   S   S   *   C   W   C   L   F   L   F */
    NULL, NULL },

  { 13, "Ascidian mitochondrial", 
  /* AAA AAC AAG AAT ACA ACC ACG ACT AGA AGC AGG AGT ATA ATC ATG ATT CAA CAC CAG CAT CCA CCC CCG CCT CGA CGC CGG CGT CTA CTC CTG CTT GAA GAC GAG GAT GCA GCC GCG GCT GGA GGC GGG GGT GTA GTC GTG GTT TAA TAC TAG TAT TCA TCC TCG TCT TGA TGC TGG TGT TTA TTC TTG TTT */
    {  8, 11,  8, 11, 16, 16, 16, 16,  5, 15,  5, 15, 10,  7, 10,  7, 13,  6, 13,  6, 12, 12, 12, 12, 14, 14, 14, 14,  9,  9,  9,  9,  3,  2,  3,  2,  0,  0,  0,  0,  5,  5,  5,  5, 17, 17, 17, 17, 27, 19, 27, 19, 15, 15, 15, 15, 18,  1, 18,  1,  9,  4,  9,  4 },
    {  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  0,  1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  0 },
  /*   K   N   K   N   T   T   T   T   G   S   G   S   M   I   M   I   Q   H   Q   H   P   P   P   P   R   R   R   R   L   L   L   L   E   D   E   D   A   A   A   A   G   G   G   G   V   V   V   V   *   Y   *   Y   S   S   S   S   W   C   W   C   L   F   L   F */
    NULL, NULL },

  { 14, "Alternative flatworm mitochondrial",
  /* AAA AAC AAG AAT ACA ACC ACG ACT AGA AGC AGG AGT ATA ATC ATG ATT CAA CAC CAG CAT CCA CCC CCG CCT CGA CGC CGG CGT CTA CTC CTG CTT GAA GAC GAG GAT GCA GCC GCG GCT GGA GGC GGG GGT GTA GTC GTG GTT TAA TAC TAG TAT TCA TCC TCG TCT TGA TGC TGG TGT TTA TTC TTG TTT */
    { 11, 11,  8, 11, 16, 16, 16, 16, 15, 15, 15, 15,  7,  7, 10,  7, 13,  6, 13,  6, 12, 12, 12, 12, 14, 14, 14, 14,  9,  9,  9,  9,  3,  2,  3,  2,  0,  0,  0,  0,  5,  5,  5,  5, 17, 17, 17, 17, 19, 19, 27, 19, 15, 15, 15, 15, 18,  1, 18,  1,  9,  4,  9,  4 },
    {  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0 },
  /*   N   N   K   N   T   T   T   T   S   S   S   S   I   I   M   I   Q   H   Q   H   P   P   P   P   R   R   R   R   L   L   L   L   E   D   E   D   A   A   A   A   G   G   G   G   V   V   V   V   Y   Y   *   Y   S   S   S   S   W   C   W   C   L   F   L   F */
    NULL, NULL },

  { 16, "Chlorophycean mitochondrial",
  /* AAA AAC AAG AAT ACA ACC ACG ACT AGA AGC AGG AGT ATA ATC ATG ATT CAA CAC CAG CAT CCA CCC CCG CCT CGA CGC CGG CGT CTA CTC CTG CTT GAA GAC GAG GAT GCA GCC GCG GCT GGA GGC GGG GGT GTA GTC GTG GTT TAA TAC TAG TAT TCA TCC TCG TCT TGA TGC TGG TGT TTA TTC TTG TTT */
    {  8, 11,  8, 11, 16, 16, 16, 16, 14, 15, 14, 15,  7,  7, 10,  7, 13,  6, 13,  6, 12, 12, 12, 12, 14, 14, 14, 14,  9,  9,  9,  9,  3,  2,  3,  2,  0,  0,  0,  0,  5,  5,  5,  5, 17, 17, 17, 17, 27, 19,  9, 19, 15, 15, 15, 15, 27,  1, 18,  1,  9,  4,  9,  4 },
    {  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0 },
  /*   K   N   K   N   T   T   T   T   R   S   R   S   I   I   M   I   Q   H   Q   H   P   P   P   P   R   R   R   R   L   L   L   L   E   D   E   D   A   A   A   A   G   G   G   G   V   V   V   V   *   Y   L   Y   S   S   S   S   *   C   W   C   L   F   L   F */
    NULL, NULL },

  { 21, "Trematode mitochondrial", 
  /* AAA AAC AAG AAT ACA ACC ACG ACT AGA AGC AGG AGT ATA ATC ATG ATT CAA CAC CAG CAT CCA CCC CCG CCT CGA CGC CGG CGT CTA CTC CTG CTT GAA GAC GAG GAT GCA GCC GCG GCT GGA GGC GGG GGT GTA GTC GTG GTT TAA TAC TAG TAT TCA TCC TCG TCT TGA TGC TGG TGT TTA TTC TTG TTT */
    { 11, 11,  8, 11, 16, 16, 16, 16, 15, 15, 15, 15, 10,  7, 10,  7, 13,  6, 13,  6, 12, 12, 12, 12, 14, 14, 14, 14,  9,  9,  9,  9,  3,  2,  3,  2,  0,  0,  0,  0,  5,  5,  5,  5, 17, 17, 17, 17, 27, 19, 27, 19, 15, 15, 15, 15, 18,  1, 18,  1,  9,  4,  9,  4 },
    {  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0 },
  /*   N   N   K   N   T   T   T   T   S   S   S   S   M   I   M   I   Q   H   Q   H   P   P   P   P   R   R   R   R   L   L   L   L   E   D   E   D   A   A   A   A   G   G   G   G   V   V   V   V   *   Y   *   Y   S   S   S   S   W   C   W   C   L   F   L   F */
    NULL, NULL },

  { 22, "Scenedesmus obliquus mitochondrial",
  /* AAA AAC AAG AAT ACA ACC ACG ACT AGA AGC AGG AGT ATA ATC ATG ATT CAA CAC CAG CAT CCA CCC CCG CCT CGA CGC CGG CGT CTA CTC CTG CTT GAA GAC GAG GAT GCA GCC GCG GCT GGA GGC GGG GGT GTA GTC GTG GTT TAA TAC TAG TAT TCA TCC TCG TCT TGA TGC TGG TGT TTA TTC TTG TTT */
    {  8, 11,  8, 11, 16, 16, 16, 16, 14, 15, 14, 15,  7,  7, 10,  7, 13,  6, 13,  6, 12, 12, 12, 12, 14, 14, 14, 14,  9,  9,  9,  9,  3,  2,  3,  2,  0,  0,  0,  0,  5,  5,  5,  5, 17, 17, 17, 17, 27, 19,  9, 19, 27, 15, 15, 15, 27,  1, 18,  1,  9,  4,  9,  4 },
    {  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0 },
  /*   K   N   K   N   T   T   T   T   R   S   R   S   I   I   M   I   Q   H   Q   H   P   P   P   P   R   R   R   R   L   L   L   L   E   D   E   D   A   A   A   A   G   G   G   G   V   V   V   V   *   Y   L   Y   *   S   S   S   *   C   W   C   L   F   L   F */
    NULL, NULL },

  { 23, "Thraustochytrium mitochondrial", 
  /* AAA AAC AAG AAT ACA ACC ACG ACT AGA AGC AGG AGT ATA ATC ATG ATT CAA CAC CAG CAT CCA CCC CCG CCT CGA CGC CGG CGT CTA CTC CTG CTT GAA GAC GAG GAT GCA GCC GCG GCT GGA GGC GGG GGT GTA GTC GTG GTT TAA TAC TAG TAT TCA TCC TCG TCT TGA TGC TGG TGT TTA TTC TTG TTT */
    {  8, 11,  8, 11, 16, 16, 16, 16, 14, 15, 14, 15,  7,  7, 10,  7, 13,  6, 13,  6, 12, 12, 12, 12, 14, 14, 14, 14,  9,  9,  9,  9,  3,  2,  3,  2,  0,  0,  0,  0,  5,  5,  5,  5, 17, 17, 17, 17, 27, 19, 27, 19, 15, 15, 15, 15, 27,  1, 18,  1, 27,  4,  9,  4 },
    {  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0 },
  /*   K   N   K   N   T   T   T   T   R   S   R   S   I   I   M   I   Q   H   Q   H   P   P   P   P   R   R   R   R   L   L   L   L   E   D   E   D   A   A   A   A   G   G   G   G   V   V   V   V   *   Y   *   Y   S   S   S   S   *   C   W   C   *   F   L   F */
    NULL, NULL },

  { 24, "Pterobranchia mitochondrial", 
  /* AAA AAC AAG AAT ACA ACC ACG ACT AGA AGC AGG AGT ATA ATC ATG ATT CAA CAC CAG CAT CCA CCC CCG CCT CGA CGC CGG CGT CTA CTC CTG CTT GAA GAC GAG GAT GCA GCC GCG GCT GGA GGC GGG GGT GTA GTC GTG GTT TAA TAC TAG TAT TCA TCC TCG TCT TGA TGC TGG TGT TTA TTC TTG TTT */
    {  8, 11,  8, 11, 16, 16, 16, 16, 15, 15,  8, 15,  7,  7, 10,  7, 13,  6, 13,  6, 12, 12, 12, 12, 14, 14, 14, 14,  9,  9,  9,  9,  3,  2,  3,  2,  0,  0,  0,  0,  5,  5,  5,  5, 17, 17, 17, 17, 27, 19, 27, 19, 15, 15, 15, 15, 18,  1, 18,  1,  9,  4,  9,  4 },
    {  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  0 },
  /*   K   N   K   N   T   T   T   T   S   S   K   S   I   I   M   I   Q   H   Q   H   P   P   P   P   R   R   R   R   L   L   L   L   E   D   E   D   A   A   A   A   G   G   G   G   V   V   V   V   *   Y   *   Y   S   S   S   S   W   C   W   C   L   F   L   F */
    NULL, NULL },

  { 25, "Candidate Division SR1 and Gracilibacteria",
  /* AAA AAC AAG AAT ACA ACC ACG ACT AGA AGC AGG AGT ATA ATC ATG ATT CAA CAC CAG CAT CCA CCC CCG CCT CGA CGC CGG CGT CTA CTC CTG CTT GAA GAC GAG GAT GCA GCC GCG GCT GGA GGC GGG GGT GTA GTC GTG GTT TAA TAC TAG TAT TCA TCC TCG TCT TGA TGC TGG TGT TTA TTC TTG TTT */
    {  8, 11,  8, 11, 16, 16, 16, 16, 14, 15, 14, 15,  7,  7, 10,  7, 13,  6, 13,  6, 12, 12, 12, 12, 14, 14, 14, 14,  9,  9,  9,  9,  3,  2,  3,  2,  0,  0,  0,  0,  5,  5,  5,  5, 17, 17, 17, 17, 27, 19, 27, 19, 15, 15, 15, 15,  5,  1, 18,  1,  9,  4,  9,  4 },
    {  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  0 },
  /*   K   N   K   N   T   T   T   T   R   S   R   S   I   I   M   I   Q   H   Q   H   P   P   P   P   R   R   R   R   L   L   L   L   E   D   E   D   A   A   A   A   G   G   G   G   V   V   V   V   *   Y   *   Y   S   S   S   S   G   C   W   C   L   F   L   F */
    NULL, NULL },
};


/*****************************************************************
 * 2. The ESL_GENCODE genetic code object
 *****************************************************************/

/* Function:  esl_gencode_Create()
 * Synopsis:  Create a new genetic code object
 *
 * Purpose:   Create a new genetic code object for translating DNA/RNA alphabet
 *            <nt_abc> to protein alphabet <aa_abc>, using the standard 
 *            genetic code (NCBI transl_table 1).
 *            
 *            If you want a different code than transl_table 1, use
 *            <esl_gencode_Set()> to reset your <ESL_GENCODE> to a
 *            different code after you create it.
 *
 *            Because the built-in genetic code tables have been
 *            pre-digitized with the standard Easel alphabets,
 *            <nt_abc> and <aa_abc> must generally also be standard
 *            Easel alphabets: <eslDNA> or <eslRNA> for <nt_abc>, and
 *            <eslAMINO> for <aa_abc>. The exception is if you're
 *            going to digitize NCBI data files for different Easel
 *            alphabets (for instance, if you're going to build a new,
 *            or your own version of the pre-digitized
 *            <esl_transl_tables[]>). As a special case, if either
 *            <nt_abc> or <aa_abc> are not standard Easel alphabets, 
 *            the new <ESL_GENCODE> is left uninitialized, rather than
 *            setting it to transl_table 1.
 *            
 *            The <ESL_GENCODE> object keeps a copy of the two
 *            alphabet pointers. Caller is still responsible for their
 *            deallocation.  They should not be deallocated until
 *            after the <ESL_GENCODE> object is.
 *
 * Returns:   A pointer to the new object.
 *
 * Throws:    <NULL> if allocation fails.
 */
ESL_GENCODE *
esl_gencode_Create(const ESL_ALPHABET *nt_abc, const ESL_ALPHABET *aa_abc)
{
  ESL_GENCODE *gcode = NULL;
  int status;

  ESL_ALLOC(gcode, sizeof(ESL_GENCODE));

  gcode->nt_abc = nt_abc;      // Keep a reference to the nucleic alphabet; caller remains responsible for it
  gcode->aa_abc = aa_abc;      //  ditto for amino alphabet

  if ( (nt_abc->type == eslDNA || nt_abc->type == eslRNA) && aa_abc->type == eslAMINO) 
    esl_gencode_Set(gcode, 1);   // Default = standard code (NCBI trans table 1) 
  return gcode;

 ERROR:
  esl_gencode_Destroy(gcode);
  return NULL;
}


/* Function:  esl_gencode_Destroy()
 * Synopsis:  Deallocate an <ESL_GENCODE>
 */
void
esl_gencode_Destroy(ESL_GENCODE *gcode)
{
  if (gcode) free(gcode);
}



/* Function:  esl_gencode_Set()
 * Synopsis:  Set one of the NCBI standard genetic codes
 *
 * Purpose:   Set <gcode> to use one of the standard NCBI genetic code tables,
 *            using the NCBI identifier <ncbi_transl_table>. 
 *            
 *            <ncbi_transl_table> is an integer from 1..25 (not all of
 *            which are valid). For example, 1 is the standard code,
 *            and 6 is the ciliate nuclear code.
 *            
 *            The alphabets in <gcode> must be standard Easel
 *            alphabets: <eslAMINO> for <aa_abc> and either <eslDNA>
 *            or <eslRNA> for <nt_abc>. This is because <_Set()>
 *            simply copies precomputed digitized data for the
 *            appropriate genetic code, and that precomputation is
 *            done with the standard Easel digital alphabets.  If the
 *            <aa_abc> and <nt_abc> alphabet reference ptrs in <gcode>
 *            are set (and this is recommended, but not necessary)
 *            they're used to verify that the alphabets are Easel
 *            standard ones.
 *
 * Returns:   <eslOK> on success.
 *            <eslENOTFOUND> if the <ncbi_transl_table> code is not 
 *            in our available table of genetic codes.
 *
 * Throws:    <eslEINVAL> if either of the alphabets in <gcode> are 
 *            nonstandard.
 */
int
esl_gencode_Set(ESL_GENCODE *gcode,  int ncbi_transl_table)
{
  int ntables = sizeof(esl_transl_tables) / sizeof(ESL_GENCODE);
  int t, c;
  
  if (gcode->nt_abc && (gcode->nt_abc->type != eslDNA && gcode->nt_abc->type != eslRNA))
    ESL_EXCEPTION(eslEINVAL, "NCBI translation tables are precomputed using Easel standard alphabets; your nucleic alphabet is nonstandard");
  if (gcode->aa_abc && gcode->aa_abc->type != eslAMINO)
    ESL_EXCEPTION(eslEINVAL, "NCBI translation tables are precomputed using Easel standard alphabets; your amino alphabet is nonstandard");

  for (t = 0; t < ntables; t++)
    if ( esl_transl_tables[t].transl_table == ncbi_transl_table) break;
  if (t == ntables) return eslENOTFOUND;
  
  gcode->transl_table = esl_transl_tables[t].transl_table;
  strcpy(gcode->desc, esl_transl_tables[t].desc);
  for (c = 0; c < 64; c++)
    {
      gcode->basic[c] = esl_transl_tables[t].basic[c];
      gcode->is_initiator[c] = esl_transl_tables[t].is_initiator[c];
    }
  return eslOK;
}


/* Function:  esl_gencode_SetInitiatorAny()
 * Synopsis:  Set initiator field so ORFs can start with any aa
 *
 * Purpose:   Set <gcode> to allow ORFs to start with any amino acid, as
 *            opposed to looking for initiation codons.
 *            
 *            We do this by overwriting the <is_initiator> field to be
 *            TRUE for all codons except terminators. Because we
 *            overwrite, the only way to revert a genetic code to use
 *            its official set of initiators is to reinitialize it
 *            completely.
 *
 * Returns:   <eslOK> on success.
 */
int
esl_gencode_SetInitiatorAny(ESL_GENCODE *gcode)
{
  int c; 	
  for (c = 0; c < 64; c++)
    gcode->is_initiator[c] = (esl_abc_XIsCanonical(gcode->aa_abc, gcode->basic[c]) ? TRUE : FALSE);
  return eslOK;
}


/* Function:  esl_gencode_SetInitiatorOnlyAUG
 * Synopsis:  Set initiator field so ORFs must start with AUG
 *
 * Purpose:   Set <gcode> so that ORFs can only start with AUG, as opposed
 *            to using the possibly larger set of plausible initiator codons
 *            associated with the standard NCBI genetic codes. (For example,
 *            the standard code 1 allows ATG, CTG, and UUG initiators.)
 *            
 *            We do this by overwriting the <is_initiator> field to be TRUE
 *            only for the ATG codon.
 *
 * Returns:   <eslOK> on success.
 */
int
esl_gencode_SetInitiatorOnlyAUG(ESL_GENCODE *gcode)
{
  int c;
  int atgcodon = 16 * esl_abc_DigitizeSymbol(gcode->nt_abc, 'A') +
                  4 * esl_abc_DigitizeSymbol(gcode->nt_abc, 'T') +
                      esl_abc_DigitizeSymbol(gcode->nt_abc, 'G');

  for (c = 0; c < 64; c++) gcode->is_initiator[c] = FALSE;
  gcode->is_initiator[atgcodon] = TRUE;
  return eslOK;
}
  


/*****************************************************************
 * 3. Reading and writing genetic codes in NCBI format
 *****************************************************************/

/* Function:  esl_gencode_Read()
 * Synopsis:  Read a genetic code in NCBI text format from a stream.
 *
 * Purpose:   Read an NCBI genetic code text file from <efp>; parse it
 *            and convert to Easel digitized data using the nucleic 
 *            acid alphabet <nt_abc> and the protein alphabet <aa_abc>;
 *            return a pointer to the newly created <ESL_GENCODE> object
 *            via <*ret_gcode>.
 *
 *            Example of an NCBI genetic code datafile:
 * 
 *            AAs    = FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG
 *            Starts = ---M---------------M---------------M----------------------------
 *            Base1  = TTTTTTTTTTTTTTTTCCCCCCCCCCCCCCCCAAAAAAAAAAAAAAAAGGGGGGGGGGGGGGGG
 *            Base2  = TTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGG
 *            Base3  = TCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAG
 *
 *            Caller is responsible for opening the <efp> first.  This
 *            allows caller to take input from files, streams, or even
 *            to have data embedded as a piece of a larger file format
 *            it's parsing. 
 *            
 *            The <efp> is configured so that lines beginning with '#' 
 *            are ignored as comments, and upon return, the <efp> remains
 *            configured this way.
 *
 *            This function is and must remain independent of the
 *            order of residues in the amino and nucleic
 *            alphabets. This allows us to convert NCBI genetic code
 *            text files to digitized Easel translation tables even
 *            for other orders of the symbols in DNA/protein digital
 *            alphabets, including the case of us someday changing the
 *            order of the Easel standard alphabet(s). Once digitized,
 *            Easel encodings of the genetic code are dependent on the
 *            <eslAMINO> and <eslNUCLEIC> alphabets they were created
 *            with.
 *            
 *            Slightly confusing case: if we *did* change the order in
 *            the Easel standard alphabets, the esl_gencode module has
 *            no way to know that it changed. All it sees is the
 *            <eslDNA>, <eslRNA>, or <eslAMINO> <type>. <ESL_GENCODE>
 *            data will be corrupted, and unit testing of
 *            <esl_gencode> will fail, until the <esl_transl_tables[]>
 *            data are rebuilt for the new alphabets using the
 *            <esl_gencode_example> program.
 *
 * Returns:   <eslOK> on success. <*ret_gcode> contains the new <ESL_GENCODE>.
 *            <efp> has been set to ignore lines beginning with '#'.
 *            
 *            On a parse error, returns <eslEFORMAT>, and an informative message is
 *            left in <efp->errbuf>. Now <*ret_gcode> is NULL, but <efp> has
 *            still been configured to ignore lines beginning with '#'.
 */
int
esl_gencode_Read(ESL_FILEPARSER *efp, const ESL_ALPHABET *nt_abc, const ESL_ALPHABET *aa_abc, ESL_GENCODE **ret_gcode)
{
  ESL_GENCODE *gcode = esl_gencode_Create(nt_abc, aa_abc);
  ESL_REGEXP  *mach  = esl_regexp_Create();
  int   start, end, s, e;
  char  aas[65];
  char  mline[65];
  char  base1[65];
  char  base2[65];
  char  base3[65];
  int   aa_seen[20];
  int   stop_seen;
  int   codon_seen[64];
  int   x, codon, pos;
  int   status;

  ESL_DASSERT1(( nt_abc->K == 4  ));  // We're going to hardcode ncodons = 64, so "trust but verify"
  ESL_DASSERT1(( aa_abc->K   == 20 ));

  if (( status = esl_fileparser_SetCommentChar(efp, '#') != eslOK)) goto ERROR;

  if ((status = esl_fileparser_NextLine(efp))                                           != eslOK)  {  if (status == eslEOF) ESL_XFAIL(eslEFORMAT, efp->errbuf, "File empty or truncated? No AAs line found");  else goto ERROR; }
  if ((status = esl_regexp_Match(mach, "^\\s*[Aa][Aa]s\\s*=\\s*(\\S+)\\s*$", efp->buf)) != eslOK)  {  if (status == eslEOD) ESL_XFAIL(eslEFORMAT, efp->errbuf, "First data line doesn't start with 'AAs ='");  else goto ERROR; }
  if ((status = esl_regexp_SubmatchCoords(mach, efp->buf, 1, &start, &end))             != eslOK)  goto ERROR;  
  if (end - start + 1 != 64) ESL_XFAIL(eslEFORMAT, efp->errbuf, "Expected 64 char of AAs data");
  strncpy(aas, efp->buf+start, 64); 
  aas[64] = '\0';
  
  if ((status = esl_fileparser_NextLine(efp))                                           != eslOK)  {  if (status == eslEOF) ESL_XFAIL(eslEFORMAT, efp->errbuf, "File empty or truncated? No Starts line found");   else goto ERROR; }
  if ((status = esl_regexp_Match(mach, "^\\s*[Ss]tarts\\s*=\\s*(\\S+)\\s*$", efp->buf)) != eslOK)  {  if (status == eslEOD) ESL_XFAIL(eslEFORMAT, efp->errbuf, "Second data line doesn't start with 'Starts ='");  else goto ERROR; }
  if ((status = esl_regexp_SubmatchCoords(mach, efp->buf, 1, &s, &e))                   != eslOK)  goto ERROR;
  if (e - s + 1 != 64)  ESL_XFAIL(eslEFORMAT, efp->errbuf, "Expected 64 char of Starts data");
  if (s != start)       ESL_XFAIL(eslEFORMAT, efp->errbuf, "Starts data is not aligned with AAs data above it");
  strncpy(mline, efp->buf+start, 64); 
  mline[64] = '\0';

  if ((status = esl_fileparser_NextLine(efp))                                           != eslOK)  {  if (status == eslEOF) ESL_XFAIL(eslEFORMAT, efp->errbuf, "File empty or truncated? No Base1 line found");  else goto ERROR; }
  if ((status = esl_regexp_Match(mach, "^\\s*[Bb]ase1\\s*=\\s*(\\S+)\\s*$", efp->buf))  != eslOK)  {  if (status == eslEOD) ESL_XFAIL(eslEFORMAT, efp->errbuf, "Third data line doesn't start with 'Base1 ='");  else goto ERROR; }
  if ((status = esl_regexp_SubmatchCoords(mach, efp->buf, 1, &s, &e))                   != eslOK)  goto ERROR;
  if (e - s + 1 != 64)  ESL_XFAIL(eslEFORMAT, efp->errbuf, "Expected 64 char of Base1 data");
  if (s != start)       ESL_XFAIL(eslEFORMAT, efp->errbuf, "Base1 data is not aligned with data above it");
  strncpy(base1, efp->buf+start, 64); 
  base1[64] = '\0';

  if ((status = esl_fileparser_NextLine(efp))                                           != eslOK)  {  if (status == eslEOF) ESL_XFAIL(eslEFORMAT, efp->errbuf, "File empty or truncated? No Base2 line found");  else goto ERROR; }
  if ((status = esl_regexp_Match(mach, "^\\s*[Bb]ase2\\s*=\\s*(\\S+)\\s*$", efp->buf))  != eslOK)  {  if (status == eslEOD) ESL_XFAIL(eslEFORMAT, efp->errbuf, "Fourth data line doesn't start with 'Base2 ='"); else goto ERROR; }
  if ((status = esl_regexp_SubmatchCoords(mach, efp->buf, 1, &s, &e))                   != eslOK)  goto ERROR;
  if (e - s + 1 != 64)  ESL_XFAIL(eslEFORMAT, efp->errbuf, "Expected 64 char of Base2 data");
  if (s != start)       ESL_XFAIL(eslEFORMAT, efp->errbuf, "Base2 data is not aligned with data above it");
  strncpy(base2, efp->buf+start, 64); 
  base2[64] = '\0';

  if ((status = esl_fileparser_NextLine(efp))                                           != eslOK)  {  if (status == eslEOF) ESL_XFAIL(eslEFORMAT, efp->errbuf, "File empty or truncated? No Base3 line found"); else goto ERROR; }
  if ((status = esl_regexp_Match(mach, "^\\s*[Bb]ase3\\s*=\\s*(\\S+)\\s*$", efp->buf))  != eslOK)  {  if (status == eslEOD) ESL_XFAIL(eslEFORMAT, efp->errbuf, "Fifth data line doesn't start with 'Base3 ='"); else goto ERROR; }
  if ((status = esl_regexp_SubmatchCoords(mach, efp->buf, 1, &s, &e))                   != eslOK)  goto ERROR;
  if (e - s + 1 != 64)  ESL_XFAIL(eslEFORMAT, efp->errbuf, "Expected 64 char of Base3 data");
  if (s != start)       ESL_XFAIL(eslEFORMAT, efp->errbuf, "Base3 data is not aligned with data above it");
  strncpy(base3, efp->buf+start, 64); 
  base3[64] = '\0';

  stop_seen = FALSE;
  for (    x = 0;     x < 20;     x++)    aa_seen[x]     = FALSE;
  for (codon = 0; codon < 64; codon++) codon_seen[codon] = FALSE;
  
  for (pos = 0; pos < 64; pos++)
    {
      if (! esl_abc_CIsValid(aa_abc,   aas[pos])   || ! (esl_abc_CIsCanonical(aa_abc, aas[pos]) || esl_abc_CIsNonresidue(aa_abc, aas[pos])))  ESL_XFAIL(eslEFORMAT, efp->errbuf, "Character %c on AAs line is not an amino acid or a * (stop)", aas[pos]);
      if (! esl_abc_CIsValid(nt_abc, base1[pos]) || ! esl_abc_CIsCanonical(nt_abc, base1[pos]))                                              ESL_XFAIL(eslEFORMAT, efp->errbuf, "Character %c on Base1 line is not a nucleotide", base1[pos]);
      if (! esl_abc_CIsValid(nt_abc, base2[pos]) || ! esl_abc_CIsCanonical(nt_abc, base2[pos]))                                              ESL_XFAIL(eslEFORMAT, efp->errbuf, "Character %c on Base2 line is not a nucleotide", base2[pos]);
      if (! esl_abc_CIsValid(nt_abc, base3[pos]) || ! esl_abc_CIsCanonical(nt_abc, base3[pos]))                                              ESL_XFAIL(eslEFORMAT, efp->errbuf, "Character %c on Base3 line is not a nucleotide", base3[pos]);
      if ( mline[pos] != '-' && mline[pos] != 'm' && mline[pos] != 'M')                                                                                ESL_XFAIL(eslEFORMAT, efp->errbuf, "Character %c on Starts line is neither a - or an M", mline[pos]);

      codon = 16 * esl_abc_DigitizeSymbol(nt_abc, base1[pos]) +
	       4 * esl_abc_DigitizeSymbol(nt_abc, base2[pos]) +
                   esl_abc_DigitizeSymbol(nt_abc, base3[pos]);
      x    = esl_abc_DigitizeSymbol(aa_abc, aas[pos]);

      ESL_DASSERT1(( codon >= 0 && codon < 64 ));
      ESL_DASSERT1(( x >= 0 && (x < 20 || x == esl_abc_XGetNonresidue(aa_abc))));

      if (x < 20) aa_seen[x]++; else stop_seen++;
      codon_seen[codon]++;
      
      gcode->basic[codon]        = x;
      gcode->is_initiator[codon] = ( mline[pos] == '-' ? FALSE : TRUE );   // We already checked above that it's one of "-mM"
    }

  /* A genetic code must provide a translation for all 64 codons, and
   * all 20 amino acids to be encoded. (No organism is yet known to
   * encode fewer than 20 amino acids [Kawahara-Kobayashi et al, NAR
   * 40:10576, 2012].) The code must include at least one stop codon.
   */
  if (! stop_seen)           ESL_XFAIL(eslEFORMAT, efp->errbuf, "No stop codon found in that genetic code");
  for (codon = 0; codon < 64; codon++)
    if (! codon_seen[codon]) ESL_XFAIL(eslEFORMAT, efp->errbuf, "Data for fewer than 64 codons was found");
  for (x = 0; x < 20; x++)
    if (aa_seen[x] == 0)     ESL_XFAIL(eslEFORMAT, efp->errbuf, "No codon for residue %c found", aa_abc->sym[x]);

  
  esl_regexp_Destroy(mach);
  gcode->transl_table = -1;         // It was initialized to 1, the NCBI standard table; reset
  gcode->desc[0]     = '\0';        // Was initialized to desc of NCBI table 1; blank it
  gcode->nt_abc      = nt_abc;
  gcode->aa_abc      = aa_abc;
  *ret_gcode         = gcode;
  return eslOK;

 ERROR:
  if (gcode) esl_gencode_Destroy(gcode);
  if (mach)  esl_regexp_Destroy(mach);
  *ret_gcode = NULL;
  return status;
}


/* Function:  esl_gencode_Write()
 * Synopsis:  Write a genetic code to a stream, in NCBI format
 *
 * Purpose:   Write the genetic code <gcode> to stream <ofp> in NCBI format.
 *
 *            If <add_comment> is TRUE and if it's a standard NCBI genetic code
 *            (i.e. with an NCBI transl_table number), also add a comment
 *            line at the top to document which transl_table it is, and the
 *            description line. This is an Easel extension. Other programs 
 *            that read NCBI genetic code files will probably not be able to 
 *            parse the Easel comment line, and for such programs you'll want
 *            <add_comment> to be FALSE.
 *
 * Returns:   <eslOK> on success.
 *
 * Throws:    <eslEWRITE> on a write failure, such as a disk running out of space.
 */
int
esl_gencode_Write(FILE *ofp, const ESL_GENCODE *gcode, int add_comment)
{
  char order[] = "TCAG";
  int  x,c;

  if (add_comment && gcode->transl_table > 0) 
    if ( fprintf(ofp, "# %d %s\n", 
		 gcode->transl_table, gcode->desc) < 0)             ESL_EXCEPTION_SYS(eslEWRITE, "genetic code write failed");

  
  if ( fprintf(ofp, "    AAs  = ")  < 0)                            ESL_EXCEPTION_SYS(eslEWRITE, "genetic code write failed");
  for (x = 0; x < 64; x++) {
    c =  16 * esl_abc_DigitizeSymbol(gcode->nt_abc, order[ x/16 ])     
        + 4 * esl_abc_DigitizeSymbol(gcode->nt_abc, order[ (x%16)/4 ]) 
        +     esl_abc_DigitizeSymbol(gcode->nt_abc, order[ x%4]);
    if (fputc( gcode->aa_abc->sym[gcode->basic[c]], ofp) < 0)       ESL_EXCEPTION_SYS(eslEWRITE, "genetic code write failed"); 
  }
  if ( fputc('\n', ofp) < 0)                                        ESL_EXCEPTION_SYS(eslEWRITE, "genetic code write failed");

  if ( fprintf(ofp, "  Starts = ")  < 0)                            ESL_EXCEPTION_SYS(eslEWRITE, "genetic code write failed");
  for (x = 0; x < 64; x++) {
    c =  16 * esl_abc_DigitizeSymbol(gcode->nt_abc, order[ x/16 ])     
        + 4 * esl_abc_DigitizeSymbol(gcode->nt_abc, order[ (x%16)/4 ]) 
        +     esl_abc_DigitizeSymbol(gcode->nt_abc, order[ x%4]);
    if (fputc( (gcode->is_initiator[c] ? 'M' : '-'), ofp) < 0)      ESL_EXCEPTION_SYS(eslEWRITE, "genetic code write failed");
  }
  if ( fputc('\n', ofp) < 0)                                        ESL_EXCEPTION_SYS(eslEWRITE, "genetic code write failed");

  if ( fprintf(ofp, "  Base1  = ")  < 0)                            ESL_EXCEPTION_SYS(eslEWRITE, "genetic code write failed");
  for (x = 0; x < 64; x++) if ( fputc( order[ x/16 ], ofp) < 0)     ESL_EXCEPTION_SYS(eslEWRITE, "genetic code write failed");
  if ( fputc('\n', ofp) < 0)                                        ESL_EXCEPTION_SYS(eslEWRITE, "genetic code write failed");

  if ( fprintf(ofp, "  Base2  = ")  < 0)                            ESL_EXCEPTION_SYS(eslEWRITE, "genetic code write failed");
  for (x = 0; x < 64; x++) if ( fputc( order[ (x%16)/4 ], ofp) < 0) ESL_EXCEPTION_SYS(eslEWRITE, "genetic code write failed");
  if ( fputc('\n', ofp) < 0)                                        ESL_EXCEPTION_SYS(eslEWRITE, "genetic code write failed");

  if ( fprintf(ofp, "  Base3  = ")  < 0)                            ESL_EXCEPTION_SYS(eslEWRITE, "genetic code write failed");
  for (x = 0; x < 64; x++) if ( fputc( order[ x%4 ], ofp) < 0)      ESL_EXCEPTION_SYS(eslEWRITE, "genetic code write failed");
  if ( fputc('\n', ofp) < 0)                                        ESL_EXCEPTION_SYS(eslEWRITE, "genetic code write failed");
  
  return eslOK;
}




/*****************************************************************
 * 4. DNA->protein digital translation, allowing ambiguity chars
 *****************************************************************/


/* Function:  esl_gencode_GetTranslation()
 * Synopsis:  Returns translation of a degenerate digital codon.
 *
 * Purpose:   Translate the digital DNA/RNA codon sequence starting at 
 *            pointer <dsqp> and return the digital amino acid code.
 *
 *            <dsqp> is a pointer into a digital sequence,
 *            not a complete digital sequence, so there are no sentinels.
 *            Also, caller must be sure that a full codon dsqp[0..2] exists
 *            at this location.
 *            
 *            Ambiguity codes are allowed in the DNA/RNA codon. If 
 *            the amino acid is unambiguous, despite codon ambiguity,
 *            the correct amino acid is still determined: for example,
 *            GGR translates as Gly, UUY as Phe, AUH as Ile. If 
 *            there is no single unambiguous amino acid translation, the codon
 *            is translated as X (unknown). 
 *            
 *            Other than X, no amino acid ambiguity code is
 *            returned. We do not, for example, decode SAR as Z (Q|E),
 *            MUH as J (I|L), or RAY as B (N|D), because the extra
 *            complexity needed to do this doesn't seem worthwhile.
 *
 * Returns:   digital amino acid code (0..19 or esl_abc_XGetUnknown()) in
 *            the protein alphabet.
 *
 * Throws:    (no abnormal error conditions)
 */
int
esl_gencode_GetTranslation(const ESL_GENCODE *gcode, ESL_DSQ *dsqp)
{
  int     codon;

  if (esl_abc_XIsCanonical(gcode->nt_abc, dsqp[0]) && esl_abc_XIsCanonical(gcode->nt_abc, dsqp[1]) && esl_abc_XIsCanonical(gcode->nt_abc, dsqp[2]))
    {
      codon = 16*dsqp[0] + 4*dsqp[1] + dsqp[2];
      return gcode->basic[codon];
    }
/* HMMER method of dealing with degneracies does not work for frameshift aware transation.
 * Changes here bring standard transation closer of frameshift aware transation. */
   else return gcode->aa_abc->Kp-3;

}

/* Function:  esl_gencode_IsInitiator()
 * Synopsis:  Returns TRUE if degenerate codon is an initiator
 *
 * Purpose:   Determine if all possible codons consistent with the 
 *            degenerate codon sequence starting at <dsqp> are
 *            all initiation codons; return TRUE if so, else FALSE.
 *
 *            For example, the standard code allows AUG|CUG|UUG 
 *            initiators. Given HUG, MUG, or YUG, we would return
 *            TRUE.
 *            
 *            Because stop codons never have the <is_initiator> flag,
 *            even if we used <esl_gencode_SetAnyInitiator()>, NNN
 *            will never be used to initiate an open reading frame,
 *            nor will other degenerate codons that are consistent
 *            with at least one stop. This is desirable: we don't want
 *            to call all-X ORFs across long stretches of N's that
 *            are prevalent in DNA sequence assemblies.
 *            
 *            Works fine on nondegenerate codons too, but if caller
 *            knows the codon is nondegenerate, it should simply
 *            test <gcode->is_initiator[0..63]> directly.
 *            
 *            <dsqp> is a pointer into a digital sequence, not 
 *            a digital sequence itself, so there are no sentinels:
 *            the codon is dsqp[0..2]. Moreover, caller must be
 *            sure that a full codon exists at this location;
 *            don't call this function at dsq[L-1] or dsq[L].
 *
 * Returns:   TRUE|FALSE
 */
int
esl_gencode_IsInitiator(const ESL_GENCODE *gcode, ESL_DSQ *dsqp)
{
  ESL_DSQ x, y, z;
  int     codon;
  int     ncodons = 0;

  /* Handle the canonical case (no degeneracies) even though it's
   * wasteful to call esl_gencode_IsInitiator() if there's no 
   * degeneracies.
   */
  if (esl_abc_XIsCanonical(gcode->nt_abc, dsqp[0]) && esl_abc_XIsCanonical(gcode->nt_abc, dsqp[1]) && esl_abc_XIsCanonical(gcode->nt_abc, dsqp[2]))
    {
      codon = 16*dsqp[0] + 4*dsqp[1] + dsqp[2];
      return gcode->is_initiator[codon];
    }

  /* Main case: if there's degeneracies then all possible
   * codons must be initiators to call the ambig codon an initiator.
   */
  for (x = 0; x < 4; x++)
    {
      if (! gcode->nt_abc->degen[dsqp[0]][x]) continue;
      for (y = 0; y < 4; y++)
	{
	  if (! gcode->nt_abc->degen[dsqp[1]][y]) continue;
	  for (z = 0; z < 4; z++)
	    {
	      if (! gcode->nt_abc->degen[dsqp[2]][z]) continue;
	      /* xyz is one possible basic codon included in the dsqp[3] degeneracy */
	      codon = x * 16 + y * 4 + z;
	      ncodons++;
	      if (! gcode->is_initiator[codon]) return FALSE;
	    }
	}
    }

  /* I can't imagine a degeneracy that doesn't correspond to at least one codon, 
   * but it creeps me out to leave the door open to this returning TRUE if it
   * hasn't seen any. Hence, <ncodons> test.
   */
  return (ncodons ? TRUE : FALSE); 
}


/*****************************************************************
 * 5. Functions for creating/destroying ESL_GENCODE_WORKSTATE
 *****************************************************************/
void
esl_gencode_WorkstateDestroy(ESL_GENCODE_WORKSTATE *wrk)
{
  int f;
  if (wrk)
    {
      for (f = 0; f < 3; f++) esl_sq_Destroy(wrk->psq[f]);

      if(wrk->orf_block != NULL)
      {
         esl_gencode_OrfBlockDestroy(wrk->orf_block);
         wrk->orf_block = NULL;
      }

      free(wrk);
    }
}

ESL_GENCODE_WORKSTATE *
esl_gencode_WorkstateCreate(ESL_GETOPTS *go, ESL_GENCODE *gcode)
{
  ESL_GENCODE_WORKSTATE *wrk = NULL;
  int    f;
  int    status;

  ESL_ALLOC(wrk, sizeof(ESL_GENCODE_WORKSTATE));

  for (f = 0; f < 3; f++)
    {
      wrk->psq[f]         = esl_sq_CreateDigital(gcode->aa_abc);
      wrk->psq[f]->dsq[0] = eslDSQ_SENTINEL;
      wrk->in_orf[f]      = FALSE;
	  wrk->degen_cnt[f]   = 0;
	  wrk->last_basic[f]  = 0;
      wrk->unk_cnt[f]     = 0;
    }

  wrk->apos             = 1;
  wrk->frame            = 0;
  wrk->codon            = 0;
  wrk->inval            = 0;
  wrk->is_revcomp       = FALSE;
  wrk->orfcount         = 0;

  wrk->orf_block           = NULL;

  wrk->do_plus          = TRUE;   /* esl-translate sets these from --strand */
  wrk->do_minus         = TRUE;
  wrk->using_initiators = ((esl_opt_GetBoolean(go, "-m") || esl_opt_GetBoolean(go, "-M")) ? TRUE : FALSE);
  wrk->minlen           = esl_opt_GetInteger(go, "-l");
  wrk->outfp            = stdout;
  wrk->outformat        = eslSQFILE_FASTA;

  return wrk;

 ERROR:
  esl_gencode_WorkstateDestroy(wrk);
  return NULL;
}

/*****************************************************************
 *  6. Functions for processing ORFs
 *****************************************************************/

/* Residue storage of an ORF block comes in chunks of at least this many bytes.
 * Kept small: when a block is created and freed for every query, 1 MB chunks
 * raised peak memory about 30%, and 512 kB chunks sometimes did; 64 kB to
 * 256 kB did not. */
#define eslORF_CHUNK (1 << 16)

/* Function:  esl_gencode_OrfBlockCreate()
 * Synopsis:  Create an empty block of ORFs.
 *
 * Purpose:   Create a block with room for <count> ORFs; it grows as needed.
 *
 * Returns:   the new block; <NULL> on allocation failure.
 */
ESL_ORF_BLOCK *
esl_gencode_OrfBlockCreate(int count)
{
  ESL_ORF_BLOCK *block = NULL;
  int            status;

  if (count < 1) count = 1;
  ESL_ALLOC(block, sizeof(ESL_ORF_BLOCK));
  block->list       = NULL;
  block->chunk      = NULL;
  block->chunkalloc = NULL;
  block->count      = 0;
  block->listSize   = count;
  block->nchunks    = 0;
  block->cur        = 0;
  block->used       = 0;

  ESL_ALLOC(block->list,       sizeof(ESL_ORF)   * count);
  ESL_ALLOC(block->chunk,      sizeof(ESL_DSQ *));
  ESL_ALLOC(block->chunkalloc, sizeof(int64_t));
  block->chunk[0] = NULL;
  ESL_ALLOC(block->chunk[0],   sizeof(ESL_DSQ) * eslORF_CHUNK);
  block->chunkalloc[0] = eslORF_CHUNK;
  block->nchunks       = 1;
  return block;

 ERROR:
  esl_gencode_OrfBlockDestroy(block);
  return NULL;
}

/* Function:  esl_gencode_OrfBlockReuse()
 * Synopsis:  Empty a block of ORFs, keeping its memory.
 */
void
esl_gencode_OrfBlockReuse(ESL_ORF_BLOCK *block)
{
  block->count = 0;
  block->cur   = 0;
  block->used  = 0;
}

/* Function:  esl_gencode_OrfBlockDestroy()
 * Synopsis:  Free a block of ORFs.
 */
void
esl_gencode_OrfBlockDestroy(ESL_ORF_BLOCK *block)
{
  int c;

  if (block == NULL) return;
  if (block->chunk != NULL)
    for (c = 0; c < block->nchunks; c++) free(block->chunk[c]);
  free(block->chunk);
  free(block->chunkalloc);
  free(block->list);
  free(block);
}

/* orf_block_add()
 * Add the finished ORF <psq> to <block>.
 */
static int
orf_block_add(ESL_ORF_BLOCK *block, const ESL_SQ *psq)
{
  ESL_ORF *orf;
  int64_t  nbytes = psq->n + 2;   /* residues and the two sentinels */
  int      status;

  if (block->count == block->listSize)
    {
      ESL_REALLOC(block->list, sizeof(ESL_ORF) * block->listSize * 2);
      block->listSize *= 2;
    }

  if (block->used + nbytes > block->chunkalloc[block->cur])
    { /* move to the next chunk. Chunks after <cur> hold no ORFs, so one of them can be created or resized */
      int next = (block->used > 0 ? block->cur + 1 : block->cur);
      if (next == block->nchunks)
        {
          ESL_REALLOC(block->chunk,      sizeof(ESL_DSQ *) * (block->nchunks + 1));
          ESL_REALLOC(block->chunkalloc, sizeof(int64_t)   * (block->nchunks + 1));
          block->chunk[next]      = NULL;
          block->chunkalloc[next] = 0;
          block->nchunks++;
        }
      if (block->chunkalloc[next] < nbytes)
        {
          int64_t newalloc = ESL_MAX(nbytes, eslORF_CHUNK);
          ESL_REALLOC(block->chunk[next], sizeof(ESL_DSQ) * newalloc);
          block->chunkalloc[next] = newalloc;
        }
      block->cur  = next;
      block->used = 0;
    }

  orf        = block->list + block->count;
  orf->dsq   = block->chunk[block->cur] + block->used;
  memcpy(orf->dsq, psq->dsq, sizeof(ESL_DSQ) * nbytes);
  orf->n     = psq->n;
  orf->start = psq->start;
  orf->end   = psq->end;
  block->used += nbytes;
  block->count++;
  return eslOK;

 ERROR:
  return status;
}

int
esl_gencode_ProcessOrf(ESL_GENCODE_WORKSTATE *wrk, ESL_SQ *sq)
{

  int              status   = eslOK;
  int              named    = FALSE;   /* TRUE if <psq> was given a name and description for output */
  ESL_SQ *psq = wrk->psq[wrk->frame];
  psq->end = (wrk->is_revcomp ? wrk->apos+1 : wrk->apos-1);
  if (wrk->in_orf[wrk->frame] && psq->n >= wrk->minlen)
    {
      wrk->orfcount++;
      if (psq->n+2 > psq->salloc)
        esl_sq_Grow(psq, /*opt_nsafe=*/NULL);
      psq->dsq[1+psq->n] = eslDSQ_SENTINEL;

      if (wrk->orf_block == NULL) {  /* esl-translate: name and description go to FASTA output */
        esl_sq_FormatName(psq, "orf%d", wrk->orfcount);
        esl_sq_FormatDesc(psq, "source=%s coords=%" PRId64 "..%" PRId64 " length=%" PRId64 " frame=%d desc=%s", psq->source, psq->start, psq->end, psq->n, wrk->frame + 1 + (wrk->is_revcomp ? 3 : 0), sq->desc);
        named = TRUE;
      }
      /* if we do not have a block to write ORFs to then write ORFs to file */
      if (wrk->orf_block == NULL)
      {
        esl_sqio_Write(wrk->outfp, psq, wrk->outformat, /*sq ssi offset update=*/FALSE);
      }
      else
      {
        if ((status = orf_block_add(wrk->orf_block, psq)) != eslOK) ESL_XEXCEPTION(eslEMEM, "Cannot add to the ORF block");
      }
    }

  /* Ready <psq> for the next ORF. Unless it was named for output above, only
   * its residues and coordinates have changed since it was last reset, and
   * its source is still the one esl_gencode_ProcessStart() set.
   */
  if (named)
    {
      esl_sq_Reuse(psq);
      esl_sq_SetSource(psq, sq->name);
    }
  else
    {
      psq->dsq[1] = eslDSQ_SENTINEL;
      psq->n      = 0;
      psq->start  = 0;
      psq->end    = 0;
    }
  wrk->in_orf[wrk->frame] = FALSE;

 ERROR:
  return status;
}

/* process_start()
 * Initialize <wrk> to translate the residues <dsq[1..]>, which lie on
 * one strand of <sq>. <apos> is the coordinate of <dsq[1]>, counted
 * on <sq> as esl_gencode_ProcessStart() counts it.
 */
static void
process_start(ESL_GENCODE *gcode, ESL_GENCODE_WORKSTATE *wrk, ESL_SQ *sq, const ESL_DSQ *dsq, int apos)
{
  int f;

  for (f = 0; f < 3; f++)
    {
      esl_sq_SetSource(wrk->psq[f], sq->name);
      wrk->in_orf[f]     = FALSE;
      wrk->degen_cnt[f]  = 0;
      wrk->last_basic[f] = 0;
      wrk->unk_cnt[f]    = 0;
    }
  wrk->frame      = 0;
  wrk->codon      = 0;
  wrk->inval      = 0;
  wrk->is_revcomp = (sq->end > sq->start ? FALSE : TRUE  );   // this test fails for seqs of length 1, but we know that L>=3
  wrk->apos       = apos;

  if (esl_abc_XIsCanonical(gcode->nt_abc, dsq[1])) wrk->codon += 4 * dsq[1]; else wrk->inval = 1;
  if (esl_abc_XIsCanonical(gcode->nt_abc, dsq[2])) wrk->codon +=     dsq[2]; else wrk->inval = 2;
}

void
esl_gencode_ProcessStart(ESL_GENCODE *gcode, ESL_GENCODE_WORKSTATE *wrk, ESL_SQ *sq)
{
  ESL_DASSERT1(( sq->n >= 3 ));
  process_start(gcode, wrk, sq, sq->dsq, (sq->end > sq->start ? 1 : sq->L));
}


/* process_piece()
 * Translate the residues <dsq[1..n]> of <sq>, continuing from the
 * state in <wrk>.
 */
static int
process_piece(ESL_GENCODE *gcode, ESL_GENCODE_WORKSTATE *wrk, ESL_SQ *sq, const ESL_DSQ *dsq, int64_t n)
{
  ESL_DSQ  aa;
  int      rpos;
  ESL_SQ  *psq[3];
  int      frame;

  psq[0] = wrk->psq[0];
  psq[1] = wrk->psq[1];
  psq[2] = wrk->psq[2];
  frame  = wrk->frame;

  for (rpos = 1; rpos <= n-2; rpos++)
    {
      wrk->codon = (wrk->codon * 4) & 63;

      if   ( esl_abc_XIsCanonical(gcode->nt_abc, dsq[rpos+2])) wrk->codon += dsq[rpos+2];
      else wrk->inval = 3;

      /* Translate the current codon starting at <pos>;
       * see if it's an acceptable initiator
       */
      if (wrk->inval > 0) // degenerate codon: always translates to X
      {
        int has_unk = (   esl_abc_XIsUnknown(gcode->nt_abc, dsq[rpos])
                       || esl_abc_XIsUnknown(gcode->nt_abc, dsq[rpos+1])
                       || esl_abc_XIsUnknown(gcode->nt_abc, dsq[rpos+2]));

        aa = gcode->aa_abc->Kp - 3;  // X: codon contains non-canonical base, result is always unknown
        wrk->degen_cnt[frame]++;
        wrk->unk_cnt[frame] = (has_unk ? wrk->unk_cnt[frame] + 1 : 0);
        if (! wrk->in_orf[frame]
            && ! has_unk
            && esl_gencode_IsInitiator(gcode, (ESL_DSQ *) dsq+rpos))
          {
            if (wrk->using_initiators) aa = esl_abc_DigitizeSymbol(gcode->aa_abc, 'M');
            psq[frame]->start  = wrk->apos;
            wrk->in_orf[frame] = TRUE;
          }
        wrk->inval--;
      }
      else
      {
        aa = gcode->basic[wrk->codon];                             // If we know the digitized codon has no degeneracy, translation is a simple lookup
        wrk->degen_cnt[frame]  = 0;
        wrk->unk_cnt[frame]    = 0;
        wrk->last_basic[frame] = 1 + psq[frame]->n;
        if (gcode->is_initiator[wrk->codon] && ! wrk->in_orf[frame])
          {
            if (wrk->using_initiators)  // If we're using initiation codons, initial codon translates to M even if it's something like UUG or CUG
              aa = esl_abc_DigitizeSymbol(gcode->aa_abc, 'M');
            psq[frame]->start  = wrk->apos;
            wrk->in_orf[frame] = TRUE;
          }
      }

      /* Stop codon: deal with this ORF sequence and reinitiate */
      if ( esl_abc_XIsNonresidue(gcode->aa_abc, aa))
      { 
		wrk->degen_cnt[frame]  = 0;
		wrk->last_basic[frame] = 0;
		wrk->frame = frame; 
		esl_gencode_ProcessOrf(wrk, sq); frame = wrk->frame; }

      /* Otherwise: we have a residue. If we're in an orf (if we've
       * seen a suitable initiator), add this residue, reallocating as needed.
       */
      if (wrk->in_orf[frame])
      {
        if (psq[frame]->n + 2 > psq[frame]->salloc)
          esl_sq_Grow(psq[frame], /*opt_nsafe=*/NULL);
        psq[frame]->dsq[1 + psq[frame]->n] = aa;
        if(wrk->degen_cnt[frame] > eslGENCODE_MAXDEGEN) {
          psq[frame]->n = wrk->last_basic[frame];
		  wrk->degen_cnt[frame]  = 0;
		  wrk->last_basic[frame] = 0;
          wrk->frame = frame;
          esl_gencode_ProcessOrf(wrk, sq);
          frame = wrk->frame;          
        }
        else psq[frame]->n++;
      }

      /* After more than eslGENCODE_MAXDEGEN codons in a row with an
       * unknown base, any ORF in this frame has ended and none can begin
       * inside the run. Starting the degenerate-codon counts over makes
       * the frame's state independent of where translation started.
       */
      if (wrk->unk_cnt[frame] > eslGENCODE_MAXDEGEN)
      {
        ESL_DASSERT1(( ! wrk->in_orf[frame] ));
        wrk->degen_cnt[frame]  = 0;
        wrk->last_basic[frame] = 0;
      }

      /* Advance +1 */
      if (wrk->is_revcomp) wrk->apos--; else wrk->apos++;
      if (++frame == 3) frame = 0;
    }
  wrk->frame = frame;
  return eslOK;
}

int
esl_gencode_ProcessPiece(ESL_GENCODE *gcode, ESL_GENCODE_WORKSTATE *wrk, ESL_SQ *sq)
{
  return process_piece(gcode, wrk, sq, sq->dsq, sq->n);
}


/* process_end()
 * Terminate the ORFs still growing in all three frames.
 */
static int
process_end(ESL_GENCODE_WORKSTATE *wrk, ESL_SQ *sq)
{
  int f;

  for (f = 0; f < 3; f++) // f counts 0..2, but it is *not* the <frame> index; <frame> is stateful
    {
      esl_gencode_ProcessOrf(wrk, sq);
      if (wrk->is_revcomp) wrk->apos--; else wrk->apos++;
      wrk->frame = (wrk->frame + 1) % 3;
    }
  return eslOK;
}

int
esl_gencode_ProcessEnd(ESL_GENCODE_WORKSTATE *wrk, ESL_SQ *sq)
{
  /* Done with the sequence. Now terminate all the orfs we were working on.
   * <apos> is sitting at L-1 (or 2, if revcomp) and we're in some <frame>
   * there.
   */
  ESL_DASSERT1(( (wrk->is_revcomp && wrk->apos == 2) || (! wrk->is_revcomp && wrk->apos == sq->L-1) ));
  return process_end(wrk, sq);
}


/* Function:  esl_gencode_FindRestart()
 * Synopsis:  Find where to start translating so that ORFs crossing a point are whole.
 *
 * Purpose:   Look back from position <E> of the nucleotide sequence
 *            <dsq>, no further than position <lo>, for the closest
 *            reset in each of the six frames: three on the top strand
 *            and three on the bottom strand, read on <dsq> by the
 *            position of a codon's first base mod 3. A reset is a stop
 *            codon in <gcode>, or more than eslGENCODE_MAXDEGEN
 *            consecutive codons that each contain an unknown base, and
 *            it must lie entirely at or before <E>.
 *
 *            In <reset[f]>, return the position of the first base of
 *            the reset in frame <f> = <strand*3 + (codon position mod
 *            3)> (strand 0 = top, 1 = bottom), or -1 if the frame has
 *            no reset in <lo..E>. For a top-strand ORF the codon
 *            position is its <start>; for a bottom-strand ORF,
 *            <start-2>.
 *
 *            In <*ret_p>, return the leftmost reset, or <lo> if a frame
 *            has none. Translating both strands from <*ret_p> gives the
 *            same ORFs to the right of the reset in each frame as
 *            translating from the start of the sequence, so every ORF
 *            that extends past <E> is translated whole.
 *
 *            On the bottom strand, translation of a window that ends
 *            at <E> meets the same resets first, so <reset[3..5]> also
 *            mark where that window's own translation of each bottom
 *            frame stops depending on what lies past <E>.
 *
 * Args:      gcode       - genetic code
 *            dsq         - digital nucleotide sequence, top strand
 *            lo          - leftmost position to look at, >= 1
 *            E           - position to look back from
 *            reset       - RETURN: reset in each frame, or -1; caller provides [6]
 *            ret_p       - RETURN: where to start translating
 *
 * Returns:   <eslOK>.
 */
int
esl_gencode_FindRestart(const ESL_GENCODE *gcode, const ESL_DSQ *dsq, int64_t lo, int64_t E, int64_t *reset, int64_t *ret_p)
{
  int8_t  stop_top[64];   // codon c is a stop on the top strand
  int8_t  stop_bot[64];   // codon c, read on the bottom strand, is a stop
  int     unk[3] = { 0, 0, 0 };
  int     nfound = 0;
  int64_t p, t;
  int     c, f, ph;

  for (c = 0; c < 64; c++)
    {
      int rc = 16 * (3 - c % 4) + 4 * (3 - (c / 4) % 4) + (3 - c / 16);
      stop_top[c] = esl_abc_XIsNonresidue(gcode->aa_abc, gcode->basic[c]);
      stop_bot[c] = esl_abc_XIsNonresidue(gcode->aa_abc, gcode->basic[rc]);
    }
  for (f = 0; f < 6; f++) reset[f] = -1;

  for (t = E - 2; t >= lo && nfound < 6; t--)
    {
      ph = t % 3;
      if (esl_abc_XIsCanonical(gcode->nt_abc, dsq[t])   &&
          esl_abc_XIsCanonical(gcode->nt_abc, dsq[t+1]) &&
          esl_abc_XIsCanonical(gcode->nt_abc, dsq[t+2]))
        {
          c = 16 * dsq[t] + 4 * dsq[t+1] + dsq[t+2];
          unk[ph] = 0;
          if (reset[ph]   < 0 && stop_top[c]) { reset[ph]   = t; nfound++; }
          if (reset[3+ph] < 0 && stop_bot[c]) { reset[3+ph] = t; nfound++; }
        }
      else
        {
          if (esl_abc_XIsUnknown(gcode->nt_abc, dsq[t])   ||
              esl_abc_XIsUnknown(gcode->nt_abc, dsq[t+1]) ||
              esl_abc_XIsUnknown(gcode->nt_abc, dsq[t+2])) unk[ph]++;
          else                                             unk[ph] = 0;

          if (unk[ph] > eslGENCODE_MAXDEGEN)
            {
              if (reset[ph]   < 0) { reset[ph]   = t; nfound++; }
              if (reset[3+ph] < 0) { reset[3+ph] = t; nfound++; }
            }
        }
    }

  p = E;
  for (f = 0; f < 6; f++)
    {
      if      (reset[f] < 0) p = lo;
      else if (reset[f] < p) p = reset[f];
    }
  *ret_p = p;
  return eslOK;
}


/* Function:  esl_gencode_ProcessRange()
 * Synopsis:  Translate part of a nucleotide sequence.
 *
 * Purpose:   Translate residues <i..j> of <sq> in all three frames, as
 *            ProcessStart(), ProcessPiece() and ProcessEnd() would
 *            translate a sequence that consisted of just those
 *            residues. ORF coordinates are positions in all of <sq>,
 *            the same as when the whole of <sq> is translated. <sq>
 *            is the top strand, or a reverse-complemented copy (end <
 *            start); <i> and <j> index its residues in either case.
 *
 * Args:      gcode - genetic code
 *            wrk   - translation workstate
 *            sq    - digital nucleotide sequence, with <sq->L> set
 *            i, j  - first and last residue to translate, 1 <= i, j-i >= 2, j <= sq->n
 *
 * Returns:   <eslOK> on success.
 *
 * Throws:    <eslEMEM> on allocation failure.
 */
int
esl_gencode_ProcessRange(ESL_GENCODE *gcode, ESL_GENCODE_WORKSTATE *wrk, ESL_SQ *sq, int64_t i, int64_t j)
{
  int status;

  ESL_DASSERT1(( i >= 1 && j - i >= 2 && j <= sq->n ));
  process_start(gcode, wrk, sq, sq->dsq + i - 1, (sq->end > sq->start ? i : sq->L - i + 1));
  if ((status = process_piece(gcode, wrk, sq, sq->dsq + i - 1, j - i + 1)) != eslOK) return status;
  return process_end(wrk, sq);
}


/*****************************************************************
 * 7. Reading and translating long sequences in windows
 *****************************************************************/

/* Function:  esl_gencode_CarryCreate()
 * Synopsis:  Create the state esl_gencode_ReadBlock() carries between blocks.
 *
 * Purpose:   Create an <ESL_GENCODE_CARRY> for reading a nucleotide
 *            sequence file in alphabet <nt_abc> from its start.
 *
 * Returns:   the new carry, or NULL on allocation failure.
 */
ESL_GENCODE_CARRY *
esl_gencode_CarryCreate(const ESL_ALPHABET *nt_abc)
{
  ESL_GENCODE_CARRY *carry = NULL;
  int                f;
  int                status;

  ESL_ALLOC(carry, sizeof(ESL_GENCODE_CARRY));
  carry->nseqs          = 0;
  carry->window         = NULL;
  carry->complete       = TRUE;
  carry->C              = 0;
  carry->trans_start    = 0;
  carry->prev_trans_end = 0;
  for (f = 0; f < 3; f++) carry->bot_lo[f] = 0;

  if ((carry->window = esl_sq_CreateDigital(nt_abc)) == NULL) goto ERROR;
  return carry;

 ERROR:
  esl_gencode_CarryDestroy(carry);
  return NULL;
}

/* Function:  esl_gencode_CarryDestroy()
 * Synopsis:  Free an <ESL_GENCODE_CARRY>.
 */
void
esl_gencode_CarryDestroy(ESL_GENCODE_CARRY *carry)
{
  if (carry == NULL) return;
  esl_sq_Destroy(carry->window);
  free(carry);
}

/* Function:  esl_gencode_ReadBlock()
 * Synopsis:  Read the next block of windows, and where each is translated.
 *
 * Purpose:   Read the next block of nucleotide sequence windows from
 *            <sqfp> into <block>, as esl_sqio_ReadBlock() does with
 *            <max_residues> and <margin> for long targets, and set
 *            each window's bounds in <bounds[0..block->count-1]>:
 *            which part of it is translated and which of its ORFs it
 *            owns (see <ESL_GENCODE_BOUNDS>). Translating every window
 *            with esl_gencode_ProcessWindow() then gives each ORF of
 *            the file once, wherever the windows were cut.
 *
 *            A window that continues into the next block owns its
 *            sequence up to <trans_end>, <margin> residues before its
 *            last base; the <margin> residues past <trans_end> are
 *            context for the caller. The next window starts
 *            translating at the leftmost of the closest resets before
 *            <trans_end> in the six frames (esl_gencode_FindRestart(),
 *            looking back no further than eslGENCODE_RESTART_CAP), so
 *            every ORF that crosses <trans_end> is whole in it, and it
 *            keeps <margin> more residues before that.
 *
 *            Windows are numbered in <idx>, a window that continues a
 *            sequence keeping that sequence's number, starting from
 *            the sequences already read; <block->first_seqidx> is the
 *            first window's number.
 *
 *            <carry> holds what the next call needs: create it with
 *            esl_gencode_CarryCreate() before the first block, and
 *            pass the same carry for every block of the file. The
 *            block may be a different one each time.
 *
 * Args:      gcode        - genetic code
 *            sqfp         - open digital nucleotide sequence file
 *            carry        - state carried from block to block
 *            block        - block to read into
 *            bounds       - RETURN: each window's bounds; caller provides <block->listSize>
 *            max_residues - residues to read in the block
 *            margin       - residues of context past each window's own part
 *
 * Returns:   the status of esl_sqio_ReadBlock(): <eslOK>, <eslEOF> when
 *            no sequence is left, or <eslEFORMAT> on a parse error.
 *
 * Throws:    <eslEMEM> on allocation failure.
 */
int
esl_gencode_ReadBlock(const ESL_GENCODE *gcode, ESL_SQFILE *sqfp, ESL_GENCODE_CARRY *carry, ESL_SQ_BLOCK *block,
                      ESL_GENCODE_BOUNDS *bounds, int max_residues, int margin)
{
  int64_t reset[6], restart, own_end;
  int     i, f;
  int     status, rstatus;

  /* Read the block. A sequence the last block cut continues from the
   * carried window, keeping its overlap. */
  block->complete = carry->complete;
  if (! carry->complete) {
    if ((status = esl_sq_Copy(carry->window, block->list)) != eslOK) return status;
    block->list->C = (block->list->n < carry->C) ? block->list->n : carry->C;
  }
  rstatus = esl_sqio_ReadBlock(sqfp, block, max_residues, -1, FALSE, TRUE, margin);

  /* Number the windows. A window that continues a sequence keeps that
   * sequence's number. */
  block->first_seqidx = carry->nseqs;
  for (i = 0; i < block->count; i++) block->list[i].idx = carry->nseqs + i;
  carry->nseqs += block->count - (block->complete ? 0 : 1);

  /* Each window's bounds. */
  for (i = 0; i < block->count; i++) {
    ESL_SQ             *w  = block->list + i;
    ESL_GENCODE_BOUNDS *wn = bounds + i;

    /* Where it starts: from the carry if it continues the last window of
     * the previous block, else from the start of its sequence. */
    if (i == 0 && w->C > 0) {
      wn->trans_start    = carry->trans_start;
      wn->prev_trans_end = carry->prev_trans_end;
      for (f = 0; f < 3; f++) wn->bot_lo[f] = carry->bot_lo[f];
    } else {
      wn->trans_start    = w->start;
      wn->prev_trans_end = 0;
      for (f = 0; f < 3; f++) wn->bot_lo[f] = 0;
    }

    /* Where it ends: at the end of its sequence, or, if it continues into
     * the next block, <margin> residues before its last base, with the
     * carry set from the closest restart in each frame. */
    if (i < block->count-1 || block->complete) {
      wn->trans_end  = w->end;
      wn->at_seq_end = TRUE;
      for (f = 0; f < 3; f++) { wn->top_nostop[f] = FALSE; wn->bot_hi[f] = w->end; }
    } else {
      int64_t lookback = ESL_MAX(1, w->n - margin - eslGENCODE_RESTART_CAP + 1);
      int     seqstart = (w->start == 1 && lookback == 1);   /* looked back to the start of the sequence */

      own_end = w->n - margin;                                /* in window positions */
      esl_gencode_FindRestart(gcode, w->dsq, lookback, own_end, reset, &restart);
      wn->trans_end  = w->start + own_end - 1;
      wn->at_seq_end = FALSE;
      for (f = 0; f < 3; f++) {
        int ph = (w->start + f - 1) % 3;
        wn->top_nostop[ph] = (reset[f] < 0 && ! seqstart);
        if      (reset[3+f] >= 0) wn->bot_hi[ph] = w->start + reset[3+f] - 1;
        else if (seqstart)        wn->bot_hi[ph] = 0;
        else                      wn->bot_hi[ph] = wn->trans_end;
      }

      carry->C              = w->n - ESL_MAX(1, restart - margin) + 1;
      carry->trans_start    = w->start + restart - 1;
      carry->prev_trans_end = wn->trans_end;
      for (f = 0; f < 3; f++) carry->bot_lo[f] = wn->bot_hi[f];
    }
  }

  /* Keep the last window for the next block if it continues. */
  carry->complete = block->complete;
  if (! block->complete && block->count > 0)
    if ((status = esl_sq_Copy(block->list + (block->count - 1), carry->window)) != eslOK) return status;
  return rstatus;
}

/* keep_owned()
 * Keep only the ORFs <ob>->list[first..] that their window owns (see
 * ESL_GENCODE_BOUNDS, the window's bounds <wn>); <wstart> is the window's
 * first position on its sequence, and <bottom> says which strand the ORFs
 * are on. The kept ORFs move down over the dropped ones and the list
 * shrinks; their residues stay where they are.
 */
static void
keep_owned(ESL_ORF_BLOCK *ob, int first, const ESL_GENCODE_BOUNDS *wn, int64_t wstart, int bottom)
{
  const ESL_ORF *o;
  int64_t        start, anchor;
  int            i, ph, keep;
  int            n = first;

  for (i = first; i < ob->count; i++) {
    o     = ob->list + i;
    start = wstart + o->start - 1;

    /* Top strand: owned if the last base of the codon after the ORF lies in
     * (prev_trans_end, trans_end], or past trans_end when the window reaches
     * its sequence's end or the ORF's frame has no stop within the cap. */
    if (! bottom) {
      anchor = wstart + o->end - 1 + 3;
      keep   = (anchor > wn->prev_trans_end && (anchor <= wn->trans_end || wn->at_seq_end || wn->top_nostop[start % 3]));
    }

    /* Bottom strand: owned if the ORF's start lies in (bot_lo, bot_hi] for
     * its frame, (start - 2) mod 3. */
    else {
      ph   = (start + 1) % 3;
      keep = (start > wn->bot_lo[ph] && start <= wn->bot_hi[ph]);
    }

    if (keep) ob->list[n++] = *o;
  }
  ob->count = n;
}

/* Function:  esl_gencode_ProcessWindow()
 * Synopsis:  Translate a window, keeping the ORFs it owns.
 *
 * Purpose:   Translate the part of window <sq> that its bounds <bounds>
 *            (from esl_gencode_ReadBlock()) give it, adding to
 *            <wrk->orf_block> only the ORFs the window owns. <sq> is
 *            the window as read, for the top strand, or a
 *            reverse-complemented copy of it (end < start), for the
 *            bottom strand; the bottom strand is translated over the
 *            mirrored part. ORF coordinates are positions in the
 *            window, as esl_gencode_ProcessRange() gives them.
 *
 * Args:      gcode  - genetic code
 *            wrk    - translation workstate; ORFs are added to <wrk->orf_block>
 *            sq     - the window, or its reverse complement, with <sq->L> equal to <sq->n>
 *            bounds - the window's bounds
 *
 * Returns:   <eslOK> on success.
 *
 * Throws:    <eslEMEM> on allocation failure.
 */
int
esl_gencode_ProcessWindow(ESL_GENCODE *gcode, ESL_GENCODE_WORKSTATE *wrk, ESL_SQ *sq, const ESL_GENCODE_BOUNDS *bounds)
{
  int     bottom = (sq->end < sq->start);
  int64_t wstart = (bottom ? sq->end : sq->start);      /* the window's first position on its sequence */
  int64_t tbeg   = bounds->trans_start - wstart + 1;     /* translated part, in window positions */
  int64_t tend   = bounds->trans_end   - wstart + 1;
  int     first  = wrk->orf_block->count;
  int     status;

  /* A part shorter than a codon has no ORFs. */
  if (tend - tbeg >= 2) {
    if (! bottom) status = esl_gencode_ProcessRange(gcode, wrk, sq, tbeg, tend);
    else          status = esl_gencode_ProcessRange(gcode, wrk, sq, sq->n - tend + 1, sq->n - tbeg + 1);
    if (status != eslOK) return status;
  }

  keep_owned(wrk->orf_block, first, bounds, wstart, bottom);
  return eslOK;
}


/*****************************************************************
 * 8. Debugging/development utilities
 *****************************************************************/ 

/* Function:  esl_gencode_DecodeDigicodon()
 * Synopsis:  Convert digital codon code 0..63 to a text string
 *
 * Purpose:   Routines in the gencode module encode unambiguous codons
 *            as an index 0..63, by 16 x_0 + 4 x_1 + x_2.  Convert
 *            <digicodon> (an index 0..63) to a NUL-terminated codon
 *            string in <codon>, where caller provides allocated space
 *            for the <codon> string for at least 4 characters.
 *            
 * Returns:   <codon> ptr itself; this allows <esl_gencode_DecodeDigicodon()>
 *            to be called directly as a function in printf() arguments, 
 *            for example.
 */
char *
esl_gencode_DecodeDigicodon(const ESL_GENCODE *gcode, int digicodon, char *codon)
{
  codon[0] = gcode->nt_abc->sym[ digicodon / 16 ];
  codon[1] = gcode->nt_abc->sym[ (digicodon % 16) / 4 ];
  codon[2] = gcode->nt_abc->sym[ digicodon % 4 ];
  codon[3] = '\0';
  return codon;
}


/* Function:  esl_gencode_DumpAltCodeTable()
 * Synopsis:  Dump a table of available alternative genetic codes
 *
 * Purpose:   Write a table of the available options for alternative
 *            genetic codes: the NCBI transl_table index number and a
 *            brief description for each.
 *            
 *            Main use of this function is to format help messages,
 *            listing what the options for transl_table indices are.
 */
int
esl_gencode_DumpAltCodeTable(FILE *ofp)
{
  int ntables = sizeof(esl_transl_tables) / sizeof(ESL_GENCODE);
  int t;

  fprintf(ofp, "id  description\n");
  fprintf(ofp, "--- -----------------------------------\n");
  for (t = 0; t < ntables; t++)
    fprintf(ofp, "%3d %s\n", esl_transl_tables[t].transl_table, esl_transl_tables[t].desc);
  return eslOK;
}
  

/* Function:  esl_gencode_Compare()
 * Synopsis:  Compare two genetic codes for equality.
 *
 * Purpose:   Compare the two genetic codes <gc1> and <gc2>. Return 
 *            <eslOK> if they are identical, <eslFAIL> if they differ.
 */
int 
esl_gencode_Compare(const ESL_GENCODE *gc1, const ESL_GENCODE *gc2, int metadata_too)
{
  int x;


  if (gc1->nt_abc->type != gc2->nt_abc->type) return eslFAIL;
  if (gc1->aa_abc->type != gc2->aa_abc->type) return eslFAIL;

  if (metadata_too) {
    if (gc1->transl_table != gc2->transl_table) return eslFAIL;
    if (strcmp(gc1->desc, gc2->desc) != 0)      return eslFAIL;
  }

  for (x = 0; x < 64; x++)
    {
      if (gc1->basic[x]        != gc2->basic[x])        return eslFAIL;
      if (gc1->is_initiator[x] != gc2->is_initiator[x]) return eslFAIL;
    }
  return eslOK;
}


/*****************************************************************
 * 9. Unit tests
 *****************************************************************/
#ifdef eslGENCODE_TESTDRIVE

static void
utest_ReadWrite(void)
{
  char msg[]             = "esl_gencode :: Read/Write unit test failed";
  char tmpfile[16]       = "esltmpXXXXXX";
  int  ntables           = sizeof(esl_transl_tables) / sizeof(ESL_GENCODE);
  ESL_ALPHABET   *nt_abc = esl_alphabet_Create(eslDNA);
  ESL_ALPHABET   *aa_abc = esl_alphabet_Create(eslAMINO);
  ESL_GENCODE    *gc1    = NULL;
  ESL_GENCODE    *gc2    = NULL;
  FILE           *ofp    = NULL;
  ESL_FILEPARSER *efp    = NULL;
  int  t;

  for (t = 0; t < ntables; t++)
    {
      strcpy(tmpfile, "esltmpXXXXXX");
      if ( (gc1 = esl_gencode_Create(nt_abc, aa_abc))              == NULL)  esl_fatal(msg);
      if ( esl_gencode_Set(gc1, esl_transl_tables[t].transl_table) != eslOK) esl_fatal(msg);

      if ( esl_tmpfile_named(tmpfile, &ofp)                        != eslOK) esl_fatal(msg);
      if ( esl_gencode_Write(ofp, gc1, /*add_comment=*/TRUE)       != eslOK) esl_fatal(msg);
      fclose(ofp);			

      if ( esl_fileparser_Open(tmpfile, /*envvar=*/NULL, &efp)     != eslOK) esl_fatal(msg);
      if ( esl_gencode_Read(efp, nt_abc, aa_abc, &gc2)             != eslOK) esl_fatal(msg);
      if ( esl_gencode_Compare(gc1, gc2, /*metadata_too=*/FALSE)   != eslOK) esl_fatal(msg);  // _Read() does not read the metadata (transl_table, desc)

      esl_gencode_Destroy(gc1);
      esl_gencode_Destroy(gc2);
      esl_fileparser_Close(efp);
      remove(tmpfile);  
    }
  esl_alphabet_Destroy(nt_abc);
  esl_alphabet_Destroy(aa_abc);
}


/* utest_Windows()
 * Translating a sequence window by window, each window starting where
 * esl_gencode_FindRestart() says, and keeping each ORF only in the
 * window that owns it, must give exactly the ORFs of translating the
 * whole sequence at once.
 *
 * A window ending at E owns a top-strand ORF if the last base of the
 * codon after it (end+3) lies after the previous window's end and at
 * or before E. It owns a bottom-strand ORF if the ORF's start lies
 * after the previous window's reset in its frame and before its own;
 * past the reset, the window's translation depends on sequence it
 * doesn't have. A frame with no reset back to the start of the
 * sequence has its boundary at 0.
 */
static int
utest_orfcmp(const void *a, const void *b)
{
  const ESL_ORF *x = a, *y = b;
  if (x->start != y->start) return (x->start < y->start ? -1 : 1);
  if (x->end   != y->end)   return (x->end   < y->end   ? -1 : 1);
  return 0;
}

static void
utest_Windows(ESL_RANDOMNESS *rng, ESL_GENCODE_WORKSTATE *wrk, ESL_GENCODE *gcode)
{
  char           msg[]  = "esl_gencode :: windowed translation unit test failed";
  const char    *sym    = "ACGTACGTACGTACGTACGTRY";
  ESL_ORF_BLOCK *whole  = esl_gencode_OrfBlockCreate(16);
  ESL_ORF_BLOCK *win    = esl_gencode_OrfBlockCreate(16);
  ESL_ORF_BLOCK *kept   = esl_gencode_OrfBlockCreate(16);
  int            ntrials = 200;
  int            t, strand, k;

  for (t = 0; t < ntrials; t++)
    {
      int64_t L   = 200 + esl_rnd_Roll(rng, 5000);
      int64_t inf = L + 10;
      char   *seq = NULL;
      ESL_SQ *sq[2];
      int64_t x;

      /* random sequence with occasional N runs, some of them long */
      if ((seq = malloc(L+1)) == NULL) esl_fatal(msg);
      for (x = 0; x < L; x++) seq[x] = (esl_rnd_Roll(rng, 100) == 0) ? 'N' : sym[esl_rnd_Roll(rng, 22)];
      for (k = esl_rnd_Roll(rng, 4); k > 0; k--)
        {
          int64_t a = esl_rnd_Roll(rng, L);
          int64_t b = a + esl_rnd_Roll(rng, 200);
          if (b > L) b = L;
          for (x = a; x < b; x++) seq[x] = 'N';
        }
      seq[L] = '\0';

      sq[0] = esl_sq_CreateFrom("seq", seq, NULL, NULL, NULL);
      if (esl_sq_Digitize(gcode->nt_abc, sq[0]) != eslOK) esl_fatal(msg);
      sq[0]->start = 1; sq[0]->end = L; sq[0]->L = L;
      sq[1] = esl_sq_CreateDigital(gcode->nt_abc);
      esl_sq_Copy(sq[0], sq[1]);
      esl_sq_ReverseComplement(sq[1]);
      sq[1]->L = L;

      for (strand = 0; strand < 2; strand++)
        {
          int64_t prevE = 0, E, tbeg = 1, p;
          int64_t reset[6], bound[3], prevbound[3] = { 0, 0, 0 };
          int     f;

          esl_gencode_OrfBlockReuse(whole);
          wrk->orf_block = whole;
          esl_gencode_ProcessStart(gcode, wrk, sq[strand]);
          esl_gencode_ProcessPiece(gcode, wrk, sq[strand]);
          esl_gencode_ProcessEnd(wrk, sq[strand]);

          esl_gencode_OrfBlockReuse(kept);
          while (prevE < L)
            {
              E = prevE + 3 + esl_rnd_Roll(rng, 1500);
              if (E > L) E = L;

              esl_gencode_OrfBlockReuse(win);
              wrk->orf_block = win;
              if (E - tbeg >= 2) {
                if (strand == 0) esl_gencode_ProcessRange(gcode, wrk, sq[0], tbeg, E);
                else             esl_gencode_ProcessRange(gcode, wrk, sq[1], L - E + 1, L - tbeg + 1);
              }
              if (E < L) {
                if (esl_gencode_FindRestart(gcode, sq[0]->dsq, 1, E, reset, &p) != eslOK) esl_fatal(msg);
                for (f = 0; f < 3; f++) bound[f] = (reset[3+f] < 0 ? 0 : reset[3+f]);
              }
              else for (f = 0; f < 3; f++) bound[f] = inf;

              /* copy the ORFs this window owns, residues included, into <kept> */
              for (k = 0; k < win->count; k++)
                {
                  ESL_ORF *o = win->list + k;
                  int      owned;

                  if (strand == 0) owned = (o->end + 3 > prevE && (o->end + 3 <= E || E == L));
                  else             owned = (o->start > prevbound[(o->start-2)%3] && o->start < bound[(o->start-2)%3]);
                  if (owned)
                    {
                      ESL_SQ *tmp = esl_sq_CreateDigital(gcode->aa_abc);
                      esl_sq_GrowTo(tmp, o->n);
                      memcpy(tmp->dsq, o->dsq, o->n + 2);
                      tmp->n     = o->n;
                      tmp->start = o->start;
                      tmp->end   = o->end;
                      if (orf_block_add(kept, tmp) != eslOK) esl_fatal(msg);
                      esl_sq_Destroy(tmp);
                    }
                }

              if (E < L) tbeg = p;
              for (f = 0; f < 3; f++) prevbound[f] = bound[f];
              prevE = E;
            }

          if (kept->count != whole->count) esl_fatal("%s: %d ORFs windowed, %d whole", msg, kept->count, whole->count);
          qsort(kept->list,  kept->count,  sizeof(ESL_ORF), utest_orfcmp);
          qsort(whole->list, whole->count, sizeof(ESL_ORF), utest_orfcmp);
          for (k = 0; k < whole->count; k++)
            {
              ESL_ORF *a = whole->list + k, *b = kept->list + k;
              if (a->start != b->start || a->end != b->end || a->n != b->n) esl_fatal(msg);
              if (memcmp(a->dsq + 1, b->dsq + 1, a->n) != 0)                 esl_fatal(msg);
            }
        }
      esl_sq_Destroy(sq[0]);
      esl_sq_Destroy(sq[1]);
      free(seq);
    }
  wrk->orf_block = NULL;
  esl_gencode_OrfBlockDestroy(whole);
  esl_gencode_OrfBlockDestroy(win);
  esl_gencode_OrfBlockDestroy(kept);
}

/* utest_ReadBlock()
 * Read random sequences from a file in small blocks with a random margin,
 * alternating between two blocks, and translate every window on both
 * strands with its bounds. Each sequence's kept ORFs must be the ORFs of
 * translating it whole: the same ones, with the same residues, once each.
 */
static void
utest_add_shifted(ESL_ORF_BLOCK *kept, const ESL_ORF_BLOCK *win, int64_t shift, const ESL_ALPHABET *aa_abc)
{
  ESL_SQ *tmp = esl_sq_CreateDigital(aa_abc);
  int     k;

  for (k = 0; k < win->count; k++)
    {
      const ESL_ORF *o = win->list + k;
      esl_sq_Reuse(tmp);
      esl_sq_GrowTo(tmp, o->n);
      memcpy(tmp->dsq, o->dsq, o->n + 2);
      tmp->n     = o->n;
      tmp->start = o->start + shift;
      tmp->end   = o->end   + shift;
      if (orf_block_add(kept, tmp) != eslOK) esl_fatal("esl_gencode :: ReadBlock unit test failed: adding an ORF");
    }
  esl_sq_Destroy(tmp);
}

static void
utest_ReadBlock(ESL_RANDOMNESS *rng, ESL_GENCODE_WORKSTATE *wrk, ESL_GENCODE *gcode)
{
  char                msg[]   = "esl_gencode :: ReadBlock unit test failed";
  char                tmpfile[16] = "esltmpXXXXXX";
  const char         *sym     = "ACGTACGTACGTACGTACGTRY";
  int                 nseq    = 1 + esl_rnd_Roll(rng, 20);
  int                 maxres  = 300 + esl_rnd_Roll(rng, 3000);
  int                 margin  = esl_rnd_Roll(rng, 400);
  ESL_SQ_BLOCK       *blk[2];
  ESL_GENCODE_BOUNDS *bnd[2];
  ESL_GENCODE_CARRY  *carry   = esl_gencode_CarryCreate(gcode->nt_abc);
  ESL_ORF_BLOCK      *win     = esl_gencode_OrfBlockCreate(16);
  ESL_ORF_BLOCK      *whole   = esl_gencode_OrfBlockCreate(16);
  ESL_ORF_BLOCK     **kept[2];
  ESL_SQ            **sq;
  ESL_SQ             *rc      = esl_sq_CreateDigital(gcode->nt_abc);
  ESL_SQFILE         *sqfp    = NULL;
  FILE               *fp      = NULL;
  int                 b       = 0;
  int                 i, k, x, strand, status;

  if (carry == NULL) esl_fatal(msg);
  if ((sq = malloc(sizeof(ESL_SQ *) * nseq)) == NULL) esl_fatal(msg);
  for (strand = 0; strand < 2; strand++)
    {
      if ((kept[strand] = malloc(sizeof(ESL_ORF_BLOCK *) * nseq)) == NULL) esl_fatal(msg);
      for (i = 0; i < nseq; i++) kept[strand][i] = esl_gencode_OrfBlockCreate(16);
    }

  /* random sequences, some shorter than a codon, with occasional N runs */
  if (esl_tmpfile_named(tmpfile, &fp) != eslOK) esl_fatal(msg);
  for (i = 0; i < nseq; i++)
    {
      int64_t L   = (esl_rnd_Roll(rng, 5) == 0) ? 1 + esl_rnd_Roll(rng, 5) : 1 + esl_rnd_Roll(rng, 12000);
      char   *seq = malloc(L+1);
      char    name[16];

      if (seq == NULL) esl_fatal(msg);
      for (x = 0; x < L; x++) seq[x] = (esl_rnd_Roll(rng, 100) == 0) ? 'N' : sym[esl_rnd_Roll(rng, 22)];
      if (L > 400 && esl_rnd_Roll(rng, 2))
        for (x = esl_rnd_Roll(rng, L - 200), k = 0; k < 150; k++) seq[x+k] = 'N';
      seq[L] = '\0';
      snprintf(name, 16, "seq%d", i);
      fprintf(fp, ">%s\n%s\n", name, seq);

      sq[i] = esl_sq_CreateFrom(name, seq, NULL, NULL, NULL);
      if (esl_sq_Digitize(gcode->nt_abc, sq[i]) != eslOK) esl_fatal(msg);
      sq[i]->start = 1; sq[i]->end = L; sq[i]->L = L;
      free(seq);
    }
  fclose(fp);

  /* read and translate it in windows */
  for (b = 0; b < 2; b++)
    {
      if ((blk[b] = esl_sq_CreateDigitalBlock(1000, gcode->nt_abc)) == NULL) esl_fatal(msg);
      if ((bnd[b] = malloc(sizeof(ESL_GENCODE_BOUNDS) * blk[b]->listSize)) == NULL) esl_fatal(msg);
    }
  if (esl_sqfile_OpenDigital(gcode->nt_abc, tmpfile, eslSQFILE_FASTA, NULL, &sqfp) != eslOK) esl_fatal(msg);
  b = 0;
  do {
    status = esl_gencode_ReadBlock(gcode, sqfp, carry, blk[b], bnd[b], maxres, margin);
    if (status != eslOK && status != eslEOF) esl_fatal("%s: read status %d", msg, status);
    for (i = 0; i < blk[b]->count; i++)
      {
        ESL_SQ *w = blk[b]->list + i;

        if (w->idx < 0 || w->idx >= nseq) esl_fatal("%s: window numbered %" PRId64, msg, w->idx);
        w->L = w->n;

        esl_gencode_OrfBlockReuse(win);
        wrk->orf_block = win;
        if (esl_gencode_ProcessWindow(gcode, wrk, w, bnd[b] + i) != eslOK) esl_fatal(msg);
        utest_add_shifted(kept[0][w->idx], win, w->start - 1, gcode->aa_abc);

        esl_sq_Reuse(rc);
        esl_sq_Copy(w, rc);
        esl_sq_ReverseComplement(rc);
        esl_gencode_OrfBlockReuse(win);
        if (esl_gencode_ProcessWindow(gcode, wrk, rc, bnd[b] + i) != eslOK) esl_fatal(msg);
        utest_add_shifted(kept[1][w->idx], win, w->start - 1, gcode->aa_abc);
      }
    b = 1 - b;
  } while (status == eslOK);
  if (carry->nseqs != nseq) esl_fatal("%s: %" PRId64 " sequences counted, %d written", msg, carry->nseqs, nseq);

  /* compare with translating each sequence whole */
  for (i = 0; i < nseq; i++)
    for (strand = 0; strand < 2; strand++)
      {
        ESL_ORF_BLOCK *kp = kept[strand][i];

        esl_gencode_OrfBlockReuse(whole);
        wrk->orf_block = whole;
        if (strand == 0) {
          esl_gencode_ProcessStart(gcode, wrk, sq[i]);
          esl_gencode_ProcessPiece(gcode, wrk, sq[i]);
          esl_gencode_ProcessEnd(wrk, sq[i]);
        } else {
          esl_sq_Reuse(rc);
          esl_sq_Copy(sq[i], rc);
          esl_sq_ReverseComplement(rc);
          rc->L = sq[i]->L;
          esl_gencode_ProcessStart(gcode, wrk, rc);
          esl_gencode_ProcessPiece(gcode, wrk, rc);
          esl_gencode_ProcessEnd(wrk, rc);
        }

        if (kp->count != whole->count) esl_fatal("%s: seq %d strand %d: %d ORFs windowed, %d whole", msg, i, strand, kp->count, whole->count);
        qsort(kp->list,    kp->count,    sizeof(ESL_ORF), utest_orfcmp);
        qsort(whole->list, whole->count, sizeof(ESL_ORF), utest_orfcmp);
        for (k = 0; k < whole->count; k++)
          {
            ESL_ORF *a = whole->list + k, *c = kp->list + k;
            if (a->start != c->start || a->end != c->end || a->n != c->n) esl_fatal("%s: seq %d strand %d: ORF %d differs", msg, i, strand, k);
            if (memcmp(a->dsq + 1, c->dsq + 1, a->n) != 0)                 esl_fatal("%s: seq %d strand %d: ORF %d residues differ", msg, i, strand, k);
          }
      }

  wrk->orf_block = NULL;
  esl_sqfile_Close(sqfp);
  remove(tmpfile);
  for (b = 0; b < 2; b++) { esl_sq_DestroyBlock(blk[b]); free(bnd[b]); }
  for (strand = 0; strand < 2; strand++)
    {
      for (i = 0; i < nseq; i++) esl_gencode_OrfBlockDestroy(kept[strand][i]);
      free(kept[strand]);
    }
  for (i = 0; i < nseq; i++) esl_sq_Destroy(sq[i]);
  free(sq);
  esl_sq_Destroy(rc);
  esl_gencode_OrfBlockDestroy(win);
  esl_gencode_OrfBlockDestroy(whole);
  esl_gencode_CarryDestroy(carry);
}

/* utest_ReadBlockNoStop()
 * A sequence with no stop codon in any frame, read in blocks longer than
 * eslGENCODE_RESTART_CAP, so the windows look back no further than the
 * cap: an ORF that crosses a window end is kept in two pieces. Each kept
 * piece must be part of an ORF of the whole sequence, with its residues,
 * and together the pieces must cover every codon of every whole ORF. Any
 * codon can start an ORF here (no initiator rules), so call it only then.
 */
static void
utest_ReadBlockNoStop(ESL_GENCODE_WORKSTATE *wrk, ESL_GENCODE *gcode)
{
  char                msg[]   = "esl_gencode :: ReadBlock no-stop unit test failed";
  char                tmpfile[16] = "esltmpXXXXXX";
  int64_t             L       = 3 * 150000;
  int                 maxres  = 200000;
  int                 margin  = 100;
  char               *seq     = malloc(L+1);
  ESL_SQ             *sq;
  ESL_SQ             *rc      = esl_sq_CreateDigital(gcode->nt_abc);
  ESL_SQ_BLOCK       *blk     = esl_sq_CreateDigitalBlock(10, gcode->nt_abc);
  ESL_GENCODE_BOUNDS *bnd     = malloc(sizeof(ESL_GENCODE_BOUNDS) * 10);
  ESL_GENCODE_CARRY  *carry   = esl_gencode_CarryCreate(gcode->nt_abc);
  ESL_ORF_BLOCK      *win     = esl_gencode_OrfBlockCreate(16);
  ESL_ORF_BLOCK      *whole   = esl_gencode_OrfBlockCreate(16);
  ESL_ORF_BLOCK      *kept[2];
  ESL_SQFILE         *sqfp    = NULL;
  FILE               *fp      = NULL;
  int64_t             x;
  int                 i, k, j, strand, status;

  if (seq == NULL || blk == NULL || bnd == NULL || carry == NULL) esl_fatal(msg);
  for (x = 0; x < L; x++) seq[x] = "GCT"[x % 3];   /* GCT, CTG, TGC and their reverse complements: no stops */
  seq[L] = '\0';
  if (esl_tmpfile_named(tmpfile, &fp) != eslOK) esl_fatal(msg);
  fprintf(fp, ">nostop\n%s\n", seq);
  fclose(fp);
  sq = esl_sq_CreateFrom("nostop", seq, NULL, NULL, NULL);
  if (esl_sq_Digitize(gcode->nt_abc, sq) != eslOK) esl_fatal(msg);
  sq->start = 1; sq->end = L; sq->L = L;
  kept[0] = esl_gencode_OrfBlockCreate(16);
  kept[1] = esl_gencode_OrfBlockCreate(16);

  if (esl_sqfile_OpenDigital(gcode->nt_abc, tmpfile, eslSQFILE_FASTA, NULL, &sqfp) != eslOK) esl_fatal(msg);
  do {
    status = esl_gencode_ReadBlock(gcode, sqfp, carry, blk, bnd, maxres, margin);
    if (status != eslOK && status != eslEOF) esl_fatal("%s: read status %d", msg, status);
    for (i = 0; i < blk->count; i++)
      {
        ESL_SQ *w = blk->list + i;
        w->L = w->n;
        esl_gencode_OrfBlockReuse(win);
        wrk->orf_block = win;
        if (esl_gencode_ProcessWindow(gcode, wrk, w, bnd + i) != eslOK) esl_fatal(msg);
        utest_add_shifted(kept[0], win, w->start - 1, gcode->aa_abc);

        esl_sq_Reuse(rc);
        esl_sq_Copy(w, rc);
        esl_sq_ReverseComplement(rc);
        esl_gencode_OrfBlockReuse(win);
        if (esl_gencode_ProcessWindow(gcode, wrk, rc, bnd + i) != eslOK) esl_fatal(msg);
        utest_add_shifted(kept[1], win, w->start - 1, gcode->aa_abc);
      }
  } while (status == eslOK);

  for (strand = 0; strand < 2; strand++)
    {
      esl_gencode_OrfBlockReuse(whole);
      wrk->orf_block = whole;
      if (strand == 0) {
        esl_gencode_ProcessStart(gcode, wrk, sq);
        esl_gencode_ProcessPiece(gcode, wrk, sq);
        esl_gencode_ProcessEnd(wrk, sq);
      } else {
        esl_sq_Reuse(rc);
        esl_sq_Copy(sq, rc);
        esl_sq_ReverseComplement(rc);
        rc->L = L;
        esl_gencode_ProcessStart(gcode, wrk, rc);
        esl_gencode_ProcessPiece(gcode, wrk, rc);
        esl_gencode_ProcessEnd(wrk, rc);
      }
      if (whole->count != 3) esl_fatal("%s: strand %d has %d whole ORFs, expected 3", msg, strand, whole->count);
      if (kept[strand]->count <= 3) esl_fatal("%s: strand %d: the ORFs weren't cut into pieces", msg, strand);

      for (j = 0; j < whole->count; j++)
        {
          ESL_ORF *W       = whole->list + j;
          char    *covered = calloc(W->n, 1);

          if (covered == NULL) esl_fatal(msg);
          for (k = 0; k < kept[strand]->count; k++)
            {
              ESL_ORF *K   = kept[strand]->list + k;
              int64_t  off = (strand == 0) ? K->start - W->start : W->start - K->start;
              if (off < 0 || off % 3 != 0 || off / 3 + K->n > W->n) continue;   /* another frame */
              if (memcmp(W->dsq + 1 + off / 3, K->dsq + 1, K->n) != 0) esl_fatal("%s: strand %d: a piece's residues differ", msg, strand);
              memset(covered + off / 3, 1, K->n);
            }
          for (x = 0; x < W->n; x++)
            if (! covered[x]) esl_fatal("%s: strand %d: codon %" PRId64 " of ORF %d isn't covered", msg, strand, x+1, j);
          free(covered);
        }
    }

  wrk->orf_block = NULL;
  esl_sqfile_Close(sqfp);
  remove(tmpfile);
  esl_sq_DestroyBlock(blk);
  free(bnd);
  free(seq);
  esl_sq_Destroy(sq);
  esl_sq_Destroy(rc);
  esl_gencode_OrfBlockDestroy(win);
  esl_gencode_OrfBlockDestroy(whole);
  esl_gencode_OrfBlockDestroy(kept[0]);
  esl_gencode_OrfBlockDestroy(kept[1]);
  esl_gencode_CarryDestroy(carry);
}

#endif /*eslGENCODE_TESTDRIVE*/


/*****************************************************************
 * 10. Test driver
 *****************************************************************/
#ifdef eslGENCODE_TESTDRIVE

#include "esl_config.h"

#include "esl_gencode.h"
#include "esl_getopts.h"
#include "esl_random.h"
#include "esl_sq.h"

static ESL_OPTIONS options[] = {
  /* name  type          default  env  range toggles reqs incomp  help                             docgroup*/
  { "-h",  eslARG_NONE,   FALSE, NULL, NULL,  NULL,  NULL, NULL, "show brief help on version and usage", 0 },
  { "-s",  eslARG_INT,      "0", NULL, NULL,  NULL,  NULL, NULL, "set random number seed to <n>",        0 },
  { "-l",  eslARG_INT,     "20", NULL, NULL,  NULL,  NULL, NULL, "minimum ORF length",                   0 },
  { "-m",  eslARG_NONE,   FALSE, NULL, NULL,  NULL,  NULL, "-M", "ORFs must initiate with AUG only",     0 },
  { "-M",  eslARG_NONE,   FALSE, NULL, NULL,  NULL,  NULL, "-m", "ORFs must start with allowed initiation codon", 0 },
  {  0, 0, 0, 0, 0, 0, 0, 0, 0, 0 },
};

int 
main(int argc, char **argv)
{
  ESL_GETOPTS           *go     = esl_getopts_CreateDefaultApp(options, 0, argc, argv, "unit test driver for gencode module", "[-options]");
  ESL_RANDOMNESS        *rng    = esl_randomness_Create(esl_opt_GetInteger(go, "-s"));
  ESL_ALPHABET          *nt_abc = esl_alphabet_Create(eslDNA);
  ESL_ALPHABET          *aa_abc = esl_alphabet_Create(eslAMINO);
  ESL_GENCODE           *gcode  = esl_gencode_Create(nt_abc, aa_abc);
  ESL_GENCODE_WORKSTATE *wrk    = esl_gencode_WorkstateCreate(go, gcode);
  int                    tables[3] = { 1, 2, 6 };
  int                    i, m;

  fprintf(stderr, "## %s\n", argv[0]);
  fprintf(stderr, "#  rng seed = %" PRIu32 "\n", esl_randomness_GetSeed(rng));

  utest_ReadWrite();
  for (i = 0; i < 3; i++)
    for (m = 0; m < 3; m++)   // initiators as with no option, -m, -M
      {
        if (esl_gencode_Set(gcode, tables[i]) != eslOK) esl_fatal("gencode Set failed");
        if      (m == 0) esl_gencode_SetInitiatorAny(gcode);
        else if (m == 1) esl_gencode_SetInitiatorOnlyAUG(gcode);
        wrk->using_initiators = (m > 0);
        utest_Windows(rng, wrk, gcode);
        utest_ReadBlock(rng, wrk, gcode);
        if (m == 0) utest_ReadBlockNoStop(wrk, gcode);
      }

  fprintf(stderr, "#  status = ok\n");

  esl_gencode_WorkstateDestroy(wrk);
  esl_gencode_Destroy(gcode);
  esl_alphabet_Destroy(nt_abc);
  esl_alphabet_Destroy(aa_abc);
  esl_randomness_Destroy(rng);
  esl_getopts_Destroy(go);
  return eslOK;
}
#endif /*eslGENCODE_TESTDRIVE*/


/****************************************************************
 * 11. Example
 ****************************************************************/

#ifdef eslGENCODE_EXAMPLE
#include "easel.h"
#include "esl_alphabet.h"
#include "esl_fileparser.h"
#include "esl_gencode.h"

#include <stdio.h>

/* The esl_gencode_example driver isn't an example so much as it's a tool.
 * It's for digitizing NCBI genetic code tables into the form that
 * we keep in esl_transl_tables[]. This program does the hard work; 
 * you then just have to add the transl_table index and the short
 * description manually.
 */
int
main(int argc, char **argv)
{
  char           *codefile = argv[1];
  ESL_FILEPARSER *efp      = NULL;
  ESL_GENCODE    *gcode    = NULL;
  ESL_ALPHABET   *nt_abc   = esl_alphabet_Create(eslDNA);
  ESL_ALPHABET   *aa_abc   = esl_alphabet_Create(eslAMINO);
  int  digicodon;
  char codon[4];
  int  status;

  if (esl_fileparser_Open(codefile, /*env=*/NULL, &efp) != eslOK) esl_fatal("Failed to open code file %s", codefile);
  esl_fileparser_SetCommentChar(efp, '#');

  status = esl_gencode_Read(efp, nt_abc, aa_abc, &gcode);
  if      (status == eslEFORMAT) esl_fatal("Failed to parse genetic code datafile %s\n  %s\n", codefile, efp->errbuf);
  else if (status != eslOK)      esl_fatal("Unexpected failure parsing genetic code datafile %s : code %d\n", codefile, status);

  printf("/* ");
  for (digicodon = 0; digicodon < 64; digicodon++)
    printf("%3s ", esl_gencode_DecodeDigicodon(gcode, digicodon, codon));
  printf("*/\n");

  printf("  {");
  for (digicodon = 0; digicodon < 64; digicodon++)
    printf("%3d%c", gcode->basic[digicodon], (digicodon < 63 ? ',' : ' '));
  printf("},\n");

  printf("  {");
  for (digicodon = 0; digicodon < 64; digicodon++)
    printf("%3d%c", gcode->is_initiator[digicodon], (digicodon < 63 ? ',' : ' '));
  printf("},\n");

  printf("/* ");
  for (digicodon = 0; digicodon < 64; digicodon++)
    printf("  %c ", gcode->aa_abc->sym [gcode->basic[digicodon]]);
  printf("*/\n");

  esl_alphabet_Destroy(aa_abc);
  esl_alphabet_Destroy(nt_abc);
  esl_gencode_Destroy(gcode);
  esl_fileparser_Close(efp);
}
#endif /*eslGENCODE_EXAMPLE*/


#ifdef eslGENCODE_EXAMPLE2
#include "easel.h"
#include "esl_alphabet.h"
#include "esl_fileparser.h"
#include "esl_gencode.h"

#include <stdio.h>

/* The second example, esl_gencode_example2, is the reverse of the first;
 * it's a little utility for writing the standard code in NCBI format.
 */
int
main(int argc, char **argv)
{
  ESL_ALPHABET   *nt_abc   = esl_alphabet_Create(eslDNA);
  ESL_ALPHABET   *aa_abc   = esl_alphabet_Create(eslAMINO);
  ESL_GENCODE    *gcode    = esl_gencode_Create(nt_abc, aa_abc);

  esl_gencode_Write(stdout, gcode, TRUE);
  
  esl_gencode_Destroy(gcode);
  return eslOK;
}
#endif /*eslGENCODE_EXAMPLE2*/

