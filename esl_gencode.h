/* Genetic code tables for translation, whether canonical or non.
 */
#ifndef eslGENCODE_INCLUDED
#define eslGENCODE_INCLUDED
#include "esl_config.h"

#include "easel.h"
#include "esl_alphabet.h"
#include "esl_fileparser.h"
#include "esl_sq.h"
#include "esl_sqio.h"
#include "esl_getopts.h"

typedef struct {
  int     transl_table;      // NCBI transl_table number, or -1. Only set for a standard NCBI table, with _Set(); _Read() from file doesn't set this.
  char    desc[128];         // Description, or "".                ... ditto 

  ESL_DSQ basic[64];         // Basic code table. aacode[0..63; pos1^16 + pos2^4 + pos3] = residue code for amino acid, 0..19 or the Nonresidue code. No degeneracies.
  int8_t  is_initiator[64];  // TRUE for allowed initiator codons; FALSE if not

  const ESL_ALPHABET *nt_abc;  // A reference to nucleic alphabet that caller is maintaining elsewhere
  const ESL_ALPHABET *aa_abc;  // A reference to amino alphabet that caller is maintaining 
} ESL_GENCODE;

/* A translated ORF in an <ESL_ORF_BLOCK>: its residues, and where it lies on
 * the nucleotide sequence it came from.
 */
typedef struct {
  ESL_DSQ *dsq;     // residues 1..n, with sentinel bytes at 0 and n+1; points into the block's residue storage
  int64_t  n;       // length in residues
  int64_t  start;   // nucleotide coord of the ORF's first base
  int64_t  end;     // nucleotide coord of its last base; < start on the reverse strand
} ESL_ORF;

/* The ORFs translated from one or more nucleotide sequences. Their residues
 * are kept end to end in a few large chunks, so an ORF costs its residues
 * and one <ESL_ORF>.
 */
typedef struct {
  ESL_ORF  *list;        // ORFs 0..count-1
  int       count;       // number of ORFs
  int       listSize;    // number of ORFs <list> is allocated for
  ESL_DSQ **chunk;       // residue storage, chunks 0..nchunks-1; a chunk doesn't move while it holds ORFs
  int64_t  *chunkalloc;  // allocated size of each chunk, in bytes
  int       nchunks;     // number of chunks
  int       cur;         // chunk being filled
  int64_t   used;        // bytes used in chunk <cur>
} ESL_ORF_BLOCK;

extern ESL_ORF_BLOCK *esl_gencode_OrfBlockCreate (int count);
extern void           esl_gencode_OrfBlockReuse  (ESL_ORF_BLOCK *block);
extern void           esl_gencode_OrfBlockDestroy(ESL_ORF_BLOCK *block);

/* An ORF ends after more than this many consecutive codons with a
 * non-canonical base.
 */
#define eslGENCODE_MAXDEGEN 30

/* struct esl_gencode_workstate_s
 *   keeps state in DNA sequence <sq>, allowing us to process a sequence
 *   either in a single gulp (using ReadSeq) or in overlapping windows
 *   (using ReadWindow).
 *
 *   also contains one-time configuration information for translation
 */
typedef struct esl_gencode_workstate_s {
  /* stateful info (which may get updated with each new seq, strand, and/or window): */
  ESL_SQ *psq[3];        // Growing ORFs in each frame
  int8_t  in_orf[3];     // TRUE|FALSE: TRUE if we're growing an ORF in this frame
  int     degen_cnt[3];	 // per frame count of consecutive degenerate amnios
  int     last_basic[3]; // per frame location of the last canonical amino
  int     unk_cnt[3];    // per frame count of consecutive codons containing an unknown base
  int     apos;          // 1..L:  current nucleotide we're on (starting a codon) in <sq>
  int     frame;         // 0..2:  which frame <apos> is in
  int     codon;         // 0..63: Digitized codon for apos,apos+1,apos+2
  int     inval;         // 0..3:  how many apos increments we need to get past an ambiguous nucleotide
  int     is_revcomp;   // TRUE|FALSE: TRUE if we're doing reverse complement strand
  int     orfcount;     // >=0:   How many ORFs we've processed so far

  ESL_ORF_BLOCK *orf_block; // block to hold ORFs

  /* one-time configuration information (from options) */
  int     do_plus;           // TRUE|FALSE:  TRUE if we translate the plus (top) strand
  int     do_minus;          // TRUE|FALSE:  TRUE if we translate the minus (reverse complement) strand
  int     using_initiators;  // TRUE|FALSE : TRUE if -m or -M, only valid initiators can start an ORF, and initiator codon always translates to Met
  int     minlen;            // >=0: minimum orf length that process_orf will deal with
  FILE   *outfp;             // default stdout: where to write output ORF data
  int     outformat;         // default eslSQFILE_FASTA: sqfile format to write ORFs in
} ESL_GENCODE_WORKSTATE;

/* Where a window of a nucleotide sequence is translated, and which of its
 * ORFs it owns, in positions on its sequence. esl_gencode_ReadBlock() reads
 * a long sequence as overlapping windows, so an ORF near a cut appears in
 * two of them; each ORF is owned by exactly one. A window owns a top-strand
 * ORF if the last base of the codon after it lies in (prev_trans_end,
 * trans_end], or past <trans_end> when the window reaches the sequence end
 * or the ORF's frame is in <top_nostop>. It owns a bottom-strand ORF if the
 * ORF's start lies in (bot_lo, bot_hi] for its frame. Frames are indexed by
 * the position of a codon's first base mod 3: a top ORF's start, a bottom
 * ORF's start-2.
 */
typedef struct {
  int64_t trans_start;          // first position translated
  int64_t trans_end;            // last position translated, and the end of the window's own part
  int64_t prev_trans_end;       // the previous window's trans_end, or 0
  int     at_seq_end;           // TRUE if the window reaches the end of its sequence
  int8_t  top_nostop[3];        // top frames with no reset within eslGENCODE_RESTART_CAP of the end: their ORFs past trans_end are kept here, in two pieces
  int64_t bot_lo[3], bot_hi[3]; // per frame, the bottom-strand ORF starts the window owns
} ESL_GENCODE_BOUNDS;

/* What esl_gencode_ReadBlock() carries from one block to the next: the
 * sequences read so far and, when a window continues into the next block,
 * that window, the residues of overlap, and the next window's translation
 * start and ownership bounds (see ESL_GENCODE_BOUNDS).
 */
typedef struct {
  int64_t nseqs;                // sequences read so far
  ESL_SQ *window;               // the last window read, kept when it continues
  int     complete;             // FALSE if the last window continues
  int     C;                    // residues of overlap
  int64_t trans_start;          // the next window's trans_start
  int64_t prev_trans_end;       // the next window's prev_trans_end
  int64_t bot_lo[3];            // the next window's bot_lo
} ESL_GENCODE_CARRY;

/* How far back from a window's end esl_gencode_ReadBlock() looks for a reset
 * in each frame. An ORF longer than this that crosses a window end is kept
 * in two pieces.
 */
#define eslGENCODE_RESTART_CAP 120000

/* Create/Destroy workstate */
extern void esl_gencode_WorkstateDestroy(ESL_GENCODE_WORKSTATE *wrk);
extern ESL_GENCODE_WORKSTATE * esl_gencode_WorkstateCreate(ESL_GETOPTS *go, ESL_GENCODE *gcode);


/* the ESL_GENCODE genetic code object */
extern ESL_GENCODE *esl_gencode_Create(const ESL_ALPHABET *nt_abc, const ESL_ALPHABET *aa_abc);
extern void         esl_gencode_Destroy            (ESL_GENCODE *gcode);
extern int          esl_gencode_Set                (ESL_GENCODE *gcode,  int ncbi_transl_table);
extern int          esl_gencode_SetInitiatorAny    (ESL_GENCODE *gcode);
extern int          esl_gencode_SetInitiatorOnlyAUG(ESL_GENCODE *gcode);

/* reading and writing genetic codes in NCBI format */
extern int          esl_gencode_Read(ESL_FILEPARSER *efp, const ESL_ALPHABET *nucleic_abc, const ESL_ALPHABET *amino_abc, ESL_GENCODE **ret_gcode);
extern int          esl_gencode_Write(FILE *ofp, const ESL_GENCODE *gcode, int add_comment);

/* DNA->protein digital translation, allowing ambiguity chars */
extern int   esl_gencode_GetTranslation(const ESL_GENCODE *gcode, ESL_DSQ *dsqp);
extern int   esl_gencode_IsInitiator   (const ESL_GENCODE *gcode, ESL_DSQ *dsqp);

/* Debugging/development utilities */
extern char *esl_gencode_DecodeDigicodon(const ESL_GENCODE *gcode, int digicodon, char *codon);
extern int   esl_gencode_DumpAltCodeTable(FILE *ofp);
extern int   esl_gencode_Compare(const ESL_GENCODE *gc1, const ESL_GENCODE *gc2, int metadata_too);

/* Functions for processing ORFs  */
extern int esl_gencode_ProcessOrf(ESL_GENCODE_WORKSTATE *wrk, ESL_SQ *sq);
extern void esl_gencode_ProcessStart(ESL_GENCODE *gcode, ESL_GENCODE_WORKSTATE *wrk, ESL_SQ *sq);
extern int esl_gencode_ProcessPiece(ESL_GENCODE *gcode, ESL_GENCODE_WORKSTATE *wrk, ESL_SQ *sq);
extern int esl_gencode_ProcessEnd(ESL_GENCODE_WORKSTATE *wrk, ESL_SQ *sq);
extern int esl_gencode_FindRestart(const ESL_GENCODE *gcode, const ESL_DSQ *dsq, int64_t lo, int64_t E, int64_t *reset, int64_t *ret_p);
extern int esl_gencode_ProcessRange(ESL_GENCODE *gcode, ESL_GENCODE_WORKSTATE *wrk, ESL_SQ *sq, int64_t i, int64_t j);

/* Reading and translating long sequences in windows */
extern ESL_GENCODE_CARRY *esl_gencode_CarryCreate(const ESL_ALPHABET *nt_abc);
extern void               esl_gencode_CarryDestroy(ESL_GENCODE_CARRY *carry);
extern int                esl_gencode_ReadBlock(const ESL_GENCODE *gcode, ESL_SQFILE *sqfp, ESL_GENCODE_CARRY *carry, ESL_SQ_BLOCK *block, ESL_GENCODE_BOUNDS *bounds, int max_residues, int margin);
extern int                esl_gencode_ProcessWindow(ESL_GENCODE *gcode, ESL_GENCODE_WORKSTATE *wrk, ESL_SQ *sq, const ESL_GENCODE_BOUNDS *bounds);


#endif	/*eslGENCODE_INCLUDED*/
