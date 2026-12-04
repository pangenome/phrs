/* Global (end-to-end) gap-affine 2-piece alignment of one query to one target with WFA2-lib, exact (no heuristic), BiWFA memory.
 * usage: wfa2_global QUERY.fa TARGET.fa   (one record each; penalties = wfmash default -g 5,8,2,24,1, match 0)
 * out (stdout): score <TAB> CIGAR with = (match), X (mismatch), I (query only), D (target only). Exit 1 on any failure. */
#include <ctype.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "wavefront/wavefront_align.h"
static char* read_fa(const char* f, int* n) {
  FILE* in = fopen(f, "r"); if (!in) { fprintf(stderr, "ERROR cannot open %s\n", f); exit(1); }
  size_t cap = 1 << 20, len = 0; char* s = malloc(cap); int c, head = 0, recs = 0, bol = 1;
  while ((c = fgetc(in)) != EOF) {
    if (bol && c == '>') { head = 1; if (++recs > 1) { fprintf(stderr, "ERROR %s has more than one record\n", f); exit(1); } }
    bol = (c == '\n'); if (head) { if (c == '\n') head = 0; continue; }
    if (isspace(c)) continue;
    if (len + 1 >= cap) s = realloc(s, cap *= 2);
    s[len++] = toupper(c);
  }
  fclose(in); s[len] = '\0'; *n = (int)len;
  if (recs != 1) { fprintf(stderr, "ERROR %s: %d records\n", f, recs); exit(1); }
  return s;
}
int main(int argc, char* argv[]) {
  if (argc != 3) { fprintf(stderr, "usage: wfa2_global QUERY.fa TARGET.fa\n"); return 1; }
  int ql, tl; char* q = read_fa(argv[1], &ql); char* t = read_fa(argv[2], &tl);
  wavefront_aligner_attr_t a = wavefront_aligner_attr_default;
  a.distance_metric = gap_affine_2p; a.alignment_scope = compute_alignment;
  a.affine2p_penalties.match = 0; a.affine2p_penalties.mismatch = 5;
  a.affine2p_penalties.gap_opening1 = 8; a.affine2p_penalties.gap_extension1 = 2;
  a.affine2p_penalties.gap_opening2 = 24; a.affine2p_penalties.gap_extension2 = 1;
  a.heuristic.strategy = wf_heuristic_none; a.memory_mode = wavefront_memory_ultralow;
  wavefront_aligner_t* w = wavefront_aligner_new(&a);
  int st = wavefront_align(w, q, ql, t, tl);
  if (st != WF_STATUS_ALG_COMPLETED) { fprintf(stderr, "ERROR wavefront_align status %d\n", st); return 1; }
  const cigar_t* c = w->cigar; long qi = 0, ti = 0; int i, k = 0; char last = 0;
  printf("%d\t", -c->score);  /* WFA2 reports the penalty as a negative score */
  for (i = c->begin_offset; i < c->end_offset; ++i) {
    char op = c->operations[i];
    if (op == 'M' && q[qi] != t[ti]) { fprintf(stderr, "ERROR M on a mismatch at query %ld\n", qi); return 1; }
    if (op == 'M' || op == 'X') { ++qi; ++ti; } else if (op == 'I') { ++ti; op = 'D'; } else if (op == 'D') { ++qi; op = 'I'; }  /* WFA2: I = text only, D = pattern only (checked on a 10 bp deletion) */
    else { fprintf(stderr, "ERROR unknown operation %c\n", op); return 1; }
    if (op == last) { ++k; continue; }
    if (last) printf("%d%c", k, last == 'M' ? '=' : last);
    last = op; k = 1;
  }
  if (last) printf("%d%c", k, last == 'M' ? '=' : last);
  if (qi != ql || ti != tl) { fprintf(stderr, "ERROR CIGAR covers query %ld of %d, target %ld of %d\n", qi, ql, ti, tl); return 1; }
  printf("\n");
  wavefront_aligner_delete(w); free(q); free(t);
  return 0;
}
