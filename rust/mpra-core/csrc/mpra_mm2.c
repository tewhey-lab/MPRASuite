/*
 * Single-read mapping with minimap2 2.17, plus one extra answer: could the result depend on the
 * read's name?
 *
 * minimap2 breaks ties with a hash of the read name. Two reads with the same sequence therefore get
 * the same alignment unless (a) two chains or alignments have equal scores, or (b) more near-best
 * chains exist than are kept for base-level alignment (best_n), in which case the hash picks which.
 * Knowing when neither applies lets the caller align each distinct sequence once.
 *
 * One value still depends on the name when the best chains tie: the mapping quality, because the
 * chain ranked first keeps a count (n_sub) that the others lose. The tied chains are returned so that
 * the caller can work out the ranking for any name without aligning again.
 *
 * map.c is included, not linked, because the steps we need are static functions in it.
 */
#include "map.c"

/* map.c and index.c refer to minimap2's own FASTX and BED readers, which we never use. Without these
 * definitions the module would carry undefined symbols and fail to load where binding is not lazy. */
static void unused(void) { fprintf(stderr, "mpra: minimap2 file input is not available\n"); abort(); }
mm_bseq_file_t *mm_bseq_open(const char *fn) { (void)fn; unused(); return 0; }
void mm_bseq_close(mm_bseq_file_t *fp) { (void)fp; unused(); }
int mm_bseq_eof(mm_bseq_file_t *fp) { (void)fp; unused(); return 1; }
mm_bseq1_t *mm_bseq_read(mm_bseq_file_t *fp, int c, int q, int *n) { (void)fp; (void)c; (void)q; (void)n; unused(); return 0; }
mm_bseq1_t *mm_bseq_read3(mm_bseq_file_t *fp, int c, int q, int m, int f, int *n) { (void)fp; (void)c; (void)q; (void)m; (void)f; (void)n; unused(); return 0; }
mm_bseq1_t *mm_bseq_read_frag2(int k, mm_bseq_file_t **fp, int c, int q, int m, int *n) { (void)k; (void)fp; (void)c; (void)q; (void)m; (void)n; unused(); return 0; }
void *ks_init(void *f) { (void)f; unused(); return 0; }
void ks_destroy(void *ks) { (void)ks; unused(); }
int ks_getuntil2(void *ks, int delimiter, void *str, int *dret, int append) { (void)ks; (void)delimiter; (void)str; (void)dret; (void)append; unused(); return -1; }
unsigned char seq_comp_table[256]; /* only used when formatting reverse-strand hits */

/* Options of: --for-only -Y --secondary=no -m 10 -n 1 --end-bonus 12 -O 5 -E 1 -k 10 --eqx -c -a */
void mpra_mm2_options(mm_idxopt_t *io, mm_mapopt_t *mo)
{
	mm_set_opt(0, io, mo);
	io->k = 10;
	mo->flag |= MM_F_FOR_ONLY | MM_F_SOFTCLIP | MM_F_NO_PRINT_2ND | MM_F_EQX | MM_F_OUT_CG | MM_F_OUT_SAM | MM_F_CIGAR;
	mo->min_chain_score = 10;
	mo->min_cnt = 1;
	mo->end_bonus = 12;
	mo->q = mo->q2 = 5;
	mo->e = mo->e2 = 1;
}

/* Seeds that occur more than mid_occ times in the reference are ignored. least_occ raises the limit that minimap2 chooses. */
mm_mapopt_t *mpra_mm2_mapopt_new(const mm_idx_t *mi, int least_occ)
{
	mm_idxopt_t io;
	mm_mapopt_t *mo = (mm_mapopt_t*)calloc(1, sizeof(mm_mapopt_t));
	if (!mo) return 0;
	mpra_mm2_options(&io, mo);
	mm_mapopt_update(mo, mi);
	if (mo->mid_occ < least_occ) mo->mid_occ = least_occ;
	return mo;
}

void mpra_mm2_init(void)
{
	mm_verbose = 1;
}

mm_idx_t *mpra_mm2_index(int n, const char **seq, const char **name)
{
	mm_idxopt_t io;
	mm_mapopt_t mo;
	mpra_mm2_options(&io, &mo);
	return mm_idx_str(io.w, io.k, 0, io.bucket_bits, n, seq, name);
}

typedef struct {
	int32_t rid, rs, re, qs, qe, mapq, dp_max, primary; /* primary: 1 primary, 0 supplementary */
	uint32_t n_cigar, cigar_off;                        /* into the shared cigar buffer */
} mpra_hit_t;

/* A chain whose score equals the best one, with what mm_gen_regs() hashes to rank it. */
typedef struct {
	uint64_t key;
	uint32_t n_seeds;
	int32_t rid;
} mpra_tie_t;

/* as hash64() in hit.c */
static inline uint64_t mix64(uint64_t key)
{
	key = ~key + (key << 21);
	key = key ^ key >> 24;
	key = key + (key << 3) + (key << 8);
	key = key ^ key >> 14;
	key = key + (key << 2) + (key << 4);
	key = key ^ key >> 28;
	key = key + (key << 31);
	return key;
}

uint32_t mpra_mm2_name_hash(const mm_mapopt_t *opt, const char *qname, int qlen)
{
	uint32_t hash = __ac_X31_hash_string(qname);
	hash ^= __ac_Wang_hash(qlen) + __ac_Wang_hash(opt->seed);
	return __ac_Wang_hash(hash);
}

/* Rank of a tied chain for a read with this name hash: the largest comes first. */
uint32_t mpra_mm2_rank(const mpra_tie_t *t, uint32_t name_hash)
{
	return t->n_seeds ^ (uint32_t)mix64(t->key ^ name_hash);
}

/* Export the hits that legacy SAM output would contain (primary and supplementary), or all. */
static int export_hits(int all, int n_regs, mm_reg1_t *regs, mpra_hit_t *hits, int max_hits, uint32_t *cigar, int max_cigar)
{
	int i, n = 0, used = 0;
	for (i = 0; i < n_regs; ++i) {
		mm_reg1_t *r = &regs[i];
		if ((all || r->id == r->parent) && r->p) {
			mpra_hit_t *h;
			if (n == max_hits || r->p->n_cigar > (uint32_t)(max_cigar - used)) { n = -1; break; }
			h = &hits[n++];
			h->rid = r->rid, h->rs = r->rs, h->re = r->re, h->qs = r->qs, h->qe = r->qe;
			h->mapq = r->mapq, h->dp_max = r->p->dp_max, h->primary = r->sam_pri;
			h->n_cigar = r->p->n_cigar, h->cigar_off = used;
			memcpy(cigar + used, r->p->cigar, 4 * r->p->n_cigar);
			used += r->p->n_cigar;
		}
	}
	for (i = 0; i < n_regs; ++i) free(regs[i].p);
	free(regs);
	return n;
}

/*
 * Map one read whose name hashes to `hash`. Returns the number of exported hits (0: unmapped,
 * -1: buffers too small). *name_dependent is set when another name could change more than the mapping
 * quality; *n_tied counts further alignments as good as the best; ties[0..*n_ties] are the best chains
 * if there are several (at most max_ties; more are reported as name-dependent).
 * With best_n > 0, up to so many secondary alignments are worked out and exported too, and *name_dependent
 * gets the bit 2 if there are more. Chains that score less than least_score are ignored.
 * Follows mm_map_frag() for one segment with the options above.
 */
int mpra_mm2_map(const mm_idx_t *mi, const mm_mapopt_t *opt, mm_tbuf_t *b, int qlen, const char *seq, uint32_t hash, int best_n, int least_score,
                 mpra_hit_t *hits, int max_hits, uint32_t *cigar, int max_cigar, int *name_dependent, int *n_tied,
                 mpra_tie_t *ties, int max_ties, int *n_ties)
{
	int i, k, rep_len, n_regs, n_mini_pos, n_primary = 0, n_eligible = 0, best = 0;
	int64_t n_a;
	uint64_t *u, *mini_pos;
	mm128_t *a;
	mm128_v mv = {0,0,0};
	mm_reg1_t *regs;

	const int all_hits = best_n > 0;
	mm_mapopt_t changed = *opt;
	if (all_hits) changed.best_n = best_n;
	if (changed.min_chain_score < least_score) changed.min_chain_score = least_score;
	opt = &changed;

	*name_dependent = 0, *n_tied = 0, *n_ties = 0;
	if (qlen <= 0) return 0;

	collect_minimizers(b->km, opt, mi, 1, &qlen, &seq, &mv);
	a = collect_seed_hits(b->km, opt, opt->mid_occ, mi, 0, &mv, qlen, &n_a, &rep_len, &n_mini_pos, &mini_pos);
	a = mm_chain_dp(opt->max_gap, opt->max_gap, opt->bw, opt->max_chain_skip, opt->max_chain_iter, opt->min_cnt, opt->min_chain_score, 0, 1, n_a, a, &n_regs, &u, b->km);
	b->frag_gap = opt->max_gap;
	b->rep_len = rep_len;
	for (i = 0; i < n_regs; ++i)
		if (best < (int)(u[i] >> 32)) best = u[i] >> 32;
	for (i = k = 0; i < n_regs; k += (int32_t)u[i++]) {
		if ((int)(u[i] >> 32) != best) continue;
		if (*n_ties < max_ties) {
			mpra_tie_t *t = &ties[*n_ties];
			t->key = mix64(a[k].x) + mix64(a[k].y);
			t->n_seeds = (uint32_t)u[i];
			t->rid = a[k].x << 1 >> 33;
		} else *name_dependent = 1;
		++*n_ties;
	}
	regs = mm_gen_regs(b->km, hash, qlen, n_regs, u, a);

	/* chain_post(), taken apart to count what mm_select_sub() is about to choose from */
	mm_set_parent(b->km, opt->mask_level, n_regs, regs, opt->a * 2 + opt->b, 0);
	for (i = 0; i < n_regs; ++i) {
		const mm_reg1_t *r = &regs[i], *p = &regs[r->parent];
		if (r->parent == i) ++n_primary;
		else if (r->score >= p->score * opt->pri_ratio || r->score + mi->k * 2 >= p->score) ++n_eligible;
	}
	mm_select_sub(b->km, opt->pri_ratio, mi->k * 2, opt->best_n, &n_regs, regs);
	mm_join_long(b->km, opt, qlen, &n_regs, regs, a);
	mm_est_err(mi, qlen, n_regs, regs, a, n_mini_pos, mini_pos);

	regs = align_regs(opt, mi, b->km, qlen, seq, &n_regs, regs, a);
	mm_set_mapq(b->km, n_regs, regs, opt->min_chain_score, opt->a, rep_len, 0);

	for (i = 1; i < n_regs; ++i)
		if (regs[i].p && regs[0].p && regs[i].p->dp_max == regs[0].p->dp_max) ++*n_tied;
	*name_dependent |= n_primary > 1 || *n_tied > 0;
	if (n_eligible > opt->best_n) *name_dependent |= all_hits ? 2 : 1;

	kfree(b->km, mv.a);
	kfree(b->km, a);
	kfree(b->km, u);
	kfree(b->km, mini_pos);
	if (b->km) { /* as mm_map_frag(): give back an unusually large arena */
		km_stat_t st;
		km_stat(b->km, &st);
		if (st.largest > 1U<<28) {
			km_destroy(b->km);
			b->km = km_init();
		}
	}
	return export_hits(all_hits, n_regs, regs, hits, max_hits, cigar, max_cigar);
}
