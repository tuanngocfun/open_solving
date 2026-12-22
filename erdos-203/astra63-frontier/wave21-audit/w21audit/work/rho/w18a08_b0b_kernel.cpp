
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <vector>
#include <omp.h>

static constexpr int NP = 8;
static constexpr int N2 = 256;
static constexpr int NTOT = 20736;
static constexpr uint64_t FULL_HI = (1ULL << 17) - 1ULL;
static constexpr int ND2 = 46;
static constexpr int ND3 = 17;
static constexpr int NC2 = 511;

static int g_n_reps[NP];
static const uint64_t *g_m_lo[NP];
static const uint64_t *g_m_hi[NP];

static uint64_t g_b2_lo[12][9];
static uint64_t g_b2_hi[12][9];
static int g_b1_src_dir[4];
static int g_b1_src_c[4][3][3];
static uint8_t g_a4_pts[24][16][16];

static int g_a_parent_child_dir[ND2];
static int g_a_c2_step[ND2];
static int g_a_dir_A[ND2];
static int g_a_dir_nC[ND2];
static int g_a_dir_off[ND2];
static int g_b_dir_B[ND3];
static int g_b_dir_nC[ND3];

static int64_t g_alpha_num[5][3];
static int64_t g_alpha_den[5][3];

struct BucketBest {
    int64_t num[5][3];
    int64_t den[5][3];
    int info[5][3][3]; // di, dj, hit
    int c[5][3][2];    // c2, c3
    int rep[5][3][NP];
    uint64_t seen;
    uint64_t evaluated;
    int min_surv;
    int worst_rep[NP];

    void init_empty() {
        for (int A = 0; A < 5; A++) {
            for (int B = 0; B < 3; B++) {
                num[A][B] = (A == 0 && B == 0) ? 1 : -1;
                den[A][B] = 1;
                info[A][B][0] = info[A][B][1] = info[A][B][2] = 0;
                c[A][B][0] = c[A][B][1] = 0;
                for (int k = 0; k < NP; k++) rep[A][B][k] = 0;
            }
        }
        seen = 0;
        evaluated = 0;
        min_surv = NTOT + 1;
        for (int k = 0; k < NP; k++) worst_rep[k] = 0;
    }

    void merge_from(const BucketBest &o) {
        for (int A = 0; A < 5; A++) {
            for (int B = 0; B < 3; B++) {
                if (A == 0 && B == 0) continue;
                if (o.num[A][B] < 0) continue;
                if (num[A][B] < 0 ||
                    (__int128)o.num[A][B] * (__int128)den[A][B] >
                    (__int128)num[A][B] * (__int128)o.den[A][B]) {
                    num[A][B] = o.num[A][B];
                    den[A][B] = o.den[A][B];
                    for (int t = 0; t < 3; t++) info[A][B][t] = o.info[A][B][t];
                    c[A][B][0] = o.c[A][B][0];
                    c[A][B][1] = o.c[A][B][1];
                    for (int k = 0; k < NP; k++) rep[A][B][k] = o.rep[A][B][k];
                }
            }
        }
        seen += o.seen;
        evaluated += o.evaluated;
        if (o.min_surv < min_surv) {
            min_surv = o.min_surv;
            for (int k = 0; k < NP; k++) worst_rep[k] = o.worst_rep[k];
        }
    }
};

static inline void eval_orbit(
    const uint64_t *s_lo,
    const uint64_t *s_hi,
    int s_cnt,
    const int *cur_rep,
    int mode_pass,
    const int64_t ref_num[5][3],
    const int64_t ref_den[5][3],
    BucketBest &local_best
) {
    int need_B[3] = {0, 0, 0};
    int need_AB[5][3];
    int any_need = 0;
    for (int A = 0; A < 5; A++) {
        for (int B = 0; B < 3; B++) {
            if (A == 0 && B == 0) {
                need_AB[A][B] = 0;
                continue;
            }
            if (mode_pass == 1) {
                need_AB[A][B] = 1;
            } else {
                // Compare against the strictly tighter of global warm-start ref_best and thread local_best
                int64_t bn = local_best.num[A][B];
                int64_t bd = local_best.den[A][B];
                if (bn < 0 || (ref_num[A][B] >= 0 && (__int128)ref_num[A][B] * bd > (__int128)bn * ref_den[A][B])) {
                    bn = ref_num[A][B];
                    bd = ref_den[A][B];
                }
                __int128 lhs = (__int128)g_alpha_num[A][B] * 20736 * (__int128)bd;
                __int128 rhs = (__int128)bn * (__int128)g_alpha_den[A][B] * (__int128)s_cnt;
                need_AB[A][B] = (lhs > rhs) ? 1 : 0;
            }
            if (need_AB[A][B]) {
                need_B[B] = 1;
                any_need = 1;
            }
        }
    }
    if (!any_need) return;
    local_best.evaluated++;

    uint16_t c3_b2[12][9][N2];
    uint16_t c3_b1[4][3][N2];
    uint16_t c3_b0[N2];

    if (need_B[2] || need_B[1]) {
        for (int d = 0; d < 12; d++) {
            for (int cc = 0; cc < 9; cc++) {
                uint64_t ml = g_b2_lo[d][cc], mh = g_b2_hi[d][cc];
                for (int i2 = 0; i2 < N2; i2++) {
                    c3_b2[d][cc][i2] = static_cast<uint16_t>(
                        __builtin_popcountll(s_lo[i2] & ml) +
                        __builtin_popcountll(s_hi[i2] & mh)
                    );
                }
            }
        }
        if (need_B[1]) {
            for (int d1 = 0; d1 < 4; d1++) {
                int ds = g_b1_src_dir[d1];
                for (int c1 = 0; c1 < 3; c1++) {
                    int m0 = g_b1_src_c[d1][c1][0];
                    int m1 = g_b1_src_c[d1][c1][1];
                    int m2 = g_b1_src_c[d1][c1][2];
                    for (int i2 = 0; i2 < N2; i2++) {
                        c3_b1[d1][c1][i2] = static_cast<uint16_t>(
                            c3_b2[ds][m0][i2] + c3_b2[ds][m1][i2] + c3_b2[ds][m2][i2]
                        );
                    }
                }
            }
        }
    }
    if (need_B[0]) {
        for (int i2 = 0; i2 < N2; i2++) {
            c3_b0[i2] = static_cast<uint16_t>(
                __builtin_popcountll(s_lo[i2]) + __builtin_popcountll(s_hi[i2])
            );
        }
    }

    uint16_t a_sum[NC2];
    static constexpr int64_t pow2[5] = {1, 2, 4, 8, 16};
    static constexpr int64_t pow3[3] = {1, 3, 9};

    for (int dj = 0; dj < ND3; dj++) {
        int B = g_b_dir_B[dj];
        if (!need_B[B]) continue;
        int nC3 = g_b_dir_nC[dj];
        for (int c3 = 0; c3 < nC3; c3++) {
            const uint16_t *vec = (B == 0) ? c3_b0 : ((B == 1) ? c3_b1[dj - 1][c3] : c3_b2[dj - 5][c3]);
            static constexpr int off4 = 127;
            for (int d4 = 0; d4 < 24; d4++) {
                for (int c4 = 0; c4 < 16; c4++) {
                    uint16_t s = 0;
                    const uint8_t *pts = g_a4_pts[d4][c4];
                    for (int t = 0; t < 16; t++) s += vec[pts[t]];
                    a_sum[off4 + d4 * 16 + c4] = s;
                }
            }
            if (need_AB[4][B]) {
                int64_t scale = pow2[4] * pow3[B];
                int max_h = -1, max_di = -1, max_c2 = -1;
                for (int d4 = 0; d4 < 24; d4++) {
                    int base = off4 + d4 * 16;
                    for (int c4 = 0; c4 < 16; c4++) {
                        int h = a_sum[base + c4];
                        if (h > max_h) { max_h = h; max_di = 22 + d4; max_c2 = c4; }
                    }
                }
                int64_t num = static_cast<int64_t>(max_h) * scale;
                if (local_best.num[4][B] < 0 ||
                    (__int128)num * local_best.den[4][B] > (__int128)local_best.num[4][B] * s_cnt) {
                    local_best.num[4][B] = num;
                    local_best.den[4][B] = s_cnt;
                    local_best.info[4][B][0] = max_di;
                    local_best.info[4][B][1] = dj;
                    local_best.info[4][B][2] = max_h;
                    local_best.c[4][B][0] = max_c2;
                    local_best.c[4][B][1] = c3;
                    for (int m = 0; m < NP; m++) local_best.rep[4][B][m] = cur_rep[m];
                }
            }
            for (int di = 21; di >= 0; di--) {
                int A = g_a_dir_A[di];
                int ch = g_a_parent_child_dir[di];
                int ch_off = g_a_dir_off[ch];
                int off = g_a_dir_off[di];
                int nC = g_a_dir_nC[di];
                int step = g_a_c2_step[di];
                for (int c2 = 0; c2 < nC; c2++) {
                    a_sum[off + c2] = static_cast<uint16_t>(a_sum[ch_off + c2] + a_sum[ch_off + c2 + step]);
                }
                if (need_AB[A][B]) {
                    int64_t scale = pow2[A] * pow3[B];
                    int max_h = -1, max_c2 = -1;
                    for (int c2 = 0; c2 < nC; c2++) {
                        int h = a_sum[off + c2];
                        if (h > max_h) { max_h = h; max_c2 = c2; }
                    }
                    int64_t num = static_cast<int64_t>(max_h) * scale;
                    if (local_best.num[A][B] < 0 ||
                        (__int128)num * local_best.den[A][B] > (__int128)local_best.num[A][B] * s_cnt) {
                        local_best.num[A][B] = num;
                        local_best.den[A][B] = s_cnt;
                        local_best.info[A][B][0] = di;
                        local_best.info[A][B][1] = dj;
                        local_best.info[A][B][2] = max_h;
                        local_best.c[A][B][0] = max_c2;
                        local_best.c[A][B][1] = c3;
                        for (int m = 0; m < NP; m++) local_best.rep[A][B][m] = cur_rep[m];
                    }
                }
            }
        }
    }
}

static void rec(
    int k,
    const uint64_t *u_lo,
    const uint64_t *u_hi,
    int *cur_rep,
    int mode_pass,
    int pass1_lim,
    const int64_t ref_num[5][3],
    const int64_t ref_den[5][3],
    BucketBest &local_best
) {
    if (k == NP) {
        uint64_t s_lo[N2], s_hi[N2];
        int s_cnt = 0;
        for (int i2 = 0; i2 < N2; i2++) {
            uint64_t a = ~u_lo[i2];
            uint64_t b = (~u_hi[i2]) & FULL_HI;
            s_lo[i2] = a;
            s_hi[i2] = b;
            s_cnt += __builtin_popcountll(a) + __builtin_popcountll(b);
        }
        local_best.seen++;
        if (s_cnt < local_best.min_surv) {
            local_best.min_surv = s_cnt;
            for (int i = 0; i < NP; i++) local_best.worst_rep[i] = cur_rep[i];
        }
        if (mode_pass == 1 && s_cnt > pass1_lim) return;
        eval_orbit(s_lo, s_hi, s_cnt, cur_rep, mode_pass, ref_num, ref_den, local_best);
        return;
    }
    uint64_t nu_lo[N2], nu_hi[N2];
    for (int r = 0; r < g_n_reps[k]; r++) {
        const uint64_t *ml = g_m_lo[k] + static_cast<size_t>(r) * N2;
        const uint64_t *mh = g_m_hi[k] + static_cast<size_t>(r) * N2;
        for (int i2 = 0; i2 < N2; i2++) {
            nu_lo[i2] = u_lo[i2] | ml[i2];
            nu_hi[i2] = u_hi[i2] | mh[i2];
        }
        cur_rep[k] = r;
        rec(k + 1, nu_lo, nu_hi, cur_rep, mode_pass, pass1_lim, ref_num, ref_den, local_best);
    }
}

static BucketBest run_parallel_pass(int mode_pass, int pass1_lim, const int64_t ref_num[5][3], const int64_t ref_den[5][3]) {
    // Parallelize over (r0, r1, r2, r3, r4) tuples — plenty of balanced work for OpenMP
    struct Prefix { int r[5]; };
    std::vector<Prefix> prefixes;
    for (int r0 = 0; r0 < g_n_reps[0]; r0++)
      for (int r1 = 0; r1 < g_n_reps[1]; r1++)
        for (int r2 = 0; r2 < g_n_reps[2]; r2++)
          for (int r3 = 0; r3 < g_n_reps[3]; r3++)
            for (int r4 = 0; r4 < g_n_reps[4]; r4++)
              prefixes.push_back({{r0, r1, r2, r3, r4}});

    int nthreads = omp_get_max_threads();
    std::vector<BucketBest> tbest(nthreads);
    for (int t = 0; t < nthreads; t++) tbest[t].init_empty();

    #pragma omp parallel for schedule(dynamic, 1)
    for (size_t idx = 0; idx < prefixes.size(); idx++) {
        int tid = omp_get_thread_num();
        uint64_t u_lo[N2] = {0}, u_hi[N2] = {0};
        int cur_rep[NP] = {0};
        for (int k = 0; k < 5; k++) {
            int r = prefixes[idx].r[k];
            cur_rep[k] = r;
            const uint64_t *ml = g_m_lo[k] + static_cast<size_t>(r) * N2;
            const uint64_t *mh = g_m_hi[k] + static_cast<size_t>(r) * N2;
            for (int i2 = 0; i2 < N2; i2++) {
                u_lo[i2] |= ml[i2];
                u_hi[i2] |= mh[i2];
            }
        }
        rec(5, u_lo, u_hi, cur_rep, mode_pass, pass1_lim, ref_num, ref_den, tbest[tid]);
    }

    BucketBest out;
    out.init_empty();
    for (int t = 0; t < nthreads; t++) out.merge_from(tbest[t]);
    return out;
}

extern "C" int solve_all_cosets(
    const int *reps_in,
    const uint64_t *all_lo,
    const uint64_t *all_hi,
    const uint64_t *b2_lo_in,
    const uint64_t *b2_hi_in,
    const int *b1_src_dir_in,
    const int *b1_src_c_in,
    const uint8_t *a4_pts_in,
    const int *a_parent_child_dir_in,
    const int *a_c2_step_in,
    const int *a_dir_A_in,
    const int *a_dir_nC_in,
    const int *a_dir_off_in,
    const int *b_dir_B_in,
    const int *b_dir_nC_in,
    const int64_t *alpha_num_in,
    const int64_t *alpha_den_in,
    int p1_lim,
    int64_t *out_num,
    int64_t *out_den,
    int *out_info,
    int *out_c,
    int *out_rep,
    uint64_t *out_stats
) {
    size_t offset = 0;
    for (int k = 0; k < NP; k++) {
        g_n_reps[k] = reps_in[k];
        g_m_lo[k] = all_lo + offset;
        g_m_hi[k] = all_hi + offset;
        offset += static_cast<size_t>(g_n_reps[k]) * N2;
    }
    for (int d = 0; d < 12; d++) {
        for (int cc = 0; cc < 9; cc++) {
            g_b2_lo[d][cc] = b2_lo_in[d * 9 + cc];
            g_b2_hi[d][cc] = b2_hi_in[d * 9 + cc];
        }
    }
    for (int d1 = 0; d1 < 4; d1++) {
        g_b1_src_dir[d1] = b1_src_dir_in[d1];
        for (int c1 = 0; c1 < 3; c1++)
            for (int m = 0; m < 3; m++)
                g_b1_src_c[d1][c1][m] = b1_src_c_in[(d1 * 3 + c1) * 3 + m];
    }
    std::memcpy(g_a4_pts, a4_pts_in, sizeof(g_a4_pts));
    for (int i = 0; i < ND2; i++) {
        g_a_parent_child_dir[i] = a_parent_child_dir_in[i];
        g_a_c2_step[i] = a_c2_step_in[i];
        g_a_dir_A[i] = a_dir_A_in[i];
        g_a_dir_nC[i] = a_dir_nC_in[i];
        g_a_dir_off[i] = a_dir_off_in[i];
    }
    for (int j = 0; j < ND3; j++) {
        g_b_dir_B[j] = b_dir_B_in[j];
        g_b_dir_nC[j] = b_dir_nC_in[j];
    }
    for (int A = 0; A < 5; A++) {
        for (int B = 0; B < 3; B++) {
            g_alpha_num[A][B] = alpha_num_in[A * 3 + B];
            g_alpha_den[A][B] = alpha_den_in[A * 3 + B];
        }
    }

    int64_t dummy_num[5][3], dummy_den[5][3];
    for (int A = 0; A < 5; A++) {
        for (int B = 0; B < 3; B++) {
            dummy_num[A][B] = (A == 0 && B == 0) ? 1 : -1;
            dummy_den[A][B] = 1;
        }
    }

    BucketBest p1 = run_parallel_pass(1, p1_lim, dummy_num, dummy_den);
    BucketBest p2 = run_parallel_pass(2, p1_lim, p1.num, p1.den);
    p2.merge_from(p1);

    for (int A = 0; A < 5; A++) {
        for (int B = 0; B < 3; B++) {
            int idx = A * 3 + B;
            out_num[idx] = p2.num[A][B];
            out_den[idx] = p2.den[A][B];
            out_info[idx * 3 + 0] = p2.info[A][B][0];
            out_info[idx * 3 + 1] = p2.info[A][B][1];
            out_info[idx * 3 + 2] = p2.info[A][B][2];
            out_c[idx * 2 + 0] = p2.c[A][B][0];
            out_c[idx * 2 + 1] = p2.c[A][B][1];
            for (int k = 0; k < NP; k++) out_rep[idx * NP + k] = p2.rep[A][B][k];
        }
    }
    out_stats[0] = p1.seen;
    out_stats[1] = p1.evaluated;
    out_stats[2] = p2.evaluated - p1.evaluated;
    out_stats[3] = static_cast<uint64_t>(p1.min_surv);
    out_stats[4] = static_cast<uint64_t>(omp_get_max_threads());
    return 0;
}
