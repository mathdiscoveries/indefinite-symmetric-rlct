"""Hermetic exact computations for indefinite symmetric matrix factorization.

Every quantity is an exact rational (`fractions.Fraction`) or exact integer.
Nothing here reads the manuscript or any metadata file.
"""

# Standard Library
from fractions import Fraction as Fr

# First Party
from ouropen_emit import Emitter

ZERO_MAX_DIM = 8  # exhaustive zero-target checks on 0 <= p, q <= 8, 1 <= N <= 8
NZ_MAX_DIM = 6  # exhaustive nonzero-target & rank-stratum checks up to dim 6
WALL_MAX_DIM = 8  # Corollaries 16 and 17 checks up to dim 8
WITNESS_LINES = 8  # lines printed in the Section 7 witness box


def rlct(p: int, q: int, N: int, rp: int = 0, rm: int = 0):
    """Exact RLCT (Fraction) and box multiplicity (1 or 2)."""
    r = rp + rm
    p_ = p - rp
    q_ = q - rm
    N_ = N - r
    p_bar = max(p_, q_)
    q_bar = min(p_, q_)
    k = min(q_bar, N_)
    num = (r * (2 * N - r + 1) + k * (2 * N_ - k + 1) +
           (p_bar - k) * (N_ - k))
    m_box = 2 if (p_ == q_ and 1 <= q_ <= N_) else 1
    return Fr(num, 4), m_box


def mult_loc(p: int, q: int, N: int, rp: int, rm: int, rank_w: int) -> int:
    """Pointwise local multiplicity at a zero of stacked rank rank_w."""
    r = rp + rm
    p_ = p - rp
    q_ = q - rm
    N_ = N - r
    return 2 if (p_ == q_ and 1 <= q_ <= N_ and rank_w < r + q_) else 1


def recursive_zero(p: int, q: int, N: int):
    """Independent zero-target blow-up recursion (without closed form)."""
    memo = {}

    def solve(a, b, n):
        if a < b:
            a, b = b, a
        key = (a, b, n)
        if key in memo:
            return memo[key]
        if n == 0 or (a == 0 and b == 0):
            return Fr(0), 1
        if b == 0:
            res = (Fr(a * n, 4), 1)
            memo[key] = res
            return res
        rad = Fr((a + b) * n, 4)
        sub_lam, sub_m = solve(a - 1, b - 1, n - 1)
        sph_lam = sub_lam + Fr(n, 2)
        if rad < sph_lam:
            res = (rad, 1)
        elif rad > sph_lam:
            res = (sph_lam, sub_m)
        else:
            res = (rad, sub_m + 1)
        memo[key] = res
        return res

    return solve(p, q, N)


def fmt_fr(x: Fr) -> str:
    """Clean exact TeX/plain string for a Fraction."""
    if x.denominator == 1:
        return str(x.numerator)
    return f'{x.numerator}/{x.denominator}'


def witness():
    """The Section 7 witness box, executed statement for statement."""
    cases = [(4, 0, 2, 0, 0), (4, 1, 2, 0, 0), (4, 2, 2, 0, 0),
             (2, 2, 3, 1, 1), (2, 2, 3, 2, 0), (3, 3, 4, 2, 1),
             (3, 3, 4, 3, 0)]
    out = []
    for p, q, N, rp, rm in cases:
        r, P, Q, M = rp + rm, p - rp, q - rm, N - rp - rm
        k = min(P, Q, M)
        n = r * (2 * N - r + 1) + k * (2 * M - k + 1) + (max(P, Q) - k) * (
            M - k)
        out.append((Fr(n, 4), 2 if P == Q and 1 <= Q <= M else 1))
    seq = [out[0][0], out[1][0], out[2][0]]
    s1 = (out[3], out[4])
    s2 = (out[5], out[6])
    return seq, s1, s2


def mat_mul(A, B):
    """Exact Fraction matrix product."""
    rows, inner, cols = len(A), len(B), len(B[0])
    return [[sum(A[i][k] * B[k][j] for k in range(inner))
             for j in range(cols)] for i in range(rows)]


def mat_t(A):
    """Exact transpose."""
    return [[A[i][j] for i in range(len(A))] for j in range(len(A[0]))]


def mat_sub(A, B):
    """Exact entrywise matrix difference."""
    return [[A[i][j] - B[i][j] for j in range(len(A[0]))]
            for i in range(len(A))]


def mat_add(A, B):
    """Exact entrywise matrix sum."""
    return [[A[i][j] + B[i][j] for j in range(len(A[0]))]
            for i in range(len(A))]


def det3(M):
    """Exact 3x3 determinant over Fraction."""
    return (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) -
            M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0]) +
            M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]))


def _check_schur_case(e: Emitter, tag: str, a: Fr, v: list[Fr]) -> Fr:
    """Verify B^T = B, B^2 = A, det(B) = gamma, and full block identity."""
    q = len(v)
    b_sq = sum(x * x for x in v)
    gamma = Fr(1) / a
    e.check(f'schur_{tag}_norm', a * a - b_sq == Fr(1))

    eye = [[Fr(1 if i == j else 0) for j in range(q)] for i in range(q)]
    vvT = [[v[i] * v[j] for j in range(q)] for i in range(q)]
    A = [[eye[i][j] - vvT[i][j] / (a * a) for j in range(q)] for i in range(q)]
    coeff = Fr(1) / (a * a * (1 + gamma))
    B = [[eye[i][j] - coeff * vvT[i][j] for j in range(q)] for i in range(q)]

    e.check(f'schur_{tag}_B_sym', B == mat_t(B))
    e.check(f'schur_{tag}_B_sq', mat_mul(B, B) == A)
    e.check(f'schur_{tag}_det_B', det3(B) == gamma)

    # Full (2,2) block identity U2^T U2 - V2^T V2 = T^T T - S^T S + E.
    x = [Fr(1, 3), Fr(-1, 2)]
    T = [[Fr(1, 2), Fr(1, 4)], [Fr(-1, 3), Fr(2, 5)]]
    U_hat = [x] + T
    V2 = [[Fr(1, 2), Fr(-1, 4)], [Fr(1, 3), Fr(1, 2)], [Fr(-1, 5), Fr(1, 3)]]
    V2Tv = [sum(V2[i][j] * v[i] for i in range(q)) for j in range(2)]
    z = [a * x[j] - V2Tv[j] for j in range(2)]
    S = mat_mul(B, V2)
    lhs = mat_sub(mat_mul(mat_t(U_hat), U_hat), mat_mul(mat_t(V2), V2))
    E = [[(V2Tv[i] * z[j] + z[i] * V2Tv[j] + z[i] * z[j]) / (a * a)
          for j in range(2)] for i in range(2)]
    rhs = mat_add(mat_sub(mat_mul(mat_t(T), T), mat_mul(mat_t(S), S)), E)
    e.check(f'schur_{tag}_block_identity', lhs == rhs)
    return gamma


def check_schur_identity(e: Emitter):
    """Exact rational verification of B^2 = A, det(B) = gamma, and block ID."""
    a = Fr(5, 4)
    v = [Fr(1, 4), Fr(1, 2), Fr(1, 2)]
    b = Fr(3, 4)
    gamma = _check_schur_case(e, 'pyth', a, v)
    e.check('schur_pythagorean', sum(x * x for x in v) == b * b)
    e.check('schur_gamma_val', gamma == Fr(4, 5))

    # Full identical verification at v = 0 (a = 1, gamma = 1).
    gamma0 = _check_schur_case(e, 'v0', Fr(1), [Fr(0), Fr(0), Fr(0)])
    e.check('schur_v0_gamma', gamma0 == Fr(1))

    e.emit('schur_a', a, tex=fmt_fr(a), note='exact Pythagorean norm a = ||u||')
    e.emit('schur_b', b, tex=fmt_fr(b), note='exact Pythagorean norm b = ||v||')
    e.emit('schur_gamma', gamma, tex=fmt_fr(gamma),
           note='exact Schur determinant gamma = 1/a')


def main() -> None:
    e = Emitter()

    # 1. Exhaustive zero-target closed form vs blow-up recursion & radial gap.
    zero_checked = 0
    for N in range(1, ZERO_MAX_DIM + 1):
        for p in range(0, ZERO_MAX_DIM + 1):
            for q in range(0, ZERO_MAX_DIM + 1):
                if p + q == 0:
                    continue
                cf = rlct(p, q, N, 0, 0)
                rec = recursive_zero(p, q, N)
                e.check(f'zero_rec_{p}_{q}_{N}', cf == rec)
                P, Q = max(p, q), min(p, q)
                rad = Fr((P + Q) * N, 4)
                diff4 = 4 * (rad - cf[0])
                if Q == 0:
                    e.check(f'rad_base_{p}_{q}_{N}',
                            diff4 == 0 and cf[1] == 1)
                elif Q <= N:
                    e.check(f'rad_gap_le_{p}_{q}_{N}',
                            diff4 == Q * (P - 1))
                    e.check(f'rad_res_{p}_{q}_{N}',
                            (diff4 == 0) == (P == 1 and Q == 1))
                else:
                    e.check(f'rad_gap_gt_{p}_{q}_{N}',
                            diff4 == N * (P + Q - N - 1) and diff4 >= 2)
                zero_checked += 1
    e.emit('zero_max_dim', ZERO_MAX_DIM,
           note='input_param: upper dimension bound for zero-target audit')
    e.emit('zero_configs', zero_checked,
           note='total zero-target triples (p, q, N) audited against recursion')

    # 2. Exhaustive nonzero-target pivot steps & rank-stratum invariance.
    nz_configs = 0
    nz_strata = 0
    for N in range(1, NZ_MAX_DIM + 1):
        for p in range(0, NZ_MAX_DIM + 1):
            for q in range(0, NZ_MAX_DIM + 1):
                if p + q == 0:
                    continue
                for rp in range(0, min(p, N) + 1):
                    for rm in range(0, min(q, N - rp) + 1):
                        cf = rlct(p, q, N, rp, rm)
                        if rp >= 1:
                            if N == 1 or (p - 1 + q == 0):
                                e.check(f'rp_step_{p}_{q}_{N}_{rp}_{rm}',
                                        cf == (Fr(N, 2), 1))
                            else:
                                sub = rlct(p - 1, q, N - 1, rp - 1, rm)
                                e.check(f'rp_step_{p}_{q}_{N}_{rp}_{rm}',
                                        cf == (sub[0] + Fr(N, 2), sub[1]))
                        if rm >= 1:
                            if N == 1 or (p + q - 1 == 0):
                                e.check(f'rm_step_{p}_{q}_{N}_{rp}_{rm}',
                                        cf == (Fr(N, 2), 1))
                            else:
                                sub = rlct(p, q - 1, N - 1, rp, rm - 1)
                                e.check(f'rm_step_{p}_{q}_{N}_{rp}_{rm}',
                                        cf == (sub[0] + Fr(N, 2), sub[1]))
                        r = rp + rm
                        p_, q_, N_ = p - rp, q - rm, N - r
                        k = min(p_, q_, N_)
                        for s in range(0, k + 1):
                            reg = (Fr(r * (2 * N - r + 1), 4) +
                                   Fr(s * (2 * N_ - s + 1), 4))
                            if N_ - s == 0 or (p_ - s == 0 and q_ - s == 0):
                                loc_lam, loc_m = reg, 1
                            else:
                                sub_lam, sub_m = rlct(p_ - s, q_ - s,
                                                      N_ - s, 0, 0)
                                loc_lam, loc_m = reg + sub_lam, sub_m
                            pred_m = mult_loc(p, q, N, rp, rm, r + s)
                            e.check(f'stratum_{p}_{q}_{N}_{rp}_{rm}_{s}',
                                    loc_lam == cf[0] and loc_m == pred_m)
                            # Stopping-depth count after Theorem 7: peel
                            # h >= s matched pairs, then contract radially.
                            costs = [2 * sum(N - j for j in range(r + h)) +
                                     (p_ + q_ - 2 * h) * (N_ - h)
                                     for h in range(s, k + 1)]
                            best = min(costs)
                            e.check(f'depth_{p}_{q}_{N}_{rp}_{rm}_{s}',
                                    best == 4 * cf[0] and
                                    costs.count(best) == pred_m)
                            nz_strata += 1
                        nz_configs += 1
    e.emit('nz_max_dim', NZ_MAX_DIM,
           note='input_param: upper dimension bound for nonzero-target audit')
    e.emit('nz_configs', nz_configs,
           note='total feasible (p, q, N, r_+, r_-) tuples audited')
    e.emit('nz_strata', nz_strata,
           note='total rank-s strata verified for local RLCT constancy & drop')

    # 3. Corollary 16: equality wall, strict excess, and separation ratios.
    wall_count = 0
    wall_all_eq_count = 0
    excess_count = 0
    for N in range(1, WALL_MAX_DIM + 1):
        for p in range(0, WALL_MAX_DIM + 1):
            for q in range(0, WALL_MAX_DIM + 1):
                if p + q == 0:
                    continue
                lam, _ = rlct(p, q, N, 0, 0)
                P, Q = max(p, q), min(p, q)
                diff4 = 4 * lam - Fr(N * (N + 1))
                expected = Fr((N - Q) * (P - N - 1)) if Q <= N else Fr(0)
                e.check(f'wall_id_{p}_{q}_{N}', diff4 == expected)
                e.check(f'wall_iff_{p}_{q}_{N}',
                        (lam > Fr(N * (N + 1), 4)) == (Q < N and P >= N + 2))
                if lam == Fr(N * (N + 1), 4):
                    wall_all_eq_count += 1
                if Q < N and P == N + 1:
                    wall_count += 1
                if Q < N and P >= N + 2:
                    excess_count += 1
    e.emit('wall_max_dim', WALL_MAX_DIM,
           note='input_param: upper bound for Corollary 16 algebraic audit')
    e.emit('wall_count', wall_count,
           note='ordered triples on the equality wall P = N + 1, Q < N')
    e.emit('wall_all_eq_count', wall_all_eq_count,
           note='all ordered triples with lambda = N(N+1)/4 (wall + plateau)')
    e.emit('excess_count', excess_count,
           note='ordered triples with strict excess lambda > N(N+1)/4')

    # Concrete Corollary 16 witnesses.
    lam_w312, _ = rlct(3, 1, 2, 0, 0)
    lam_e412, _ = rlct(4, 1, 2, 0, 0)
    sym_n2 = Fr(2 * 3, 4)
    sym_n3 = Fr(3 * 4, 4)
    e.check('wall_312', lam_w312 == sym_n2)
    e.check('excess_412', lam_e412 > sym_n2)
    e.emit('lam_wall_312', lam_w312, tex=fmt_fr(lam_w312),
           note='RLCT at equality wall (3, 1, 2)')
    e.emit('lam_excess_412', lam_e412, tex=fmt_fr(lam_e412),
           note='RLCT at strict excess (4, 1, 2)')
    e.emit('sym_half_n3', sym_n3, tex=fmt_fr(sym_n3),
           note='N(N+1)/4 at N = 3')

    # Ratio witnesses at N = 2, H_tot = 8.
    H_ex = 8
    lam_802, _ = rlct(H_ex, 0, 2, 0, 0)
    lam_712, _ = rlct(H_ex - 1, 1, 2, 0, 0)
    lam_622, _ = rlct(H_ex - 2, 2, 2, 0, 0)
    rat_psd = lam_802 / lam_622
    rat_indef = lam_712 / lam_622
    e.check('ratio_n2_h8_psd', rat_psd == Fr(H_ex, 3))
    e.check('ratio_n2_h8_indef', rat_indef == Fr(H_ex * 1 + 2, 6))
    e.emit('ratio_ex_H', H_ex, note='input_param: total width H_tot in ratio example')
    e.emit('lam_802', lam_802, tex=fmt_fr(lam_802), note='RLCT at (8, 0, 2)')
    e.emit('lam_712', lam_712, tex=fmt_fr(lam_712), note='RLCT at (7, 1, 2)')
    e.emit('lam_622', lam_622, tex=fmt_fr(lam_622), note='RLCT at (6, 2, 2)')
    e.emit('ratio_psd_82', rat_psd, tex=fmt_fr(rat_psd),
           note='ratio lambda(8,0,2)/lambda(6,2,2)')
    e.emit('ratio_indef_82', rat_indef, tex=fmt_fr(rat_indef),
           note='ratio lambda(7,1,2)/lambda(6,2,2)')

    # 4. Corollary 17: negative-neuron strict decrease.
    neg_drops = 0
    for N in range(1, NZ_MAX_DIM + 1):
        for p in range(N + 2, N + NZ_MAX_DIM + 1):
            for q in range(0, N):
                l1, _ = rlct(p, q, N, 0, 0)
                l2, _ = rlct(p, q + 1, N, 0, 0)
                e.check(f'neg_drop_{p}_{q}_{N}',
                        l2 - l1 == Fr(N + 1 - p, 4) and l2 < l1)
                neg_drops += 1
    e.emit('neg_drop_count', neg_drops,
           note='negative-neuron step decreases verified in Corollary 17 sweep')

    l402, _ = rlct(4, 0, 2, 0, 0)
    l412, _ = rlct(4, 1, 2, 0, 0)
    l422, _ = rlct(4, 2, 2, 0, 0)
    l302, _ = rlct(3, 0, 2, 0, 0)
    delta_42 = l412 - l402
    e.check('chain_n2', l302 < l402 and l412 < l402 and delta_42 == Fr(-1, 4))
    e.emit('lam_302', l302, tex=fmt_fr(l302), note='RLCT at (3, 0, 2)')
    e.emit('lam_402', l402, tex=fmt_fr(l402), note='RLCT at (4, 0, 2)')
    e.emit('lam_412', l412, tex=fmt_fr(l412), note='RLCT at (4, 1, 2)')
    e.emit('lam_422', l422, tex=fmt_fr(l422), note='RLCT at (4, 2, 2)')
    e.emit('drop_delta_42', delta_42, tex=fmt_fr(delta_42),
           note='RLCT change (4,0,2) -> (4,1,2)')

    # 5. Corollary 18: target-signature splitting table & witnesses.
    split_specs = [
        ('(2,2,3)', 2, 2, 3, 1, 1, 'mult.\\ split'),
        ('(2,2,3)', 2, 2, 3, 2, 0, 'mult.\\ split'),
        ('(3,3,4)', 3, 3, 4, 2, 1, 'RLCT split'),
        ('(3,3,4)', 3, 3, 4, 3, 0, 'RLCT split'),
        ('(3,1,2)', 3, 1, 2, 1, 0, 'sign flip'),
        ('(3,1,2)', 3, 1, 2, 0, 1, 'sign flip'),
    ]
    split_rows = []
    for arch, p, q, N, rp, rm, tag in split_specs:
        lam, mb = rlct(p, q, N, rp, rm)
        r = rp + rm
        p_, q_, N_ = p - rp, q - rm, N - r
        k = min(p_, q_, N_)
        m_top = mult_loc(p, q, N, rp, rm, r + k)
        split_rows.append(
            f'${arch}$ & $({rp},{rm})$ & $({p_},{q_},{N_})$ & '
            f'${fmt_fr(lam)}$ & ${mb}$ & ${m_top}$ & {tag} \\\\'
        )
    e.emit_table('split_rows', '\n'.join(split_rows))

    # Emit exact splitting values referenced in text.
    l223_11, m223_11 = rlct(2, 2, 3, 1, 1)
    l223_20, m223_20 = rlct(2, 2, 3, 2, 0)
    l334_21, m334_21 = rlct(3, 3, 4, 2, 1)
    l334_30, m334_30 = rlct(3, 3, 4, 3, 0)
    l312_10, m312_10 = rlct(3, 1, 2, 1, 0)
    l312_01, m312_01 = rlct(3, 1, 2, 0, 1)
    e.emit('split_223_lam', l223_11, tex=fmt_fr(l223_11),
           note='common RLCT at (2,2,3) rank 2')
    e.emit('split_334_21', l334_21, tex=fmt_fr(l334_21),
           note='RLCT at (3,3,4), signature (2,1)')
    e.emit('split_334_30', l334_30, tex=fmt_fr(l334_30),
           note='RLCT at (3,3,4), signature (3,0)')
    e.emit('split_312_10', l312_10, tex=fmt_fr(l312_10),
           note='RLCT at (3,1,2), signature (1,0)')
    e.emit('split_312_01', l312_01, tex=fmt_fr(l312_01),
           note='RLCT at (3,1,2), signature (0,1)')

    # 6. Representative benchmark table spanning all model regimes.
    bench_specs = [
        ('PSD Gram ($p<N$)', 2, 0, 4, 1, 0),
        ('PSD Gram ($p>N$)', 5, 0, 3, 0, 0),
        ('2-mat. bil. ($H<N$)', 2, 2, 3, 0, 0),
        ('2-mat. bil. ($H=N$)', 3, 3, 3, 0, 0),
        ('2-mat. bil. ($H>N$)', 4, 4, 3, 0, 0),
        ('Equality wall', 3, 1, 2, 0, 0),
        ('Strict excess', 4, 1, 2, 0, 0),
    ]
    bench_rows = []
    for label, p, q, N, rp, rm in bench_specs:
        lam, mb = rlct(p, q, N, rp, rm)
        r = rp + rm
        k = min(p - rp, q - rm, N - r)
        m_top = mult_loc(p, q, N, rp, rm, r + k)
        bench_rows.append(
            f'{label} & $({p},{q},{N})$ & $({rp},{rm})$ & '
            f'${fmt_fr(lam)}$ & ${mb}$ & ${m_top}$ \\\\'
        )
    e.emit_table('benchmark_rows', '\n'.join(bench_rows))

    # Verify PSD Gram formula matches Drton-McCormack-Windisch minus 1/2.
    l_psd_ex, _ = rlct(2, 0, 4, 1, 0)
    e.check('dmw_match', l_psd_ex == Fr(4 * 2 + 1 * (4 - 2 + 1), 4))
    e.emit('psd_ex_lam', l_psd_ex, tex=fmt_fr(l_psd_ex),
           note='PSD Gram RLCT at (p=2, N=4, r_+=1)')
    l_psd_over, _ = rlct(5, 0, 3, 0, 0)
    e.emit('psd_over_lam', l_psd_over, tex=fmt_fr(l_psd_over),
           note='Overcomplete PSD Gram RLCT at (p=5, N=3, r_+=0)')
    l_bil_23, m_bil_23 = rlct(2, 2, 3, 0, 0)
    e.emit('bil_23_lam', l_bil_23, tex=fmt_fr(l_bil_23),
           note='Bilinear MLP RLCT at H=2, N=3')

    # Section 7 factor-analysis comparison at p = 2, k = r = 1: the general
    # formula printed in the cited v2 Theorems 1.1 and 4.8 versus its
    # saturated-case Lemma 3.4(2) and Proposition 5.1 values.
    fa_p, fa_k, fa_r = 2, 1, 1
    fa_general = Fr(fa_p * (fa_k + 2) + fa_r * (fa_p - fa_k + 1), 4)
    fa_saturated = Fr(fa_p * (fa_p + 1), 4)
    fa_prop51 = Fr(2 * fa_p - 1, 2)
    fa_d_r = (fa_r + 1) * fa_p - fa_r * (fa_r - 1) // 2
    e.check('fa_saturated_regime', fa_d_r > fa_p * (fa_p + 1) // 2)
    e.check('fa_saturated_eq_prop51', fa_saturated == fa_prop51)
    e.check('fa_discrepancy', fa_general != fa_saturated)
    e.emit('fa_general_val', fa_general, tex=fmt_fr(fa_general),
           note='cited general factor-analysis formula at p = 2, k = r = 1')
    e.emit('fa_saturated_val', fa_saturated, tex=fmt_fr(fa_saturated),
           note='cited saturated factor-analysis value at p = 2, k = r = 1')

    # 7. Exact rational Schur square-root & block identity verification.
    check_schur_identity(e)

    # 8. Section 7 witness box verification.
    w_seq, w_s1, w_s2 = witness()
    e.check('witness_seq', w_seq == [Fr(2), Fr(7, 4), Fr(3, 2)])
    e.check('witness_s1', w_s1 == ((Fr(3), 2), (Fr(3), 1)))
    e.check('witness_s2', w_s2 == ((Fr(5), 1), (Fr(21, 4), 1)))
    e.emit('witness_lines', WITNESS_LINES,
           note='input_param: lines in the Section 7 witness box')

    e.save()


if __name__ == '__main__':
    main()
