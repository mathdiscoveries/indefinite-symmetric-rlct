"""Page-1 hero figure: (p, q) phase diagram at N = 3 and signature transitions.

Standalone: recomputes every plotted value with exact rationals.
Writes hero.png (6.51 in x 1.58 in at 300 DPI) next to this script.
"""

# Standard Library
from fractions import Fraction as Fr
import os

# Third Party
import matplotlib

matplotlib.use('Agg')
import matplotlib.patches as mpatches  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
plt.rcParams.update({
    'font.size': 8,
    'font.family': 'serif',
    'mathtext.fontset': 'cm',
})


def rlct_zero(p: int, q: int, N: int):
    p_bar, q_bar = max(p, q), min(p, q)
    k = min(q_bar, N)
    lam = Fr(k * (2 * N - k + 1) + (p_bar - k) * (N - k), 4)
    m_box = 2 if (p == q and 1 <= q <= N) else 1
    return lam, m_box


def fmt_fr(x: Fr) -> str:
    if x.denominator == 1:
        return str(x.numerator)
    return f'{x.numerator}/{x.denominator}'


def main():
    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(6.51, 1.58), gridspec_kw={'width_ratios': [1.05, 1.15]}
    )

    # Left panel: exact (p, q) phase diagram at N = 3, M_0 = 0.
    N = 3
    sym_half = Fr(N * (N + 1), 4)  # 3
    p_max, q_max = 6, 5
    col_below = '#d8e7f4'   # lambda < N(N+1)/4
    col_wall = '#f6eed7'    # lambda = N(N+1)/4 (plateau or P = N + 1 wall)
    col_excess = '#f4cfc9'  # lambda > N(N+1)/4 (Q < N and P >= N + 2)
    col_empty = '#f2f2f2'

    for p in range(p_max + 1):
        for q in range(q_max + 1):
            if p == 0 and q == 0:
                fc, label, m_box = col_empty, '—', 1
            else:
                lam, m_box = rlct_zero(p, q, N)
                if lam < sym_half:
                    fc = col_below
                elif lam == sym_half:
                    fc = col_wall
                else:
                    fc = col_excess
                label = fmt_fr(lam)
            ec = '#1f4e79' if m_box == 2 else '#b8b8b8'
            lw = 1.4 if m_box == 2 else 0.5
            zorder = 3 if m_box == 2 else 1
            rect = mpatches.Rectangle(
                (p - 0.48, q - 0.46), 0.96, 0.92,
                facecolor=fc, edgecolor=ec, linewidth=lw, zorder=zorder
            )
            ax1.add_patch(rect)
            ax1.text(
                p, q, label, ha='center', va='center',
                fontsize=6.3,
                fontweight='bold' if m_box == 2 else 'normal',
                color='#102a43' if m_box == 2 else '#222222',
                zorder=4
            )

    ax1.set_xlim(-0.55, p_max + 0.55)
    ax1.set_ylim(-0.55, q_max + 0.55)
    ax1.set_xticks(range(p_max + 1))
    ax1.set_yticks(range(q_max + 1))
    ax1.set_xlabel(r'positive rows $p$', labelpad=1.0, fontsize=7.4)
    ax1.set_ylabel(r'negative rows $q$', labelpad=1.0, fontsize=7.4)
    ax1.tick_params(labelsize=6.8, pad=1.5)
    ax1.set_title(
        r'exact $\lambda(p,q,3;0,0)$ (boxed: $m_{\mathrm{box}}=2,\,m_{\mathrm{loc}}^{\mathrm{top}}=1$)',
        fontsize=7.1, pad=3
    )
    ax1.spines['top'].set_visible(False)
    ax1.spines['right'].set_visible(False)

    # Compact legend strip above/inside? Place crisp colored key at top-right?
    # Better: small horizontal legend below? No, keep axes uncluttered and add
    # tiny indicator text in panel title/right margin? Let's place clean legend
    # patches neatly on ax2 or outside: actually a tiny 3-patch legend works
    # cleanly on top-right of ax1? Cells fill (0..6, 0..5), so put legend below
    # via figure or keep ax1 tight and put clean regime annotations.
    # Let's add a subtle 3-item legend strip along the very bottom of ax1?
    # No, let's place compact color badges above? Wait: 3 patches fit cleanly
    # below the title or as a shared top legend? Even cleaner: color-coded
    # subtitle in ax1 + direct curve labels in ax2!

    # Right panel: negative-neuron strict decrease at N = 2, M_0 = 0.
    N2 = 2
    qs = [0, 1, 2, 3, 4]
    sym_n2 = float(Fr(N2 * (N2 + 1), 4))  # 1.5
    ax2.axhline(sym_n2, color='0.45', lw=0.85, ls='--', zorder=1)
    ax2.text(
        4.08, sym_n2 + 0.08, r'plateau $N(N+1)/4 = 3/2$ ($q\geq 2$)',
        ha='right', va='bottom', fontsize=6.1, color='0.35'
    )

    styles = [
        (3, '#7f8c8d', ':', 's', r'$p=3$ (wall, $\Delta=0$)'),
        (4, '#1f4e79', '-', 'o', r'$p=4$ ($\Delta=-1/4$)'),
        (5, '#b03a2e', '-', '^', r'$p=5$ ($\Delta=-1/2$)'),
        (6, '#7b241c', '-', 'D', r'$p=6$ ($\Delta=-3/4$)'),
    ]
    for p_val, col, ls, mk, lab in styles:
        ys = [float(rlct_zero(p_val, q, N2)[0]) for q in qs]
        ax2.plot(
            qs, ys, linestyle=ls, marker=mk, color=col,
            ms=3.3, lw=1.1, label=lab, zorder=3
        )

    ax2.annotate(
        r'strict decrease' '\n' r'($p\geq 4,\,q<2$)',
        xy=(0.76, 2.48), xytext=(1.22, 2.74),
        fontsize=6.2, color='#7b241c',
        arrowprops={'arrowstyle': '->', 'lw': 0.7, 'color': '#7b241c'}
    )
    ax2.set_xticks(qs)
    ax2.set_xlim(-0.2, 4.2)
    ax2.set_ylim(1.25, 3.28)
    ax2.set_xlabel(r'negative rows $q$ added (at $N=2$, $M_0=0$)', labelpad=1.0, fontsize=7.4)
    ax2.set_ylabel(r'exact RLCT $\lambda(p,q,2;0,0)$', labelpad=1.0, fontsize=7.4)
    ax2.tick_params(labelsize=6.8, pad=1.5)
    ax2.set_title(
        r'negative-row step ($N=2$): $\Delta=(3-p)/4<0$ for $p\geq 4,\,q<2$',
        fontsize=7.0, pad=3
    )
    ax2.legend(
        loc='upper right', fontsize=6.0, frameon=False,
        handlelength=1.6, labelspacing=0.2, borderaxespad=0.15
    )
    ax2.spines['top'].set_visible(False)
    ax2.spines['right'].set_visible(False)

    # Compact legend strip for left panel color coding cleanly at bottom-left.
    leg_patches = [
        mpatches.Patch(facecolor=col_below, edgecolor='#b8b8b8',
                       label=r'$\lambda<3$'),
        mpatches.Patch(facecolor=col_wall, edgecolor='#b8b8b8',
                       label=r'$\lambda=3$'),
        mpatches.Patch(facecolor=col_excess, edgecolor='#b8b8b8',
                       label=r'$\lambda>3$'),
    ]
    ax1.legend(
        handles=leg_patches, loc='upper center',
        bbox_to_anchor=(0.5, -0.32), ncol=3,
        fontsize=6.2, frameon=False, handlelength=1.0, columnspacing=0.8
    )

    fig.subplots_adjust(
        left=0.065, right=0.985, bottom=0.31, top=0.85, wspace=0.26
    )
    fig.savefig(os.path.join(HERE, 'hero.png'), dpi=300)


if __name__ == '__main__':
    main()
