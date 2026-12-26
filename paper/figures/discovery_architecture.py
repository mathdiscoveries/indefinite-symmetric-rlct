"""Section 1 figure: zero-diffeomorphism proof and verification architecture.

Standalone box-and-arrow diagram. Writes discovery_architecture.png
(4.35 x 3.15 in, landscape-compact with generous padding and arrows,
300 DPI) next to this script.
"""

# Standard Library
import os

# Third Party
import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import FancyArrowPatch  # noqa: E402
from matplotlib.patches import FancyBboxPatch  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
plt.rcParams.update({
    'font.size': 8.2,
    'font.family': 'serif',
    'mathtext.fontset': 'cm',
})

BLUE = '#dbe7f3'
TEAL = '#d9efe9'
RED = '#f6dedb'
GREY = '#ececec'

# (key, x, y, w, h, text, colour); coordinates in a 128 x 114 canvas.
BOXES = [
    ('search', 64.0, 106.5, 123.0, 10.6,
     'exact rational recursion sweeps & sublevel checks\n'
     'with blind falsification (motivation only)', GREY),
    ('base', 30.5, 88.0, 56.0, 14.4,
     r'Prop. 4: PSD base case' '\n'
     r'$q=0,\ M_0=0$' '\n'
     r'$\lambda=pN/4,\ m=1$', BLUE),
    ('zero', 97.5, 88.0, 56.0, 14.4,
     r'Thm 5: zero-target law' '\n'
     r'$\ell^\infty$ pyramids + inner cone' '\n'
     r'resonance at $P=Q=1$', BLUE),
    ('witt', 30.5, 68.0, 56.0, 14.8,
     r'Thm 6: rank strata' '\n'
     r'congruence + $O(p,q)$ Witt' '\n'
     r'$r\leq\mathrm{rank}(W)\leq r+k$', TEAL),
    ('pivot', 97.5, 68.0, 56.0, 14.8,
     r'Thm 7, Steps 2-3' '\n'
     r'Householder $Q_u$, Schur $B$' '\n'
     r'nonzero & isotropic pivots', TEAL),
    ('thm1a', 30.5, 47.6, 56.0, 15.2,
     r'Thm 7, Step 4 (local)' '\n'
     r'balanced $p^\prime=q^\prime\in[1,N^\prime]$:' '\n'
     r'drop $2\to1$ at rank $r+q^\prime$', RED),
    ('thm1b', 97.5, 47.6, 56.0, 15.2,
     r'Thms 8, 10 & Cor. 9' '\n'
     r'finite subcover on $W_0\cap Z$' '\n'
     r'compact & pure max-rank', RED),
    ('models', 30.5, 27.0, 56.0, 15.2,
     r'Prop. 12, Cors. 13-15' '\n'
     r'Gaussian $L^2$ transfer' '\n'
     r'PSD, bilinear, quadratic', RED),
    ('phase', 97.5, 27.0, 56.0, 15.2,
     r'Cors. 16-18: transitions' '\n'
     r'excess $\lambda>N(N+1)/4$,' '\n'
     r'neg.-row drop & splits', RED),
    ('lean', 30.5, 6.2, 56.0, 15.4,
     'Lean 4 kernel check\n'
     '14 of 14 compared claims\n'
     '(12 main + 2 support)', GREY),
    ('replay', 97.5, 6.2, 56.0, 15.4,
     'hermetic exact replay\n'
     'compute.py (Fraction)\n'
     '640 zero, 2423 feasible', GREY),
]

ARROWS = [
    ('search', 'base', 'dashed'),
    ('search', 'zero', 'dashed'),
    ('base', 'zero', 'solid'),
    ('zero', 'thm1a', 'solid'),
    ('witt', 'thm1a', 'solid'),
    ('pivot', 'thm1a', 'solid'),
    ('thm1a', 'thm1b', 'solid'),
    ('thm1a', 'models', 'solid'),
    ('thm1b', 'models', 'solid'),
    ('thm1b', 'phase', 'solid'),
    ('models', 'lean', 'solid'),
    ('phase', 'lean', 'solid'),
    ('phase', 'replay', 'solid'),
]

ROUTES = {
    ('zero', 'thm1a'): ((69.0, 81.2), (59.2, 54.8)),
    ('pivot', 'thm1a'): ((69.0, 61.2), (59.2, 51.0)),
    ('thm1b', 'models'): ((69.0, 40.4), (59.2, 34.0)),
    ('phase', 'lean'): ((69.0, 19.6), (59.2, 13.4)),
}


def main():
    fig, ax = plt.subplots(figsize=(4.35, 3.15))
    ax.set_xlim(0, 128)
    ax.set_ylim(-2.4, 113.0)
    ax.axis('off')
    pos = {}
    for key, x, y, w, h, text, col in BOXES:
        ax.add_patch(FancyBboxPatch(
            (x - w / 2, y - h / 2), w, h,
            boxstyle='round,pad=0.35,rounding_size=2.0',
            fc=col, ec='0.3', lw=0.70, zorder=2
        ))
        ax.text(
            x, y, text, ha='center', va='center',
            fontsize=8.1, linespacing=1.14, zorder=3
        )
        pos[key] = (x, y, w, h)

    for a, b, style in ARROWS:
        xa, ya, wa, ha = pos[a]
        xb, yb, wb, hb = pos[b]
        if (a, b) in ROUTES:
            start, end = ROUTES[(a, b)]
        elif abs(ya - yb) < 1:
            start = (xa + wa / 2 + 0.5, ya)
            end = (xb - wb / 2 - 0.5, yb)
        else:
            start = (xa, ya - ha / 2 - 0.45)
            end = (xb, yb + hb / 2 + 0.45)
        ax.add_patch(FancyArrowPatch(
            start, end, arrowstyle='-|>', mutation_scale=7.5,
            lw=0.72, color='0.25', linestyle=style, zorder=1
        ))

    fig.subplots_adjust(left=0.008, right=0.992, bottom=0.008, top=0.992)
    fig.savefig(os.path.join(HERE, 'discovery_architecture.png'), dpi=300)


if __name__ == '__main__':
    main()
