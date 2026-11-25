#!/usr/bin/env python3
"""
draw_ae_architecture.py  -  CleavageAutoencoder のエンコーダー構造図を生成する
出力: encoder_architecture.png
"""

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyBboxPatch

# ─────────────────────────────────────────────────────────
# レイアウト定数
# ─────────────────────────────────────────────────────────
FIG_W, FIG_H = 12, 13
BLOCK_W  = 3.2
BLOCK_H  = 0.52
X_CENTER = 4.8   # メインカラム中心 X

COLORS = {
    'input'   : '#4A90D9',
    'linear'  : '#5BA85A',
    'bn'      : '#E8A838',
    'relu'    : '#D96B4A',
    'dropout' : '#9B59B6',
    'latent'  : '#E84A4A',
}

INPUT_PARTS = [
    ('DNA one-hot',               400, '#4A90D9'),
    ('Chrom one-hot',              23, '#5BA85A'),
    ('Scalar (gap/gc/mm/proto)',    4, '#E8A838'),
    ('Scaled position',             1, '#9B59B6'),
]
INPUT_TOTAL = sum(d for _, d, _ in INPUT_PARTS)   # 428

HIDDEN_DIMS = [256, 128, 64]
LATENT_DIM  = 16
DROPOUT     = 0.2


def make_layers():
    rows = []
    rows.append(('Input', INPUT_TOTAL, COLORS['input'], f'{INPUT_TOTAL} dim', 'input'))
    for h in HIDDEN_DIMS:
        rows.append(('Linear',      h,    COLORS['linear'],  f'out: {h}',      'linear'))
        rows.append(('BatchNorm1d', h,    COLORS['bn'],      f'features: {h}', 'bn'))
        rows.append(('ReLU',        None, COLORS['relu'],    '',               'relu'))
        rows.append(('Dropout',     None, COLORS['dropout'], f'p={DROPOUT}',   'dropout'))
    rows.append(('Linear (latent)', LATENT_DIM, COLORS['linear'], f'out: {LATENT_DIM}', 'linear'))
    rows.append(('Latent z',        LATENT_DIM, COLORS['latent'],  f'{LATENT_DIM} dim',  'latent'))
    return rows


def draw_block(ax, cx, cy, label, ann, color, tag):
    lw = 1.8 if tag in ('input', 'latent') else 1.2
    ec = '#222222' if tag in ('input', 'latent') else '#555555'
    rect = FancyBboxPatch(
        (cx - BLOCK_W / 2, cy - BLOCK_H / 2), BLOCK_W, BLOCK_H,
        boxstyle='round,pad=0.05',
        facecolor=color, edgecolor=ec, linewidth=lw, alpha=0.88, zorder=3,
    )
    ax.add_patch(rect)
    ax.text(cx, cy + 0.06, label,
            ha='center', va='center', fontsize=10, fontweight='bold',
            color='white', zorder=4)
    if ann:
        ax.text(cx, cy - 0.14, ann,
                ha='center', va='center', fontsize=7.8,
                color='white', alpha=0.95, zorder=4)
    return cy + BLOCK_H / 2, cy - BLOCK_H / 2   # top, bottom


def draw_arrow(ax, x, y_from, y_to):
    ax.annotate('',
        xy=(x, y_to - 0.015), xytext=(x, y_from + 0.015),
        arrowprops=dict(arrowstyle='->', color='#444444',
                        lw=1.4, mutation_scale=14),
        zorder=2)


def main():
    layers    = make_layers()
    n         = len(layers)
    GAP       = 0.28
    STEP      = BLOCK_H + GAP
    y_start   = FIG_H - 0.9
    y_centers = [y_start - i * STEP for i in range(n)]
    y_bottom  = y_centers[-1] - BLOCK_H / 2

    fig, ax = plt.subplots(figsize=(FIG_W, FIG_H))
    ax.set_xlim(0, FIG_W)
    ax.set_ylim(0, FIG_H)
    ax.axis('off')
    fig.patch.set_facecolor('#F8F8F8')
    ax.set_facecolor('#F8F8F8')

    # ── タイトル ──────────────────────────────────────
    ax.text(X_CENTER, FIG_H - 0.42,
            'CleavageAutoencoder — Encoder Structure',
            ha='center', va='center', fontsize=13.5, fontweight='bold',
            color='#1A1A2E')

    # ── ブロック描画 ───────────────────────────────────
    tops, bots = [], []
    for i, (label, dim, color, ann, tag) in enumerate(layers):
        top, bot = draw_block(ax, X_CENTER, y_centers[i], label, ann, color, tag)
        tops.append(top)
        bots.append(bot)

    # ── 矢印 ──────────────────────────────────────────
    for i in range(n - 1):
        draw_arrow(ax, X_CENTER, bots[i], tops[i + 1])

    # ── 隠れ層グループ括弧 ────────────────────────────
    brace_x = X_CENTER + BLOCK_W / 2 + 0.22
    brace_c = '#777777'
    layer_idx = 1
    for hi, h in enumerate(HIDDEN_DIMS):
        y_hi = tops[layer_idx]
        y_lo = bots[layer_idx + 3]
        mid  = (y_hi + y_lo) / 2
        ax.plot([brace_x, brace_x], [y_lo, y_hi], color=brace_c, lw=1.2)
        ax.plot([brace_x - 0.10, brace_x], [y_hi, y_hi], color=brace_c, lw=1.2)
        ax.plot([brace_x - 0.10, brace_x], [y_lo, y_lo], color=brace_c, lw=1.2)
        ax.text(brace_x + 0.13, mid, f'Layer {hi+1}\n({h})',
                ha='left', va='center', fontsize=8, color='#555555', style='italic')
        layer_idx += 4

    # ── 入力内訳バー (右上) ───────────────────────────
    bar_x = X_CENTER + BLOCK_W / 2 + 1.65
    bar_w = 0.85
    bar_h = 3.0
    # バーの上端を Input ブロックの上端に合わせる
    bar_top = tops[0]
    bar_bot = bar_top - bar_h

    ax.text(bar_x + bar_w / 2, bar_top + 0.35,
            'Input\nbreakdown', ha='center', va='center',
            fontsize=8.5, fontweight='bold', color='#333333', linespacing=1.3)

    cum = 0
    for name, d, c in INPUT_PARTS:
        frac = d / INPUT_TOTAL
        h    = bar_h * frac
        ax.add_patch(mpatches.Rectangle(
            (bar_x, bar_bot + cum), bar_w, h,
            facecolor=c, edgecolor='white', linewidth=0.5, alpha=0.88, zorder=3
        ))
        if h > 0.22:
            ax.text(bar_x + bar_w / 2, bar_bot + cum + h / 2, f'{d}',
                    ha='center', va='center', fontsize=8.5,
                    color='white', fontweight='bold', zorder=4)
        else:
            ax.text(bar_x + bar_w + 0.10, bar_bot + cum + h / 2, f'{d}',
                    ha='left', va='center', fontsize=7.5, color='#333333', zorder=4)
        cum += h

    ax.add_patch(mpatches.Rectangle(
        (bar_x, bar_bot), bar_w, bar_h,
        fill=False, edgecolor='#333333', linewidth=1.3, zorder=4
    ))

    # 凡例 (バー直下)
    leg_bar_y = bar_bot - 0.22
    for ki, (name, d, c) in enumerate(INPUT_PARTS):
        ky = leg_bar_y - ki * 0.35
        ax.add_patch(mpatches.Rectangle(
            (bar_x, ky - 0.10), 0.20, 0.22,
            facecolor=c, edgecolor='#555555', linewidth=0.5, alpha=0.88, zorder=3
        ))
        ax.text(bar_x + 0.27, ky,
                f'{name} ({d})',
                ha='left', va='center', fontsize=7.2, color='#333333')

    # ── レイヤー種別凡例 (左側中段) ──────────────────
    legend_items = [
        ('Input',       COLORS['input']),
        ('Linear',      COLORS['linear']),
        ('BatchNorm1d', COLORS['bn']),
        ('ReLU',        COLORS['relu']),
        ('Dropout',     COLORS['dropout']),
        ('Latent z',    COLORS['latent']),
    ]
    # 左余白: X_CENTER - BLOCK_W/2 = 4.8 - 1.6 = 3.2  → 0〜3.0 が使える
    lx   = 0.3
    # 中段に配置: Layer1〜3 の真ん中あたり
    mid_y = (tops[1] + bots[13]) / 2   # Layer1先頭〜Layer3末尾の中央
    half  = len(legend_items) / 2 * 0.38
    ly    = mid_y + half

    ax.text(lx + 0.55, ly + 0.30,
            'Layer legend', ha='center', va='center',
            fontsize=9, fontweight='bold', color='#333333')

    for li, (lname, lc) in enumerate(legend_items):
        item_y = ly - li * 0.38
        ax.add_patch(mpatches.Rectangle(
            (lx, item_y - 0.12), 0.24, 0.26,
            facecolor=lc, edgecolor='#555555', linewidth=0.8, alpha=0.88, zorder=3
        ))
        ax.text(lx + 0.32, item_y,
                lname, ha='left', va='center', fontsize=8.5, color='#222222')

    plt.tight_layout(pad=0.2)
    out = 'encoder_architecture.png'
    fig.savefig(out, dpi=150, bbox_inches='tight', facecolor=fig.get_facecolor())
    print(f'Saved: {out}')
    plt.close(fig)


if __name__ == '__main__':
    main()
