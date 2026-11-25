#!/usr/bin/env python3
"""
ae_architecture_input_output.py
完全な Autoencoder (Encoder + Latent + Decoder) を
1 層 = 1 ボックス (FC h | BN | ReLU | Dropout) で描画する。
出力: ae_architecture_input_output.png
"""

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyBboxPatch

# ─────────────────────────────────────────────────────────
FIG_W, FIG_H = 8, 14
BW   = 4.2    # ブロック幅
BH   = 0.60   # ブロック高さ
CX   = FIG_W / 2

C = {
    'io'      : '#4A90D9',   # Input / Output
    'enc'     : '#5BA85A',   # Encoder hidden
    'lat'     : '#E84A4A',   # Latent
    'dec'     : '#E8763A',   # Decoder hidden
    'sig'     : '#8A6FBF',   # Sigmoid
}

HIDDEN = [256, 128, 64]
LATENT = 16
DROP   = 0.2
IN_DIM = 428

# ─── ブロック定義 ──────────────────────────────────────
# (label_top, label_bot, color, tag)
def make_rows():
    rows = []
    rows.append(('Input',  f'{IN_DIM} dim', C['io'],  'io'))

    # Encoder
    for h in HIDDEN:
        rows.append((f'FC {h}  |  BN  |  ReLU  |  Dropout({DROP})',
                     '', C['enc'], 'enc'))

    rows.append((f'FC {LATENT}  (linear)',  '', C['enc'], 'enc'))
    rows.append(('Latent  z',  f'{LATENT} dim', C['lat'], 'lat'))

    # Decoder
    for h in reversed(HIDDEN):
        rows.append((f'FC {h}  |  BN  |  ReLU  |  Dropout({DROP})',
                     '', C['dec'], 'dec'))

    rows.append((f'FC {IN_DIM}  (linear)',  '', C['dec'], 'dec'))
    rows.append(('Sigmoid', '', C['sig'], 'sig'))
    rows.append(('Output  (Reconstruction)', f'{IN_DIM} dim', C['io'], 'io'))
    return rows


def draw_block(ax, cy, label_top, label_bot, color, tag):
    lw = 2.0 if tag in ('io', 'lat') else 1.2
    ec = '#222222' if tag in ('io', 'lat') else '#555555'
    alpha = 0.90
    rect = FancyBboxPatch(
        (CX - BW / 2, cy - BH / 2), BW, BH,
        boxstyle='round,pad=0.05',
        facecolor=color, edgecolor=ec, linewidth=lw, alpha=alpha, zorder=3,
    )
    ax.add_patch(rect)

    if label_bot:
        ax.text(CX, cy + 0.10, label_top,
                ha='center', va='center', fontsize=9.5, fontweight='bold',
                color='white', zorder=4)
        ax.text(CX, cy - 0.15, label_bot,
                ha='center', va='center', fontsize=8,
                color='white', alpha=0.93, zorder=4)
    else:
        ax.text(CX, cy, label_top,
                ha='center', va='center', fontsize=9, fontweight='bold',
                color='white', zorder=4)

    return cy + BH / 2, cy - BH / 2


def draw_arrow(ax, y_from, y_to):
    ax.annotate('',
        xy=(CX, y_to - 0.01), xytext=(CX, y_from + 0.01),
        arrowprops=dict(arrowstyle='->', color='#444444',
                        lw=1.4, mutation_scale=14),
        zorder=2)


def bracket(ax, x, y_top, y_bot, label, color, side='right'):
    bx = x
    tc = color
    ax.plot([bx, bx], [y_bot, y_top], color=tc, lw=1.4, zorder=1)
    ax.plot([bx + (0.12 if side == 'right' else -0.12), bx],
            [y_top, y_top], color=tc, lw=1.4, zorder=1)
    ax.plot([bx + (0.12 if side == 'right' else -0.12), bx],
            [y_bot, y_bot], color=tc, lw=1.4, zorder=1)
    mid = (y_top + y_bot) / 2
    ax.text(bx + (0.22 if side == 'right' else -0.22), mid, label,
            ha='left' if side == 'right' else 'right',
            va='center', fontsize=9.5, fontweight='bold',
            color=tc, rotation=90 if side == 'left' else 90,
            rotation_mode='anchor')


def main():
    rows = make_rows()
    n    = len(rows)
    GAP  = 0.28
    STEP = BH + GAP

    y_start   = FIG_H - 0.85
    y_centers = [y_start - i * STEP for i in range(n)]

    fig, ax = plt.subplots(figsize=(FIG_W, FIG_H))
    ax.set_xlim(0, FIG_W)
    ax.set_ylim(0, FIG_H)
    ax.axis('off')
    fig.patch.set_facecolor('#F8F8F8')
    ax.set_facecolor('#F8F8F8')

    # タイトル
    ax.text(CX, FIG_H - 0.38,
            'CleavageAutoencoder',
            ha='center', va='center', fontsize=13, fontweight='bold',
            color='#1A1A2E')

    # ブロック描画
    tops, bots = [], []
    for i, (lt, lb, color, tag) in enumerate(rows):
        top, bot = draw_block(ax, y_centers[i], lt, lb, color, tag)
        tops.append(top)
        bots.append(bot)

    # 矢印
    for i in range(n - 1):
        draw_arrow(ax, bots[i], tops[i + 1])

    # ── 左側ラベル: Encoder / Decoder ─────────────────
    bx_l = CX - BW / 2 - 0.18

    # Encoder: Input の次 〜 Latent の前
    enc_top = tops[1]
    enc_bot = bots[len(HIDDEN) + 1]   # FC latent まで
    enc_mid = (enc_top + enc_bot) / 2
    ax.annotate('', xy=(bx_l, enc_bot), xytext=(bx_l, enc_top),
                arrowprops=dict(arrowstyle='-', color=C['enc'], lw=2.0))
    ax.text(bx_l - 0.12, enc_mid, 'Encoder',
            ha='right', va='center', fontsize=10, fontweight='bold',
            color=C['enc'], rotation=90, rotation_mode='anchor')

    # Decoder: Latent の次 〜 Output の前
    dec_start = len(HIDDEN) + 3   # latent の次
    dec_top = tops[dec_start]
    dec_bot = bots[-2]            # Sigmoid まで
    dec_mid = (dec_top + dec_bot) / 2
    ax.annotate('', xy=(bx_l, dec_bot), xytext=(bx_l, dec_top),
                arrowprops=dict(arrowstyle='-', color=C['dec'], lw=2.0))
    ax.text(bx_l - 0.12, dec_mid, 'Decoder',
            ha='right', va='center', fontsize=10, fontweight='bold',
            color=C['dec'], rotation=90, rotation_mode='anchor')

    # ── 凡例 (右側) ───────────────────────────────────
    legend_items = [
        ('Input / Output',       C['io']),
        ('Encoder layer\n(FC|BN|ReLU|Drop)', C['enc']),
        ('Latent z',             C['lat']),
        ('Decoder layer\n(FC|BN|ReLU|Drop)', C['dec']),
        ('Sigmoid',              C['sig']),
    ]
    lx    = CX + BW / 2 + 0.25
    ly    = tops[0]
    box_h = 0.30
    box_w = 0.26
    row_h = 0.52

    ax.text(lx + 0.13, ly + 0.20, 'Legend',
            ha='left', va='center', fontsize=8.5, fontweight='bold', color='#333333')

    for li, (lname, lc) in enumerate(legend_items):
        iy = ly - 0.35 - li * row_h
        ax.add_patch(mpatches.Rectangle(
            (lx, iy - box_h / 2), box_w, box_h,
            facecolor=lc, edgecolor='#555555', linewidth=0.7, alpha=0.88, zorder=3
        ))
        ax.text(lx + box_w + 0.10, iy,
                lname, ha='left', va='center',
                fontsize=7.5, color='#222222', linespacing=1.25)

    plt.tight_layout(pad=0.2)
    out = 'ae_architecture_input_output.png'
    fig.savefig(out, dpi=150, bbox_inches='tight', facecolor=fig.get_facecolor())
    print(f'Saved: {out}')
    plt.close(fig)


if __name__ == '__main__':
    main()
