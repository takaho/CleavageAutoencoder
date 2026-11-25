import os, sys, re
import argparse
import plotly.graph_objs as go
import plotly
import pandas as pd

parser = argparse.ArgumentParser()
parser.add_argument('-i', default='geo_outputs/SRR1695633/latent_coords.csv')
parser.add_argument('-o')
parser.add_argument('--verbose', action='store_true')
parser.add_argument('-x', type=int, default=-1, help='limit')
parser.add_argument('--open', action='store_true')
parser.add_argument('--title')
args = parser.parse_args()
auto_open = args.open
n_points = args.x
dstdir = args.o or os.path.dirname(args.i)
df = pd.read_csv(args.i, index_col=0)
title = args.title or os.path.basename(os.path.dirname(args.i))
fn_error = os.path.join(os.path.dirname(args.i), 'reconstruction_error.csv')
if os.path.exists(fn_error):
    df_error = pd.read_csv(fn_error, index_col=0)#['recon_error']
else:
    df_error = None    

#print(df_error)
#exit()
if n_points > 0:
    df = df.iloc[:n_points,:]

chrom_colors = []

for c in df['chrom'].values:
    if m := re.match('chr(\\d+)$', c):
        chrom_colors.append(int(m.group(1)))
    elif c == 'chrX':
        chrom_colors.append(0)
    else:
        chrom_colors.append(-1)

fig = go.Figure()
fig.add_trace(go.Scattergl(x=df['latent_0'], y=df['latent_1'], mode='markers', marker=dict(size=5, opacity=0.25, color=df['cas_mismatches'], colorscale='Jet')))
fig.update_layout(hovermode='closest')

fig.update_xaxes(linecolor='black', linewidth=1, title='Latent_0', mirror='ticks')
fig.update_yaxes(linecolor='black', linewidth=1, title='Latent_1', mirror='ticks')

inout = [0 if x == 'out' else 1 for x in df['cas_flag']]

buttons = [
    dict(
        label='on-/off-target', method='restyle',
        args=[{"marker.color": [inout],
                "marker.colorbar.title.text": "on",},]
    ),
    dict(
        label="off-target score", method="restyle",
        args=[{"marker.color": [df["cas_mismatches"]],
                "marker.colorbar.title.text": "mm",},]
    ),
    dict(
        label="gap size", method='restyle',
        args=[{"marker.color": [df["gap_length"]],
                "marker.colorbar.title.text": "gap"}]
    ),
    dict(
        label="chrom", method='restyle',
        args=[{"marker.color": [chrom_colors],
                "marker.colorbar.title.text": "chr"}]
    ),
]
if df_error is not None:
    # print(df_error.values)
    buttons.append(
        dict(
            label="reconstruction error", method="restyle",
            args=[{"marker.color": [df_error['recon_error'].values],
            "marker.colorbar.title.text": "recon error"}]
        )
    )
                    

fig.update_layout(
    title=title,
    updatemenus=[
        dict(
            buttons=buttons,
            #     dict(
            #         label='on-/off-target', method='restyle',
            #         args=[{"marker.color": [inout],
            #                 "marker.colorbar.title.text": "on",},]
            #     )
            # ],
            direction="down",
            x=0.25,
            y=0.25
        )
    ]
)
plotly.offline.plot(fig, filename=os.path.join(dstdir, 'selectable_scatter.html'), auto_open=auto_open)