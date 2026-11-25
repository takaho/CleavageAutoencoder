import argparse
import os, sys, re
import plotly.graph_objs as go
import plotly
import argparse
import pandas as pd
import umap
import numpy as np
import plotly.subplots

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('-i', '--input')
    parser.add_argument('-d', default=None)
    parser.add_argument('-o', '--output')
    parser.add_argument('--on-target')
    parser.add_argument('--open', action='store_true')
    parser.add_argument('-t', '--title', default=None)
    parser.add_argument('--jitter', default=0.01)
    parser.add_argument('--mode', choices=['umap', 'raw'], default='raw')

    args = parser.parse_args()
    auto_open = args.open
    fn_input = args.input
    fn_org = args.d
    if fn_org:
        df_org = pd.read_csv(fn_org, index_col=0)
    else:
        df_org = None
    # print(df_org)
    # print(df_org['Gap_Seq'].values)
    # exit()

    title = args.title
    if title:
        title = re.split(os.path.sep, fn_input.strip('/'))[-2]
    if args.output is None:
        outdir = os.path.dirname(fn_input)
    else:
        outdir = args.output
    os.makedirs(outdir, exist_ok=1)
    fn_chart = os.path.join(outdir, 'chart.html')
    title = args.title
    target = args.on_target

    df = pd.read_csv(args.input, index_col=0)
    df['read_id'] = df.index

    X = df['latent_0']
    Y = df['latent_1']
    names = [f'{r[0]}:{r[1]}-{r[2]}' for r in df.values]

    jitter = args.jitter
    if jitter > 0:
        X += np.random.random(df.shape[0]) * jitter
        Y += np.random.random(df.shape[0]) * jitter

    figs = plotly.subplots.make_subplots(subplot_titles=['Class', 'Chrom', 'GC%', 'Gap'], cols=2, rows=2)

    for i in range(1):        
        col = i % 2 + 1
        row = i // 2 + 1
        traces = []
        colors = []
        # whole
        colorscale = 'Viridis'
        if i == 0:
            # colors = []
            mismatches = df['cas_mismatches'].values#.astype(np.int32).flatten()
            mismatches[np.isnan(mismatches)] = 1
            mismatches = (mismatches * 5).astype(np.int32)
            print(np.bincount(mismatches))
            colors = mismatches 
            subtitle = 'mimatches'
        elif i == 1:
            colors = df['gap_length'].values
            subtitle = 'Gap length'
            # chrom = df['chrom'].values
            # for c in chrom:
            #     if c == 'chrX':
            #         c = 23
            #     elif m := re.match('chr(\\d+)$', c):
            #         c = int(m.group(1))
            #     else:
            #         c = 0
            #     colors.append(c)
            # subtitle = 'Chromosome'
        elif i == 2:
#            available = set(df_org['ID'].values.flatten())
#            sid = [x for x in df['ID'].values.flatten() if x in available]
            if df_org is not None:
                gc = df_org.loc[df.index]['GC_Percent'].values.flatten()
                print(gc)
                colors = [int(round(x * 5 + .5)) for x in gc]
            else:
                continue
            subtitle = 'GC%'
            colorscale = 'rdbu_r'
        elif i == 3:
            if df_org is not None:
                gl = df_orig.loc[df.index]['gap_length'].values
                print(gl)
                lengths = [(len(x) if isinstance(x,str) else 0) for x in gl]
                print(lengths)
                colors = [int(round(np.log10(x + 1))) for x in lengths]
            else:
                continue
            subtitle = 'Gap length'
            colorscale = 'turbid'
        figs.add_trace(go.Scatter(x=X, y=Y, text=names, mode='markers', marker=dict(size=2, opacity=0.5, color=colors, colorscale=colorscale)), row=row, col=col)

        figs.update_xaxes(linecolor='black', linewidth=1, title='X', mirror='ticks', row=row, col=col)
        figs.update_yaxes(linecolor='black', linewidth=1, title='Y', mirror='ticks', row=row, col=col)
        #figs.update_layout(title=subtitle, plot_bgcolor='lightgray', row=row, col=col)


        # traces.append(go.Scatter(x=X, y=Y, text=names, mode='markers', marker=dict(size=15, opacity=0.2, color=df['Flag'] + 2)))
        # figs.add_trace() = go.Figure(traces)
        # fig.update_layout(plot_bgcolor='lightgray')
        if title:
            fig_title = title
            if target:
                fig_title += ' ' + target
            figs.update_layout(title=fig_title)

    plotly.offline.plot(figs, auto_open=auto_open, filename=fn_chart)
    pass

if __name__ == '__main__':
    main()