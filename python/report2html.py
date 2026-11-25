import os, sys, re, argparse, io, gzip, datetime, json
from tkinter import VERTICAL
import pandas as pd
import plotly.graph_objs as go
import numpy as np
from jinja2 import Environment, FileSystemLoader
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.path import Path
import typing
import sqlite3
import collections
import datetime

def load_comprehensive_genes(filename:str, forced:bool=False, cache:str=None)->typing.List[typing.Dict[str,typing.Any]]:
    """Load chromosomal positions of genes
    Return : List of gene annotation as dictionary having properties 
    'gene_id', 'transcript_id', 'chromosome', 'orientation', 'start', 'end', 
    'biotype', 'exon'
    """
    __table_name = '_gtfcache_'
    cache = os.path.expanduser('~/.gtf.cache.db')
    gtffile = os.path.abspath(filename)
    if not forced:
        with sqlite3.Connection(cache) as cnx:
            cur = cnx.cursor()
            cur.execute('create table if not exists {}(filename not null primary key, timestamp int, num_genes int, num_transcripts int, data glob not null)'.format(__table_name))
            cur.execute('create index if not exists index_{0} on {0}(filename)'.format(__table_name))
            cur.execute('select timestamp from {} where filename=?'.format(__table_name), (gtffile, ))
            r = cur.fetchone()
            if r is not None:
                ts = r[0]
                tf = os.stat(gtffile).st_mtime
                if tf < ts:
                    cur.execute('select data from {} where filename=?'.format(__table_name), (gtffile, ))
                    r = cur.fetchone()
                    if r is not None and len(r[0]) > 1:
                        data = []
                        transcripts = json.loads(gzip.decompress(r[0]))
                        return _convert_transcripts_dict_to_sorted_list(transcripts)
            cur.close()
    
    if filename.endswith('.gz'):
        fi = gzip.open(filename)
        istr = io.TextIOWrapper(fi, encoding='ascii')
    else:
        fi = None
        istr = open(filename)

    # with open(filename) as fi:
    tr2g = {}
    g2name = {}
    transcripts = {}
    g2biotype = {}
    for line in istr:
        if line.startswith('#'):
            continue
        items = line.strip().split('\t')
        if len(items) < 9: continue
        chrom = items[0]
        if re.match('[\\dXYM]($|_)', chrom):
            chrom = 'chr' + items[0]
        start = int(items[3])
        stop = int(items[4])
        ori = items[6]
        if items[2] == 'gene' or items[2] == 'transcript': # gene
            gene_name = gene_id = tr_id = biotype = None
            for elem in items[8].split(';'):
                m = re.search('(\\w+)\\s+"([^"]+)', elem)
                if m:
                    field = m.group(1)
                    value = m.group(2)
                    # print(field, value, field.endswith('biotype'))
                    if field == 'gene' or field == 'gene_name':
                        gene_name = value
                    elif field == 'gene_id':
                        gene_id = value
                    elif field.endswith('biotype') or field == 'gene_type':
                        # print('BIOTYPE!!', field, value)
                        biotype = value
                    elif field == 'transcript_id':
                        tr_id = value
            # print(gene_name)
            if gene_name and biotype:
                # print(gene_name, biotype)
                g2biotype[gene_name] = g2biotype.get(gene_name, biotype)
            if gene_id is not None and gene_name is None:
                gene_name = gene_id
            if tr_id is not None and tr_id not in tr2g:
                tr2g[tr_id] = gene_id
                exon = []
                transcripts[tr_id] = [gene_name, chrom, ori, start, stop, biotype, gene_id, exon]
            pass
        else:  # NO GENE INFO
            gene_name = gene_id = tr_id = biotype = None
            for elem in items[8].split(';'):
                m = re.search('(\\w+)\\s+"([^"]+)', elem)
                if m:
                    field = m.group(1)
                    value = m.group(2)
                    if field == 'gene' or field == 'gene_name':
                        gene_name = value
                    elif field == 'gene_id':
                        gene_id = value
                    elif field.endswith('biotype') or field == 'gene_type':
                        biotype = value
                    elif field == 'transcript_id':
                        tr_id = value
            if gene_name and biotype:
                # print(gene_name, biotype)
                g2biotype[gene_name] = g2biotype.get(gene_name, biotype)
                #g2biotype[gene_name] = g2biotype[gene_name] or biotype
            if tr_id is not None and tr_id not in transcripts:
                if items[2] == 'exon':
                    exon = [(start, stop)]
                else:
                    exon = []
                transcripts[tr_id] = [gene_name, chrom, ori, start, stop, biotype, gene_id, exon]
            else:
                [gene_name_, chrom_, ori_, start_, stop_, biotype_, gene_id_, exon_] = transcripts[tr_id]
                if items[2] == 'exon':
                    exon_.append((start, stop))
                if biotype_ is None:
                    if biotype is None:
                        if items[2] == 'CDS' or items[2] == 'stop_codon' or items[2] == 'start_codon':
                            biotype = 'protein_coding'
                if chrom_ == chrom and ori_ == ori:
                    start_ = min(start, start_)
                    stop_ = max(stop, stop_)
                transcripts[tr_id] = [gene_name_, chrom_, ori_, start_, stop_, biotype, gene_id_, exon_]

    for trid, g in tr2g.items():
        if g in g2biotype:
            biotype = g2biotype[g]
        else:
            # print(g)
            continue
        if biotype:
            transcripts[trid][5] = transcripts[trid][5] or biotype
            pass
        pass
    istr.close()
    if fi: fi.close()

    n_transcripts = len(transcripts)
    n_genes = len(set([g[0] for g in transcripts.values()]))
    obj = gzip.compress(json.dumps(transcripts).encode('ascii'))
    ts = int(datetime.datetime.now().timestamp())
    with sqlite3.Connection(cache) as cnx:
        cur = cnx.cursor()
        cur.execute('create table if not exists {}(filename not null primary key, timestamp int, num_genes int, num_transcripts int, data glob not null)'.format(__table_name))
        cur.execute('create index if not exists index_{0} on {0}(filename)'.format(__table_name))
        cur.execute('select timestamp from {} where filename=?'.format(__table_name), (gtffile, ))
        r = cur.fetchone()
        cur.execute('insert or replace into {} values(?, ?, ?, ?, ?)'.format(__table_name), (gtffile, ts, n_genes, n_transcripts, obj))
        cnx.commit()
        cur.close()
    return _convert_transcripts_dict_to_sorted_list(transcripts)

def _sortkey(chrom, start, end):
    return '{:8s}:{:08d}'.format(chrom.lower(), (start + end)//2)


def _sortkey_2(gene):
    return '{:8s}:{:08d}'.format(gene[1].lower(), (gene[3] + gene[4])//2)


def _sortkey_1(gene):
    return '{:8s}:{:08d}'.format(gene['chromosome'].lower(), (gene['start'] + gene['end'])//2)

def _convert_transcripts_dict_to_sorted_list(transcripts:dict)->typing.List[typing.Dict[str,typing.Any]]:
    data = []
    trnids = sorted(transcripts.keys(), key=lambda x:_sortkey_2(transcripts[x]))
    for trn_id in trnids:
        [gene_name, chrom, ori, start, stop, biotype, gene_id, exon] = transcripts[trn_id]
        data.append({
            'transcript_id':trn_id, 'gene_id':gene_id,
            'symbol':gene_name, 'biotype':biotype,
            'chromosome':chrom, 'orientation':ori, 'start':start, 'end':stop,
            'exon':exon})
    return data


def fig2html():
    fig, ax = plt.subplots(figsize=(2, 2))
    ax.plot([1, 2, 3], [1, 4, 1], color='#3b82f6', linewidth=5)
    ax.set_title("SVG Logo", fontsize=10)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['bottom'].set_color('#1d4ed8')
    ax.spines['left'].set_color('#1d4ed8')
    fig.tight_layout(pad=0)

    # Save the Matplotlib figure to an SVG string buffer
    imgdata = io.StringIO()
    plt.savefig(imgdata, format='svg')
    plt.close(fig) # Close the figure to free memory
    logo_svg = imgdata.getvalue()



# def gtftest():
#     filename = '/Volumes/Analysis/references/gtf/GRCh38.gtf'
#     genes = load_comprehensive_genes(filename)
#     for g in genes:
#         if g['symbol'] == 'RHO':
#             print(g)
#     for g in genes[0:20]:
#         # print(g)
#         if g['biotype'] == 'protein_coding':
#             print(g)
    


class CleavageSite(object):
    """
    Gene
            gene format (dict) : {
            'transcript_id':trn_id, 'gene_id':gene_id,
            'symbol':gene_name, 'biotype':biotype,
            'chromosome':chrom, 'orientation':ori, 'start':start, 'end':stop,
            'exon':exon})
    Sites list ([{'chromosome':chrom, 'start':start, 'end':end, 'value':value, 'pvalue':pvalue}, ..])

"""
    def __init__(self, gene:dict, sites):
        self.__gene = gene
        self.__sites = sites
        if isinstance(sites, dict):
            sites = [sites, ]
        minpos = gene['start']
        maxpos = gene['end']
        for s in sites:
            self.add_site(s)
            minpos = min(minpos, s['start'])
            maxpos = max(maxpos, s['start'], s['end'])
        self.__range = (minpos, maxpos)
        self.__margin = int((maxpos - minpos) * 0.1)
        self.__padding = 0.1

    def draw(self, ax):
        codes_tri = [Path.MOVETO, Path.LINETO, Path.LINETO, Path.CLOSEPOLY]
        # triangle = patches.PathPatch()
        pad = self.__padding

        xmin, xmax = self.__range[0] - self.__margin, self__range[1] + self.__margin
        xcnv = lambda x: (x - xmin) * (1.0 - 2 * pad) + pad
        yb = 0.5
        hb = 0.2
        # draw line
        gene = self.__gene
        ax.plot((xcnv(gene['start']), yb), (xcnv(gene['end']), yb), color='gray')
        if gene['orientation'] == '+':
            xa0, da = xcnv(gene['start']), -0.05
        else:
            xa0, da = xcnv(gene['end']), 0.05
        avert = [(xa0, yb), (xa0, yb+0.1), 
            (xa0 + da, yb+0.1, xa0 + da * .9, yb+0.15),(xa0,yb+0.1),(xa0+da,yb)]
        acode = [Path.MOVETO, Path.LINETO, Path.MOVETO, Path.LINETO, Path.LINETO]
        # print(len(avert))
        # print(avert)
        path = patches.PathPatch(Path(avert, acode, ), fill=False, edgecolor='gray', lw=2)

    #    patches.PathPatch(Path(verts, codes), facecolor='pink', edgecolor='#cceedd', lw=1.5))

        ax.plot((xcnv(gene['start']), yb), (xcnv(gene['start']), yb))#, color='black', lw=2)
        ax.plot((xcnv(xmin), yb), (xcnv(xmax), yb), color='lightgray')
        for i, exon in enumerate(self.__gene['exon']):
            x0 = xcnv(exon[0])
            x1 = xcnv(exon[1])
            rect = patches.Rectangle((x0,yb),(x1-x0),hb,fill=True,edgecolor='black',linewidth=1,linestyle='-')
            ax.add_patch(rect)
            ax.text((x0 + x1) / 2, yb, f'E{i+1}', ha='center', va='center')
   
        # ax.set_title(title, **title_font)
        # ax.text(x, y, text, ha='center', va='center', **text_style)
        pass

    def add_site(self, chrom:str, start:int, end:int=-1, value:float=1.0, pvalue:float=1):
        if end < start:
            end = start + 1
        self.__sites.append({'chromosome':chrom, 
            'start':start, 'end':end, 'value':value, 'pvalue':pvalue})


def find_nearest_genes(genes, chromosome, start, end=-1, margin=100000)->list[dict]:
    left = 0
    right = len(genes)
    if end < 0:
        end = start + 1
    probe = _sortkey(chromosome, start, end)
    center = -1

    while left < right:
        center = (left + right) // 2
        g = genes[center]
        p = _sortkey_1(g)
        #print(g)
        # print(left, center, right, probe, p, p < probe)
        if p < probe:
            left = center + 1
        elif p > probe:
            right = center
        else:
            # print(g)
            # print(_sortkey_1(g))
            
            break
    # print('break loop from', center)
    # print(genes[center])
    if center < 0:
        return None
    del left
    del right
    i = center
    left = 0
    right = len(genes)

    while i < len(genes):
        g = genes[i]
        # print(i, g, start, end)
        if g['chromosome'] != chromosome or g['start'] > end + margin:
            right = i
            break
        i += 1
    i = center - 1
    while i >= 0:
        g = genes[i]
        # print(i, genes[i])
        if g['chromosome'] != chromosome or g['end'] < start + margin:
            left = i + 1
            break
        i -= 1
    # print(left, right, margin)
    # print(genes[left:right])
    # exit()
    return genes[left:right]

def draw_gene(gene, ax, **kwargs):
    # codes_tri = [Path.MOVETO, Path.LINETO, Path.LINETO, Path.CLOSEPOLY]
    # triangle = patches.PathPatch()
    pad = kwargs.get('padding', 10)
    margin = kwargs.get('margin', 1000)
    start = gene['start']
    end = gene['end']
    markers = kwargs.get('marker', [])

    xmin, xmax = start - margin, end + margin
    xcnv = lambda x: (x - xmin) * (1.0 - 2 * pad) + pad

    ax.set_xlim(xmin, xmax)
    ax.set_ylim(-1,1)

    yb = 0.0
    hb = 0.2
    # draw line
    ax.plot((gene['start'], yb), (gene['end'], yb), color='gray')
    ax.add_patch(patches.Rectangle((xmin, 0),(xmax-xmin),0.01,fill='gray',edgecolor=None))

    # ax.plot((xcnv(gene['start']), yb), (xcnv(gene['end']), yb), color='gray')
    if gene['orientation'] == '+':
        xa0, da = gene['start'], (xmax - xmin) * -0.05
        # xa0, da = xcnv(gene['start']), -0.05
    else:
        xa0, da = gene['end'], (xmax - xmin) * 0.05
#        xa0, da = xcnv(gene['end']), 0.05
    avert = np.array([(xa0, yb), 
                (xa0, yb+0.1), 
                (xa0 + da, yb+0.1), 
                (xa0 + da * .9, yb+0.15),
                (xa0,yb+0.1),(xa0+da,yb)])
    acode = [Path.MOVETO, Path.LINETO, Path.MOVETO, Path.LINETO, Path.LINETO, Path.MOVETO]
    path = patches.PathPatch(Path(avert, acode, ), fill=False, edgecolor='gray', lw=2)

    ax.plot((xmin, 0), (xmax, 0.1), color='orange')


    # ax.set_ylim(-1, 1)

    ax.plot((gene['start'], yb), (gene['end'], yb), color='orange', lw=2)
    ax.plot((gene['start'], yb), (gene['end'], yb), color='navy', lw=2)
    #ax.plot((xmin, yb), (xmax, yb), color='lightgray')
    # ax.plot((xcnv(gene['start']), yb), (xcnv(gene['start']), yb))#, color='black', lw=2)
    # ax.plot((xcnv(xmin), yb), (xcnv(xmax), yb), color='lightgray')
    # ax.plot((xcnv(gene['start']), yb), (xcnv(gene['start']), yb))#, color='black', lw=2)
    # ax.plot((xcnv(xmin), yb), (xcnv(xmax), yb), color='lightgray')
    for i, exon in enumerate(gene['exon']):
        x0, x1 = exon[0], exon[1]
        # x0 = xcnv(exon[0])
        # x1 = xcnv(exon[1])
        rect = patches.Rectangle((x0,yb),x1-x0,0.1,fill=True,edgecolor='black',linewidth=1,linestyle='-')
        ax.add_patch(rect)
        ax.text((x0 + x1) / 2, yb-0.6, f'E{i+1}', ha='center', va='center')
    for m in markers:
        x = m['position']
        xw = (xmax - xmin) * 0.0001
        rect = patches.Rectangle((x - xw, -0.1), xw * 2, -0.2, fill=True, facecolor='red', edgecolor='crimson', linewidth=1, linestyle='-')
        ax.add_patch(rect)
        # ax.text(x, -0.7, str(x), ha='center', va='center')

    # ax.set_title(title, **title_font)
    # ax.text(x, y, text, ha='center', va='center', **text_style)
    pass

def svgtest(filename_stats, **kwargs):
    draw_cleavage_site_on_gene(filename_stats, **kwargs)
    pass


def draw_cleavage_site_on_gene(df:pd.DataFrame, filename_gtf:str=None, **kwargs):
    #df = pd.read_csv('dummy/test.1/pvals.tsv', sep='\t')
    filename_gtf = filename_gtf or '/Volumes/Analysis/references/gtf/GRCh38.gtf'
    # df = pd.read_csv(filename_stats, sep='\t')
    # df = df[df['qvalue']<0.05]

    genes = load_comprehensive_genes(filename_gtf)
    genemaps = []
    detected_genes = collections.OrderedDict()
    margin = kwargs.get('margin', 2000)

    for i in range(df.shape[0]):
        vals = df.iloc[i,:].to_dict()
        print(i, vals)
        neighbors = find_nearest_genes(genes, vals['chromosome'], vals['position'], margin=margin)
        #, vals['end'])
        distances = []
        for j, n in enumerate(neighbors):
            dist = min(abs(n['start'] - vals['position']), abs(n['end'] - vals['position']))
            if dist < margin:
            #if len(distance)
                distances.append((j, dist, n))
            # print(f"{i}\t{n['symbol']}\t{n['chromosome']}:{n['start']}")
        if len(distances) > 0:
            index, dist, g = list(sorted(distances, key=lambda x:abs(x[0])))[0]
            if g['symbol'] in detected_genes:
                g = detected_genes[g['symbol']]
            else:
                ginfo = g.copy()
                ginfo['cleavage'] = []
                detected_genes[g['symbol']] = ginfo
            ginfo['cleavage'].append(vals)
#            for key, val in vals.items():
#                ginfo[key] = val
#            genemaps.append(ginfo)
#        else:
#            genemaps.append(None)
        # print(i, df.shape[0], len(genemaps))
        pass
    # for s, g in detected_genes.items():
    #     print(s, len(g['cleavage']))
    #     pass
    # exit()

    # print('size of genes = ', len(genemaps), df.shape)


    n_rows = len(detected_genes)#genemaps)
    if n_rows <= 0:
        return None
    n_cols = 2
    title_font = {'fontname':'Monaco', 'fontsize':8, 'color':'#4b5563'}
    text_style = {'fontname':'Monaco', 'fontsize':8, 'color':'#4b5563'}
    if n_rows > 0:
        cnv_width, cnv_height = 10, n_rows
        fig = plt.figure(figsize=(cnv_width, cnv_height))
        gs = fig.add_gridspec(nrows=n_rows, ncols=n_cols, width_ratios=[1, 2], hspace=0.2, wspace=0.)

    # margin = 10000

    for i, symbol in enumerate(detected_genes.keys()):
        gene = detected_genes[symbol]

        # left column
        ax_left = fig.add_subplot(gs[i,0])
        ax_left.axis('off')
        ax_left.set_axis_off()


        ax_left.axhline(.9, color='#e5e7eb', linestyle='-', linewidth=1)
        status_text = gene['symbol']#f'text{i+1}'
        color = '#10b981'

        ax_left.text(.5, .5, status_text, ha='center', va='center', fontsize=9, fontweight='heavy', color=color)
        loc_text = '{} sites'.format(len(gene['cleavage']))
        ax_left.text(.5, 0, loc_text, ha='center', va='center', fontsize=9)#, fontweight='heavy', color=color)

        # right column
        ax_right = fig.add_subplot(gs[i,1])
        xmin = gene['start'] - margin
        xmax = gene['end'] + margin
        ax_right.set_title('{} {}:{}-{}'.format(gene['symbol'], gene['chromosome'], xmin, xmax), **title_font)
        ax_right.set_axis_off()

        # print(gene)
        draw_gene(gene, ax_right, marker=gene['cleavage'], margin=margin)#[gene['position'],])

    fig.tight_layout()

    imgdata = io.StringIO()
    # import tempfile
    # fn_tmp = tempfile.mktemp('.pdf')
    #plt.savefig(fname=fn_tmp, format='pdf')
    plt.savefig(imgdata, format='svg')
    plt.close()
    cnt = imgdata.getvalue()
    return cnt


sys.path.append('/Volumes/Analysis/tkscripts')
import tkutil

def draw_entropy_figure(entropy:list[float], oligomer:str=''):
    x = np.arange(1, len(entropy)).tolist()
    y = entropy[:-1]
    # print(x)
    # print(y)
    fig_entropy = go.Figure(go.Scatter(x=x, y=entropy, name='entropy', mode='lines'))
    if len(oligomer) > 0:
        fig_entropy.add_shape(type='line', x0=len(oligomer), x1=len(oligomer), y0=0, y1=1, xref='x', yref='paper', line=dict(color='red', width=2))
    fig_entropy.update_layout(title='Detected insertion : ' + oligomer)
    fig_entropy.update_xaxes(
        linecolor='black', linewidth=1, title='Base position', mirror='ticks')
    fig_entropy.update_yaxes(
        linecolor='black', linewidth=1, title='Entropy', mirror='ticks')
    return fig_entropy

def draw_fitting_curves(filename:str, **kwargs):
    contents = json.load(open(filename))
    if contents.get('alpha'):
        contents = [contents, ]
    titles = [contents[i].get('title', f'Fit {i+1}') for i in range(len(contents))]
    figs = plotly.subplots.make_subplots(cols=len(contents), rows=1, subplot_titles=titles)
    for index, content in enumerate(contents):
        parameters = contents.get('parameters', [])
        model = contents.get('model', 'exponential')
        if model == 'exponential':
            fnc = lambda x: parameters[0] * np.power(parameters[1], x)
        elif model == 'powerlaw':
            fnc = lambda x: parameters[0] * np.power(x, parameters[1])
        else:
            raise Exception(f'{model} is not supported')
        X = contents.get('x', [])
        Y = contents.get('y', [])
        if len(X) == len(Y) and len(X) > 0:
            figs.add_trace(go.Scatter(x=X, y=Y, mode='markers', marker=dict(size=10, color='navy')), col=index+1, row=1)
            Y = []
            for x in X:
                y = fnc(x)
                if y < 1:
                    break
                Y.append(y)
            figs.add_trace(go.Scatter(x=X, y=Y, mode='lines', line=dict(color='crimson')), col=index+1, row=1)
            figs.update_xaxes(title='Num of events', linecolor='black', linewidth=1, mirror='ticks')
            figs.update_yaxes(title='Occurrence', linecolor='black', linewidth=1, mirror='ticks')
            pass
        pass
    return figs

def generate_report(args):
    templatedir = args.tempdir
    outdir = args.outdir
    indir = args.indir
    verbose = args.verbose
    qthr = args.qvalue_threshold
    filename_gtf = args.gtf
    auto_open = args.open
    fn_info = os.path.join(indir, 'run.info')
    n_max_display = args.n_display or 20
    title = args.title

    logger = tkutil.get_logger(os.path.basename(__file__))
    if verbose:
        logger.setLevel(10)

    figureset = {}
    tableset = {}

    # required properties
    """
    protocol : protocol
    generation_time
    
    """

    #organism : organism
    # generation_time : HTML (or text) time
    # protocol : experiment protocol

    # fit_charts : fitting charts in HTML
    # statistics_chart : p-value (or q-value) scatter chart
    # gene_chart : gene map

    # result_table : table
    # condition_table : conditions
    

    with open(fn_info) as fi:
        info = json.load(fi)
        condition = info.get('condition', {})
        protocol = info.get('protocol', '')
        protocol = re.sub('\\W', '', protocol.lower())
        organism = info.get('organism', 'Homo sapiens')
        logger.info(f'{protocol=}')
        if protocol == 'guideseq':
            dsodn = info.get('dsODN', None)
            odninfo = info['odn.estimation']
            if dsodn:
                condition['dsODN'] = dsodn
            entropy = odninfo['entropy']
            figureset['entropy'] = draw_entropy_figure(entropy)
        elif protocol == 'circleseq':
            pass
        else:
            pass

    # structure of run.info

    # tbl = []
    # for key, val in condition.items():
        # tbl.append(key, val)
    print(list(zip(condition)))
    tbl = []
    tbl.append(['Organism', organism])
    for key, val in condition.items():
        if key in ('command', 'organism'):
            continue
            # tbl.append(' '.join(val))
        else:
            tbl.append((key, val))
    df_cond = pd.DataFrame(tbl)
    # print(info.keys())

    info = json.load(open(fn_info))

    # files {analysis, stats, site}
    # files.site, tsv, chrom, pos, score, pvalue, qvalue
    # files.stats, 
    # files.fitting : HTML chart of fitting

    filenames = info['files']
    # results = info['analysis']
    # fn_res = filenames['stats']
    # fn_map = filenames['map']
    fn_sites = filenames['site']

    # load cleavage data
    # if fn_res.endswith('.tsv'):
    #     sep = '\t'
    # else:
    #     sep = ','

    df_sites = pd.read_csv(fn_sites, sep='\t', index_col=False)
    df_sites = df_sites[df_sites['qvalue']<qthr]
    fn_fitting = filenames['fitting']

    if verbose:
        sys.stderr.write(str(df_sites) + '\n')
    if title is None or len(title) == 0:
        if protocol == 'guideseq':
            title = 'GUIDE-seq indicator'
        elif protocol == 'circleseq':
            title = 'CICLE-seq pileup'
            pass
        pass

    # load 
    locations = []
    for i in range(df_sites.shape[0]):
        row = df_sites.iloc[i].to_dict()
        locations.append('{}:{}'.format(row['chromosome'], row['position']))
    traces = go.Scatter(x=df_sites['score'], y=-np.log10(df_sites['pvalue']), 
        text=locations,
        name=title, mode='markers', marker=dict(size=8)) 
    fig_ind = go.Figure(traces)
    fig_ind.update_xaxes(title=title, linewidth=1, linecolor='black', mirror='ticks')
    fig_ind.update_yaxes(title='-Log10(p-value)', linewidth=1, linecolor='black', mirror='ticks')
    figureset['observation'] = fig_ind

    df_sites.drop(df_sites[df_sites['qvalue']>=0.05].index).reindex()

    lower_columns = [x.lower() for x in df_sites.columns]
    sortable_column = None
    for key in 'qval', 'qvalue', 'pval', 'pvalue':
        for i, lc in enumerate(lower_columns):
            if key == lc:
                sortable_column = df_sites.columns[i]
                break
    if sortable_column:
        df_sites = df_sites.sort_values(by=sortable_column)
        if df_sites.shape[0] > n_max_display:
            df_sites = df_sites.iloc[:n_max_display,:]
            pass

    os.makedirs(outdir, exist_ok=1)
    if filename_gtf:
        # filename_stats = os.path.join(indir, 'stats.tsv')
        genic_locations = draw_cleavage_site_on_gene(df_sites, gtf=filename_gtf, verbose=verbose)
    else:
        genic_locations = '' 
    env = Environment(loader=FileSystemLoader(templatedir))

    fn_template = filenames.get('template', 'report_template.html') 
    template = env.get_template(fn_template)#'report_template.html')
    
    results_html = df_sites.to_html(index=False, border=1,
    formatters={
        'pvalue':lambda x:f'{x:.3e}',
        'qvalue':lambda x:f'{x:.3e}',
    })
    tableset['result'] = df_sites

    time_gen = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    template_vars = {}
    for key, fig in figureset.items():
        template_vars['chart.' + key] = fig.to_html()
    for key, tbl in tableset.items():
        template_vars['table.' + key] = tbl.to_html(border=1, index=False)

    _table_formatters = {
        'pvalue':lambda x:f'{x:.3e}',
        'qvalue':lambda x:f'{x:.3e}',
    }

    if fn_fitting.endswith('.html'):
        contents_fitting = [open(fn_fitting).read(), ]
    else:
        contents_fitting = draw_fitting_curves(fn_fitting, logger=logger).to_html()

    reports = {
    'protocol':info['protocol'],
    'qvalue_threshold':qthr, 
    'statistics_chart':fig_ind.to_html(), # ok
    'gene_chart':genic_locations, #figureset['gene'],
    'fit_charts':contents_fitting, #[open(fn_fitting).read(), ], # ok
    'estimation_chart':figureset.get('estimation', None),
    'result_table':df_sites.to_html(index=False, formatters=_table_formatters), # ok
    'condition_table':df_cond.to_html(index=False), # ok
    'generation_time':time_gen,

    'title':{
        'report':title,
        'chart':{'entropy':'ODN estimation', 'fit':'Parameter fitting', 'statistics':'Occurrence vs p-value', 'gene':'Cleavage sites around gene'}, 
        'table':{'statistics':'Significant cleavage sites', 'condition':'Analsysis conditions',}
        }
    }
    # print(json.dumps(reports))
    output_filename = os.path.join(outdir, 'report.html')
    html_output = template.render(reports)
    with open(output_filename, 'w') as f:
        f.write(html_output)
    if verbose:
        print(f'Report outputted to {output_filename}')
    exit()


    template_vars = {
        "report_title": "GUIDE-seq analysis report",
        "generation_time": '',
        "introduction": "This report provides a concise statistical results of GUIDE-seq",
        "chart_entropy":figureset['entropy'].to_html(),
        "table_html": results_html,
        "chart1_div": figureset['pileup_1'].to_html(),
        "chart2_div": figures[1].to_html(),
        'chart_genic': genic_locations,
        'condition':df_cnd.to_html(border=1, index=False),
        'chart_indicator': fig_ind.to_html(),
    }
    # print(genic_locations)
    # print(template_vars['condition'])

    # Render the template
    html_output = template.render(template_vars)

    # --- 5. Save the Report ---
    output_filename = os.path.join(outdir, 'report.html')
    # print(output_filename)
    with open(output_filename, 'w') as f:
        f.write(html_output)

    if auto_open:
        import webbrowser
            # Convert to a file URL (file://...)
        urlpath = os.path.abspath(output_filename).replace(os.sep, '/')
        url = f'file://{urlpath}'

        # webbrowser.open() chooses the default browser automatically
        opened = webbrowser.open(url)


        # open the html file
    if verbose:
        print(f'Report is saved to {output_filename}')
    # print(f"\n✅ Success! Interactive report saved to {output_filename}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('-i', '--indir')
    parser.add_argument('-o', '--outdir', default='reports')
    parser.add_argument('--tempdir', default='templates')
    parser.add_argument('--verbose', action='store_true')
    parser.add_argument('--gtf')
    parser.add_argument('-q', '--qvalue-threshold', default=0.05, type=float)
    parser.add_argument('--open', action='store_true')
    parser.add_argument('--n-display', default=25, type=int)
    parser.add_argument('--title', default='')
    args = parser.parse_args()
    # fn_stats = os.path.join(args.indir, 'stats.tsv')
    generate_report(args)
    pass

if __name__ == '__main__':
    main()