import argparse
import os

# import re
import sys
from typing import cast

import pandas as pd
import plotly
import plotly.graph_objs as go
import sklearn.cluster
import sklearn.decomposition
import umap

sys.path.append("/Volumes/Analysis/tkscripts")

# from python.draw_author_map import n_components


class MyArg(argparse.Namespace):
    indir: str = ""
    outdir: str = ""
    verbose: bool = False
    tsv: str = ""
    cas: str = ""


parser = argparse.ArgumentParser()
_ = parser.add_argument("-i", "--indir", type=str)
_ = parser.add_argument("-o", "--outdir", type=str)
_ = parser.add_argument("--verbose", action="store_true")
_ = parser.add_argument("--tsv")  # , default="hg38.rho.tsv")
_ = parser.add_argument("--cas", default="insilico/angtpl3.mm ")
args: MyArg = cast(MyArg, parser.parse_args())

indir: str = args.indir


# fn_input: str = str(args.i)
outdir: str = args.outdir or indir  # os.path.join(os.path.dirname(fn_input))
os.makedirs(outdir, exist_ok=True)
regions: list[list[object]] = []
columns = None
if args.tsv:
    col_chrom = col_pos = col_mm = -1
    with open(args.tsv) as fi:
        while 1:
            line = fi.readline()
            if line == "":
                break
            items = line.strip().split("\t")
            if len(items) < 6:
                continue
            if columns is None:
                columns = items
                print(columns)
                for i, c in enumerate(columns):
                    print(i, c, c.lower() in ("location", "start"))
                    if c.lower().startswith("chrom"):
                        col_chrom = i
                    elif c.lower() in ("location", "start"):
                        col_pos = i
                        print("col_pos")
                    elif c.lower() == "mismatches":
                        col_mm = i
                break
        # print(col_chrom, col_pos, col_mm)
        # exit()
        while 1:
            line = fi.readline()
            if line == "":
                break
            items = line.strip().split("\t")
            regions.append([items[col_chrom], int(items[col_pos]), int(items[col_mm])])
elif args.cas:
    with open(args.cas) as fi:
        while 1:
            line = fi.readline()
            if line == "":
                break
            if line.startswith("#"):
                continue
            items = line.strip().split("\t")
            # print(items)
            label = items[0]
            chrom = items[4]
            pos = int(items[5])
            mm = int(items[7])
            regions.append([chrom, pos, mm])


import numpy as np

mm_max = 3
filename_output = os.path.join(outdir, "chart.html")
filename_tsv = os.path.join(outdir, "results.tsv")

fn_coord: str = os.path.join(indir, "pca_coords.csv")
fn_error: str = os.path.join(indir, "reconstruction_error.csv")
df_pca: pd.DataFrame = pd.read_csv(fn_coord, index_col="id")
df_pca = df_pca[["pc_0", "pc_1", "pc_2"]]
df_errors: pd.DataFrame = pd.read_csv(fn_error, index_col="id")
df_errors = df_errors[["n_reads", "recon_error"]]
df = pd.concat([df_pca, df_errors], axis=1)
# df = pd.read_csv(fn_input, index_col=0)
print(df)  # .shape)
max_points = 30000
if df.shape[0] > max_points:
    cnts = list(sorted(df["n_reads"].values.flatten(), reverse=True))
    thr = cnts[max_points]
    df = df[df["n_reads"] >= thr]
    #
    # df = df.iloc[0:30000, :]
# df = df[df['chrom']=='chr3']
colors = np.full(df.shape[0], mm_max + 1, dtype=np.int32)
distance = 250

for i in range(df.shape[0]):
    row = df.iloc[i, :].values
    idx = df.index[i].split(":")
    chromosome = idx[0]
    position = int(idx[1]) + 250
    for chrom, pos, mm in regions:
        # print(row[1], pos, pos - 129528677)
        if chromosome == chrom and abs(position - pos) < distance:
            colors[i] = min(colors[i], mm)
            # print("INSIDE", i, row[3], row[2] - pos, mm, mm_max, colors[i])
            # print("INSIDE", i)
            # exit()
    pass
colors[colors > mm_max] = mm_max + 2
print(colors[colors <= 3])

X = df["pc_0"].values.flatten()
Y = df["pc_1"].values.flatten()
# X = df["latent_0"].values.flatten()
# Y = df["latent_1"].values.flatten()

# print(df[["latent_0", "latent_1"]])
# pca = sklearn.decomposition.IncrementalPCA(n_components=2)


# # um = umap.UMAP(n_components=2)
# res = pca.fit_transform(df[["latent_0", "latent_1"]].values)
# print(res.shape)
# X = res[:, 0]
# Y = res[:, 1]
# # exit()

clu = sklearn.cluster.AgglomerativeClustering(n_clusters=3)
clu.fit_predict(df[["pc_0", "pc_1"]])
print(clu.labels_)

df_out = pd.concat(
    [
        pd.DataFrame(
            clu.labels_,
            index=df.index,
            columns=[
                "cluster",
            ],
        ),
        pd.DataFrame(df["n_reads"], index=df.index),
    ],
    axis=1,
)
print(df_out)
df_out = df_out.sort_values(by="cluster")

df_out.to_csv(filename_tsv, sep="\t")

traces = []
traces.append(
    go.Scattergl(
        x=X, y=Y, mode="markers", text=df.index, marker=dict(size=3, color=clu.labels_)
    )
)


for mm in range(mm_max, -1, -1):
    # for i in range(mm_max + 1):
    # score = mm_max - i + 1
    X_ = X[colors == mm]
    Y_ = Y[colors == mm]
    colors_ = [mm + 1] * X_.size
    # colors_ = colors[colors == mm] + 1
    print(mm, X_.size, colors_)
    color = ["crimson", "navy", "orange", "olive", "gold", "purple", "pink"][min(mm, 6)]
    if X_.size > 0:
        traces.append(
            go.Scattergl(
                x=X_,
                y=Y_,
                name=f"mm={mm}",
                mode="markers",
                text=df.index,
                marker=dict(size=10, color=color),
            )
        )

fig = go.Figure(traces)
plotly.offline.plot(fig, filename=filename_output, auto_open=True)
