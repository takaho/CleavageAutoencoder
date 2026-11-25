import os, sys, re
import pandas as pd
import numpy as np
import scipy.stats
import types
import scipy.optimize
import scipy.stats


def fit_geometric(X_data, Y_data, **kwargs)->types.SimpleNamespace:
    def _exponential_model(x,alpha,p):
        return alpha * np.power(p, x)

    initial_guess = [max(X_data), 0.3] 
    try:
        popt, _ = scipy.optimize.curve_fit(
            f=_exponential_model, 
            xdata=X_data, 
            ydata=Y_data, 
            p0=initial_guess  # 初期値
        )
    except:
        print(len(X_data), len(Y_data))
        raise
    alpha_est = popt[0]
    p_est = popt[1]
    return types.SimpleNamespace(alpha=alpha_est, beta=p_est)

def fit_powerlaw(vals, method="loglog", Lmax=None, is_individual=True)->types.SimpleNamespace:
    """
    A function that estimates the parameters (alpha, beta) of a power-law distribution.
    :param vals: Array of data
    :param method: "loglog" (log-log regression)  or "ks" (KS examination)
    :param Lmax: Maximum value of L
    :return: Estimated alpha and beta
    """
    if not is_individual: # frequency distribution is given
        counts = np.array(vals)
        if Lmax is not None:
            counts = counts[:min(Lmax, len(counts))]
    else:
        vals = np.array(vals, dtype=np.int64)
        vals = vals[vals > 0]
        if Lmax is not None:
            vals = vals[vals <= Lmax]
        # データの度数を計算
        counts = np.bincount(vals)
    xs = np.arange(len(counts))
    ys = counts

    if method == "loglog":
        mask = (xs > 0) & (ys > 0)
        if not np.any(mask):
            raise ValueError("No data points for log-log regression.")
        slope, intercept, _, _, _ = scipy.stats.linregress(np.log(xs[mask]), np.log(ys[mask]))
        beta = -slope
        alpha = np.exp(intercept)
    elif method == "ks":
        betas = np.linspace(1.1, 3.5, 50)
        ks_stats = []
        for b in betas:
            cdf_emp = np.cumsum(ys) / np.sum(ys)
            pmf = xs[1:] ** (-b)
            pmf = pmf / np.sum(pmf)
            cdf_model = np.cumsum(pmf)
            ks_stat, _ = scipy.stats.ks_2samp(cdf_emp[1:], cdf_model)
            ks_stats.append(ks_stat)
        beta = betas[np.argmin(ks_stats)]
        alpha = 1.0 / np.sum(xs[1:] ** (-beta))
    else:
        raise ValueError("Unknown method: choose 'loglog' or 'ks'")
    return types.SimpleNamespace(alpha=alpha, beta=beta)

df = pd.read_csv('revout.m/reads.tsv', sep='\t', index_col=False)

graphs = []
for i in range(2, df.shape[1]):
    values = df.iloc[:, i].values.flatten()
    vals = values[values>0]
    param_powerlaw = fit_powerlaw(vals, method="loglog")
    bc = np.bincount(vals)
    if len(bc) < 4: continue
    print('bincount')
    print(bc)
    print('param_powerlaw')
    print(param_powerlaw)
    X = np.arange(1, bc.size)
    Y = bc[1:]
    print("X")
    print(X)
    print("Y")
    print(Y)

    param_geometric = fit_geometric(X, Y, method="loglog")
    print(param_geometric)
    print(i, param_powerlaw.alpha, param_powerlaw.beta, param_geometric.alpha, param_geometric.beta)
    graphs.append((i, X, Y, param_powerlaw.alpha, param_powerlaw.beta, param_geometric.alpha, param_geometric.beta))

    # print(i, alpha, beta)
import plotly.graph_objs as go
import plotly
import plotly.subplots
import numpy
figs = plotly.subplots.make_subplots(cols=len(graphs), rows=1)

for i, graph in enumerate(graphs):
    a, b = graph[3], graph[4]
    c, d = graph[5], graph[6]
    figs.add_trace(go.Scatter(x=graph[1], y=graph[2], mode='markers', marker=dict(color='blue', size=20), name=df.columns[i+2]), row=1, col=i+1)
    X = []
    Y = []
    for j in range(len(graph[1])):
        X.append(j+1)
        y = a * np.power(j + 1, -b)
        print(j, y)
        # if y < 1:
            # break
        Y.append(y)
    print(X)
    print(Y)
    figs.add_trace(go.Scatter(x=X, y=Y, mode='lines', line=dict(color='green', width=2), name='powerlaw'), row=1, col=i+1)
    X = []
    Y = []
    for j in range(len(graph[1])):
        X.append(j+1)
        y = c * np.power(d, j + 1)
        print(j, y)
        # if y < 1:
            # break
        Y.append(y)
    print(X)
    print(Y)
    figs.add_trace(go.Scatter(x=X, y=Y, mode='lines', line=dict(color='orange', width=2), name='geometric'), row=1, col=i+1)

figs.update_xaxes(linecolor='black', linewidth=1, mirror='ticks', type='log')
figs.update_yaxes(linecolor='black', linewidth=1, mirror='ticks', type='log')

plotly.offline.plot(figs, filename='fitting.html', auto_open=True)