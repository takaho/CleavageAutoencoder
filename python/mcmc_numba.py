#!/usr/bin/env python3
import os
import json
import sys
import argparse
import numpy as np
import pandas as pd
from numba import njit, prange, set_num_threads, get_num_threads
from scipy.stats import ks_2samp, linregress
import statsmodels.stats.multitest 

"""
This script calculates p-values for L1R2 - L2R1 type observations (T-values) based on parameter estimation and MCMC sampling.
The main processes performed are:

1. **Power-law distribution parameter estimation**:
   - Estimates parameters (alpha, beta) of power-law distribution from L and R data
   - Supports two estimation methods: "log-log regression" or "Kolmogorov-Smirnov test"

2. **Probability mass function generation**:
   - Generates distributions for L and R based on estimated parameters
   - Creates probability mass functions (PMF) for sampling

3. **Parallel MCMC sampling with Numba**:
   - Executes MCMC sampling in parallel across multiple threads
   - Each chain runs independently and results are combined for final output
   - Uses Numba's parallel execution for performance optimization

4. **P-value calculation**:
   - Computes p-values based on MCMC samples and their weights
   - Calculates probability of observing T-values equal to or greater than the observed values

5. **Output generation**:
   - Saves observed T-values and corresponding p-values in tab-separated format

Input files required:
- lr-file: L and R data (tab-separated)
- t-file: Observed T values (tab-separated)

Output file:
- out: Results file containing T values and corresponding p-values (tab-separated)

Key libraries used:
- numpy, pandas: Data manipulation
- numba: High-performance numerical computation and parallel processing
- scipy.stats: Statistical methods including KS test and linear regression

Usage:
python script.py --lr-file <L_R_file> --t-file <T_file> --out <output_file> [--method {loglog,ks}] [--lmax <int>] [--max-val <int>] [--n-steps <int>] [--burnin <int>] [--thin <int>] [-p <int>]


Command-line arguments with default values:
- --lr-file: Required. Input file with L and R values (tab-separated)
- --t-file: Required. Input file with observed T values (tab-separated)
- --out: Required. Output file for T and p-values
- --method: Choice of "loglog" or "ks", default="ks". Method for power-law parameter estimation
- --lmax: Integer, default=None. Maximum value to use for parameter estimation
- --max-val: Integer, default=1000. Maximum value for the generated distribution
- --n-steps: Integer, default=20000. Number of MCMC steps per chain
- --burnin: Integer, default=2000. Number of burn-in steps
- --thin: Integer, default=10. Thinning interval for sampling
- -p: Integer, default=4. Number of parallel chains (and threads)

Function descriptions:
- fit_powerlaw: Estimates power-law distribution parameters
- make_distribution: Generates probability mass function
- run_chain_numba: Executes single MCMC chain
- run_mcmc_parallel_numba: Executes parallel MCMC across multiple chains
- compute_pvalues_from_mcmc: Calculates p-values from MCMC samples and weights
- main: Main processing implementation


"""


# -------------------------
# パラメータ推定
# -------------------------
def fit_powerlaw(vals, method="loglog", Lmax=None, is_individual=True):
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
        slope, intercept, _, _, _ = linregress(np.log(xs[mask]), np.log(ys[mask]))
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
            ks_stat, _ = ks_2samp(cdf_emp[1:], cdf_model)
            ks_stats.append(ks_stat)
        beta = betas[np.argmin(ks_stats)]
        alpha = 1.0 / np.sum(xs[1:] ** (-beta))
    else:
        raise ValueError("Unknown method: choose 'loglog' or 'ks'")
    return alpha, beta, Lmax

def make_distribution(alpha, beta, max_val):
    """
    Generates a probability mass function (PMF) for a power-law distribution.

    This function creates a discrete distribution based on the power-law parameters alpha and beta,
    up to a specified maximum value. The generated distribution is then normalized so that the
    sum of all probabilities equals 1.

    :param alpha: The normalization constant of the power-law distribution.
    :param beta: The exponent of the power-law distribution.
    :param max_val: The maximum integer value to include in the distribution.
    :return: A tuple containing two numpy arrays. The first array `xs` contains the integer
             values from 1 to `max_val`, and the second array `pmf` contains the corresponding
             probabilities (the probability mass function).
    """
    xs = np.arange(1, max_val + 1)
    pmf = alpha * xs ** (-beta)
    pmf /= pmf.sum()
    return xs, pmf


# -------------------------
# Numba MCMC
# -------------------------
@njit
def logsumexp_numba(arr):
    m = np.max(arr)
    s = 0.0
    for v in arr:
        s += np.exp(v - m)
    return m + np.log(s)

@njit
def choice_weighted(cdf, rng_val):
    return np.searchsorted(cdf, rng_val)

@njit(fastmath=True)
def run_chain_numba(vals_L, p_L, vals_R, p_R,
                    lambda_list, n_steps, burnin, thin,
                    local_jump, local_prob, seed):
    """
    Executes a single Markov Chain Monte Carlo (MCMC) chain to sample T-values.

    This function performs a Metropolis-Hastings MCMC simulation to generate a set of T-values
    (L1*R2 - L2*R1) that follow a specified target distribution. The state of the chain is
    a tuple (L1, L2, R1, R2), and proposals for new states are generated either through
    "local jumps" (small changes to one element) or "global jumps" (sampling a new element
    from the full distribution). The acceptance of a new state is determined by the
    Metropolis-Hastings ratio, which is calculated using the log probabilities of the
    current and proposed states. The function collects samples after a specified burn-in
    period and at a defined thinning interval to reduce autocorrelation.

    :param vals_L: An array of possible L values.
    :param p_L: The probability mass function (PMF) corresponding to `vals_L`.
    :param vals_R: An array of possible R values.
    :param p_R: The probability mass function (PMF) corresponding to `vals_R`.
    :param lambda_list: A list of lambda values used in the mean-field approximation for the target distribution.
    :param n_steps: The total number of steps to run the MCMC chain.
    :param burnin: The number of initial steps to discard to allow the chain to converge.
    :param thin: The thinning interval, specifying how often to sample from the chain after burn-in.
    :param local_jump: The maximum distance for a local jump proposal.
    :param local_prob: The probability of proposing a new state via a local jump.
    :param seed: An integer seed for the random number generator to ensure reproducibility.
    :return: A tuple of three numpy arrays:
             - T_s: An array of the sampled T-values.
             - logp_s: An array of the log-probabilities of the sampled states (log P(L1, L2, R1, R2)).
             - logq_s: An array of the log-unnormalized probabilities of the sampled states from the proposal distribution.
    """
    np.random.seed(seed)
    nL = len(vals_L)
    nR = len(vals_R)
    K = len(lambda_list)
    log_pL = np.log(p_L + 1e-300)
    log_pR = np.log(p_R + 1e-300)
    cdf_L = np.cumsum(p_L)
    cdf_R = np.cumsum(p_R)
    L1 = choice_weighted(cdf_L, np.random.rand())
    L2 = choice_weighted(cdf_L, np.random.rand())
    R1 = choice_weighted(cdf_R, np.random.rand())
    R2 = choice_weighted(cdf_R, np.random.rand())
    n_collect = (n_steps - burnin) // thin
    T_s = np.empty(n_collect, dtype=np.int64)
    logp_s = np.empty(n_collect, dtype=np.float64)
    logq_s = np.empty(n_collect, dtype=np.float64)
    idx_collect = 0
    tmp = np.empty(K, dtype=np.float64)
    old_logp = log_pL[L1] + log_pL[L2] + log_pR[R1] + log_pR[R2]
    old_T = vals_L[L1] * vals_R[R2] - vals_L[L2] * vals_R[R1]
    for i in range(K):
        tmp[i] = lambda_list[i] * old_T
    old_logmean = logsumexp_numba(tmp)
    for step in range(n_steps):
        if np.random.rand() < local_prob:
            which = np.random.randint(4)
            if which == 0:
                jump = np.random.randint(-local_jump, local_jump + 1)
                propL1 = min(max(L1 + jump, 0), nL - 1)
                prop = (propL1, L2, R1, R2)
            elif which == 1:
                jump = np.random.randint(-local_jump, local_jump + 1)
                propL2 = min(max(L2 + jump, 0), nL - 1)
                prop = (L1, propL2, R1, R2)
            elif which == 2:
                jump = np.random.randint(-local_jump, local_jump + 1)
                propR1 = min(max(R1 + jump, 0), nR - 1)
                prop = (L1, L2, propR1, R2)
            else:
                jump = np.random.randint(-local_jump, local_jump + 1)
                propR2 = min(max(R2 + jump, 0), nR - 1)
                prop = (L1, L2, R1, propR2)
        else:
            which = np.random.randint(4)
            if which == 0:
                prop = (choice_weighted(cdf_L, np.random.rand()), L2, R1, R2)
            elif which == 1:
                prop = (L1, choice_weighted(cdf_L, np.random.rand()), R1, R2)
            elif which == 2:
                prop = (L1, L2, choice_weighted(cdf_R, np.random.rand()), R2)
            else:
                prop = (L1, L2, R1, choice_weighted(cdf_R, np.random.rand()))
        new_logp = log_pL[prop[0]] + log_pL[prop[1]] + log_pR[prop[2]] + log_pR[prop[3]]
        new_T = vals_L[prop[0]] * vals_R[prop[3]] - vals_L[prop[1]] * vals_R[prop[2]]
        for i in range(K):
            tmp[i] = lambda_list[i] * new_T
        new_logmean = logsumexp_numba(tmp)
        delta = (new_logp - old_logp) + (new_logmean - old_logmean)
        if np.log(np.random.rand()) < delta:
            L1, L2, R1, R2 = prop
            old_T = new_T
            old_logp = new_logp
            old_logmean = new_logmean
        if step >= burnin and ((step - burnin) % thin == 0):
            cur_logq_unnorm = old_logp + old_logmean - np.log(K)
            T_s[idx_collect] = old_T
            logp_s[idx_collect] = old_logp
            logq_s[idx_collect] = cur_logq_unnorm
            idx_collect += 1
    return T_s, logp_s, logq_s

@njit(parallel=True)
def run_mcmc_parallel_numba(vals_L, p_L, vals_R, p_R,
                      lambda_list, n_steps, burnin, thin,
                      local_jump, local_prob, n_chains):
    """
    Executes multiple MCMC chains in parallel using Numba's `prange`.

    This function leverages parallel processing to run several MCMC simulations concurrently,
    distributing the workload across multiple CPU cores. It initializes arrays to store
    the results from all chains and then uses a parallel for-loop (`prange`) to call
    `run_chain_numba` for each chain. The results from each independent chain are
    collected and concatenated into single, combined arrays. This approach significantly
    speeds up the sampling process.

    :param vals_L: Array of L values for the distribution.
    :param p_L: Probability mass function (PMF) for L values.
    :param vals_R: Array of R values for the distribution.
    :param p_R: Probability mass function (PMF) for R values.
    :param lambda_list: A list of lambda values for the mean-field approximation.
    :param n_steps: The total number of MCMC steps to perform per chain.
    :param burnin: The number of initial steps to discard from each chain.
    :param thin: The thinning interval, i.e., how often to keep a sample after the burn-in period.
    :param local_jump: The maximum step size for local jumps in the MCMC proposal.
    :param local_prob: The probability of making a local jump instead of a global one.
    :param n_chains: The number of MCMC chains to run in parallel.
    :return: A tuple containing three numpy arrays: `T_all` (all sampled T-values),
             `logp_all` (the log-probabilities of the states), and `logq_all`
             (the log-unnormalized proposal distribution probabilities).
    """
    n_collect_per_chain = (n_steps - burnin) // thin
    # print(f'{n_steps=}')
    # print(f'{burnin=}')
    # print(f'{thin=}')
    # print(f'{n_chains=}')
    # print(f'{n_collect_per_chain=}')

    T_all = np.empty(n_collect_per_chain * n_chains, dtype=np.int64)
    logp_all = np.empty(n_collect_per_chain * n_chains, dtype=np.float64)
    logq_all = np.empty(n_collect_per_chain * n_chains, dtype=np.float64)

    for i in prange(n_chains):
        T_s, logp_s, logq_s = run_chain_numba(
            vals_L, p_L, vals_R, p_R,
            lambda_list, n_steps, burnin, thin,
            local_jump, local_prob, i * 100 + 1234
        )
        T_all[i * n_collect_per_chain:(i + 1) * n_collect_per_chain] = T_s
        logp_all[i * n_collect_per_chain:(i + 1) * n_collect_per_chain] = logp_s
        logq_all[i * n_collect_per_chain:(i + 1) * n_collect_per_chain] = logq_s
    
    return T_all, logp_all, logq_all

# -------------------------
# P値計算
# -------------------------
def compute_pvalues_from_mcmc(T_samples, logp_s, logq_s, T_obs):
    """
    Calculates p-values for observed T-values using weighted MCMC samples.

    This function computes the p-value for each observed T-value by determining the
    proportion of MCMC samples that are equal to or greater than the observed value.
    Instead of a simple count, it uses importance sampling, weighting each MCMC sample
    by its relative probability. The weights are calculated from the log-probabilities of
    the states (`logp_s`) and the log-unnormalized probabilities from the proposal
    distribution (`logq_s`), which corrects for the discrepancy between the sampling
    distribution and the true target distribution.

    :param T_samples: A numpy array of sampled T-values from the MCMC simulation.
    :param logp_s: A numpy array of the log-probabilities of the sampled states.
    :param logq_s: A numpy array of the log-unnormalized probabilities of the sampled
                   states from the proposal distribution.
    :param T_obs: A numpy array of the observed T-values for which to compute the p-values.
    :return: A numpy array `p_hat` containing the calculated p-value for each observed T-value.
    """
    w = np.exp(logp_s - logq_s)
    w /= np.sum(w)
    T_samples = T_samples.ravel()
    w = w.ravel()
    mask = (T_samples[:, None] >= T_obs[None, :])
    p_hat = np.sum(w[:, None] * mask, axis=0)
    return p_hat

# -------------------------
# Main
# -------------------------
def main(args):
    # Numbaスレッド数の設定
    total_steps = args.n_steps
    using_frequency_data = args.freq
    n_threads = args.n_threads
    n_chains = total_steps // n_threads #args.n_chains
    burnin = args.burnin
    n_steps_per_chain = max(total_steps // n_chains, burnin * 2)
    thin = args.thin
    index_width = args.width

    local_prob = 0.5
    local_jump = 5
    verbose = args.verbose
    outdir = args.outdir
    os.makedirs(outdir, exist_ok=True)

    reports = {'condition':{}, 'results':{}}

    n_threads = min(1, n_threads)
    set_num_threads(n_threads)
    if verbose:
        print(f"Number of Numba threads set to: {get_num_threads()}")

    # データの読み込み
    try:
        if using_frequency_data:
            if args.t_file is False:
                raise Exception('observed index file is required if frequency data is used.')
            df = pd.read_csv(args.lr_file, sep="\t")#, header=None, names=["L", "R"])
            # print(df)
            Lfreq = df["L"].values
            Rfreq = df["R"].values
            df_lr = pd.read_csv(args.t_file, sep='\t')
        else:
            # read dump.tsv
            df = pd.read_csv(args.lr_file, sep="\t", header=None)#, header=None, names=["L", "R"])
            df.columns = ['chromosome', 'position', 'L', 'R']
            print(df)
            L = df["L"].values
            R = df["R"].values
            LR = []
            pos = df['position'].values.flatten()
            chrom = df['chromosome'].values.flatten()
            for i in range(0, df.shape[0]):
                lrvals = []
                offset = -index_width
                while offset <= index_width:
                    if offset != 0: 
                        j = i + offset
                        if 0 <= j < df.shape[0]:
                            if chrom[j] == chrom[i] and abs(pos[i] - pos[j]) < index_width:
                                lr = L[i] * R[i+offset] - L[i+offset] * R[i]
                                lrvals.append(lr)
                    offset += 1
                if len(lrvals) == 0:
                    LR.append(0)
                else:
                    LR.append(list(sorted(lrvals, key=lambda x:abs(x), reverse=True))[0])
                if abs(LR[-1]) > 10:
                    sys.stderr.write('\033[K{:.1f} % LR={}\n'.format(i * 100 / df.shape[0], LR[-1]))
            L = L[L > 0]
            R = R[R > 0]
            Lfreq = np.bincount(L)
            Rfreq = np.bincount(R)
            df_lr = pd.concat([df[['chromosome','position']], pd.DataFrame(LR, columns=['indicator', ])], axis=1)
            print(df_lr[df_lr['indicator']<-100])

    except FileNotFoundError:
        if verbose:
            print(f"Error: The file '{args.lr_file}' was not found.")
        return
    #df_lr['indicator'] = df_lr['indicator'].abs()#df_lr['indicator']<0]['indicator'] *= -1
    #print(df_lr[df_lr['indicator'].abs() > 10])
    df_signal = df_lr[df_lr['indicator'].abs()>0]

    # パラメータ推定
    fitting_method = args.method
    l_max = args.lmax
    max_val = args.max_val

    reports["condition"]["command"] = ' '.join(sys.argv)
    reports["condition"]["fitting_method"] = fitting_method
    reports["condition"]["l_max"] = l_max
    reports["condition"]["max_val"] = max_val
    reports["condition"]["using_frequency_data"] = using_frequency_data
    reports["condition"]["n_steps"] = n_steps_per_chain
    reports["condition"]["burnin"] = burnin
    reports["condition"]["thin"] = thin
    reports["condition"]["local_jump"] = local_jump
    reports["condition"]["local_prob"] = local_prob
    reports["condition"]["n_chains"] = n_chains
    reports["condition"]["n_threads"] = n_threads

    json.dumps(reports)

    alpha_L, beta_L = fit_powerlaw(Lfreq, method=fitting_method, Lmax=l_max, is_individual=False)
    alpha_R, beta_R = fit_powerlaw(Rfreq, method=fitting_method, Lmax=l_max, is_individual=False)
    reports["results"]['L'] = {'alpha':alpha_L, 'beta':beta_L, 'freq':Lfreq.tolist()}
    reports["results"]['R'] = {'alpha':alpha_R, 'beta':beta_R, 'freq':Rfreq.tolist()}

    # print(json.dumps(reports))

    vals_L, p_L = make_distribution(alpha_L, beta_L, max_val)
    vals_R, p_R = make_distribution(alpha_R, beta_R, max_val)

    # print(vals_L, p_L)
    # print(vals_R, p_R)

    print(f'{n_steps_per_chain=}')
    print(f'{n_chains=}')
    print(f'{n_threads=}')
    print(f'{local_jump=}')
    print(f'{local_prob=}')
    print(f'{burnin=}')
    print(f'{thin=}')
    print(f'{total_steps=}')
    print(f'{burnin=}')
    print(f'{thin=}')
    print(f'{local_jump=}')
    print(f'{local_prob=}')
    print(f'{n_chains=}')
    print(f'{n_threads=}')

    lambda_list = np.linspace(-0.001, 0.001, 50)
    
    # Numbaを用いた並列MCMCの実行
    T_all, logp_all, logq_all = run_mcmc_parallel_numba(
        vals_L, p_L, vals_R, p_R,
        lambda_list,
        n_steps=n_steps_per_chain,
        burnin=burnin,
        thin=thin,
        local_jump=local_jump,
        local_prob=local_prob,
        n_chains=n_chains
    )

    # 観測T値の読み込み
    res_dict = {}
    if using_frequency_data:
        try:
            obs = pd.read_csv(args.t_file, sep="\t")#, header=None)
            for keys in [('chromosome', 'chrom'), ('orientation', 'ori'), ('start',), ('end',)]:
                for key in keys:
                    if key.lower() in obs.columns:
                        res_dict[keys[0]] = obs[key].values
                        break
            # T_obs = pd.read_csv(args.t_file, sep="\t", header=None).iloc[:, 0].values
        except FileNotFoundError:
            print(f"Error: The file '{args.t_file}' was not found.")
            raise
    else:
        obs = df_signal
        for key in ('chromosome', 'position', ):
            res_dict[key] = obs[key].values
    # print(obs)
    # exit()
    
    # P値の計算

    T_obs = np.abs(obs['indicator'].values).flatten() if 'indicator' in obs.columns else obs.iloc[:, 0].values.flatten()
    pvals = compute_pvalues_from_mcmc(T_all, logp_all, logq_all, T_obs)
    res_dict['indicator'] = T_obs
    res_dict['pvalue'] = pvals
    out_df = pd.DataFrame(res_dict)#{"T": T_obs, "pval": pvals})
    
    # print(out_df.shape)
    out_df = out_df[out_df['indicator'].abs()>0]
    # print(out_df.shape)

    if len(pvals) > 0:
        qvals = statsmodels.stats.multitest.multipletests(out_df['pvalue'].values.flatten())[1]# fdrcorrection(pvals)[1]
    else:
        qvals = []
    out_df = pd.concat([out_df, pd.DataFrame(qvals, columns=['qvalue', ])], axis=1)
    
    # print(out_df.shape)
    # exit()

    # print(f'{qvals=}')
    # exit()
    #reports["results"]["data"] = list(zip(T_obs.tolist(), pvals.tolist()))

    # 結果の出力
    #res_dict['obs'] = T_obs
    #res_dict['pval'] = pvals
    #res_dict['qval'] = qvals
    #out_df = pd.DataFrame(res_dict)#{"T": T_obs, "pval": pvals})
    if verbose:
        print(out_df)
    fn_df = os.path.join(outdir, "stats.tsv")
    fn_results = os.path.join(outdir, "reports.json")
    reports['results']['data'] = os.path.abspath(fn_df)
    out_df.to_csv(fn_df, sep="\t", index=False)
    with open(fn_results, "w") as f:
        json.dump(reports, f, indent=2)
    return fn_results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Calculate p-values for L1R2-L2R1 using parallel MCMC.")
    parser.add_argument('-i', "--lr-file", required=True, help="Input file with L and R values (tab-separated).")
    parser.add_argument('-f', "--freq", action='store_true', help="Use frequency distribution.")
    parser.add_argument('-t', "--t-file", required=False, help="Input file with observed T values (tab-separated).")
    parser.add_argument('-o', "--outdir", required=True, help="Output file for T and p-values.")
    parser.add_argument('-m', "--method", choices=["loglog", "ks"], default="ks", help="Method for power-law parameter estimation.")
    parser.add_argument('-L', "--lmax", type=int, default=None, help="Maximum value to use for parameter estimation.")
    parser.add_argument("--max-val", type=int, default=1000, help="Maximum value for the generated distribution.")
    parser.add_argument('-n', "--n-steps", type=int, default=20000, help="Number of MCMC steps per chain.")
    parser.add_argument("--burnin", type=int, default=2000, help="Number of burn-in steps.")
    parser.add_argument("--thin", type=int, default=10, help="Thinning interval.")
    parser.add_argument("-p", '--n-threads', type=int, default=4, help="Number of parallel chains (and threads).")
    parser.add_argument('--verbose', action='store_true', help='Verbosity control')
    parser.add_argument('--width', type=int, default=10, help='Index calculation width')
    args = parser.parse_args()
    main(args)