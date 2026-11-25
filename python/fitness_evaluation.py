import numpy as np
import powerlaw
from scipy.stats import kstest, expon
import sys, os, re

def load_data(filename):
    """ load dumped.tsv """
    data = []
    with open(filename) as fi:
        for line in fi:
            items = line.strip().split('\t')
            cnt = int(items[2]) + int(items[3])
            if cnt > 0:
                data.append(cnt)
    return data

# --- 1. サンプルデータの生成 (例: 離散的な頻度データ) ---
# 実際の分析では、ここにあなたの離散的なデータ（例：単語の出現頻度、ウェブサイトの訪問者数など）を使用します。
# データは正の整数である必要があります。
# 例として、冪乗則に近いサンプルデータを作成

sample_data = load_data(sys.argv[1])
print(min(sample_data), max(sample_data))

# np.random.seed(42)
# data_size = 1000
# # 冪乗則に近いデータを生成 (最小値 xmin=1)
# sample_data = powerlaw.Power_Law(parameters=[2.5], xmin=1.0, discrete=True).generate_random(data_size)
# # 整数であることを保証
# sample_data = sample_data.astype(int)

print(f"データサイズ: {len(sample_data)}")
print(f"データの最小値: {np.min(sample_data)}")

# --- 2. モデルのフィッティングとパラメータ推定 ---
# discrete=True を設定し、離散分布としてフィッティング
print("\n--- フィッティングを開始 ---")
fit = powerlaw.Fit(sample_data, discrete=True)

# 冪乗則のパラメータ
alpha = fit.power_law.alpha
xmin_pl = fit.power_law.xmin
print(f"冪乗則: 指数 alpha = {alpha:.4f}, 最小値 xmin = {xmin_pl}")

# 指数関数のパラメータ
lambda_exp = fit.exponential.Lambda
xmin_exp = fit.exponential.xmin
print(f"指数関数: 減衰率 Lambda = {lambda_exp:.4f}, 最小値 xmin = {xmin_exp}")


# --- 3. モデルの比較 (尤度比検定: Likelihood Ratio Test) ---
# powerlaw vs. exponential を比較
# R: 対数尤度比。R > 0 なら powerlaw が優れている。R < 0 なら exponential が優れている。
# p: 検定の有意確率。p < 0.1 (または 0.05) でRの符号が統計的に有意。
R, p = fit.distribution_compare('power_law', 'exponential')

print("\n--- 尤度比検定 (Power Law vs. Exponential) ---")
print(f"対数尤度比 R = {R:.4f}")
print(f"p値 p = {p:.4e}")

if p < 0.1:
    if R > 0:
        print(f"結論: R > 0 かつ p < 0.1 のため、**冪乗則** が **指数関数** よりも統計的に有意に優れたモデルである。")
    else:
        print(f"結論: R < 0 かつ p < 0.1 のため、**指数関数** が **冪乗則** よりも統計的に有意に優れたモデルである。")
else:
    print(f"結論: p >= 0.1 のため、両モデル間の適合度に統計的に有意な差はない。")

# --- 4. 適合度検定（KS検定の応用） ---
# kstestは連続分布向けだが、ここでは補正が適用された powerlaw パッケージの機能を利用するか、
# SciPyのk-s testを参考として実行する。
# 注: powerlaw.Fit オブジェクトは、最適なx_minを見つける際にKS統計量Dを最小化する手法を用います。
# 厳密な離散KS検定は複雑ですが、powerlawはフィッティングの段階でKS距離を計算しています。

# ここでは、データが各モデルにどれだけ「フィットしていないか」を示すKS距離 D を比較する
D_powerlaw = fit.power_law.D
D_exponential = fit.exponential.D

print("\n--- 適合度比較 (KS距離: 距離が小さいほど適合) ---")
print(f"冪乗則のKS距離 D: {D_powerlaw:.4f}")
print(f"指数関数のKS距離 D: {D_exponential:.4f}")

if D_powerlaw < D_exponential:
    print("KS距離: 冪乗則の方が小さい → 適合度がより高い可能性がある。")
else:
    print("KS距離: 指数関数の方が小さい → 適合度がより高い可能性がある。")

# --- 5. 補足: スケールの描画 ---
# powerlawパッケージはグラフの描画にも優れています
# fit.plot_pdf(color='b', linewidth=2, label='PDF')
# fit.power_law.plot_pdf(color='r', linestyle='--', label='Power Law Fit')
# fit.exponential.plot_pdf(color='g', linestyle=':', label='Exponential Fit')
# plt.legend()
# plt.show()