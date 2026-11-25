#!/usr/bin/env python3
"""
run_ae.py  ─  bam2matrix.py 出力から Autoencoder を学習・推論するスクリプト

Usage:
    # 初回学習 (デフォルト設定)
    python run_ae.py outs/sample1

    # 出力次元数だけ変えて再出力 (学習済みモデルを再利用)
    python run_ae.py outs/sample1 --output-dims 5

    # アーキテクチャを変えて強制再学習
    python run_ae.py outs/sample1 --latent-dim 32 --hidden-dims 512 256 128 64

    # 別ディレクトリに結果を保存
    python run_ae.py outs/sample1 --output-dir results/run1

    # 強制再学習
    python run_ae.py outs/sample1 --force-learn

入力 (bam2matrix.py の -o で指定したプレフィックス):
    {input}_features.npz   : 特徴量行列 (scipy sparse CSR, float32)
    {input}_meta.tsv       : ウィンドウメタ情報
    {input}_params.json    : 実行パラメータ・次元情報

出力 (--output-dir、デフォルト: {input}_ae/):
    model.h5                 : 学習済みモデル (HDF5)
    model_config.json        : アーキテクチャ情報 (モデル再利用判定用)
    latent_coords.csv        : 潜在空間座標 + ウィンドウメタ情報
    umap_coords.csv          : UMAP 3次元座標 (--umap-dims で変更可、0 でスキップ)
    reconstruction_error.csv : ウィンドウごとの再構成誤差 (MSE)
    training_loss.csv        : エポック損失 (学習時のみ)
    pca_coords.csv           : PCA 座標 (--pca-dims 指定時のみ)

モデル再利用ロジック:
    学習に影響するパラメータ (input_dim, hidden_dims, latent_dim, dropout) の
    ハッシュをモデルと共に保存する。再実行時にハッシュが一致すれば学習をスキップし、
    推論だけ行う (--output-dims の変更などに対応)。
    ハッシュが不一致 (アーキテクチャ変更) または --force-learn 指定時は再学習する。
"""

import argparse
import hashlib
import json
import logging
import os
import sys
from typing import Dict, List, Optional, Tuple

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
import torch
import torch.nn as nn
import torch.optim as optim
from torch.utils.data import DataLoader, TensorDataset


# ─────────────────────────────────────────────────────────────────────────────
# デフォルト値
# ─────────────────────────────────────────────────────────────────────────────
DEFAULTS: Dict = {
    # ── モデルアーキテクチャ (変更時は再学習) ──────────────────────────────
    'latent_dim':   16,           # 潜在空間の次元数
    'hidden_dims':  [256, 128, 64],  # Encoder 隠れ層 (Decoder は逆順)
    'dropout':      0.2,          # Dropout 率
    # ── 学習ハイパーパラメータ ────────────────────────────────────────────
    'epochs':       200,
    'batch_size':   256,
    'lr':           1e-3,
    'weight_decay': 1e-4,
    'patience':     30,           # Early stopping patience (エポック数)
    'min_delta':    1e-5,         # Early stopping 最小改善量
    'val_split':    0.1,          # バリデーション割合
    # ── 出力パラメータ (変更しても再学習不要) ──────────────────────────────
    'output_dims':  None,         # CSV に書き出す潜在次元数 (None = latent_dim 全次元)
    'pca_dims':     None,         # 潜在ベクトルに PCA をかけて書き出す次元数 (None = スキップ)
    'umap_dims':    3,            # 潜在ベクトルに UMAP をかける次元数 (None = スキップ)
}


# ─────────────────────────────────────────────────────────────────────────────
# 引数パーサ
# ─────────────────────────────────────────────────────────────────────────────
def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description='bam2matrix.py 出力から Autoencoder を学習・推論する',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument(
        'input',
        help='bam2matrix.py の -o で指定したプレフィックス '
             '(例: outs/sample1  → outs/sample1_features.npz などを参照)',
    )
    p.add_argument(
        '--output-dir', default=None,
        help='出力ディレクトリ (デフォルト: {input}_ae/)',
    )
    p.add_argument(
        '--model', default=None,
        help='既存モデル .h5 パス (デフォルト: output-dir/model.h5)',
    )
    p.add_argument(
        '--force-learn', action='store_true',
        help='フィンガープリントが一致しても強制的に再学習する',
    )

    # ── モデルアーキテクチャ (変更時は再学習) ─────────────────────────────
    arch = p.add_argument_group(
        'モデルアーキテクチャ',
        description='これらの変更はモデルの再学習を要する',
    )
    arch.add_argument('--latent-dim', type=int, default=None,
                      help=f'潜在空間の次元数  [default: {DEFAULTS["latent_dim"]}]')
    arch.add_argument('--hidden-dims', type=int, nargs='+', default=None,
                      help=f'Encoder 隠れ層サイズ  [default: {DEFAULTS["hidden_dims"]}]')
    arch.add_argument('--dropout', type=float, default=None,
                      help=f'Dropout 率  [default: {DEFAULTS["dropout"]}]')

    # ── 学習ハイパーパラメータ ────────────────────────────────────────────
    tr = p.add_argument_group('学習パラメータ')
    tr.add_argument('--epochs',       type=int,   default=None,
                    help=f'最大エポック数  [default: {DEFAULTS["epochs"]}]')
    tr.add_argument('--batch-size',   type=int,   default=None,
                    help=f'バッチサイズ  [default: {DEFAULTS["batch_size"]}]')
    tr.add_argument('--lr',           type=float, default=None,
                    help=f'学習率  [default: {DEFAULTS["lr"]}]')
    tr.add_argument('--weight-decay', type=float, default=None,
                    help=f'Weight decay  [default: {DEFAULTS["weight_decay"]}]')
    tr.add_argument('--patience',     type=int,   default=None,
                    help=f'Early stopping patience (エポック)  [default: {DEFAULTS["patience"]}]')
    tr.add_argument('--min-delta',    type=float, default=None,
                    help=f'Early stopping 最小改善量  [default: {DEFAULTS["min_delta"]}]')
    tr.add_argument('--val-split',    type=float, default=None,
                    help=f'バリデーション割合  [default: {DEFAULTS["val_split"]}]')

    # ── 出力パラメータ (再学習不要) ────────────────────────────────────────
    out = p.add_argument_group(
        '出力パラメータ',
        description='これらの変更は学習済みモデルをそのまま利用できる',
    )
    out.add_argument('--output-dims', type=int, default=None,
                     help='CSV に書き出す潜在次元数 (latent-dim 以下)  '
                          '[default: latent-dim 全次元]')
    out.add_argument('--pca-dims', type=int, default=None,
                     help='潜在ベクトルに PCA をかけて pca_coords.csv として出力する次元数  '
                          '[default: スキップ]')
    out.add_argument('--umap-dims', type=int, default=None,
                     help='潜在ベクトルに UMAP をかけて umap_coords.csv として出力する次元数  '
                          f'[default: {DEFAULTS["umap_dims"]}]')

    p.add_argument('--device', default='auto',
                   choices=['auto', 'cpu', 'cuda', 'mps'],
                   help='使用デバイス')
    p.add_argument('--verbose', action='store_true')
    return p.parse_args()


# ─────────────────────────────────────────────────────────────────────────────
# ユーティリティ
# ─────────────────────────────────────────────────────────────────────────────
def setup_logger(verbose: bool = False) -> logging.Logger:
    level = logging.DEBUG if verbose else logging.INFO
    logging.basicConfig(
        level=level,
        format='%(asctime)s %(levelname)s  %(message)s',
        datefmt='%H:%M:%S',
    )
    return logging.getLogger(__name__)


def select_device(preference: str) -> torch.device:
    if preference == 'auto':
        if torch.cuda.is_available():
            return torch.device('cuda')
        if hasattr(torch.backends, 'mps') and torch.backends.mps.is_available():
            return torch.device('mps')
        return torch.device('cpu')
    return torch.device(preference)


def find_input_files(prefix: str) -> Tuple[str, str, str]:
    """プレフィックスから 3 つの入力ファイルを特定して返す。"""
    npz   = prefix + '_features.npz'
    tsv   = prefix + '_meta.tsv'
    jpath = prefix + '_params.json'
    missing = [f for f in [npz, tsv, jpath] if not os.path.exists(f)]
    if missing:
        raise FileNotFoundError(
            'bam2matrix.py の出力ファイルが見つかりません:\n'
            + '\n'.join(f'  {f}' for f in missing)
        )
    return npz, tsv, jpath


def load_features(npz_path: str) -> np.ndarray:
    """scipy sparse npz → dense float32"""
    return sp.load_npz(npz_path).toarray().astype(np.float32)


def model_fingerprint(
    input_dim:   int,
    hidden_dims: List[int],
    latent_dim:  int,
    dropout:     float,
) -> str:
    """
    学習に影響するアーキテクチャパラメータから 12 文字のハッシュを生成する。
    このハッシュが一致すれば既存モデルを再利用できる。
    """
    key = {
        'input_dim':   input_dim,
        'hidden_dims': list(hidden_dims),
        'latent_dim':  latent_dim,
        'dropout':     round(float(dropout), 6),
    }
    return hashlib.md5(
        json.dumps(key, sort_keys=True).encode()
    ).hexdigest()[:12]


# ─────────────────────────────────────────────────────────────────────────────
# モデル定義
# ─────────────────────────────────────────────────────────────────────────────
class RegionAutoencoder(nn.Module):
    """
    ゲノム領域ヒストグラム特徴量用 Autoencoder。

    入力  : bam2matrix.py が出力した特徴ベクトル (全次元 [0,1] 正規化済み)
    損失  : MSE (全次元均一 ─ ヒストグラム・スカラー・one-hot 混在でも適用可)
    出力層: Sigmoid (出力を [0,1] に制約)
    構造  : Encoder (input → hidden → latent) + Decoder (latent → hidden → input)
             各隠れ層: Linear → BatchNorm1d → ReLU → Dropout
    """

    def __init__(
        self,
        input_dim:   int,
        latent_dim:  int        = 16,
        hidden_dims: List[int]  = None,
        dropout:     float      = 0.2,
    ):
        super().__init__()
        self.input_dim   = input_dim
        self.latent_dim  = latent_dim
        self.hidden_dims = list(hidden_dims or [256, 128, 64])
        self.dropout_rate = dropout

        # ── Encoder ───────────────────────────────────────────────────────
        enc: List[nn.Module] = []
        prev = input_dim
        for h in self.hidden_dims:
            enc += [nn.Linear(prev, h), nn.BatchNorm1d(h), nn.ReLU(), nn.Dropout(dropout)]
            prev = h
        enc.append(nn.Linear(prev, latent_dim))
        self.encoder = nn.Sequential(*enc)

        # ── Decoder ───────────────────────────────────────────────────────
        dec: List[nn.Module] = []
        prev = latent_dim
        for h in reversed(self.hidden_dims):
            dec += [nn.Linear(prev, h), nn.BatchNorm1d(h), nn.ReLU(), nn.Dropout(dropout)]
            prev = h
        dec += [nn.Linear(prev, input_dim), nn.Sigmoid()]
        self.decoder = nn.Sequential(*dec)

    def forward(self, x: torch.Tensor) -> Tuple[torch.Tensor, torch.Tensor]:
        z     = self.encoder(x)
        recon = self.decoder(z)
        return recon, z

    def encode(self, x: torch.Tensor) -> torch.Tensor:
        return self.encoder(x)


# ─────────────────────────────────────────────────────────────────────────────
# HDF5 保存・読み込み
# ─────────────────────────────────────────────────────────────────────────────
def save_model(model: RegionAutoencoder, path: str) -> None:
    """モデルの重みとアーキテクチャ情報を HDF5 に保存する。"""
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with h5py.File(path, 'w') as f:
        f.attrs['input_dim']   = model.input_dim
        f.attrs['latent_dim']  = model.latent_dim
        f.attrs['hidden_dims'] = np.array(model.hidden_dims, dtype=np.int32)
        f.attrs['dropout']     = model.dropout_rate
        g = f.create_group('weights')
        for name, param in model.state_dict().items():
            arr = param.cpu().numpy()
            kw  = {'compression': 'gzip'} if arr.ndim > 0 else {}
            g.create_dataset(name, data=arr, **kw)


def load_model(path: str) -> RegionAutoencoder:
    """HDF5 からモデルを完全復元する。"""
    with h5py.File(path, 'r') as f:
        input_dim   = int(f.attrs['input_dim'])
        latent_dim  = int(f.attrs['latent_dim'])
        hidden_dims = list(f.attrs['hidden_dims'].astype(int))
        dropout     = float(f.attrs.get('dropout', 0.2))
        state_dict: Dict[str, torch.Tensor] = {}

        def _collect(name: str, obj) -> None:
            if isinstance(obj, h5py.Dataset):
                arr = obj[()]
                state_dict[name] = (
                    torch.FloatTensor(arr) if arr.ndim > 0
                    else torch.tensor(arr.item())
                )
        f['weights'].visititems(_collect)

    model = RegionAutoencoder(input_dim, latent_dim, hidden_dims, dropout)
    model.load_state_dict(state_dict)
    return model


# ─────────────────────────────────────────────────────────────────────────────
# 学習
# ─────────────────────────────────────────────────────────────────────────────
def train_model(
    model:   RegionAutoencoder,
    X:       torch.Tensor,
    params:  Dict,
    device:  torch.device,
    logger:  logging.Logger,
) -> List[Dict]:
    """
    モデルを学習しエポック損失の履歴を返す。

    - val_split 割合のデータをバリデーションに使用する
    - Early stopping はバリデーション損失を基準とする
    - 最小バリデーション損失を記録した時点の重みを復元して返す
    """
    model.to(device)
    n      = len(X)
    n_val  = max(1, int(n * params['val_split']))
    perm   = torch.randperm(n)
    X_val   = X[perm[:n_val]]
    X_train = X[perm[n_val:]]

    loader    = DataLoader(TensorDataset(X_train),
                           batch_size=params['batch_size'], shuffle=True,
                           drop_last=(len(X_train) > params['batch_size']))
    criterion = nn.MSELoss()
    optimizer = optim.AdamW(model.parameters(),
                            lr=params['lr'], weight_decay=params['weight_decay'])
    scheduler = optim.lr_scheduler.CosineAnnealingLR(
        optimizer, T_max=params['epochs'], eta_min=params['lr'] * 0.01,
    )

    history: List[Dict] = []
    best_val    = float('inf')
    patience_cnt = 0
    best_state: Optional[Dict] = None

    model.train()
    for epoch in range(1, params['epochs'] + 1):
        train_loss = 0.0
        for (batch,) in loader:
            batch = batch.to(device)
            optimizer.zero_grad()
            recon, _ = model(batch)
            loss = criterion(recon, batch)
            loss.backward()
            optimizer.step()
            train_loss += loss.item()
        scheduler.step()
        avg_train = train_loss / len(loader)

        # バリデーション損失 (勾配なし)
        model.eval()
        with torch.no_grad():
            xv = X_val.to(device)
            rv, _ = model(xv)
            val_loss = criterion(rv, xv).item()
        model.train()

        history.append({
            'epoch':      epoch,
            'train_loss': avg_train,
            'val_loss':   val_loss,
        })

        if epoch % 10 == 0 or epoch == 1:
            logger.info(
                f'Epoch [{epoch:>4}/{params["epochs"]}]  '
                f'train={avg_train:.6f}  val={val_loss:.6f}  '
                f'lr={scheduler.get_last_lr()[0]:.2e}'
            )

        # Early stopping (バリデーション損失基準)
        if val_loss < best_val - params['min_delta']:
            best_val     = val_loss
            patience_cnt = 0
            best_state   = {k: v.cpu().clone() for k, v in model.state_dict().items()}
        else:
            patience_cnt += 1
            if patience_cnt >= params['patience']:
                logger.info(
                    f'Early stopping: epoch={epoch}  '
                    f'best_val={best_val:.6f}  patience={params["patience"]}'
                )
                break

    # 最良状態の重みを復元
    if best_state is not None:
        model.load_state_dict(best_state)
    model.eval()
    return history


# ─────────────────────────────────────────────────────────────────────────────
# 推論
# ─────────────────────────────────────────────────────────────────────────────
@torch.no_grad()
def run_inference(
    model:      RegionAutoencoder,
    X:          torch.Tensor,
    batch_size: int,
    device:     torch.device,
) -> Tuple[np.ndarray, np.ndarray]:
    """
    全サンプルの潜在ベクトルとサンプルごとの再構成誤差 (MSE) を返す。

    Returns
    -------
    latent_np : ndarray, shape (N, latent_dim)
    err_np    : ndarray, shape (N,)
    """
    model.to(device)
    model.eval()
    loader  = DataLoader(TensorDataset(X), batch_size=batch_size, shuffle=False)
    latents: List[torch.Tensor] = []
    errors:  List[torch.Tensor] = []
    crit = nn.MSELoss(reduction='none')

    for (batch,) in loader:
        batch = batch.to(device)
        recon, z = model(batch)
        latents.append(z.cpu())
        errors.append(crit(recon, batch).mean(dim=1).cpu())

    return (
        torch.cat(latents).numpy().astype(np.float32),
        torch.cat(errors).numpy().astype(np.float32),
    )


# ─────────────────────────────────────────────────────────────────────────────
# メイン処理
# ─────────────────────────────────────────────────────────────────────────────
def main() -> None:
    args   = parse_args()
    logger = setup_logger(args.verbose)
    device = select_device(args.device)

    # ── 入力ファイル確認 ───────────────────────────────────────────────────
    npz_path, tsv_path, json_path = find_input_files(args.input)

    with open(json_path, encoding='utf-8') as f:
        in_params = json.load(f)

    feature_dim  = int(in_params['feature_dim'])
    protocol     = in_params.get('protocol', 'circleseq')
    ae_input_dim = feature_dim   # chrom_onehot/scaled_pos はベクトルに含まれない

    # ── パラメータ解決 (DEFAULTS < CLI) ──────────────────────────────────
    def resolve(key: str):
        """CLI 引数が None なら DEFAULTS を使う。"""
        v = getattr(args, key, None)
        return v if v is not None else DEFAULTS[key]

    latent_dim  = resolve('latent_dim')
    hidden_dims = args.hidden_dims if args.hidden_dims is not None else DEFAULTS['hidden_dims']
    dropout     = resolve('dropout')
    _odims = resolve('output_dims')
    output_dims = latent_dim if _odims is None else min(_odims, latent_dim)
    pca_dims  = resolve('pca_dims')
    umap_dims = resolve('umap_dims')
    params = {
        'latent_dim':   latent_dim,
        'hidden_dims':  hidden_dims,
        'dropout':      dropout,
        'epochs':       resolve('epochs'),
        'batch_size':   resolve('batch_size'),
        'lr':           resolve('lr'),
        'weight_decay': resolve('weight_decay'),
        'patience':     resolve('patience'),
        'min_delta':    resolve('min_delta'),
        'val_split':    resolve('val_split'),
    }

    # ── 出力ディレクトリ ───────────────────────────────────────────────────
    out_dir     = args.output_dir or (args.input + '_ae')
    os.makedirs(out_dir, exist_ok=True)
    model_path  = args.model or os.path.join(out_dir, 'model.h5')
    config_path = os.path.join(out_dir, 'model_config.json')

    fp = model_fingerprint(ae_input_dim, hidden_dims, latent_dim, dropout)

    logger.info('=' * 60)
    logger.info(f'入力プレフィックス : {args.input}')
    logger.info(f'プロトコル         : {protocol}')
    logger.info(f'feature_dim        : {feature_dim}  (bam2matrix 出力, chrom/pos 除外済み)')
    logger.info(f'出力ディレクトリ   : {out_dir}')
    logger.info(f'モデル             : {model_path}')
    logger.info(
        f'アーキテクチャ     : '
        f'input={ae_input_dim} → hidden={hidden_dims} → latent={latent_dim}'
    )
    logger.info(f'フィンガープリント : {fp}')
    logger.info(f'出力潜在次元数     : {output_dims}')
    logger.info(f'PCA 次元数         : {pca_dims if pca_dims else "スキップ"}')
    logger.info(f'UMAP 次元数        : {umap_dims if umap_dims else "スキップ"}')
    logger.info(f'device             : {device}')
    logger.info('=' * 60)

    # ── モデル再利用判定 ───────────────────────────────────────────────────
    do_train = True
    model: Optional[RegionAutoencoder] = None

    if (not args.force_learn
            and os.path.exists(model_path)
            and os.path.exists(config_path)):
        with open(config_path, encoding='utf-8') as f:
            saved_cfg = json.load(f)
        saved_fp = saved_cfg.get('fingerprint', '')
        if saved_fp == fp:
            logger.info('フィンガープリント一致 → 学習をスキップして既存モデルを使用します')
            model    = load_model(model_path)
            do_train = False
        else:
            logger.info(
                f'フィンガープリント不一致 '
                f'(saved={saved_fp!r}, current={fp!r}) → 再学習します'
            )

    # ── データ読み込み ─────────────────────────────────────────────────────
    logger.info('特徴量読み込み中...')
    X       = load_features(npz_path)           # (N, feature_dim)
    meta_df = pd.read_csv(tsv_path, sep='\t')

    if X.shape[0] != len(meta_df):
        raise ValueError(
            f'行数不一致: features={X.shape[0]}, meta={len(meta_df)}'
        )
    if X.shape[1] != feature_dim:
        raise ValueError(
            f'次元数不一致: features={X.shape[1]}, params.json={feature_dim}'
        )

    N = X.shape[0]
    logger.info(f'サンプル数={N:,}  feature_dim={feature_dim}')

    X_tensor = torch.FloatTensor(X)
    del X   # メモリ解放

    # ── モデル作成 (再利用しない場合) ────────────────────────────────────
    if model is None:
        model = RegionAutoencoder(
            input_dim=ae_input_dim,
            latent_dim=latent_dim,
            hidden_dims=hidden_dims,
            dropout=dropout,
        )
        total_params = sum(p.numel() for p in model.parameters())
        logger.info(
            f'モデル新規作成: hidden={hidden_dims}  latent={latent_dim}  '
            f'dropout={dropout}  パラメータ数={total_params:,}'
        )

    # ── 学習 ──────────────────────────────────────────────────────────────
    if do_train:
        logger.info(
            f'学習開始: epochs={params["epochs"]}  batch={params["batch_size"]}  '
            f'lr={params["lr"]}  val_split={params["val_split"]}'
        )
        history = train_model(model, X_tensor, params, device, logger)

        # 損失履歴保存
        loss_path = os.path.join(out_dir, 'training_loss.csv')
        pd.DataFrame(history).to_csv(loss_path, index=False)
        logger.info(f'学習損失 → {loss_path}')

        # モデル保存
        save_model(model, model_path)
        cfg = {
            'input_dim':   ae_input_dim,
            'hidden_dims': hidden_dims,
            'latent_dim':  latent_dim,
            'dropout':     dropout,
            'fingerprint': fp,
            'protocol':    protocol,
            'bam2matrix_params': {
                k: in_params[k]
                for k in ('wsize', 'max_dist', 'min_mapq', 'feature_dim')
                if k in in_params
            },
        }
        with open(config_path, 'w', encoding='utf-8') as f:
            json.dump(cfg, f, ensure_ascii=False, indent=2)
        logger.info(f'モデル → {model_path}')
        logger.info(f'設定   → {config_path}')

    # ── 推論 (全サンプル) ─────────────────────────────────────────────────
    logger.info('推論中 (潜在空間座標・再構成誤差の計算)...')
    infer_batch = min(params['batch_size'] * 4, 4096)
    latent_np, err_np = run_inference(model, X_tensor, infer_batch, device)
    # latent_np: (N, latent_dim)  err_np: (N,)

    # ── メタ列の選択 ──────────────────────────────────────────────────────
    base_cols = ['idx', 'id', 'chrom', 'win_start', 'win_end', 'center', 'n_reads']
    extra_cols = [c for c in [
        'n_pairs_minus_odn', 'n_pairs_plus_odn',
        'n_pairs_minus_noodn', 'n_pairs_plus_noodn',
    ] if c in meta_df.columns]
    meta_cols = [c for c in base_cols + extra_cols if c in meta_df.columns]
    meta_sub  = meta_df[meta_cols].reset_index(drop=True)

    # ── 潜在空間座標 CSV ──────────────────────────────────────────────────
    latent_cols = [f'latent_{i}' for i in range(output_dims)]
    latent_df   = pd.concat([
        meta_sub,
        pd.DataFrame(latent_np[:, :output_dims],
                     columns=latent_cols, dtype=np.float32),
    ], axis=1)
    latent_path = os.path.join(out_dir, 'latent_coords.csv')
    latent_df.to_csv(latent_path, index=False)
    logger.info(f'潜在空間座標 ({output_dims}次元) → {latent_path}')

    # ── 潜在ベクトルの PCA (オプション) ──────────────────────────────────
    if pca_dims is not None:
        n_comp = min(pca_dims, latent_np.shape[1], latent_np.shape[0])
        logger.info(f'PCA を実行中 (n_components={n_comp})...')
        from sklearn.decomposition import TruncatedSVD
        # 潜在ベクトルは小さい (N × latent_dim) ので TruncatedSVD で十分高速
        # IncrementalPCA と異なり中心化が不要なため、手動でセンタリング
        mean_z = latent_np.mean(axis=0, keepdims=True)
        svd = TruncatedSVD(n_components=n_comp, random_state=0)
        pca_coords = svd.fit_transform(latent_np - mean_z)
        explained = svd.explained_variance_ratio_
        logger.info(
            f'  累積寄与率 ({n_comp}成分): '
            f'{explained.cumsum()[-1] * 100:.1f}%  '
            f'({", ".join(f"PC{i+1}={r*100:.1f}%" for i, r in enumerate(explained))})'
        )
        pca_df = pd.concat([
            meta_sub,
            pd.DataFrame(pca_coords,
                         columns=[f'pc_{i}' for i in range(n_comp)],
                         dtype=np.float32),
        ], axis=1)
        pca_path = os.path.join(out_dir, 'pca_coords.csv')
        pca_df.to_csv(pca_path, index=False)
        logger.info(f'PCA 座標 ({n_comp}次元) → {pca_path}')

    # ── 潜在ベクトルの UMAP (デフォルト 3次元) ─────────────────────────────
    if umap_dims:
        n_comp = min(umap_dims, latent_np.shape[0] - 1)
        logger.info(f'UMAP を実行中 (n_components={n_comp}, N={latent_np.shape[0]:,})...')
        try:
            from umap_metal import UMAP
            logger.info('  umap_metal を使用 (Metal GPU)')
        except ImportError:
            from umap import UMAP
            logger.info('  umap-learn を使用 (CPU)')
        reducer     = UMAP(n_components=n_comp, random_state=0)
        umap_coords = reducer.fit_transform(latent_np)
        umap_df = pd.concat([
            meta_sub,
            pd.DataFrame(umap_coords,
                         columns=[f'umap_{i}' for i in range(n_comp)],
                         dtype=np.float32),
        ], axis=1)
        umap_path = os.path.join(out_dir, 'umap_coords.csv')
        umap_df.to_csv(umap_path, index=False)
        logger.info(f'UMAP 座標 ({n_comp}次元) → {umap_path}')

    # ── 再構成誤差 CSV ────────────────────────────────────────────────────
    err_df              = meta_sub.copy()
    err_df['recon_error'] = err_np
    err_path = os.path.join(out_dir, 'reconstruction_error.csv')
    err_df.to_csv(err_path, index=False)
    logger.info(f'再構成誤差 → {err_path}')

    # ── サマリ ────────────────────────────────────────────────────────────
    logger.info('─' * 60)
    logger.info(f'サンプル数          : {N:,}')
    logger.info(f'再構成誤差 mean     : {err_np.mean():.6f}')
    logger.info(f'再構成誤差 std      : {err_np.std():.6f}')
    logger.info(f'再構成誤差 max      : {err_np.max():.6f}')

    logger.info('再構成誤差 Top 10 (off-target 候補):')
    top10 = err_df.nlargest(10, 'recon_error')
    for _, row in top10.iterrows():
        loc = f'{row["chrom"]}:{int(row["center"]):,}'
        logger.info(f'  {loc:28s}  recon_error={row["recon_error"]:.6f}')
    logger.info('完了')


if __name__ == '__main__':
    main()
