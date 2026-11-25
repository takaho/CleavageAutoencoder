#!/usr/bin/env python3
"""
train_ae.py  -  CIRCLE-seq / GUIDE-seq Autoencoder 学習・推論スクリプト

Usage (学習):
    python train_ae.py \\
        --features  output/prefix_features.npy \\
        --meta      output/prefix_meta.tsv \\
        --output    results/run1

Usage (既存モデルで推論):
    python train_ae.py \\
        --features  output/prefix_features.npy \\
        --meta      output/prefix_meta.tsv \\
        --model     results/run1/model.h5 \\
        --output    results/run1_eval

Usage (強制再学習):
    python train_ae.py ... --model existing.h5 --force-learn

出力 (--output ディレクトリ):
    model.h5               : 学習済みモデル (HDF5)
    latent_coords.csv      : 潜在空間座標 (latent_0〜2 + メタ情報)
    reconstruction_error.csv : 再構成誤差 per サンプル
    training_loss.csv      : エポックごとの損失 (学習時のみ)
"""

import argparse
import logging
import os
import sys
from typing import Optional

import h5py
import numpy as np
import pandas as pd
import torch
import torch.nn as nn
import torch.optim as optim
from torch.utils.data import DataLoader, TensorDataset

# ─────────────────────────────────────────────────────────────────────────────
# 引数パーサ
# ─────────────────────────────────────────────────────────────────────────────
def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description='CIRCLE-seq/GUIDE-seq Autoencoder 学習・推論',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument('--features', required=True,
                   help='make_ae_input.py が出力した _features.npy')
    p.add_argument('--meta',     required=True,
                   help='make_ae_input.py が出力した _meta.tsv')
    p.add_argument('--output',   required=True,
                   help='出力ディレクトリ')
    p.add_argument('--model',    default=None,
                   help='既存モデルの .h5 パス。指定時は学習をスキップ')
    p.add_argument('--force-learn', action='store_true',
                   help='--model 指定時でも強制的に学習する')

    # モデル構造
    p.add_argument('--latent-dim', type=int, default=16,
                   help='潜在空間の次元数 (出力 CSV は先頭 3 次元)')
    p.add_argument('--hidden-dims', type=int, nargs='+',
                   default=[256, 128, 64],
                   help='Encoder の隠れ層サイズ (Decoder は逆順)')

    # 学習ハイパーパラメータ
    p.add_argument('--epochs',      type=int,   default=100)
    p.add_argument('--batch-size',  type=int,   default=128)
    p.add_argument('--lr',          type=float, default=1e-3)
    p.add_argument('--weight-decay',type=float, default=1e-4)
    p.add_argument('--dropout',     type=float, default=0.2)
    p.add_argument('--patience',    type=int,   default=20,
                   help='Early stopping のエポック数')
    p.add_argument('--min-delta',   type=float, default=1e-4,
                   help='Early stopping の最小改善量 (これ未満の改善は停滞とみなす)')

    # 損失の重み
    p.add_argument('--seq-dims',    type=int,   default=423,
                   help='BCE を適用する次元数 (one-hot DNA 400 + chrom one-hot 23 = 423)')

    # on-target サンプルの指定 (学習に使うサブセット)
    p.add_argument('--on-target', default=None,
                   metavar='CHR:START-END',
                   help='on-target 領域 (例: chr16:10000000-10002000)。'
                        '指定時はその領域のサンプルを優先して学習。'
                        '該当サンプルが 0 件の場合は全サンプルで学習。'
                        '未指定時も全サンプルで学習。')

    p.add_argument('--device', default='auto',
                   choices=['auto', 'cpu', 'cuda', 'mps'],
                   help='使用デバイス')
    p.add_argument('--verbose', action='store_true')
    return p.parse_args()


# features.npy の格納次元 → AE入力次元の変換定数
STORED_DIM   = 406   # make_ae_input.py が出力する格納形式の次元数
AE_INPUT_DIM = 428   # AE が受け取る変換後の次元数
CHROM_DIM    = 23    # chr1-22 + chrX
POS_COL      = 405   # features.npy における生整数位置の列インデックス
CHROM_COL    = 400   # features.npy における染色体番号の列インデックス


def stored_to_ae_input(X_stored: np.ndarray, meta_df: pd.DataFrame) -> np.ndarray:
    """
    make_ae_input.py の出力 (406次元) を AE入力 (428次元) に変換する。

    変換内容:
      dim[400]       chrom_number (int 1-23) → 23次元 one-hot  [400:423]
      dim[401:405]   gap/gc/grna_mm/protocol → そのまま        [423:427]
      dim[405]       raw_position (int bp)   → scaled_pos      [427]
                     scaled_pos = position / chrom_length (metadata から取得)

    Parameters
    ----------
    X_stored : ndarray, shape (N, 406)
    meta_df  : DataFrame, 'chrom_length' 列を含む

    Returns
    -------
    ndarray, shape (N, 428), float32
    """
    N = len(X_stored)
    assert X_stored.shape[1] == STORED_DIM, \
        f'格納次元数エラー: {X_stored.shape[1]} != {STORED_DIM}'

    # DNA one-hot [0:400] はそのまま
    dna_part = X_stored[:, :400]

    # 染色体番号 → 23次元 one-hot
    chrom_nums  = X_stored[:, CHROM_COL].astype(np.int32)   # 0-23
    chrom_onehot = np.zeros((N, CHROM_DIM), dtype=np.float32)
    valid = (chrom_nums >= 1) & (chrom_nums <= CHROM_DIM)
    chrom_onehot[valid, chrom_nums[valid] - 1] = 1.0

    # gap / gc / grna_mm / protocol [401:405] はそのまま
    scalar_part = X_stored[:, 401:405]

    # 生整数位置 → 0-1 スケール
    raw_pos    = X_stored[:, POS_COL]
    chrom_lens = meta_df['chrom_length'].values.astype(np.float32)
    chrom_lens = np.where(chrom_lens > 0, chrom_lens, 1.0)
    scaled_pos = np.clip(raw_pos / chrom_lens, 0.0, 1.0).reshape(-1, 1)

    return np.concatenate(
        [dna_part, chrom_onehot, scalar_part, scaled_pos], axis=1
    ).astype(np.float32)


def setup_logger(verbose: bool = False) -> logging.Logger:
    level = logging.DEBUG if verbose else logging.INFO
    logging.basicConfig(
        level=level,
        format='%(asctime)s %(levelname)s  %(message)s',
        datefmt='%H:%M:%S',
    )
    return logging.getLogger(__name__)


def parse_on_target(value: str) -> tuple:
    """
    'chr16:10000000-10002000' 形式をパースして (chrom, start, end) を返す。
    パース失敗時は (None, None, None)。
    """
    if not value:
        return None, None, None
    import re
    m = re.match(r'^([\w.]+):(\d+)-(\d+)$', value.strip())
    if not m:
        raise argparse.ArgumentTypeError(
            f'--on-target のフォーマットが不正です: {value!r}\n'
            '正しい形式: CHR:START-END  例) chr16:10000000-10002000'
        )
    return m.group(1), int(m.group(2)), int(m.group(3))


def select_device(preference: str) -> torch.device:
    if preference == 'auto':
        if torch.cuda.is_available():
            return torch.device('cuda')
        if hasattr(torch.backends, 'mps') and torch.backends.mps.is_available():
            return torch.device('mps')
        return torch.device('cpu')
    return torch.device(preference)


# ─────────────────────────────────────────────────────────────────────────────
# モデル定義
# ─────────────────────────────────────────────────────────────────────────────
class CleavageAutoencoder(nn.Module):
    """
    切断シグナル検出用 Autoencoder。

    Encoder: input_dim → hidden[0] → hidden[1] → ... → latent_dim
    Decoder: latent_dim → ... → hidden[0] → input_dim
    各隠れ層: Linear → BatchNorm1d → ReLU → Dropout
    出力層: Sigmoid (全特徴が [0,1] 域)
    """

    def __init__(
        self,
        input_dim:   int,
        latent_dim:  int   = 16,
        hidden_dims: list  = None,
        dropout:     float = 0.2,
    ):
        super().__init__()
        self.input_dim  = input_dim
        self.latent_dim = latent_dim

        if hidden_dims is None:
            hidden_dims = [256, 128, 64]
        self.hidden_dims = list(hidden_dims)   # HDF5 保存・復元用に保持
        self.dropout     = dropout             # HDF5 保存・復元用に保持

        # ── Encoder ───────────────────────────────────────────────────────
        enc_layers = []
        prev = input_dim
        for h in hidden_dims:
            enc_layers += [
                nn.Linear(prev, h),
                nn.BatchNorm1d(h),
                nn.ReLU(),
                nn.Dropout(dropout),
            ]
            prev = h
        enc_layers.append(nn.Linear(prev, latent_dim))
        self.encoder = nn.Sequential(*enc_layers)

        # ── Decoder ───────────────────────────────────────────────────────
        dec_layers = []
        prev = latent_dim
        for h in reversed(hidden_dims):
            dec_layers += [
                nn.Linear(prev, h),
                nn.BatchNorm1d(h),
                nn.ReLU(),
                nn.Dropout(dropout),
            ]
            prev = h
        dec_layers += [
            nn.Linear(prev, input_dim),
            nn.Sigmoid(),
        ]
        self.decoder = nn.Sequential(*dec_layers)

    def forward(self, x: torch.Tensor):
        latent = self.encoder(x)
        recon  = self.decoder(latent)
        return recon, latent

    def encode(self, x: torch.Tensor) -> torch.Tensor:
        return self.encoder(x)


# ─────────────────────────────────────────────────────────────────────────────
# 損失関数
# ─────────────────────────────────────────────────────────────────────────────
class MixedReconLoss(nn.Module):
    """
    one-hot 配列部分 (seq_dims 次元) に BCE,
    スカラー部分 (残り 4 次元) に MSE を適用する混合損失。
    """

    def __init__(self, seq_dims: int = 400):
        super().__init__()
        self.seq_dims = seq_dims
        self.bce = nn.BCELoss()
        self.mse = nn.MSELoss()

    def forward(self, recon: torch.Tensor, target: torch.Tensor) -> torch.Tensor:
        bce_loss = self.bce(recon[:, :self.seq_dims],  target[:, :self.seq_dims])
        mse_loss = self.mse(recon[:, self.seq_dims:],  target[:, self.seq_dims:])
        return bce_loss + mse_loss

    def per_sample(self, recon: torch.Tensor, target: torch.Tensor) -> torch.Tensor:
        """サンプルごとの再構成誤差を返す (shape: N)。"""
        bce = nn.BCELoss(reduction='none')(
            recon[:, :self.seq_dims], target[:, :self.seq_dims]
        ).mean(dim=1)
        mse = nn.MSELoss(reduction='none')(
            recon[:, self.seq_dims:], target[:, self.seq_dims:]
        ).mean(dim=1)
        return bce + mse


# ─────────────────────────────────────────────────────────────────────────────
# HDF5 モデル保存・読み込み
# ─────────────────────────────────────────────────────────────────────────────
# ─────────────────────────────────────────────────────────────────────────────
# manifest.json (再現用メタデータ) 保存
# ─────────────────────────────────────────────────────────────────────────────
def _sha256(path, limit=None):
    import hashlib
    try:
        h = hashlib.sha256()
        with open(path, 'rb') as fh:
            while True:
                b = fh.read(1 << 20)
                if not b:
                    break
                h.update(b)
        return h.hexdigest()
    except Exception:
        return None

def write_manifest(output_dir, model_path, model, args, meta_df, do_train, input_dim):
    """学習/推論の再現に必要な情報を manifest.json に保存する。"""
    import json, datetime, platform
    try:
        torch_ver = torch.__version__
    except Exception:
        torch_ver = None
    # meta に由来 Run を示す列があれば集計 (source/run/sample/run_accession のいずれか)
    runs = None
    for col in ('run_accession', 'run', 'sample', 'source'):
        if col in meta_df.columns:
            try:
                runs = sorted(map(str, meta_df[col].dropna().unique().tolist()))
            except Exception:
                runs = None
            break
    manifest = {
        'created_at': datetime.datetime.now().astimezone().isoformat(),
        'model_path': os.path.abspath(model_path),
        'trained_here': bool(do_train),
        'n_samples': int(len(meta_df)),
        'architecture': {
            'input_dim': int(getattr(model, 'input_dim', input_dim)),
            'latent_dim': int(getattr(model, 'latent_dim', args.latent_dim)),
            'hidden_dims': list(getattr(model, 'hidden_dims', args.hidden_dims)),
            'dropout': float(getattr(model, 'dropout', args.dropout)),
            'seq_dims': int(args.seq_dims),
        },
        'hyperparameters': {
            'epochs': args.epochs, 'batch_size': args.batch_size, 'lr': args.lr,
            'weight_decay': args.weight_decay, 'dropout': args.dropout,
            'patience': args.patience, 'min_delta': args.min_delta,
            'on_target': args.on_target,
        },
        'inputs': {
            'features': os.path.abspath(args.features),
            'features_sha256': _sha256(args.features),
            'meta': os.path.abspath(args.meta),
            'meta_sha256': _sha256(args.meta),
        },
        'source_runs': runs,
        'environment': {
            'python': platform.python_version(),
            'torch': torch_ver,
            'platform': platform.platform(),
        },
    }
    def _json_default(o):
        # numpy 型を素の python 型へ(int64 等が JSON 化できない対策)
        if isinstance(o, np.integer):   return int(o)
        if isinstance(o, np.floating):  return float(o)
        if isinstance(o, np.bool_):     return bool(o)
        if isinstance(o, np.ndarray):   return o.tolist()
        return str(o)
    mpath = os.path.join(output_dir, 'manifest.json')
    with open(mpath, 'w') as fh:
        json.dump(manifest, fh, indent=2, ensure_ascii=False, default=_json_default)
    return mpath


def save_model_h5(model: CleavageAutoencoder, filepath: str):
    """PyTorch モデルの重みを HDF5 (.h5) で保存する。"""
    os.makedirs(os.path.dirname(filepath) or '.', exist_ok=True)
    with h5py.File(filepath, 'w') as f:
        # アーキテクチャ情報 (ロード時の完全復元に必要)
        f.attrs['input_dim']  = model.input_dim
        f.attrs['latent_dim'] = model.latent_dim
        f.attrs['hidden_dims'] = np.array(model.hidden_dims, dtype=np.int32)
        f.attrs['dropout']    = model.dropout if hasattr(model, 'dropout') else 0.2
        # 重み
        weights_grp = f.create_group('weights')
        for name, param in model.state_dict().items():
            data = param.cpu().numpy()
            # スカラー (0次元) テンソルは圧縮不可 (BatchNorm の num_batches_tracked 等)
            if data.ndim == 0:
                weights_grp.create_dataset(name, data=data)
            else:
                weights_grp.create_dataset(name, data=data, compression='gzip')


def load_model_h5(filepath: str) -> CleavageAutoencoder:
    """
    HDF5 (.h5) からモデルを完全復元する。
    アーキテクチャ情報 (input_dim / latent_dim / hidden_dims / dropout) は
    すべてファイルの attrs から読み込む。
    """
    with h5py.File(filepath, 'r') as f:
        input_dim  = int(f.attrs['input_dim'])
        latent_dim = int(f.attrs['latent_dim'])
        dropout    = float(f.attrs['dropout']) if 'dropout' in f.attrs else 0.2
        state_dict = {}
        def _collect(name, obj):
            if isinstance(obj, h5py.Dataset):
                arr = obj[()]
                state_dict[name] = torch.FloatTensor(arr) if arr.ndim > 0 \
                                   else torch.tensor(arr.item())
        f['weights'].visititems(_collect)
        # hidden_dims: 新形式はattrから、旧形式は重みから推定
        if 'hidden_dims' in f.attrs:
            hidden_dims = list(f.attrs['hidden_dims'].astype(int))
        else:
            hidden_dims = _infer_hidden_dims_from_state(
                state_dict, input_dim, latent_dim
            )

    model = CleavageAutoencoder(
        input_dim=input_dim,
        latent_dim=latent_dim,
        hidden_dims=hidden_dims,
        dropout=dropout,
    )
    model.load_state_dict(state_dict)
    return model


def _infer_hidden_dims_from_state(
    state_dict: dict, input_dim: int, latent_dim: int
) -> list:
    """旧形式ファイル用: state_dict の Linear 重みからアーキテクチャを推定する。"""
    dims = []
    for key in sorted(state_dict.keys()):
        if key.startswith('encoder.') and key.endswith('.weight'):
            out_features = state_dict[key].shape[0]
            if out_features != latent_dim:
                dims.append(out_features)
    return dims if dims else [256, 128, 64]


# ─────────────────────────────────────────────────────────────────────────────
# 学習
# ─────────────────────────────────────────────────────────────────────────────
def train(
    model:      CleavageAutoencoder,
    X_train:    torch.Tensor,
    criterion:  MixedReconLoss,
    args:       argparse.Namespace,
    device:     torch.device,
    logger:     logging.Logger,
) -> list:
    """
    モデルを学習し、エポックごとの損失リストを返す。
    Early stopping 付き。
    """
    model.to(device)
    # 小MLP+大データでは「バッチ毎のhost→device転送」と「loss.item()毎回同期」が律速。
    # 可能ならデータをデバイス常駐させ、DataLoaderを使わず大バッチで回す(MPS/CUDAで実効高速化)。
    resident = False
    X_dev = None
    if device.type != 'cpu':
        try:
            X_dev = X_train.to(device); resident = True
            logger.info(f'データをデバイス常駐: {tuple(X_dev.shape)} on {device}')
        except Exception as e:
            logger.warning(f'デバイス常駐に失敗({e}) → DataLoaderにフォールバック')
    if not resident:
        dataset    = TensorDataset(X_train)
        dataloader = DataLoader(dataset, batch_size=args.batch_size, shuffle=True)
    N_train = X_train.shape[0]
    bs = args.batch_size

    optimizer = optim.AdamW(
        model.parameters(), lr=args.lr, weight_decay=args.weight_decay
    )
    scheduler = optim.lr_scheduler.CosineAnnealingLR(
        optimizer, T_max=args.epochs, eta_min=args.lr * 0.01
    )

    loss_history = []
    best_loss    = float('inf')
    patience_cnt = 0

    model.train()
    for epoch in range(1, args.epochs + 1):
        epoch_loss_t = torch.zeros((), device=device)  # デバイス上で加算→エポック末に1回だけ同期
        nb = 0
        if resident:
            perm = torch.randperm(N_train, device=device)
            for i in range(0, N_train, bs):
                batch = X_dev[perm[i:i + bs]]
                optimizer.zero_grad(set_to_none=True)
                recon, _ = model(batch)
                loss = criterion(recon, batch)
                loss.backward()
                optimizer.step()
                epoch_loss_t += loss.detach()
                nb += 1
        else:
            for (batch,) in dataloader:
                batch = batch.to(device)
                optimizer.zero_grad(set_to_none=True)
                recon, _ = model(batch)
                loss = criterion(recon, batch)
                loss.backward()
                optimizer.step()
                epoch_loss_t += loss.detach()
                nb += 1

        scheduler.step()
        avg_loss = (epoch_loss_t / max(1, nb)).item()  # 同期はここだけ
        loss_history.append({'epoch': epoch, 'loss': avg_loss})

        if epoch % 10 == 0 or epoch == 1:
            logger.info(
                f'Epoch [{epoch:>4}/{args.epochs}]  '
                f'loss={avg_loss:.6f}  lr={scheduler.get_last_lr()[0]:.2e}'
            )

        # Early stopping: min_delta 以上の改善がなければ停滞とみなす
        if avg_loss < best_loss - args.min_delta:
            best_loss    = avg_loss
            patience_cnt = 0
        else:
            patience_cnt += 1
            if patience_cnt >= args.patience:
                logger.info(
                    f'Early stopping at epoch {epoch} '
                    f'(patience={args.patience}, min_delta={args.min_delta})'
                )
                break

    model.eval()
    return loss_history


# ─────────────────────────────────────────────────────────────────────────────
# 推論
# ─────────────────────────────────────────────────────────────────────────────
@torch.no_grad()
def infer(
    model:     CleavageAutoencoder,
    X_all:     torch.Tensor,
    criterion: MixedReconLoss,
    device:    torch.device,
    batch_size: int = 512,
) -> tuple:
    """
    全サンプルの潜在ベクトルと再構成誤差を返す。

    Returns
    -------
    (latent_np: ndarray shape=(N, latent_dim),
     recon_err: ndarray shape=(N,))
    """
    model.to(device)
    model.eval()

    latents   = []
    recon_err = []

    dataset    = TensorDataset(X_all)
    dataloader = DataLoader(dataset, batch_size=batch_size, shuffle=False)

    for (batch,) in dataloader:
        batch = batch.to(device)
        recon, latent = model(batch)
        latents.append(latent.cpu())
        err = criterion.per_sample(recon.cpu(), batch.cpu())
        recon_err.append(err)

    latent_np = torch.cat(latents).numpy()     # (N, latent_dim)
    err_np    = torch.cat(recon_err).numpy()   # (N,)
    return latent_np, err_np


# ─────────────────────────────────────────────────────────────────────────────
# メイン処理
# ─────────────────────────────────────────────────────────────────────────────
def main():
    args   = parse_args()
    logger = setup_logger(args.verbose)
    device = select_device(args.device)

    os.makedirs(args.output, exist_ok=True)
    model_path = args.model or os.path.join(args.output, 'model.h5')

    logger.info('=' * 60)
    logger.info(f'features  : {args.features}')
    logger.info(f'meta      : {args.meta}')
    logger.info(f'output    : {args.output}')
    logger.info(f'model     : {model_path}')
    logger.info(f'on-target : {args.on_target or "(未指定 → 全サンプル学習)"}')
    logger.info(f'device    : {device}')
    logger.info('=' * 60)

    # ── データ読み込み ─────────────────────────────────────────────────────
    logger.info('データ読み込み中...')
    X_stored = np.load(args.features).astype(np.float32)   # (N, 406)
    meta_df  = pd.read_csv(args.meta, sep='\t')

    assert len(X_stored) == len(meta_df), \
        f'行数不一致: features={len(X_stored)}, meta={len(meta_df)}'

    N = len(X_stored)
    logger.info(f'サンプル数={N:,}  格納次元={X_stored.shape[1]}')

    # 格納形式 (406次元) → AE入力形式 (428次元) に変換
    #   chrom_number → 23次元 one-hot
    #   raw_position → position / chrom_length (0-1)
    logger.info('入力ベクトル変換中 (chrom one-hot展開 / position正規化)...')
    X_all     = stored_to_ae_input(X_stored, meta_df)
    input_dim = X_all.shape[1]
    logger.info(f'AE入力次元={input_dim}  (期待値={AE_INPUT_DIM})')

    tensor_all = torch.FloatTensor(X_all)
    criterion  = MixedReconLoss(seq_dims=args.seq_dims)

    # ── モデル決定 ─────────────────────────────────────────────────────────
    do_train = True
    if os.path.exists(model_path) and not args.force_learn:
        logger.info(f'既存モデルを読み込みます: {model_path}')
        model    = load_model_h5(model_path)
        do_train = False
    else:
        if args.model and args.force_learn:
            logger.info('--force-learn 指定: 既存モデルを無視して再学習します')
        model = CleavageAutoencoder(
            input_dim=input_dim,
            latent_dim=args.latent_dim,
            hidden_dims=args.hidden_dims,
            dropout=args.dropout,
        )
        logger.info(
            f'モデル作成: input={input_dim}  '
            f'hidden={args.hidden_dims}  latent={args.latent_dim}'
        )

    # ── 学習データのサブセット選択 ────────────────────────────────────────
    if do_train:
        ot_chrom, ot_start, ot_end = parse_on_target(args.on_target)
        idx_train = None

        if ot_chrom is not None:
            mask = (
                (meta_df['chrom'] == ot_chrom) &
                (meta_df['cut_pos_r1'] >= ot_start) &
                (meta_df['cut_pos_r1'] <= ot_end)
            )
            idx_train = mask[mask].index.tolist()
            if idx_train:
                logger.info(
                    f'on-target サブセット学習: {len(idx_train):,} サンプル '
                    f'({ot_chrom}:{ot_start}-{ot_end})'
                )
            else:
                logger.warning(
                    f'on-target 領域 ({ot_chrom}:{ot_start}-{ot_end}) に'
                    f'該当サンプルが 0 件でした。全サンプルで学習します。'
                )
                idx_train = None

        if idx_train is None:
            logger.info(f'全サンプルで学習します ({N:,} サンプル)')
            X_train = tensor_all
        else:
            X_train = tensor_all[idx_train]

        # ── 学習 ──────────────────────────────────────────────────────────
        logger.info(
            f'学習開始: epochs={args.epochs}  batch={args.batch_size}  '
            f'lr={args.lr}  latent={args.latent_dim}'
        )
        loss_history = train(model, X_train, criterion, args, device, logger)

        # 損失履歴の保存
        loss_df = pd.DataFrame(loss_history)
        loss_path = os.path.join(args.output, 'training_loss.csv')
        loss_df.to_csv(loss_path, index=False)
        logger.info(f'学習損失: {loss_path}')

        # モデル保存
        save_model_h5(model, model_path)
        logger.info(f'モデル保存: {model_path}')

    # ── manifest.json 保存 (再現用メタデータ) ────────────────────────────
    try:
        mpath = write_manifest(args.output, model_path, model, args, meta_df, do_train, input_dim)
        logger.info(f'manifest: {mpath}')
    except Exception as e:
        logger.warning(f'manifest 書き出しに失敗: {e}')

    # ── 推論 (全サンプル) ─────────────────────────────────────────────────
    logger.info('潜在空間の計算中...')
    latent_np, err_np = infer(model, tensor_all, criterion, device,
                              batch_size=args.batch_size * 4)

    # latent_dim < 3 の場合は 0 で埋めて 3 列確保
    n_latent_cols = min(3, latent_np.shape[1])
    latent_3d     = np.zeros((N, 3), dtype=np.float32)
    latent_3d[:, :n_latent_cols] = latent_np[:, :n_latent_cols]

    # ── 潜在空間座標 CSV ──────────────────────────────────────────────────
    latent_df = meta_df[['idx', 'read_id', 'chrom',
                          'cut_pos_r1', 'cut_pos_r2',
                          'gap_length', 'grna_mismatch',
                          'cas_flag', 'cas_mismatches']].copy()
    latent_df['latent_0'] = latent_3d[:, 0]
    latent_df['latent_1'] = latent_3d[:, 1]
    latent_df['latent_2'] = latent_3d[:, 2]

    latent_path = os.path.join(args.output, 'latent_coords.csv')
    latent_df.to_csv(latent_path, index=False)
    logger.info(f'潜在空間座標: {latent_path}')

    # ── 再構成誤差 CSV ────────────────────────────────────────────────────
    err_df = meta_df[['idx', 'read_id', 'chrom',
                       'cut_pos_r1', 'cut_pos_r2',
                       'gap_length', 'grna_mismatch',
                       'cas_flag', 'cas_mismatches']].copy()
    err_df['recon_error'] = err_np

    err_path = os.path.join(args.output, 'reconstruction_error.csv')
    err_df.to_csv(err_path, index=False)
    logger.info(f'再構成誤差: {err_path}')

    # ── サマリ ────────────────────────────────────────────────────────────
    logger.info('─' * 60)
    logger.info(f'サンプル数       : {N:,}')
    logger.info(f'再構成誤差 (mean): {err_np.mean():.6f}')
    logger.info(f'再構成誤差 (std) : {err_np.std():.6f}')
    logger.info(f'再構成誤差 (max) : {err_np.max():.6f}')
    logger.info('完了')


if __name__ == '__main__':
    main()
