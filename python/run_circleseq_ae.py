import argparse
import yaml
import os
import re
import numpy as np
import pandas as pd
import torch
import torch.nn as nn
import torch.optim as optim
from torch.utils.data import DataLoader, TensorDataset
from sklearn.preprocessing import MinMaxScaler
from sklearn.neighbors import KNeighborsClassifier

# ==========================================
# 1. データ前処理・ユーティリティ関数
# ==========================================
class SequencePreprocessor:
    def __init__(self, grna_seq):
        self.grna_seq = grna_seq.upper()
        self.grna_len = len(self.grna_seq)
        self.base_map = {'A': [1,0,0,0], 'C': [0,1,0,0], 'G': [0,0,1,0], 'T': [0,0,0,1], 'N': [0,0,0,0]}

    def _get_reverse_complement(self, seq):
        trans = str.maketrans('ACGTN', 'TGCAN')
        return seq.translate(trans)[::-1]

    def count_min_mismatches(self, r1_seq, r2_seq, gap_seq):
        """R2(RC) + Gap + R1 を再構築してスライディングウィンドウで最小ミスマッチを計算"""
        r2_rc = self._get_reverse_complement(r2_seq.upper())
        reconstructed = r2_rc + gap_seq.upper() + r1_seq.upper()
        
        if len(reconstructed) < self.grna_len:
            return self.grna_len
            
        rev_comp_seq = self._get_reverse_complement(reconstructed)
        min_miss = self.grna_len
        
        for i in range(len(reconstructed) - self.grna_len + 1):
            window_fwd = reconstructed[i : i + self.grna_len]
            window_rev = rev_comp_seq[i : i + self.grna_len]
            
            miss_fwd = sum(a != b for a, b in zip(window_fwd, self.grna_seq))
            miss_rev = sum(a != b for a, b in zip(window_rev, self.grna_seq))
            
            current_min = min(miss_fwd, miss_rev)
            if current_min < min_miss:
                min_miss = current_min
                if min_miss == 0:
                    return 0
        return min_miss

    def seq_to_onehot(self, seq, max_len=50):
        """配列を固定長(max_len)のOne-hotベクトルに変換。短い場合はN埋め"""
        seq = seq.upper()[:max_len].ljust(max_len, 'N')
        encoded = [self.base_map.get(b, [0,0,0,0]) for b in seq]
        return np.array(encoded).flatten()

def parse_region(region_str):
    """chr1:11111-22222 のような文字列をパース"""
    match = re.match(r'(chr[\w\d]+):(\d+)-(\d+)', region_str)
    if match:
        return match.group(1), int(match.group(2)), int(match.group(3))
    return None, 0, 0

def chrom_to_idx(chrom):
    """染色体名を0〜23のインデックスに変換 (chr1-22, chrX, chrY)"""
    chrom = str(chrom).replace('chr', '')
    if chrom == 'X': return 22
    if chrom == 'Y': return 23
    try:
        idx = int(chrom) - 1
        if 0 <= idx <= 21: return idx
    except ValueError:
        pass
    return 0 # 不明な場合は0にフォールバック

# ==========================================
# 2. モデル定義
# ==========================================
class OffTargetAutoencoder(nn.Module):
    def __init__(self, input_dim, latent_dim=2):
        super(OffTargetAutoencoder, self).__init__()
        self.encoder = nn.Sequential(
            nn.Linear(input_dim, 256),
            nn.ReLU(),
            nn.Linear(256, 64),
            nn.ReLU(),
            nn.Linear(64, latent_dim)
        )
        self.decoder = nn.Sequential(
            nn.Linear(latent_dim, 64),
            nn.ReLU(),
            nn.Linear(64, 256),
            nn.ReLU(),
            nn.Linear(256, input_dim),
            nn.Sigmoid()
        )

    def forward(self, x):
        latent = self.encoder(x)
        reconstructed = self.decoder(latent)
        return reconstructed, latent

# ==========================================
# 3. メイン処理パイプライン
# ==========================================
def main():
    parser = argparse.ArgumentParser(description="CIRCLE-seq Off-target Autoencoder")
    parser.add_argument('-i', '--input', required=True, help="Input CSV file")
    parser.add_argument('-o', '--output', required=True, help="Output directory")
    parser.add_argument('-c', '--config', required=True, help="Config YAML file")
    
    # CLIでのConfig上書き用引数
    parser.add_argument('--grna', help="Override gRNA sequence")
    parser.add_argument('--on_target', help="Override on-target region (e.g., chr1:1000-2000)")
    parser.add_argument('--min_gap', type=int, help="Override minimum gap length")
    parser.add_argument('--max_gap', type=int, help="Override maximum gap length")
    
    args = parser.parse_args()

    # 出力ディレクトリの作成
    os.makedirs(args.output, exist_ok=True)

    # Configの読み込みと上書き
    with open(args.config, 'r') as f:
        config = yaml.safe_load(f)
    
    if args.grna: config['gRNA'] = args.grna
    if args.on_target: config['on_target_region'] = args.on_target
    if args.min_gap is not None: config['gap_length_min'] = args.min_gap
    if args.max_gap is not None: config['gap_length_max'] = args.max_gap

    target_chr, target_start, target_end = parse_region(config['on_target_region'])
    preprocessor = SequencePreprocessor(grna_seq=config['gRNA'])

    print("Loading and filtering data...")
    df = pd.read_csv(args.input)
    df['Gap_Seq'] = df['Gap_Seq'].fillna('')
    
    # ギャップ長の計算とフィルタリング
    df['Gap_Length'] = abs(df['R1_Pos'] - df['R2_Pos'])
    df = df[(df['Gap_Length'] >= config['gap_length_min']) & 
            (df['Gap_Length'] <= config['gap_length_max'])].copy()
    
    # 真のon-targetかどうかのフラグ付け (Ground Truth for k-NN)
    df['is_true_on_target'] = ((df['Chrom'] == target_chr) & 
                               (df['R1_Pos'] >= target_start) & 
                               (df['R1_Pos'] <= target_end)).astype(int)

    print(f"Processing {len(df)} records...")
    
    # 特徴量ベクトルの構築
    X_r1 = np.array([preprocessor.seq_to_onehot(seq) for seq in df['R1_Seq']])
    X_r2 = np.array([preprocessor.seq_to_onehot(seq) for seq in df['R2_Seq']])
    
    mismatches = np.array([preprocessor.count_min_mismatches(r1, r2, gap) 
                           for r1, r2, gap in zip(df['R1_Seq'], df['R2_Seq'], df['Gap_Seq'])]).reshape(-1, 1)
    
    chrom_indices = df['Chrom'].apply(chrom_to_idx).values
    X_chrom = np.eye(24)[chrom_indices] # 24次元 (1-22, X, Y)
    
    # 正規化 (Min-Max)
    scaler = MinMaxScaler()
    X_gap = scaler.fit_transform(df[['Gap_Length']])
    X_mismatch = scaler.fit_transform(mismatches)
    X_gc = df[['GC_Percent']].values # すでに0.0~1.0を想定
    
    # 全結合 (200 + 200 + 24 + 1 + 1 + 1 = 427次元)
    X_combined = np.hstack([X_r1, X_r2, X_chrom, X_gap, X_mismatch, X_gc])
    input_dim = X_combined.shape[1]
    
    # PyTorchテンソルへの変換
    tensor_X = torch.FloatTensor(X_combined)
    dataset = TensorDataset(tensor_X)
    dataloader = DataLoader(dataset, batch_size=128, shuffle=True)

    print(f"Starting Autoencoder training (Input Dim: {input_dim})...")
    model = OffTargetAutoencoder(input_dim=input_dim, latent_dim=2)
    criterion = nn.MSELoss()
    optimizer = optim.Adam(model.parameters(), lr=0.001)
    
    epochs = 50
    model.train()
    for epoch in range(epochs):
        epoch_loss = 0
        for batch in dataloader:
            batch_x = batch[0]
            optimizer.zero_grad()
            reconstructed, _ = model(batch_x)
            loss = criterion(reconstructed, batch_x)
            loss.backward()
            optimizer.step()
            epoch_loss += loss.item()
        if (epoch + 1) % 10 == 0:
            print(f"Epoch [{epoch+1}/{epochs}], Loss: {epoch_loss/len(dataloader):.4f}")

    # モデルの保存
    torch.save(model.state_dict(), os.path.join(args.output, 'ae_model.pth'))

    print("Extracting latent representations and running k-NN...")
    model.eval()
    with torch.no_grad():
        _, latent_vectors = model(tensor_X)
    
    latent_np = latent_vectors.numpy()
    df['X'] = latent_np[:, 0]
    df['Y'] = latent_np[:, 1]

    # ==========================================
    # 4. k-NNによるOn/Off-targetの分類
    # ==========================================
    # k-NNの学習 (正解ラベル: is_true_on_target)
    knn = KNeighborsClassifier(n_neighbors=5)
    knn.fit(latent_np, df['is_true_on_target'])
    
    # 潜在空間の座標から予測
    df['knn_pred'] = knn.predict(latent_np)
    
    # Flagの判定ロジック
    # On-target (1): k-NNが1と予測し、実際の染色体位置もon-target
    # Off-target (-1): k-NNが1と予測したが、実際の染色体位置は異なる
    # その他 (0): k-NNが0と予測
    conditions = [
        (df['knn_pred'] == 1) & (df['is_true_on_target'] == 1),
        (df['knn_pred'] == 1) & (df['is_true_on_target'] == 0)
    ]
    choices = [1, -1]
    df['Flag'] = np.select(conditions, choices, default=0)

    # 結果の保存
    out_cols = ['ID', 'Chrom', 'R1_Pos', 'R2_Pos', 'X', 'Y', 'Flag']
    out_file = os.path.join(args.output, 'latent_results.csv')
    df[out_cols].to_csv(out_file, index=False)
    
    print(f"Done! Results saved to {out_file}")
"""
# 基本的な実行
python run_circle_seq_ae.py -i input_data.csv -o ./results -c config.yaml

# CLIで一部のパラメータを上書きして実行（例: gRNAと最大ギャップ長を変更）
python run_circle_seq_ae.py -i input_data.csv -o ./results -c config.yaml --grna "ATCGATCGATCGATCGATCG" --max_gap 150
"""
if __name__ == "__main__":
    main()