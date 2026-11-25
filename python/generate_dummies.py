import argparse
import random
import numpy as np
import pandas as pd
import yaml
import re

# ==========================================
# ユーティリティ関数
# ==========================================
def parse_region(region_str):
    """chr1:11111-22222 のような文字列をパース"""
    match = re.match(r'(chr[\w\d]+):(\d+)-(\d+)', region_str)
    if match:
        return match.group(1), int(match.group(2)), int(match.group(3))
    return "chr1", 10000, 20000 # デフォルトフォールバック

def get_reverse_complement(seq):
    """DNA配列の相補鎖を取得"""
    trans = str.maketrans('ACGTN', 'TGCAN')
    return seq.translate(trans)[::-1]

def generate_random_dna(length):
    """ランダムなDNA配列を生成"""
    return ''.join(random.choices('ACGT', k=length))

def calculate_gc_percent(seq):
    """GC含有率を計算"""
    if not seq:
        return 0.5
    return (seq.count('G') + seq.count('C')) / len(seq)

def mutate_sequence(seq, num_mutations):
    """配列に指定された数のミスマッチを導入"""
    seq_list = list(seq)
    indices = random.sample(range(len(seq)), min(num_mutations, len(seq)))
    bases = ['A', 'C', 'G', 'T']
    for idx in indices:
        current_base = seq_list[idx]
        new_base = random.choice([b for b in bases if b != current_base])
        seq_list[idx] = new_base
    return ''.join(seq_list)

# ==========================================
# メイン処理
# ==========================================
def main():
    parser = argparse.ArgumentParser(description="Generate dummy CIRCLE-seq dataset")
    parser.add_argument('-c', '--config', required=True, help="Config YAML file (Shared with AE script)")
    parser.add_argument('-o', '--output', type=str, default="dummy_circle_seq_data.csv", help="Output CSV file path")
    
    # データ量の制御
    parser.add_argument('--total', type=int, default=10000, help="Total number of reads to generate")
    parser.add_argument('--on_target_ratio', type=float, default=0.1, help="Proportion of on-target reads")
    parser.add_argument('--off_target_ratio', type=float, default=0.05, help="Proportion of off-target reads")
    
    # Configの上書き用引数
    parser.add_argument('--grna', type=str, help="Override gRNA sequence")
    parser.add_argument('--on_target', type=str, help="Override on-target region (e.g., chr1:1000-2000)")
    parser.add_argument('--gap_min', type=int, help="Override minimum gap length")
    parser.add_argument('--gap_max', type=int, help="Override maximum gap length")
    
    args = parser.parse_args()

    # ==========================================
    # Configの読み込みとパラメータ設定
    # ==========================================
    with open(args.config, 'r') as f:
        config = yaml.safe_load(f)
        
    # CLI引数での上書き
    if args.grna: config['gRNA'] = args.grna
    if args.on_target: config['on_target_region'] = args.on_target
    if args.gap_min is not None: config['gap_length_min'] = args.gap_min
    if args.gap_max is not None: config['gap_length_max'] = args.gap_max

    base_grna = config['gRNA'].upper()
    gap_min = config['gap_length_min']
    gap_max = config['gap_length_max']
    
    # On-target座標のパース
    target_chr, target_start, target_end = parse_region(config['on_target_region'])
    
    # On-target領域の「中心」を基準点とする
    on_target_base_pos = target_start + (target_end - target_start) // 2

    num_on_target = int(args.total * args.on_target_ratio)
    num_off_target = int(args.total * args.off_target_ratio)
    num_background = args.total - num_on_target - num_off_target

    # ==========================================
    # 基準となるターゲット配列の設計
    # ==========================================
    pam = "CGG" # NGG PAMの代表として
    target_seq = base_grna + pam
    
    # 仮想のゲノムコンテキスト (前後100bp)
    left_flank = generate_random_dna(100)
    right_flank = generate_random_dna(100)
    
    on_target_context = left_flank + target_seq + right_flank
    
    # Off-target 1 (2ミスマッチ)
    off1_grna = mutate_sequence(base_grna, 2)
    off1_context = generate_random_dna(100) + off1_grna + pam + generate_random_dna(100)
    off1_chrom = "chr2" if target_chr != "chr2" else "chr3"
    off1_base_pos = 20000
    
    # Off-target 2 (3ミスマッチ)
    off2_grna = mutate_sequence(base_grna, 3)
    off2_context = generate_random_dna(100) + off2_grna + pam + generate_random_dna(100)
    off2_chrom = "chr4" if target_chr != "chr4" else "chr5"
    off2_base_pos = 30000
    
    off_targets = [
        {"context": off1_context, "chrom": off1_chrom, "base_pos": off1_base_pos},
        {"context": off2_context, "chrom": off2_chrom, "base_pos": off2_base_pos}
    ]

    # 切断部位（PAMの3塩基上流を想定）
    cut_offset = len(left_flank) + len(base_grna) - 3 

    records = []
    record_id = 1

    # ==========================================
    # 1. On-target データの生成
    # ==========================================
    print(f"Generating {num_on_target} on-target reads at {target_chr}:{on_target_base_pos}...")
    for _ in range(num_on_target):
        gap_len = int(np.clip(np.random.normal(2, 1), gap_min, gap_max))
        jitter = int(np.random.normal(0, 2))
        
        r2_local_pos = cut_offset + jitter
        r1_local_pos = r2_local_pos + gap_len
        
        r1_len = random.randint(30, 70)
        r2_len = random.randint(30, 70)
        
        r1_seq = on_target_context[r1_local_pos : r1_local_pos + r1_len]
        r2_seq_fwd = on_target_context[max(0, r2_local_pos - r2_len) : r2_local_pos]
        r2_seq = get_reverse_complement(r2_seq_fwd)
        gap_seq = on_target_context[r2_local_pos : r1_local_pos]
        
        r2_pos_abs = on_target_base_pos + jitter # 座標をゲノム絶対値に
        r1_pos_abs = r2_pos_abs + gap_len
        
        gc_pct = calculate_gc_percent(on_target_context[max(0, r2_local_pos - 125) : min(len(on_target_context), r1_local_pos + 125)])

        records.append({
            "ID": f"READ_{record_id}", "Chrom": target_chr, 
            "R1_Pos": r1_pos_abs, "R2_Pos": r2_pos_abs,
            "R1_Seq": r1_seq, "R2_Seq": r2_seq, "Gap_Seq": gap_seq,
            "GC_Percent": gc_pct, "Ground_Truth": "On-target"
        })
        record_id += 1

    # ==========================================
    # 2. Off-target データの生成
    # ==========================================
    print(f"Generating {num_off_target} off-target reads...")
    for _ in range(num_off_target):
        off_tgt = random.choice(off_targets)
        gap_len = int(np.clip(np.random.normal(3, 2), gap_min, gap_max))
        jitter = int(np.random.normal(0, 3))
        
        r2_local_pos = cut_offset + jitter
        r1_local_pos = r2_local_pos + gap_len
        
        r1_len = random.randint(30, 70)
        r2_len = random.randint(30, 70)
        
        r1_seq = off_tgt["context"][r1_local_pos : r1_local_pos + r1_len]
        r2_seq_fwd = off_tgt["context"][max(0, r2_local_pos - r2_len) : r2_local_pos]
        r2_seq = get_reverse_complement(r2_seq_fwd)
        gap_seq = off_tgt["context"][r2_local_pos : r1_local_pos]
        
        r2_pos_abs = off_tgt["base_pos"] + jitter
        r1_pos_abs = r2_pos_abs + gap_len
        gc_pct = calculate_gc_percent(off_tgt["context"][max(0, r2_local_pos - 125) : min(len(off_tgt["context"]), r1_local_pos + 125)])

        records.append({
            "ID": f"READ_{record_id}", "Chrom": off_tgt["chrom"], 
            "R1_Pos": r1_pos_abs, "R2_Pos": r2_pos_abs,
            "R1_Seq": r1_seq, "R2_Seq": r2_seq, "Gap_Seq": gap_seq,
            "GC_Percent": gc_pct, "Ground_Truth": "Off-target"
        })
        record_id += 1

    # ==========================================
    # 3. Background データの生成
    # ==========================================
    print(f"Generating {num_background} background reads...")
    chromosomes = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
    for _ in range(num_background):
        chrom = random.choice(chromosomes)
        r2_pos_abs = random.randint(10000, 100000000)
        
        gap_len = random.randint(gap_min, gap_max)
        r1_pos_abs = r2_pos_abs + gap_len
        
        r1_len = random.randint(30, 70)
        r2_len = random.randint(30, 70)
        
        r1_seq = generate_random_dna(r1_len)
        r2_seq = generate_random_dna(r2_len)
        gap_seq = generate_random_dna(gap_len) if gap_len > 0 else ""
        
        gc_pct = random.uniform(0.3, 0.7)

        records.append({
            "ID": f"READ_{record_id}", "Chrom": chrom, 
            "R1_Pos": r1_pos_abs, "R2_Pos": r2_pos_abs,
            "R1_Seq": r1_seq, "R2_Seq": r2_seq, "Gap_Seq": gap_seq,
            "GC_Percent": gc_pct, "Ground_Truth": "Background"
        })
        record_id += 1

    # ==========================================
    # データフレーム化と出力
    # ==========================================
    df = pd.DataFrame(records)
    df = df.sample(frac=1).reset_index(drop=True) # シャッフル
    
    df.to_csv(args.output, index=False)
    print(f"\nSuccessfully generated {len(df)} records.")
    print(f"Output saved to: {args.output}")
    print("\n[Ground Truth Distribution]")
    print(df['Ground_Truth'].value_counts())

if __name__ == "__main__":
    main()