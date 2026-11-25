import numpy as np
import re
from Bio import Align
from Bio.Seq import Seq

class GRNAAligner:
    def __init__(self, query_seq, pam_pattern=r"(?=[ATGC]GG)", 
                 match=2.0, mismatch=-1.0, gap_open=-2.5, gap_extend=-1.0):
        """
        query_seq: gRNAの配列 (str)
        pam_pattern: PAMの正規表現 (例: NGG)
        """
        self.query = query_seq.upper()
        self.query_rc = str(Seq(self.query).reverse_complement())
        self.pam_regex = re.compile(pam_pattern)
        
        # Alignerの設定 (C言語実装により高速)
        self.aligner = Align.PairwiseAligner()
        self.aligner.mode = 'local'
        self.aligner.match_score = match
        self.aligner.mismatch_score = mismatch
        self.aligner.open_gap_score = gap_open
        self.aligner.extend_gap_score = gap_extend
        
        # 正規化パラメータ（calibrate_expectationで更新）
        self.s_max = self.aligner.score(self.query, self.query)
        self.s_exp = 0.0

    def calibrate_expectation(self, target_len=1000, iterations=200):
        """
        ランダムな1kb配列から得られるスコアの期待値を計算し、スケーリングの基準とする。
        """
        scores = []
        q_len = len(self.query)
        # クエリのGC含量に基づいてランダム配列を生成（より正確な期待値のため）
        gc_content = (self.query.count('G') + self.query.count('C')) / q_len
        bases = ['G', 'C', 'A', 'T']
        weights = [gc_content/2, gc_content/2, (1-gc_content)/2, (1-gc_content)/2]
        
        for _ in range(iterations):
            random_target = "".join(np.random.choice(bases, size=target_len, p=weights))
            # 正鎖・逆鎖両方の最大値を取る
            s_fwd = self.aligner.score(random_target, self.query)
            s_rev = self.aligner.score(random_target, self.query_rc)
            scores.append(max(s_fwd, s_rev))
        
        self.s_exp = np.mean(scores)
        return self.s_exp

    def calculate_score(self, target_seq, use_pam=False):
        """
        target_seq: 1kb程度のターゲット配列
        use_pam: PAM(NGG)周辺のみを精査するかどうか
        戻り値: 0.0(ランダム期待値以下) ～ 1.0(完全一致)
        """
        target_seq = target_seq.upper()
        
        if use_pam:
            # 正鎖・逆鎖それぞれのクエリに対してPAMマッチ箇所を探索
            best_raw = self._pam_constrained_score(target_seq)
        else:
            # 配列全体に対して正負両鎖のアライメントを実行
            s_fwd = self.aligner.score(target_seq, self.query)
            s_rev = self.aligner.score(target_seq, self.query_rc)
            best_raw = max(s_fwd, s_rev)
            
        # スケーリング算出
        if best_raw <= self.s_exp:
            return 0.0
        normalized = (best_raw - self.s_exp) / (self.s_max - self.s_exp)
        return float(min(1.0, normalized))

    def _pam_constrained_score(self, target_seq):
        """PAM(NGG)の近傍のみを計算する内部関数"""
        best = -float('inf')
        q_len = len(self.query)
        
        # 正規表現による高速PAM検索 (Forward)
        for m in self.pam_regex.finditer(target_seq):
            # PAMの直前領域を切り出し
            segment = target_seq[max(0, m.start() - q_len - 3) : m.start()]
            if segment:
                best = max(best, self.aligner.score(segment, self.query))
        
        # 逆相補鎖側も同様にチェック (ターゲットの逆相補鎖でPAMを探すのと同義)
        # 簡易化のため、ターゲットの各PAM位置に対してquery_rcを当てる
        for m in self.pam_regex.finditer(target_seq):
            # PAMの直後領域（逆鎖でのgRNA結合部位）を切り出し
            segment = target_seq[m.end() : m.end() + q_len + 3]
            if segment:
                best = max(best, self.aligner.score(segment, self.query_rc))
                
        return best if best != -float('inf') else 0.0

def get_scorer(query_seq, target_len=1000):
    """
    利便性のためのファクトリ関数。
    インスタンス化とキャリブレーションを済ませた状態で返す。
    """
    scorer = GRNAAligner(query_seq)
    scorer.calibrate_expectation(target_len=target_len)
    return scorer