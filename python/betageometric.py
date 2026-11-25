import numpy as np
from numba import jit, prange
from typing import Tuple
import types

# ---------------------------------------------------------
# 1. Hidden implementation (Numba-optimized)
# ---------------------------------------------------------
@jit(nopython=True, parallel=True, nogil=True)
def _generate_null_distribution_numba(
    alpha_L: float, 
    beta_L: float, 
    alpha_R: float, 
    beta_R: float, 
    n_samples: int
) -> np.ndarray:
    """
    Generates the null distribution of the statistic |L*R' - L'*R| using 
    Beta-Geometric sampling. Optimized with Numba for parallel execution.

    Args:
        alpha_L (float): Alpha parameter for the Beta posterior of distribution L.
        beta_L (float): Beta parameter for the Beta posterior of distribution L.
        alpha_R (float): Alpha parameter for the Beta posterior of distribution R.
        beta_R (float): Beta parameter for the Beta posterior of distribution R.
        n_samples (int): The total number of simulations to perform.

    Returns:
        np.ndarray: An array of simulated test statistics (absolute differences), type int64.
    """
    null_stats = np.zeros(n_samples, dtype=np.int64)
    
    # Parallel loop: generate samples independently
    for i in prange(n_samples):
        # 1. Sample probability parameter 'p' from Beta posterior (Parameter Uncertainty)
        # Note: We perform scalar sampling inside the loop to avoid creating large arrays,
        # which fixes Numba typing errors and improves cache efficiency.
        p_L = np.random.beta(alpha_L, beta_L)
        p_R = np.random.beta(alpha_R, beta_R)
        
        # Safety clipping to avoid p=0.0 or p=1.0 due to floating point errors,
        # which would cause issues in geometric distribution sampling.
        p_L = max(1e-10, min(p_L, 1.0 - 1e-10))
        p_R = max(1e-10, min(p_R, 1.0 - 1e-10))

        # 2. Sample counts from Geometric distribution (Data Uncertainty)
        # np.random.geometric returns values in {1, 2, ...}.
        # We subtract 1 to model the number of failures {0, 1, ...} (Shifted Geometric).
        sim_Li = np.random.geometric(p_L) - 1
        sim_Lj = np.random.geometric(p_L) - 1
        sim_Ri = np.random.geometric(p_R) - 1
        sim_Rj = np.random.geometric(p_R) - 1
        
        # 3. Calculate the test statistic: | L_i * R_j - L_j * R_i |
        # This represents the determinant of the 2x2 contingency table.
        val = sim_Li * sim_Rj - sim_Lj * sim_Ri
        null_stats[i] = abs(val)
        
    return null_stats

# ---------------------------------------------------------
# 2. Public Class
# ---------------------------------------------------------
class BetaGeometricPValueCalculator:
    """
    Calculates P-values for difference in proportions between two distributions (L and R),
    assuming a Beta-Geometric model to account for overdispersion.
    
    This serves as a robust alternative to the Fisher's Exact Test (Hypergeometric),
    incorporating global distribution parameters to control for background noise.
    """

    def __init__(
        self, 
        full_L: np.ndarray, 
        full_R: np.ndarray, 
        n_simulations: int = 100_000_000
    ) -> None:
        """
        Initializes the calculator by estimating global parameters and generating
        the empirical null distribution.

        Args:
            full_L (np.ndarray): The full array of count data for distribution L.
            full_R (np.ndarray): The full array of count data for distribution R.
            n_simulations (int, optional): Number of Monte Carlo simulations for the null distribution. 
                                           Defaults to 100,000,000.
        """
        self.n_simulations = int(n_simulations)
        
        # 1. Estimate posterior parameters from the full datasets
        self.alpha_L, self.beta_L = self._get_posterior_params(full_L)
        self.alpha_R, self.beta_R = self._get_posterior_params(full_R)
        
        # 2. Generate the null distribution using Numba (Computationally intensive step)
        # We use the hidden function _generate_null_distribution_numba
        raw_null_stats = _generate_null_distribution_numba(
            self.alpha_L, self.beta_L, self.alpha_R, self.beta_R, 
            self.n_simulations
        )
        
        # 3. Sort the distribution for fast binary search (O(log N) queries)
        raw_null_stats.sort()
        self.sorted_null_stats = raw_null_stats
        
        # Cache the maximum statistic to quickly handle extreme outliers
        self.max_stat = self.sorted_null_stats[-1]

    def __get_params(self):
        return types.SimpleNamespace(dict(alpha_L=self.alpha_L, beta_L=self.beta_L, alpha_R=self.alpha_R, beta_R=self.beta_R))
    parameters = property(__get_params, doc='Fitting parameters')

    def _get_posterior_params(self, data: np.ndarray) -> Tuple[float, float]:
        """
        Calculates Beta posterior parameters (alpha, beta) assuming a Geometric likelihood
        and a non-informative prior (Beta(1, 1)).

        Args:
            data (np.ndarray): Input count data.

        Returns:
            Tuple[float, float]: The updated (alpha, beta) parameters.
        """
        n = len(data)
        sum_x = np.sum(data)
        
        # Posterior update rule for Geometric likelihood with Beta prior:
        # alpha_post = alpha_prior + n
        # beta_post = beta_prior + sum(x)
        # We use alpha_prior=1.0, beta_prior=1.0 (Uniform prior)
        alpha_post = 1.0 + float(n)
        beta_post = 1.0 + float(sum_x)
        
        return alpha_post, beta_post

    def query(self, Li: int, Ri: int, Lj: int, Rj: int) -> float:
        """
        Calculates the P-value for a specific pair of indices (i, j) by comparing
        the observed cross-product difference against the pre-computed null distribution.

        Args:
            Li (int): Count in distribution L at position i.
            Ri (int): Count in distribution R at position i.
            Lj (int): Count in distribution L at position j.
            Rj (int): Count in distribution R at position j.

        Returns:
            float: The estimated two-sided P-value.
        """
        # Calculate the observed statistic (determinant magnitude)
        obs_stat = abs(Li * Rj - Lj * Ri)
        
        # Case 1: The observed statistic is larger than any simulated value.
        # We return the smallest possible P-value for the given resolution.
        if obs_stat > self.max_stat:
            return 1.0 / (self.n_simulations + 1)
        
        # Case 2: Standard query using binary search.
        # np.searchsorted finds the first index where `obs_stat` could be inserted 
        # while maintaining order. side='left' gives index of first element >= obs_stat.
        idx = np.searchsorted(self.sorted_null_stats, obs_stat, side='left')
        
        # P-value is the proportion of simulated stats >= observed stat.
        # count_extreme = Total - idx
        p_value = (self.n_simulations - idx) / self.n_simulations
        
        return p_value

# ---------------------------------------------------------
# Example Usage
# ---------------------------------------------------------
if __name__ == "__main__":
    # Generate dummy data representing genomic counts (long-tailed)
    np.random.seed(42)
    full_L_data = np.random.geometric(p=0.1, size=10000) - 1
    full_R_data = np.random.geometric(p=0.05, size=10000) - 1
    
    print("Initializing Calculator...")
    # Instantiate the class (this triggers the pre-computation)
    calculator = BetaGeometricPValueCalculator(
        full_L_data, 
        full_R_data, 
        n_simulations=100_000_000
    )
    
    # Test cases
    test_Li, test_Ri = 100, 5
    test_Lj, test_Rj = 5, 100
    
    print("Querying P-value...")
    p_val = calculator.query(test_Li, test_Ri, test_Lj, test_Rj)
    
    print(f"L_i={test_Li}, R_i={test_Ri}, L_j={test_Lj}, R_j={test_Rj}")
    print(f"P-value: {p_val:.8f}")