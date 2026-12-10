"""Beta-binomial regression with a logit link (one shared overdispersion parameter).

Model: inclusion reads I_j ~ BetaBinomial(n_j, mu_j * s, (1 - mu_j) * s),
logit(mu_j) = X_j @ beta, s = exp(log_s). Larger s = less overdispersion.
"""
import numpy as np
from scipy.special import expit
from scipy.stats import betabinom
from statsmodels.base.model import GenericLikelihoodModel


class BetaBinomialReg(GenericLikelihoodModel):
    def __init__(self, k, n, exog, **kw):
        self.n_trials = np.asarray(n, float)
        super().__init__(k, exog, extra_params_names=["log_s"], **kw)

    def nloglikeobs(self, params):
        mu = np.clip(expit(self.exog @ params[:-1]), 1e-9, 1 - 1e-9)
        s = np.exp(params[-1])
        return -betabinom.logpmf(self.endog, self.n_trials, mu * s, (1 - mu) * s)

    def fit(self, start_params=None, **kw):
        if start_params is None:
            start_params = np.append(np.zeros(self.exog.shape[1]), np.log(10.0))
        return super().fit(start_params=start_params, method="bfgs", maxiter=5000, disp=0, **kw)


if __name__ == "__main__":
    # Self-check: recover known parameters from simulated data.
    rng = np.random.default_rng(1)
    m = 4000
    x = rng.integers(0, 2, m)
    X = np.column_stack([np.ones(m), x])
    beta, s = np.array([-1.0, 1.5]), 20.0
    mu = expit(X @ beta)
    n = rng.integers(10, 80, m)
    k = betabinom.rvs(n, mu * s, (1 - mu) * s, random_state=rng)
    r = BetaBinomialReg(k, n, X).fit()
    assert np.allclose(r.params[:2], beta, atol=0.1), r.params
    assert abs(np.exp(r.params[2]) - s) / s < 0.25, np.exp(r.params[2])
    print("self-check passed:", np.round(r.params, 3), "SE", np.round(r.bse, 3))
