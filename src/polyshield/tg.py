"""Three kinds of model that predict a polymer's glass transition temperature in °C.

forest_v1   version 1's model type: a random forest on 17 descriptors of the repeat unit
boosting    gradient-boosted trees on the chain features
gaussian    a Gaussian process on the chain features, which also gives an error bar
"""

import numpy as np
import torch
from sklearn.ensemble import HistGradientBoostingRegressor, RandomForestRegressor

from . import config, features

CHAIN = len(features.CHAIN_NAMES)


def similarity(a, b):
    """Tanimoto similarity of count fingerprints (rows of features.table), from 0 to 1.

    Only the columns filled in for each row of `a` are compared, since the rest share nothing.
    """
    a = np.asarray(a, dtype=np.float32)[:, CHAIN:]
    b = np.asfortranarray(np.asarray(b, dtype=np.float32)[:, CHAIN:])
    total_a, total_b = a.sum(1), b.sum(1)
    out = np.empty((len(a), len(b)), dtype=np.float32)
    for i, row in enumerate(a):
        filled = np.flatnonzero(row)
        shared = np.zeros(len(b), dtype=np.float32)
        for column in filled:
            shared += np.minimum(b[:, column], row[column])
        out[i] = shared / (total_a[i] + total_b - shared)
    return out


class Trees:
    def __init__(self, kind, seed=0, threads=4):
        settings = config.load()["tg_model"][kind]
        if kind == "forest_v1":
            self.model = RandomForestRegressor(random_state=seed, n_jobs=threads, **settings)
        else:
            self.model = HistGradientBoostingRegressor(random_state=seed, **settings)

    def fit(self, x, y):
        self.model.fit(x, y)
        return self

    def predict(self, x):
        return self.model.predict(x)


class GaussianProcess:
    """Kernel = fingerprint similarity + smooth function of the chain values, plus noise.

    The four kernel settings are chosen by marginal likelihood on training rows only.
    Pass a ready-made similarity matrix to avoid computing it again.
    """

    def __init__(self, seed=0):
        self.seed = seed

    def _kernel(self, sim, gap, log):
        return log[0].exp() * sim + log[1].exp() * torch.exp(-gap / (2 * log[2].exp() ** 2))

    def _gap(self, a, b):
        return torch.cdist(self._scale(a), self._scale(b)) ** 2

    def _scale(self, x):
        return torch.as_tensor((np.asarray(x, dtype=np.float64)[:, :CHAIN] - self.mean) / self.sd)

    def _factor(self, sim, gap, log):
        k = self._kernel(sim, gap, log)
        return torch.linalg.cholesky(k + (log[3].exp() + 1e-6) * torch.eye(len(k), dtype=k.dtype))

    def fit(self, x, y, sim=None):
        y = np.asarray(y, dtype=np.float64)
        self.x, self.centre, self.spread = np.asarray(x), y.mean(), y.std()
        self.mean = self.x[:, :CHAIN].mean(0, dtype=np.float64)
        self.sd = self.x[:, :CHAIN].std(0, dtype=np.float64) + 1e-9
        target = torch.as_tensor((y - self.centre) / self.spread)
        sim = torch.as_tensor(similarity(x, x) if sim is None else sim, dtype=torch.float64)
        gap = self._gap(self.x, self.x)

        rows = config.load()["tg_model"]["gaussian_process_tuning_rows"]
        pick = np.random.default_rng(self.seed).permutation(len(y))[:rows]
        few = np.ix_(pick, pick)
        log = torch.tensor([0.0, -1.0, 1.0, -2.0], dtype=torch.float64, requires_grad=True)
        search = torch.optim.LBFGS([log], max_iter=60, line_search_fn="strong_wolfe")

        def loss():
            search.zero_grad()
            low = self._factor(sim[few], gap[few], log)
            half = torch.linalg.solve_triangular(low, target[pick][:, None], upper=False)
            value = 0.5 * (half ** 2).sum() + low.diagonal().log().sum()
            value.backward()
            return value

        search.step(loss)
        self.log = log.detach()
        self.low = self._factor(sim, gap, self.log)
        self.weights = torch.cholesky_solve(target[:, None], self.low)
        return self

    def predict(self, x, sim=None, spread=False):
        """Predicted Tg, and with spread=True the model's own standard deviation too."""
        sim = torch.as_tensor(similarity(x, self.x) if sim is None else sim, dtype=torch.float64)
        k = self._kernel(sim, self._gap(x, self.x), self.log)
        mean = (k @ self.weights)[:, 0].numpy() * self.spread + self.centre
        if not spread:
            return mean
        half = torch.linalg.solve_triangular(self.low, k.T, upper=False)
        prior = self.log[0].exp() + self.log[1].exp() + self.log[3].exp()
        return mean, (prior - (half ** 2).sum(0)).clamp_min(0).sqrt().numpy() * self.spread
