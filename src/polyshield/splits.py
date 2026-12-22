"""Ways of holding polymers back to test a model, from easiest to hardest.

random   any polymer can be held back, so close relatives often stay in training
rings    polymers with the same set of ring systems are held back together
family   every polymer carrying a family label is held back together
"""

import numpy as np
from sklearn.model_selection import KFold


def labels(polymer_class):
    """PolyInfo gives some polymers several families, separated by commas."""
    if not isinstance(polymer_class, str):
        return frozenset()
    return frozenset(part.strip() for part in polymer_class.split(",") if part.strip())


def random(n, folds, seed):
    for train, test in KFold(folds, shuffle=True, random_state=seed).split(np.zeros(n)):
        yield "", train, test


def rings(ring_sets, folds, seed):
    """Place each group in the emptiest fold, largest group first, so folds stay balanced."""
    names, group, size = np.unique(ring_sets, return_inverse=True, return_counts=True)
    order = np.lexsort((np.random.default_rng(seed).random(len(names)), -size))
    fold, filled = np.empty(len(names), int), np.zeros(folds)
    for g in order:
        fold[g] = filled.argmin()
        filled[fold[g]] += size[g]
    for k in range(folds):
        held = fold[group] == k
        yield "", np.flatnonzero(~held), np.flatnonzero(held)


def family(polymer_classes):
    """Hold back one family at a time. Polymers of unknown family are never used here."""
    tags = [labels(c) for c in polymer_classes]
    for name in sorted(set().union(*tags)):
        inside = np.array([name in t for t in tags])
        known = np.array([bool(t) for t in tags])
        yield name, np.flatnonzero(known & ~inside), np.flatnonzero(inside)


def clusters(similarity, threshold):
    """Group polymers linked by any chain of pairs at least `threshold` similar."""
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import connected_components
    return connected_components(csr_matrix(similarity >= threshold), directed=False)[1]


def halves(similarity, threshold, passes, seed=0):
    """Split polymers in two so that no pair across the split reaches `threshold`.

    Groups holding goal-meeting polymers are shared out first, so both halves get some.
    Returns True for the first half (steering) and False for the second (judge).
    """
    group = clusters(similarity, threshold)
    size, hits = np.bincount(group), np.bincount(group, weights=passes)
    order = np.lexsort((np.random.default_rng(seed).random(len(size)), -size, -hits))
    first, filled = np.empty(len(size), bool), np.zeros((2, 2))
    for g in order:
        side = int(filled[1, 0] < filled[0, 0]) if hits[g] else int(filled[1, 1] < filled[0, 1])
        first[g] = side == 0
        filled[side] += hits[g], size[g]
    return first[group]
