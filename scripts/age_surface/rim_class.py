"""Chance of each rim class (1-4) at crater time t and diameter D: ordered logit."""
import numpy as np
from scipy.special import expit


def pclass(p, t, D):
    a = np.array([p[0], p[0] + np.exp(p[1]), p[0] + np.exp(p[1]) + np.exp(p[2])]); z = p[3] * np.log(np.maximum(t, 1e-7) / .003) + p[4] * np.log(D / 30.)
    C = np.stack([np.zeros_like(z)] + [expit(z + q) for q in a] + [np.ones_like(z)]); return np.maximum(np.diff(C, axis=0), 1e-12)
