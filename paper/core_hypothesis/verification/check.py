"""Deterministic cross-check of the restricted model. No data or fitting."""
from math import pi
from fractions import Fraction

import numpy as np
from scipy.linalg import expm, block_diag


def pulse(first, second, area):
    generator = np.zeros((8, 8))
    generator[first, second] = generator[second, first] = area
    return expm(-1j * generator)


# Basis |d,f,target> in binary order, a/b/G=0 and s/o/E=1.
# Write 000 <-> 101, 010 <-> 111. Read 001 <-> 010, 101 <-> 110.
def write(w):
    return pulse(0, 5, w) @ pulse(2, 7, w)


def read(r):
    return pulse(1, 2, r) @ pulse(5, 6, r)


def check_exchange():
    # Each column specifies the input port of label 1 and of label 2.
    # Transform each label separately, keeping the two opposite-port rows.
    splitter = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
    opposite = [1, 2]
    amplitude = np.kron(splitter, splitter)[np.ix_(opposite, opposite)]
    effect = amplitude.T @ amplitude
    np.testing.assert_allclose(effect, (np.eye(2) - np.fliplr(np.eye(2))) / 2,
                               rtol=0, atol=1e-14)
    for z, expected in [(0.5, 0), (0, 0.5), (-0.5, 1), (0.5j, 0.5)]:
        rho = np.array([[0.5, z], [np.conj(z), 0.5]])
        np.testing.assert_allclose(np.trace(effect @ rho), expected,
                                   rtol=0, atol=1e-14)


def check():
    angles = [pi/2, pi/6]
    rates = [abs((read(t) @ write(t))[6, 0])**2 for t in angles]
    np.testing.assert_allclose(rates, [1, 1/16], atol=1e-14, rtol=0)
    assert Fraction(17, 32) - Fraction(5, 8)**2 == Fraction(9, 64)
    np.testing.assert_allclose(np.mean(rates), 17/32, atol=1e-14, rtol=0)
    # Coherent tag pair, two correlated alternatives. An entangled reference
    # is retained. Midpoint measures target X and controls read duration.
    eye = np.eye(2)
    plus, minus = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
    state = np.zeros(16, complex)
    state[[0, 9]] = [1, 1j]
    state /= np.sqrt(2)
    pair = np.kron(np.array([1, 1j])/np.sqrt(2), state)
    w = np.kron(block_diag(*map(write, angles)), eye)
    total, worst = 0., 0.
    for factor, ket in [(1., plus), (0.5, minus)]:
        branch = np.kron(np.eye(4), np.outer(ket, ket))
        k = np.kron(np.kron(eye, branch), eye)
        r = np.kron(block_diag(*(read(factor*t) for t in angles)), eye)
        pure = (r @ k @ w @ pair).reshape(2, 16)
        reduced = pure.T @ pure.conj()
        mixture = np.zeros_like(reduced)
        for t in angles:
            path = np.kron(read(factor*t) @ branch @ write(t), eye) @ state
            mixture += np.outer(path, path.conj()) / 2
        np.testing.assert_allclose(reduced, mixture, atol=1e-14, rtol=0)
        worst = max(worst, np.max(np.abs(reduced-mixture)))
        total += np.trace(reduced).real
    np.testing.assert_allclose(total, 1, atol=1e-14, rtol=0)
    print(f"Readout {np.mean(rates):.8f}, branch sum {total:.12f}, "
          f"max entry error {worst:.3g}")


if __name__ == "__main__":
    check()
    check_exchange()
