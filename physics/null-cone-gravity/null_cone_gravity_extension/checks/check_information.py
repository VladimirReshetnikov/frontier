"""Numerical checks and a constructive shell isometry. Requires Python and NumPy."""
import math
from fractions import Fraction

import numpy as np


def shell_isometry(dimension, blocks, probabilities):
    """Construct a real isometry by successive two-dimensional rotations.

    In each rotation pick a row whose expectation of the current compressed
    projection equals the next requested diagonal entry.  Its orthogonal
    partner diagonalizes the compression on the remaining directions.
    """
    if dimension < 1 or any(m < 1 for m in blocks):
        raise ValueError("Only nonempty integer blocks are used by this example.")
    if len(blocks) != len(probabilities) or not np.isclose(sum(probabilities), 1):
        raise ValueError("Supply one probability per block, summing to one.")
    target = np.repeat(dimension * np.array(probabilities) / blocks, blocks)
    if np.min(target) < -1e-13 or np.max(target) > 1 + 1e-13:
        raise ValueError("The specified spectrum exceeds a block capacity.")
    size = len(target)
    eigenvalues = np.r_[np.ones(dimension), np.zeros(size - dimension)]
    basis = np.eye(size)
    rows = np.zeros((size, size))
    for row in np.argsort(-target, kind="stable"):
        value = target[row]
        same = np.flatnonzero(abs(eigenvalues - value) < 1e-12)
        if len(same):
            j = same[0]
            rows[row] = basis[j]
            basis = np.delete(basis, j, axis=0)
            eigenvalues = np.delete(eigenvalues, j)
            continue
        j = np.flatnonzero((eigenvalues[:-1] > value) &
                           (value > eigenvalues[1:]))[0]
        high, low = eigenvalues[j:j + 2]
        c = math.sqrt((value - low) / (high - low))
        s = math.sqrt((high - value) / (high - low))
        high_vec, low_vec = basis[j:j + 2].copy()
        rows[row] = c * high_vec + s * low_vec
        basis[j] = -s * high_vec + c * low_vec
        eigenvalues[j] = high + low - value
        basis = np.delete(basis, j + 1, axis=0)
        eigenvalues = np.delete(eigenvalues, j + 1)
    return rows[:, :dimension]


def test_capacity():
    probabilities = [0.46, 0.37, 0.17]
    blocks = [2, 3, 2]
    dimension = 4
    v = shell_isometry(dimension, blocks, probabilities)
    assert np.allclose(v.T @ v, np.eye(dimension))
    observed = np.add.reduceat(np.diag(v @ v.T), np.cumsum([0] + blocks[:-1]))
    assert np.allclose(observed / dimension, probabilities)
    print("Unequal shell weights from a constructed isometry:", observed / dimension)


def test_example():
    # Indices of the hidden factor are a,b,c,u,v. The emitted factor is n=0,1.
    v = np.zeros((2, 5, 4))
    v[1, 3, 0] = 1
    v[1, 4, 1] = math.sqrt(1 / 3)
    v[0, 0, 1] = math.sqrt(2 / 3)
    v[0, 1, 2] = v[0, 2, 3] = 1
    mat = v.reshape(10, 4)
    assert np.allclose(mat.T @ mat, np.eye(4))
    assert np.allclose(v[1].T @ v[1], np.diag([1, 1 / 3, 0, 0]))
    total_energy = (np.arange(2)[:, None] + np.array([10, 10, 10, 9, 9])[None, :])
    assert np.allclose((total_energy[:, :, None] - 10) * v, 0)
    projector = (mat @ mat.T).reshape(2, 5, 2, 5)
    pr = np.trace(projector, axis1=1, axis2=3)
    ph = np.trace(projector, axis1=0, axis2=2)
    mean_swap = (np.trace(pr @ pr) + np.trace(ph @ ph)) / (4 * 5)
    assert np.isclose(mean_swap, float(Fraction(28, 45)))
    # Moving the five hidden labels to energy-matched late labels replaces
    # (early,hidden) by (early,late), with a common memory vacuum.
    reference_pair = np.eye(4).reshape(16) / 2
    encoded_pair = np.kron(np.eye(4), mat) @ reference_pair
    decoded_pair = np.kron(np.eye(4), mat.T) @ encoded_pair
    assert np.isclose(abs(np.vdot(reference_pair, decoded_pair)) ** 2, 1)
    print("Two-step example: mean early purity 28/45; final Bell fidelity 1.")


def test_greybody():
    for z in (0.07, 0.4, 0.93):
        for transmission in (0.1, 0.5, 1):
            z_out = transmission * z / (1 - (1 - transmission) * z)
            assert np.isclose(z_out / (1 - z_out), transmission * z / (1 - z))
            for cutoff in (1, 2, 10):
                n = np.arange(cutoff + 1)
                weights = (1 - z_out) * z_out ** n / (1 - z_out ** (cutoff + 1))
                assert np.isclose(sum(weights), 1)
                assert np.all(weights <= z ** n + 1e-12)
    print("Transmitted occupancies, finite-bin normalization and capacity bound verified.")


if __name__ == "__main__":
    test_capacity()
    test_example()
    test_greybody()
