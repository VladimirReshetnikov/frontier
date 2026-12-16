"""Finite-regulator checks for the outgoing channel. Requires Python 3 and NumPy."""
from math import comb, log, sqrt

import numpy as np


def equal(actual, expected, tolerance=2e-13):
    np.testing.assert_allclose(actual, expected, rtol=0, atol=tolerance)


def emission_matrices(dimension, channels):
    """A channel entry contains its label, successor dimension and target p."""
    emissions = {}
    occupation = np.zeros(dimension)
    for label, target_dimension, probability in channels:
        rank = min(dimension, target_dimension)
        transfer = np.eye(target_dimension, dimension) * sqrt(dimension * probability / rank)
        emissions[label] = transfer
        occupation[:rank] += dimension * probability / rank
        equal(np.trace(transfer.T @ transfer) / dimension, probability)
    assert min(occupation) >= 0 and max(occupation) <= 1
    no_jump = np.roll(np.diag(np.sqrt(1 - occupation)), 1, axis=0)
    equal(sum(k.T @ k for k in emissions.values()) + no_jump.T @ no_jump,
          np.eye(dimension))
    survival_one_cycle = np.prod(1 - occupation)
    equal(np.linalg.matrix_power(no_jump, dimension),
          np.sqrt(survival_one_cycle) * np.eye(dimension))
    stride = max(min(dimension, target_dimension) for _, target_dimension, _ in channels)
    stride_shift = np.roll(np.diag(np.sqrt(1 - occupation)), stride, axis=0)
    block_length = (dimension + stride - 1) // stride
    no_hit_matrix = np.linalg.matrix_power(stride_shift, block_length)
    largest_empty_probability = np.linalg.svd(no_hit_matrix, compute_uv=False)[0]**2
    assert largest_empty_probability <= 1 - min(occupation[:stride]) + 1e-13
    return {0: no_jump, **emissions}, survival_one_cycle


def outgoing_amplitude_checks():
    # Labels 0, 1, 2 carry energy 0, 1, 2 respectively.
    dimensions = [1, 2, 3]
    shell1, c1 = emission_matrices(2, [(1, 1, .25)])
    shell2, c2 = emission_matrices(3, [(1, 2, .30), (2, 1, .08)])
    shells = [{0: np.ones((1, 1))}, shell1, shell2]
    # Same shell and emission matrix as shell1, but omit its cyclic shift.
    static_no_jump = np.diag([sqrt(.5), 1])
    dark = np.array([0., 1.])
    equal(shell1[1] @ dark, 0)
    equal(static_no_jump @ dark, dark)
    equal(static_no_jump.T @ static_no_jump + shell1[1].T @ shell1[1], np.eye(2))
    success_probability = 1 - max(c1, c2)
    blocks = 3
    largest_dimension = max(dimensions)
    eta = sum(comb(blocks, j) * success_probability**j * (1-success_probability)**(blocks-j)
              for j in range(2))
    paths = {(): (2, np.eye(3))}
    for _ in range(blocks * largest_dimension):
        paths = {
            path + (label,): (energy - label, transfer @ amplitude)
            for path, (energy, amplitude) in paths.items()
            for label, transfer in shells[energy].items()
        }
    for path, (energy, _) in paths.items():
        assert sum(path) + energy == 2
    success = np.concatenate([a for energy, a in paths.values() if energy == 0], axis=0)
    failure = np.concatenate([a for energy, a in paths.values() if energy > 0], axis=0)
    equal(success.T @ success + failure.T @ failure, np.eye(3))
    worst_failure = np.linalg.eigvalsh(failure.T @ failure)[-1]
    assert worst_failure <= eta + 1e-14
    left, singular, right = np.linalg.svd(success, full_matrices=False)
    decoder = sqrt(1 - eta) * (right.T / singular) @ left.T
    assert np.linalg.svd(decoder, compute_uv=False)[0] <= 1 + 1e-13
    equal(decoder @ success, sqrt(1 - eta) * np.eye(3))
    print(f"9-step worst-case excitation probability = {worst_failure:.9f}")
    print(f"uniform binomial upper bound = {eta:.9f}")
    print(f"exact heralded recovery probability guaranteed = {1 - eta:.9f}")


def reduced(vector, dimensions, keep):
    """Partial trace of the projector onto a normalized pure vector."""
    rest = [i for i in range(len(dimensions)) if i not in keep]
    tensor = vector.reshape(dimensions).transpose(tuple(keep) + tuple(rest))
    rows = int(np.prod([dimensions[i] for i in keep], dtype=int))
    matrix = tensor.reshape(rows, -1)
    return matrix @ matrix.conj().T


def entropy(density):
    eigenvalues = np.linalg.eigvalsh(density)
    nonzero = eigenvalues[eigenvalues > 1e-13]
    return -np.dot(nonzero, np.log(nonzero))


def three_share_checks():
    words = np.zeros((3, 3, 3, 3))
    for logical in range(3):
        for first in range(3):
            words[first, (first + logical) % 3, (first + 2*logical) % 3, logical] = 1/sqrt(3)
    encoder = words.reshape(27, 3)
    equal(encoder.T @ encoder, np.eye(3))
    pure = np.array([1j, -2, 2+1j]) / sqrt(10)
    encoded = encoder @ pure
    curve = [entropy(reduced(encoded, (3, 3, 3), tuple(range(cut)))) for cut in range(4)]
    equal(curve, [0, log(3), log(3), 0])
    for register in range(3):
        equal(reduced(encoded, (3, 3, 3), (register,)), np.eye(3)/3)
    decoded = np.zeros((3, 3, 3), dtype=complex)
    for x in range(3):
        for y in range(3):
            decoded[(y-x) % 3, (2*y-x) % 3, :] = encoded.reshape(3, 3, 3)[x, y, :]
    equal(decoded, pure[:, None, None] * np.eye(3)[None, :, :] / sqrt(3))
    print("three-share pure-state entropies:", np.round(curve, 9))
    for k in [2, 3]:
        bell = encoder[:, :k].T.reshape(k, 3, 3, 3)/sqrt(k)
        dims = bell.shape
        info = []
        for cut in range(4):
            radiation = tuple(range(1, cut+1))
            info.append(log(k) + entropy(reduced(bell, dims, radiation)) -
                        entropy(reduced(bell, dims, (0,) + radiation)))
        equal(info, [0, 0, 2*log(k), 2*log(k)])
        for share in range(1, 4):
            equal(reduced(bell, dims, (0, share)), np.eye(3*k)/(3*k))
        print(f"reference mutual information (k={k}):", np.round(info, 9))


if __name__ == "__main__":
    outgoing_amplitude_checks()
    three_share_checks()
    print("All radiation checks passed.")
