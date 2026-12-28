"""Independent small-matrix checks. Run with Python, NumPy and SciPy."""

import itertools
from math import atan, cos, pi, sin, sqrt

import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm


def reverse_pulse(time, angle):
    # Plant-major indexing, helper labels U, W, V.
    generator = np.zeros((6, 6))
    for first, second, phase in ((0, 4, time), (2, 3, time), (1, 5, angle)):
        generator[second, first] = phase
        generator[first, second] = -phase
    tensor = generator.reshape((2, 3, 2, 3))
    assert not np.trace(tensor, axis1=0, axis2=2).any()
    assert not np.trace(tensor, axis1=1, axis2=3).any()
    return expm(generator)


def jump_cost(time, angle, excited, up_rate, basis):
    unitary = reverse_pulse(time, angle)
    bad = unitary[:, 3:].T
    energy_up = np.array([[0., 0.], [1., 0.]])
    cost = 0.
    for jump, rate in ((energy_up, up_rate), (energy_up.T, 1 - up_rate)):
        rotation = np.kron(basis.T @ jump @ basis, np.eye(3))
        leakage = bad @ rotation @ unitary[:, :2]
        cost += rate * np.dot((leakage ** 2).sum(axis=0), [excited, 1 - excited])
    return cost


def check_pulses(up_rate):
    p = up_rate
    h = atan(sqrt(p))
    cut = atan(sqrt(p / 8))
    basis = np.array([[sqrt(1 - p), -sqrt(p)], [sqrt(p), sqrt(1 - p)]])
    identity = np.eye(2)
    switched = quad(
        lambda u: jump_cost(u, max(0, min(u, h-u)), p, p, identity),
        0, pi/2, points=[h/2, h]
    )[0]
    difference = quad(
        lambda u: (1-p) * (sin(u)**2 - p*cos(u)**2) * sin(min(u, h-u))**2,
        0, h, points=[h/2]
    )[0]
    proposed = quad(lambda u: jump_cost(u, 0, p, p, identity), 0, pi/2)[0]
    charged = quad(lambda u: jump_cost(u, 0, 1, p, identity), 0, pi/2)[0]
    free = quad(lambda u: jump_cost(u, 0, 1, p, basis if u <= cut else identity),
                0, pi/2, points=[cut])[0]
    upper = charged - p**2 / 2 * quad(lambda u: cos(u)**4, 0, cut)[0]
    np.testing.assert_allclose([proposed, charged, switched - proposed],
                               [pi*p*(4-p)/16, 3*pi*p/16, difference],
                               rtol=0, atol=5e-15)
    assert free < upper < charged < switched < proposed
    print(f"p={p:.3f} free={free:.12g} charged={charged:.12g} "
          f"switched={switched:.12g} proposed={proposed:.12g}")


def check_block():
    # Verify the single-site matrix unit errors, including pairs on different sites.
    errors = []
    for sign in (1, -1):
        triple = np.zeros(8)
        triple[0], triple[7] = 1 / sqrt(2), sign / sqrt(2)
        vector = np.kron(np.kron(triple, triple), triple)
        error_vectors = [vector]
        for site, source, target in itertools.product(range(9), range(2), range(2)):
            error = np.zeros_like(vector)
            shape = (2**site, 2, 2**(8-site))
            error.reshape(shape)[:, target, :] = vector.reshape(shape)[:, source, :]
            error_vectors.append(error)
        errors.append(np.asarray(error_vectors))
    plus, minus = errors
    np.testing.assert_allclose(plus @ plus.T, minus @ minus.T, atol=1e-15)
    np.testing.assert_allclose(plus @ minus.T, 0, atol=1e-15)
    print(f"9-site code checked {plus.shape[0]**2} matrix-unit pairs")


if __name__ == "__main__":
    check_block()
    for rate in (.01, .1, .25, .4, .499):
        check_pulses(rate)
