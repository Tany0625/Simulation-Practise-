# Run with: python test_run.py
# Note that this test run file is made using AI (limited to this file)
# Each "assert" stops the program with a message if the condition is False.
import numpy as np

from constants import G
from main import getAcceleration, getVAcceleration

# The expected numbers below are worked out for G = 1.
assert G == 1.0, "these tests expect G = 1 in constants.py"


def test_two_particles():
    # Masses 2 and 3, placed 2 units apart on the x axis.
    pos = np.array([[0.0, 0.0, 0.0], [2.0, 0.0, 0.0]])
    mass = np.array([[2.0], [3.0]])
    # a = G * other mass / distance^2, pointing towards the other particle.
    expected = np.array([[3 / 4, 0, 0], [-2 / 4, 0, 0]])
    # allclose means "equal, apart from tiny rounding differences".
    assert np.allclose(getVAcceleration(pos, mass, 1e-9), expected), "wrong two-body acceleration"


def test_loop_matches_vectorized():
    # A fixed seed gives the same random numbers on every run.
    rng = np.random.default_rng(1)
    pos = rng.standard_normal((20, 3))
    mass = rng.random((20, 1))
    slow = getAcceleration(pos, mass, 0.1)
    fast = getVAcceleration(pos, mass, 0.1)
    assert np.allclose(slow, fast), "loop and vectorized versions disagree"


def test_forces_cancel():
    rng = np.random.default_rng(2)
    pos = rng.standard_normal((50, 3))
    mass = rng.random((50, 1))
    acc = getVAcceleration(pos, mass, 0.1)
    # Newton's third law: all the forces (mass * acc) add up to zero.
    assert np.allclose(np.sum(mass * acc, axis=0), 0), "forces do not cancel"


def test_circular_orbit():
    # Two equal masses, 1 unit apart, with the speed needed for a circle.
    mass = np.array([[1.0], [1.0]])
    pos = np.array([[-0.5, 0.0, 0.0], [0.5, 0.0, 0.0]])
    v = np.sqrt(0.5)
    vel = np.array([[0.0, -v, 0.0], [0.0, v, 0.0]])
    start = pos.copy()

    period = 2 * np.pi * np.sqrt(0.5)   # time for one orbit, about 4.44
    steps = 4000
    dt = period / steps
    soft = 1e-9                         # practically no softening

    # Same kick-drift-kick as in main.py, without walls or plotting.
    acc = getVAcceleration(pos, mass, soft)
    for _ in range(steps):
        vel += acc * dt / 2
        pos += vel * dt
        acc = getVAcceleration(pos, mass, soft)
        vel += acc * dt / 2
        distance = np.linalg.norm(pos[1] - pos[0])
        assert abs(distance - 1) < 0.001, "orbit is not staying circular"

    # After one full orbit both particles should be back where they began.
    assert np.allclose(pos, start, atol=0.001), "did not return to the start"


if __name__ == "__main__":
    tests = [test_two_particles, test_loop_matches_vectorized,
             test_forces_cancel, test_circular_orbit]
    for test in tests:
        test()
        print("PASSED:", test.__name__)
