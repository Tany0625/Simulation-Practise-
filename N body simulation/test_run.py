import numpy as np
from main import getAcceleration

pos = np.array([
    [ 0.0,  0.0,  0.0],
    [ 2.0,  1.0,  0.0],
    [-1.0,  3.0,  2.0],
    [ 0.0, -2.0,  1.0],
    [ 3.0,  0.0, -2.0],
    [-2.0, -1.0,  3.0]
])

mass = np.array([
    10.0,
    20.0,
    5.0,
    15.0,
    25.0,
    8.0
])

softening = 0.1

print(getAcceleration(pos, mass, softening))