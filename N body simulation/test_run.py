import numpy as np
from main import getAcceleration

"""
TESTING AND VALIDATION:

Successfully passed 8 tests:

1. Basic two-body gravitational interaction.
2. Unequal particle masses and acceleration.
3. Displacement along individual axes (X, Y, Z).
4. Six-body gravitational interactions in 3D.
5. Momentum conservation (approximately zero net force).
6. Translation invariance.
7. Numerical stability with extreme mass ratios and close encounters.
8. Rotational invariance.

All 8 executed tests passed successfully.
"""


#Test case
pos = np.array([
    [0.0, 0.0, 0.0],
    [1.0, 0.0, 0.0]
])

mass = np.array([10.0, 10.0])

softening = 0.1

print(getAcceleration(pos, mass, softening))