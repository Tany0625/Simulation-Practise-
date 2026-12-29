import numpy as np
#numpy typing is used to type case numpy arrays(will be used later)
import numpy.typing as npt
import matplotlib as plt
import math as m
from constants import G



def getAcceleration(pos,mass,softening):
    def __init__():
        #Will be used if needed
        ...
    
    """
    calculate the acceleration due to N body on a particle due to newton's law
    1. POS - Position of element ([x,y,z] 3 values (vector storing))
    2. mass - Nx1 vector of masses (as N row= N particles and 1 col mean 1 numeric value)
    3. G = Gravitational constant
    4. Softening is the length at which it will avoid making r(distance = infinity) as the objects get very close
    5. a is just what is return which is Nx3 matrix of acceleration(as acc along x,y,z)
    6. Note that |rj-ri| = rj-ri/ (dx^2 + dy^2 + dz^2)^1/2
    """
    N = pos.shape[0] # get number of rows
    a = np.zeros((N,3)) #setting inital acc = 0 for all particles

    for i in range(N): # i is fixing 1 element at a time
        for j in range(N): #j is taking all other elements at fixed i to calculate it's acceleration (not in medium)
            if i == j:  #if i==j same particle so skip
                continue
            else:
                dx = pos[j,0] - pos[i,0] #at 0 we have x cordinates so xj-xi is what we doing
                dy = pos[j,1] - pos[i,1] #at 1 we have y cordinates so yj-yi is what we doing
                dz = pos[j,2] - pos[i,2] #at 2 we have z cordinates so zj-zi is what we doing
                inverse_square = m.pow(dx**2 + dy**2 + dz**2 + softening**2, -1.5) #the added softness never makes denominator 0
                a[i,0] += G * (dx * inverse_square) * mass[j] #finding the acc along x
                a[i,1] += G * (dy * inverse_square) * mass[j] #finding the acc along y
                a[i,2] += G * (dz * inverse_square) * mass[j] #finding the acc along z
                # adding won't cause issue as all values are 0 initially
    return a

                



if __name__== "__main__":
    print("Function called in it's own script")
