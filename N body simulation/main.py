import numpy as np
#numpy typing is used to type case numpy arrays(will be used later)
import numpy.typing as npt
import matplotlib.pyplot as plt
import math as m
from constants import G
import warnings



def getAcceleration(pos,mass,softening=0.1):
    #This is a warning grayed out for now
    warnings.warn("Warning: getAcceleration gives a Nx3 matrix")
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
                a[i,0] += G * (dx * inverse_square) * mass[j, 0]#finding the acc along x
                a[i,1] += G * (dy * inverse_square) * mass[j, 0]#finding the acc along y
                a[i,2] += G * (dz * inverse_square) * mass[j, 0]#finding the acc along z
                # adding won't cause issue as all values are 0 initially
    return a

                

def getVAcceleration(pos,mass,softening=0.1): #Vectorized method 

    #r is stored as r=[x,y,z] and we need all X,Y,Z as a array
    x = pos[:,0:1] #the [:] means all rows of POS and as last index is exlusive we select col 1 which is x
    y = pos[:,1:2] #the [:] means all rows of POS and as last index is exlusive we select col 2 which is y
    z = pos[:,2:3] #the [:] means all rows of POS and as last index is exlusive we select col 3 which is z

    #now to find dx what we do is take transpose of x (x.T) so x becomes (N,1) to (1,N) and sub it to x (N,1)
    #Now numpy broadcasting repeats elements and make it (N,N) to both x.T and x subtracting gives us dx = [x1-x1, x2-x1,x3-x1] and each new row is[x1-x2,x2-x2,x3-x2]
    #this gives dx for all particles
    dx = x.T - x
    dy = y.T - y
    dz = z.T - z

	# now we need matrix that stores 1/r^3 for all particle pairwise particle separations 
    inv_r3 = (dx**2 + dy**2 + dz**2 + softening**2)**(-1.5) #Numpy gives us this functionality

    ax = G * (dx * inv_r3) @ mass #@ means dot product and doing dot product of mass with the factor leaves only mass along the x axis and mass is a matrix
    ay = G * (dy * inv_r3) @ mass
    az = G * (dz * inv_r3) @ mass
    # pack together the acceleration components hstack keeps elements side by side
    a = np.hstack((ax,ay,az))

    return a

#Time integration 
#The positions and velocities are updated using a leap-frog scheme (‘kick-drift-kick’). For each timestep Δt, each particle receives a half-step ‘kick’:
#followed by a full-step ‘drift’: (repeated)
#kick is the velocity (since we have the acceleration)
#drift is the position change
#using acceleration we will calculate these values and we need initial position and velo for these particles
#one full cycle is kick -> drift -> kick

class Simulation():
    def simulate(self, N = 100,t=0,tEnd=10,dt=0.01,softening=0.1):
        #random mass, pos and velocities
        # randn gives values spread around 0 (bell curve), so velocities point both ways.
        # rand would give only 0 to 1, so everything would drift the positive way.
        mass = np.random.rand(N,1)
        pos = np.random.randn(N,3)
        vel = np.random.randn(N,3)

        fig, ax = plt.subplots(figsize =(9,6) ,layout="tight")   #for the simulation subplot (in future energy curve)9 and 6 are in inches
  
        # calculate initial gravitational accelerations (using V one as it is fast)
        acc = getVAcceleration(pos,mass)

        # Nt = number of time steps of size dt needed to cover tEnd (rounded up) np is used just to find ceil here can be done with math
        Nt = int(np.ceil((tEnd - t) / dt))

        for i in range(Nt): #running the loop for number of steps in the simulation period
            vel += acc * dt/2 #first kick 
            pos += vel * dt #the full drift
            # Distance of each wall from the centre. The walls are at -L and +L on x, y and z.
            L = 2

            # np.abs drops the minus sign, so one test covers both walls on each axis.
            # The result is an (N, 3) array of True/False: True where that coordinate has crossed a wall.
            outside = np.abs(pos) > L

            # Pick only the velocity components marked True and reverse their direction.
            # For example, crossing an x wall flips vx, while vy and vz stay the same.
            vel[outside] *= -1

            # Limit every coordinate to the range -L to L, so crossed particles sit back on the wall.
            # pos[:] writes the values into the existing array instead of creating a new one.
            pos[:] = np.clip(pos, -L, L)
            acc = getVAcceleration( pos, mass,softening )
            vel += acc * dt/2 # second kick for full cycle with updated acceleration
            t += dt #updating the time
            ax.cla() #wipes old frame data

            # Length of each particle's velocity arrow: N speeds. work along row means axis 1
            speeds = np.linalg.norm(vel, axis=1)

            # Add all speeds and divide by N.
            avg_speed = speeds.mean()

            # Average down each column: [average vx, average vy, average vz].
            avg_vel = vel.mean(axis=0)

            # Size of each particle's acceleration arrow, then the average of those sizes.
            avg_acc = np.linalg.norm(acc, axis=1).mean()

            info = (
                f"Time: {t:.2f}\n"
                f"Avg speed: {avg_speed:.2f}\n"
                f"Avg velocity:\n"
                f"  x = {avg_vel[0]:.2f}\n"    # [0] is x
                f"  y = {avg_vel[1]:.2f}\n"    # [1] is y
                f"  z = {avg_vel[2]:.2f}\n"    # [2] is z
                f"Avg acceleration: {avg_acc:.2f}"
            )

            # 1.05 = just right of the plot, 1.0 = level with its top.
            # transAxes: measure from the plot box. va="top": text hangs downward.
            ax.text(1.05, 1.0, info, transform=ax.transAxes, va="top")

            ax.set_xlabel("X cordinate of particles")
            ax.set_ylabel("Y Cordinate of particles")
            ax.grid(True) #turns the grid on
            ax.scatter(pos[:, 0], pos[:, 1], s=10) #one dot per particle 0 for x 1 for y (axis) the phy is 3D but simulation is 2D
            ax.set(xlim=(-2, 2), ylim=(-2, 2), aspect="equal") 
            #xlim and ylim show only from -2 to 2 on each axis. aspect="equal" makes one unit the same length both ways, so the motion isn't stretched.
            plt.pause(0.01)
            # Show this frame for 0.01 s of real time (not related to dt, the physics time step).
        plt.show()
        #shows the plot

if __name__== "__main__":
    print("Function called in it's own script")
    sim = Simulation()
    sim.simulate()
