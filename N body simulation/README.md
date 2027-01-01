# N-body Simulation

A Python simulation of particles moving under each other's gravity. I am building it myself to learn physics simulation.

## Status
simulation 1.0 is complete with- 
 1.A graph showing the live simulations
 2.Parameters such as avg speed, velocity, simulation runtime, avg acceleration

## Requirements
- Python 3
- NumPy
- Matplotlib

## How to run
To run the simulation with pre-defined values
```bash
pip install numpy matplotlib
python main.py
```

To test the simulation
```bash
python test_run.py
```

## How it works
The 2 functions are there in the code which are
 1. getAcceleration() : returns acceleration of given parameters using basic python (slow and added because I was learning)
 2. getVAcceleration() : used in the simulation and added because it uses python's vectorization capabilities and is faster

Note: Both function needs velocity, mass, softening as parameters (Vel and mass are numpy array or N x 3 and N x 1 type)

There is a simulation class and each simulation object has a simulate function that simulates the environment. 

## Future Updates
Planning on adding more subplots and energy calculations as the original and a 3D simulations of it with x,y,z (Might be in a new repository)

## Image
![N-body simulation](images/simulation.png)

## Reference
[Create Your Own N-body Simulation (With Python)](https://medium.com/@philip.mocz/create-your-own-n-body-simulation-with-python-f417234885e9) by Philip Mocz
