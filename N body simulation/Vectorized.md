# How the acceleration calculation works

## Shapes

| Name | Shape | Meaning |
|---|---|---|
| `pos` | `(N, 3)` | one row per particle: x, y, z |
| `mass` | `(N, 1)` | one mass per particle |
| `x`, `y`, `z` | `(N, 1)` | single columns of `pos` |
| `dx`, `dy`, `dz`, `inv_r3` | `(N, N)` | one value per pair of particles |
| `ax`, `ay`, `az` | `(N, 1)` | one acceleration component per particle |
| `acc` | `(N, 3)` | one acceleration vector per particle |

`pos.shape[0]` is N (rows). `pos.shape[1]` is always 3 (columns).

## 1. Split the positions

```python
x = pos[:, 0:1]   # 0:1 keeps the shape (N, 1)
y = pos[:, 1:2]
z = pos[:, 2:3]
```

`pos[:, 0]` would give shape `(N,)`. Then `.T` does nothing and `dx` is all zeros.

## 2. Pairwise separations

```python
dx = x.T - x
dy = y.T - y
dz = z.T - z
```

A row `(1, N)` minus a column `(N, 1)` broadcasts to `(N, N)`.
`dx[i, j] = x[j] - x[i]`: the step from particle i to particle j.

For x = 1, 4, 9:

```
dx = [ 0   3   8]
     [-3   0   5]
     [-8  -5   0]
```

## 3. Inverse distance cubed

```python
inv_r3 = (dx**2 + dy**2 + dz**2 + softening**2) ** (-1.5)
```

`softening` is a small length that prevents division by zero and huge forces when particles get very close.

## 4. Acceleration

```python
ax = G * (dx * inv_r3) @ mass
ay = G * (dy * inv_r3) @ mass
az = G * (dz * inv_r3) @ mass
acc = np.hstack((ax, ay, az))
```

- `*` multiplies element by element.
- `@` multiplies each row by the mass column and adds up the results: `(N, N) @ (N, 1) → (N, 1)`.
- Row i is the particle being pulled. Column j is the particle pulling.
- The particle's own mass cancels: acceleration of i = G · m_j / r², summed over all other j.

With masses 2, 3, 4, G = 1 and no softening:

```
ax[0] = 0*2 + (1/9)*3 + (1/64)*4 = 0.396
```

## Analogy: speakers and listeners

Picture N people in a room, each one both speaking and listening.

- **Row i** is one listener.
- **Column j** is one speaker.
- **Mass j** is how loud speaker j's voice is. It is the same voice for every listener.
- **d[i, j]** is how much of that voice reaches listener i, which depends on the distance between them.
- **d[i, i] = 0**: in this model you don't hear yourself.

What a listener hears in total = each speaker's loudness × how much reaches that listener, all added up.

```
                 speaker 1   speaker 2   speaker 3
loudness            m1          m2          m3
listener 1    [     0          d12         d13   ]  -> add -> ax of p1
listener 2    [    d21          0          d23   ]  -> add -> ax of p2
listener 3    [    d31         d32          0    ]  -> add -> ax of p3
```

**One line to remember:** the row says who is pulled, the column says who is pulling, and the column picks the mass.

Where the analogy stops: gravity has direction, so pulls from opposite sides cancel. That is why `d` can be positive or negative, and why x, y and z are done separately.

## Check yourself

Work out `ax[1]` by hand, then compare it with what the code prints.

## Reference

[Create Your Own N-body Simulation (With Python)](https://medium.com/@philip.mocz/create-your-own-n-body-simulation-with-python-f417234885e9) by Philip Mocz