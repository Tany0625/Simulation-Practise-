# How the acceleration calculation works (vectorized)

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

## Check yourself

Work out `ax[1]` by hand, then compare it with what the code prints.

## Reference

[Create Your Own N-body Simulation (With Python)](https://medium.com/@philip.mocz/create-your-own-n-body-simulation-with-python-f417234885e9) by Philip Mocz