# When does the sign of the smallest eigenvalue survive a solve?

A Cholesky factorisation succeeds on a matrix whose least eigenvalue comes back as $-4.44\times10^{-16}$ from the symmetric eigensolver. Which result would you act on? In this instance the matrix is still strictly positive definite **after** rounding to binary64. On another positive definite input the factorisation fails and the eigensolver gets the sign right.

The same question occurs twice more here. Can a barrier step retain its direction once the normal equations lose rank? And if adding to the diagonal makes a voltage Jacobian easier to factor, what happens to the first indication of collapse?

**N0** marks identities and established methods. **N1** marks these rational constructions, finite witnesses and CPU observations. [Analysis](ANALYSIS.md) gives the derivations and the limits of the comparisons.

## One face of a linear programme

For two and three equalities, with twice as many variables, the exact normal condition number is $\mu^{-2}$ and the scaled augmented one lies between $2/\mu$ and $2/\mu+1$. Both formulations have the expected inertia all the way to any positive rational barrier parameter. The following powers are the first rank losses on the decreasing dyadic grid for the equal-slope example. Tilting the face gives the negative roots in the last column at the same powers.

| Storage | $\mu$ | Normal condition | Augmented lower bound | Tilted POTRF | Tilted EVD minimum |
|---|---:|---:|---:|---|---:|
| FP32 | $2^{-13}$ | 67,108,864 | 16,384 | fails | $-2^{-11}$ |
| FP64 | $2^{-27}$ | 18,014,398,509,481,984 | 268,435,456 | fails | $-2^{-26}$ |

Across 24 slopes, both sizes and three depths per precision, normal POTRF failed 144/144 and 134/144 times respectively. Pivoted LDLᵀ returned the exact inertia on **288/288** scaled systems with the primal and dual shifts, and also on all 288 without them. After six corrections to the unshifted equations the prescribed accuracy held on 144/144 and 100/144. At $\mu=2^{-43}$ only 4 of 48 FP64 steps met it.

A separate rational step takes the third dual slack from $1/16$ to $-5/48$ when $(\delta_p,\delta_d)=(1/2,2)$. Both systems are nonsingular.

## Where the decisions separate

Each row starts with 480 strictly positive definite rational inputs. POTRF below calls the lower-triangle routine directly. EVD requests eigenvectors. Failure and nonpositive include zero. The last two columns count strict disagreements **among inputs that remained SPD in storage**.

| Storage | Lost SPD in storage | POTRF fails | EVD nonpositive (negative) | Both reject | Pass / negative | Fail / positive |
|---|---:|---:|---:|---:|---:|---:|
| FP32 | 167 | 219 | 214 (139) | 158 | 33 | 36 |
| FP64 | 202 | 254 | 225 (135) | 180 | 9 | 34 |

Over the whole intended SPD panel, pass / negative, pass / zero and fail / positive occur **35, 21, 61** times in FP32 and **12, 33, 74** times in FP64. The high-level `cholesky(lower=True)` call differs from lower POTRF on 23 and 1 decisions. Its decisions coincide with upper POTRF here. The [record](summary.json) retains both measurements.

* Adding $32u\,\mathrm{tr}(M)I$ before storage recovered 219/219 and 254/254 failed factorisations.
* Of 261 usable FP32 factors, one solve met the forward error target immediately. FP64 residual refinement recovered 124 of the other 260. Failed factorisations supplied no factor to refine.
* LDLᵀ agreed with intended positivity on 314/480 and 322/480. It accepted 73/219 and 124/254 POTRF rejects, and 79/214 and 99/225 EVD rejects. It also accepted 21 and 54 matrices that had already lost strict positivity in storage.

## How far past the voltage fold?

The [IEEE 118-bus archive](https://www2.ee.washington.edu/research/pstca/pf118/pg_tca118bus.htm) supplies the branch endpoints and series reactances. The lossless network, two PQ loads and loading paths are synthetic. The exact fold is at unit loading. Beyond it there is no real power-flow solution in this experiment. We evaluate a rational Jacobian probe whose exact sign tests solvability, and separately follow both actual solution branches below the fold.

Each entry is **false stable / false collapse**, 120 chances for each error. The first three columns use the archived incidence and the last three use matched rewired graphs. FP16 denotes half storage followed by FP32 computation. Stability here means a positive test for the high-voltage solution, with no claim about dynamics or protection settings.

| Load probe | FP16 | FP32 | FP64 | Null FP16 | Null FP32 | Null FP64 |
|---|---:|---:|---:|---:|---:|---:|
| Raw POTRF | 28/22 | 19/34 | 25/34 | 20/16 | 18/27 | 12/34 |
| Raw EVD | 28/22 | 37/36 | 33/33 | 20/16 | 27/40 | 23/38 |
| Shifted POTRF | 72/0 | 57/8 | 62/9 | 69/0 | 60/2 | 50/4 |
| Shifted EVD | 72/0 | 54/24 | 59/23 | 69/0 | 42/23 | 52/14 |
| Scaled Schur POTRF | 7/4 | 19/42 | 3/52 | 10/11 | 11/29 | 19/23 |
| Scaled Schur EVD | 7/4 | 39/48 | 26/44 | 10/11 | 37/29 | 22/39 |
| Scaled KKT EVD | 7/4 | 21/25 | 31/20 | 10/11 | 36/29 | 20/26 |
| Scaled KKT LDLᵀ | 7/4 | 19/26 | 15/23 | 10/11 | 20/23 | 14/23 |

In FP64 the diagonal shift cut premature POTRF trips from 34 to 9 and increased missed collapses from 25 to 62. The furthest observed miss moved from $u$ to $4u$. This is a measured tradeoff on five distances, with 24 loading directions per distance.

## Replay

Run from this directory with Python 3.10 or later.

```sh
bash check.sh
```

The standard-library check verifies the manifest, rejects removable checks and reproduces [exact.json](exact.json) in isolated, optimised and warnings-as-errors modes. It reconstructs the stored witness matrices and checks the summary counts for consistency. The following separate CPU run needs NumPy and SciPy. The recorded run used 2.5.5 and 1.18.1 respectively.

```sh
CUDA_VISIBLE_DEVICES="" HF_HUB_OFFLINE=1 python3 -I -B audit.py > replay.json
cmp replay.json summary.json
```

The comparison is for the same numerical environment. Different libraries or instruction order can change signs at these margins. Hosted verification replays the rational calculations without installing either numerical package.
