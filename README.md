# The Cholesky Factorization — The Triangle Inside MCMC, in q/KDB+

A companion to *MCMC Sampling with q/KDB+*. Derives the Cholesky factor by peeling, reads it as a chain of regressions, and puts it to work: Gibbs draws straight from a precision matrix, rank-one updates and downdates, robust adaptive Metropolis on a GARCH ridge, a 1,500-day volatility path in three scans, and the nearest valid matrix to a broken correlation matrix (Higham), with any entries you choose held fixed.

rohanshiloh@outlook.com

**Read it:** <https://rohanshiloh.github.io/cholesky/>

| File | What it is |
|---|---|
| `index.html` | The paper |
| `ch.q` | The library, `.ch`: `chol`, `fwd`, `bwd`, `solve`, `logdet`, `lpn`, `draw`, `up`, `ewma`, `ram`, `rwm`, `band`, `path`, `ar`, `pd`, `shr`, `jit`, `eig`, `clip`, `nearest`, `dist` |
| `labs.q` | Lab data on a fixed generator, `.lab` |
| `dump.q` | 34 tests, then timings |
| `mirror.py` | The same in NumPy; `python3 mirror.py` prints every number the labs quote |

## Run it

```
cd ~/Code/cholesky && q dump.q
python3 mirror.py
```

## Companions

- [Chapter One: Metropolis–Hastings](https://rohanshiloh.github.io/mcmc-metropolis-hastings/)
- [Chapter Two: Gibbs Sampling](https://rohanshiloh.github.io/mcmc-gibbs-sampling/)
- [Chapter Three: Gradients](https://rohanshiloh.github.io/mcmc-gradients/)
