# fourier-phantom numerical notes

## 1. DFT

For length `N`:

```text
X[k] = sum_{n=0}^{N-1} x[n] exp(-2πi k n / N)
x[n] = (1/N) sum_{k=0}^{N-1} X[k] exp(+2πi k n / N)
```

`dft_naive` computes this directly with `O(N^2)` work and is used as a reference.

## 2. Radix-2 Cooley-Tukey

For power-of-two `N`:

1. Reorder input by bit-reversal permutation.
2. For `len = 2, 4, ..., N`, combine pairs of length `len/2` with twiddles
   `exp(±2πi j / len)`.
3. For the inverse, use the positive sign and scale the result by `1/N`.

The implementation computes twiddles with `cos`/`sin` and updates them recursively. This
is accurate for the tested sizes but accumulates floating-point error for very large
transforms.

## 3. Bluestein

For arbitrary `N`, choose `M = next_pow2(2N - 1)` and use the chirp identity:

```text
kn = (k^2 + n^2 - (k - n)^2) / 2
```

The transform becomes a convolution of:

```text
a[k] = x[k] * exp(∓ iπ k^2 / N)
b[k] = exp(± iπ k^2 / N)
```

with a final chirp multiplication. The convolution is performed with two forward FFTs and
one inverse FFT of length `M`. The inverse transform uses the opposite chirp sign and
scales by `1/N`.

Squaring is computed in `double` and reduced with `fmod` before angle conversion to avoid
integer overflow in the phase index.

## 4. Convolution

For sequences of lengths `L` and `R`:

```text
Y = IFFT(FFT(x padded to M) * FFT(h padded to M))
```

where `M` is the next power of two at least `L + R - 1`. The first `L + R - 1` real
samples are returned. `convolution_direct` computes the same sum in `O(LR)` and is used
for tests.

## 5. Real signals

`fft_real` copies real input into a complex buffer and runs the complex transform; the
returned spectrum is full length. `ifft_real` runs the inverse and returns real parts.
This is correct but not optimized; half-size packing is future work.

## 6. Signal generators

- impulse: `x[0] = 1`;
- sinusoid: `sin(2π f t)`;
- chirp: a frequency ramp derived from the base frequency;
- noise: deterministic xorshift values in `[-1, 1]`.

## 7. Accuracy policy

Tests compare FFT results to the naive DFT with an absolute tolerance of `1e-7` for
sizes up to 31, and compare convolution against direct summation with `1e-9` tolerance.
These bounds are documented; larger transforms should be re-evaluated with a per-size
error study.

## 8. Complexity

- Radix-2 FFT: `O(N log N)` time, `O(1)` extra memory (in-place).
- Bluestein: `O(M log M)` time and `O(M)` memory, `M = next_pow2(2N-1)`.
- FFT convolution: `O(M log M)`.
- Direct convolution: `O(LR)`.

## 9. Limitations

- No SIMD or threading.
- No precomputed twiddle tables.
- Real input is not packed.
- No mixed-radix support.
- Signal generators are educational, not calibrated test equipment.
