# fourier-phantom

FFT, Bluestein arbitrary-size transforms, real-input transforms, and convolution in C11,
implemented from scratch with no FFT library.

## Why this exists

FFT libraries hide twiddle factors, bit reversal, and convolution setup. This project
keeps the implementation explicit:

- iterative radix-2 Cooley-Tukey complex FFT and inverse;
- naive DFT reference for validation;
- Bluestein chirp-z transform for non-power-of-two lengths;
- real-input transform and reconstruction;
- FFT convolution and direct convolution reference;
- deterministic signal generators.

## Design overview

```text
samples -> power-of-two FFT (radix-2)
        -> otherwise Bluestein chirp-z
        -> convolution: zero-pad, transform, multiply, inverse
        -> direct convolution for error comparison
```

The forward transform uses `exp(-2πi kn/N)`; the inverse uses the conjugate sign and scales
by `1/N`. Bluestein embeds the transform in a power-of-two convolution using chirp factors
evaluated with `fmod` for numerical safety.

Real-input transforms currently run a full complex FFT and return the full spectrum.
Half-size real packing is listed as future work.

## Build

Requirements: a C11 compiler, GNU make, libm.

```bash
make
make test
make bench
```

Analysis targets: `make asan`, `make ubsan`, `make valgrind`.

### Docker

```bash
docker build -t fourier-phantom .
docker run --rm fourier-phantom help
```

## Usage

```bash
# Compare FFT vs naive DFT at one size, including Bluestein for primes
bin/fourier-phantom check --n 31

# Compare FFT convolution with direct convolution
bin/fourier-phantom conv --n 1024 --m 128 --kind sinusoid

# Transform a signal and report the peak frequency bin
bin/fourier-phantom demo --n 1024 --kind sinusoid --freq 50 --rate 1024

# Time radix-2 sizes
bin/fourier-phantom bench
```

Example output is **illustrative** and was not produced by running the code:

```text
$ bin/fourier-phantom check --n 31
n=31 max_fft_error=3.42e-14 inverse_ok=1

$ bin/fourier-phantom conv --n 1024 --m 128
n=1024 m=128 output=1151 max_conv_error=8.11e-14

$ bin/fourier-phantom demo --n 1024 --kind sinusoid --freq 50 --rate 1024
n=1024 kind=1 peak_bin=50 peak_frequency=50.000 peak_magnitude=512.000000
```

## Tests

```bash
make test
```

Coverage includes:

- FFT against a naive DFT for powers of two and primes;
- inverse round-trips;
- Bluestein path for non-power-of-two sizes;
- FFT convolution against direct convolution;
- signal generation ranges and impulse behavior;
- invalid sizes and null arguments.

Tests were authored but not executed in the authoring environment; no pass claim is made.

## Benchmarks

```bash
make bench
```

The benchmark times radix-2 FFTs from 64 to 65,536 complex samples and prints median
wall-clock time and transforms per second as CSV. Results depend on hardware and compiler
flags; no numbers are checked in.

## Limitations

- Scalar `f64`; no AVX2/NEON, no multi-threading.
- Real FFT uses a full complex transform; no half-size packing yet.
- Bluestein twiddles use `cos`/`sin` and `fmod`; no precomputed twiddle cache.
- Convolution pads to the next power of two, which can double memory.
- No mixed-radix, split-radix, or Stockham autosort variants.
- Signal generators are simple educational waveforms.

## Future work

- Real-input half-size packing and reconstruction.
- Precomputed bit-reversal/twiddle tables.
- AVX2 complex FFT and convolution kernels.
- Mixed-radix and split-radix implementations.
- Numerical error study against a reference FFTW build.

## Project status

Initial implementation. Source, tests, benchmarks, documentation, and container files
were authored without building or executing the project. CI compiles and tests on push.
All example numbers are illustrative.

## License

MIT. See [LICENSE](LICENSE).
