# Trahrhe-blitzcrank

Lightning Fast Inverted ranking Ehrhart polynomial calculator written in C

## Building

Requirements:

- `barvinok`, see [https://barvinok.sourceforge.io/](https://barvinok.sourceforge.io/)
- `maxima`, solver used to compute exact trahrhe expressions

```bash
mkdir build
cd build
cmake ..
cmake --build . -j
# to install
cmake --install . --prefix /your/install/path
```

## CLI usage

```bash
Usage: trahrhe --domain <domain> [options]
    -d, --domain <domain>         Specify the domain using isl format (see isl documentation) (required)
Options:
    -t, --tile <level>            Specify the number of dimension to tile
    -p, --print-results           Print the results in the standard output
    -g, --gen-header              Generate a C header file
    -o, --output <file>           Specify the output file for the header
    -n, --no-dichotomy            Do not use dichotomy search for inversed ranking computation
    -q, --quiet, --silent         Do not print anything
    -h, --help                    Display this help message
```

## Example

```bash
trahrhe -d "[NMAX] -> { [t1,t2,t3] : 0 <= t1 <= NMAX-1 and 0 <= t2 <= NMAX-1 and t1 <= t3 <= NMAX-1 and NMAX>=1}" -p

trahrhe -d"[N, M] -> { [i, j, k] : N >= 11 and M >= 101 and 0 <= i < N and i <= j < M and j < k < N }" -g -o header.h -p -t3

trahrhe -d "[NMAX] -> { [t1,t2,t3] : 0 <= t1 <= NMAX-1 and 0 <= t2 <= NMAX-1 and t1 <= t3 <= NMAX-1 and NMAX>=1}" -g -p -t3

trahrhe -d "{[x,y,z]: 0<=x<=2*1000-1 and floord(x+1,2)<=y<=floord(x+2*2600-2,2) and floord(x+1,2)<=z<=floord(x+2*2000-2,2)}" -g -p -t2

trahrhe -d "{[x,y,z]: 0<=x<=floord(3*1000+2600-3,2) and max(ceild(2*x,3),2*x-2*1000+1)<=y<=min(floord(2*x+2*2600-1,3),2*x+1) and ceild(2*x-y,2)<=z<=min(floord(2*x-y+2*2000-1,2),1000+2000-2)}" -g  -t2

trahrhe -d "[_PB_TSTEPS,_PB_N]->{[x,y]: 0<=x<=4*_PB_TSTEPS-2 and ceild(x+2,2)<=y<=floord(x+2*_PB_N-4,2) and x%2=0}" -g -p

trahrhe -d "[NMAX] -> { [t1,t2,t3] : 0 <= t1 <= NMAX-1 and 0 <= t2 <= NMAX-1 and t1 <= t3 <= NMAX-1 and NMAX>=1}" -g -p -t2 -n

# syr2k example
trahrhe -d "[_PB_N, _PB_M] -> { [t1, t2] : _PB_M > 0 and t1 < _PB_N and 0 <= t2 <= t1 }" -g -t2 -n

trahrhe -d "[N]->{[i,j,k]: 0<=i<N and 0<=j<=i and 0<=k<=j}" -g -t3 -n

# phd perf study
trahrhe -d "[N, M] -> { [i, j] : 0 <= i < N and 0 <= j < M }" -t1

trahrhe -d "[N, M] -> { [i, j, k] : 0 <= i < N and 0 <= j <= i and 0 <= k <= M }" -g -t3 -n

trahrhe -d "[_PB_TSTEPS, _PB_N] -> { [t0, t1, t2, t3] : 0 < t0 <= _PB_TSTEPS and 2 + 2t0 <= t1 < _PB_N + 2t0 and 2 + 2t0 <= t2 < _PB_N + 2t0 and 2 + 2t0 <= t3 < _PB_N + 2t0 }"


```

## CMake options

- `-DBARVINOK_PATH=<path>`: Path to the barvinok installation (default: `None`, i.e., use system installation)
- `-DISL_INSTALL_PATH=<path>`: Path to the isl installation (default: `None`, i.e., use system installation)

## Run tests

Use the following command to run the tests:

```bash
ctest --output-on-failure
```

## API documentation

// *TODO*

## Contributors

- Philippe Clauss
- Marceau Noury
- Clément Rossetti
