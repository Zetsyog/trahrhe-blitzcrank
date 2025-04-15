# Trahrhe-blitzcrank

Lightning Fast Inverted ranking Ehrhart polynomial calculator written in C

## Building

// *TODO*

## CLI usage

```bash
Usage: ./cli/trahrhe-cli --domain <domain> [options]
    -d, --domain <domain>         Specify the domain using isl format (see isl documentation) (required)
Options:
    -t, --tile <level>            Specify the number of dimension to tile
    -p, --print-results           Print the results in the standard output
    -g, --gen-header <path>       Generate a C header file at the given path
    -n, --no-dichotomy            Do not use dichotomy search for inversed ranking computation
    -q, --quiet, --silent         Do not print anything
    -h, --help                    Display this help message
```

## Example

```bash
trahrhe -d "[NMAX] -> { [t1,t2,t3] : 0 <= t1 <= NMAX-1 and 0 <= t2 <= NMAX-1 and t1 <= t3 <= NMAX-1 and NMAX>=1}" -p


```

## API documentation

// *TODO*

## Contributors

- Philippe Clauss
- Marceau Noury
- Clément Rossetti
