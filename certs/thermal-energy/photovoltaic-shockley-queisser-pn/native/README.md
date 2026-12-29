# Scaled integer kernels

Each kernel reads columns of signed 32-bit integers. The three builds use
one, eight or sixteen lanes per block. Incomplete vector blocks use masked
loads and stores. The scalar build disables automatic vectorisation.
The instruction set check runs before any vector kernel.

## Table and units

The reference table starts with 16 pairs of strictly increasing energy
(1–4,000 meV) and photon count (1–20,000 per common area and time).
The next 8,191 rows each contain the following eleven inputs in order,
followed by twelve expected outputs. Fields are decimal integers separated
by a single space. Each row ends with a line feed.

| Inputs | Inclusive range | Units |
| --- | --- | --- |
| Bandgap | 0–5,000 | meV |
| Terminal voltage V | 0–2,000 | mV |
| Photocurrent density Jph | 1–64 | mA/cm² |
| Saturation current density J0 | 1–4 | pA/cm² |
| Exponential excess D | 0–16 | billions |
| Series resistance Rs | 0–100 | Ω cm² |
| Shunt resistance Rsh | 1–10,000 | Ω cm² |
| Top and bottom voltages Vt, Vb | 1–2,000 each | mV |
| Top and bottom currents Jt, Jb | 0–64 each | mA/cm² |

**Spectrum.** The first four outputs give incident, transmitted, thermalised
and extractable energies. Each bin at or above the gap contributes its full
photon count to absorption. The ratio of extractable to incident energy
gives the exact efficiency. With a common denominator, comparing the
extractable energies suffices to rank the candidates.

**Operating point.** The next three outputs are N, H and V N, where
`N = (Jph − J0 D) Rsh − V` and `H = Rsh + Rs`. The exact current and
power densities are N/H in mA/cm² and V N/H in µW/cm². The solve is
conditional on the supplied `E = 1 + 10⁹ D`. It resolves the current in
the shunt term algebraically. Establishing that E corresponds to the
junction voltage at a given temperature is a separate requirement.
The reference generator constructs 2,800 consistent rows with junction
voltage 540 mV and D equal to one. Independent inputs also exercise the
arithmetic at its limits.

**Tandem.** The final five outputs are the smaller current, series power,
mismatch index, independent power and independent extraction gain. The
index `(Vt + Vb) |Jt − Jb|` values the entire current difference at the
combined voltage. The gain values it at the voltage of the subcell with
surplus current. Power densities use µW/cm² throughout.

## Range proof

The reader checks dimensions, delimiters, ordering and bounds before
dispatch. Incident energy is at most 16 × 4,000 × 20,000 = 1,280,000,000.
The total count is at most 320,000, so even its product with the largest
gap fits in 1,600,000,000. Each partial energy and the thermal residual
are non-negative and bounded by the incident total. The magnitude of the
current source is at most 64, so |N| ≤ 642,000, |V N| ≤ 1,284,000,000
and 1 ≤ H ≤ 10,100. The tandem current difference has magnitude at most
64 and all powers are at most 256,000. All intermediate operations
therefore fit signed 32-bit lanes.

## Verification and timing

The verifier compares every output bit to the independently generated
reference. It also tests prefixes of lengths zero to 33 and checks every
unused slot for overwrites. The same checks run with address and undefined
behaviour sanitisers. Separate tests reject malformed inputs and compile
nine single changes to kernel expressions, one per domain and instruction
path. A mutation counts as detected only if the altered path produces a
numerical discrepancy.

The single-thread benchmark rotates execution order across seven trials.
Each timed interval covers 512 sweeps after a warm-up. It measures process
CPU ticks and checks the outputs outside the interval. The combined trial
runs all three kernels in sequence. Each speed-up divides the scalar median
by the corresponding vector median. Only the displayed ratios are rounded.
