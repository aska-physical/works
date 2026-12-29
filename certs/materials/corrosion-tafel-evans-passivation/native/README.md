# Integer batch interface

Each call evaluates a batch of coupled surfaces at the cathodic limiting
current. A separate sacrificial anode supplies the specified protection
current. The interface in [kernel.h](kernel.h) uses one contiguous array of
signed 32-bit words per field. Supply at least `count` elements in each array,
with disjoint input and output storage. There is no alignment requirement
beyond that of the element type.

## Input contract

The caller checks the following inclusive bounds before entering the hot
loop. The verification driver enforces them when reading each design.

| Field in storage order | Unit | Range |
| --- | --- | --- |
| LIMIT | µA/cm² | 1–1,000 |
| CATHODE, ANODE | cm² | 1–1,000 each |
| MOLAR | tenths of a gram per mole | 1–2,000 |
| VALENCE | electrons per atom | 1–8 |
| DENSITY | kg/m³ | 1–20,000 |
| E_PP, E_CORR, E_PIT | mV on the same reference scale | −5,000 to 5,000 each |
| MASS | kg of sacrificial anode | 1–500 |
| CAPACITY | effective Ah/kg before utilisation | 1–4,000 |
| UTILISATION | parts per thousand | 1–1,000 |
| DEMAND | mA | 1–20,000 |

## Output contract

Both numerator and denominator are retained, so fractional area ratios,
penetration rates and lifetimes survive without rounding. The eight words
are listed in storage order.

| Field | Integer expression | Maximum |
| --- | --- | ---: |
| CURRENT | LIMIT × CATHODE | 1,000,000 |
| AREA | ANODE | 1,000 |
| LOSS | CURRENT × MOLAR | 2,000,000,000 |
| CHARGE | VALENCE | 8 |
| DEPTH_DIVISOR | AREA × CHARGE × DENSITY | 160,000,000 |
| STATE | active 0, passive 1, breakdown 2 | 2 |
| BUDGET | MASS × CAPACITY × UTILISATION | 2,000,000,000 |
| LOAD | DEMAND | 20,000 |

All product factors are positive integers. Every partial product therefore
fits within the corresponding maximum, below the signed limit of 2,147,483,647.
The low 32 bits of each vector product retain the full result. Comparisons
of potentials use signed words. Breakdown takes precedence at or above E_PIT,
even if the passive interval is empty. Below E_PIT, passivity requires E_CORR
strictly above E_PP.

Take the common Faraday constant F = 96,485.3321233100184 C/mol outside
the integer products. Read the following quotients as exact fractions.

* Anodic current density is CURRENT / AREA in µA/cm².
* Total mass loss per second is LOSS / (10⁷ × F × CHARGE) in g/s.
* Uniform penetration rate is LOSS / (10⁶ × F × DEPTH_DIVISOR) in m/s.
* Available protection time is BUDGET / LOAD in hours. The factors of
  one thousand in utilisation and current cancel.

For example, 5 µA/cm² on a 100 cm² cathode gives 500 µA. A 3 cm² anode
therefore carries exactly 500/3 µA/cm². The first two output words remain
500 and 3. A 10 kg sacrificial anode rated at 750 Ah/kg with 80% utilisation
can supply 250 mA for 24,000 hours under the constant demand assumption.

## Verification and timing

The full run requires AVX2 and AVX-512F and stops if either is unavailable.
The scalar translation unit disables automatic vectorisation. The other
two use eight and sixteen lanes respectively, with masked loads and stores
for partial blocks. The wider path requires no optional AVX-512 subsets.

The [rational oracle](../native_oracle.py) solves the designs in SI units
before encoding the expected words. The driver checks 16,399 distinct
designs, including stress cases at the limits of the integer contract.
It repeats the comparison on suffixes of length 0 to 33 to exercise every
remainder at both widths. It counts differing bits by exclusive-or across
all six pairs of results, first with address and undefined behaviour
sanitisers and then with optimisation. The parser also has to reject the
26 immediate neighbours outside the input bounds and nine malformed
fixtures with the expected diagnostics.

Ten source changes per path alter the physical factors, both strict window
boundaries, the denominators or the last write. Each change is compiled
separately. A kill requires an explicit mismatch with the oracle on that
path. A build error, crash or wrong exit status fails the run.

Seven single-threaded trials rotate the order of the three paths. Each
trial measures process CPU time for the complete corpus in blocks of up to
1,024 designs, repeating each block 512 times to reuse cached inputs.
Allocation, input parsing and comparison of all final words lie outside
the timed region. The kernels are compiled separately without link-time
optimisation. Speed-ups divide the scalar median by each vector median and
describe this cache-reuse workload.
