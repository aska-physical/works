# Scaled-integer heat exchanger kernels

Each call takes separate input and output blocks and a count from 0 to 8,208.
The caller fills the first `count` positions of each input column and checks
the ranges below. The three functions in [exchanger.h](exchanger.h) have the
same interface. The scalar loop also processes any incomplete final vector.
Each result occupies fourteen signed 32-bit words, including the numerators
and denominators of unreduced fractions.

## Input contract

| Column | Permitted integers | Interpretation |
|---|---:|---|
| CH, CC | 1–256 | Hot and cold heat capacity rates in W/K |
| TH_IN, TH_OUT, TC_IN, TC_OUT | 1–2,048 | Absolute terminal temperatures in K |
| PARALLEL | 0 or 1 | Counter-flow or parallel flow respectively |
| REQUIRED_GAP | 1–128 | Minimum permitted approach in K |
| UA | 1–4,096 | Clean conductance in W/K |
| RESISTANCE | 0–1,024 | Total additional resistance in units of 1/1,024 K/W |
| X, E | 1–65,535 | Exponential factors in units of 1/65,536 |

Each record packs three calculations which can be tested independently.
The first rates the two flow arrangements using supplied exponential
factors. With $r=C_{\min}/C_{\max}$, supply
$X/65536=\exp[-N(1-r)]$ for unbalanced counter-flow and
$E/65536=\exp[-N(1+r)]$ for parallel flow. Balanced counter-flow ignores
X and uses $N=UA/C_{\min}$. The second calculation derates UA for fouling.
The third tests a proposed set of terminal temperatures.

For a same-NTU comparison at $r=b/a<1$, the main test grid takes a rational
base $s$ in $(0,1)$ and sets the factors to $s^{a-b}$ and $s^{a+b}$. Both
then correspond to $N=-a\log s$. The encoded UA for the fouling test is
independent of these factors. The balanced parallel-flow factor is also
a separate input. The kernels neither evaluate exponentials nor infer that
the proposed terminals achieve the calculated effectiveness.

## Outputs and limits

Read CF_NUM/CF_DEN and PF_NUM/PF_DEN as the two effectiveness fractions.
UA_NUM/UA_DEN gives the fouled conductance. UA_NUM/NTU_DEN gives the
corresponding number of transfer units. HOT_DUTY and COLD_DUTY are the
hot-side loss and cold-side gain in watts.

Pair the hot inlet with the cold outlet in counter-flow and with the cold
inlet in parallel flow. Pair the remaining terminals at the other end.
MIN_GAP is the smaller of the two signed hot-minus-cold differences.
PINCH_OK accepts equality at the specified minimum approach.
TERMINALS_OK independently requires matching positive duties and strictly
positive differences at both ends. To enforce the engineering margin as
well, require both flags.

ENTROPY_IN and ENTROPY_OUT give the numerators of
$Q_h(1/T_c-1/T_h)$ at the hot inlet and outlet. Divide each by the local
$T_hT_c$ to recover that expression. For a proposed positive duty their
signs test the local second law. The stream entropy balance is a separate
logarithmic calculation in the main certificates.

The largest effectiveness denominator is $65536(256+256)$. The fouled
NTU denominator is at most $(1024+4096\times1024)256$. Each duty has
magnitude at most $256\times2047$, and the two entropy numerators are
bounded in magnitude by $256\times2047^2$. All fit in a signed 32-bit
word. Within this domain the low 32 bits of each vector product contain
the exact result.

## Verification and timing

The fraction oracle supplies 8,199 distinct records, including extreme
products, equal and reversed duties, temperature crosses and exact pinch
thresholds. For each implementation the harness compares every word with
the oracle, probes lengths 0–33 and checks that unused output cells retain
a sentinel. Both sanitised and optimised builds must pass. Nineteen
single source substitutions are compiled for each implementation.
A mutation counts as killed only when its output differs from the reference.

The optimised build measures seven trials of 512 passes over all 8,199
records for each implementation, rotating the order each trial.
Only the kernel calls enter the process CPU timer. Each final result is
checked after timing. Speed-up is the scalar median divided by the
corresponding vector median, rounded to two decimal places.
