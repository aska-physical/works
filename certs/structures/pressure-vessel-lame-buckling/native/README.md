# Integer verification kernels

Run `make native-check` in the project root to compare both optimised and
sanitised builds with the rational reference values. The full test requires an
x86 processor and operating system with AVX2 and AVX-512F enabled. The driver
checks both features before calling the vector functions. The scalar translation
unit has automatic vectorisation disabled. The vector source is compiled twice
for eight and sixteen signed 32-bit lanes respectively.

## Table and calling convention

[`cases.py`](../scripts/cases.py) writes `build/cases.txt` with the number
8195 on the first line. Each subsequent line holds 22 space-separated
integers. The four groups appear in this order.

| Group | Fields in file order |
| --- | --- |
| Vessel inputs | inner radius a, outer radius b, inner pressure pᵢ, outer pressure pₒ, yield strength Y |
| Vessel outputs | d, radial and hoop stresses at a, radial and hoop stresses at b, axial stress, bore Tresca stress, Tresca margin, squared von Mises margin |
| Column inputs | m = E/10, x = L/r_g, q = 10K, yield strength Y |
| Column outputs | lower bound, upper bound, yield limit, regime |

The fixture pairs independent vessel and column examples on each line for
convenience. The driver checks the bounds below and stores each field in its
own contiguous row. A call takes `count`, `pitch`, `input` and `output`.
The element for field j of design i sits at offset `j * pitch + i` in each
array. Use distinct arrays, each with space for a full row of `pitch` elements
per field. The caller checks all inputs before calling the kernels and sets
`count <= pitch`. Vector loads can be unaligned. A final partial group uses
the scalar function with the original pitch.

### Vessels

Use integers with 1 ≤ a < b ≤ 16, 1 ≤ pᵢ ≤ 32, 0 ≤ pₒ ≤ 32 and 1 ≤ Y ≤ 128.
Set d = b² − a². Divide the six stress outputs and the Tresca margin by d.
Divide the last output by d² to recover Y² − σᵥₘ². The two margin signs
classify first yield directly. Positive means below yield, zero means at
yield and negative means beyond it. For the closed-end stress state,
the absolute pressure difference enters Tresca, so external pressure may
exceed internal pressure.

### Columns

Use 1 ≤ m ≤ 20 000, 1 ≤ x ≤ 160, q in {5, 7, 10, 20} and 1 ≤ Y ≤ 20.
Multiply the two strict Euler stress bounds and yield strength by
10(qx)². The resulting integers are 98696m, 98697m and 10Y(qx)².
The regime is −1 when Euler buckling comes first and +1 when yield comes
first. A zero flags a yield stress inside the open interval, where the
enclosure cannot decide. See the [build notes](../BUILD.md) for the
integer range argument.

## Checks and timing

For each path, the driver compares all thirteen output words per design
against the same table. It also tests lengths from 0 through 33 and
verifies that all unused entries retain their initial values. The mutation
test rejects invalid inputs, then builds eight single changes per path.
Only a reported numerical mismatch in the intended path and problem counts
as a kill. Compilation failures, crashes and unexpected exits fail the test.

`make benchmark` runs the correctness checks before timing. Each of seven
trials calls each path 1024 times on the full table. Starting order rotates
between trials. The driver measures process CPU time with `clock()` and
checks the results after each timed block. It reports the median in
microseconds and the ratio of scalar to vector median ticks. File reading,
range checking and output comparisons are outside the timed region.
