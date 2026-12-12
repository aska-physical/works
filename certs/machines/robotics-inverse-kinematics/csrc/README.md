# Fixed-point batch contract

`kin_run` evaluates an ordered rigid-transform chain and a six-axis
wrench projection for each sample. The caller supplies both the transforms
and the Jacobian. This lets a trajectory use a geometric Jacobian, or a
synthetic matrix for testing arithmetic limits. All buffers hold signed
64-bit integers. Divide by the scale below to recover physical values.

| Buffer | C order, last index contiguous | Scale | Raw input limit |
| --- | --- | ---: | ---: |
| links | [depth][12][n] | 5 | ±5 |
| jac | [36][n] | 2¹⁶ | ±1,000,000,000 |
| wrench | [6][n] | 2¹⁶ | ±1,000,000,000 |
| pose | [12][n] | `5^depth` | |
| tau | [6][n] | 2³² | |

Each transform packs the first three rows of a homogeneous matrix in row
order. The implicit bottom row at scale S is (0, 0, 0, S). A chain starts
at identity and postmultiplies the links in increasing index order. Every
input rotation must have squared raw row norms 25 and satisfy
`row0 × row1 = 5 row2`. This gives perpendicular first and second rows
since their cross product reaches the product of their lengths. The third
row then fixes the handedness. The Jacobian uses row-major order with task
components on rows and joints on columns. Wrench components must follow
the same task order. Each torque is the corresponding column dot wrench.

Supply correctly sized, naturally aligned arrays with disjoint outputs.
See [kinematics.h](kinematics.h) for status codes and size limits. The
routine checks the entire input domain before writing any output. It
performs no allocations. Automatic dispatch selects the widest available
implementation. A forced unavailable path returns `KIN_UNSUPPORTED`.
AVX2 processes four samples at a time and AVX-512F processes eight.
The scalar implementation handles residual lanes and other architectures.

## Arithmetic bounds

At depth d, a raw rotation component has magnitude at most 5ᵈ by
orthogonality. The bound at d = 13 is 1,220,703,125. Each vector multiply
therefore takes two exact signed 32-bit operands from the low halves of
64-bit lanes and produces a full 64-bit product. The same applies to the
supplied Jacobian and wrench. A torque sum has magnitude at most 6 × 10¹⁸,
below the signed 64-bit maximum.

The running translation can exceed 32 bits. Multiplying the previous
translation by five uses a full-width shift and addition in vector code.
Each new translation adds at most three products of magnitude 5ᵈ at step
d, giving an inductive bound of 3d × 5ᵈ. At depth 13 this is 47,607,421,875,
below 2³⁶. Every intermediate sum fits signed 64 bits. Inputs on the given
grids therefore yield exact outputs without rescaling loss. Quantization
before the call remains the caller's responsibility.
