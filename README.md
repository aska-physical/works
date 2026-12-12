# How long can a riser feed a casting?

A riser can still be liquid when the casting freezes and have too little metal left to feed it. In [one example](certificates/feeding.json), the riser takes 2.56 times as long to freeze as the casting. It can supply eight units of liquid metal. The casting and the riser together lose fourteen.

There is a second way to lose the feed. Leave the reservoir alone and narrow the neck until it freezes in 9/16 of the time the hot spot needs. The [liquid path](certificates/direction.json) then closes while there is still metal to draw from the riser.

The certificates separate those questions. For a common mould constant, Chvorinov’s quadratic rule turns a 20% margin in modulus into a 44% margin in freezing time. The Caine curve relates that margin to the relative size of the reservoir. A volume balance accounts for shrinkage in both pieces, and the order in which adjacent sections freeze tells us whether the path stays open.

## When rounding changes the answer

In the [closest worked case](certificates/rounding.json), the ratio of the two moduli is 30602/25109. The Caine curve requires 2351/1929. Cross multiplication leaves a shortfall of **one**. Both numbers round to the same value in single precision, so a comparison that admits equality accepts the smaller riser. The other checks pass.

## What the shape costs

At equal volume the [sphere freezes last](certificates/shape.json), followed by the cube and then the thin plate. For a closed cylindrical riser the most economical height equals the diameter. Doubling the aspect ratio and resizing to recover the same modulus costs [17/108 more riser metal](certificates/cylinder.json). Which faces lose heat matters. A riser joined to the casting across its base has a different optimum, and insulation on the wall changes it again.

The [derivations](PROOFS.md) give the assumptions behind each result. These are exact decisions for specified inputs and an illustrative feeding curve. Passing them cannot guarantee a pore-free casting in the foundry.

## Checking the results

The [reproduction guide](REPRODUCE.md) covers the independent rational calculation, the scalar C11, AVX2 and AVX-512F verifiers, and the timing trials. The [batch](certificates/batch.json) exercises all 936 attainable combinations of the eleven decisions. Each result can be checked against the published [digests](SHA256SUMS).

[Apache Licence, version 2.0](LICENSE)
