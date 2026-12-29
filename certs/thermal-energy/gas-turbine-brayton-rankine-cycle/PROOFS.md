# Work, heat and the pressure-ratio limit

## Assumptions

Consider a steady, air-standard Brayton cycle at fixed inlet temperatures.
Take constant $c_p$ and $\gamma>1$, equal compressor and turbine pressure
ratios, adiabatic machinery and negligible changes in kinetic and potential
energy. Ignore shaft losses, bleeds and pressure drops in the heat exchangers.
The irreversible case allows separate isentropic efficiencies. This analysis
isolates the shaft energy balance. It cannot predict compressor surge or
the thrust of a complete propulsion system.

Use $T_1$ as the temperature unit and $c_pT_1$ as the specific energy unit.
Let $t=r_p^{(\gamma-1)/\gamma}>1$, $h=T_3/T_1>1$, $c=\eta_c$, $d=\eta_t$,
$0<c,d\leq1$, and $A=cdh$. We take $t$ directly as a rational input.
We need no rounded exponentiation. For a specified $\gamma$, the inverse
conversion is $r_p=t^{\gamma/(\gamma-1)}$.

The [Brayton cycle energy balance](https://web.mit.edu/16.unified/www/FALL/thermodynamics/notes/node28.html)
and [component efficiency definitions](https://web.mit.edu/course/16/16.unified/www/SPRING/thermodynamics/notes/node51.html)
give the compressor discharge and turbine exhaust temperatures

$$
u_2=\frac{T_2}{T_1}=1+\frac{t-1}{c},\qquad
u_4=\frac{T_4}{T_1}=h-dh(1-1/t).
$$

[The symbolic checker](proofs.py) clears positive denominators. It writes
$t=1+u$ with $u>0$ and $1/c=1+x$, $1/d=1+y$ with $x,y\geq0$.
It compares integer coefficients of the expanded polynomials. To certify a
strict sign it requires non-negative coefficients and a term that remains
positive even if every optional loss vanishes. For example, substituting
$A=t+v$ with $v>0$ covers the whole positive-work region.

## Shaft balance and work ceiling

The turbine delivers $w_t=h-u_4$, the compressor requires $w_c=u_2-1$ and
the heater supplies $q=h-u_2$. Subtraction gives

$$
w=w_t-w_c=dh(1-1/t)-\frac{t-1}{c}
  =\frac{(t-1)(A-t)}{ct}.
$$

For all $t>1$, the sign of $w$ is the sign of $A-t$. At $t=A>1$ the shaft
just drives the compressor. Above that point it requires external power.
If $cd\leq1/h$ the machine consumes work for every admissible $t$.
If $A>1$ the corresponding pressure-ratio ceiling is
$A^{\gamma/(\gamma-1)}$.

## Heat input, ideal efficiency and irreversible loss

Positive work guarantees positive heat input. Indeed $q-w=u_4-1$, and

$$
t(q-w)=(A-t)+A(x+t(1+x)y)>0\quad (1<t<A).
$$

For $c=d=1$ this gives $q=h-t$ and $w=(t-1)(h-t)/t$.
On $1<t<h$ the thermal efficiency is $1-1/t$, and the gap to Carnot is
$(h-t)/(ht)>0$. At $t=h$ the numerator and denominator both vanish.
The limiting efficiency cannot deliver finite power there.

For irreversible machinery the shortfall at the same $t$ follows from

$$
(t-1)q-tw=(t-1)\big[x+A(1+x)y\big].
$$

It is strictly positive whenever either component has losses. For a
power-producing cycle this implies $w/q<1-1/t$.

## Unique maximum and the effect of losses

Let $r=\sqrt A>1$. Completing the square gives

$$
w(r)=\frac{(r-1)^2}{c},\qquad
w(r)-w(t)=\frac{(t-r)^2}{ct}.
$$

The gap is non-negative and vanishes precisely at $t=r$. Since
$h-A=A(x+y+xy)$, any loss puts the optimum below the ideal $\sqrt h$.
At $h=(5/2)^2$, the ideal peak work is $9/4$. With $c=d=4/5$ the optimum
moves to $t=2$ and the peak work becomes $5/4$.

The identity applies to real ratios as well. A rational maximum is attained
exactly when $A>1$ is a rational square. For a non-square $A>1$ the rational
domain has the same supremum by density. The calculator checks the numerator
and denominator with integer square roots and leaves `peak_tau` empty whenever
there is no rational maximiser.

## Regenerator direction and ideal crossover

Assume equal heat capacity rates, fixed turbine inlet temperature and an
exchanger with effectiveness $0<e\leq1$ left in circuit in either flow
direction. The [heat balance for regeneration](https://www.rose-hulman.edu/ES202/Chapter%2023%20of%20Text/chapter23.pdf#page=25)
gives compressed air at $u_2+e(u_4-u_2)$. Shaft work is unchanged. The new
external heat requirement is

$$
q_r=q-e(u_4-u_2)=(1-e)q+e w_t.
$$

When $w>0$, both $q$ and $w_t$ exceed $w$, so $q_r>w$ as well. Hence

$$
\eta_r-\eta=\frac{w e (u_4-u_2)}{q q_r}.
$$

The efficiency gain is strictly positive exactly when $T_4>T_2$. For ideal
machinery, $t(u_4-u_2)=h-t^2$, so the crossover coincides with the work
maximum. For irreversible machinery use the actual outlet temperatures.

| Case | $t$ | $h$ | $c=d$ | $e$ | $u_4-u_2$ | $\eta$ | $\eta_r$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| Ideal reverse heat flow | 3 | 4 | 1 | 3/4 | −5/3 | 2/3 | 8/27 |
| Irreversible reverse heat flow | 3 | 25/4 | 4/5 | 1/2 | −7/12 | 10/33 | 20/73 |
| Irreversible recovery above the ideal crossover | 13/5 | 25/4 | 4/5 | 1/2 | 9/52 | 56/169 | 16/47 |

All three cases deliver positive work and have $t>\sqrt h$. In the first
two the compressed air loses heat to the exhaust, increasing the required
heater duty. The third shows why the ideal threshold cannot decide the
direction of heat transfer in a real machine.

## Back-work ratios and their separation

For $t>1$ cancellation of $t-1$ in $w_c/w_t$ gives $B=t/A$. A large
gas specific volume makes compression expensive. In a Rankine cycle the
feed pump pressurises liquid. For constant liquid specific volume $v_f$,
the reversible pump work is $\int v_f\,dP=v_f\Delta P$. At pump efficiency
$\eta_p$ and delivered steam turbine work $w_s>0$ the back-work share is
$P=v_f\Delta P/(\eta_p w_s)$.
[Cycle notes on specific volume and back work](https://engineering.purdue.edu/~wassgren/teaching/ME20000/NotesAndReading/Lec39_Reading_Wassgren.pdf#page=2)
give context for the wide variation in practice.

Take $v_f=1/1000$ m³/kg, $\eta_p=4/5$ and $w_s=1000$ kJ/kg. The pressure
rise is in kPa, so its product with specific volume is in kJ/kg.

| $t$ | $h$ | $c$ | $d$ | Pressure rise (kPa) | Pump work (kJ/kg) | $B$ | $P$ | $B/P$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 7/5 | 4 | 1 | 1 | 14,000 | 35/2 | 7/20 | 7/400 | 20 |
| 81/50 | 5 | 4/5 | 81/100 | 12,000 | 15 | 1/2 | 3/200 | 100/3 |
| 13/5 | 4 | 1 | 1 | 10,400 | 13 | 13/20 | 13/1000 | 50 |

In units of 1/2000 the chosen intervals are $700\leq2000 B\leq1300$
and $26\leq2000 P\leq35$. Thus $700/35\leq B/P\leq1300/26$, and the first
and last rows attain both bounds. Knowing only that $P<2\%$ would give
no finite upper bound on the factor.

## When binary32 reverses the shaft balance

Set $t=615/256$, $h=1643/512$ and $c=d=443/512$. All inputs are exactly
representable, and $t-A=13/134217728>0$. On a common scale of 512 the
integer calculation gives $w=-9334/142839644160$.

Evaluate $d h (1-1/t)-(t-1)/c$ with a separate round to nearest, ties to
even, after each arithmetic operation. The rounded turbine work has word
`0x3fcf7550`, one unit in the last place above the rounded compressor work
`0x3fcf754f`. Subtraction returns `0x34000000`, or $+2^{-23}$.

[The rounding certificate](binary32.py) computes significands by integer
division. A separate check places each exact pre-rounding value between
the two midpoints adjacent to the reported binary32 number. At a midpoint
it requires an even significand. The drop $1-1/t$ after rounding the
reciprocal is one such tie. This witness concerns the specified evaluation
order and rounding mode.
