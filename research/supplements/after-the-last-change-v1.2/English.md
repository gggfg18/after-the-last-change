# After the Last Change

**What can records establish about elapsed time?**

English research note accompanying the [Chinese manuscript](paper.zh-CN.md) · v1.2 · 13 December 2026 · Local review draft

## The question

A register flips from zero to one. Imagine that this is the last physical change anywhere. One account ends time at that event. A second appends a hundred million years. A third has no future endpoint. What evidence could favor one account over the others?

Fixing the positions of atoms leaves open the possibility of other clocks, including relative phases in a quantum superposition. We strengthen the thought experiment by removing every internal process capable of updating a record. We then distinguish a final cessation from a gap followed by a new event. The latter case admits a question that the former does not. Could the first event after a gap carry information about the gap itself?

## Identifiability at a terminal event

Fix a class of admissible observations. Two models are observationally equivalent if every observation in the class has the same probability law in both. A target is identifiable if it is constant within each equivalence class on which it is defined.

Suppose all candidate extensions induce a common law on the entire record $H$ through the last event. Suppose further that each admissible output factors through the same readout kernel $K_e$ applied to that record. Its probability of belonging to a set $C$ is

$$
P_L^e(C)=\int K_e(C\mid h)\,dP_H(h).
$$

The extension $L$ drops out. This conditional result locates the substantive assumptions. An independently supported boundary law could make the distribution of earlier records depend on the future endpoint. A geometric theory could exclude some extensions altogether. Where a model supplies no pair of endpoints, the requested interval may be undefined. A value of zero would be an additional claim.

## The first event after a pause

Let $T$ be a strictly positive, almost surely finite waiting time from a fixed entry state. The exit record $R$ carries no external timestamp. Impose the following joint memorylessness condition whenever the conditioning event has positive probability, for all nonnegative $s,u$ and measurable $B$.

$$
P(T>s+u,R\in B\mid T>s)=P(T>u,R\in B).
$$

Taking $B$ to be the entire record space gives a multiplicative survival function. Right continuity and almost sure exit give an exponential waiting time with positive rate. Taking $u=0$ gives independence of $T$ and $R$. Marginal memorylessness of the waiting time alone leaves room for a different result.

Let $T$ be exponential with rate $\lambda$ and set $U=1-\exp(-\lambda T)$. Then $U$ is uniform on the unit interval. Call the wait long if $U>1/2$. Let the exit be a red or blue light with

$$
P(R=\mathrm{red}\mid U=u)=\tfrac12+\alpha(u-\tfrac12),
\qquad -1\leq\alpha\leq 1.
$$

Every model gives probability $2^{-n}$ to each specified string of $n$ colors in independent trials. Red has conditional probabilities $1/2-\alpha/4$ and $1/2+\alpha/4$ in the short and long groups. An observer who knows the model achieves accuracy $1/2+|\alpha|/4$. Reversing the sign of $\alpha$ reverses the optimal decision. In the two models with opposite unit slopes, the accuracies of any common rule sum to one, even if the rule uses an independent history of unlabeled colors.

The dependence on age has a cost. If a complete state includes every fact needed to predict the future, different conditional predictions already amount to a difference in state. A model with age-dependent exits must justify the additional physical structure it assumes.

## Sharp bounds

Let $H$ now denote the event $T>m$, with probability $b$. Let $\pi$ be a fixed law on a finite record space $\mathcal R$. Across all joint laws $J$ with those marginals, the best single-trial accuracy available to a model-informed observer ranges over the entire interval

$$
\left[\max(b,1-b),\quad 1-\min_{B\subseteq\mathcal R}|\pi(B)-b|\right].
$$

For a rule predicting long on $B$, the error is the probability of the symmetric difference of $H$ and the event $R\in B$. Nesting the smaller event inside the larger one minimizes this error. Independence attains the lower bound. Continuous mixtures interpolate, since optimal accuracy is the maximum of finitely many linear functions. The full waiting-time marginal can be preserved by drawing each duration from its original conditional law within its class.

## A quantitative relaxation

Define the departure from joint memorylessness by

$$
Q_s=\mathcal L(T-s,R\mid T>s),\qquad
\Delta=\sup_{s\geq 0,\;P(T>s)>0}d_{\rm TV}(Q_s,Q_0).
$$

Total variation is the supremum of absolute probability differences over events. Suppose a threshold $m$ exists with $P(T>m)=1/2$. For these balanced classes, the gain over chance equals the total variation distance between the record law given a long wait and the unconditional record law. Restricting the comparison at age $m$ to events involving only the record bounds that gain by $\Delta$. In particular, $\Delta\leq0.05$ limits accuracy to 55%. This assumption cannot be certified from a color-only log.

For a fixed exponential waiting law, $0<b<1$ and $\Delta\leq\varepsilon$, the sharp upper bound is

$$
1-b+\max_{B\subseteq\mathcal R}
\left[2\min\{p,b,b(p+\varepsilon)\}-p\right],
\qquad p=\pi(B).
$$

To see this, write $x=P(H,R\in B)$. Accuracy is $1-b+2x-p$. Marginals imply $x\leq\min(p,b)$, and the comparison at age $m$ implies $x/b\leq p+\varepsilon$. For fixed $B$, set $x$ to the smallest of these three upper bounds. Allocate long mass $x$ proportionally within $B$ and long mass $b-x$ proportionally outside it, skipping groups of zero probability. Normalize the long and short rows to get record laws $\nu$ and $\mu$. Use them on the respective sides of $m$.

For any elapsed age $s$, the residual wait $W$ still has the original exponential law. The conditional record kernels differ only when $W\leq m<W+s$. Their joint total variation is therefore $P(W\leq m<W+s)d_{\rm TV}(\nu,\mu)$. Its supremum is $(1-b)d_{\rm TV}(\nu,\mu)=d_{\rm TV}(\nu,\pi)=x/b-p$. The construction respects the constraint at every age. For balanced classes with equally frequent colors, letting red occur with probabilities 55% after long waits and 45% after short waits attains the example above.

## Scope

An invariant spacetime metric can assign positive proper time to a specified timelike path between specified events. This leaves open which endpoints the evidence selects and what would establish an objectively moving present. Nothing in these calculations establishes the physical feasibility of a universal pause.

## A memory can act as a clock

Imagine a signal that flips at rate λ in either direction. We see the two end bits once and must distinguish intervals 0.1/λ and 2/λ, with equal priors. A second switch starts with a known bias of 90%. It can store the signal's initial value through a reversible controlled flip, or retain its own initial bias. If the memory switches independently at rate γ, the better use of the bit changes at γ/λ ≈ 0.44455 for ideal readout. This value depends on the two intervals and on the measurement errors.

With a frozen record, the observer's advantage above chance equals the perfect-record advantage multiplied by the total variation distance between the two conditional record distributions. With a relaxing one-bit memory, retaining the initial bias alone can win. Estimating the interval from the decay of that bias needs a prepared start. The bound counts initial nonequilibrium free energy and leaves real preparation and readout losses to a separate analysis.

The [technical note](studies/memory/paper.pdf) also reports a separate check on five existing oscillator traces from [TU Graz](https://doi.org/10.3217/92dkj-78y77). A fixed timing rule scored 50.684% averaged across four follow-up traces from one device. Their correlations depart from the simplest stationary two-state model. These traces cannot establish a physical work cost or test a cosmological endpoint. [Processing and attribution](checks/records/DATA.md).

The [main manuscript](paper.zh-CN.md) explains the time argument. The [review notes](REVIEW.md) separate the testable assumptions from open questions. The [checks](CHECKS.md) can be rerun offline. This project uses generative AI assistance and has not undergone peer review.
