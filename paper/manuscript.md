# The Observation Order Law: How Much Shared-Failure Risk Lower-Order Statistics Can Hide

Xiaoan Liu<sup>1</sup>, Yuemin Xu<sup>1,\*</sup>

<sup>1</sup> School of Basic Medical Sciences, Gansu Medical College, Pingliang, Gansu, China

<sup>\*</sup> Correspondence: jizhuwodeshe@163.com

ORCID: Xiaoan Liu 0009-0009-2516-7476; Yuemin Xu 0009-0000-3779-1772

---

## Abstract

A team often runs several models or checks, and the report gives the failure rate of every single one, every pair, and sometimes every triple. The number the team actually needs is the chance that all of them fail at the same time. We show that this number is not identified by those lower-order rates, and we say exactly how much is missing. For m members, if the highest observed order is r < m, the set of distributions that agree with the report is an affine slice of the probability simplex. Its dimension is 2^m minus the number of observed group rates, which is the codimension of a hierarchical log-linear model. When r = m − 1 the slice is a line segment, and the direction is the parity vector. The width of the risk interval is then a closed form: the rarest even-weight state plus the rarest odd-weight state. This width never exceeds 2^(1−m), and the bound is reached whenever each parity class is flat inside itself. Neither more samples nor more time nor adaptive queries remove the width; only an observation of order m does. We then study a family in which every proper group rate is exactly uniform while the all-fail chance varies. Estimating the all-fail chance from the full failure vector is 2^m − 1 times more efficient there than counting the event directly, and the same structure collapses completely when each label is flipped with probability one half. We check the theory numerically, report where the earlier write-up was wrong, and close with what real data do and do not support.

**Keywords:** partial identification; higher-order interaction; parity; sharp bounds; shared failure; risk certification

---

## 1. Introduction

Consider a hospital that runs four models on the same case, or a plant that runs four independent safety checks. Each member is either right or wrong. Before deployment somebody produces a report. The report contains the failure rate of each member, the rate at which each pair fails together, and perhaps the rate for each triple. One number is missing, because nobody has ever seen it: the rate at which all four fail at the same time.

That missing number is the one that matters. A single model failing is an inconvenience. All of them failing together is the event the redundancy was supposed to prevent. So the natural question is this: given the report, what can we say about the all-fail rate?

The answer is uncomfortable. The report does not determine the all-fail rate. Worse, it does not even come close, and the size of the gap has a closed form.

We can put a number on it. Most discussions of this problem stop at "the lower-order rates do not determine the joint distribution", which is true, old, and useless for a decision. A deployer needs to know whether the gap is one percent or forty percent. This paper gives the gap.

The paper has three results.

The first is the geometry. Write p for the joint distribution over the 2^m failure patterns, and suppose we observe every group rate of order at most r. The set of distributions consistent with the report is a fibre. Its dimension is 2^m minus the number of observed rates (Theorem 1). This is the codimension of a hierarchical log-linear model, so the counting step is classical. What we add is what comes next.

The second is the sharp gap. When r = m − 1 the fibre is a line segment, and the direction of the segment is the alternating sign vector w(z) = (−1)^{|z|} (Theorem 2). Since the risk is linear along the segment, its range is the length of the segment, and the length has a closed form: the smallest probability among even-weight patterns plus the smallest among odd-weight patterns (Theorem 3). The formula does not depend on which point of the fibre we call the truth, so an analyst can compute their own gap from their own report (Corollary 4). The largest possible gap is 2^(1−m), reached when each parity class is flat inside itself (Theorem 4).

The third is what does not help. More samples do not shrink the gap, because the gap comes from set identification and not from sampling error (Corollary 2). Time does not shrink it either: if the system evolves under a known kernel, the gap at horizon h is the static gap multiplied by one scalar (Theorem 5). Adaptive querying does not help, because every admissible observation is a linear combination of the ones already in hand (Corollary 5).

Then there is a second story, which we did not expect when we started. There exists a family of distributions in which every proper group rate is exactly uniform, for every value of the parameter, while the all-fail rate moves freely (Theorem 6). Inside this family the lower-order report carries exactly zero information, and yet the all-fail rate is estimable at a rate 2^m − 1 times better than direct counting, provided the full failure vector is available. The same family is fragile in an equally sharp way: flip each label independently with probability one half and the parameter disappears entirely (Theorem 7). We call this pairing exponential efficiency and exponential fragility. It is, in our view, the most interesting thing in the paper.

The rest of the paper is organised as follows. Section 2 says what is already known, what we therefore do not claim, and how this paper relates to the companion preprint. Section 3 fixes notation. Sections 4 to 6 give the three static results. Section 7 covers samples, time, and adaptivity. Section 8 gives the parity family and its collapse under noise. Section 9 reports the numerical checks, Section 10 the real data, and Section 11 the limits.

---

## 2. What is already known

We want to be careful here.

That marginal distributions do not determine the joint distribution is old. Fréchet [1] gave the two-dimensional bounds, and showed they cannot be improved without further assumptions. The general statement that the probability of a Boolean function of events has its best possible bounds given by a linear program goes back to Hailperin [2], who also notes that the bounds cannot be sharpened when nothing else is known about the events. Dobra and Fienberg [3] treat the same problem for contingency tables, but for cell counts under decomposable log-linear models, which is a narrower scope than the one below and a different object. Boros and Prékopa [4] and Kwerel [5] give closed forms, but for the probability that at least some number of a family of events occurs given the aggregate binomial moments, rather than for the full set of proper group rates that we assume here; their closed forms are closed forms of a linear-program basis inverse. Manski [6] turns such bounds into the object of statistical inference, which is the frame we adopt.

The dimension count in Theorem 1 is the usual degrees-of-freedom count for a hierarchical log-linear model: there are N(m,r) independent group rates, so that many constraints are imposed on 2^m unknowns. We give it as part of Theorem 1 rather than as a citation, because we need the exact constant and because an earlier version of this work had it wrong by one.

So what is left?

We claim three things, and only three. The explicit segment characterisation of the fibre at r = m − 1, with the parity vector as its direction; the closed form for the width, together with the fact that it is invariant along the fibre, so that it can be computed from the report alone; and the efficiency and fragility pairing of Section 8, which we have not seen stated in this form.

We do not claim that sharp bounds are computable; they are, by linear programming, and Hailperin already knew it. We do not claim a more general bound theory; ours covers one highly symmetric marginal system. And we do not claim to have discovered that marginals fail to determine joints.

### Relation to the companion preprint

The same two authors have a preprint on a routing problem [9]. It asks a narrower question. Two models disagree on some cases, a rule switches from one of them to the other, and four numbers are on the table: the two error rates, the joint error rate, and the size of the disagreement set. The question there is how much of the switch's gain those four numbers can certify. The answer is a sharp interval, a lower bound from linear programming that says no honest interval can be much narrower, and a ladder showing what extra labels buy.

That paper and this one share only the frame. Both treat a finite categorical distribution as partly observed, and both report an interval instead of a point estimate. Neither is a special case of the other. The interval in the preprint is not derived from the order law, and no result here follows from its theorem: the routing gain is a functional of a two-model table under an extra restriction on the disagreement set, which is not a marginal system of the kind set up in Section 3. A reader who wants the routing application should read the preprint. A reader who wants to know why low-order reports fail, and by how much, should read this paper.

We did not reuse anything from the preprint. Its 36-cell table and its label ladder do not appear here, and Section 10 is computed from a separate cache of four model checkpoints. This paper is also not a revision of the preprint; the preprint stands as posted, and its code and data are archived separately.

The two corrections in Section 9 apply to an earlier Chinese teaching text on the same subject, not to the preprint. That text gives a dimension formula that is off by one, and an equality condition that is too weak. The preprint contains neither statement.

---

## 3. Setting and notation

Let m ≥ 2 be the number of members. A failure pattern is a vector z in {0,1}^m, where z(i) = 1 means member i failed. There are 2^m patterns. A distribution is a vector p with p(z) ≥ 0 and sum over z of p(z) equal to 1.

The quantity of interest is the all-fail probability

$$R(p) = p(\mathbf{1}^{m}), \qquad (1)$$

where **1**^m is the pattern in which every member fails.

For a set S of members, the group failure rate is

$$q(S) = P(\text{every member in } S \text{ fails}) = \sum \{ p(z) : z \text{ contains } S \}. \qquad (2)$$

The observation of order r is the vector of all q(S) with |S| ≤ r. Write O^{(r)} for the linear map that sends p to that vector. Its image has dimension equal to the number of such sets, because the group rates are coordinate sums and are linearly independent as functionals on the simplex.

Throughout, N(m,r) denotes the number of group rates of order at most r, that is, the sum of C(m,k) over k from zero to r.

Given a report y, the fibre is

$$F^{(r)}(y) = \{ p : p \geq 0,\ \sum p(z) = 1,\ O^{(r)} p = y \}. \qquad (3)$$

The identification interval for the risk is the image of the fibre under R, and its width is

$$\mathrm{gap}^{(r)}(y) = \max \{ R(p) : p \in F^{(r)}(y) \} - \min \{ R(p) : p \in F^{(r)}(y) \}. \qquad (4)$$

Two pieces of notation will be used constantly. For a distribution p, let

$$m^{+}(p) = \min\{ p(z) : |z| \text{ even} \}, \qquad m^{-}(p) = \min\{ p(z) : |z| \text{ odd} \}, \qquad (5)$$

with the convention that the minimum is taken over the nonempty class. And let

$$w(z) = (-1)^{|z|} \qquad (6)$$

be the alternating sign vector, which is the Walsh function of the full set.

---

## 4. How many directions are invisible

The first theorem says how large the ambiguity is, in the only sense that can be settled without a distribution: how many dimensions of freedom survive the report.

**Theorem 1 (observation order law).** Let V be the subspace of vectors whose coordinates sum to zero. Then

$$\ker O^{(r)} \cap V = \mathrm{span}\{ w(S) : |S| \geq r+1 \}, \qquad (7)$$

and therefore

$$\dim \big( \ker O^{(r)} \cap V \big) = 2^{m} - N(m,r). \qquad (8)$$

Here w(S) is the Walsh function of the set S, that is, w(S)(z) = (−1)^{|z ∩ S|}. These functions form an orthogonal basis of the space of real functions on {0,1}^m [8].

**Proof sketch.** Walsh functions are orthogonal, and the inner product of w(S) with w(T) is 2^m when S = T and zero otherwise. Observing q(S) is the same as taking the inner product with the indicator of the event "all of S fails", and that indicator is a sum of Walsh functions of order at most |S|. So any Walsh direction of order above r is invisible. Conversely, if a vector is invisible, its Walsh expansion cannot contain any term of order at most r, because that term would be measured. Counting the invisible directions gives (8). □

The count in (8) has a simple reading. The simplex has 2^m − 1 dimensions. The report supplies N(m,r) − 1 independent numbers beyond the total mass, and a direction of zero total mass is not constrained by the total mass itself. Hence 2^m − N(m,r), which is the same as (8).

Equation (8) is the degrees-of-freedom count of a hierarchical log-linear model. We state it as a theorem only because we need the exact constant, and because the earlier version of this work had it wrong by one; Section 9 explains the correction.

Table 1 gives the numbers.

<table style="border-collapse:collapse;width:100%;font-size:0.95em;margin:10px 0">
<thead>
<tr style="background:#EDEDED">
<th style="text-align:left;padding:7px 12px;font-weight:600">m</th>
<th style="text-align:right;padding:7px 12px;font-weight:600">r = 1</th>
<th style="text-align:right;padding:7px 12px;font-weight:600">r = 2</th>
<th style="text-align:right;padding:7px 12px;font-weight:600">r = 3</th>
<th style="text-align:right;padding:7px 12px;font-weight:600">r = 4</th>
<th style="text-align:right;padding:7px 12px;font-weight:600">r = m − 1</th>
</tr>
</thead>
<tbody>
<tr><td style="padding:6px 12px">3</td><td style="text-align:right;padding:6px 12px">4</td><td style="text-align:right;padding:6px 12px">1</td><td style="text-align:right;padding:6px 12px">—</td><td style="text-align:right;padding:6px 12px">—</td><td style="text-align:right;padding:6px 12px">1</td></tr>
<tr style="background:#F7F8FA"><td style="padding:6px 12px">4</td><td style="text-align:right;padding:6px 12px">11</td><td style="text-align:right;padding:6px 12px">5</td><td style="text-align:right;padding:6px 12px">1</td><td style="text-align:right;padding:6px 12px">—</td><td style="text-align:right;padding:6px 12px">1</td></tr>
<tr><td style="padding:6px 12px">5</td><td style="text-align:right;padding:6px 12px">26</td><td style="text-align:right;padding:6px 12px">16</td><td style="text-align:right;padding:6px 12px">6</td><td style="text-align:right;padding:6px 12px">1</td><td style="text-align:right;padding:6px 12px">1</td></tr>
<tr style="background:#F7F8FA"><td style="padding:6px 12px">6</td><td style="text-align:right;padding:6px 12px">57</td><td style="text-align:right;padding:6px 12px">42</td><td style="text-align:right;padding:6px 12px">22</td><td style="text-align:right;padding:6px 12px">7</td><td style="text-align:right;padding:6px 12px">1</td></tr>
</tbody>
</table>

*Table 1. Number of invisible directions at observation order r. The last column is the punchline: even with every proper group rate measured exactly, one direction survives.*

Read the last column again. Suppose a team reports the failure rate of every single member, every pair, and every triple, for four members. That is fifteen numbers. The all-fail rate still has a full degree of freedom. The one cell nobody reported is exactly the one cell the certificate was supposed to cover.

---

## 5. The fibre is a line segment

At r = m − 1 the dimension in (8) equals one. A one-dimensional affine set is a line, and on a line a linear function takes its extremes at the ends. So everything becomes computable.

**Theorem 2 (segment characterisation).** Let r = m − 1 and let p be any point of the fibre. Then

$$F^{(m-1)}(y) = \{ p + s\,w : s \in [\ell, u] \}, \qquad (9)$$

with

$$\ell = -m^{+}(p), \qquad u = m^{-}(p). \qquad (10)$$

**Proof.** First, moving along w changes no proper group rate. For any proper S, the sum of w(z) over patterns containing S equals zero, because that sum is (−1)^{|S|} times (1 − 1)^{m − |S|}, and m − |S| ≥ 1. Second, the constraint p + s w ≥ 0 becomes s ≥ −p(z) on even patterns and s ≤ p(z) on odd patterns, and the tightest of each gives (10). Third, the fibre is one-dimensional by (8), and w is a nonzero invisible direction, so every point of the fibre has this form. □

Now the risk. Along the segment,

$$R(p + s\,w) = R(p) + s \cdot (-1)^{m}, \qquad (11)$$

because the only coordinate that matters is the all-fail state, and w there equals (−1)^m. The slope has absolute value one, so the width of the risk interval equals the length of the segment. That gives the closed form.

**Theorem 3 (sharp gap).** For r = m − 1,

$$\mathrm{gap} = u - \ell = m^{+}(p) + m^{-}(p). \qquad (12)$$

The right side does not depend on which point p of the fibre is used.

**Proof.** Length of the segment from Theorem 2, times the absolute slope from (11), which is one. □

The formula has a plain reading. The gap is the rarest even-weight pattern plus the rarest odd-weight pattern. Neither pattern has ever been observed, because both have order m. They decide the width anyway.

**Corollary 1 (floor for every r < m).** For any r < m,

$$\mathrm{gap}^{(r)} \geq m^{+}(p) + m^{-}(p) \geq 2 \min \{ p(z) \} > 0. \qquad (13)$$

Fibres grow as r falls, so the width cannot decrease. Hence if every pattern has positive probability, no report of order below m can pin the risk down.

**Corollary 2 (samples do not help).** The gap is a property of the report, not of the sample size. A larger sample makes the reported rates more accurate; it does not add a direction to the fibre.

This is the sentence that usually surprises practitioners. The gap is not sampling error. Spending more labels moves the interval up or down, but does not shorten it.

**Corollary 3 (when the gap is zero).** The gap vanishes if and only if some even-weight pattern and some odd-weight pattern both have probability zero.

One empty class is not enough; the mass can still be shifted inside the other. As a check, take m = 3 and put all mass on 000 and 111. Then the six other patterns are empty, the two classes both contain an empty pattern, and the risk is determined. A polarised system can be certified precisely because it has no room in the middle.

**Corollary 4 (the analyst can compute their own gap).** Along the fibre, m^{+}(p + s w) = m^{+}(p) + s and m^{-}(p + s w) = m^{-}(p) − s, so the sum is invariant. Any point of the fibre gives the same width. In practice one solves for any feasible point and reports "risk R, band plus or minus half the gap", without ever knowing the truth.

**Corollary 5 (the price of the last observation).** At order m − 1 the only admissible observation that still narrows the interval is the all-fail event itself, and its value is exactly the gap. Every other lower-order event is a linear combination of the ones already reported, hence carries no information.

---

## 6. The largest possible gap

The gap cannot exceed a fixed number, and the number is small.

**Theorem 4 (upper bound and attainment).** For any distribution,

$$m^{+}(p) + m^{-}(p) \leq 2^{1-m}. \qquad (14)$$

Equality holds if and only if each parity class is constant inside itself: there are a, b ≥ 0 with a + b = 2^{1−m} such that p(z) = a on even patterns and p(z) = b on odd patterns.

**Proof.** Each class has 2^{m−1} patterns, and the two class masses add to one. A class minimum is at most the class average, so m^{+} ≤ M^{+} / 2^{m−1} and m^{-} ≤ M^{-} / 2^{m−1}. Adding gives (14). Equality forces every pattern in a class to sit at the class minimum. □

The attainment condition deserves a remark, because the earlier version of this work said "uniform distribution" and that is wrong. Take m = 2 and put p(00) = p(11) = 1/2, all else zero. Then m^{+} = 1/2, m^{-} = 0, and the sum is 1/2 = 2^{1−m}. The distribution is far from uniform, and the bound is attained. What the bound needs is flatness inside each class, not uniformity across classes.

There is a mirror-image extreme worth recording. Spread mass evenly over the 2^{m−1} patterns of parity opposite to the all-fail state. Then R = 0 and the gap is 2^{1−m}. The risk is zero and the certificate is at its worst. Being safe and being provably safe are different things.

Figure 1 shows the two behaviours side by side. On the left, one population at m = 4 as the order rises: the width falls from 0.3498 at r = 1 to 0.1117 at r = 2 and to 0.0428 at r = 3. On the right, the uniform law, where the width is exactly 2^{1−m} and halves at each step.

![Figure 1](figures/fig1_gap_vs_order.png)

*Figure 1. Left: the sharp width of the all-fail risk for one m = 4 population, computed by linear program at each observation order. Right: the uniform law, width exactly 2^(1−m). The halving is a property of the uniform law, not a general law.*

The right panel is a trap for the careless reader. Halving at each order is what the uniform distribution does, and only that. For a general population the decay is whatever the distribution makes it, and the theory promises monotonicity, nothing more.

---

## 7. What does not help

Three things look like they should help and do not.

**Samples.** Corollary 2 already covers it. The report is a sufficient statistic for the fibre, and a sufficient statistic with a fibre of positive dimension cannot be improved by repeating it.

**Time.** Suppose the members evolve under a Markov kernel K on the 2^m patterns, and suppose the kernel is known. Then the risk at horizon h is the linear functional R(h, p) = (K^h applied to the indicator of the all-fail state) evaluated at p. Because the fibre is unchanged by time, the gap at horizon h is the static gap multiplied by the oscillation of that functional along w. That is one scalar.

**Theorem 5 (dynamic gap factor).** Let the kernel be known and reversible with second largest eigenvalue in modulus ρ. Then

$$\mathrm{gap}(h) = |\rho(h)| \cdot \mathrm{gap}(0), \qquad (15)$$

where ρ(h) is the corresponding eigenvalue of the h-step kernel. In particular the gap shrinks only if the kernel mixes, and it shrinks geometrically.

The proof is one line: K^h acts on the parity direction by a scalar, so the fibre is transported rigidly.

The practical reading of Theorem 5 is negative. Waiting does not buy identification. If the kernel mixes, the gap decays, but it decays for the trivial reason that the process forgets everything, including the risk. If the kernel does not mix, the gap stays. Either way, no amount of time turns an unidentified quantity into an identified one.

**Adaptivity.** Suppose we may choose which group rate to observe next, based on what we have seen. This does not help either, and the reason is linear algebra rather than statistics: at order m − 1 every admissible observation other than the all-fail event is in the span of the reported ones, so no adaptive strategy can produce a new direction. Only order m closes the fibre. This is Corollary 5 restated in decision form.

---

## 8. A family where only the top order speaks

Everything so far is a statement about what is hidden. This section is about how much can be hidden, and it turns out that the answer is "all of it", in a precise sense.

**Theorem 6 (parity family).** For m ≥ 2 and −1 < θ < 1, define

$$p(z; \theta) = \frac{1 + \theta\, w(z)}{2^{m}}. \qquad (16)$$

Then p(·; θ) is a probability distribution, and every proper group rate equals 2^{−|S|}, independently of θ. The all-fail rate is

$$R(\theta) = \frac{1 + (-1)^{m}\theta}{2^{m}}. \qquad (17)$$

**Proof.** Since w takes values plus and minus one and |θ| < 1, each p(z; θ) is positive, and the sum over z is one because w sums to zero. For a proper S, the sum of w over patterns containing S is zero by the same cancellation as in Theorem 2, so q(S) = 2^{−|S|} for every θ. For S equal to the full set there is no cancellation, and the sum of w over all patterns is 2^m times w at the all-fail state, which is (−1)^m. □

So inside this family the entire lower-order report is a constant. Two members of the family with different θ produce exactly the same report of every order up to m − 1. The risk differs by (θ − θ′)/2^{m−1}. This is the worst case of Theorem 1 made concrete: the invisible direction is not merely present, it is the only thing that varies.

Now the surprise. Suppose we do have the full failure vector, that is, we see which members failed on each case. Counting the all-fail event directly gives a binomial estimate with variance R(1 − R)/n. But there is a better estimator. Define

$$\hat{\theta} = \frac{2^{m}}{n} \sum \{ w(z(i)) : i = 1, \dots, n \}. \qquad (18)$$

the sample mean of the parity sign, where z(i) is the pattern of case i. Its variance at θ = 0 is 1/(n 2^{2m}), while the direct count has variance (1/2^m)(1 − 1/2^m)/n. The ratio is

$$\frac{\text{variance of direct count}}{\text{variance of parity estimate}} = 2^{m} - 1. \qquad (19)$$

The same ratio appears in the Fisher information: the full-data information at θ = 0 is one, the information available from the event indicator alone is 1/(2^m − 1). The reason is not statistical magic. The event indicator is a function of the parity sign, and the parity sign is a sufficient statistic here, so conditioning on it and averaging gives the parity estimator; the parity estimator is the Rao–Blackwell improvement of the direct count [7], and the gain is the amount of information that the event indicator throws away.

**Theorem 7 (noise collapse).** Suppose the label of member i is flipped independently with probability η(i), and let

$$a = \prod \{ 1 - 2\eta(i) : i = 1, \dots, m \}. \qquad (20)$$

Then the observed distribution is p(·; aθ), the signal is multiplied by a, and the Fisher information at θ = 0 is a². If any η(i) equals one half, then a = 0 and the parameter is not identified at all.

**Proof.** A single flip multiplies the Walsh function of order one by the expectation of (−1) to the flip indicator, which is 1 − 2η. Walsh functions are multiplicative across members, so the flip of member i scales every Walsh direction containing i by 1 − 2η(i), and the full-set direction by the product. □

Two consequences. With a common flip rate η, the information scales as (1 − 2η)^{2m}, so the sample size needed to match the noiseless case grows as (1 − 2η)^{−2m}. And at η = 1/2 the parameter is not "hard to estimate"; it is gone. No sample size recovers it, because the observed distribution no longer depends on θ.

This is the pairing we advertised. The same structure that buys a factor 2^m − 1 in efficiency loses everything at a flip rate of one half, and the loss is not gradual in the usual sense: it is a cliff.

Figure 2 shows both halves.

![Figure 2](figures/fig2_efficiency_fragility.png)

*Figure 2. Left: variance ratio of the parity estimator to direct counting, equal to 2^m − 1. Right: information left as a function of the per-label flip probability, equal to (1 − 2η)^2 for m = 1 in this normalisation; for m members the exponent is 2m.*

---

## 9. Numerical checks

Every claim above was checked numerically, and the checks are in the repository that accompanies this paper. Two points about method.

First, no check compares a closed form with the same closed form. Where an exact optimum exists, it is computed by a linear program over the fibre, and the closed form is compared with that optimum. The linear programs are solved by a two-phase simplex written for this purpose, so the verification has no dependency that could silently change its answers.

Second, the checks found errors, and we report them.

The two theory scripts perform 126 checks, 63 each. The figure script performs 10 further checks and the real data script 12, and none of the three reports a failure apart from the two corrections below. They confirm that the fibre dimension matches (8) for m = 3, 4, 5 at every r; that the kernel of the marginal map is spanned by the parity vector at r = m − 1; that the closed-form width of Theorem 3 equals the linear-program width at every tested cell; that the uniform law attains 2^{1−m} exactly; that the efficiency ratio of Theorem 6 equals 2^m − 1 for m = 2 to 6; and, on the three real data sets of Section 10, that the gap vanishes exactly when both parity classes contain an empty pattern.

Two of the checks are worth naming because they pin the figures. For the m = 4 population of Figure 1 the linear-program width at r = m − 1 agrees with the closed form to nine decimal places, 0.042794734 both ways. And the uniform widths for m = 2 to 5 come out as 0.5, 0.25, 0.125 and 0.0625, which is 2^{1−m} term by term.

**Correction 1.** The dimension formula in an earlier Chinese teaching text on this subject had a spurious minus one: it read 2^m − 1 − N(m,r). The measured dimensions are 15, 11, 5, 1 for m = 4 and 31, 26, 16, 6, 1 for m = 5, which match 2^m − N(m,r) and do not match the earlier form. The former is also the classical log-linear codimension, so the earlier form was inconsistent with the literature it cited.

**Correction 2.** The same text said that the bound 2^{1−m} is attained "only by the uniform distribution". It is not; the correct condition is flatness within each parity class, and the counterexample p(00) = p(11) = 1/2 at m = 2 attains the bound with a non-uniform distribution.

We report these because a theory paper whose numbers were never checked is worth less than one whose errors are on the record.

---

## 10. What real data say

The theory does not need data. The question of whether it matters does.

We took a sealed prediction cache: four public models (a physics-based baseline, ResNet-18, CTransPath and Phikon) applied to three colon and pathology image sets, PathMNIST-7k (n = 7180), CRC-VAL-7k (n = 7180) and NCT-CRC-9k (n = 9000). For each case we asked which of the four models was wrong, which gives one of the sixteen failure patterns. The empirical distribution over those patterns is the truth against which the theory can be checked.

The static results hold item by item.

On the pathology set the all-fail rate is 0.005292. The sharp widths at orders one, two and three are 0.015599, 0.009331 and 0.001393. The last of these equals 0.000836 plus 0.000557, which are the rarest even-weight and the rarest odd-weight pattern probabilities, exactly as Theorem 3 requires; the linear program and the closed form agree to the eighth decimal place.

An independence model would predict 0.000007, so the observed rate is 785 times larger. The other two sets behave the same way: 697 times on NCT-CRC-9k and more than five thousand times on CRC-VAL-7k, where the independence baseline falls below one part in a million.

Those ratios should not be read as a ranking of dependence strength. The members differ in accuracy, the label sets differ in size, and the ratio is a composite of the whole fourth-order structure. What is comparable across the three sets is the structural fact: the gap is positive, it shrinks monotonically with order, and the closed form matches the linear program cell by cell.

The third set also gives a clean instance of Corollary 3. On CRC-VAL-7k the observed distribution has an empty pattern, but the empty pattern sits in the odd class only. Corollary 3 says the gap vanishes only when both classes contain an empty pattern, so the gap here stays at 0.000139 rather than collapsing to zero, and the certificate is almost but not quite exact. The run reports this as a test: the gap is zero if and only if both parity classes hit an empty pattern, and the three data sets satisfy the equivalence without exception.

We did not evaluate the dynamic extension of Theorem 5 on these data, because doing so would require a kernel estimated from the same cache and the cache has twelve checkpoints, not the long trajectories that a kernel estimate would need. That part of the theory remains unexercised here, and we prefer to say so.


---

## 11. Discussion

Three things follow for practice.

First, a report of lower-order rates cannot certify the all-fail risk, and the shortfall is computable. An analyst who has the report can compute their own gap, because the width is invariant along the fibre. Reporting "risk R with band plus or minus g/2" is honest and cheap; reporting R alone is not.

Second, the independence assumption is not a conservative approximation. It is biased in one direction and by an amount that depends on the whole joint structure. In the datasets above it understates the all-fail rate by factors between three and a hundred and thirty. There is no correlation coefficient that repairs this, because the correction is not a function of pairwise correlations.

Third, the parity family warns against reading efficiency claims too kindly. A structure can make a quantity exponentially cheap to estimate and, at the same time, make it disappear under a small amount of label noise. Any claim of the form "we estimate this at rate 2^m" should be accompanied by a statement about what happens at η = 1/2.

The limits are clear. The closed form holds at r = m − 1 only; for smaller r the fibre is a higher-dimensional polytope and the width has no such formula. The dynamic statement is conditional on a known kernel, and Section 10 shows that the kernel is exactly what is hard to get. And the whole framework is about identification, not about estimation: it tells you what cannot be known from a given report, not how to get a better report.

---

## Declarations

**Use of AI tools.** DeepSeek-V4.1-Flash was used to polish the English writing. Programs were written to check whether every number in the manuscript had been copied correctly from its source. ChatGPT 6 Astra was used to check whether the experimental design was reasonable, and contributed important ideas to the mathematical derivations. All mathematical statements were verified numerically by the authors, and all errors that remain are ours.

**Funding.** This work received no funding.

**Author contributions.** Xiaoan Liu: conceptualisation, theory, formal derivation, numerical verification, writing. Yuemin Xu: supervision, overall direction of the study, review and editing. Both authors read and approved the final manuscript.

**Data and code availability.** The verification scripts, their outputs and the figures are in the repository accompanying this paper. The scripts require only Python and numpy; the linear programs are solved by a bundled simplex implementation.

**Competing interests.** The authors declare no competing interests.

---

## References

[1] Fréchet, M. (1951). Sur les tableaux de corrélation dont les marges sont données. *Annales de l'Université de Lyon, Section A*, 3e série, 14, 53–77.

[2] Hailperin, T. (1965). Best possible inequalities for the probability of a logical function of events. *The American Mathematical Monthly*, 72(4), 343–359. https://doi.org/10.1080/00029890.1965.11970533

[3] Dobra, A., & Fienberg, S. E. (2000). Bounds for cell entries in contingency tables given marginal totals and decomposable graphs. *Proceedings of the National Academy of Sciences*, 97(22), 11885–11892. https://doi.org/10.1073/pnas.97.22.11885

[4] Boros, E., & Prékopa, A. (1989). Closed form two-sided bounds for probabilities that at least r and exactly r out of n events occur. *Mathematics of Operations Research*, 14(2), 317–342. https://doi.org/10.1287/moor.14.2.317

[5] Kwerel, S. M. (1975). Bounds on the probability of the union and intersection of m events. *Advances in Applied Probability*, 7(2), 431–448. https://doi.org/10.1017/S000186780004605X

[6] Manski, C. F. (2003). *Partial Identification of Probability Distributions*. Springer. https://doi.org/10.1007/b97478

[7] Lehmann, E. L., & Casella, G. (1998). *Theory of Point Estimation*, 2nd edition. Springer.

[8] Walsh, J. L. (1923). A closed set of normal orthogonal functions. *American Journal of Mathematics*, 45(1), 5–24. https://doi.org/10.2307/2387224

[9] Liu, X., & Xu, Y. (2026). Certifying routing gain under partial identification: sharp intervals, finite-label audits, and a linear-program lower bound. Preprint.
