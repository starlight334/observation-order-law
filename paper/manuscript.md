# The Observation Order Law: What Lower-Order Reports Can and Cannot Certify

Xiaoan Liu<sup>1</sup>, Yuemin Xu<sup>1,\*</sup>

<sup>1</sup> School of Basic Medical Sciences, Gansu Medical College, Pingliang, Gansu, China

<sup>\*</sup> Correspondence: jizhuwodeshe@163.com

ORCID: Xiaoan Liu 0009-0009-2516-7476; Yuemin Xu 0009-0000-3779-1772

---

## Abstract

A team runs m models, or m checks, on the same case. The report gives the failure rate of every single member, every pair, and often every triple. The number the team needs is the chance that all m fail at once. We ask how much the report can say about that number, and we allow each member to take any finite number of values, not just right and wrong.

The answer has a shape that does not depend on the sizes of the member alphabets. For a target that is a linear functional of the joint distribution, three things happen. First, the target is identified exactly when its coefficient vector lies in the row space of the marginal map, so the question is one linear-algebra test and not a bound computation. Second, the joint distribution is not identified unless the highest observed order reaches m, and the dimension of what is missing is a sum of products of (size minus one) over the unobserved orders. Third, at the top observed order m − 1 the missing directions form a single tensor, so the fibre is a polytope whose dimension is the product of (size minus one); for binary members this collapses to a line segment with the parity vector as its direction, and the width has a closed form.

We then ask what it costs to estimate the target when every member is noisy. If the target is expressed as a linear functional of the observed distribution, the variance is one number and the sharp minimax risk for absolute loss is sigma times the square root of two over pi, divided by the square root of n. When the target is rare, meaning its probability is of order one over n, the rate changes to one over n and the cost is governed by a Poisson problem whose exact minimax we bracket numerically.

Everything is checked against exact computation, and the checks are reproducible from the files in this repository.

**Keywords:** partial identification; higher-order interaction; tensor decomposition; sharp bounds; minimax risk; shared failure

---

## 1. Introduction

A hospital runs four models on the same slide. A plant runs four safety checks on the same batch. Each member either passes or fails, or more generally returns one of a few labels. Somebody writes a report. The report contains the failure rate of each member, the rate at which each pair fails together, and sometimes the rate for each triple. One number is missing, because nobody has seen it: the rate at which all four fail at the same time.

That missing number is the one that matters. One model failing is an inconvenience. All of them failing together is the event that the redundancy was supposed to prevent.

So the question is: given the report, what can we say about the all-fail rate? And if the members are noisy, how much data do we need to say it?

Most discussions stop at "the lower-order rates do not determine the joint distribution". That statement is true and old. It is also useless for a decision, because it does not say whether the gap is one percent or forty percent, and it does not say what to do about it.

This paper answers both. The main finding is that the difficulty is not a property of the joint distribution. It is a property of the target. A target that only looks at one member is identified no matter how little of the joint is observed. A target that looks at all m members at once needs the top order, and nothing less. Between those two ends the answer is a linear-algebra question with a closed-form dimension count.

The results come in four groups.

The first is identification. A linear target is identified exactly when its coefficient vector lies in the row space of the marginal map (Theorem 1), and the dimension of the ambiguity is a sum of products (Theorem 2). Both statements hold for any finite alphabets, including alphabets of different sizes. The binary case that motivated the problem is the special case where every size equals two.

The second is geometry. At the top observed order m − 1, the ambiguity is a single tensor direction set, so the fibre is a polytope of dimension equal to the product of (size minus one) over the members (Theorem 3). For binary members that product is one and the fibre is a line segment, with the parity vector as its direction. The width of any linear target is then a linear program over a simplex (Theorem 4), and for a single-cell target the width never exceeds two to the power one minus m, with equality characterised (Theorem 5). Targets that depend on one member only are identified even when the joint is not (Theorem 6).

The third is noise. If each member is observed through a channel, the ambiguity disappears exactly when the kernel of the channel meets the kernel of the marginal map trivially (Theorem 7). For product channels the information loss factorises, which is why noise compounds multiplicatively across members. With a small observation error there is a modulus of continuity and a minimax constant of one half (Theorem 8).

The fourth is estimation cost. When the target is a linear functional of the observed distribution, the variance is one number and the sharp minimax risk for absolute loss is sigma sqrt(2/pi) over sqrt(n) (Theorems 9 to 11). When the target is rare the rate changes to one over n, and the exact minimax for that Poisson problem is bracketed in Theorem 12. When the noise rates themselves are estimated, a second-layer term appears and there is a crossover sample size beyond which it dominates (Theorem 13). A ratio target and a rank-deficient channel close the list (Theorem 14).

One family deserves separate mention. There are distributions in which every proper group rate is exactly uniform, for every value of a parameter, while the all-fail rate moves freely. Inside that family the lower-order report carries no information at all, and yet the all-fail rate is estimable with 2^m − 1 times fewer samples than direct counting, provided the full failure vector is available. The same family is fragile: flip every label with probability one half and the parameter disappears completely. Efficiency and fragility come from the same structure, and that pairing is the part of this work we find most useful in practice.

Section 2 says what is already known and what we therefore do not claim. Section 3 fixes notation. Sections 4 to 7 give the identification and geometry. Section 8 gives noise and error. Section 9 gives estimation cost. Section 10 gives the binary parity family. Section 11 gives two extensions. Section 12 reports the checks, Section 13 the public caches, and Section 14 the limits.

---

## 2. What is already known

That marginal distributions do not determine the joint distribution is old. Fréchet [1] gave the two-dimensional bounds. Hailperin [2] showed that the best possible bounds on the probability of a Boolean function of events are the values of a linear program. Dobra and Fienberg [3] treat contingency tables under decomposable log-linear models, with cell counts as the object, which is narrower in scope than what follows and a different object. Boros and Prékopa [4] and Kwerel [5] give closed forms for the probability that at least some number of a family of events occurs, given aggregate binomial moments. Manski [6] turns such bounds into the object of statistical inference, which is the frame we adopt.

The dimension count in Theorem 2 is the degrees-of-freedom count of a hierarchical log-linear model. We state it as a theorem rather than a citation because the general-alphabet form, with different sizes per member, is what the later sections use, and because we need the exact constant.

The use of Walsh functions to diagonalise the binary marginal map is standard [8]. The local asymptotic minimax theorem used in Theorem 11 is the one in van der Vaart [10].

So what is left?

We claim four things. The general-alphabet order law with unequal sizes, stated as an orthogonal decomposition (Theorem 2). The fibre characterisation at order m − 1 as a single tensor, together with the observation that for non-binary members it is a polytope and not a segment, so that no two-minimum formula carries over (Theorem 3). The pair of estimation results, one for dense targets and one for rare targets, with explicit constants (Theorems 10 and 12). And the efficiency-fragility pairing of Section 10.

The scope of the claims is correspondingly narrow, and three of them are inherited. Sharp bounds are values of linear programs, as Hailperin showed, and we use that machinery rather than develop it. The row-space criterion of Theorem 1 is elementary linear algebra. The dimension count belongs to the log-linear literature. What is new is the general-alphabet statement with unequal sizes, the fibre characterisation, and the two estimation results with explicit constants.

### Relation to the companion preprint

The same authors have a preprint on a routing problem [9]. It asks a different question. Two models disagree on some cases, a rule switches from one to the other, and four numbers are on the table: the two error rates, their joint error rate, and the size of the disagreement set. The preprint asks how much of the switch's gain those four numbers can certify.

The two papers share only the frame. Both treat a finite distribution as partly observed, and both report an interval. Neither is a special case of the other. The preprint's interval is not derived from the order law, and no result here follows from its theorem, because the routing gain is a functional of a two-model table under an extra restriction on the disagreement set, which is not a marginal system of the kind set up in Section 3.

Nothing was reused. The preprint's 36-cell table and its label ladder do not appear here, and Section 13 is computed from a separate cache of four model checkpoints. The two papers stand on their own and can be read in either order.

---

## 3. Setting

There are m members. Member i takes values in a finite set with d(i) elements, where d(i) ≥ 2. A pattern is a tuple x = (x(1), ..., x(m)). The number of patterns is

<div align="center">

**D = d(1) d(2) ... d(m)** (1)

</div>

A distribution is a vector p with p(x) ≥ 0 and sum of p(x) over all patterns equal to 1.

For a set S of members, the S-marginal of p is the function that assigns to each tuple y on S the sum of p(x) over all patterns whose restriction to S equals y. We write q(S; y) for that value. The report gives every S-marginal for every S with at most r members, where r is the highest observed order. The report never gives an m-marginal, because that would be the joint distribution itself.

Collect the observed numbers into a vector y, and let A^{(r)} be the matrix that maps p to y. The first row of A^{(r)} is the all-ones row, corresponding to the empty set S, which reports the total mass one. The total number of numeric entries in the report is

<div align="center">

**N(m,r) = sum over S with |S| ≤ r of the product over i in S of (d(i) − 1)** (2)

</div>

The empty set contributes one. For binary members every factor is one, and N(m,r) is the sum of binomial coefficients up to r.

A target is a linear functional R(p) = sum over x of c(x) p(x). Two examples. The all-fail target has c equal to one at the single pattern where every member fails. The "member 1 is wrong" target has c equal to one on every pattern with x(1) equal to the failure label. The second example is the one that separates identification of the target from identification of the distribution.

The fibre at y is the set F^{(r)}(y) of distributions that produce the report y. It is a polytope. The width of the target at y is

<div align="center">

**W(y) = max over F^{(r)}(y) of R − min over F^{(r)}(y) of R** (3)

</div>

If W(y) equals zero the target is identified at that report, even though the distribution may not be. This distinction is the point of Theorem 1.

---

## 4. Identification

Write H(i) for the set of vectors u in R^{d(i)} whose entries sum to zero, so that H(i) has dimension d(i) − 1. For a set S of members define

<div align="center">

**V(S) = tensor product over i in S of H(i), tensored with the product over i not in S of the span of the all-ones vector** (4)

</div>

The spaces V(S) are mutually orthogonal, and they span everything.

<div align="center">

### Theorem 1 (identification)

</div>

The target R is identified at every report if and only if c lies in the row space of A^{(r)}. Equivalently, c is orthogonal to every vector in the kernel of the marginal map.

The proof is two lines. If c is in the row space then R is a fixed linear combination of the report, so it is the same at every point of the fibre. If c is not, choose a vector v in the kernel with c dot v nonzero, which exists by orthogonal decomposition, and move from any interior point of the fibre a small distance along v in both directions. Both endpoints stay in the fibre while R changes, so R is not identified.

A local version is often what a practitioner needs. Let I(y) be the set of patterns that carry positive mass somewhere in the fibre. Then R is constant on the fibre if and only if the restriction of c to I(y) lies in the row space of the correspondingly restricted marginal map. So a target can be identified at one report and not at another, and the report itself tells us which case we are in.

<div align="center">

### Theorem 2 (order law)

</div>

The kernel of A^{(r)} is the direct sum of V(S) over all S with more than r members. Consequently

<div align="center">

**dim ker A^{(r)} = sum over S with |S| > r of the product over i in S of (d(i) − 1)** (5)

</div>

<div align="center">

**rank A^{(r)} = N(m,r)** (6)

</div>

The proof has one idea. A pure tensor that varies on the members of S is killed by every marginal of order at most r exactly when S is not contained in the observed index set, because summing over a member outside S removes that factor. Summing over members inside S does not remove it, so an observed marginal of order at least |S| detects it. Hence ker A^{(r)} is spanned by the pure tensors whose support has more than r members, and these are exactly the V(S) with |S| > r. The dimension then follows from the tensor product structure, and the rank from D minus that dimension.

Two special cases are worth stating. When every member is binary, the product is one and the dimension becomes the sum of binomial coefficients above r, so the rank is the sum up to r, which reproduces the classical count. When every member has d values, the dimension is the sum over k > r of (number of k-subsets) times (d − 1) to the power k.

Theorem 2 says something a practitioner can use immediately. The report determines the distribution if and only if r reaches m. For every r below m there is a positive-dimensional set of distributions that produces exactly the same report. But Theorem 1 says the target may still be identified. The two statements are not in conflict, and confusing them is the most common error in this area.

**Corollary 1.** If the target is a sum of functions each depending on at most r members, it is identified by the order-r report.

This is the practical form. A target like "the average error rate" is a sum of one-member functions and needs only singletons. A target like "the chance that all fail" needs the top order.

---

## 5. The fibre at the top observed order

Suppose r equals m − 1. Then the kernel is the single space V(S) with S equal to the full member set, which is the tensor product of all the H(i). Its dimension is

<div align="center">

**K = product over i of (d(i) − 1)** (7)

</div>

Choose an orthonormal basis of that space and arrange it as the columns of a matrix B with D rows and K columns. Every point of the fibre can be written as

<div align="center">

**p(t) = p0 + B t, with p0 + B t ≥ 0** (8)

</div>

for a vector t in R^K, and conversely.

<div align="center">

### Theorem 3 (shape of the fibre)

</div>

At order m − 1 the fibre is the image of the polytope defined by the nonnegativity constraints in (8). Its dimension is K. When every member is binary, K equals one, the fibre is a line segment, and its direction is the parity vector, whose entry at pattern x is (−1) to the power of the number of failed members.

When some member has more than two values, K exceeds one and the fibre is a genuine polytope, not a segment. In that case there is no formula of the form "the smallest even-weight mass plus the smallest odd-weight mass". We verified this concretely: for two members with three values each, K is four; for two members with sizes three and two, K is two.

The message of Theorem 3 is a warning. The binary case is unusually simple, and a formula derived there will not carry over to a report with three-level labels. The correct general object is a linear program in K variables.

---

## 6. Widths

By Theorem 3 the width is a linear program. Define the feasible set of parameters T(y) as the set of t with p0 + B t ≥ 0.

<div align="center">

### Theorem 4 (width as a linear program)

</div>

<div align="center">

**W(y) = max over T(y) of (B-transpose c) dot t − min over T(y) of (B-transpose c) dot t** (9)

</div>

The inner products can be computed once and stored, so the cost of the width is the cost of one linear program with K variables and D constraints. This is what the accompanying code does.

A useful special case: if the coefficient vector c depends on at most r members, then by Corollary 1 the width is zero, and the linear program in (9) returns a constant objective.

<div align="center">

### Theorem 5 (single-pattern width)

</div>

Let the target be the probability of one fixed pattern. Then for every r below m the width is at most two to the power one minus m, and this bound is attained.

The bound follows by reducing to the binary case. For each member define the indicator of the event that member i takes its target value, and observe that the feasible set of the original problem injects into the feasible set of the binary problem, which has only m variables. The binary width is two to the power one minus m, so the original width cannot exceed it.

Attainment needs a construction, not just an inequality: put the mass on the sub-cube of patterns that agree with the target on a chosen subset, and split it uniformly inside each parity class of that sub-cube. Then all proper marginals take their maximum-entropy values while the single-pattern probability moves across the full range.

Two cautions. The bound is a global bound: it says no report can do worse, not that every report does as badly. And it is a bound for the binary reduction. Passing to the binary reduction loses information, so the width of the reduction can exceed the width of the original problem; the inequality that survives is the one stated.

![Width of the all-fail target against the observed order](figures/fig1_gap_vs_order.png)

**Figure 1.** Left: one four-member distribution, width at orders one, two and three. Right: the uniform binary law, where the width halves at every order. The halving on the right is a property of the uniform law, not of the problem.

<div align="center">

### Theorem 6 (additive targets)

</div>

If c is a sum of terms each depending on at most r members, then R is identified by the order-r report, even though the distribution is not.

This is Corollary 1 restated as a theorem because it is the single most useful consequence of the framework. A team that reports per-member and per-pair error rates can certify any target built from those rates. It cannot certify a target that needs a higher interaction, and no amount of reweighting the lower-order rates will change that.

---

## 7. Observation noise

Suppose the true pattern is x but we observe a corrupted version. The corruption is a channel T, a matrix with D rows and D columns whose columns sum to one, so that the observed distribution is

<div align="center">

**q = T p** (10)

</div>

and the report is A^{(r)} q rather than A^{(r)} p.

<div align="center">

### Theorem 7 (when noise destroys everything)

</div>

The full ambiguity about p disappears if and only if the kernel of T and the kernel of A^{(r)} meet only at zero. A single target c is identified if and only if c is orthogonal to that intersection.

The proof is the rank-nullity theorem applied to the composite map. The interest is in the product case. If T is a tensor product of per-member channels T(i), and if each T(i) restricted to H(i) is invertible, then T restricted to V(S) is the tensor product of those restrictions, and

<div align="center">

**smallest singular value of T on V(S) = product over i in S of the smallest singular value of T(i) on H(i)** (11)

</div>

Three consequences follow. Information is lost multiplicatively across members, not additively. If one member's channel is singular on its contrast space, the highest-order direction is partly erased, no matter how clean the other members are. And if one member's channel is uninformative on that space, the highest-order direction is erased entirely.

The binary flip channel is the case where each contrast space has dimension one. There the factor is one minus twice the flip probability, and a flip probability of one half gives a factor of zero. This is why the parity family of Section 10 collapses completely under symmetric noise: not that estimation becomes expensive, but that the parameter ceases to exist.

<div align="center">

### Theorem 8 (small observation error)

</div>

Let the report be observed with additive error bounded by eta in the supremum norm. Define

<div align="center">

**omega(a) = sup of |c dot (p − p')| over pairs with |A(p − p')| at most a** (12)

</div>

Then omega is the value of a convex program with a dual form, the worst-case width over all reports is twice the distance from c to the span of the observed functions, and under a deterministic error bound the minimax risk for absolute loss is exactly one half of omega at twice the error, attained by the midpoint of the interval.

So a bounded error costs at most a bounded amount, with an explicit constant. What it does not do is shrink with the number of members: the constant is a property of the target and the observation map, not of the sample size. That is the same phenomenon as in Theorem 2, seen through a different lens.

---

## 8. Estimation cost for dense targets

Now suppose the report is estimated from n independent samples, and the target can be written as a linear functional of the observed distribution. There is always a coefficient vector beta with

<div align="center">

**R = beta dot q, and beta = (T-inverse)-transpose c** (13)

</div>

when T is invertible, and more generally beta is any vector satisfying the displayed identity on the range of T. The plug-in estimate is the average of beta over the sample.

<div align="center">

### Theorem 9 (variance and sample size)

</div>

The plug-in estimate is unbiased, its variance is

<div align="center">

**variance = (1/n) times (sum over x of q(x) beta(x)^2 − R^2)** (14)

</div>

and Hoeffding and Bernstein give the sample sizes needed for a given accuracy and confidence. If the target factorises over members, the coefficient vector factorises as well, and the variance is

<div align="center">

**sum over x of q(x) beta(x)^2 − R^2 = product over i of (expected value of beta(i)^2) − R^2** (15)

</div>

provided the observed members are independent. The proviso matters: independent noise does not make the observed members independent, because the latent distribution p may correlate them. When p factorises, (15) holds; in general the first form is the correct one.

For a binary flip channel with rate e(i), the per-member factor in (15) is

<div align="center">

**amplification(i) = (e(i)^2 + (1 − e(i))^2) / (2 (1 − 2 e(i))^2)** (16)

</div>

For small e this is approximately one plus twice e. We emphasise the factor because a natural guess, one plus four e, is wrong by a factor of two in the exponent.

<div align="center">

### Theorem 10 (sharp constant)

</div>

For absolute loss, with a bounded local neighbourhood,

<div align="center">

**limit as n grows of the square root of n times the minimax risk = sigma times the square root of two over pi** (17)

</div>

where sigma is the standard deviation in (14). For squared loss the limit of n times the minimax risk is sigma squared.

The argument has three steps. First, the model is locally asymptotically normal: a perturbation of size one over the square root of n produces a log-likelihood ratio that is linear in the perturbation minus half its norm, and the tangent space coincides with the set of zero-sum vectors because the channel preserves total mass. Second, the limiting experiment is a Gaussian shift, and the one-dimensional projection that matters is the observation of beta dot Y. Third, in that one-dimensional problem the minimax risk for absolute loss is exactly sigma times the square root of two over pi: the linear estimator attains it, and a Gaussian prior with growing variance pushes the Bayes risk up to the same value.

The step from the one-dimensional problem back to the full experiment is the one that needs care, and it is a two-sided argument. On one side, the sub-model generated by the direction beta carries the full information about the scalar parameter, so its observations form a sufficient statistic. On the other side, any estimator in the full experiment can be averaged over the residual coordinate, and convexity of absolute loss says the averaged estimator is no worse. So the two minimax risks are equal, not merely ordered.

<div align="center">

### Theorem 11 (why the local neighbourhood is needed)

</div>

The statement in Theorem 10 is about a shrinking neighbourhood, and the neighbourhood has to shrink. Over a fixed neighbourhood, the width of Theorem 8 enters and the constant changes. The supremum over the shrinking neighbourhood is controlled uniformly in n, with a correction of order (M + 1) over the square root of n for a neighbourhood of radius M over the square root of n, so the limit is unaffected.

We checked this uniformity numerically. With three outcomes, a particular q and a particular c, the value of sigma is 0.781025, the scaled risk at n equal to 80 is 0.622584 against the predicted 0.623168, and the excess over the ball falls with n: 0.182227, 0.129141 and 0.089669 for n equal to 20, 40 and 80 at radius M equal to one. The largest excess relative to the bound three (M+1) over the square root of n is 0.335477.

---

## 9. Rare targets

The previous section assumed the target is dense: beta is bounded and the variance is of constant order. When the target is the probability of a specific pattern that almost never occurs, that assumption fails.

<div align="center">

### Theorem 12 (rare targets)

</div>

Suppose the target pattern has probability theta over n, with theta bounded. Then the count of that pattern converges to a Poisson variable with mean theta, the risk of the natural estimator is of order one over n rather than one over the square root of n, and the two-point method gives a lower bound

<div align="center">

**infimum over estimators of the supremum risk ≥ (theta / 2) times exp(−theta), for theta at most M** (18)

</div>

which is largest at theta equal to one, where it equals one over two e.

The two-point argument uses the pair of hypotheses theta equal to zero and theta equal to theta, whose total variation distance is one minus exp(−theta). For finite n the binomial version replaces exp(−theta) by (1 − theta over n) to the power n, and the bound must carry the condition that M is at least one, since otherwise the maximum is not attained at theta equal to one.

The bound in (18) is a lower bound and nothing more, and it is loose. To see how loose, we bracketed the true minimax value on the interval from zero to five, on a grid of two hundred points, with the Poisson family truncated at forty. The lower end is the Bayes risk of the least favourable prior we could find, computed with the exact posterior median as the action; the upper end is the worst-case risk of that same Bayes rule. The bracket is

<div align="center">

**0.888769 ≤ minimax ≤ 1.025000** (19)

</div>

so the true value is at least 4.83 times the two-point bound of 0.183940. The two-point method gets the order right and the constant wrong by a factor of five. For comparison, the plug-in estimator has worst-case risk 1.754674 and risk 0.735759 at theta equal to one, which is another reminder that a risk at one point is not a minimax risk.

The practical reading is this. A team that wants to certify the probability of a specific rare failure pattern is not in the regime of Theorem 10. The rate is one over n, and the constant is a Poisson constant, not a Gaussian one. Both facts change the budget, and neither is visible from the dense analysis.

---

## 10. When the noise rates are themselves estimated

Theorems 9 to 12 assume the noise rates are known. In deployment they are estimated on a validation set, so the plug-in rule uses an estimated channel, and a second layer of error appears.

<div align="center">

### Theorem 13 (second-layer error)

</div>

Two things must be separated. The validation set gives one error vector per validation object, and the covariance of that vector is what enters. It is not the covariance of a latent class. If the error vector has mean e, then

<div align="center">

**V(i, i) = expected value of e(i)(1 − e(i)) + variance of e(i), and V(i, j) = covariance of e(i) and e(j) for i not equal to j** (20)

</div>

The first piece on the diagonal is the binomial part. Leaving it out is easy and it makes the second term much too small; we did leave it out once and the formula then missed the truth by a factor of two.

With V written that way, and with the audit sample and the validation sample independent, the variance splits exactly:

<div align="center">

**variance of R-hat = (1 / n) times expected value of beta(eta-hat)-transpose M beta(eta-hat), plus the variance of f(eta-hat)** (21)

</div>

where M = diag(q) − q q-transpose and f(v) = beta(v)-transpose q. This is an identity, not an approximation. Expanding both pieces to second order gives

<div align="center">

**total variance = sigma squared over n + g-transpose V g over mv + D over mv squared + c1 over (n mv)** (22)

</div>

with D equal to half the trace of (H V) squared plus a quarter of the square of the trace of H V, and c1 equal to the trace of J-transpose M J V plus beta-transpose M applied to the expected Hessian of beta. Here g is the gradient of f, H its Hessian, and J the derivative of beta with respect to the rate vector. The first two terms are the formula used in practice; the last two are what it drops.

So the relative shortfall of the first-order formula is the ratio of the two groups:

<div align="center">

**epsilon = (D over mv squared + c1 over (n mv)) / (sigma squared over n + g-transpose V g over mv)** (23)

</div>

Epsilon is computable. The derivatives are evaluated at the estimated rate and V comes from the validation set, so no ground truth is needed. **This replaces a rule about how large mv has to be with a number that can be checked.** Epsilon is a lower bound on the shortfall, because the third-order terms are of the same order with larger constants.

We measured it on the two-member all-fail example, with rates 0.3, n equal to 4000 and mv equal to 200. With the binomial part included, the first-order formula gives 0.001480 against an exact 0.001909 in the independent design, 22.5 percent low, and 0.001761 against 0.002520 in the correlated design, 30.1 percent low. Adding the second-order terms gives 0.001673 and 0.002042, which is 87.6 and 81.0 percent of the exact value. Epsilon is 0.107019 and 0.129176, so it understates the shortfall by roughly a factor of two and never overstates it.

Two cautions belong here. The derivative in the second term is the sensitivity of the reported number to a wrong rate with the observed distribution held fixed. It is not a path of data-generating models: with p fixed, a change of channel moves q but leaves R = c-transpose p untouched, so there is nothing to differentiate along. There is a second reading worth separating. Suppose the assumed rate must also be admissible, so that the implied distribution is a probability vector. Then only part of the range survives. In the same example an unrestricted sweep produces a bias up to 54.45 times R, while on the admissible part the worst bias is 0.115104, smaller by a factor of 473.049774.

There is still a crossover, but it is a statement about the first two terms only. With two members, rates 0.10 and 0.20, the all-fail target, n equal to 500 and mv equal to 200, the first term is 0.000684 and the second is 0.000050, so the ratio of the second to the first is 0.073589, and the simulated total variance is 0.000742 against a prediction of 0.000735. The two terms are equal when

<div align="center">

**n-star = sigma squared over (g-transpose V g) = 6794.482758** (24)

</div>

and at that point the ratio of total variance to sampling variance alone is 2.080868, as it must be when the two terms are equal.

Two lessons. The intuition that estimating the noise rate immediately dominates is wrong at moderate sample sizes, and the crossover can be thousands of samples away. And past n-star more audit samples buy almost nothing, so the budget should move to the validation set. Read that rule together with epsilon: when epsilon is not small, buying validation data is the only thing that helps.

---

## 11. The binary parity family

Return to binary members and to the all-fail target. Among all distributions with a given all-fail rate, the one that makes the proper marginals as uniform as possible is the parity family

<div align="center">

**p(theta; z) = (1 + theta w(z)) / 2^m, with w(z) = (−1) to the power of the number of failed members** (25)

</div>

for theta strictly between minus one and one.

This family has a property that looks impossible at first. Every proper marginal is exactly uniform, for every value of theta. The report of order m − 1 is therefore identical for every member of the family, and it carries no information about theta at all. Yet the all-fail rate, which is (1 + (−1)^m theta) over 2^m, moves freely.

So the report says nothing, and yet the target is estimable. The reason is that the target is a function of the full failure vector, and the parity vector is exactly the direction in which the family moves. Estimating theta by projecting on the parity direction, rather than by counting the all-fail event, reduces the variance by a factor of

<div align="center">

**2^m − 1** (26)

</div>

at theta equal to zero, and the same factor appears in the Fisher information. We verified the factor for m from two to six: 3, 7, 15, 31 and 63. The estimator is also the Rao–Blackwell improvement of the naive count [7], since the conditional expectation of the indicator given the parity statistic is a linear function of that statistic.

The fragility is equally sharp. If each label is flipped independently with probability one half, the factor multiplying theta in (22) acquires a multiplier equal to the product over members of one minus twice the flip probability. That product is zero as soon as any single flip probability equals one half. In that case the observed distribution is uniform for every theta, and no amount of data recovers the parameter. This is not a statement that estimation is expensive. It is a statement that the parameter no longer exists.

So the same tensor structure that gives exponential efficiency gives exponential fragility. A team that plans to use the full failure vector to certify an all-fail rate should check the noise level of every member first, because one uninformative member destroys the whole construction.

The theory also says where the family sits. It is the extreme point of the fibre in the direction that maximises the target's spread, which is why it is the natural worst case for any procedure that only sees lower-order data. And it is the reason the bound of Theorem 5 is attained: uniform mass inside each parity class is exactly the boundary case.

![Efficiency and fragility of the parity family](figures/fig2_efficiency_fragility.png)

**Figure 2.** Left: the variance reduction against the number of members. Right: the information factor under symmetric label noise, which reaches zero when any member's flip probability reaches one half.

---

## 12. Two extensions

<div align="center">

### Theorem 14 (ratio targets and deficient channels)

</div>

Suppose the target is a ratio of two linear functionals, as happens for a conditional error rate. Write the numerator and denominator coefficient vectors as u and v, and set a equal to T-inverse-transpose u and b equal to T-inverse-transpose v. Then the target equals the ratio of a dot q to b dot q, and the delta method gives variance equal to the average of g(x)^2, where g is (a − R b) divided by b dot q. Using u and v directly instead of a and b estimates a different quantity whenever the channel is not the identity, and the error is first order in the channel's departure from the identity.

When the channel is rank deficient, the adequate object is not the Moore–Penrose inverse alone. A finite pseudo-inverse exists for every coefficient vector, so the finiteness of the quadratic form is not a certificate of anything. The correct test is prior: the coefficient vector must lie in the range of the transpose of the channel, so that the constraint set is nonempty. Only then does the quadratic form equal the variance of an estimator. We verified that the constraint is violated, with residual 0.810437, in a case where the quadratic form still takes a finite positive value.

A second caution concerns geometry. The image of the simplex under a deficient channel is a polytope inside the simplex, and it need not be a face of the simplex. We give an explicit example: a three-by-three channel of rank two whose image is the segment between two points, one of which is a vertex of that segment with all coordinates strictly positive. At that point the tangent cone is a half line, not a linear space. So "the distribution is on the boundary" does not mean "some coordinate is zero", and an argument that assumes the two are the same will be wrong.

---

## 13. What the checks show

The repository contains twelve scripts and their outputs. Each script writes a machine-readable file, and every number quoted in this paper appears in one of those files. The file names carry version tags; the table uses descriptive names so that the text stays readable, and PROVENANCE.md gives the correspondence. The first four sit in `verify/` and cover the distribution theory; the rest sit in `verify/extra/` and cover the estimation theory.

<div align="center">

<table>
<tr style="background:lightgrey"><th>Script</th><th>What it checks</th><th>Checks</th></tr>
<tr><td>fibre</td><td>binary fibre, closed-form width against linear programming</td><td>63</td></tr>
<tr><td>parity</td><td>parity family, efficiency factor, noise collapse</td><td>63</td></tr>
<tr><td>figures</td><td>the two figures of this paper</td><td>10</td></tr>
<tr><td>caches</td><td>widths recomputed from three public caches</td><td>12</td></tr>
<tr><td>uniformity</td><td>uniformity of the local bound, and a channel whose image is not a face</td><td>10</td></tr>
<tr><td>poisson bracket</td><td>the bracket for the Poisson minimax problem</td><td>3</td></tr>
<tr><td>crossover</td><td>the second-layer variance and its crossover point</td><td>11</td></tr>
<tr><td>additive boundary</td><td>boundary of the additive rule, and two negative controls</td><td>10</td></tr>
<tr><td>sharp constant</td><td>the sharp constant against a prior-averaged lower bound</td><td>12</td></tr>
<tr><td>rank-deficient channel</td><td>a rank-deficient channel: identifiability, and why a pseudo-inverse is not a certificate</td><td>17</td></tr>
<tr><td>ratio target</td><td>ratio targets after the inverse-channel transform</td><td>11</td></tr>
<tr><td>admissibility</td><td>what the rate axis means, and admissibility of an assumed rate</td><td>9</td></tr>
<tr><td>second order</td><td>the second-order expansion and the epsilon criterion</td><td>4</td></tr>
</table>

</div>

Two of the checks are worth describing because they show where a condition bites.

The first is the boundary of the additive rule. For three binary members the target "the sum of the three pairwise both-fail indicators" is a sum of two-member functions. At order two its width is zero, as Corollary 1 predicts; at order one the width is 0.940000. The same holds with three-valued members: a target on one member has width zero at order one, while the target on one specific pair of values has width 0.360000. So the rule is exactly as sharp as stated, and dropping one order loses everything.

The second is a negative control for the variance formula. With two members, an identity channel and the all-fail target, the factorised formula gives 0.187500 when the observed members are independent, which matches the exact variance 0.187500. When the members are correlated, with the same marginals, the exact variance is 0.240000 while the factorised formula gives 0.090000. The proviso in Theorem 9 is therefore not decoration.

The binary width check compares the closed form with an independent linear program at six random distributions for each of three sizes, and the largest discrepancy is below one part in ten to the tenth. For one four-member distribution the widths at orders one, two and three are 0.349781, 0.111652 and 0.042795, and the closed form for the gap gives 0.042794734. For the uniform binary law the widths at orders two to five are 0.5, 0.25, 0.125 and 0.0625, so the halving is exact there; the paper's point is that this halving is a property of the uniform law and not of the problem.

The general-alphabet checks are separate and larger. The rank formula and the kernel dimension are confirmed for seven combinations of member sizes and orders, with the worst gap between the formula and the computed rank equal to zero to machine precision. The fibre at order m − 1 is confirmed to have dimension equal to the product of (size minus one), and the linear program in the parameter space is confirmed to give the same width as the linear program in the probability space.

The estimation checks confirm the variance formula against simulation, confirm the sharp constant 0.466665848 for a particular configuration against the predicted sigma sqrt(2/pi), and confirm that the two-point bound for the Poisson problem understates the truth by a factor of 4.83.

A word on what these checks are not. They are checks of implementation and of finite instances. They do not prove any theorem, and a passing check means the code agrees with the formula on the cases tried, not that the formula is true. Where a proof in this paper has a gap, the gap is stated in the text rather than hidden behind a passing test.

---

## 14. Public caches

The theory is about distributions. To see what it says about real numbers we used three public caches of predictions: two colorectal collections and one patch collection from a public medical benchmark, each with four frozen models and about seven thousand or nine thousand patches per collection.

For each collection we formed the sixteen cells of the joint failure pattern, took the observed report of order r, and computed the sharp width of the all-fail target. The results are in the table. The second column is the empirical all-fail rate; the third is the rate the independent model would give; the ratio in the fourth column is large only because the independent model is wrong, and it is not a ranking of dependence strength.

<div align="center">

<table>
<tr style="background:lightgrey"><th>Collection</th><th>All-fail rate</th><th>Independent baseline</th><th>Ratio</th><th>Width, order 1</th><th>Width, order 2</th></tr>
<tr><td>patch collection</td><td>0.005292</td><td>0.000007</td><td>784.777497</td><td>0.015599</td><td>0.009331</td></tr>
<tr><td>colorectal A</td><td>0.005556</td><td>0.000008</td><td>697.130090</td><td>0.013000</td><td>0.007667</td></tr>
<tr><td>colorectal B</td><td>0.001114</td><td>0.000000</td><td>5277.742429</td><td>0.003621</td><td>0.001811</td></tr>
</table>

</div>

Three readings. First, the widths are large compared with the rates themselves, which is the practical form of Theorem 5: a report of order two leaves most of the all-fail probability undetermined. Second, the width at order three drops sharply but does not vanish, which is the prediction of Theorem 3 for four members. Third, in one collection the odd parity class contains an empty cell while the even class does not, so the closed-form gap does not vanish there; the checks confirm that the gap vanishes exactly when both classes contain an empty cell.

We did not test the dynamic extension on these caches. The reason is stated plainly: we did not define the transition kernel, and without a definition the dynamic statement is not testable.

---

## 15. Limits

Three limits are worth stating.

The first is about the rate. Theorem 10 is asymptotic. The neighbourhood has to shrink, and the correction is of order one over the square root of n. For small n the finite-sample behaviour is closer to what Theorem 8 gives, and a practitioner with a few hundred cases should use the bounded-error bound rather than the asymptotic constant.

The second is about the rare regime. Theorem 12 gives a lower bound that is loose by a factor of five in the case we computed, and the exact minimax for the Poisson problem is not known to us in closed form. The bracket in (19) is numerical.

The third is about the model. Everything here assumes the report is exact and the channel is known up to a parametric form. Real reports have rounding, selection, and missing cells. The framework can absorb each of these as another layer in the style of Theorem 13, but we have only carried out the layer for noise-rate estimation.

A fourth, less formal limit. The results say what lower-order reports cannot certify. They do not say that a team should collect the full failure vector. That is a cost question, and the answer depends on how many members there are, how noisy each one is, and what the decision is worth. What the results do say is that the marginal value of going from order r to order r plus one is not smooth: for targets that need the top order, all of the value arrives at the last step.

---

## Declarations

**Funding.** This research received no external funding.

**Author contributions.** Xiaoan Liu carried out the theoretical derivation and the numerical verification, and wrote the manuscript. Yuemin Xu supervised the work and had overall control of the research.

**Use of AI tools.** DeepSeek-V4.1-Flash was used for language polishing. Programs written by the authors were used to check that every number in the manuscript matches the corresponding output file. ChatGPT 6 Astra was used to review the experimental design and to suggest lines of argument for the mathematical derivations. All derivations were re-checked by the authors, and the final content is the authors' responsibility.

**Data availability.** The three prediction caches and the verification scripts are in this repository. The scripts regenerate every table entry and every figure in this paper.

**Competing interests.** The authors declare no competing interests.

---

## References

[1] Fréchet, M. (1951). Sur les tableaux de corrélation dont les marges sont données. *Annales de l'Université de Lyon, Section A*, 3e série, 14, 53–77.

[2] Hailperin, T. (1965). Best possible inequalities for the probability of a logical function of events. *American Mathematical Monthly*, 72(4), 343–359.

[3] Dobra, A., & Fienberg, S. E. (2000). Bounds for cell entries in contingency tables given marginal totals and decomposable graphs. *Proceedings of the National Academy of Sciences*, 97(22), 11885–11892. https://doi.org/10.1073/pnas.97.22.11885

[4] Boros, E., & Prékopa, A. (1989). Closed form two-sided bounds for probabilities that at least r and exactly r out of n events occur. *Mathematics of Operations Research*, 14(2), 317–342.

[5] Kwerel, S. M. (1975). Most stringent bounds on aggregated probabilities of partially specified dependent probability systems. *Advances in Applied Probability*, 7(2), 431–448. https://doi.org/10.1017/S000186780004605X

[6] Manski, C. F. (2003). *Partial Identification of Probability Distributions*. Springer. https://doi.org/10.1007/b97478

[7] Lehmann, E. L., & Casella, G. (1998). *Theory of Point Estimation* (2nd ed.). Springer.

[8] Walsh, J. L. (1923). A closed set of normal orthogonal functions. *American Journal of Mathematics*, 45(1), 5–24.

[9] Liu, X., & Xu, Y. (2026). Certifying routing gain under partial identification: sharp intervals, finite-label audits, and a linear-program lower bound. Preprint.

[10] van der Vaart, A. W. (1998). *Asymptotic Statistics*. Cambridge University Press.
