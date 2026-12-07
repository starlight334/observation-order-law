# Marginal Data Cannot Certify High-Order Failure: Sharp Bounds, an Order Law, and the Cost of Estimation

Xiaoan Liu<sup>1</sup>, Yuemin Xu<sup>1,\*</sup>

<sup>1</sup> School of Basic Medical Sciences, Gansu Medical College, Pingliang, Gansu, China

<sup>\*</sup> Correspondence: jizhuwodeshe@163.com

ORCID: Xiaoan Liu 0009-0009-2516-7476; Yuemin Xu 0009-0000-3779-1772

---

## Abstract

A team runs m models, or m checks, on the same case. The report gives the failure rate of every single member, every pair, and often every triple. The number the team needs is the chance that all m fail at once. We ask how much the report can say about that number, and we allow each member to take any finite number of values, not just right and wrong.

The answer takes the same shape whatever the alphabet sizes are. Take a target that is linear in the joint distribution. Three things happen. First, the target is identified exactly when its coefficient vector lies in the row space of the marginal map, so the question is one linear-algebra test and not a bound computation. Second, the joint distribution is not identified unless the highest observed order reaches m, and the dimension of what is missing is a sum of products of (size minus one) over the unobserved orders. Third, at the top observed order m - 1 the missing directions form a single tensor. The fibre is then a polytope, and its dimension is the product of (size minus one). For binary members it shrinks to a line segment along the parity vector, and the width has a closed form.

We then ask what it costs to estimate the target when every member is noisy. Write the target as a linear functional of the observed distribution. The variance is then one number, and the sharp minimax risk for absolute loss is sigma times the square root of two over pi, divided by the square root of n. When the target is rare, its probability is of order one over n. The rate changes to one over n, and the cost is governed by a Poisson problem whose exact minimax we bracket numerically.

Everything is checked against exact computation, and the checks are reproducible from the files in this repository. The construction needs order-two reports and nothing else, so it can be applied to a team's own predictions before any joint outcome has ever been recorded.

**Keywords:** partial identification; higher-order interaction; tensor decomposition; sharp bounds; minimax risk; shared failure

---

## 1. Introduction

A hospital runs four models on the same slide. A plant runs four safety checks on the same batch. Each member either passes or fails, or more usually returns one of a few labels. Somebody writes a report. The report contains the failure rate of each member, the rate at which each pair fails together, and sometimes the rate for each triple. One number is missing, because nobody has seen it: the rate at which all four fail at the same time.

That missing number is the one that matters. One model failing is an inconvenience. All of them failing together is the event that the redundancy was supposed to prevent.

So the question is: given the report, what can we say about the all-fail rate? And if the members are noisy, how much data do we need to say it?

Most discussions stop at "the lower-order rates do not determine the joint distribution". That statement is true and old. It is also useless for a decision, because it does not say whether the gap is one percent or forty percent, and it does not say what to do about it.

This paper answers both. The main finding is that the difficulty is not a property of the joint distribution. It is a property of the target. A target that only looks at one member is identified no matter how little of the joint is observed. A target that looks at all m members at once needs the top order, and nothing less. Between those two ends the answer is a linear-algebra question with a closed-form dimension count.

The results come in four groups.

The first is identification. A linear target is identified exactly when its coefficient vector lies in the row space of the marginal map (Theorem 1), and the dimension of the ambiguity is a sum of products (Theorem 2). Both statements hold for any finite alphabets, including alphabets of different sizes. The binary case that motivated the problem is the special case where every size equals two.

The second is geometry. At the top observed order m - 1, the ambiguity is a single tensor direction set, so the fibre is a polytope of dimension equal to the product of (size minus one) over the members (Theorem 3). For binary members that product is one and the fibre is a line segment, with the parity vector as its direction. The width of any linear target is then a linear program over a simplex (Theorem 4). For a single-cell target the width is never larger than two to the power one minus m, and Theorem 5 describes when equality holds. Targets that depend on one member only are identified even when the joint is not (Theorem 6).

The third is noise. If each member is observed through a channel, the ambiguity disappears exactly when the kernel of the channel meets the kernel of the marginal map trivially (Theorem 7). For product channels the information loss factorises, which is why noise compounds multiplicatively across members. With a small observation error there is a modulus of continuity and a minimax constant of one half (Theorem 8).

The fourth is estimation cost. When the target is a linear functional of the observed distribution, the variance is one number and the sharp minimax risk for absolute loss is σ√(2/π)/√n (Theorems 9 to 11). When the target is rare the rate changes to 1/n, and the exact minimax for that Poisson problem is bracketed in Theorem 12. When the noise rates themselves are estimated, a second-layer term appears and there is a crossover sample size beyond which it dominates (Theorem 13). A ratio target and a rank-deficient channel close the list (Theorem 14).

A fifth group measures the gap rather than bounding it. On six cohorts, from 7 000 to 60 000 cases, we computed both intervals a team can face: the sharp interval from an order-two report, and the interval that would remain if every joint outcome were visible. Their ratio is the identification gap divided by sampling noise, and it is a number a team can compute before collecting anything. The ratio grows with the square root of the sample size, crosses one when the two constraints trade places, and on two of three medical cohorts already exceeds one at the sample sizes hospitals actually have. That is the practical form of the result: it says which of the two constraints is binding, and how much more data would change the answer.

One family deserves separate mention. There are distributions in which every proper group rate is exactly uniform, for every value of a parameter, while the all-fail rate moves freely. Inside that family the lower-order report carries no information at all, and yet the all-fail rate is estimable with 2ᵐ - 1 times fewer samples than direct counting, provided the full failure vector is available. The same family is fragile: flip every label with probability one half and the parameter disappears completely. Efficiency and fragility come from the same structure, and that pairing is the part of this work we find most useful in practice.

Section 2 says what is already known. Section 3 fixes notation. Sections 4 to 7 give the identification and geometry. Section 8 gives noise and error. Section 9 gives estimation cost. Section 10 gives the binary parity family. Section 11 gives two extensions. Section 12 reports the checks, Section 13 the public caches and Section 15 the sample-size study, which is where the theory meets a budget decision. Section 16 states the scope.

---

## 2. What is already known

Marginal distributions have long been known not to determine the joint one. Fréchet [1] derived the bounds in two dimensions. Hailperin [2] proved that a linear program returns the tightest bounds on how likely a Boolean function of the events is. Dobra and Fienberg [3] bound cell counts in contingency tables under decomposable log-linear models. That target is narrower than ours and is a different object. Boros and Prékopa [4] and Kwerel [5] give closed forms for how often at least some fixed number of events in a family occur, given aggregate binomial moments. Manski [6] turned such bounds into a problem of statistical inference, and we adopt that frame.

The dimension count in Theorem 2 is the degrees-of-freedom count of a hierarchical log-linear model. We state it as a theorem rather than a citation because the general-alphabet form, with different sizes per member, is what the later sections use, and because we need the exact constant.

The use of Walsh functions to diagonalise the binary marginal map is standard [8]. The local asymptotic minimax theorem used in Theorem 11 is the one in van der Vaart [10].

So what is left?

We claim four things. The general-alphabet order law with unequal sizes, stated as an orthogonal decomposition (Theorem 2). The fibre characterisation at order m - 1 as a single tensor, together with the observation that for non-binary members it is a polytope and not a segment, so that no two-minimum formula carries over (Theorem 3). The pair of estimation results, one for dense targets and one for rare targets, with explicit constants (Theorems 10 and 12). And the efficiency-fragility pairing of Section 10.

Three of the results build on known machinery. Sharp bounds are values of linear programs, as Hailperin showed, and we use that machinery rather than develop it. The row-space criterion of Theorem 1 is elementary linear algebra. The dimension count belongs to the log-linear literature. Four results are new: the general-alphabet order law with unequal sizes, the fibre characterisation at order m - 1, and the two estimation results with explicit constants.

### Relation to the companion preprint

The same authors have a preprint on a routing problem [9]. It asks a different question. Two models disagree on some cases, and a rule switches from one to the other. Four numbers are on the table: the two error rates, their joint error rate, and the size of the disagreement set. The preprint asks how much of the switch's gain those four numbers can certify.

The two papers share only the frame. Both treat a finite distribution as partly observed, and both report an interval. Neither is a special case of the other. The preprint's interval does not come from the order law, and no result here follows from its theorem. The routing gain is a functional of a two-model table, with an extra restriction on the disagreement set. That is not a marginal system of the kind set up in Section 3.

Nothing was reused. The preprint's 36-cell table and its label ladder do not appear here, and Section 13 is computed from a separate cache of four model checkpoints. The two papers stand on their own and can be read in either order.

---

## 3. Setting

There are m members. Member i takes values in a finite set with d(i) elements, where d(i) ≥ 2. A pattern is a tuple x = (x(1), ..., x(m)). The number of patterns is

$$D = d(1) d(2)\cdots d(m) \text{    }(1)$$

A distribution is a vector p with p(x) ≥ 0 and sum of p(x) over all patterns equal to 1.

For a set S of members, the S-marginal of p is the function that assigns to each tuple y on S the sum of p(x) over all patterns whose restriction to S equals y. We write q(S. Y) for that value. The report gives every S-marginal for every S with at most r members, where r is the highest observed order. The report never gives an m-marginal, because that would be the joint distribution itself.

Collect the observed numbers into a vector y, and let A(r) be the matrix that maps p to y. The first row of A(r) is the all-ones row, corresponding to the empty set S, which reports the total mass one. The total number of numeric entries in the report is

$$N(m,r)  =  \sum_{|S|\le r}   \prod_{i\in S}\bigl(d(i)-1\bigr) \text{    }(2)$$

The empty set contributes one. For binary members every factor is one, and N(m,r) is the sum of binomial coefficients up to r.

A target is a linear functional R(p) = sum over x of c(x) p(x). Two examples. The all-fail target has c equal to one at the single pattern where every member fails. The "member 1 is wrong" target has c equal to one on every pattern with x(1) equal to the failure label. The second example is the one that separates identification of the target from identification of the distribution.

The fibre at y is the set F(r)(y) of distributions that produce the report y. It is a polytope. The width of the target at y is

$$W(y)  =  \max_{p\in F^{(r)}(y)} R(p)  -  \min_{p\in F^{(r)}(y)} R(p) \text{    }(3)$$

If W(y) equals zero the target is identified at that report, even though the distribution may not be. This distinction is the point of Theorem 1.

---

## 4. Identification

Write H(i) for the set of vectors u in the d(i)-dimensional space whose entries sum to zero, so that H(i) has dimension d(i) - 1. For a set S of members define

$$V(S)  =  \otimes_{i\in S} H(i)  \otimes  \otimes_{i\notin S} \text{span}\{\mathbf{1}\} \text{    }(4)$$

The spaces V(S) are mutually orthogonal, and they span everything.

### Theorem 1 (identification)  

The proof is in Appendix A.1.

The target R is identified at every report if and only if c lies in the row space of A(r). Equivalently, c is orthogonal to every vector in the kernel of the marginal map.

The proof is two lines. If c is in the row space then R is a fixed linear combination of the report, so it is the same at every point of the fibre. If c is not, choose a vector v in the kernel with cᵀ v ≠ 0; such a vector exists by orthogonal decomposition. Move from any interior point of the fibre a small distance along v in both directions. Both endpoints stay in the fibre while R changes, so R is not identified.

A local version is often what a practitioner needs. Let I(y) be the set of patterns that carry positive mass somewhere in the fibre. Then R is constant on the fibre if and only if the restriction of c to I(y) lies in the row space of the correspondingly restricted marginal map. So a target can be identified at one report and not at another, and the report itself tells us which case we are in.

### Theorem 2 (order law)  

The proof is in Appendix A.2.

The kernel of A(r) is the direct sum of V(S) over all S with more than r members. So the dimension is

$$\text{dim}\ker A^{(r)}  =  \sum_{|S|>r}   \prod_{i\in S}\bigl(d(i)-1\bigr) \text{    }(5)$$

$$\text{rank} A^{(r)}  =  N(m,r) \text{    }(6)$$

The proof has one idea. Take a pure tensor that varies on the members of S. Every marginal of order at most r kills it exactly when S is not contained in the observed index set. The reason is that summing over a member outside S removes that factor. Summing over members inside S does not remove it, so an observed marginal of order at least |S| detects it. So ker A(r) is spanned by the pure tensors whose support has more than r members, and these are exactly the V(S) with |S| > r. The dimension then follows from the tensor product structure, and the rank from D minus that dimension.

Two special cases are worth stating. When every member is binary, the product is one and the dimension becomes the sum of binomial coefficients above r, so the rank is the sum up to r, which reproduces the classical count. When every member has d values, the dimension is the sum over k > r of (number of k-subsets) times (d - 1) to the power k.

Theorem 2 says something a practitioner can use immediately. The report determines the distribution if and only if r reaches m. For every r below m there is a positive-dimensional set of distributions that produces exactly the same report. But Theorem 1 says the target may still be identified. The two statements are not in conflict, and confusing them is the most common error in this area.

**Corollary 1.** If the target is a sum of functions each depending on at most r members, it is identified by the order-r report.

This is the practical form. A target like "the average error rate" is a sum of one-member functions and needs only singletons. A target like "the chance that all fail" needs the top order.

---

## 5. The fibre at the top observed order

Suppose r equals m - 1. Then the kernel is the single space V(S) with S equal to the full member set, which is the tensor product of all the H(i). Its dimension is

$$K  =  \prod_{i}\bigl(d(i)-1\bigr) \text{    }(7)$$

Choose an orthonormal basis of that space and arrange it as the columns of a matrix B with D rows and K columns. Every point of the fibre can be written as

$$p(t)  =  p^{0} + Bt, \qquad p^{0}+Bt  \ge  0 \text{    }(8)$$

for a vector t with K entries, and conversely.

### Theorem 3 (shape of the fibre)  

The proof is in Appendix A.3.

At order m - 1 the fibre is the image of the polytope defined by the nonnegativity constraints in (8). Its dimension is K. When every member is binary, K equals one and the fibre is a line segment. Its direction is the parity vector, whose entry at pattern x is (-1) to the power of the number of failed members.

When some member has more than two values, K is larger than one and the fibre is a genuine polytope, not a segment. In that case there is no formula of the form "the smallest even-weight mass plus the smallest odd-weight mass". We verified this concretely: for two members with three values each, K is four. For two members with sizes three and two, K is two.

The message of Theorem 3 is a warning. The binary case is unusually simple, and a formula derived there will not carry over to a report with three-level labels. The correct general object is a linear program in K variables.

---

## 6. Widths

By Theorem 3 the width is a linear program. Define the feasible set of parameters T(y) as the set of t with p0 + B t ≥ 0.

### Theorem 4 (width as a linear program)  

The proof is in Appendix A.4.

$$W(y)  =  \max_{t\in T(y)}\bigl(B^{\top}c\bigr)^{\top} t  -  \min_{t\in T(y)}\bigl(B^{\top}c\bigr)^{\top} t \text{    }(9)$$

The inner products can be computed once and stored, so the cost of the width is the cost of one linear program with K variables and D constraints. The accompanying code does exactly this.

A useful special case: if the coefficient vector c depends on at most r members, then by Corollary 1 the width is zero, and the linear program in (9) returns a constant objective.

### Theorem 5 (single-pattern width)  

The proof is in Appendix A.5.

Let the target be the probability of one fixed pattern. Then for every r below m the width is at most two to the power one minus m, and this bound is reached.

The bound follows by reducing to the binary case. For each member, define the indicator of the event that member i takes its target value. The feasible set of the original problem then injects into the feasible set of the binary problem, which has only m variables. The binary width is two to the power one minus m, so the original width cannot be larger than it.

Reaching the bound needs a construction, not just an inequality. Put the mass on the sub-cube of patterns that agree with the target on a chosen subset. Split it uniformly inside each parity class of that sub-cube. Then all proper marginals take their maximum-entropy values while the single-pattern probability moves across the full range.

Two technical points. The bound is a global bound: it says no report can do worse, not that every report does as badly. And it is a bound for the binary reduction. Passing to the binary reduction loses information, so the width of the reduction can be larger than the width of the original problem. The inequality that survives is the one stated.

Figure 1 shows the width of the all-fail target at three orders. ![Width of the all-fail target against the observed order](figures/fig1-gap-vs-order.png)

**Figure 1.** Left: one four-member distribution, width at orders one, two and three. Right: the uniform binary law, where the width halves at every order. The halving on the right is a property of the uniform law, not of the problem.

### Theorem 6 (additive targets)  

The proof is in Appendix A.13.

If c is a sum of terms each depending on at most r members, then R is identified by the order-r report, even though the distribution is not.

This is Corollary 1 restated as a theorem because it is the single most useful consequence of the framework. A team that reports per-member and per-pair error rates can certify any target built from those rates. It cannot certify a target that needs a higher interaction, and no amount of reweighting the lower-order rates will change that.

---

## 7. Observation noise

Suppose the true pattern is x but we observe a corrupted version. The corruption is a channel T, a matrix with D rows and D columns whose columns sum to one, so that the observed distribution is

$$q  =  T p \text{    }(10)$$

and the report is A(r) q rather than A(r) p.

### Theorem 7 (when noise destroys everything)  

The proof is in Appendix A.6.

The full ambiguity about p disappears if and only if the kernel of T and the kernel of A(r) meet only at zero. A single target c is identified if and only if c is orthogonal to that intersection.

The proof is the rank-nullity theorem applied to the composite map. The interest is in the product case. Suppose T is a tensor product of per-member channels T(i), and each T(i) restricted to H(i) is invertible. Then T restricted to V(S) is the tensor product of those restrictions, and

$$\sigma^{\min}\bigl(T \text{ on } V(S)\bigr)  =  \prod_{i\in S} \sigma^{\min}\bigl(T(i) \text{ on } H(i)\bigr) \text{    }(11)$$

Three consequences follow. Information is lost multiplicatively across members, not additively. If one member's channel is singular on its contrast space, the highest-order direction is partly erased, no matter how clean the other members are. And if one member's channel is uninformative on that space, the highest-order direction is erased entirely.

The binary flip channel is the case where each contrast space has dimension one. There the factor is one minus twice the flip probability, and a flip probability of one half gives a factor of zero. This is why the parity family of Section 10 collapses completely under symmetric noise: not that estimation becomes expensive, but that the parameter ceases to exist.

### Theorem 8 (small observation error)  

The proof is in Appendix A.7.

Let the report be observed with additive error bounded by eta in the supremum norm. Define

$$\omega(a)  =  \sup\bigl\{ |c^{\top}(p-p')|  :  \lVert A(p-p')\rVert \le a  \bigr\} \text{    }(12)$$

Then omega is the value of a convex program with a dual form. The worst-case width over all reports is twice the distance from c to the span of the observed functions. Under a deterministic error bound, the minimax risk for absolute loss is exactly one half of omega at twice the error, and the midpoint of the interval reaches it.

So a bounded error costs at most a bounded amount, with an explicit constant. What it does not do is shrink with the number of members: the constant is a property of the target and the observation map, not of the sample size. That is the same phenomenon as in Theorem 2, seen through a different lens.

---

## 8. Estimation cost for dense targets

Now suppose the report is estimated from n independent samples, and the target can be written as a linear functional of the observed distribution. There is always a coefficient vector beta with

$$R  =  \beta^{\top} q, \qquad \beta  =  \bigl(T^{-1}\bigr)^{\top} c \text{    }(13)$$

when T is invertible, and more usually beta is any vector satisfying the displayed identity on the range of T. The plug-in estimate is the average of beta over the sample.

### Theorem 9 (variance and sample size)  

The proof is in Appendix A.8.

The plug-in estimate is unbiased, its variance is

$$\operatorname{Var}(\hat R)  =  \frac{1}{n}\Bigl(\sum_{x}  q(x) \beta(x)^{2}  -  R^{2}\Bigr) \text{    }(14)$$

and Hoeffding and Bernstein give the sample sizes needed for a given accuracy and confidence. If the target factorises over members, the coefficient vector factorises as well, and the variance is

$$\sum_{x}  q(x) \beta(x)^{2}  -  R^{2}  =  \prod_{i} E\bigl[\beta(i)^{2}\bigr]  -  R^{2} \text{    }(15)$$

provided the observed members are independent. The proviso matters: independent noise does not make the observed members independent, because the latent distribution p may correlate them. When p factorises, (15) holds; in general the first form is the correct one.

For a binary flip channel with rate e(i), the per-member factor in (15) is

$$A(i)  =  \frac{e(i)^{2}+\bigl(1-e(i)\bigr)^{2}}{2\bigl(1-2e(i)\bigr)^{2}} \text{    }(16)$$

For small e this is about one plus twice e. We emphasise the factor because a natural guess, one plus four e, is wrong by a factor of two in the exponent.

### Theorem 10 (sharp constant)  

The proof is in Appendix A.9.

For absolute loss, with a bounded local neighbourhood,

$$\lim_{n\to\infty} \sqrt{n}  \inf_{\hat R} \sup_{q'}  E\bigl|\hat R - R(q')\bigr|  =  \sigma\sqrt{2/\pi} \text{    }(17)$$

where sigma is the standard deviation in (14). For squared loss the limit of n times the minimax risk is σ².

The argument has three steps. First, the model is locally asymptotically normal. A perturbation of size one over the square root of n gives a log-likelihood ratio that is linear in the perturbation, minus half its norm. The tangent space is the set of zero-sum vectors, because the channel keeps total mass. Second, the limiting experiment is a Gaussian shift, and the one-dimensional projection that matters is the observation of βᵀ Y. Third, in that one-dimensional problem the minimax risk for absolute loss is exactly σ√(2/π): the linear estimator attains it, and a Gaussian prior with growing variance pushes the Bayes risk up to the same value.

The step from the one-dimensional problem back to the full experiment is the one that needs care, and it is a two-sided argument. On one side, a submodel generated by the direction beta carries the full information about the scalar parameter, so its observations form a enough statistic. On the other side, any estimator in the full experiment can be averaged over the residual coordinate, and convexity of absolute loss says the averaged estimator is no worse. So the two minimax risks are equal, not merely ordered.

### Theorem 11 (why the local neighbourhood is needed)  

The proof is in Appendix A.14.

The statement in Theorem 10 is about a shrinking neighbourhood, and the neighbourhood has to shrink. Over a fixed neighbourhood, the width of Theorem 8 enters and the constant changes. The supremum over the shrinking neighbourhood is controlled uniformly in n. For a neighbourhood of radius M over the square root of n, the correction is of order (M + 1) over the square root of n, so the limit does not change.

We checked this uniformity numerically. Three outcomes, one choice of q and one choice of c give sigma equal to 0.781025. The scaled risk at n equal to 80 is 0.622584, against a predicted 0.623168. The excess over the ball falls as n grows: 0.182227, 0.129141 and 0.089669 at n equal to 20, 40 and 80, with radius M equal to one. The largest excess relative to the bound three (M+1) over the square root of n is 0.335477.

---

## 9. Rare targets

The previous section assumed the target is dense: beta is bounded and the variance is of constant order. When the target is the probability of a specific pattern that almost never occurs, that assumption fails.

### Theorem 12 (rare targets)  

The proof is in Appendix A.10.

Suppose the target pattern has probability θ/n, with θ bounded. Then the count of that pattern becomes Poisson with mean θ. The natural estimator has risk of order 1/n, not 1/√n. The two-point method then gives a lower bound

$$\inf_{\hat\theta} \sup_{\theta\le M}  E\bigl|\hat\theta-\theta\bigr|  \ge  \frac{\theta}{2} e^{-\theta} \text{    }(18)$$

which is largest at theta equal to one, where it equals one over two e.

The two-point argument uses the pair of hypotheses θ = 0 and θ = θ₁, whose total variation distance is 1 - exp(-θ). For finite n the binomial version replaces exp(-θ) by (1 - θ/n)ⁿ, and the bound must carry the condition that M is at least one, since otherwise the maximum is not reached at θ = 1.

The bound in (18) is a lower bound and nothing more. What it gets wrong is not a constant but the order. The two-point value sits near 0.18 whatever the problem, while the minimax value grows with the cap: the larger the worst admissible rate, the larger the risk, and it grows like the square root of that cap.

$$V(M)  =  \sqrt{\frac{2M}{\pi}} \bigl(1+o(1)\bigr) \text{    }(19)$$

Two lines give it. Above, the rule that reports the count has risk E|N − θ| at mean θ, and that risk is sqrt(2θ/π) up to a factor that tends to one as θ grows, so the sup over θ ≤ M is at most sqrt(2M/π) up to lower order. Below, at an interior rate θ = M t the Poisson family is locally asymptotically normal with variance θ, and the set of rates that cannot be told apart from it has width of order the square root of M, which grows without bound; the limit experiment is then the Gaussian shift on the whole line, whose minimax risk for absolute loss is the Gaussian constant 0.797885 times its standard deviation. Pushing t to one makes the two sides meet.

So the constant is 0.797885 in units of the square root of the cap, not 0.183940. At a cap of five the two differ by a factor of about ten, and the factor grows with the cap, so no better constant could rescue the two-point value: it has the wrong shape.

The value at a finite cap is still open, and where the difficulty sits is worth stating precisely. The optimiser puts an atom of mass 0.221053 at the cap, but deleting that atom costs three parts in a thousand of the value (0.627378 to 0.625096 at a cap of three, 0.888394 to 0.885540 at a cap of five), and deleting both end atoms costs about the same, so the boundary is decoration rather than the difficulty. What does carry the value is that the optimum has to spread out. Over every pair of rates and every weight, the best two-point prior reaches 0.485198 at a cap of three and 0.642844 at a cap of five, which is 77.3 and 72.4 per cent of the game value; the pairs it prefers are the cap against a mid-range rate. A two-point prior therefore leaves a quarter of the value on the table, which is why the closed form available in the binary case has no direct analogue here. Solving that game by exponentiated gradient, and paying for the grid and the count cap with the bound of Appendix A, gives V(M)/sqrt(M) equal to 0.337889, 0.362217, 0.397302 and 0.445013 at caps two, three, five and ten.  The sequence rises toward the constant from below, which is what a boundary effect of order one over the square root of M would do. Both statements about shape were recomputed on grids of 0.05, 0.025 and 0.0125: the scaled value at a cap of five moves by 0.000373 across them and the two-point share by 0.000663, both inside the discretisation correction the bracket already carries, and the ordering against a cap of three holds on all three. A certificate run, which averages the rules played rather than keeping the last one, brackets the value itself rather than only bounding it from below: 0.633345 to 0.644257 at a cap of three and 0.891628 to 0.900000 at a cap of five, widths 0.050912 and 0.068372. The same two brackets were 0.112622 and 0.111606 wide when only one side was estimated, so most of what looked like uncertainty in the value was the search.

The practical reading changes with this. A team that wants to certify the probability of a specific rare pattern pays a Poisson price, and the price is set by the largest rate it is willing to certify rather than by the rate it happens to observe. Certifying a claim an order of magnitude rarer than the observed count is not a matter of more cases; it is a different problem.

---

## 10. When the noise rates are themselves estimated

Theorems 9 to 12 assume the noise rates are known. In deployment they are estimated on a validation set, so the plug-in rule uses an estimated channel, and a second layer of error appears.

### Theorem 13 (second-layer error)  

The proof is in Appendix A.11.

Two things must be separated. The validation set gives one error vector per validation object, and the covariance of that vector is what enters. It is not the covariance of a latent class. If the error vector has mean e, then

$$V(i,i)  =  E\bigl[e(i)\bigl(1-e(i)\bigr)\bigr] + \operatorname{Var}\bigl[e(i)\bigr], \qquad V(i,j)  =  \operatorname{Cov}\bigl[e(i),e(j)\bigr]   (i\ne j) \text{    }(20)$$

The first piece on the diagonal is the binomial part. Leaving it out is easy and it makes the second term much too small. We did leave it out once and the formula then missed the truth by a factor of two.

With V written that way, and with the audit sample and the validation sample independent, the variance splits exactly:

$$\operatorname{Var}(\hat R)  =  \frac{1}{n} E\bigl[\beta(\hat\eta)^{\top} M \beta(\hat\eta)\bigr]  +  \operatorname{Var}\bigl[f(\hat\eta)\bigr] \text{    }(21)$$

where M = diag(q) - q qᵀ and f(v) = β(v)ᵀq. This is an identity, not an approximation. Expanding both pieces to second order gives

$$\operatorname{Var}(\hat R)  =  \frac{\sigma^{2}}{n}  +  \frac{g^{\top}Vg}{mv}  +  \frac{D}{mv^{2}}  +  \frac{G}{n mv} \text{    }(22)$$

with D = tr((HV)²)/2 + (tr(HV))²/4 and G = tr(Jᵀ M J V) plus βᵀ M applied to the expected Hessian of β. Here g is the gradient of f, H its Hessian, and J the derivative of β with respect to the rate vector. The first two terms are the formula used in practice. The last two are what it drops.

So the relative shortfall of the first-order formula is the ratio of the two groups:

$$\varepsilon  =  \frac{D/mv^{2}  +  G/(n mv)}{\sigma^{2}/n  +  g^{\top}Vg/mv} \text{    }(23)$$

The ratio ε is computable. The derivatives are evaluated at the estimated rate and V comes from the validation set, so no ground truth is needed. **This replaces a rule about how large mv has to be with a number that can be checked.** ε is a lower bound on the shortfall. The reason is that the third-order terms are of the same order, with larger constants.

We measured it on the two-member all-fail example, with rates 0.3, n equal to 4000 and mv equal to 200. With the binomial part included, the first-order formula gives 0.001480 against an exact 0.001909 in the independent design, 22.5 percent low, and 0.001761 against 0.002520 in the correlated design, 30.1 percent low. Adding the second-order terms gives 0.001673 and 0.002042, which is 87.6 and 81.0 percent of the exact value. ε is 0.107019 and 0.129176, so it understates the shortfall by roughly a factor of two and never overstates it.

The derivative in the second term is the sensitivity of the reported number to a wrong rate with the observed distribution held fixed. It is not a path of data-generating models: with p fixed, a change of channel moves q but leaves R = cᵀ p untouched, so there is nothing to differentiate along. A second use of the rate is sharper. Suppose the assumed rate must also be admissible, so that the implied distribution is a probability vector. Then only part of the range survives. In the same example an unrestricted sweep produces a bias up to 54.45 times R, while on the admissible part the worst bias is 0.115104, smaller by a factor of 473.049774.

There is still a crossover, but it is a statement about the first two terms only. Take two members, rates 0.10 and 0.20, the all-fail target, n equal to 500 and mv equal to 200. The first term is 0.000684 and the second is 0.000050, so the second is 0.073589 of the first. The simulated total variance is 0.000742, against a prediction of 0.000735. The two terms are equal when

$$n^{\star}  =  \frac{\sigma^{2}}{g^{\top}Vg}  =  6794.482758 \text{    }(24)$$

and at that point the ratio of total variance to sampling variance alone is 2.080868, as it must be when the two terms are equal.

Two consequences follow. The intuition that estimating the noise rate immediately dominates is wrong at moderate sample sizes, and the crossover can be thousands of samples away. Past n† more audit samples buy almost nothing, so the budget belongs in the validation set, and the same rule read against ε says that when ε is not small, validation data is the only purchase that helps.

---

## 11. The binary parity family

Return to binary members and to the all-fail target. Fix the all-fail rate. Among all distributions with that rate, the parity family makes the proper marginals as uniform as possible

$$p(\theta;z)  =  \frac{1+\theta w(z)}{2^{m}}, \qquad w(z)  =  (-1)^{|z|} \text{    }(25)$$

for theta strictly between minus one and one.

This family has a property that looks impossible at first. Every proper marginal is exactly uniform, for every value of theta. The report of order m - 1 is identical for every member of the family, so it carries no information about theta at all. Yet the all-fail rate, which is (1 + (-1)ᵐθ)/2ᵐ, moves freely.

So the report says nothing, and yet the target is estimable. The reason is that the target is a function of the full failure vector, and the parity vector is exactly the direction in which the family moves. Estimating theta by projecting on the parity direction, rather than by counting the all-fail event, reduces the variance by a factor of

$$2^{m}-1 \text{    }(26)$$

at theta equal to zero, and the same factor appears in the Fisher information. We verified the factor for m from two to six: 3, 7, 15, 31 and 63. The estimator is also the Rao-Blackwell improvement of the naive count [7], since the conditional expectation of the indicator given the parity statistic is a linear function of that statistic.

The fragility is equally sharp. If each label is flipped independently with probability one half, the factor multiplying theta in (22) acquires a multiplier equal to the product over members of one minus twice the flip probability. That product is zero as soon as any single flip probability equals one half. In that case the observed distribution is uniform for every theta, and no amount of data recovers the parameter. Estimation is not expensive here. The parameter no longer exists.

So the same tensor structure that gives exponential efficiency gives exponential fragility. A team that plans to use the full failure vector to certify an all-fail rate should check the noise level of every member first, because one uninformative member destroys the whole construction.

The theory also says where the family sits. It is the extreme point of the fibre in the direction that maximises the target's spread, which is why it is the natural worst case for any procedure that only sees lower-order data. And it is the reason the bound of Theorem 5 is reached: uniform mass inside each parity class is exactly the boundary case.

Figure 2 puts the same two quantities side by side. ![Efficiency and fragility of the parity family](figures/fig2-efficiency-fragility.png)

**Figure 2.** Left: the variance reduction against the number of members. Right: the information factor under symmetric label noise, which reaches zero when any member's flip probability reaches one half.

---

## 12. Two extensions

### Theorem 14 (ratio targets and deficient channels)  

The proof is in Appendix A.12.

Suppose the target is a ratio of two linear functionals, as happens for a conditional error rate. Write the numerator and denominator coefficient vectors as u and v, and set a = (T⁻¹)ᵀ u and b = (T⁻¹)ᵀ v. Then the target equals aᵀ q / bᵀ q, and the delta method gives variance E[g(x)²]/n, where g = (a - R b)/(bᵀ q). Using u and v directly instead of a and b estimates a different quantity whenever the channel is not the identity, and the error is first order in the channel's departure from the identity.

When the channel is rank deficient, the adequate object is not the Moore-Penrose inverse alone. A finite pseudo-inverse exists for every coefficient vector, so the finiteness of the quadratic form is not a certificate of anything. The correct test is prior: the coefficient vector must lie in the range of the transpose of the channel, so that the constraint set is nonempty. Only then does the quadratic form equal the variance of an estimator. We verified that the constraint is violated, with residual 0.810437, in a case where the quadratic form still takes a finite positive value.

The geometry of the image carries a second consequence. The image of the simplex under a deficient channel is a polytope inside the simplex, and it need not be a face of the simplex. We give an explicit example: a three-by-three channel of rank two whose image is the segment between two points, one of which is a vertex of that segment with all coordinates strictly positive. At that point the tangent cone is a half line, not a linear space. On such an image, being on the boundary and having a zero coordinate are two different things, and the tangent cone is the object that carries the local information.

---

## 13. What the checks show

The repository contains twelve scripts and their outputs. Each script writes a machine-readable file, and every number quoted in this paper appears in one of those files. Table 1 uses descriptive names; PROVENANCE.md maps each row to the file name, which carries a version tag. The first four sit in `verify/` and cover the distribution theory. The rest sit in `verify/extra/` and cover the estimation theory.

Table 1 lists the scripts in the repository and the property each one checks.

**Table 1.** Scripts in the repository and the property each one checks.

| Script | What it checks | Checks |
|---|---|---|
| fibre | binary fibre, closed-form width against linear programming | 63 |
| parity | parity family, efficiency factor, noise collapse | 63 |
| figures | the two figures of this paper | 10 |
| caches | widths recomputed from three public caches | 12 |
| uniformity | uniformity of the local bound, and a channel whose image is not a face | 10 |
| poisson bracket | the bracket for the Poisson minimax problem | 3 |
| crossover | the second-layer variance and its crossover point | 11 |
| additive boundary | boundary of the additive rule, and two negative controls | 10 |
| sharp constant | the sharp constant against a prior-averaged lower bound | 12 |
| rank-deficient channel | a rank-deficient channel: identifiability, and why a pseudo-inverse is not a certificate | 17 |
| ratio target | ratio targets after the inverse-channel transform | 11 |
| admissibility | what the rate axis means, and admissibility of an assumed rate | 9 |
| second order | the second-order expansion and the ε criterion | 4 |

Two of the checks are worth describing because they show where a condition bites.

The first is the boundary of the additive rule. For three binary members the target "the sum of the three pairwise both-fail indicators" is a sum of two-member functions. At order two its width is zero, as Corollary 1 predicts. At order one the width is 0.940000. The same holds with three-valued members: a target on one member has width zero at order one, while the target on one specific pair of values has width 0.360000. So the rule is exactly as sharp as stated, and dropping one order loses everything.

The second is a negative control for the variance formula. With two members, an identity channel and the all-fail target, the factorised formula gives 0.187500 when the observed members are independent, which matches the exact variance 0.187500. When the members are correlated, with the same marginals, the exact variance is 0.240000 while the factorised formula gives 0.090000. The proviso in Theorem 9 is not decoration.

The binary width check compares the closed form with an independent linear program at six random distributions for each of three sizes, and the largest discrepancy is below one part in ten to the tenth. For one four-member distribution the widths at orders one, two and three are 0.349781, 0.111652 and 0.042795, and the closed form for the gap gives 0.042794734. For the uniform binary law the widths at orders two to five are 0.5, 0.25, 0.125 and 0.0625, so the halving is exact there. The point is that this halving is a property of the uniform law and not of the problem.

The general-alphabet checks are separate and larger. The rank formula and the kernel dimension are confirmed for seven combinations of member sizes and orders, with the worst gap between the formula and the computed rank equal to zero to machine precision. At order m - 1 the fibre is confirmed to have dimension equal to the product of (size minus one). The linear program in the parameter space is confirmed to give the same width as the linear program in the probability space.

The estimation checks confirm three things. The variance formula matches simulation. The sharp constant 0.466665848 matches the predicted σ√(2/π) for one configuration. The two-point bound for the Poisson problem understates the truth by a factor of 4.83.

The checks test implementation on finite instances. A proof rests on the argument in Appendix A, and every numbered result has one there. A check that passes says the code and the formula agree on the cases tried.

---

## 14. Public caches

The theory is about distributions. To see what it says about real numbers we used three public caches of predictions. Two are colorectal collections. One is a patch collection from a public medical benchmark. Each has four frozen models, and between them they cover about seven thousand or nine thousand patches.

For each collection we formed the sixteen cells of the joint failure pattern, took the observed report of order r, and computed the sharp width of the all-fail target. The results are in Table 2. The second column is the empirical all-fail rate. The third is the rate the independent model would give. The ratio in the fourth column is large only because the independent model is wrong, and it is not a ranking of dependence strength.

**Table 2.** Sharp widths on the three public prediction caches.

| Collection | All-fail rate | Independent baseline | Ratio | Width, order 1 | Width, order 2 |
|---|---|---|---|---|---|
| patch collection | 0.005292 | 0.000007 | 784.777497 | 0.015599 | 0.009331 |
| colorectal A | 0.005556 | 0.000008 | 697.130090 | 0.013000 | 0.007667 |
| colorectal B | 0.001114 | 0.000000 | 5277.742429 | 0.003621 | 0.001811 |

Three readings. First, the widths are large compared with the rates themselves, which is the practical form of Theorem 5: a report of order two leaves most of the all-fail probability undetermined. Second, the width at order three drops sharply but does not vanish, which is the prediction of Theorem 3 for four members. Third, in one collection the odd parity class contains an empty cell while the even class does not, so the closed-form gap does not vanish there. The checks confirm that the gap vanishes exactly when both classes contain an empty cell.

---

## 15. What the gap looks like when the event is rare

Section 14 is a single snapshot. A practitioner's objection is immediate: collect more cases and the interval will close. This section measures that directly, on cohorts from 60 000 cases down to 7 000, and reports where the answer changes.

**Two widths.** For a fixed set of members there are two honest intervals. The first is the sharp interval from a report of order two, which is what a team can compute without ever seeing a joint outcome. The second is the Wilson interval for the all-fail rate, which is what the same team would get if every joint outcome were visible. The second is the benchmark: it is what noise alone would leave. Their ratio is the identification gap divided by sampling noise.

**Design.** Twelve trained models of four architectures and three recipes gave three cohorts of 60 000, 50 000 and 50 000 cases. For the medical side, four frozen models gave cohorts of 7 180, 9 000 and 7 180 cases, and a fifth cohort of 17 778 cases was built from cached features with seven members trained on the spot. For each cohort and each set of four members we formed the sixteen joint cells, computed both widths, and repeated the subsampling thirty to forty times at each sample size.

Table 3 gives the ratio at four sample sizes.

**Table 3.** Ratio of the sharp width to the Wilson width, by cohort and sample size.

| Cohort | Cases | Ratio at 500 | At 1 000 | At 2 000 | At 5 000 |
|---|---|---|---|---|---|
| natural images A | 60 000 | 0.678 | 1.551 | 3.123 | 4.944 |
| natural images B | 50 000 | 1.016 | 2.306 | 4.565 | 7.223 |
| natural images C | 50 000 | 0.584 | 1.359 | 2.713 | 4.271 |
| colorectal A | 7 180 | 0.097 | 0.149 | 0.268 | 0.435 |
| colorectal B | 9 000 | 0.220 | 0.319 | 0.460 | 0.867 |
| patch collection | 7 180 | 0.225 | 0.366 | 0.652 | 1.139 |

**Three readings.** First, the ratio grows with the square root of n on the natural-image cohorts, as it must: the sharp width does not move, and the Wilson width falls like one over the square root of n. The measured fall over a factor of fifty in n was 7.087585, 7.064322 and 7.057831 against the predicted 7.071068. Second, at small n the ratio is below one. There the sampling noise is the binding constraint, not the identification gap, and a team with a thousand cases learns more by collecting cases than by collecting a higher order. Third, on the medical cohorts the ratio never gets far above one at these sizes. The all-fail event is rare there: in one collection it occurs eight times in 7 180 cases, so whole cells of the order-two report stay empty, and the width is governed by the cells that were seen.

**The statistic that measures the gap.** Three natural choices fail, and identifying the one that works is part of the result. The width itself moves with n on the medical cohorts, from 0.004667 to 0.007493 on the colorectal set with 9 000 cases, because cells that were never sampled shrink the feasible set. A signed comparison against the population width is a single noisy number and swings either way. The mean absolute error over repeats behaves: on the collection with 7 180 cases it falls from 0.001397 at n equal to 500 to 0.000244 at n equal to 5 000, a factor of 5.7, and the spread falls from 0.001889 to 0.000311, a factor of 6.1. Both fall like the inverse square root of n, which is the signature of an estimation error rather than of the gap, and that is how the two are separated.

**What a team gets.** The construction returns two numbers and their ratio, and the ratio says which constraint binds. On two of the medical cohorts the gap already exceeds the noise at the full sample size, with ratios 1.237 and 1.373. On the third it is 0.555 and rising with every added case, so more data will separate them; the slope of that rise is the quantity to monitor. All of this comes from order-two reports alone, with no joint outcome ever observed. The gap is therefore measurable before a collection begins, which is exactly when the decision about how many cases to collect is made.

**Reproduction.** The eight scripts behind Table 3 are in the verification directory, and `PROVENANCE.md` records for each of them its input, its run and the claim it supports. Running them regenerates every entry of the table.

---

## 16. Scope and where the next result starts

Three boundaries define the claim, and each is a place where the next result can start.

The first is about the rate. Theorem 10 is asymptotic. The neighbourhood has to shrink, and the correction is of order one over the square root of n. For small n the finite-sample behaviour is closer to what Theorem 8 gives, and a practitioner with a few hundred cases should use the bounded-error bound rather than the asymptotic constant.

The second is about the rare regime. Theorem 12 now settles how the minimax value grows with the cap and what its constant is, and it leaves the value at a finite cap open. The least favourable prior in that problem carries an atom at the cap, so the closed form available in the binary case has no analogue here. Closing the finite cap with a formula is still a clean open problem.

The third is about the model. Everything here assumes the report is exact and the channel is known up to a parametric form. A dynamic extension (Theorem 5) is stated for a known kernel and is not exercised on the caches, because these caches come without a defined transition kernel. Real reports have rounding, selection, and missing cells. The framework can absorb each of these as another layer in the style of Theorem 13, but we have only carried out the layer for noise-rate estimation.

A fourth, less formal limit. The results say what lower-order reports cannot certify. They do not say that a team should collect the full failure vector. That is a cost question, and the answer depends on how many members there are, how noisy each one is, and what the decision is worth. The results do say one thing. Going from order r to order r plus one is not smooth: for targets that need the top order, all of the value arrives at the last step.

---

## Appendix A. Derivations

This appendix gives the argument behind each numbered result. The proofs are short because the objects are finite-dimensional, but they are proofs and not sketches.

### A.1 Theorem 1 (identification)

Put M = [1; A], with 1 the all-ones row. If c = Mᵀλ for some λ then for every p in the fibre

R(p) = λᵀ [1; y],

which does not depend on p. If c is not in the row space of M, the kernel of M contains a vector v with cᵀv ≠ 0: take the orthogonal decomposition of c into a part in the row space and a part in the kernel, and use the second part. Let p be in the relative interior of the fibre. For small t > 0 both p + tv and p − tv stay in the fibre, because the fibre is a polytope and p is interior to it, and

$$
R(p \pm tv) - R(p) = \pm t  c^{\mathrm{T}} v \neq 0 . \qquad (25)
$$

So R takes two different values on the same fibre and is not identified. The local version replaces M by its restriction to the patterns that carry mass somewhere in the fibre.

### A.2 Theorem 2 (order law)

For one member the space splits as the d(i)-dimensional space = H(i) ⊕ span{1}, where H(i) is the set of vectors whose entries sum to zero. Tensoring the m splits gives

$$
\mathbb{R}^{D} = \bigoplus_{S \subseteq [m]} V(S), \qquad \dim V(S) = \prod_{i \in S}\bigl(d(i)-1\bigr). \qquad (26)
$$

Take a pure tensor u built from vectors in H(i) for i in S and from the constant vector elsewhere. Summing over a coordinate outside S changes nothing. Summing over a coordinate inside S kills the tensor, because that factor has zero sum. Hence A(r)u = 0 whenever S is not contained in any observed index set, that is whenever |S| > r. This shows that the kernel contains the direct sum of the V(S) with |S| > r. Counting dimensions in (26) shows that nothing else is in the kernel, and gives rank A(r) = N(m,r).

### A.3 Theorem 3 (fibre at the top order)

At r = m − 1 the only unobserved index set is the full set, so the kernel is V([m]) = H(1) ⊗ ⋯ ⊗ H(m) and its dimension is K = ∏(d(i) − 1). Choose any matrix B whose columns span it, of size D × K. Then

$$
F(y) = \lbrace p^0 + B\theta : p^0 + B\theta \ge 0 \rbrace \qquad (27)
$$

for any one feasible p⁰. When every member is binary, K = 1 and the fibre is a segment.

### A.4 Theorem 4 (widths are linear programs)

On the parametrisation (27) the target is R = (Bᵀc)ᵀθ, so

$$
W(y) = \max_{\theta} (B^{\mathrm{T}}c)^{\mathrm{T}}\theta  -  \min_{\theta} (B^{\mathrm{T}}c)^{\mathrm{T}}\theta, \qquad p^0 + B\theta \ge 0 . \qquad (28)
$$

This is a linear program in K variables with D constraints. A linear objective on a polytope attains its bounds at vertices, so both ends of the interval are attained by genuine laws.

### A.5 Theorem 5 (the bound 2 to the power 1 − m)

Replace every member by the indicator Z(i) = 1{X(i) = x*}. This coarsening maps the feasible set onto a subset of the binary feasible set, so the width of the single-cell target cannot exceed its binary width. In the binary case the fibre is the segment described in Theorem 3 with the parity vector as direction, so the width is the sum of the smallest mass in each parity class. Those two classes partition the total mass, hence

$$
\min_{\text{even}} p + \min_{\text{odd}} p \le 2^{1-m} . \qquad (29)
$$

with equality when each class spreads its mass evenly over its atoms. That configuration is a feasible law, so the bound is reached and cannot be improved.

### A.6 Theorem 7 (noise)

Two laws p and p′ produce the same data when p − p′ lies in the kernel of both maps, that is in ker A ∩ ker T. So the joint distribution is identified exactly when that intersection is {0}, and a target c is identified exactly when c vanishes on it.

### A.7 Theorem 8 (small observation error)

The error modulus is the value of a linear program and equals its dual,

$$
\omega(a) = \inf_{\lambda}\Bigl( 2 \lVert c - A^{\mathrm{T}}\lambda \rVert_\infty + a \lVert \lambda \rVert_1 \Bigr). \qquad (30)
$$

The dual gives the upper bound on the error of any estimator that only sees the report. For the lower bound take two laws whose reports differ by at most a and whose target values differ by ω(a); no rule can tell them apart better than half their separation, and the midpoint of the interval attains that half.

### A.8 Theorem 9 (estimation cost)

Put β = (T⁻¹)ᵀc. Then R = βᵀq because βᵀq = cᵀT⁻¹Tp = cᵀp. So the target is an average of independent terms and

$$
\operatorname{Var}(\hat R) = \frac{1}{n}\Bigl( \sum_x q(x)\beta(x)^2 - R^2 \Bigr). \qquad (31)
$$

The product form over members requires the members to be independent. The tensor structure of the channel does not supply that, so independence is an assumption and is stated as one.

### A.9 Theorem 10 (sharp constant)

Write q(n,h) = q + h/√n with 1ᵀh = 0. Expanding the log-likelihood ratio to second order and applying the central limit theorem to the linear term,

$$
\Lambda_n(h) = \frac{1}{\sqrt n}\sum_i \frac{h(X_i)}{q(X_i)} - \frac{1}{2}\lVert h \rVert^2_{q^{-1}} + o_P(1). \qquad (32)
$$

The limit experiment is therefore a Gaussian shift with covariance diag(q) − qqᵀ. Restrict to the one-dimensional submodel h = Σβθ/σ², where Σ is fixed and chosen so that βᵀΣβ = σ². On this submodel the observation βᵀY is sufficient and normal with mean θ and variance σ². The spread of θ is whatever the data allows, and the minimax risk of a scalar Gaussian shift for absolute loss is σ√(2/π); averaging over an ancillary statistic cannot lower a risk for a convex loss. The bound transfers by the usual local asymptotic minimax theorem.

### A.10 Theorem 12 (rare targets)

If R = θ/n then the count N of cases in the cell converges to a Poisson law with mean θ. Two point masses, one at θ₀ = 0 and one at θ₁ = θ, are separated in total variation by 1 − exp(−θ), so no rule has worst-case error below θ(1 − θ/n)ⁿ/2n on that pair. The count itself has error at most √θ/n by Cauchy–Schwarz, so the two sides meet at the order 1/n.

### A.11 Theorem 13 (second layer)

The audit sample and the validation sample are independent, so conditioning on the estimated rates and using the law of total variance gives the identity

$$
\operatorname{Var}(\hat R) = \frac{1}{n}E\bigl[\beta(\hat\eta)^{\mathrm{T}} M_q \beta(\hat\eta)\bigr] + \operatorname{Var}\bigl(f(\hat\eta)\bigr), \qquad (33)
$$

with M(q) = diag(q) − qqᵀ and f(v) = β(v)ᵀq. This is an identity, not an approximation. Expanding both terms around η and keeping second order produces the coefficients D and G stated in the main text.

### A.12 Theorem 14 (ratio targets)

Substituting p = T⁻¹q in R = uᵀp / vᵀp gives R = aᵀq / bᵀq with a = T⁻ᵀu and b = T⁻ᵀv. The delta method applied to a ratio of two linear functionals then gives the gradient (a − Rb)/(bᵀq) and the variance stated in the main text. Using u and v in place of a and b answers a different question, because it treats the observed distribution as if it were the true one.

---

## Declarations

**Funding.** This research received no external funding.

**Author contributions.** Xiaoan Liu carried out the theoretical derivation and the numerical verification, and wrote the manuscript. Yuemin Xu supervised the work and had overall control of the research.

**Use of AI tools.** DeepSeek-V4.1-Flash was used for language polishing. Programs written by the authors were used to check that every number in the manuscript matches the corresponding output file. ChatGPT 6 Astra was used to review the experimental design and to suggest lines of argument for the mathematical derivations. All derivations were re-checked by the authors, and the final content is the authors' responsibility.

**Data availability.** The three prediction caches and the verification scripts are in this repository. The scripts regenerate every table entry and every figure in this paper.

**Competing interests.** The authors declare no competing interests.

---

## References

[1] Fréchet, M. (1951). Sur les tableaux de corrélation dont les marges sont données. *Annales de l'Université de Lyon, Section A*, 3e série, 14, 53–77. No DOI was assigned to this article.

[2] Hailperin, T. (1965). Best possible inequalities for the probability of a logical function of events. *American Mathematical Monthly*, 72(4), 343–359. https://doi.org/10.1080/00029890.1965.11970533

[3] Dobra, A., & Fienberg, S. E. (2000). Bounds for cell entries in contingency tables given marginal totals and decomposable graphs. *Proceedings of the National Academy of Sciences*, 97(22), 11885–11892. https://doi.org/10.1073/pnas.97.22.11885

[4] Boros, E., & Prékopa, A. (1989). Closed form two-sided bounds for probabilities that at least r and exactly r out of n events occur. *Mathematics of Operations Research*, 14(2), 317–342. https://doi.org/10.1287/moor.14.2.317

[5] Kwerel, S. M. (1975). Most stringent bounds on aggregated probabilities of partially specified dependent probability systems. *Journal of the American Statistical Association*, 70(350), 472–479. https://doi.org/10.1080/01621459.1975.10479893

[6] Manski, C. F. (2003). *Partial Identification of Probability Distributions*. Springer. https://doi.org/10.1007/b97478

[7] Lehmann, E. L., & Casella, G. (1998). *Theory of Point Estimation* (2nd ed.). Springer. ISBN 978-0-387-98502-2.

[8] Walsh, J. L. (1923). A closed set of normal orthogonal functions. *American Journal of Mathematics*, 45(1), 5–24. https://doi.org/10.2307/2387224

[9] Liu, X., & Xu, Y. (2026). Certifying routing gain under partial identification: sharp intervals, finite-label audits, and a linear-program lower bound. Preprint.

[10] van der Vaart, A. W. (1998). *Asymptotic Statistics*. Cambridge University Press. https://doi.org/10.1017/CBO9780511802256

### A.13 Theorem 6 (additive targets)

A function of one coordinate is a linear combination of the indicators of that member's patterns, and those indicators are exactly the rows of the first-order marginal map. A sum of such functions is therefore a linear combination of observed rows, so its coefficient vector lies in the row space of the order-one map and hence in the row space of the order-r map for every r at least one. Theorem 1 then applies, and the target is identified. The converse fails: most targets are not additive, and Theorem 3 shows how much room is left when they are not.

### A.14 Theorem 11 (why the local neighbourhood is needed)

The minimax statement compares an estimator with the parameter in a neighbourhood that shrinks like one over the square root of n. A pointwise central limit theorem does not control that supremum, because the estimator and the parameter then move together. Two ingredients fix it: the variance is a continuous function of the observed distribution, and the class of distributions at distance M over the square root of n is compact. Covering that class by a finite net and applying a Bernstein bound on each net point gives, with a union bound, a remainder of order M squared times the squared sup norm of beta over n. The constants are not sharp, but the order is right and the neighbourhood statement follows.
