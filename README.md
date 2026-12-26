# The pillowcase pseudo-Anosov map has a non-homogeneous measure of maximal entropy

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25093486.svg)](https://doi.org/10.5281/zenodo.25093486)

Author: Yitzchak Shmalo, The Hebrew University of Jerusalem.

Archived on Zenodo: https://doi.org/10.5281/zenodo.25093486

## Abstract

Let $A$ be a hyperbolic matrix in $SL(2,\mathbb Z)$ and let $g_A$ be the pseudo-Anosov map of the sphere obtained from the toral automorphism of $A$ by identifying each point of the torus with its negative. Carvalho, Oprocha and Rego proved that $g_A$ has a unique measure of maximal entropy and asked whether this measure is homogeneous in the sense of Bowen. We show that it is not. At a branch point the measure of a Bowen ball decays at the toral rate $\lambda^{-n}$. Near a branch point there are periodic points whose Bowen balls have preimages containing $2^k$ disjoint toral strips after $k$ returns, because the identification lets an orbit follow either of the two lifts at each return. The ratio of the two measures therefore grows exponentially along a sequence of times.

## Files

- `pillowcase-homogeneity.tex`, [`pillowcase-homogeneity.pdf`](pillowcase-homogeneity.pdf): the paper.
- `check_small.py`: tests both bounds of Theorem 3 on small cases (Python 3, standard library only); its output is `SMALL_CASES.log`.

The question answered is Question 4 of B. Carvalho, P. Oprocha and E. Rego, *Continuum-wise hyperbolicity, periodic shadowing, and measures of maximal entropy*, Nonlinearity 39 (2026), 055019, arXiv:2503.08991.
