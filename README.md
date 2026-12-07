# Dwork-type supercongruences for a Ramanujan Machine continued fraction for π


- [Paper (PDF)](paper/pi_dwork_supercongruences.pdf)
- [LaTeX source](paper/pi_dwork_supercongruences.tex)
- [Verification script](verify.py)

## The continued fraction

The first problem of the [Ramanujan Challenge](https://arxiv.org/abs/2607.09721) is a continued fraction with value 6/(3 − π) and coefficients

    a_n = −220n³ − 484n² − 301n − 42,   b_n = 4n²(2n+1)²(5n−4)(5n+6).

After a normalisation, its convergents become rational approximations π_m = N_m/U_m to π, starting with 3 and 22/7.

## Main results

Write χ = (−1)^((p−1)/2), and let E_k be the Euler numbers.

1. **Closed forms.** U_m and N_m are terminating ₃F₂(1) series.
2. **Integral.** U_m·π − N_m = (−1)^m 2^(m+1) ∫₀¹ w^(2m+2) (1−w²)^(2m+1) / (1+w²)^(2m+2) dw. This proves the value of the continued fraction.
3. **Modulo p³, for every prime p > 3.**
   - U_{p−1} ≡ χ·8^(p−1) − 5p²E_{p−3}
   - p·π_{p−1} ≡ 3χ − p²E_{p−3}
4. **Dwork-type congruences, for every odd prime p and all m, r ≥ 1.**
   - U_{mp^r−1} ≡ χ·8^(m(p^r−p^(r−1)))·U_{mp^(r−1)−1} (mod p^(2r))
   - As a consequence of this and a companion result for N_m, χ^r·p^r·π_{p^r−1} converges p-adically as r → ∞.
5. **The limit modulo p⁴, for every prime p > 3.** Write L_p for the limit, B = B_{p−3}, and θ = χp²E_{p(p−1)−2} + p³(R_p − 19B/24), where R_p = Σ_{k≤(p−1)/2} (−1)^k H_k/k². Then L_p ≡ 3 − θ − p³B (mod p⁴).

The Dwork-type congruences are proved through q-analogues modulo Φ_n(q)², valid for every odd n.

## Running the checks

    python3 verify.py

This needs Python 3.8 or later and no other packages. It tests the closed forms and all the congruences above in exact arithmetic, over finite ranges. The proofs are in the paper.

## Building the paper

    cd paper && latexmk -pdf pi_dwork_supercongruences.tex
