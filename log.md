# Research Log — PC-259

1. **Problem inspection and prior-work audit.**
   - Read `problem.json` for `PC-000259` (exact certificate checker, $M(d)$ for non-prime-power $d$; $M(6) = 3$ reported by 2026 preprints, $d \ge 10$ open).
   - Reviewed prior numerical Riemannian search notes in the job directory (unverified numerical search on $d = 10, k = 4$ and $d = 12, k = 6$) and pivoted to an exact, zero-error algebraic lower-bound certificate.
   - Live GitHub duplicate check: `PC-259` has only upheld challenge `#568` (updating the role of `arXiv:2611.06917`) and **zero** solution submissions; checked `PC-6341` (`#4057`, tensor-product extendibility for $D = 12, 15, 20$) to avoid overlap. Checked `accepted.json` and live `commons_contributions.json` — no `PC-259` solutions.
   - Opened `arXiv:2609.40311v1` (Cárdenes Wuttig & Tindall, 30 Sep 2026) HTML directly, plus checked latest arXiv `quant-ph` MUB submissions through Dec 2026 (`arXiv:2611.40762v1` concerns $2^n$, no v2 of `2609.40311`, no mention of $d = 5832$ or $11$ MUBs in $8 \cdot 3^n$).

2. **Exploratory phased-Fourier probe (small composite $d$).**
   - Ran quick L-BFGS-B phase optimizations on $U_d = F_G$ for $d = 12$ ($k=5$, 6 MUBs), $d = 18$ ($k=3,4$), $d = 24$ ($k=4,5$), $d = 20$ ($k=5$), $d = 15$ ($k=4$), $d = 14$ ($k=3$), and $d = 28$ ($k=5$); none converged to zero loss (best residuals $\ge 0.25$).

3. **Breakthrough: Generalizing `arXiv:2609.40311v1` App. I.4 ($d = 648$).**
   - Analyzed Table S1 of `arXiv:2609.40311v1` and abstracted it into Theorem 1: any real Hadamard matrix $H_h$ of even order $h = 2g$ combined with any $(A, k; 1)$-difference matrix over any finite abelian group $A$ of order $h$ yields $k + 1$ MUBs in dimension $d = h^2 / 2$.
   - Extended the phase-lift argument beyond $r = 1$ ($\mathrm{i}^e$) to arbitrary cyclic direct summands $\mathbb{Z}_{2^r}$ ($r \ge 1$) using $\zeta_{2^{r+1}}^e$. Tested numerically on $r = 1, 2, 3$ and $A = \mathbb{Z}_4 \times \mathbb{Z}_2$ ($k = 3, d = 32$), all yielding machine-epsilon unbiasedness ($\sim 10^{-16}$).
   - Identified the $(108, 10; 1)$-difference matrix over $\mathrm{GF}(4)^+ \times \mathrm{GF}(27)^+ \cong \mathbb{Z}_2^2 \times \mathbb{Z}_3^3$ in Abel, Janiszczak, and Staszewski (`arXiv:2412.00480v1`, *Des. Codes Cryptogr.* **93**(9), 3565–3573, 2025, `doi:10.1007/s10623-025-01629-5`). Verified bibliographic details via Crossref API and transcribed $F_1, F_2, F_3, V, W$ into `dm_108_10_1.json`.
   - Verified `0 / 45` bad row pairs for $D$ and $H_{108} H_{108}^\top = 108 I_{108}$ exactly over $\mathbb{Z}$ for Paley Type I ($q = 107$).

4. **Self-audit catches fixed before finalizing.**
   - Caught sign subtlety in Theorem 1 for $r = 1$: $\overline{\mathrm{i}^{e_a}} \mathrm{i}^{e_b} = \mathrm{i}^{e_b - e_a}$ uses integer subtraction, not $(e_b - e_a) \bmod 2$. Fixed proof and verified explicitly in `verify.py`.
   - Caught `m` boundary: $\lambda(m) \ge 10 \iff \lambda(m) \ge 11$ (since $10$ is not a prime power); stated $\lambda(m) \ge 11$.
   - Caught Corollary 2.1 gaps: $n = 7, 8$ are *not* raised to $11$ by tensoring $5832$ with $3$ or $9$; and cofactors like $m = 23$ already admit larger bounds via Paley's $q(q+1)$ construction ($5832 \cdot 23 = 552 \cdot 243 \implies M \ge 24$). Both caveats stated explicitly in `proof.md`.
   - Caught `2916 = 54^2` factor-table entry: AJS 2025 ($N_{\mathrm{MOLS}}(54) \ge 8$) + Wocjan–Beth gives $N(2916) \ge 10$ (not $7$); `min(N(2), N(2916)) = 3` is unchanged. Fixed in `verify.py` and `proof.md`.
   - Caught spurious `cnt_self` balance assumption in the Proposition 3 $\mathrm{GF}(4)$ backtracking search: removing it revealed the constant-zero row `(0,...,0)` as a second valid $\mathrm{GF}(4)$ projection. Re-ran full backtracking across both valid $\mathrm{GF}(4)$ rows and all $17$ remaining $v_{11}$ candidates ($34$ pairs): `0` extensions found.
   - Caught `fmt_ceil` precision rounding and `fmpz` conversion: converted via `int(m_f), int(e_f)` and exact decimal representation $2^e = 5^{-e} \cdot 10^e$ with `ROUND_CEILING`.
   - Fixed scaling in `check_theorem1_small_cyclotomic` for the unscaled identity basis $I_d$ vs $\sqrt{d}\,A_a$ (and ran with `set -o pipefail` so nonzero exits are never masked).

5. **Final verification.**
   - Ran `python3 -B verify.py` twice and verified byte-identical output matching `check_output.txt`, exit code `0`, `status: "PASS"`, `dm_bad_pairs: 0`, `paley_h108_exact_Z: true`, `reduced_exact_entries_checked: 28343520` (`total_cross_basis_overlaps_certified: 1530550080`), `direct_5832_ziw_and_acb_pairs_checked: 45`, `acb_max_ball_rad_ceil: "1.638690e-77"`, `mutation_self_tests_passed: 4`.

6. **Independent referee audit fixes (before publishing).**
   - Verified all 120/120 entries of $F_1, F_2, F_3$ plus $V, W$ verbatim against `arXiv:2412.00480v1` HTML, all 90 ordered row pairs of $D$, full-column complex128 matvec checks of 583,200 overlaps in $\mathbb{C}^{5832}$, toy Theorem 1 checks ($h = 4, 12, 16$), and an independent re-implementation of Proposition 3 (`0 / 34` extensions).
   - Fixed a minor prose parenthetical in `proof.md` Sec. 4: $243 = 3^5$ and $81 = 3^4$ are prime powers (with limiting partners $d_1 = 24, 72$), and $72 = 9 \cdot 8 = 12^2 / 2$ *is* of the form $h(h-1)$ and $h^2/2$ (though $H_9$ does not exist and reaching $11$ from $H_{12}$ via Theorem 1 would need a $(12, 10; 1)$-DM, i.e., $9$ MOLS of order $12$); also sharpened the $n = 7, 8$ wording to "this tensor product leaves $n = 7$ and $n = 8$ at ...".
