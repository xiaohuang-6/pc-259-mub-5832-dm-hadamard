# PC-259: $M(5832) \ge 11$ and a General Abelian Hadamard–Difference-Matrix MUB Construction

This directory contains a self-contained, exact algebraic partial result for **PC-259** (*Maximum number of mutually unbiased bases in non-prime-power dimensions*).

## Main Results

1. **Theorem 1:** For any finite abelian group $A$ of even order $h = 2g$, any real Hadamard matrix $H$ of order $h$, and any $(A, k; 1)$-difference matrix $D$, there exist $k + 1$ mutually unbiased bases in $\mathbb{C}^{h^2 / 2}$ ($M(h^2 / 2) \ge k + 1$). No elementary-abelian restriction on the Sylow $2$-subgroup of $A$ is required.
2. **Theorem 2:** Applying Theorem 1 to Paley's Type I real Hadamard matrix $H_{108}$ ($q = 107$) and the $(108, 10; 1)$-difference matrix over $\mathrm{GF}(4)^+ \times \mathrm{GF}(27)^+ \cong \mathbb{Z}_2^2 \times \mathbb{Z}_3^3$ from Abel, Janiszczak, and Staszewski (`arXiv:2412.00480v1`, *Des. Codes Cryptogr.* **93**(9), 3565–3573, 2025, `doi:10.1007/s10623-025-01629-5`) yields **$M(5832) \ge 11$**, where $5832 = 2^3 \cdot 3^6 = 8 \cdot 3^6 = 108^2 / 2$. This exceeds the tensor-product bound $T(5832) = 9$ by $+2$ and exceeds Cárdenes Wuttig and Tindall (`arXiv:2609.40311v1`, Eq. (16), $N(8 \cdot 3^n) \ge 10$ for $n = 4$ or $n \ge 6$) by $+1$.
3. **Corollary 2.1:** $M(5832 m) \ge 11$ for all $m = 1$ or $\lambda(m) \ge 11$; in particular, $M(8 \cdot 3^n) \ge 11 = T(8 \cdot 3^n) + 2$ for $n = 6$ and all $n \ge 9$. Caveats for $n = 7, 8$ and cofactors such as $m = 23$ (where Paley's $q(q+1)$ construction gives $M(5832 \cdot 23) \ge 24$) are documented explicitly in `proof.md`.
4. **Proposition 3:** Exhaustive verification that the AJS $(108, 10; 1)$-DM admits no $(108, 11; 1)$ extension within the $\langle V, W \rangle$-orbit ansatz with $w_{11} = x v_{11}$.

## Files

- `proof.md` — full self-contained proofs, comparisons, caveats, and opened-source references.
- `verify.py` — deterministic, self-contained exact certificate verifier (uses `numpy` and `python-flint`; relative paths only).
- `dm_108_10_1.json` — exact encoding of $F = [F_1 \mid F_2 \mid F_3]$, $V$, and $W$ from `arXiv:2412.00480v1` (SHA-256 `537606a65189464e7a3f0d8ad0aaa7241302983f108873a59fa7878665897447`).
- `check_output.txt` — exact stdout of `python3 -B verify.py`.
- `candidate.json` — machine-readable summary of the partial result.
- `log.md` — concise research and verification log.

## Reproduction

```bash
python3 -B verify.py
```

Requires Python 3 with `numpy` and `python-flint` (`flint.arb`, `flint.acb`). Runs deterministically in a few seconds, exits `0`, and prints a single JSON summary line matching `check_output.txt`.

## Limitations

This is a partial lower-bound contribution. The exact value of $M(d)$ remains open for $d = 5832$ and for all non-prime-power dimensions $d \ge 10$.

## Reproduction and provenance

Run `sh verify.sh` in this directory. The recorded output is in [check_output.txt](check_output.txt). The derivation is in [proof.md](proof.md) and the research summary in [log.md](log.md).

[Timestamped research trajectory](trace/events.jsonl) includes the recoverable research tool calls, their outputs and final verification. Each row is one pair. Timestamps are in UTC. Earlier screening results need not be part of the proof. Event names beginning with A refer to Antigravity and C to Codex. The last row records a fresh run of the packaged check. Failed attempts are retained where logged. The source harness may have truncated output. External works may be represented by their locators. Private conversation, internal reasoning, unrelated operations, local identifiers and access details are excluded or redacted. Historical commands depend on session state and should not be executed.

Original text and data are offered under CC BY 4.0 and original code under Apache-2.0. External sources remain subject to their own terms.
