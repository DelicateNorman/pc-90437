# PC-90437 · A 0.02225-bit erasure allowance

[Proof](submission/proof.pdf) · [Source](submission/proof.md) · [Output](check_output.txt) · [Research log](log.md) · [Selected AI activity](trajectory.md)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions as solvers.

For two independent uniform binary inputs with any finite-dimensional quantum memories, let $I_A,I_B$ be their Holevo informations in bits, $s_A,s_B$ the complementary entropies and $I_C$ the parity information. We prove

$$I_C\ge I_A I_B-0.089\min(I_A I_B,s_A s_B).$$

At the midpoint the parity conditional entropy is therefore at most 0.77225 bits. The zero-allowance conjecture remains open.

Run from this directory with Python 3.10+ and assertions enabled.

```sh
python3 submission/verify.py
OPENBLAS_NUM_THREADS=1 python3 submission/test.py
```

The first program gives exact checks with the standard library. The second independently verifies the scalar inequalities with rational arithmetic and uses NumPy for illustrative quantum matrix tests. Tested on Python 3.12.3 with NumPy 2.5.5. No platform checker is specified. OpenAI Codex (gpt-6.3-astra high) assisted research, proof, writing and verification.
