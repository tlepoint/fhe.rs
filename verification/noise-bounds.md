# Public noise bounds for BFV

`fhe::bfv::evaluation::NoiseBound` computes, without the secret key, an upper
bound on the noise of a BFV ciphertext. Callers update it alongside their
circuit, one method per homomorphic operation. It serves two purposes:

* checking that a circuit decrypts correctly, with
  `NoiseBound::is_decryptable`;
* sizing the flooding noise of multiparty decryption, which needs a bound on
  the noise of the decrypted ciphertext.

## Why worst-case bounds

The noise of a ciphertext is `[c0 + c1 s - floor(q m / t)]_q`, coefficient by
coefficient. Common estimates treat it as a random variable and bound
products by a factor close to `sqrt(N)`. Choe, Kang and Stehlé
([ePrint 2026/2546](https://eprint.iacr.org/2026/2546)) show that an attacker
who chooses plaintexts, or skews ciphertext masks, makes the noise exceed such
estimates, and recovers the secret key when it then sees decryptions, as in
threshold decryption. Gao and Zheng (WAHC 2025) show that the average-case
noise is heavy-tailed.

`NoiseBound` makes no probabilistic assumption about the computation. Every
bound holds for every plaintext, every ciphertext mask and every order of
operations. Products use the infinity norm with expansion factor `N`, or the
l1 norm of a public plaintext when it is tighter:

    |a b|_inf <= min(N |a|_inf |b|_inf, |a|_1 |b|_inf)

This is the bound of Kim, Polyakov and Zucca
([ePrint 2021/204](https://eprint.iacr.org/2021/204)) with `delta = N`.

## What is proved

All proofs are in [`crates/fhe/src/bfv/noise`](../crates/fhe/src/bfv/noise)
and run with the other Verus proofs (see [README.md](README.md)).

* [`ring.rs`](../crates/fhe/src/bfv/noise/ring.rs) models `Z[X]/(X^N + 1)`
  over the integers: finite sums, the negacyclic product, its commutativity,
  associativity and distributivity, and the two norm bounds above.
* [`rules.rs`](../crates/fhe/src/bfv/noise/rules.rs) models BFV over the
  integers. `encrypts(phase, m, q, t, N, B)` states that the phase
  `c0 + c1 s` is congruent modulo `q` to `floor(q m / t) + v` with
  `|v|_inf <= B`. Each rule states that if the inputs encrypt their messages
  with bounds `B1`, `B2`, the output encrypts the resulting message with the
  bound below. Outputs may be any representatives congruent modulo `q`, as the
  RNS representation stores them.

  | Operation | Rule | Bound |
  | --- | --- | --- |
  | Secret-key encryption | `rule_encrypt_secret_key` | `Be` |
  | Public-key encryption | `rule_encrypt_public_key` | `N Bu Bp + Be1 + N Be2 Bs` |
  | Add, subtract | `rule_add`, `rule_sub` | `B1 + B2 + 1` |
  | Negate | `rule_neg` | `B1 + 1` |
  | Add or subtract a plaintext | `rule_add_plaintext` | `B1 + 1` |
  | Multiply by plaintext `p` | `rule_mul_plaintext` | `|p|_1 (B1 + 1)` |
  | Any plaintext | `message_l1` | `|p|_1 <= N (t - 1)` |
  | Decryption | `rule_decrypt` | correct if `2 t (B + 1) <= q` |

  The `+ 1` terms come from the rounding of `floor(q m / t)`.
  `library_encoding` proves that the library's encoding, `delta [m (q mod t)]_t`
  with `delta t = -1 mod q`, equals `floor(q m / t)` modulo `q`.
* [`mul.rs`](../crates/fhe/src/bfv/noise/mul.rs) proves ciphertext
  multiplication, [`switching.rs`](../crates/fhe/src/bfv/noise/switching.rs)
  key switching and modulus switching, and
  [`automorphism.rs`](../crates/fhe/src/bfv/noise/automorphism.rs) the Galois
  automorphisms `X -> X^k` and rotations. With `S` the bound on the secret
  key, `K = 1 + N S` and `K2 = 1 + N S + N^2 S^2`:

  | Operation | Rule | Bound |
  | --- | --- | --- |
  | Multiply, square | `rule_mul`, `mul_bound_suffices` | `B` with `2^33 (B - 1 - K2) >= N (B1 + B2 + 2) (t K (2^32 + 1) + 3 * 2^31)` |
  | Key switching | `rule_key_switch` | adds `R` with `P (R - 1 - N S) >= k N D Be` |
  | Relinearize | `rule_relinearize` | `B1 + R` |
  | Automorphism | `rule_automorphism` | `B1 + 1` |
  | Rotate rows or columns | `rule_rotate` | `B1 + 1 + R` |
  | Switch down by `q_l` | `rule_switch_down` | `B` with `2 q_l B >= 2 B1 + 2 (q_l - 1) + q_l K` |

  Multiplication requires both inputs to be decryptable. Key switching uses
  `k` digits of at most `D` and keys with errors of at most `Be`, modulo `P q`,
  and divides the result by `P`. The RNS decomposition has one digit per
  modulus `q_i`, with `D = max q_i - 1`; the bit decomposition of a single
  modulus has `D = 2^b - 1`. `P` is 1 when the key is at the level of the
  ciphertext. Inner sums chain rotations and additions.
* [`external.rs`](../crates/fhe/src/bfv/noise/external.rs) proves the RGSW
  external product and the l1 norm of a monomial:

  | Operation | Rule | Bound |
  | --- | --- | --- |
  | External product with an RGSW encryption of `p` | `rule_external_product` | `|p|_1 (B1 + 1) + R0 + R1` |
  | Multiply by `X^k` or `-X^k` | `l1_monomial`, `rule_mul_plaintext` | `B1 + 1` |

  `R0` and `R1` are the noise of key switching the two parts with the keys
  for `p` and `p s`. `NoiseBound::multiply_rgsw` uses `|p|_1 <= N (t - 1)`,
  whatever the plaintext. Each level of the oblivious expansion adds and
  subtracts a rotation and multiplies the difference by `-X^(N - 2^l)`, so
  every output is bounded by `2 B + R + 3` after a level. Dot products with
  plaintexts chain `rule_mul_plaintext` and `rule_add`.
* [`accum.rs`](../crates/fhe/src/bfv/noise/accum.rs) proves the product
  accumulator, which rounds a sum of `k` tensor products once. Rounding each
  product separately gives the multiplication bounds `M_i`, and rounding the
  sum once instead moves each part by at most `k + 1`:

  | Operation | Rule | Bound |
  | --- | --- | --- |
  | Sum of `k` products | `rule_mul`, `rule_add_phases`, `approx_rounds_add`, `rule_accumulate` | `sum M_i + (k - 1) + (k + 1) K2` |
* [`multiparty.rs`](../crates/fhe/src/bfv/noise/multiparty.rs) proves the
  aggregation of the multiparty shares and the collective relinearization
  key. With `P` parties, flooding noise of at most `F` per party, and `S`,
  `E` the sums of the parties' key and error bounds:

  | Operation | Rule | Bound |
  | --- | --- | --- |
  | Secret key switching, decryption | `rule_secret_key_switch`, `poly_sum_bound` | `B1 + P F` |
  | Public key switching | `rule_public_key_switch`, `rule_encrypt_public_key` | `B1 + N (P Be) Bp + P F + N (P Be) S'` |
  | Collective relinearization key | `rule_collective_key`, `collective_key_error` | key errors of at most `2 N S E + 2 E` |

  `Bp` and `S'` are the noise and the secret bound of the output public key.
  The collective key encrypts `g_i S^2` with that error, so relinearization
  follows `rule_key_switch` with `Be = 2 N S E + 2 E`.
* [`bound.rs`](../crates/fhe/src/bfv/noise/bound.rs) implements the numbers
  `NoiseBound` stores, `mantissa * 2^exponent` with a 64-bit mantissa, and one
  function per rule. Each is proved never to return less than the exact bound
  of its rule; it returns `None`, reported as an error, if the exponent would
  overflow.

`--no-cheating` checks that the proofs contain no assumption.

## What is trusted

* That the production code implements the model: the RNS and NTT arithmetic
  of `Ciphertext` and the keys in `bfv/ops` and `bfv/keys`. The NTT products
  and the RNS scaler kernel have their own proofs; connecting them to this
  model is future work. Tests compare the exact noise of every operation with
  its bound.
* That keys and encryption errors have coefficients of absolute value at most
  `2 variance`, as returned by the centered binomial sampler of `fhe-util`.
  A bound for an imported key that breaks this does not hold.
* That the multiparty public key is the sum of the parties' keys, each
  generated by this library.
* The `BigUint` conversions in `noise.rs`: the exact value of a stored bound,
  and the rounding up of a large integer. These are tested with proptest.
* That decryption rounds exactly. The library rounds with the RNS scaler,
  whose accuracy is proved in `fhe-math`.
* For multiplication, three properties of the RNS scalers, stated as the
  hypotheses of `rule_mul`:
  * the basis extension returns representatives of the input parts of
    absolute value at most `(1/2 + 2^-33) q`;
  * the down-scaler rounds `t x / q` with an error of at most 1, from the
    accuracy `1/2 + epsilon` of `scaling_accuracy`;
  * the tensor product does not wrap modulo the extended modulus.
    `NoiseBound::multiply` checks that the extended modulus is at least
    `4 N q^2`, which suffices.
* That `switch_down` and the division by `P` in key switching round each
  coefficient to within `1/2` and `1` of the exact quotient.
* That relinearization and Galois keys encrypt `g_i P f`, where `g_i` are the
  digit weights and `f` is `s^2` or the image of `s`, with the errors of a
  single secret key, or for relinearization keys of several parties, that
  they come from the multiparty protocol. `NoiseBound::relinearize` treats a
  key of several parties as collective; use
  `NoiseBound::relinearize_collective` for a collective key of one party.
  Galois keys of several parties are rejected.
* That the multiparty shares are computed as stated above, with flooding
  noise uniform in `[-F, F)` and the other errors and ephemeral keys of at
  most `2 variance`.

Multiplication plans with a custom scaling or extended basis are not
covered: `NoiseBound::multiply_with_plan` rejects them.

## Coverage

Supported: fresh encryption with a secret key or a public key at any level,
addition, subtraction, negation, adding, subtracting and multiplying
plaintexts, ciphertext multiplication and squaring, relinearization,
rotations of rows and columns, inner sums, oblivious expansion, RGSW external
products, dot products with plaintexts, modulus switching, and multiplication
plans with the default scaling, including their prepared operands, which
compute the same product. `Parameters::supported_depth` counts the squarings
with relinearization that the bound allows.

The product accumulator, the collective relinearization key and the
aggregation of decryption and key switching shares are covered too, and
`NoiseFlooding` takes a `NoiseBound`.

Not covered: Galois keys of several parties, and multiplication plans with a
custom scaling or extended basis.

## Depth

The bounds use the infinity norm with expansion factor `N`. The table compares
the number of squarings with relinearization that the bound allows with the
measured noise of random encryptions, and with the same formulas using the
expansion factor `2 sqrt(N)` that a bound in the canonical embedding would
roughly give. It is printed by the ignored test `depth_table`.

| `N` | `log q` | `log t` | Proved | `2 sqrt(N)` estimate | Measured |
| --- | --- | --- | --- | --- | --- |
| 4096 | 109 | 17 | 1 | 2 | 2 |
| 8192 | 218 | 17 | 3 | 4 | 5 |
| 16384 | 438 | 17 | 8 | 10 | 11 |
| 4096 | 109 | 40 | 0 | 1 | 1 |
| 8192 | 218 | 40 | 2 | 2 | 3 |
| 16384 | 438 | 40 | 5 | 6 | 7 |

At `N = 16384` with a 17-bit `t`, each squaring adds about 48 bits to the
proved bound and about 32 bits to the measured noise of random inputs. The measured
depth does not hold for adversarial inputs.

## Tests

[`noise/tests.rs`](../crates/fhe/src/bfv/noise/tests.rs) checks that the
exact noise never exceeds the bound, for random circuits at `N = 16` and every
operation at `N = 1024`. It reproduces two adversarial patterns, where the
noise grows linearly while a `sqrt` heuristic predicts much less:

* repeated multiplication by `sum_j x^j`, as in Choe, Kang and Stehlé, of a
  fresh ciphertext with the largest possible error;
* adding copies of one ciphertext;
* squaring, twice, an encryption of the largest message whose mask has every
  coefficient close to `q / 2` and whose error is the largest possible, as an
  adversary approaches by adding selected encryptions of zero.

Other tests cover products at `N = 16` and `N = 1024`, relinearization with a
key at the level of the ciphertext and with a special modulus, rotations and
inner sums with RNS digits and with a bit decomposition, modulus switching,
public-key encryption at every level, multiplication plans, expansion,
RGSW products with the largest and a random plaintext, dot products and
`supported_depth`.

It also checks that the fresh public-key bound equals
`B (1 + 2 N B)`, the bound of Kim, Polyakov and Zucca with `delta = N`.
