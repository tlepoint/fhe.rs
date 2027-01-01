# Changelog

Notable changes to `fhe`, `fhe-math` and `fhe-util`. Notes for earlier versions
are on the [releases page](https://github.com/tlepoint/fhe.rs/releases).

## [Unreleased]

### Added

- `bfv::evaluation::NoiseBound`: a public worst-case bound on the noise of a
  BFV ciphertext, updated alongside a circuit without the secret key. It holds
  for every plaintext, ciphertext and order of operations, including inputs
  chosen by an attacker as in the attacks of Choe, Kang and Stehlé (ePrint
  2026/2546). Each bound is proved with Verus; see
  [verification/noise-bounds.md](verification/noise-bounds.md). It covers
  fresh encryption, addition, subtraction, negation, adding and multiplying
  plaintexts, ciphertext multiplication and squaring, relinearization,
  rotations, inner sums, oblivious expansion, RGSW external products, dot
  products with plaintexts, modulus switching and multiplication plans with
  the default scaling, the product accumulator, collective relinearization
  keys, and the aggregation of multiparty shares.
- `Parameters::supported_depth`: the number of squarings with
  relinearization that `NoiseBound` guarantees to decrypt.

### Changed

- `mbfv::NoiseFlooding::new` takes the `NoiseBound` of the ciphertext instead
  of its parameters, level and a `BigUint` bound, and `output_noise_bound`
  and `public_key_switch_output_noise_bound` return a `NoiseBound`, so that
  the bound of a later protocol follows from the earlier one. Replace
  `NoiseFlooding::fresh_ciphertext_noise_bound(par, level, parties)` with
  `NoiseBound::fresh_public_key(par, level, parties)`, and track the
  operations of the circuit with the methods of `NoiseBound`.

## [0.2.0] - 2026-12-27

This release fixes incorrect decryptions and timing leaks in 0.1.1, and
redesigns the public API. Almost all code written for 0.1.1 needs changes; see
[Upgrading from 0.1.1](#upgrading-from-011).

`fhe`, `fhe-math` and `fhe-util` are all released as 0.2.0. The `fhe-traits`
crate is discontinued: its last version is 0.1.1.

### Requirements

- Rust 1.91.1 or newer (was 1.73).
- `rand` 0.10, `num-bigint` 0.5 and `ndarray` 0.17.2, whose types appear in the
  public API.

### Security

- Key switching always ran in variable time, even on secret inputs. It now does
  so only when its input allows it.
- RNS scaling, which decryption uses, no longer branches on the sign of a
  secret-dependent value.
- RNS scaling checked its input dimensions only in debug builds, so a wrong
  length could read out of bounds in release builds. It now always checks them.
- Deserialization rejects malformed input that 0.1.1 accepted: wrong polynomial
  degrees, non-canonical coefficients and invalid key-switching parameters.
  Limits on input and expanded sizes apply by default, and `DecodeLimits`
  adjusts them.
- Variable-time operations require an explicit `VariableTime` token.
- Multiparty BFV (experimental): decryption and key-switching shares revealed the
  ciphertext noise, which depends on the secret keys. They now carry flooding
  noise, sized by `NoiseFlooding` from a bound on the ciphertext noise that the
  caller supplies. The library cannot detect a bound that is too low (#410).

### Fixed

- Decryption could return wrong results with nine or more 62-bit ciphertext
  moduli, because RNS scaling misread the sign of a large correction (#413).
- Decryption was wrong when the plaintext modulus was at least as large as the
  first ciphertext modulus.
- Signed decoding returned the wrong sign for the largest positive value under
  an odd plaintext modulus. For example, 576 modulo 1153 decoded as -577.
- Modifying a ciphertext's polynomials and then serializing it could restore the
  original polynomial on import.
- Multiplying by an empty ciphertext on the right produced an invalid
  ciphertext or a panic.
- Secret-key encryption ignored the caller's random number generator when
  choosing its seed, so seeded generators did not give reproducible ciphertexts.
- `Poly::substitute` accepted an exponent from another context and returned an
  incomplete result, and `multiply_inverse_power_of_x` overflowed for powers
  above twice the degree.
- Operations other than multiplication now panic on polynomials with lazy
  coefficients instead of returning wrong results (#417).
- Multiparty BFV (experimental): public key switching rejects three-part
  ciphertexts, which it used to switch incorrectly.

### Added

- Plaintext moduli larger than 62 bits (#358).
- Error variances up to 32, instead of 16, contributed by @dancewithheart
  (#376).
- `bfv::evaluation::MultiplicationPlan`, which replaces `Multiplicator` and can
  prepare an operand that is multiplied repeatedly.
- `CiphertextProductAccumulator` to sum ciphertext products before scaling.
- `bfv::packing` for compact plaintext storage, and reusable dot-product
  workspaces, both useful for private information retrieval.
- Multiparty BFV (experimental): `to_bytes` and `from_bytes` for common random
  polynomials and all shares. Applications must still authenticate messages and
  bind them to a session (#418).

### Changed

- Multiparty BFV requires the `experimental-mbfv` feature. It is incomplete and
  must not be used to protect sensitive data.
- `Poly` carries its representation in its type: `Poly<PowerBasis>`, `Poly<Ntt>`
  or `Poly<NttShoup>` (#364).
- Errors are typed, and live in `fhe::error` and `fhe_math::error`. More invalid
  inputs return an error instead of panicking.
- BFV parameters are validated when they are built.
- The `fhe-util` transcoding functions return a `Result` instead of silently
  truncating words.
- The `tfhe-ntt` dependency is optional, and `tfhe-ntt-nightly` is removed.

### Performance

- Optimized the forward NTT, BFV multiplication, Galois key switching and
  plaintext dot products, and reduced allocations.

### Verification

- Modular arithmetic, bit packing, the native NTT and the integer kernel of RNS
  scaling are verified with [Verus](https://github.com/verus-lang/verus). The
  [verification guide](verification/README.md) lists what the proofs cover and
  what they assume (#395, #399, #414, #416).

### Upgrading from 0.1.1

Remove `fhe-traits` from your dependencies. Its traits are now methods on the
types themselves.

| 0.1.1 | 0.2.0 |
| --- | --- |
| `BfvParametersBuilder::new()` | `Parameters::builder()` |
| `set_degree`, `set_moduli`, `set_moduli_sizes` | `degree`, `ciphertext_moduli`, `ciphertext_modulus_bits` |
| `set_plaintext_modulus`, `set_variance` | `plaintext_modulus`, `noise_variance` |
| `build_arc()` returning `Arc<BfvParameters>` | `build()` returning `Parameters` |
| `BfvParameters::default_parameters_128` | `Parameters::profiles_128`, `Parameters::profile_128` |
| `SecretKey::random`, `PublicKey::new` | `SecretKey::generate`, `PublicKey::from_secret_key` |
| `Encoding::poly()`, `Encoding::simd()` | `Encoding::Polynomial`, `Encoding::Simd` |
| `Plaintext::try_encode(&values, encoding, &par)` | `Plaintext::encode(&par, &values, encoding)`, or `encode_signed` for `i64` |
| `Vec::<u64>::try_decode(&pt, encoding)` | `pt.decode(encoding)`, or `decode_signed` for `i64` |
| `try_encrypt`, `try_decrypt` | `encrypt`, `decrypt` |
| `&a + &b`, `&a - &b`, `&a * &b` on ciphertexts | `a.add(&b)?`, `a.subtract(&b)?`, `a.multiply(&b)?` |
| `rk.relinearizes(&mut ct)` | `rk.relinearize(&mut ct)` |
| `Multiplicator::default(&rk)` | `MultiplicationPlan::with_relinearization(&rk)` |
| `computes_inner_sum`, `rotates_rows`, `rotates_columns_by`, `expands` | `inner_sum`, `rotate_rows`, `rotate_columns`, `expand` |
| `PlaintextVec` | `Plaintext::encode_chunks` |
| `RGSWCiphertext` | `bfv::evaluation::RgswCiphertext` |

Evaluation keys, including `RelinearizationKey`, moved to `bfv::evaluation`.

[0.2.0]: https://github.com/tlepoint/fhe.rs/compare/v0.1.1...v0.2.0
