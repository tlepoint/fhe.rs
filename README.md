# fhe.rs: Fully Homomorphic Encryption in Rust

[![continuous integration](https://github.com/tlepoint/fhe.rs/actions/workflows/rust.yml/badge.svg?branch=main)](https://github.com/tlepoint/fhe.rs/actions/workflows/rust.yml) [![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT) [![Code coverage](https://codecov.io/gh/tlepoint/fhe.rs/branch/main/graph/badge.svg)](https://codecov.io/gh/tlepoint/fhe.rs)

This repository contains the `fhe.rs` library, a cryptographic library in Rust for Ring-LWE-based homomorphic encryption, developed by [Tancrède Lepoint](https://tancre.de).
For more information about the library, see [fhe.rs](https://fhe.rs).

The library features:

* An implementation of an RNS variant of the Brakerski-Fan-Vercauteren (BFV) homomorphic encryption scheme;
* Performance comparable to or better than state-of-the-art libraries in C++ and Go;
* Modular arithmetic, bit packing, the native NTT and the integer kernel of RNS scaling verified with [Verus](https://github.com/verus-lang/verus) (see [what the proofs cover](verification/README.md));
* Public worst-case bounds on the noise of BFV ciphertexts, also verified with Verus (not yet released; see [noise-bounds.md](verification/noise-bounds.md)).

> **Note**
> This library is **not** related to the `tfhe-rs` library (a.k.a. `concrete`), Zama's fully homomorphic encryption in Rust, available at [tfhe.rs](https://github.com/zama-ai/tfhe-rs).

## fhe.rs crates

`fhe.rs` is implemented using the Rust programming language. The ecosystem is composed of three public crates (packages):

* [![fhe crate version](https://img.shields.io/crates/v/fhe.svg)](https://crates.io/crates/fhe) [`fhe`](https://crates.io/crates/fhe): This crate contains the implementations of the homomorphic encryption schemes;
* [![fhe-math crate version](https://img.shields.io/crates/v/fhe-math.svg)](https://crates.io/crates/fhe-math) [`fhe-math`](https://crates.io/crates/fhe-math): This crate contains the core mathematical operations for the `fhe` crate;
* [![fhe-util crate version](https://img.shields.io/crates/v/fhe-util.svg)](https://crates.io/crates/fhe-util) [`fhe-util`](https://crates.io/crates/fhe-util): This crate contains utility functions for the `fhe` crate.

### Installation

To install, add the following to your project's `Cargo.toml` file:

```toml
[dependencies]
fhe = "0.2.0"
```

The latest release is [0.2.0](https://crates.io/crates/fhe/0.2.0), built from the [`v0.2.0`](https://github.com/tlepoint/fhe.rs/tree/v0.2.0) tag. Development happens on `main`, which may be ahead of the latest release; see the [changelog](CHANGELOG.md) for unreleased changes.

## Minimum supported version / toolchain

Rust **1.91.1** or newer (Rust 2024 edition).

## ⚠️ Security / Stability

The implementations contained in the `fhe.rs` ecosystem have never been independently audited for security.

Use at your own risk.
