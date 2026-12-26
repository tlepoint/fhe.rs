// Expect indexing in multiparty BFV cryptographic operations for performance
#![expect(
    clippy::indexing_slicing,
    reason = "performance or example code relies on validated indices"
)]

//! Experimental implementation of the Multiparty BFV scheme, as described by
//! Christian Mouchet et. al. in [Multiparty Homomorphic Encryption from
//! Ring-Learning-with-Errors](https://eprint.iacr.org/2020/304.pdf).
//!
//! # Security warning
//!
//! This module is incomplete and has not been independently audited. In
//! particular, common-reference-string generation is not fully implemented, and
//! the protocols only consider passive adversaries. It must not be used in
//! production or to protect sensitive data.
//!
//! Decryption and key switching hide the ciphertext noise with
//! [`NoiseFlooding`]. This only protects the secret keys if the caller supplies
//! a correct bound on the ciphertext noise; read its documentation first.
//!
//! # Exchanging shares
//!
//! Shares, common random polynomials and the first-round relinearization
//! aggregate have `to_bytes` and `from_bytes` methods. A serialized share only
//! holds what its party computed. The public inputs of the protocol, such as
//! the common random polynomial or the input ciphertext, are not repeated:
//! `from_bytes` takes the receiver's own copy, so a sender cannot replace them.
//!
//! Decoding checks that the bytes are well formed for these inputs. It cannot
//! detect that a sender used different ones, in which case the aggregated
//! result is wrong. It does not authenticate the sender either. Applications
//! must provide authenticated channels, and bind each message to a protocol
//! session and to the kind of share it carries.
//!
//! Anyone holding every [`DecryptionShare`] and the ciphertext can recover the
//! plaintext.
//!
//! The module is available only with the `experimental-mbfv` Cargo feature.

mod aggregate;
mod crp;
mod noise_flooding;
mod public_key_gen;
mod public_key_switch;
mod relin_key_gen;
pub mod round;
mod secret_key_switch;
mod serialization;

pub use aggregate::{Aggregate, AggregateIter};
pub use crp::CommonRandomPoly;
pub use noise_flooding::NoiseFlooding;
pub use public_key_gen::PublicKeyShare;
pub use public_key_switch::PublicKeySwitchShare;
pub use relin_key_gen::{RelinKeyGenerator, RelinKeyShare};
pub use secret_key_switch::{DecryptionShare, SecretKeySwitchShare};
