//! Protobuf for the `fhe` crate.

/// Protobuf for the BFV encryption scheme.
pub mod bfv;
/// Protobuf for the multiparty BFV protocols.
#[cfg(feature = "experimental-mbfv")]
pub mod mbfv;
