//! Serialization of the messages exchanged by the multiparty protocols.

use std::sync::Arc;

use fhe_math::rq::{Context, Ntt, Poly};
use prost::Message;

use super::round::{R1, R1Aggregated, R2, Round};
use super::{
    CommonRandomPoly, DecryptionShare, PublicKeyShare, PublicKeySwitchShare, RelinKeyShare,
    SecretKeySwitchShare,
};
use crate::bfv::{Ciphertext, Parameters, wire::preflight};
use crate::error::{
    CiphertextError, CiphertextOperation, MultipartyError, SerializationError, SerializedObject,
    SerializedPolynomialComponent,
};
use crate::proto::mbfv as proto;
use crate::{DecodeLimits, Error, Result};

/// Check the resource limits, then decode a protobuf message.
fn decode<M: Message + Default>(
    bytes: &[u8],
    object: SerializedObject,
    par: &Parameters,
    limits: &DecodeLimits,
) -> Result<M> {
    preflight(bytes, object, Some(par), limits)?;
    M::decode(bytes).map_err(|source| SerializationError::Decode { object, source }.into())
}

/// Decode a polynomial that is public once its share has been sent.
fn public_poly(bytes: &[u8], ctx: &Arc<Context>, limits: &DecodeLimits) -> Result<Poly<Ntt>> {
    let mut poly = Poly::<Ntt>::from_bytes_with_limits(bytes, ctx, limits)?;
    poly.allow_variable_time_computations(crate::VariableTime::new(
        crate::PublicData::assert_public(),
    ));
    Ok(poly)
}

/// Check a ciphertext supplied as the input of a key-switching protocol.
fn validate_input_ciphertext(ct: &Ciphertext) -> Result<()> {
    ct.validate_for(&ct.par)?;
    if ct.len() != 2 {
        return Err(CiphertextError::InvalidPolynomialCount {
            operation: CiphertextOperation::MultipartyKeySwitch,
            actual: ct.len(),
            expected: 2,
        }
        .into());
    }
    Ok(())
}

impl CommonRandomPoly {
    /// Serialize as protobuf.
    #[must_use]
    pub fn to_bytes(&self) -> Vec<u8> {
        proto::CommonRandomPoly {
            poly: self.poly.to_bytes(),
            moduli_count: self.poly.ctx().moduli().len() as u32,
        }
        .encode_to_vec()
    }

    /// Import validated protobuf bytes. The level is part of the encoding.
    ///
    /// This does not establish that the polynomial is random. All parties must
    /// obtain it from a common source they trust.
    pub fn from_bytes(bytes: &[u8], par: &Parameters) -> Result<Self> {
        Self::from_bytes_with_limits(bytes, par, &DecodeLimits::default())
    }

    /// Import with explicit resource bounds checked before allocation.
    pub fn from_bytes_with_limits(
        bytes: &[u8],
        par: &Parameters,
        limits: &DecodeLimits,
    ) -> Result<Self> {
        let message: proto::CommonRandomPoly =
            decode(bytes, SerializedObject::CommonRandomPoly, par, limits)?;
        let level = par
            .moduli()
            .len()
            .checked_sub(message.moduli_count as usize)
            .ok_or(MultipartyError::IncompatibleShares)?;
        let ctx = par.context_at_level(level)?;
        Ok(Self {
            poly: Poly::<Ntt>::from_bytes_with_limits(&message.poly, ctx, limits)?,
        })
    }
}

impl PublicKeyShare {
    /// Serialize as protobuf, without the common random polynomial.
    #[must_use]
    pub fn to_bytes(&self) -> Vec<u8> {
        proto::PublicKeyShare {
            p0: self.p0_share.to_bytes(),
        }
        .encode_to_vec()
    }

    /// Import validated protobuf bytes, binding the share to the parameters and
    /// to the common random polynomial `crp` used in this protocol execution.
    pub fn from_bytes(bytes: &[u8], par: &Parameters, crp: CommonRandomPoly) -> Result<Self> {
        Self::from_bytes_with_limits(bytes, par, crp, &DecodeLimits::default())
    }

    /// Import with explicit resource bounds checked before allocation.
    pub fn from_bytes_with_limits(
        bytes: &[u8],
        par: &Parameters,
        crp: CommonRandomPoly,
        limits: &DecodeLimits,
    ) -> Result<Self> {
        let ctx = par.context_at_level(0)?;
        if crp.poly.ctx() != ctx {
            return Err(MultipartyError::IncompatibleShares.into());
        }
        let message: proto::PublicKeyShare =
            decode(bytes, SerializedObject::PublicKeyShare, par, limits)?;
        Ok(Self {
            par: par.clone(),
            crp,
            p0_share: public_poly(&message.p0, ctx, limits)?,
        })
    }
}

impl<R: Round> RelinKeyShare<R> {
    /// Serialize as protobuf, with a tag identifying the round. A second-round
    /// share does not include the first-round aggregation.
    #[must_use]
    pub fn to_bytes(&self) -> Vec<u8> {
        proto::RelinKeyShare {
            h0: self.h0.iter().map(Poly::to_bytes).collect(),
            h1: self.h1.iter().map(Poly::to_bytes).collect(),
            round: R::WIRE_ROUND,
        }
        .encode_to_vec()
    }

    fn decode_with_dependency(
        bytes: &[u8],
        par: &Parameters,
        last_round: R::RelinDependency,
        limits: &DecodeLimits,
    ) -> Result<Self> {
        let ctx = par.context_at_level(0)?;
        let message: proto::RelinKeyShare =
            decode(bytes, SerializedObject::RelinKeyShare, par, limits)?;
        if message.round != R::WIRE_ROUND {
            return Err(Error::SerializationError(
                SerializationError::InvalidRelinKeyShareRound {
                    actual: message.round,
                    expected: R::WIRE_ROUND,
                },
            ));
        }
        let polynomials = |values: &[Vec<u8>], component| -> Result<Box<[Poly<Ntt>]>> {
            let expected = ctx.moduli().len();
            if values.len() != expected {
                return Err(Error::SerializationError(
                    SerializationError::WrongPolynomialCount {
                        component,
                        expected,
                        actual: values.len(),
                    },
                ));
            }
            values
                .iter()
                .map(|value| Ok(Poly::<Ntt>::from_bytes_with_limits(value, ctx, limits)?))
                .collect()
        };
        Ok(Self {
            par: par.clone(),
            h0: polynomials(&message.h0, SerializedPolynomialComponent::RelinKeyShareH0)?,
            h1: polynomials(&message.h1, SerializedPolynomialComponent::RelinKeyShareH1)?,
            last_round,
        })
    }
}

macro_rules! impl_first_round_from_bytes {
    ($($round:ty),+ $(,)?) => {
        $(
        impl RelinKeyShare<$round> {
            /// Import validated protobuf bytes, binding the share to the
            /// parameters. Bytes from another round are rejected.
            pub fn from_bytes(bytes: &[u8], par: &Parameters) -> Result<Self> {
                Self::from_bytes_with_limits(bytes, par, &DecodeLimits::default())
            }

            /// Import with explicit resource bounds checked before allocation.
            pub fn from_bytes_with_limits(
                bytes: &[u8],
                par: &Parameters,
                limits: &DecodeLimits,
            ) -> Result<Self> {
                Self::decode_with_dependency(bytes, par, (), limits)
            }
        }
        )+
    };
}
impl_first_round_from_bytes!(R1, R1Aggregated);

impl RelinKeyShare<R2> {
    /// Import validated protobuf bytes, binding the share to the first-round
    /// aggregation `r1` and its parameters. Bytes from another round are
    /// rejected.
    pub fn from_bytes(bytes: &[u8], r1: &Arc<RelinKeyShare<R1Aggregated>>) -> Result<Self> {
        Self::from_bytes_with_limits(bytes, r1, &DecodeLimits::default())
    }

    /// Import with explicit resource bounds checked before allocation.
    pub fn from_bytes_with_limits(
        bytes: &[u8],
        r1: &Arc<RelinKeyShare<R1Aggregated>>,
        limits: &DecodeLimits,
    ) -> Result<Self> {
        Self::decode_with_dependency(bytes, &r1.par, Arc::clone(r1), limits)
    }
}

impl PublicKeySwitchShare {
    /// Serialize as protobuf, without the input ciphertext.
    #[must_use]
    pub fn to_bytes(&self) -> Vec<u8> {
        proto::PublicKeySwitchShare {
            h0: self.h0_share.to_bytes(),
            h1: self.h1_share.to_bytes(),
        }
        .encode_to_vec()
    }

    /// Import validated protobuf bytes, binding the share to the input
    /// ciphertext `ct` and its parameters.
    pub fn from_bytes(bytes: &[u8], ct: &Ciphertext) -> Result<Self> {
        Self::from_bytes_with_limits(bytes, ct, &DecodeLimits::default())
    }

    /// Import with explicit resource bounds checked before allocation.
    pub fn from_bytes_with_limits(
        bytes: &[u8],
        ct: &Ciphertext,
        limits: &DecodeLimits,
    ) -> Result<Self> {
        validate_input_ciphertext(ct)?;
        let message: proto::PublicKeySwitchShare = decode(
            bytes,
            SerializedObject::PublicKeySwitchShare,
            &ct.par,
            limits,
        )?;
        let ctx = ct.par.context_at_level(ct.level)?;
        Ok(Self {
            par: ct.par.clone(),
            c0: ct.c[0].clone(),
            h0_share: public_poly(&message.h0, ctx, limits)?,
            h1_share: public_poly(&message.h1, ctx, limits)?,
        })
    }
}

impl SecretKeySwitchShare {
    /// Serialize as protobuf, without the input ciphertext.
    #[must_use]
    pub fn to_bytes(&self) -> Vec<u8> {
        proto::SecretKeySwitchShare {
            h: self.h_share.to_bytes(),
        }
        .encode_to_vec()
    }

    /// Import validated protobuf bytes, binding the share to the input
    /// ciphertext `ct` and its parameters.
    pub fn from_bytes(bytes: &[u8], ct: Arc<Ciphertext>) -> Result<Self> {
        Self::from_bytes_with_limits(bytes, ct, &DecodeLimits::default())
    }

    /// Import with explicit resource bounds checked before allocation.
    pub fn from_bytes_with_limits(
        bytes: &[u8],
        ct: Arc<Ciphertext>,
        limits: &DecodeLimits,
    ) -> Result<Self> {
        validate_input_ciphertext(&ct)?;
        let message: proto::SecretKeySwitchShare = decode(
            bytes,
            SerializedObject::SecretKeySwitchShare,
            &ct.par,
            limits,
        )?;
        Self::from_poly_bytes(&message.h, ct, limits)
    }

    fn from_poly_bytes(h: &[u8], ct: Arc<Ciphertext>, limits: &DecodeLimits) -> Result<Self> {
        let par = ct.par.clone();
        let h_share =
            Poly::<Ntt>::from_bytes_with_limits(h, par.context_at_level(ct.level)?, limits)?;
        Ok(Self { par, ct, h_share })
    }
}

impl DecryptionShare {
    /// Serialize as protobuf, without the ciphertext.
    #[must_use]
    pub fn to_bytes(&self) -> Vec<u8> {
        proto::DecryptionShare {
            h: self.sks_share.h_share.to_bytes(),
        }
        .encode_to_vec()
    }

    /// Import validated protobuf bytes, binding the share to the ciphertext
    /// `ct` being decrypted and its parameters.
    pub fn from_bytes(bytes: &[u8], ct: &Arc<Ciphertext>) -> Result<Self> {
        Self::from_bytes_with_limits(bytes, ct, &DecodeLimits::default())
    }

    /// Import with explicit resource bounds checked before allocation.
    pub fn from_bytes_with_limits(
        bytes: &[u8],
        ct: &Arc<Ciphertext>,
        limits: &DecodeLimits,
    ) -> Result<Self> {
        validate_input_ciphertext(ct)?;
        let message: proto::DecryptionShare =
            decode(bytes, SerializedObject::DecryptionShare, &ct.par, limits)?;
        Ok(Self {
            sks_share: SecretKeySwitchShare::from_poly_bytes(&message.h, Arc::clone(ct), limits)?,
        })
    }
}
