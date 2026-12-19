//! The error type.

use std::fmt;

/// Why a call failed.
///
/// The variant says what kind of problem it is; [`Display`](fmt::Display) gives the
/// details, worded as PyMatching words them where it has the same error. A failed call
/// leaves the [`Matching`](crate::Matching) as it was, ready for the next one.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Error {
    /// Detector error model text that doesn't parse.
    Parse {
        /// The line, counted from 1.
        line: usize,
        /// What is wrong with it.
        message: String,
    },
    /// An edge, graph or detector error model the decoder can't take: a NaN weight, a
    /// probability outside [0, 1], a parallel edge with [`MergeStrategy::Disallow`], a
    /// weight or node past the limits, and the like.
    ///
    /// [`MergeStrategy::Disallow`]: crate::MergeStrategy::Disallow
    InvalidModel(String),
    /// Detection events that aren't nodes of the graph, or that repeat.
    InvalidSyndrome(String),
    /// The detection events can't be paired up: a connected part of the graph without a
    /// boundary has an odd number of them.
    NoPerfectMatching,
    /// Something the decoder doesn't do, such as correlated decoding of a graph loaded
    /// without correlations.
    Unsupported(String),
}

impl Error {
    pub(crate) fn model(message: impl Into<String>) -> Error {
        Error::InvalidModel(message.into())
    }
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Error::Parse { line, message } => write!(f, "line {line}: {message}"),
            Error::InvalidModel(m) | Error::InvalidSyndrome(m) | Error::Unsupported(m) => {
                f.write_str(m)
            }
            Error::NoPerfectMatching => f.write_str(
                "No perfect matching could be found. This likely means that the syndrome has \
                 odd parity in the support of a connected component without a boundary.",
            ),
        }
    }
}

impl std::error::Error for Error {}
