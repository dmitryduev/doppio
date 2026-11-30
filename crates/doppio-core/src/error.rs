/// The one error type of the workspace. Physics code fails loudly: no silent zero-filling.
#[derive(Debug, thiserror::Error)]
pub enum Error {
    #[error("io: {0}")]
    Io(#[from] std::io::Error),
    #[error("parse error in {what}: {detail}")]
    Parse { what: String, detail: String },
    #[error("{what} out of range: {detail}")]
    OutOfRange { what: String, detail: String },
    #[error("missing {0}")]
    Missing(String),
    #[error("no convergence: {0}")]
    Convergence(String),
    #[error("{0}")]
    Other(String),
}

impl Error {
    pub fn parse(what: impl Into<String>, detail: impl Into<String>) -> Self {
        Error::Parse { what: what.into(), detail: detail.into() }
    }
    pub fn out_of_range(what: impl Into<String>, detail: impl Into<String>) -> Self {
        Error::OutOfRange { what: what.into(), detail: detail.into() }
    }
}

pub type Result<T> = std::result::Result<T, Error>;
