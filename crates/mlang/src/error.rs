//! Errors of the language: a message and a MATLAB-style identifier, plus the control-flow
//! signals (`break`, `continue`, `return`) that travel the same way.

use std::fmt;

#[derive(Clone, Debug, PartialEq)]
pub struct MlError {
    pub identifier: String,
    pub message: String,
    /// Where it happened (line of the script, when known).
    pub line: Option<usize>,
}

impl MlError {
    pub fn new(identifier: &str, message: impl Into<String>) -> MlError {
        MlError { identifier: identifier.to_string(), message: message.into(), line: None }
    }
    pub fn msg(message: impl Into<String>) -> MlError {
        MlError { identifier: String::new(), message: message.into(), line: None }
    }
    pub fn undefined(name: &str) -> MlError {
        MlError::new("MATLAB:UndefinedFunction", format!("Unrecognized function or variable '{name}'."))
    }
    pub fn args(what: &str) -> MlError {
        MlError::new("MATLAB:narginchk", what)
    }
    pub fn at_line(mut self, line: usize) -> MlError {
        if self.line.is_none() {
            self.line = Some(line);
        }
        self
    }
}

impl fmt::Display for MlError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.message)
    }
}

impl std::error::Error for MlError {}

impl From<fiduwave_dsp::DspError> for MlError {
    fn from(e: fiduwave_dsp::DspError) -> MlError {
        MlError::new("Fiduwave:engine", e.to_string())
    }
}

pub type MlResult<T> = Result<T, MlError>;

/// Non-error ways to leave a block of statements.
#[derive(Clone, Debug, PartialEq)]
pub enum Flow {
    Error(MlError),
    Break,
    Continue,
    Return,
}

impl From<MlError> for Flow {
    fn from(e: MlError) -> Flow {
        Flow::Error(e)
    }
}

pub type FlowResult<T> = Result<T, Flow>;
