//! Fiduwave mlang: a MATLAB-compatible language for the command window,
//! the script editor and the `script.matlab` block.
//!
//! The crate is self-contained: it owns its lexer, parser, interpreter,
//! value model, built-in library and a small plot model (`plot`) that the
//! application and the pipeline convert into their own figure types.

pub mod ast;
pub mod builtins;
pub mod complete;
pub mod error;
pub mod format;
pub mod host;
pub mod index;
pub mod interp;
pub mod lexer;
pub mod ops;
pub mod parser;
pub mod plot;
pub mod value;

pub use error::{Flow, MlError, MlResult};
pub use interp::Interp;
pub use plot::{AxesDoc, FigureDoc, PlotState, SeriesDoc, SeriesKindDoc};
pub use value::{Cell, FuncHandle, Matrix, Struct, Value};

/// Number of built-in functions in the library.
pub fn builtin_count() -> usize {
    builtins::count()
}
