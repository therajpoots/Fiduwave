//! Syntax tree of scripts and functions.

#[derive(Clone, Debug, PartialEq)]
pub enum Expr {
    Num(f64),
    Imag(f64),
    Str(String),
    Ident(String),
    /// A bare `:` inside an index list.
    Colon,
    /// `end` inside an index list.
    End,
    /// `[a, b; c, d]`: rows of elements.
    Matrix(Vec<Vec<Expr>>),
    /// `{a, b; c, d}`.
    Cell(Vec<Vec<Expr>>),
    /// `base(args)`: a call or an index, decided when evaluated.
    Index {
        base: Box<Expr>,
        args: Vec<Expr>,
    },
    /// `base{args}`.
    CellIndex {
        base: Box<Expr>,
        args: Vec<Expr>,
    },
    /// `base.name`.
    Field {
        base: Box<Expr>,
        name: String,
    },
    /// `base.(expr)`.
    DynField {
        base: Box<Expr>,
        name: Box<Expr>,
    },
    Unary {
        op: &'static str,
        e: Box<Expr>,
    },
    Binary {
        op: &'static str,
        l: Box<Expr>,
        r: Box<Expr>,
    },
    /// `e'` (`ctranspose`) or `e.'` (`transpose`).
    Postfix {
        op: &'static str,
        e: Box<Expr>,
    },
    Range {
        start: Box<Expr>,
        step: Option<Box<Expr>>,
        end: Box<Expr>,
    },
    AnonFunc {
        params: Vec<String>,
        body: Box<Expr>,
        text: String,
    },
    FuncHandle(String),
}

#[derive(Clone, Debug, PartialEq)]
pub enum LValue {
    Ident(String),
    /// `~` in an output list: the value is discarded.
    Ignore,
    Index {
        base: Box<LValue>,
        args: Vec<Expr>,
    },
    CellIndex {
        base: Box<LValue>,
        args: Vec<Expr>,
    },
    Field {
        base: Box<LValue>,
        name: String,
    },
    DynField {
        base: Box<LValue>,
        name: Box<Expr>,
    },
}

impl LValue {
    pub fn root_name(&self) -> Option<&str> {
        match self {
            LValue::Ident(n) => Some(n),
            LValue::Ignore => None,
            LValue::Index { base, .. } | LValue::CellIndex { base, .. } | LValue::Field { base, .. } | LValue::DynField { base, .. } => {
                base.root_name()
            }
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub enum Stmt {
    /// An expression statement; `print` when no semicolon follows.
    Expr {
        e: Expr,
        print: bool,
        line: usize,
    },
    /// `a = e`, `a(i) = e`, `[a, b] = e`.
    Assign {
        targets: Vec<LValue>,
        e: Expr,
        print: bool,
        line: usize,
    },
    /// Multiple-output assignment: `[a, b] = f(x)`.
    MultiAssign {
        targets: Vec<LValue>,
        e: Expr,
        print: bool,
        line: usize,
    },
    If {
        clauses: Vec<(Expr, Vec<Stmt>)>,
        otherwise: Option<Vec<Stmt>>,
        line: usize,
    },
    For {
        var: String,
        iter: Expr,
        body: Vec<Stmt>,
        line: usize,
    },
    While {
        cond: Expr,
        body: Vec<Stmt>,
        line: usize,
    },
    Switch {
        e: Expr,
        cases: Vec<(Expr, Vec<Stmt>)>,
        otherwise: Option<Vec<Stmt>>,
        line: usize,
    },
    TryCatch {
        body: Vec<Stmt>,
        var: Option<String>,
        handler: Vec<Stmt>,
        line: usize,
    },
    Break,
    Continue,
    Return,
    Global(Vec<String>),
}

#[derive(Clone, Debug, PartialEq)]
pub struct FuncDef {
    pub name: String,
    pub params: Vec<String>,
    pub outputs: Vec<String>,
    pub body: Vec<Stmt>,
    pub line: usize,
}

#[derive(Clone, Debug, PartialEq, Default)]
pub struct Program {
    pub stmts: Vec<Stmt>,
    pub functions: Vec<FuncDef>,
}
