//! Tokens of the language. The lexer resolves the context-sensitive parts of MATLAB syntax:
//! `'` as transpose or as the start of a char array, whitespace as an element separator inside
//! `[ ]` and `{ }`, newlines as row separators, `...` continuations and comments.

use crate::error::{MlError, MlResult};

#[derive(Clone, Debug, PartialEq)]
pub enum Tok {
    Num(f64),
    /// Imaginary literal such as `2i` or `1.5j`.
    Imag(f64),
    Str(String),
    /// Double-quoted string (same value, kept apart for `class` and `strcat` rules).
    DqStr(String),
    Ident(String),
    Kw(Kw),
    /// Operators and punctuation.
    Op(&'static str),
    /// Statement end: newline (`false`) or `;` (`true` = output suppressed) or `,`.
    Newline,
    Semi,
    Comma,
    Eof,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kw {
    If,
    Elseif,
    Else,
    End,
    For,
    While,
    Break,
    Continue,
    Return,
    Function,
    Switch,
    Case,
    Otherwise,
    Try,
    Catch,
    Global,
    Persistent,
}

fn keyword(s: &str) -> Option<Kw> {
    Some(match s {
        "if" => Kw::If,
        "elseif" => Kw::Elseif,
        "else" => Kw::Else,
        "end" => Kw::End,
        "endif" | "endfor" | "endwhile" | "endfunction" | "endswitch" => Kw::End,
        "for" => Kw::For,
        "while" => Kw::While,
        "break" => Kw::Break,
        "continue" => Kw::Continue,
        "return" => Kw::Return,
        "function" => Kw::Function,
        "switch" => Kw::Switch,
        "case" => Kw::Case,
        "otherwise" => Kw::Otherwise,
        "try" => Kw::Try,
        "catch" => Kw::Catch,
        "global" => Kw::Global,
        "persistent" => Kw::Persistent,
        _ => return None,
    })
}

#[derive(Clone, Debug, PartialEq)]
pub struct Token {
    pub tok: Tok,
    pub line: usize,
    /// Byte offset of the token start in the source.
    pub start: usize,
    pub end: usize,
    /// Whitespace immediately before the token on the same line.
    pub space_before: bool,
}

const OPS: [&str; 29] = [
    "...", "==", "~=", "<=", ">=", "&&", "||", ".*", "./", ".\\", ".^", ".'", "+", "-", "*", "/", "\\", "^", "'", "<", ">", "&", "|", "~", "=", ":",
    "(", ")", "@",
];

/// A value-ending token: a `'` right after it is a transpose.
fn ends_value(t: &Tok) -> bool {
    match t {
        Tok::Num(_) | Tok::Imag(_) | Tok::Str(_) | Tok::DqStr(_) | Tok::Ident(_) => true,
        Tok::Op(")") | Tok::Op("]") | Tok::Op("}") | Tok::Op("'") | Tok::Op(".'") => true,
        Tok::Kw(Kw::End) => true,
        _ => false,
    }
}

pub fn tokenize(src: &str) -> MlResult<Vec<Token>> {
    let chars: Vec<char> = src.chars().collect();
    let mut byte_pos: Vec<usize> = Vec::with_capacity(chars.len() + 1);
    let mut b = 0;
    for c in &chars {
        byte_pos.push(b);
        b += c.len_utf8();
    }
    byte_pos.push(b);
    let mut toks: Vec<Token> = Vec::new();
    // bracket stack: '[' or '{' (whitespace separates elements), '(' (whitespace ignored)
    let mut stack: Vec<char> = Vec::new();
    let mut i = 0;
    let mut line = 1;
    let mut space_before = false;
    let n = chars.len();
    let in_matrix = |stack: &Vec<char>| matches!(stack.last(), Some('[') | Some('{'));
    while i < n {
        let c = chars[i];
        // block comment %{ ... %} on their own lines
        if c == '%' && i + 1 < n && chars[i + 1] == '{' && line_is_only(&chars, i, 2) {
            let mut depth = 1;
            i += 2;
            while i < n && depth > 0 {
                if chars[i] == '\n' {
                    line += 1;
                }
                if chars[i] == '%' && i + 1 < n && chars[i + 1] == '{' && line_is_only(&chars, i, 2) {
                    depth += 1;
                    i += 2;
                    continue;
                }
                if chars[i] == '%' && i + 1 < n && chars[i + 1] == '}' && line_is_only(&chars, i, 2) {
                    depth -= 1;
                    i += 2;
                    continue;
                }
                i += 1;
            }
            continue;
        }
        if c == '%' || (c == '#' && !in_matrix(&stack) && toks.last().map(|t| matches!(t.tok, Tok::Newline | Tok::Semi | Tok::Comma)).unwrap_or(true))
        {
            // comment to end of line
            while i < n && chars[i] != '\n' {
                i += 1;
            }
            continue;
        }
        if c == '.' && i + 2 < n && chars[i + 1] == '.' && chars[i + 2] == '.' {
            // continuation: the rest of the line is a comment; the newline is swallowed
            while i < n && chars[i] != '\n' {
                i += 1;
            }
            if i < n {
                i += 1;
                line += 1;
            }
            space_before = true;
            continue;
        }
        if c == '\n' {
            i += 1;
            if in_matrix(&stack) {
                // row separator (unless the row is empty)
                if !matches!(toks.last().map(|t| &t.tok), Some(Tok::Semi) | Some(Tok::Op("[")) | Some(Tok::Op("{")) | Some(Tok::Comma)) {
                    toks.push(Token { tok: Tok::Semi, line, start: byte_pos[i - 1], end: byte_pos[i], space_before });
                }
            } else if matches!(stack.last(), Some('(')) {
                // newlines inside parentheses are whitespace
            } else {
                toks.push(Token { tok: Tok::Newline, line, start: byte_pos[i - 1], end: byte_pos[i], space_before });
            }
            line += 1;
            space_before = false;
            continue;
        }
        if c == ' ' || c == '\t' || c == '\r' {
            i += 1;
            space_before = true;
            continue;
        }
        let start = i;
        // whitespace-separated elements inside [ ] and { }: insert a comma when a value ends and
        // another begins
        if in_matrix(&stack) && space_before {
            if let Some(last) = toks.last() {
                if ends_value(&last.tok) && starts_value(&chars, i, &stack) {
                    toks.push(Token { tok: Tok::Comma, line, start: byte_pos[i], end: byte_pos[i], space_before: true });
                }
            }
        }
        let tok: Tok;
        if c.is_ascii_digit() || (c == '.' && i + 1 < n && chars[i + 1].is_ascii_digit()) {
            let (v, len, imag) = lex_number(&chars, i);
            i += len;
            tok = if imag { Tok::Imag(v) } else { Tok::Num(v) };
        } else if c.is_alphabetic() || c == '_' {
            let mut j = i;
            while j < n && (chars[j].is_alphanumeric() || chars[j] == '_') {
                j += 1;
            }
            let word: String = chars[i..j].iter().collect();
            i = j;
            tok = match keyword(&word) {
                // `end` inside an index is a value; the parser decides, the lexer keeps the keyword
                Some(k) => Tok::Kw(k),
                None => Tok::Ident(word),
            };
        } else if c == '"' {
            let (s, len) = lex_string(&chars, i, '"')?;
            i += len;
            tok = Tok::DqStr(s);
        } else if c == '\'' {
            let transpose = toks.last().map(|t| ends_value(&t.tok)).unwrap_or(false) && !(space_before && in_matrix(&stack));
            if transpose {
                i += 1;
                tok = Tok::Op("'");
            } else {
                let (s, len) = lex_string(&chars, i, '\'')?;
                i += len;
                tok = Tok::Str(s);
            }
        } else if c == '[' || c == '{' || c == '(' {
            stack.push(c);
            i += 1;
            tok = Tok::Op(if c == '[' {
                "["
            } else if c == '{' {
                "{"
            } else {
                "("
            });
        } else if c == ']' || c == '}' || c == ')' {
            stack.pop();
            i += 1;
            // a trailing row separator before a closing bracket is dropped
            if c != ')' {
                while matches!(toks.last().map(|t| &t.tok), Some(Tok::Semi) | Some(Tok::Comma)) {
                    toks.pop();
                }
            }
            tok = Tok::Op(if c == ']' {
                "]"
            } else if c == '}' {
                "}"
            } else {
                ")"
            });
        } else if c == ';' {
            i += 1;
            tok = Tok::Semi;
        } else if c == ',' {
            i += 1;
            tok = Tok::Comma;
        } else if c == '.' && i + 1 < n && (chars[i + 1].is_alphabetic() || chars[i + 1] == '_' || chars[i + 1] == '(') {
            i += 1;
            tok = Tok::Op(".");
        } else {
            let mut found: Option<&'static str> = None;
            for op in OPS {
                let oc: Vec<char> = op.chars().collect();
                if i + oc.len() <= n && chars[i..i + oc.len()] == oc[..] {
                    found = Some(op);
                    break;
                }
            }
            match found {
                Some(op) => {
                    i += op.chars().count();
                    tok = Tok::Op(op);
                }
                None => return Err(MlError::new("MATLAB:lexer", format!("Invalid character '{c}' at line {line}."))),
            }
        }
        toks.push(Token { tok, line, start: byte_pos[start], end: byte_pos[i.min(n)], space_before });
        space_before = false;
    }
    toks.push(Token { tok: Tok::Eof, line, start: byte_pos[n], end: byte_pos[n], space_before });
    Ok(toks)
}

/// `%{` / `%}` count only when alone on their line.
fn line_is_only(chars: &[char], i: usize, len: usize) -> bool {
    let mut j = i;
    while j > 0 && chars[j - 1] != '\n' {
        if !chars[j - 1].is_whitespace() {
            return false;
        }
        j -= 1;
    }
    let mut k = i + len;
    while k < chars.len() && chars[k] != '\n' {
        if !chars[k].is_whitespace() {
            return false;
        }
        k += 1;
    }
    true
}

/// Does the text at `i` start a new element (inside brackets, after whitespace)?
fn starts_value(chars: &[char], i: usize, _stack: &[char]) -> bool {
    let c = chars[i];
    let n = chars.len();
    if c.is_alphanumeric() || c == '_' || c == '(' || c == '[' || c == '{' || c == '\'' || c == '"' || c == '@' {
        return true;
    }
    if c == '.' && i + 1 < n && chars[i + 1].is_ascii_digit() {
        return true;
    }
    if c == '~' && i + 1 < n && chars[i + 1] != '=' {
        return true;
    }
    if (c == '+' || c == '-') && i + 1 < n {
        // `[1 -2]` is two elements; `[1 - 2]` and `[1 -  2]`? MATLAB: a sign followed by no space binds
        let next = chars[i + 1];
        if next == ' ' || next == '\t' {
            return false;
        }
        if next == '+' || next == '-' || next == '=' {
            return false;
        }
        return true;
    }
    false
}

fn lex_number(chars: &[char], start: usize) -> (f64, usize, bool) {
    let n = chars.len();
    let mut i = start;
    // hexadecimal
    if chars[i] == '0' && i + 1 < n && (chars[i + 1] == 'x' || chars[i + 1] == 'X') {
        let mut j = i + 2;
        while j < n && chars[j].is_ascii_hexdigit() {
            j += 1;
        }
        let text: String = chars[i + 2..j].iter().collect();
        return (i64::from_str_radix(&text, 16).unwrap_or(0) as f64, j - start, false);
    }
    while i < n && chars[i].is_ascii_digit() {
        i += 1;
    }
    if i < n
        && chars[i] == '.'
        && !(i + 1 < n && (chars[i + 1] == '*' || chars[i + 1] == '/' || chars[i + 1] == '^' || chars[i + 1] == '\\' || chars[i + 1] == '\''))
    {
        i += 1;
        while i < n && chars[i].is_ascii_digit() {
            i += 1;
        }
    }
    if i < n && (chars[i] == 'e' || chars[i] == 'E') {
        let mut j = i + 1;
        if j < n && (chars[j] == '+' || chars[j] == '-') {
            j += 1;
        }
        if j < n && chars[j].is_ascii_digit() {
            while j < n && chars[j].is_ascii_digit() {
                j += 1;
            }
            i = j;
        }
    }
    let text: String = chars[start..i].iter().collect();
    let v: f64 = text.parse().unwrap_or(0.0);
    let mut imag = false;
    if i < n && (chars[i] == 'i' || chars[i] == 'j') && !(i + 1 < n && (chars[i + 1].is_alphanumeric() || chars[i + 1] == '_')) {
        imag = true;
        i += 1;
    }
    (v, i - start, imag)
}

fn lex_string(chars: &[char], start: usize, quote: char) -> MlResult<(String, usize)> {
    let n = chars.len();
    let mut i = start + 1;
    let mut s = String::new();
    loop {
        if i >= n || chars[i] == '\n' {
            return Err(MlError::new("MATLAB:lexer", "A string is not terminated."));
        }
        if chars[i] == quote {
            if i + 1 < n && chars[i + 1] == quote {
                s.push(quote);
                i += 2;
                continue;
            }
            i += 1;
            break;
        }
        if quote == '"' && chars[i] == '\\' && i + 1 < n && matches!(chars[i + 1], 'n' | 't' | '\\' | '"') {
            // double-quoted strings keep backslashes literally in MATLAB; sprintf interprets them
            s.push(chars[i]);
            i += 1;
            continue;
        }
        s.push(chars[i]);
        i += 1;
    }
    Ok((s, i - start))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn kinds(src: &str) -> Vec<Tok> {
        tokenize(src).unwrap().into_iter().map(|t| t.tok).collect()
    }

    #[test]
    fn transpose_versus_string_and_matrix_spaces() {
        assert_eq!(kinds("a'"), vec![Tok::Ident("a".into()), Tok::Op("'"), Tok::Eof]);
        assert_eq!(kinds("'a'"), vec![Tok::Str("a".into()), Tok::Eof]);
        assert_eq!(kinds("[1 -2]"), vec![Tok::Op("["), Tok::Num(1.0), Tok::Comma, Tok::Op("-"), Tok::Num(2.0), Tok::Op("]"), Tok::Eof]);
        assert_eq!(kinds("[1 - 2]"), vec![Tok::Op("["), Tok::Num(1.0), Tok::Op("-"), Tok::Num(2.0), Tok::Op("]"), Tok::Eof]);
        assert_eq!(
            kinds("[a' b']"),
            vec![Tok::Op("["), Tok::Ident("a".into()), Tok::Op("'"), Tok::Comma, Tok::Ident("b".into()), Tok::Op("'"), Tok::Op("]"), Tok::Eof]
        );
        assert_eq!(kinds("[a 'str']"), vec![Tok::Op("["), Tok::Ident("a".into()), Tok::Comma, Tok::Str("str".into()), Tok::Op("]"), Tok::Eof]);
        assert_eq!(
            kinds("x = 1e-3 + 2i; % c"),
            vec![Tok::Ident("x".into()), Tok::Op("="), Tok::Num(0.001), Tok::Op("+"), Tok::Imag(2.0), Tok::Semi, Tok::Eof]
        );
        assert_eq!(
            kinds("[1 2\n3 4]"),
            vec![Tok::Op("["), Tok::Num(1.0), Tok::Comma, Tok::Num(2.0), Tok::Semi, Tok::Num(3.0), Tok::Comma, Tok::Num(4.0), Tok::Op("]"), Tok::Eof]
        );
        assert_eq!(
            kinds("a.b(2).c"),
            vec![
                Tok::Ident("a".into()),
                Tok::Op("."),
                Tok::Ident("b".into()),
                Tok::Op("("),
                Tok::Num(2.0),
                Tok::Op(")"),
                Tok::Op("."),
                Tok::Ident("c".into()),
                Tok::Eof
            ]
        );
        assert_eq!(kinds("x = 1 + ...\n 2"), vec![Tok::Ident("x".into()), Tok::Op("="), Tok::Num(1.0), Tok::Op("+"), Tok::Num(2.0), Tok::Eof]);
        assert_eq!(kinds("2.^x"), vec![Tok::Num(2.0), Tok::Op(".^"), Tok::Ident("x".into()), Tok::Eof]);
        assert_eq!(
            kinds("f = @(x) x.^2"),
            vec![
                Tok::Ident("f".into()),
                Tok::Op("="),
                Tok::Op("@"),
                Tok::Op("("),
                Tok::Ident("x".into()),
                Tok::Op(")"),
                Tok::Ident("x".into()),
                Tok::Op(".^"),
                Tok::Num(2.0),
                Tok::Eof
            ]
        );
    }
}
