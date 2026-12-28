//! A small backtracking regular-expression engine for `regexp`, `regexprep`, `regexpi`:
//! literals, `.`, classes `[a-z]` / `[^...]`, `\d \w \s` and their negations, anchors `^ $`,
//! `\b`, groups `( )` and `(?: )`, alternation `|`, quantifiers `* + ? {m,n}` with lazy forms,
//! and case-insensitive matching.

#[derive(Clone, Debug)]
enum Node {
    Char(char),
    Any,
    Class { ranges: Vec<(char, char)>, negated: bool },
    Start,
    End,
    WordBoundary,
    Group { alternatives: Vec<Vec<Node>>, capture: Option<usize> },
    Repeat { node: Box<Node>, min: usize, max: Option<usize>, lazy: bool },
}

pub struct Regex {
    alternatives: Vec<Vec<Node>>,
    n_groups: usize,
    case_insensitive: bool,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Match {
    pub start: usize,
    pub end: usize,
    /// Capture groups as (start, end) in chars; None when the group did not take part.
    pub groups: Vec<Option<(usize, usize)>>,
}

type Groups = Vec<Option<(usize, usize)>>;
type Cont<'a> = &'a mut dyn FnMut(usize, &mut Groups) -> bool;

struct Parser {
    chars: Vec<char>,
    pos: usize,
    n_groups: usize,
}

impl Regex {
    pub fn new(pattern: &str, case_insensitive: bool) -> Result<Regex, String> {
        let mut p = Parser { chars: pattern.chars().collect(), pos: 0, n_groups: 0 };
        let alternatives = p.parse_alternatives()?;
        if p.pos < p.chars.len() {
            return Err(format!("Unexpected ')' at position {} in the regular expression.", p.pos + 1));
        }
        Ok(Regex { alternatives, n_groups: p.n_groups, case_insensitive })
    }

    pub fn n_groups(&self) -> usize {
        self.n_groups
    }

    /// All non-overlapping matches.
    pub fn find_all(&self, text: &str) -> Vec<Match> {
        let chars: Vec<char> = text.chars().collect();
        let mut out = Vec::new();
        let mut start = 0;
        while start <= chars.len() {
            match self.match_at(&chars, start) {
                Some(m) => {
                    let next = if m.end == m.start { m.end + 1 } else { m.end };
                    out.push(m);
                    start = next;
                }
                None => start += 1,
            }
        }
        out
    }

    pub fn find_first(&self, text: &str) -> Option<Match> {
        let chars: Vec<char> = text.chars().collect();
        (0..=chars.len()).find_map(|s| self.match_at(&chars, s))
    }

    fn match_at(&self, chars: &[char], start: usize) -> Option<Match> {
        for alt in &self.alternatives {
            let mut groups: Groups = vec![None; self.n_groups];
            let mut end_pos = None;
            let mut done = |p: usize, g: &mut Groups| -> bool {
                end_pos = Some((p, g.clone()));
                true
            };
            if self.seq(alt, 0, chars, start, &mut groups, &mut done) {
                if let Some((end, g)) = end_pos {
                    return Some(Match { start, end, groups: g });
                }
            }
        }
        None
    }

    /// Match `nodes[i..]` at `pos`, then the continuation.
    fn seq(&self, nodes: &[Node], i: usize, chars: &[char], pos: usize, groups: &mut Groups, cont: Cont) -> bool {
        if i >= nodes.len() {
            return cont(pos, groups);
        }
        match &nodes[i] {
            Node::Repeat { node, min, max, lazy } => self.repeat(node, *min, *max, *lazy, 0, nodes, i, chars, pos, groups, cont),
            node => {
                let mut rest = |p: usize, g: &mut Groups| -> bool { self.seq(nodes, i + 1, chars, p, g, cont) };
                self.node(node, chars, pos, groups, &mut rest)
            }
        }
    }

    /// Match one node at `pos`, then the continuation.
    fn node(&self, node: &Node, chars: &[char], pos: usize, groups: &mut Groups, cont: Cont) -> bool {
        match node {
            Node::Group { alternatives, capture } => {
                for alt in alternatives {
                    let saved = groups.clone();
                    let cap = *capture;
                    let mut after = |p: usize, g: &mut Groups| -> bool {
                        let old = cap.map(|c| g[c]);
                        if let Some(c) = cap {
                            g[c] = Some((pos, p));
                        }
                        if cont(p, g) {
                            return true;
                        }
                        if let (Some(c), Some(o)) = (cap, old) {
                            g[c] = o;
                        }
                        false
                    };
                    if self.seq(alt, 0, chars, pos, groups, &mut after) {
                        return true;
                    }
                    *groups = saved;
                }
                false
            }
            Node::Repeat { node, min, max, lazy } => self.repeat(node, *min, *max, *lazy, 0, &[], 0, chars, pos, groups, cont),
            single => match self.single(single, chars, pos) {
                Some(next) => cont(next, groups),
                None => false,
            },
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn repeat(
        &self,
        node: &Node,
        min: usize,
        max: Option<usize>,
        lazy: bool,
        count: usize,
        nodes: &[Node],
        i: usize,
        chars: &[char],
        pos: usize,
        groups: &mut Groups,
        cont: Cont,
    ) -> bool {
        let can_more = max.map(|m| count < m).unwrap_or(true);
        if lazy {
            if count >= min {
                let saved = groups.clone();
                if self.seq(nodes, i + 1, chars, pos, groups, cont) {
                    return true;
                }
                *groups = saved;
            }
            if can_more {
                let mut again = |p: usize, g: &mut Groups| -> bool {
                    if p == pos {
                        return false;
                    }
                    self.repeat(node, min, max, lazy, count + 1, nodes, i, chars, p, g, cont)
                };
                return self.node(node, chars, pos, groups, &mut again);
            }
            false
        } else {
            if can_more {
                let saved = groups.clone();
                let mut again = |p: usize, g: &mut Groups| -> bool {
                    if p == pos {
                        return false;
                    }
                    self.repeat(node, min, max, lazy, count + 1, nodes, i, chars, p, g, cont)
                };
                if self.node(node, chars, pos, groups, &mut again) {
                    return true;
                }
                *groups = saved;
            }
            if count >= min {
                return self.seq(nodes, i + 1, chars, pos, groups, cont);
            }
            false
        }
    }

    fn single(&self, node: &Node, chars: &[char], pos: usize) -> Option<usize> {
        let eq = |a: char, b: char| -> bool { if self.case_insensitive { a.to_lowercase().eq(b.to_lowercase()) } else { a == b } };
        match node {
            Node::Char(c) => {
                if pos < chars.len() && eq(chars[pos], *c) {
                    Some(pos + 1)
                } else {
                    None
                }
            }
            Node::Any => {
                if pos < chars.len() && chars[pos] != '\n' {
                    Some(pos + 1)
                } else {
                    None
                }
            }
            Node::Class { ranges, negated } => {
                if pos >= chars.len() {
                    return None;
                }
                let c = chars[pos];
                let mut hit = ranges.iter().any(|(a, b)| c >= *a && c <= *b);
                if !hit && self.case_insensitive {
                    let lc = c.to_lowercase().next().unwrap_or(c);
                    let uc = c.to_uppercase().next().unwrap_or(c);
                    hit = ranges.iter().any(|(a, b)| (lc >= *a && lc <= *b) || (uc >= *a && uc <= *b));
                }
                if hit != *negated { Some(pos + 1) } else { None }
            }
            Node::Start => {
                if pos == 0 {
                    Some(pos)
                } else {
                    None
                }
            }
            Node::End => {
                if pos == chars.len() {
                    Some(pos)
                } else {
                    None
                }
            }
            Node::WordBoundary => {
                let before = pos > 0 && (chars[pos - 1].is_alphanumeric() || chars[pos - 1] == '_');
                let after = pos < chars.len() && (chars[pos].is_alphanumeric() || chars[pos] == '_');
                if before != after { Some(pos) } else { None }
            }
            Node::Group { .. } | Node::Repeat { .. } => None,
        }
    }
}

impl Parser {
    fn parse_alternatives(&mut self) -> Result<Vec<Vec<Node>>, String> {
        let mut alts = vec![self.parse_sequence()?];
        while self.pos < self.chars.len() && self.chars[self.pos] == '|' {
            self.pos += 1;
            alts.push(self.parse_sequence()?);
        }
        Ok(alts)
    }

    fn parse_sequence(&mut self) -> Result<Vec<Node>, String> {
        let mut seq = Vec::new();
        while self.pos < self.chars.len() {
            let c = self.chars[self.pos];
            if c == '|' || c == ')' {
                break;
            }
            let atom = self.parse_atom()?;
            let atom = self.parse_quantifier(atom)?;
            seq.push(atom);
        }
        Ok(seq)
    }

    fn parse_quantifier(&mut self, atom: Node) -> Result<Node, String> {
        if self.pos >= self.chars.len() {
            return Ok(atom);
        }
        let (min, max) = match self.chars[self.pos] {
            '*' => {
                self.pos += 1;
                (0, None)
            }
            '+' => {
                self.pos += 1;
                (1, None)
            }
            '?' => {
                self.pos += 1;
                (0, Some(1))
            }
            '{' => {
                let close = self.chars[self.pos..].iter().position(|c| *c == '}');
                match close {
                    Some(off) => {
                        let inner: String = self.chars[self.pos + 1..self.pos + off].iter().collect();
                        if inner.is_empty() || !inner.chars().all(|c| c.is_ascii_digit() || c == ',') {
                            return Ok(atom);
                        }
                        self.pos += off + 1;
                        match inner.split_once(',') {
                            Some((a, b)) => (a.parse().unwrap_or(0), if b.is_empty() { None } else { Some(b.parse().unwrap_or(0)) }),
                            None => {
                                let n = inner.parse().unwrap_or(0);
                                (n, Some(n))
                            }
                        }
                    }
                    None => return Ok(atom),
                }
            }
            _ => return Ok(atom),
        };
        let mut lazy = false;
        if self.pos < self.chars.len() && self.chars[self.pos] == '?' {
            lazy = true;
            self.pos += 1;
        }
        Ok(Node::Repeat { node: Box::new(atom), min, max, lazy })
    }

    fn parse_atom(&mut self) -> Result<Node, String> {
        let c = self.chars[self.pos];
        self.pos += 1;
        Ok(match c {
            '.' => Node::Any,
            '^' => Node::Start,
            '$' => Node::End,
            '(' => {
                let mut capture = true;
                if self.pos + 1 < self.chars.len() && self.chars[self.pos] == '?' {
                    if self.chars[self.pos + 1] == ':' {
                        capture = false;
                        self.pos += 2;
                    } else if self.chars[self.pos + 1] == '<' {
                        let close = self.chars[self.pos..].iter().position(|c| *c == '>').ok_or("Unterminated group name")?;
                        self.pos += close + 1;
                    }
                }
                let idx = if capture {
                    self.n_groups += 1;
                    Some(self.n_groups - 1)
                } else {
                    None
                };
                let alternatives = self.parse_alternatives()?;
                if self.pos >= self.chars.len() || self.chars[self.pos] != ')' {
                    return Err("Missing ')' in the regular expression.".into());
                }
                self.pos += 1;
                Node::Group { alternatives, capture: idx }
            }
            '[' => self.parse_class()?,
            '\\' => self.parse_escape()?,
            other => Node::Char(other),
        })
    }

    fn parse_escape(&mut self) -> Result<Node, String> {
        if self.pos >= self.chars.len() {
            return Err("A regular expression cannot end with '\\'.".into());
        }
        let c = self.chars[self.pos];
        self.pos += 1;
        Ok(match c {
            'd' => Node::Class { ranges: vec![('0', '9')], negated: false },
            'D' => Node::Class { ranges: vec![('0', '9')], negated: true },
            'w' => Node::Class { ranges: vec![('a', 'z'), ('A', 'Z'), ('0', '9'), ('_', '_')], negated: false },
            'W' => Node::Class { ranges: vec![('a', 'z'), ('A', 'Z'), ('0', '9'), ('_', '_')], negated: true },
            's' => Node::Class { ranges: vec![(' ', ' '), ('\t', '\t'), ('\n', '\n'), ('\r', '\r'), ('\u{B}', '\u{C}')], negated: false },
            'S' => Node::Class { ranges: vec![(' ', ' '), ('\t', '\t'), ('\n', '\n'), ('\r', '\r'), ('\u{B}', '\u{C}')], negated: true },
            'b' => Node::WordBoundary,
            'n' => Node::Char('\n'),
            't' => Node::Char('\t'),
            'r' => Node::Char('\r'),
            other => Node::Char(other),
        })
    }

    fn parse_class(&mut self) -> Result<Node, String> {
        let mut negated = false;
        if self.pos < self.chars.len() && self.chars[self.pos] == '^' {
            negated = true;
            self.pos += 1;
        }
        let mut ranges = Vec::new();
        let mut first = true;
        loop {
            if self.pos >= self.chars.len() {
                return Err("Missing ']' in the regular expression.".into());
            }
            let c = self.chars[self.pos];
            if c == ']' && !first {
                self.pos += 1;
                break;
            }
            first = false;
            self.pos += 1;
            let lo = if c == '\\' {
                let e = self.chars.get(self.pos).copied().ok_or("Bad escape in class")?;
                self.pos += 1;
                match e {
                    'd' => {
                        ranges.push(('0', '9'));
                        continue;
                    }
                    'w' => {
                        ranges.extend([('a', 'z'), ('A', 'Z'), ('0', '9'), ('_', '_')]);
                        continue;
                    }
                    's' => {
                        ranges.extend([(' ', ' '), ('\t', '\t'), ('\n', '\n'), ('\r', '\r')]);
                        continue;
                    }
                    'n' => '\n',
                    't' => '\t',
                    other => other,
                }
            } else {
                c
            };
            if self.pos + 1 < self.chars.len() && self.chars[self.pos] == '-' && self.chars[self.pos + 1] != ']' {
                let hi = self.chars[self.pos + 1];
                self.pos += 2;
                ranges.push((lo, hi));
            } else {
                ranges.push((lo, lo));
            }
        }
        Ok(Node::Class { ranges, negated })
    }
}

/// `regexprep` replacement with `$1` group references and `$0` for the whole match.
pub fn replace_all(re: &Regex, text: &str, replacement: &str, once: bool) -> String {
    let chars: Vec<char> = text.chars().collect();
    let matches = re.find_all(text);
    let mut out = String::new();
    let mut last = 0;
    for (n, m) in matches.iter().enumerate() {
        if once && n > 0 {
            break;
        }
        out.extend(chars[last..m.start].iter());
        let mut rep = replacement.chars().peekable();
        while let Some(c) = rep.next() {
            if c == '$' {
                let mut digits = String::new();
                while let Some(d) = rep.peek() {
                    if d.is_ascii_digit() {
                        digits.push(*d);
                        rep.next();
                    } else {
                        break;
                    }
                }
                if digits.is_empty() {
                    out.push('$');
                } else {
                    let g: usize = digits.parse().unwrap_or(0);
                    if g == 0 {
                        out.extend(chars[m.start..m.end].iter());
                    } else if let Some(Some((a, b))) = m.groups.get(g - 1) {
                        out.extend(chars[*a..*b].iter());
                    }
                }
            } else if c == '\\' {
                match rep.next() {
                    Some('n') => out.push('\n'),
                    Some('t') => out.push('\t'),
                    Some(o) => out.push(o),
                    None => out.push('\\'),
                }
            } else {
                out.push(c);
            }
        }
        last = m.end;
    }
    out.extend(chars[last..].iter());
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn matches_groups_and_replaces() {
        let re = Regex::new(r"(\d+)-(\d+)", false).unwrap();
        let m = re.find_first("call 12-345 now").unwrap();
        assert_eq!((m.start, m.end), (5, 11));
        assert_eq!(m.groups, vec![Some((5, 7)), Some((8, 11))]);
        assert_eq!(replace_all(&re, "a 1-2 b 33-4", "$2:$1", false), "a 2:1 b 4:33");
        let re = Regex::new(r"^[A-Z][a-z]*$", false).unwrap();
        assert!(re.find_first("Hello").is_some());
        assert!(re.find_first("hello").is_none());
        let re = Regex::new(r"ab|cd", true).unwrap();
        assert_eq!(re.find_all("xxABxxcdxx").len(), 2);
        let re = Regex::new(r"a.*?b", false).unwrap();
        let m = re.find_first("aXbYb").unwrap();
        assert_eq!((m.start, m.end), (0, 3));
        let re = Regex::new(r"\s+", false).unwrap();
        assert_eq!(replace_all(&re, "a  b   c", " ", false), "a b c");
        let re = Regex::new(r"(ab)+", false).unwrap();
        assert_eq!(re.find_first("ababab").unwrap().end, 6);
        let re = Regex::new(r"colou?r", false).unwrap();
        assert!(re.find_first("color").is_some());
        let re = Regex::new(r"x{2,3}", false).unwrap();
        assert_eq!(re.find_first("axxxxb").unwrap().end, 4);
        let re = Regex::new(r"(\w+)@(\w+)\.com", false).unwrap();
        let m = re.find_first("mail me@host.com today").unwrap();
        assert_eq!(m.groups[1], Some((8, 12)));
        let re = Regex::new(r"\bcat\b", false).unwrap();
        assert!(re.find_first("concatenate").is_none() && re.find_first("a cat sat").is_some());
    }
}
