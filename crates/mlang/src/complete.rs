//! Help while somebody types: names that a word may become, and the function whose arguments are
//! being written.

/// The name that ends at the cursor: letters, digits, `_`, and the dots of struct fields.
pub fn word_before(text: &str) -> &str {
    let start = text.char_indices().rev().take_while(|(_, c)| c.is_alphanumeric() || *c == '_' || *c == '.').last().map_or(text.len(), |(i, _)| i);
    let word = &text[start..];
    // 2.5 is a number and .5 the end of one
    if word.starts_with(|c: char| c.is_alphabetic()) { word } else { "" }
}

/// The names of the functions whose brackets are open at the end of `line`, the innermost last. Text
/// in quotes and comments do not count.
pub fn open_calls(line: &str) -> Vec<&str> {
    let mut open: Vec<&str> = Vec::new();
    let mut quote: Option<char> = None;
    let mut before = ' ';
    for (i, c) in line.char_indices() {
        if let Some(q) = quote {
            if c == q {
                quote = None;
            }
            before = c;
            continue;
        }
        match c {
            '%' => return Vec::new(),
            '"' => quote = Some(c),
            // after a name, a number or a bracket it means the transpose
            '\'' if !(before.is_alphanumeric() || matches!(before, '_' | ')' | ']' | '}' | '\'' | '.')) => quote = Some(c),
            '(' => open.push(word_before(&line[..i])),
            ')' => {
                open.pop();
            }
            _ => {}
        }
        before = c;
    }
    open.retain(|name| !name.is_empty());
    open
}

/// The letters with which all names start.
pub fn common_start(names: &[String]) -> &str {
    let Some(first) = names.first() else { return "" };
    let same = |a: &str, b: &str| a.char_indices().zip(b.chars()).find(|((_, x), y)| x != y).map_or(a.len().min(b.len()), |((i, _), _)| i);
    let n = names.iter().map(|n| same(first, n)).min().unwrap_or(0);
    &first[..n]
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Interp;

    #[test]
    fn it_knows_what_is_being_typed() {
        assert_eq!(word_before("y = filtf"), "filtf");
        assert_eq!(word_before("plot(t, rec.chan"), "rec.chan");
        assert_eq!((word_before("x = 2.5"), word_before("x("), word_before("")), ("", "", ""));
        assert_eq!(open_calls("[b, a] = butter(4, 40 / (fs / 2"), ["butter"]);
        assert_eq!(open_calls("plot(t, filtfilt(b, a, x"), ["plot", "filtfilt"]);
        assert_eq!(open_calls("y = x' * sum(x')"), Vec::<&str>::new());
        assert_eq!(open_calls("disp('a (b'); mean(x"), ["mean"]);
        assert_eq!(open_calls("x = 1; % sum(x"), Vec::<&str>::new());
    }

    #[test]
    fn it_completes_names() {
        let names = |w: &str, i: &Interp| i.completions(w);
        let mut i = Interp::new();
        i.run("filter_order = 4; rec.fs = 250; rec.channels = {1}; rec.chosen = 2; function y = findmine(x), y = x; end").unwrap();
        let f = names("fi", &i);
        assert_eq!(f[0], "filter_order", "variables come first");
        assert!(f.contains(&"findmine".to_string()) && f.contains(&"filtfilt".to_string()), "{f:?}");
        assert_eq!(names("rec.ch", &i), ["rec.channels", "rec.chosen"]);
        assert_eq!(common_start(&names("rec.ch", &i)), "rec.ch");
        assert_eq!(names("filtfi", &i), ["filtfilt"]);
        assert!(names("nothing_like_this", &i).is_empty() && names("", &i).is_empty());
        let (signature, what) = i.hint("butter").unwrap();
        assert!(signature.contains("butter(") && !what.is_empty());
        assert!(i.hint("findmine").unwrap().0.contains("findmine(x)"));
        assert!(i.hint("rec").is_none());
    }
}
