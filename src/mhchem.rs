//! mhchem (LaTeX `\ce{...}` / `\pu{...}`) import into the semantic
//! model (asciichem-ruby#345): the Rust mirror of `AsciiChem::Mhchem`.
//! The importer translates the supported mhchem subset into canonical
//! AsciiChem text and parses that with the one parser.
//!
//! ```ignore
//! let nodes = asciichem::mhchem::parse_mhchem("\\ce{2H2 + O2 -> 2H2O}")?;
//! ```
use crate::model::Node;
use crate::ParseError;

const ARROWS: [(&str, &str); 6] = [
    ("<=>>", "<=>"),
    ("<<=>", "<=>"),
    ("<=>", "<=>"),
    ("<->", "<->"),
    ("->", "->"),
    ("<-", "<-"),
];

const BONDS: [(&str, &str); 7] = [
    ("~>", "~>"),
    (">-", ">-"),
    ("-<", "-<"),
    ("~~", "~~"),
    ("-", "-"),
    ("=", "="),
    ("#", "#"),
];

const BOND_COMMANDS: [(&str, &str); 8] = [
    ("-", "-"),
    ("=", "="),
    ("#", "#"),
    ("->", "~>"),
    (">", ">-"),
    ("<", "-<"),
    ("~", "~~"),
    ("~~", "~~"),
];

const STATE_MARKERS: [(&str, &str); 8] = [
    ("\\text{(aq)}", "(aq)"),
    ("\\text{(s)}", "(s)"),
    ("\\text{(l)}", "(l)"),
    ("\\text{(g)}", "(g)"),
    ("(aq)", "(aq)"),
    ("(s)", "(s)"),
    ("(l)", "(l)"),
    ("(g)", "(g)"),
];

fn error(message: impl Into<String>) -> ParseError {
    ParseError {
        message: message.into(),
    }
}

fn is_whitespace(char: char) -> bool {
    matches!(char, ' ' | '\t' | '\n' | '\r')
}

fn inspect_char(value: Option<char>) -> String {
    match value {
        Some(ch) => format!("\"{}\"", ch.escape_default()),
        None => "null".to_string(),
    }
}

fn charge_format(text: &str) -> bool {
    if text.is_empty() {
        return false;
    }
    let chars: Vec<char> = text.chars().collect();
    let signs: Vec<usize> = chars
        .iter()
        .enumerate()
        .filter(|(_, ch)| **ch == '+' || **ch == '-')
        .map(|(index, _)| index)
        .collect();
    if signs.len() != 1 {
        return false;
    }
    let sign = signs[0];
    chars
        .iter()
        .enumerate()
        .all(|(index, ch)| index == sign || ch.is_ascii_digit())
}

struct Translator {
    source: Vec<char>,
    position: usize,
}

impl Translator {
    fn new(source: &str) -> Self {
        Translator {
            source: source.chars().collect(),
            position: 0,
        }
    }

    fn translate(mut self) -> Result<String, ParseError> {
        let mut chunks: Vec<String> = Vec::new();
        loop {
            self.skip_whitespace();
            if self.eof() {
                break;
            }
            chunks.push(self.read_macro()?);
        }
        if chunks.is_empty() {
            return Err(error("mhchem: input is empty at character 1"));
        }
        Ok(chunks.join(" "))
    }

    fn read_macro(&mut self) -> Result<String, ParseError> {
        if self.starts_with("\\ce{") {
            let start = self.position;
            self.position += 4;
            let content = self.read_brace_content(start)?;
            return CeReader::new(content, start + 4).translate();
        }
        if self.starts_with("\\pu{") {
            let start = self.position;
            self.position += 4;
            let content = self.read_brace_content(start)?;
            let text: String = content.iter().collect();
            let trimmed = text.trim();
            if trimmed.is_empty() {
                return Err(self.fail(start, "empty \\pu{}"));
            }
            if trimmed.contains('`') {
                return Err(self.fail(start, "backtick in \\pu{} is unsupported"));
            }
            return Ok(format!("`{trimmed}`"));
        }
        Err(self.fail(self.position, "expected \\ce{...} or \\pu{...}"))
    }

    fn eof(&self) -> bool {
        self.position >= self.source.len()
    }

    fn starts_with(&self, text: &str) -> bool {
        if self.source.len().saturating_sub(self.position) < text.chars().count() {
            return false;
        }
        self.source[self.position..]
            .iter()
            .zip(text.chars())
            .all(|(actual, expected)| *actual == expected)
    }

    fn skip_whitespace(&mut self) {
        while !self.eof() && is_whitespace(self.source[self.position]) {
            self.position += 1;
        }
    }

    fn read_brace_content(&mut self, start: usize) -> Result<Vec<char>, ParseError> {
        let mut depth = 1usize;
        let mut index = self.position;
        let content_start = index;
        while index < self.source.len() {
            let char = self.source[index];
            if char == '\\' {
                index += 2;
                continue;
            } else if char == '{' {
                depth += 1;
            } else if char == '}' {
                depth -= 1;
                if depth == 0 {
                    self.position = index + 1;
                    return Ok(self.source[content_start..index].to_vec());
                }
            }
            index += 1;
        }
        Err(self.fail(start, "unterminated macro group"))
    }

    fn fail(&self, index: usize, message: &str) -> ParseError {
        error(format!("mhchem: {message} at character {}", index + 1))
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Kind {
    Atom,
    Group,
    Bond,
}

struct CeReader {
    content: Vec<char>,
    base: usize,
    position: usize,
}

impl CeReader {
    fn new(content: Vec<char>, base: usize) -> Self {
        CeReader {
            content,
            base,
            position: 0,
        }
    }

    fn translate(mut self) -> Result<String, ParseError> {
        let text = self.parse_chain()?;
        self.skip_whitespace();
        if !self.eof() {
            return Err(self.fail(
                self.position,
                &format!("unexpected {}", inspect_char(self.current())),
            ));
        }
        Ok(text)
    }

    fn eof(&self) -> bool {
        self.position >= self.content.len()
    }

    fn current(&self) -> Option<char> {
        self.content.get(self.position).copied()
    }

    fn peek(&self, offset: usize) -> Option<char> {
        self.content.get(self.position + offset).copied()
    }

    fn starts_with(&self, text: &str) -> bool {
        if self.content.len().saturating_sub(self.position) < text.chars().count() {
            return false;
        }
        self.content[self.position..]
            .iter()
            .zip(text.chars())
            .all(|(actual, expected)| *actual == expected)
    }

    fn skip_whitespace(&mut self) {
        while let Some(ch) = self.current() {
            if !is_whitespace(ch) {
                break;
            }
            self.position += 1;
        }
    }

    fn fail(&self, index: usize, message: &str) -> ParseError {
        error(format!(
            "mhchem: {message} at character {}",
            self.base + index + 1
        ))
    }

    fn read_digits(&mut self) -> Option<String> {
        let start = self.position;
        while let Some(ch) = self.current() {
            if !ch.is_ascii_digit() {
                break;
            }
            self.position += 1;
        }
        if self.position == start {
            return None;
        }
        Some(self.content[start..self.position].iter().collect())
    }

    fn state_at(&self) -> Option<(&'static str, &'static str)> {
        for (spelling, canonical) in STATE_MARKERS {
            if self.starts_with(spelling) {
                return Some((spelling, canonical));
            }
        }
        None
    }

    fn parse_state(&mut self) -> Result<Option<String>, ParseError> {
        let save = self.position;
        self.skip_whitespace();
        let Some((spelling, canonical)) = self.state_at() else {
            self.position = save;
            return Ok(None);
        };
        let spelling_chars = spelling.chars().count();
        self.position += spelling_chars;
        self.after_state_boundary()?;
        Ok(Some(canonical.to_string()))
    }

    fn after_state_boundary(&self) -> Result<(), ParseError> {
        let current = self.current();
        if self.eof() || current.map(is_whitespace).unwrap_or(false) {
            return Ok(());
        }
        if matches!(current, Some('+') | Some('.') | Some('·')) {
            return Ok(());
        }
        if self.starts_with("\\cdot") || self.arrow_at().is_some() {
            return Ok(());
        }
        Err(self.fail(
            self.position,
            &format!("unexpected {} after state marker", inspect_char(current)),
        ))
    }

    fn arrow_at(&self) -> Option<(&'static str, &'static str)> {
        ARROWS
            .iter()
            .copied()
            .find(|(arrow, _)| self.starts_with(arrow))
    }

    fn parse_chain(&mut self) -> Result<String, ParseError> {
        let mut text = self.parse_side()?;
        loop {
            self.skip_whitespace();
            if self.eof() {
                break;
            }
            let Some((arrow, mapped)) = self.arrow_at() else {
                return Err(self.fail(
                    self.position,
                    &format!("unexpected {}", inspect_char(self.current())),
                ));
            };
            self.position += arrow.chars().count();
            let conditions = self.parse_conditions()?;
            text.push_str(&format!(" {mapped}{conditions}"));
            self.skip_whitespace();
            if self.eof() {
                return Err(self.fail(self.position, "missing product after arrow"));
            }
            let right = self.parse_side()?;
            text.push_str(&format!(" {right}"));
        }
        Ok(text)
    }

    fn parse_side(&mut self) -> Result<String, ParseError> {
        let mut terms: Vec<String> = Vec::new();
        self.skip_whitespace();
        terms.push(self.parse_term()?);
        loop {
            self.skip_whitespace();
            if self.eof() || self.arrow_at().is_some() {
                break;
            }
            if self.current() != Some('+') {
                return Err(self.fail(
                    self.position,
                    &format!("unexpected {}", inspect_char(self.current())),
                ));
            }
            self.position += 1;
            self.skip_whitespace();
            if self.eof() || self.arrow_at().is_some() {
                return Err(self.fail(self.position, "missing term after '+'"));
            }
            terms.push(self.parse_term()?);
        }
        Ok(terms.join(" + "))
    }

    fn parse_conditions(&mut self) -> Result<String, ParseError> {
        if self.current() != Some('[') {
            return Ok(String::new());
        }
        let above = self.read_bracket()?;
        let mut below: Option<String> = None;
        if self.current() == Some('[') {
            below = Some(self.read_bracket()?);
        }
        let above = above.trim().to_string();
        let below = below.map(|text| text.trim().to_string());
        match (above.is_empty(), below.as_deref()) {
            (false, Some(text)) if !text.is_empty() => Ok(format!("[{above}][{text}]")),
            (false, _) => Ok(format!("[{above}]")),
            (true, Some(text)) if !text.is_empty() => Ok(format!("[][{text}]")),
            _ => Ok(String::new()),
        }
    }

    fn read_bracket(&mut self) -> Result<String, ParseError> {
        let start = self.position;
        self.position += 1;
        let content_start = self.position;
        while !self.eof() && self.current() != Some(']') {
            if self.current() == Some('[') {
                return Err(self.fail(self.position, "nested bracket in arrow conditions"));
            }
            if self.current() == Some('\\') {
                return Err(self.fail(self.position, "command in arrow conditions is unsupported"));
            }
            self.position += 1;
        }
        if self.eof() {
            return Err(self.fail(start, "unterminated arrow conditions"));
        }
        let content: String = self.content[content_start..self.position].iter().collect();
        self.position += 1;
        Ok(content)
    }

    fn parse_term(&mut self) -> Result<String, ParseError> {
        if self.current() == Some('$') {
            return self.parse_math_term();
        }
        let mut components = vec![self.parse_component()?];
        loop {
            let save = self.position;
            self.skip_whitespace();
            if self.adduct_separator_at() {
                self.consume_adduct_separator();
                self.skip_whitespace();
                components.push(self.parse_component()?);
            } else {
                self.position = save;
                break;
            }
        }
        Ok(components.join(" . "))
    }

    fn parse_math_term(&mut self) -> Result<String, ParseError> {
        let start = self.position;
        self.position += 1;
        let content_start = self.position;
        while !self.eof() && self.current() != Some('$') {
            self.position += 1;
        }
        if self.eof() {
            return Err(self.fail(start, "unterminated $...$ math"));
        }
        let content: String = self.content[content_start..self.position].iter().collect();
        self.position += 1;
        let trimmed = content.trim();
        if trimmed.is_empty() {
            return Err(self.fail(start, "empty $...$ math"));
        }
        if trimmed.contains('`') {
            return Err(self.fail(start, "backtick in $...$ math is unsupported"));
        }
        Ok(format!("`{trimmed}`"))
    }

    fn adduct_separator_at(&self) -> bool {
        matches!(self.current(), Some('.') | Some('·')) || self.starts_with("\\cdot")
    }

    fn consume_adduct_separator(&mut self) {
        if self.starts_with("\\cdot") {
            self.position += 5;
            if self.current() == Some('{') && self.peek(1) == Some('}') {
                self.position += 2;
            }
        } else {
            self.position += 1;
        }
    }

    fn parse_component(&mut self) -> Result<String, ParseError> {
        let coefficient = self.read_digits();
        if coefficient.is_some() {
            self.skip_whitespace();
            if self.eof()
                || self.adduct_separator_at()
                || self.current() == Some('+')
                || self.arrow_at().is_some()
            {
                return Err(self.fail(self.position, "coefficient without a formula"));
            }
        }
        let (body, state) = self.parse_formula(None, true)?;
        if body.is_empty() {
            return Err(self.fail(self.position, "expected a chemical formula"));
        }
        let normalized = coefficient
            .map(|digits| {
                let trimmed = digits.trim_start_matches('0');
                if trimmed.is_empty() {
                    "0".to_string()
                } else {
                    trimmed.to_string()
                }
            })
            .unwrap_or_default();
        Ok(format!("{normalized}{body}{}", state.unwrap_or_default()))
    }

    fn parse_formula(
        &mut self,
        terminator: Option<char>,
        top_level: bool,
    ) -> Result<(String, Option<String>), ParseError> {
        let mut text = String::new();
        let mut last_kind: Option<Kind> = None;
        loop {
            if self.eof() {
                break;
            }
            if terminator.is_some() && self.current() == terminator {
                break;
            }
            if top_level && self.top_delimiter_at() {
                break;
            }
            if self.current().map(is_whitespace).unwrap_or(false) {
                break;
            }
            let current = self.current();
            if current == Some('(') || current == Some('[') {
                let group = self.parse_group()?;
                text.push_str(&group);
                last_kind = Some(Kind::Group);
            } else if current == Some('^') {
                let (fragment, kind) = self.parse_caret(last_kind)?;
                text.push_str(&fragment);
                last_kind = kind;
            } else if current == Some('_') {
                let subscript = self.parse_explicit_subscript()?;
                text.push_str(&subscript);
            } else if self.starts_with("\\equiv")
                && !self
                    .peek(6)
                    .map(|ch| ch.is_ascii_alphabetic())
                    .unwrap_or(false)
            {
                let equiv = self.parse_equiv();
                text.push_str(&equiv);
                last_kind = Some(Kind::Bond);
            } else if self.starts_with("\\bond") {
                let start = self.position;
                let bond = self.parse_bond_command(start)?;
                text.push_str(&bond);
                last_kind = Some(Kind::Bond);
            } else if current == Some('\\') {
                self.parse_command()?;
            } else if let Some((bond, mapped)) = self.bond_at() {
                self.position += bond.chars().count();
                text.push_str(mapped);
                last_kind = Some(Kind::Bond);
            } else if current.map(|ch| ch.is_ascii_uppercase()).unwrap_or(false) {
                let element = self.parse_element()?;
                text.push_str(&element);
                last_kind = Some(Kind::Atom);
            } else {
                return Err(self.fail(
                    self.position,
                    &format!("unsupported construct {}", inspect_char(current)),
                ));
            }
        }
        let state = if top_level { self.parse_state()? } else { None };
        Ok((text, state))
    }

    fn top_delimiter_at(&self) -> bool {
        if self.current() == Some('+') && !self.charge_sign() {
            return true;
        }
        matches!(self.current(), Some('.') | Some('·'))
            || self.starts_with("\\cdot")
            || self.arrow_at().is_some()
            || self.state_at().is_some()
    }

    fn parse_element(&mut self) -> Result<String, ParseError> {
        let Some(first) = self.current() else {
            return Err(self.fail(self.position, "expected an element"));
        };
        self.position += 1;
        let mut symbol = first.to_string();
        if let Some(second) = self.current() {
            if second.is_ascii_lowercase() {
                symbol.push(second);
                self.position += 1;
            }
        }
        let suffix = self.parse_suffix(Kind::Atom)?;
        Ok(format!("{symbol}{suffix}"))
    }

    fn parse_group(&mut self) -> Result<String, ParseError> {
        let open = self.current().unwrap_or('(');
        let close = if open == '(' { ')' } else { ']' };
        let start = self.position;
        self.position += 1;
        let (inner, _) = self.parse_formula(Some(close), false)?;
        if inner.is_empty() {
            return Err(self.fail(start, "empty group"));
        }
        if self.eof() {
            return Err(self.fail(start, "unterminated group"));
        }
        self.position += 1;
        let suffix = self.parse_suffix(Kind::Group)?;
        Ok(format!("{open}{inner}{close}{suffix}"))
    }

    fn parse_suffix(&mut self, kind: Kind) -> Result<String, ParseError> {
        if let Some(digits) = self.read_digits() {
            if self.charge_sign() {
                if kind == Kind::Group {
                    return Err(self.fail(self.position, "charge on a group is unsupported"));
                }
                let sign = self.current().unwrap_or('+');
                self.position += 1;
                return Ok(format!("^{digits}{sign}"));
            }
            return Ok(format!("_{digits}"));
        }
        if !self.charge_sign() {
            return Ok(String::new());
        }
        if kind == Kind::Group {
            return Err(self.fail(self.position, "charge on a group is unsupported"));
        }
        let sign = self.current().unwrap_or('+');
        self.position += 1;
        Ok(format!("^{sign}"))
    }

    fn charge_sign(&self) -> bool {
        if !matches!(self.current(), Some('+') | Some('-')) {
            return false;
        }
        match self.peek(1) {
            None => true,
            Some(ch) => is_whitespace(ch) || matches!(ch, '(' | '.' | '·'),
        }
    }

    fn parse_caret(
        &mut self,
        last_kind: Option<Kind>,
    ) -> Result<(String, Option<Kind>), ParseError> {
        let start = self.position;
        let raw = self.read_script_argument()?;
        if last_kind.is_none() || last_kind == Some(Kind::Bond) {
            if raw.is_empty() || !raw.chars().all(|ch| ch.is_ascii_digit()) {
                return Err(self.fail(
                    start,
                    &format!("unsupported superscript \"{raw}\" before an element"),
                ));
            }
            let following_ok = self
                .current()
                .map(|ch| ch.is_ascii_uppercase())
                .unwrap_or(false)
                || matches!(self.current(), Some('^') | Some('_'));
            if !following_ok {
                return Err(self.fail(start, "isotope prefix without a following element"));
            }
            return Ok((format!("^{raw}"), last_kind));
        }
        if last_kind == Some(Kind::Group) {
            return Err(self.fail(start, "charge on a group is unsupported"));
        }
        if !charge_format(&raw) {
            return Err(self.fail(start, &format!("unsupported superscript \"{raw}\"")));
        }
        Ok((format!("^{raw}"), Some(Kind::Atom)))
    }

    fn parse_explicit_subscript(&mut self) -> Result<String, ParseError> {
        let start = self.position;
        let raw = self.read_script_argument()?;
        if raw.is_empty() || !raw.chars().all(|ch| ch.is_ascii_digit()) {
            return Err(self.fail(start, &format!("unsupported subscript \"{raw}\"")));
        }
        Ok(format!("_{raw}"))
    }

    fn read_script_argument(&mut self) -> Result<String, ParseError> {
        self.position += 1;
        if self.current() == Some('{') {
            self.position += 1;
            let start = self.position;
            while !self.eof() && self.current() != Some('}') {
                self.position += 1;
            }
            if self.eof() {
                return Err(self.fail(start.saturating_sub(2), "unterminated script group"));
            }
            let raw: String = self.content[start..self.position].iter().collect();
            self.position += 1;
            return Ok(raw);
        }
        let start = self.position;
        while let Some(ch) = self.current() {
            if !(ch.is_ascii_digit() || ch == '+' || ch == '-') {
                break;
            }
            self.position += 1;
        }
        Ok(self.content[start..self.position].iter().collect())
    }

    fn parse_equiv(&mut self) -> String {
        self.position += 6;
        if self.current() == Some('{') && self.peek(1) == Some('}') {
            self.position += 2;
        }
        "#".to_string()
    }

    fn bond_at(&self) -> Option<(&'static str, &'static str)> {
        BONDS
            .iter()
            .copied()
            .find(|(bond, _)| self.starts_with(bond))
    }

    fn parse_command(&mut self) -> Result<String, ParseError> {
        let start = self.position;
        let mut name = String::new();
        let mut index = self.position + 1;
        while let Some(ch) = self.content.get(index).copied() {
            if !ch.is_ascii_alphabetic() {
                break;
            }
            name.push(ch);
            index += 1;
        }
        if name.is_empty() {
            return Err(self.fail(start, "stray backslash"));
        }
        Err(self.fail(start, &format!("unsupported command \\{name}")))
    }

    fn parse_bond_command(&mut self, start: usize) -> Result<String, ParseError> {
        self.position += 5;
        if self.current() != Some('{') {
            return Err(self.fail(start, "\\bond needs an argument"));
        }
        self.position += 1;
        let open = self.position;
        while !self.eof() && self.current() != Some('}') {
            self.position += 1;
        }
        if self.eof() {
            return Err(self.fail(start, "unterminated \\bond{...}"));
        }
        let argument: String = self.content[open..self.position].iter().collect();
        self.position += 1;
        let trimmed = argument.trim();
        for (command, mapped) in BOND_COMMANDS {
            if command == trimmed {
                return Ok(mapped.to_string());
            }
        }
        Err(self.fail(start, &format!("unsupported \\bond{{{argument}}}")))
    }
}

/// Translates mhchem source into canonical AsciiChem text.
pub fn translate_mhchem(source: &str) -> Result<String, ParseError> {
    Translator::new(source).translate()
}

/// Parses mhchem source into the AsciiChem document nodes.
pub fn parse_mhchem(source: &str) -> Result<Vec<Node>, ParseError> {
    let translated = translate_mhchem(source)?;
    crate::parse_nodes(&translated)
}
