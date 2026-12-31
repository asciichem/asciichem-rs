//! JCAMP-DX (IUPAC spectral data exchange) ingestion into the spectrum
//! model (asciichem-ruby#347): the Rust mirror of `AsciiChem::Jcamp`.
//!
//! ```ignore
//! let nodes = asciichem::jcamp::parse_jcamp(source)?; // one Node::Spectrum
//! ```
use std::collections::BTreeMap;

use crate::model::{Node, Spectrum, SpectrumPeak};
use crate::ParseError;

const HANDLED_RECORDS: [&str; 11] = [
    "TITLE",
    "JCAMP-DX",
    "XUNITS",
    "YUNITS",
    "FIRSTX",
    "LASTX",
    "NPOINTS",
    "XFACTOR",
    "YFACTOR",
    "FIRSTY",
    "DATA TYPE",
];

const IGNORED_RECORDS: [&str; 17] = [
    "DATA CLASS",
    "ORIGIN",
    "OWNER",
    "DATE",
    "TIME",
    "RESOLUTION",
    "MOLFORM",
    "TEMPERATURE",
    "PRESSURE",
    "CONCENTRATION",
    "SAMPLING PROCEDURE",
    "PATH LENGTH",
    "BLOCKS",
    "MAXY",
    "MINY",
    "DELTAX",
    "CAS REGISTRY NO",
];

const DATA_RECORDS: [&str; 3] = ["PEAK TABLE", "XYDATA", "XYPOINTS"];

#[derive(Debug, Clone)]
struct RecordEntry {
    value: String,
    line: usize,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum DataForm {
    Pairs,
    Xpp,
}

#[derive(Debug, Clone)]
struct DataRecord {
    form: DataForm,
    lines: Vec<(String, usize)>,
    line: usize,
}

fn error(message: impl Into<String>) -> ParseError {
    ParseError {
        message: message.into(),
    }
}

fn type_for(data_type: &str) -> Option<&'static str> {
    match data_type {
        "INFRARED SPECTRUM" | "INFRARED" | "IR SPECTRUM" => Some("ir"),
        "NMR SPECTRUM" => Some("nmr"),
        "MASS SPECTRUM" | "MS SPECTRUM" => Some("ms"),
        "RAMAN SPECTRUM" => Some("raman"),
        "UV/VIS SPECTRUM" | "UV-VIS SPECTRUM" => Some("uv-vis"),
        "FLUORESCENCE SPECTRUM" => Some("fluorescence"),
        _ => None,
    }
}

fn format_number(value: f64) -> String {
    if value == 0.0 {
        return "0".to_string();
    }
    format!("{value}")
}

fn valid_number(text: &str) -> bool {
    let bytes = text.as_bytes();
    let mut position = 0;
    if position < bytes.len() && (bytes[position] == b'+' || bytes[position] == b'-') {
        position += 1;
    }
    let mut before = 0;
    while position < bytes.len() && bytes[position].is_ascii_digit() {
        position += 1;
        before += 1;
    }
    let mut after = 0;
    if position < bytes.len() && bytes[position] == b'.' {
        position += 1;
        while position < bytes.len() && bytes[position].is_ascii_digit() {
            position += 1;
            after += 1;
        }
    }
    if before == 0 && after == 0 {
        return false;
    }
    if position < bytes.len() && (bytes[position] == b'e' || bytes[position] == b'E') {
        position += 1;
        if position < bytes.len() && (bytes[position] == b'+' || bytes[position] == b'-') {
            position += 1;
        }
        let mut exponent_digits = 0;
        while position < bytes.len() && bytes[position].is_ascii_digit() {
            position += 1;
            exponent_digits += 1;
        }
        if exponent_digits == 0 {
            return false;
        }
    }
    position == bytes.len()
}

fn strip_comment(line: &str) -> String {
    match line.find("$$") {
        Some(cut) => line[..cut].trim_end().to_string(),
        None => line.to_string(),
    }
}

fn split_record(record: &str, line_number: usize) -> Result<(String, String), ParseError> {
    let body = record.strip_prefix("##").unwrap_or(record);
    let Some(equals) = body.find('=') else {
        return Err(error(format!(
            "malformed JCAMP-DX record at line {line_number}"
        )));
    };
    let label = body[..equals].trim().to_string();
    let value = body[equals + 1..].trim().to_string();
    if label.is_empty() {
        return Err(error(format!(
            "malformed JCAMP-DX record at line {line_number}"
        )));
    }
    Ok((label, value))
}

fn data_form(value: &str, label: &str, line_number: usize) -> Result<DataForm, ParseError> {
    let text = value.trim();
    let inner = text
        .strip_prefix('(')
        .and_then(|rest| rest.strip_suffix(')'))
        .unwrap_or(text);
    let normalized: String = inner
        .to_uppercase()
        .chars()
        .filter(|character| !character.is_whitespace())
        .collect();
    let form = match normalized.as_str() {
        "XY..XY" => DataForm::Pairs,
        "X++(Y..Y)" => DataForm::Xpp,
        _ => {
            return Err(error(format!(
                "unsupported JCAMP-DX data form {value:?} (line {line_number})"
            )));
        }
    };
    if label != "XYDATA" && form != DataForm::Pairs {
        return Err(error(format!(
            "unsupported JCAMP-DX data form {value:?} for ##{label} (line {line_number})"
        )));
    }
    Ok(form)
}

fn collect_data_lines(lines: &[String], start: usize) -> (usize, Vec<(String, usize)>) {
    let mut collected = Vec::new();
    let mut index = start;
    while index < lines.len() {
        let raw = lines[index].replace('\r', "");
        if raw.starts_with("##") {
            break;
        }
        let line_number = index + 1;
        index += 1;
        let text = strip_comment(&raw);
        if !text.trim().is_empty() {
            collected.push((text, line_number));
        }
    }
    (index, collected)
}

struct Parser {
    lines: Vec<String>,
    records: BTreeMap<String, RecordEntry>,
    data: Option<DataRecord>,
}

impl Parser {
    fn new(source: &str) -> Self {
        Parser {
            lines: source.split('\n').map(str::to_string).collect(),
            records: BTreeMap::new(),
            data: None,
        }
    }

    fn parse(&mut self) -> Result<Vec<Node>, ParseError> {
        let mut index = 0usize;
        let mut saw_end = false;
        while index < self.lines.len() {
            let line = self.lines[index].replace('\r', "");
            let line_number = index + 1;
            index += 1;
            if line.trim().is_empty() || line.trim().starts_with("$$") {
                continue;
            }
            if !line.starts_with("##") {
                return Err(error(format!(
                    "unexpected JCAMP-DX line {line:?} (line {line_number})"
                )));
            }
            let (label, value) = split_record(&strip_comment(&line), line_number)?;
            let upper = label.to_uppercase();
            if upper == "END" {
                saw_end = true;
                break;
            }
            index = self.handle_record(&upper, &label, &value, line_number, index)?;
        }
        if !saw_end {
            return Err(error("JCAMP-DX missing ##END= record (truncated file)"));
        }
        self.build()
    }

    fn handle_record(
        &mut self,
        upper: &str,
        label: &str,
        value: &str,
        line_number: usize,
        index: usize,
    ) -> Result<usize, ParseError> {
        if upper.starts_with('$') {
            return Ok(index);
        }
        if DATA_RECORDS.contains(&upper) {
            if self.data.is_some() {
                return Err(error(format!(
                    "duplicate JCAMP-DX data record ##{label} (line {line_number})"
                )));
            }
            let form = data_form(value, upper, line_number)?;
            let (next_index, lines) = collect_data_lines(&self.lines, index);
            self.data = Some(DataRecord {
                form,
                lines,
                line: line_number,
            });
            return Ok(next_index);
        }
        if IGNORED_RECORDS.contains(&upper) {
            return Ok(index);
        }
        if !HANDLED_RECORDS.contains(&upper) {
            return Err(error(format!(
                "unsupported JCAMP-DX record ##{label} (line {line_number})"
            )));
        }
        self.records.insert(
            upper.to_string(),
            RecordEntry {
                value: value.to_string(),
                line: line_number,
            },
        );
        Ok(index)
    }

    fn build(&self) -> Result<Vec<Node>, ParseError> {
        let technique = self.spectrum_type()?;
        let Some(data) = &self.data else {
            return Err(error(
                "JCAMP-DX has no data record (PEAK TABLE, XYDATA, or XYPOINTS)",
            ));
        };
        let mut params: Vec<(String, String)> = Vec::new();
        for (record, key) in [
            ("TITLE", "title"),
            ("XUNITS", "xunits"),
            ("YUNITS", "yunits"),
        ] {
            let text = self
                .records
                .get(record)
                .map(|entry| entry.value.trim().to_string())
                .unwrap_or_default();
            if !text.is_empty() {
                params.push((key.to_string(), text));
            }
        }
        let peaks = DataReader::new(&self.records).read(data)?;
        Ok(vec![Node::Spectrum(Spectrum {
            technique: Some(technique.to_string()),
            params,
            peaks,
        })])
    }

    fn spectrum_type(&self) -> Result<&'static str, ParseError> {
        let Some(record) = self.records.get("DATA TYPE") else {
            return Err(error("JCAMP-DX missing ##DATA TYPE="));
        };
        let normalized: String = record
            .value
            .trim()
            .to_uppercase()
            .split_whitespace()
            .collect::<Vec<_>>()
            .join(" ");
        match type_for(&normalized) {
            Some(mapped) => Ok(mapped),
            None => Err(error(format!(
                "unsupported JCAMP-DX DATA TYPE {:?} (line {})",
                record.value.trim(),
                record.line
            ))),
        }
    }
}

struct DataReader<'a> {
    records: &'a BTreeMap<String, RecordEntry>,
}

impl<'a> DataReader<'a> {
    fn new(records: &'a BTreeMap<String, RecordEntry>) -> Self {
        DataReader { records }
    }

    fn read(&self, data: &DataRecord) -> Result<Vec<SpectrumPeak>, ParseError> {
        match data.form {
            DataForm::Xpp => self.parse_xpp(data),
            DataForm::Pairs => self.parse_pairs(data),
        }
    }

    fn parse_pairs(&self, data: &DataRecord) -> Result<Vec<SpectrumPeak>, ParseError> {
        let xfactor = self.factor("XFACTOR")?;
        let yfactor = self.factor("YFACTOR")?;
        let tokens = pair_tokens(data)?;
        if !tokens.len().is_multiple_of(2) {
            return Err(error(format!(
                "JCAMP-DX pair data needs an even number of values (line {})",
                tokens.last().map(|(_, line)| *line).unwrap_or(data.line)
            )));
        }
        let mut peaks = Vec::with_capacity(tokens.len() / 2);
        for pair in tokens.chunks(2) {
            let x = self.numeric(&pair[0].0, "X value", pair[0].1)? * xfactor;
            let y = self.numeric(&pair[1].0, "Y value", pair[1].1)? * yfactor;
            peaks.push(peak(x, y));
        }
        Ok(peaks)
    }

    fn parse_xpp(&self, data: &DataRecord) -> Result<Vec<SpectrumPeak>, ParseError> {
        let npoints = self.point_count()?;
        let delta = self.x_step(npoints)?;
        let xfactor = self.factor("XFACTOR")?;
        let yfactor = self.factor("YFACTOR")?;
        let mut peaks: Vec<SpectrumPeak> = Vec::new();
        for (text, line_number) in &data.lines {
            peaks.extend(self.xpp_row(text, *line_number, delta, xfactor, yfactor)?);
        }
        if peaks.len() != npoints {
            return Err(error(format!(
                "JCAMP-DX ##NPOINTS={npoints} but data holds {} points",
                peaks.len()
            )));
        }
        Ok(peaks)
    }

    fn point_count(&self) -> Result<usize, ParseError> {
        let Some(record) = self.records.get("NPOINTS") else {
            return Err(error("JCAMP-DX X++(Y..Y) data needs ##NPOINTS="));
        };
        let value = self.numeric(&record.value, "##NPOINTS", record.line)?;
        if value.fract() != 0.0 || value <= 0.0 {
            return Err(error(format!(
                "JCAMP-DX ##NPOINTS: invalid count {:?} (line {})",
                record.value, record.line
            )));
        }
        Ok(value as usize)
    }

    fn x_step(&self, npoints: usize) -> Result<f64, ParseError> {
        let firstx = self.ldr_number("FIRSTX")?;
        let lastx = self.ldr_number("LASTX")?;
        if npoints > 1 && (firstx.is_none() || lastx.is_none()) {
            return Err(error(
                "JCAMP-DX X++(Y..Y) data needs ##FIRSTX= and ##LASTX=",
            ));
        }
        if npoints > 1 {
            Ok((lastx.unwrap_or(0.0) - firstx.unwrap_or(0.0)) / (npoints - 1) as f64)
        } else {
            Ok(0.0)
        }
    }

    fn xpp_row(
        &self,
        text: &str,
        line_number: usize,
        delta: f64,
        xfactor: f64,
        yfactor: f64,
    ) -> Result<Vec<SpectrumPeak>, ParseError> {
        let tokens: Vec<&str> = text
            .split(|character: char| character == ',' || character.is_whitespace())
            .filter(|token| !token.is_empty())
            .collect();
        if tokens.len() < 2 {
            return Err(error(format!(
                "JCAMP-DX X++(Y..Y) line needs an X value and Y values (line {line_number})"
            )));
        }
        let x_start = self.numeric(tokens[0], "X value", line_number)? * xfactor;
        let mut peaks = Vec::with_capacity(tokens.len() - 1);
        for (offset, token) in tokens[1..].iter().enumerate() {
            let y = self.numeric(token, "Y value", line_number)? * yfactor;
            peaks.push(peak(x_start + offset as f64 * delta, y));
        }
        Ok(peaks)
    }

    fn factor(&self, label: &str) -> Result<f64, ParseError> {
        Ok(self.ldr_number(label)?.unwrap_or(1.0))
    }

    fn ldr_number(&self, label: &str) -> Result<Option<f64>, ParseError> {
        let Some(record) = self.records.get(label) else {
            return Ok(None);
        };
        Ok(Some(self.numeric(
            &record.value,
            &format!("##{label}"),
            record.line,
        )?))
    }

    fn numeric(&self, text: &str, what: &str, line_number: usize) -> Result<f64, ParseError> {
        let cleaned = text.trim();
        if !valid_number(cleaned) {
            return Err(error(format!(
                "JCAMP-DX {what}: invalid number {text:?} (line {line_number})"
            )));
        }
        cleaned.parse::<f64>().map_err(|_| {
            error(format!(
                "JCAMP-DX {what}: invalid number {text:?} (line {line_number})"
            ))
        })
    }
}

fn pair_tokens(data: &DataRecord) -> Result<Vec<(String, usize)>, ParseError> {
    let mut tokens: Vec<(String, usize)> = Vec::new();
    for (text, line_number) in &data.lines {
        for token in text
            .split(|character: char| character == ',' || character.is_whitespace())
            .filter(|token| !token.is_empty())
        {
            tokens.push((token.to_string(), *line_number));
        }
    }
    if tokens.is_empty() {
        return Err(error(format!(
            "JCAMP-DX data record is empty (line {})",
            data.line
        )));
    }
    Ok(tokens)
}

fn peak(position: f64, intensity: f64) -> SpectrumPeak {
    SpectrumPeak {
        position: Some(format_number(position)),
        intensity: Some(format_number(intensity)),
        multiplicity: None,
        assignment: None,
    }
}

/// Parses JCAMP-DX text into the spectrum node of the document (one
/// `Node::Spectrum`).
pub fn parse_jcamp(source: &str) -> Result<Vec<Node>, ParseError> {
    Parser::new(source).parse()
}
