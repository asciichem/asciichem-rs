//! Spectrum stick-plot SVG (asciichem-ruby#347): axes with ticks and
//! unit labels, one stick per peak proportional to intensity, a
//! title/type label, and accessible `<title>`/`<desc>`. Deterministic
//! numeric formatting; a peak whose intensity is absent or non-numeric
//! draws at the default intensity 1 (full height when no numeric
//! intensities exist).
use std::fmt::Display;

use crate::model::Spectrum;

const WIDTH: i32 = 480;
const HEIGHT: i32 = 320;
const LEFT: i32 = 56;
const RIGHT: i32 = 20;
const TOP: i32 = 36;
const BOTTOM: i32 = 44;
const RIGHT_X: i32 = WIDTH - RIGHT;
const BOTTOM_Y: i32 = HEIGHT - BOTTOM;
const PLOT_WIDTH: i32 = RIGHT_X - LEFT;
const PLOT_HEIGHT: i32 = BOTTOM_Y - TOP;
const X_TICKS: i32 = 4;
const Y_TICKS: i32 = 3;
const FONT: &str = "Helvetica, Arial, sans-serif";
const DEFAULT_INTENSITY: f64 = 1.0;

struct Info {
    label: String,
    x_label: String,
    y_label: String,
    peaks: Vec<(f64, f64)>,
    count: usize,
    low: f64,
    high: f64,
    max_y: f64,
}

fn escape_xml(text: &str) -> String {
    text.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
}

fn escape_attr(text: &str) -> String {
    escape_xml(text).replace('"', "&quot;")
}

fn numeric_value(raw: Option<&str>) -> Option<f64> {
    let text = raw.unwrap_or("").trim();
    if text.is_empty() {
        return None;
    }
    text.parse::<f64>().ok().filter(|value| value.is_finite())
}

fn peak_intensity(peak: &crate::model::SpectrumPeak) -> f64 {
    let raw = peak.intensity.as_deref().unwrap_or("").trim();
    if raw.is_empty() {
        return DEFAULT_INTENSITY;
    }
    let text = raw.strip_suffix('%').unwrap_or(raw).trim();
    numeric_value(Some(text)).unwrap_or(DEFAULT_INTENSITY)
}

fn round_half(value: f64, digits: i32) -> f64 {
    let factor = 10f64.powi(digits);
    let scaled = value * factor;
    let rounded = if scaled >= 0.0 {
        (scaled + 0.5).floor()
    } else {
        -(-scaled + 0.5).floor()
    };
    rounded / factor
}

fn format_plot_number(value: f64) -> String {
    if value == 0.0 {
        return "0".to_string();
    }
    format!("{value}")
}

fn plot_number(value: f64, digits: i32) -> String {
    format_plot_number(round_half(value, digits))
}

fn param<'a>(spectrum: &'a Spectrum, key: &str) -> &'a str {
    spectrum
        .params
        .iter()
        .find(|(name, _)| name == key)
        .map(|(_, value)| value.as_str())
        .unwrap_or("")
}

fn axis_label(default_label: &str, units: &str) -> String {
    let trimmed = units.trim();
    if trimmed.is_empty() {
        default_label.to_string()
    } else {
        format!("{default_label} ({trimmed})")
    }
}

fn plot_info(spectrum: &Spectrum) -> Info {
    let mut peaks: Vec<(f64, f64)> = Vec::new();
    for peak in &spectrum.peaks {
        let Some(x) = numeric_value(peak.position.as_deref()) else {
            continue;
        };
        peaks.push((x, peak_intensity(peak)));
    }
    let xs: Vec<f64> = peaks.iter().map(|(x, _)| *x).collect();
    let (mut low, mut high) = if xs.is_empty() {
        (0.0, 1.0)
    } else {
        (
            xs.iter().copied().fold(f64::INFINITY, f64::min),
            xs.iter().copied().fold(f64::NEG_INFINITY, f64::max),
        )
    };
    if high <= low {
        low -= 1.0;
        high += 1.0;
    }
    let max_peak = peaks
        .iter()
        .map(|(_, y)| *y)
        .fold(f64::NEG_INFINITY, f64::max);
    let max_y = if max_peak.is_finite() {
        DEFAULT_INTENSITY.max(max_peak)
    } else {
        DEFAULT_INTENSITY
    };
    let type_label = match spectrum.technique.as_deref() {
        Some(technique) => format!("spectrum[{technique}]"),
        None => "spectrum".to_string(),
    };
    let title = param(spectrum, "title").trim();
    let label = if title.is_empty() {
        type_label
    } else {
        format!("{type_label} — {title}")
    };
    Info {
        label,
        x_label: axis_label("position", param(spectrum, "xunits")),
        y_label: axis_label("intensity", param(spectrum, "yunits")),
        count: peaks.len(),
        peaks,
        low,
        high,
        max_y,
    }
}

fn scale_x(value: f64, info: &Info) -> String {
    let span = info.high - info.low;
    let pixel = f64::from(LEFT) + ((value - info.low) / span * f64::from(PLOT_WIDTH));
    format_plot_number(round_half(pixel, 1))
}

fn scale_y(value: f64, info: &Info) -> String {
    let clamped = if value < 0.0 { 0.0 } else { value };
    let pixel = f64::from(BOTTOM_Y) - ((clamped / info.max_y) * f64::from(PLOT_HEIGHT));
    format_plot_number(round_half(pixel, 1))
}

fn text_tag(
    x: impl Display,
    y: impl Display,
    content: &str,
    size: i32,
    anchor: Option<&str>,
    weight: Option<i32>,
    extra: Option<&str>,
) -> String {
    let mut attributes = vec![format!("x=\"{x}\""), format!("y=\"{y}\"")];
    if let Some(anchor) = anchor {
        attributes.push(format!("text-anchor=\"{anchor}\""));
    }
    if let Some(weight) = weight {
        attributes.push(format!("font-weight=\"{weight}\""));
    }
    if let Some(extra) = extra {
        attributes.push(extra.to_string());
    }
    attributes.push(format!("font-family=\"{FONT}\""));
    attributes.push(format!("font-size=\"{size}\""));
    attributes.push("fill=\"currentColor\"".to_string());
    format!(
        "  <text {}>{}</text>",
        attributes.join(" "),
        escape_xml(content)
    )
}

fn line_tag(
    x1: impl Display,
    y1: impl Display,
    x2: impl Display,
    y2: impl Display,
    width: &str,
) -> String {
    format!(
        "  <line x1=\"{x1}\" y1=\"{y1}\" x2=\"{x2}\" y2=\"{y2}\" stroke=\"currentColor\" stroke-width=\"{width}\"/>"
    )
}

/// Renders one spectrum as the deterministic 480×320 stick plot.
pub fn render_spectrum_plot(spectrum: &Spectrum) -> String {
    let info = plot_info(spectrum);
    let mut lines: Vec<String> = Vec::new();
    lines.push("<?xml version=\"1.0\" encoding=\"UTF-8\"?>".to_string());
    lines.push(format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{WIDTH}\" height=\"{HEIGHT}\" viewBox=\"0 0 {WIDTH} {HEIGHT}\" role=\"img\" aria-label=\"{}\">",
        escape_attr(&format!("{} stick plot", info.label))
    ));
    lines.push(format!(
        "  <title>{}</title>",
        escape_xml(&format!("{} stick plot", info.label))
    ));
    let description = format!(
        "{} stick plot with {} peaks; x: {}, y: {}",
        info.label, info.count, info.x_label, info.y_label
    );
    lines.push(format!("  <desc>{}</desc>", escape_xml(&description)));
    lines.push("  <rect width=\"100%\" height=\"100%\" fill=\"transparent\"/>".to_string());
    lines.push(text_tag(LEFT, 22, &info.label, 14, None, Some(600), None));
    lines.push(line_tag(LEFT, TOP, LEFT, BOTTOM_Y, "1"));
    lines.push(line_tag(LEFT, BOTTOM_Y, RIGHT_X, BOTTOM_Y, "1"));
    let span = info.high - info.low;
    for index in 0..=X_TICKS {
        let value = info.low + ((span * f64::from(index)) / f64::from(X_TICKS));
        let x = scale_x(value, &info);
        lines.push(line_tag(&x, BOTTOM_Y, &x, BOTTOM_Y + 4, "1"));
        lines.push(text_tag(
            &x,
            BOTTOM_Y + 17,
            &plot_number(value, 6),
            11,
            Some("middle"),
            None,
            None,
        ));
    }
    for index in 0..=Y_TICKS {
        let value = (info.max_y * f64::from(index)) / f64::from(Y_TICKS);
        let y = scale_y(value, &info);
        lines.push(line_tag(LEFT - 4, &y, LEFT, &y, "1"));
        let label_y = round_half(y.parse::<f64>().unwrap_or(0.0) + 4.0, 1);
        lines.push(text_tag(
            LEFT - 8,
            format_plot_number(label_y),
            &plot_number(value, 6),
            11,
            Some("end"),
            None,
            None,
        ));
    }
    lines.push(text_tag(
        LEFT + PLOT_WIDTH / 2,
        HEIGHT - 8,
        &info.x_label,
        11,
        Some("middle"),
        None,
        None,
    ));
    let y_label_x = 14;
    let y_label_y = TOP + PLOT_HEIGHT / 2;
    lines.push(text_tag(
        y_label_x,
        y_label_y,
        &info.y_label,
        11,
        Some("middle"),
        None,
        Some(&format!(
            "transform=\"rotate(-90 {y_label_x} {y_label_y})\""
        )),
    ));
    for (peak_x, peak_y) in &info.peaks {
        let x = scale_x(*peak_x, &info);
        let y = scale_y(*peak_y, &info);
        lines.push(line_tag(&x, BOTTOM_Y, &x, &y, "1.5"));
    }
    lines.push("</svg>".to_string());
    lines.join("\n")
}
