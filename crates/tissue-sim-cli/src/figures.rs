//! Reproduction figures as self-contained SVG documents (no plotting dependency).

use std::fmt::Write as _;

use tissue_sim_core::analysis::LogFit;

use crate::export::base64;

/// Marker style of a data series (paper conventions for Fig. 2).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Marker {
    /// Filled square (dark-cell series in the paper).
    FilledSquare,
    /// Open square (light-cell series in the paper).
    OpenSquare,
    /// Filled triangle (heterotypic boundary in the paper).
    Triangle,
    /// Thin polyline without markers (used for sweep overlays).
    Line,
}

/// One plotted series.
#[derive(Debug, Clone)]
pub struct Series {
    pub label: String,
    pub points: Vec<(f64, f64)>,
    pub marker: Marker,
    pub colour: &'static str,
    pub opacity: f64,
}

/// A straight line in (log10 t, y): `y = intercept + slope · log10 t` over `[t_min, t_max]`.
#[derive(Debug, Clone)]
pub struct FitLine {
    pub fit: LogFit,
    pub colour: &'static str,
}

/// Plot with a logarithmic time axis.
#[derive(Debug, Clone)]
pub struct LogTimePlot {
    pub title: String,
    pub y_label: String,
    pub series: Vec<Series>,
    pub fits: Vec<FitLine>,
    pub t_max: f64,
    pub caption: Vec<String>,
}

const W: f64 = 640.0;
const H: f64 = 420.0;
const LEFT: f64 = 72.0;
const RIGHT: f64 = 170.0;
const TOP: f64 = 40.0;
const BOTTOM: f64 = 56.0;

fn nice_ceiling(v: f64) -> f64 {
    if v <= 0.0 {
        return 1.0;
    }
    let exp = v.log10().floor() as i32;
    // Dividing by a power of ten (rather than multiplying by 0.1…) keeps ticks exact.
    let scaled = |step: f64| {
        if exp < 0 {
            step / 10f64.powi(-exp)
        } else {
            step * 10f64.powi(exp)
        }
    };
    for step in [1.0, 1.2, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0] {
        if scaled(step) >= v {
            return scaled(step);
        }
    }
    scaled(10.0)
}

fn escape(s: &str) -> String {
    s.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
}

impl LogTimePlot {
    /// Renders the plot. Points with t ≤ 0 are skipped (t = 0 cannot sit on a log axis).
    pub fn to_svg(&self) -> String {
        let decades = self.t_max.log10().ceil().max(1.0);
        let y_max = nice_ceiling(
            self.series
                .iter()
                .flat_map(|s| s.points.iter().map(|p| p.1))
                .fold(0.0, f64::max)
                * 1.08,
        );
        let pw = W - LEFT - RIGHT;
        let ph = H - TOP - BOTTOM - 14.0 * self.caption.len() as f64;
        let x = |t: f64| LEFT + t.log10() / decades * pw;
        let y = |v: f64| TOP + ph - v / y_max * ph;

        let mut svg = String::new();
        let total_h = H;
        let _ = write!(
            svg,
            r##"<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{total_h}" viewBox="0 0 {W} {total_h}" font-family="Helvetica, Arial, sans-serif" font-size="12">
<rect width="100%" height="100%" fill="#ffffff"/>
<text x="{LEFT}" y="22" font-size="14" font-weight="bold">{}</text>
"##,
            escape(&self.title)
        );
        // Axes and grid.
        let _ = writeln!(
            svg,
            r##"<rect x="{LEFT}" y="{TOP}" width="{pw}" height="{ph}" fill="none" stroke="#222" stroke-width="1"/>"##
        );
        for d in 0..=decades as i32 {
            let xx = x(10f64.powi(d));
            let _ = writeln!(
                svg,
                r##"<line x1="{xx:.2}" y1="{TOP}" x2="{xx:.2}" y2="{:.2}" stroke="#ddd"/><text x="{xx:.2}" y="{:.2}" text-anchor="middle">10<tspan dy="-5" font-size="9">{d}</tspan></text>"##,
                TOP + ph,
                TOP + ph + 18.0
            );
            if d < decades as i32 {
                for m in 2..10 {
                    let xm = x(m as f64 * 10f64.powi(d));
                    let _ = writeln!(
                        svg,
                        r##"<line x1="{xm:.2}" y1="{:.2}" x2="{xm:.2}" y2="{:.2}" stroke="#222"/>"##,
                        TOP + ph - 4.0,
                        TOP + ph
                    );
                }
            }
        }
        for k in 0..=5 {
            let v = y_max * k as f64 / 5.0;
            let yy = y(v);
            let _ = writeln!(
                svg,
                r##"<line x1="{LEFT}" y1="{yy:.2}" x2="{:.2}" y2="{yy:.2}" stroke="#eee"/><text x="{:.2}" y="{:.2}" text-anchor="end">{}</text>"##,
                LEFT + pw,
                LEFT - 6.0,
                yy + 4.0,
                format_tick(v)
            );
        }
        let _ = writeln!(
            svg,
            r##"<text x="{:.2}" y="{:.2}" text-anchor="middle">time (MCS)</text>"##,
            LEFT + pw / 2.0,
            TOP + ph + 36.0
        );
        let _ = writeln!(
            svg,
            r##"<text transform="translate(18 {:.2}) rotate(-90)" text-anchor="middle">{}</text>"##,
            TOP + ph / 2.0,
            escape(&self.y_label)
        );

        // Fits.
        for f in &self.fits {
            let (t0, t1) = (f.fit.t_min, f.fit.t_max);
            let (y0, y1) = (
                f.fit.intercept + f.fit.slope * t0.log10(),
                f.fit.intercept + f.fit.slope * t1.log10(),
            );
            let _ = writeln!(
                svg,
                r##"<line x1="{:.2}" y1="{:.2}" x2="{:.2}" y2="{:.2}" stroke="{}" stroke-width="1.2"/>"##,
                x(t0),
                y(y0),
                x(t1),
                y(y1),
                f.colour
            );
        }

        // Series.
        for s in &self.series {
            let pts: Vec<(f64, f64)> = s
                .points
                .iter()
                .filter(|p| p.0 > 0.0 && p.1.is_finite())
                .map(|&(t, v)| (x(t), y(v)))
                .collect();
            let _ = write!(svg, r##"<g opacity="{}">"##, s.opacity);
            match s.marker {
                Marker::Line => {
                    let path: Vec<String> =
                        pts.iter().map(|(a, b)| format!("{a:.2},{b:.2}")).collect();
                    let _ = write!(
                        svg,
                        r##"<polyline points="{}" fill="none" stroke="{}" stroke-width="1"/>"##,
                        path.join(" "),
                        s.colour
                    );
                }
                m => {
                    for (a, b) in pts {
                        let _ = write!(svg, "{}", marker_svg(m, a, b, s.colour));
                    }
                }
            }
            let _ = writeln!(svg, "</g>");
        }

        // Legend.
        let lx = LEFT + pw + 14.0;
        for (i, s) in self
            .series
            .iter()
            .filter(|s| !s.label.is_empty())
            .enumerate()
        {
            let ly = TOP + 10.0 + 20.0 * i as f64;
            let glyph = match s.marker {
                Marker::Line => format!(
                    r##"<line x1="{:.2}" y1="{ly:.2}" x2="{:.2}" y2="{ly:.2}" stroke="{}" stroke-width="2"/>"##,
                    lx,
                    lx + 14.0,
                    s.colour
                ),
                m => marker_svg(m, lx + 7.0, ly, s.colour),
            };
            let _ = writeln!(
                svg,
                r##"{glyph}<text x="{:.2}" y="{:.2}">{}</text>"##,
                lx + 22.0,
                ly + 4.0,
                escape(&s.label)
            );
        }
        for (i, line) in self.caption.iter().enumerate() {
            let _ = writeln!(
                svg,
                r##"<text x="{LEFT}" y="{:.2}" font-size="10.5" fill="#444">{}</text>"##,
                TOP + ph + 52.0 + 14.0 * i as f64,
                escape(line)
            );
        }
        svg.push_str("</svg>\n");
        svg
    }
}

fn format_tick(v: f64) -> String {
    let s = format!("{v:.3}");
    let s = s.trim_end_matches('0').trim_end_matches('.');
    if s.is_empty() { "0".into() } else { s.into() }
}

fn marker_svg(m: Marker, x: f64, y: f64, colour: &str) -> String {
    let r = 3.2;
    match m {
        Marker::FilledSquare => format!(
            r##"<rect x="{:.2}" y="{:.2}" width="{:.1}" height="{:.1}" fill="{colour}"/>"##,
            x - r,
            y - r,
            2.0 * r,
            2.0 * r
        ),
        Marker::OpenSquare => format!(
            r##"<rect x="{:.2}" y="{:.2}" width="{:.1}" height="{:.1}" fill="#fff" stroke="{colour}" stroke-width="1.2"/>"##,
            x - r,
            y - r,
            2.0 * r,
            2.0 * r
        ),
        Marker::Triangle => format!(
            r##"<polygon points="{:.2},{:.2} {:.2},{:.2} {:.2},{:.2}" fill="{colour}"/>"##,
            x,
            y - r * 1.2,
            x - r * 1.1,
            y + r * 0.8,
            x + r * 1.1,
            y + r * 0.8
        ),
        Marker::Line => String::new(),
    }
}

/// One panel of Figure 1.
#[derive(Debug, Clone)]
pub struct Panel {
    pub label: String,
    pub png: Vec<u8>,
    pub width: u32,
    pub height: u32,
}

/// Lays out panels in a grid with `columns` columns, each scaled to `cell` pixels wide.
pub fn panel_grid_svg(
    title: &str,
    panels: &[Panel],
    columns: usize,
    cell: f64,
    caption: &[String],
) -> String {
    let rows = panels.len().div_ceil(columns);
    let gap = 16.0;
    let label_h = 22.0;
    let aspect = panels
        .first()
        .map(|p| p.height as f64 / p.width as f64)
        .unwrap_or(1.0);
    let cell_h = cell * aspect;
    let width = columns as f64 * cell + (columns as f64 + 1.0) * gap;
    let height = 36.0 + rows as f64 * (cell_h + label_h + gap) + 14.0 * caption.len() as f64 + gap;
    let mut svg = format!(
        r##"<svg xmlns="http://www.w3.org/2000/svg" width="{width:.0}" height="{height:.0}" viewBox="0 0 {width:.0} {height:.0}" font-family="Helvetica, Arial, sans-serif" font-size="13">
<rect width="100%" height="100%" fill="#ffffff"/>
<text x="{gap}" y="24" font-size="15" font-weight="bold">{}</text>
"##,
        escape(title)
    );
    for (i, p) in panels.iter().enumerate() {
        let (r, c) = (i / columns, i % columns);
        let x = gap + c as f64 * (cell + gap);
        let y = 36.0 + r as f64 * (cell_h + label_h + gap);
        let _ = writeln!(
            svg,
            r##"<text x="{x:.1}" y="{:.1}">{}</text><image x="{x:.1}" y="{:.1}" width="{cell:.1}" height="{cell_h:.1}" style="image-rendering:pixelated" href="data:image/png;base64,{}"/><rect x="{x:.1}" y="{:.1}" width="{cell:.1}" height="{cell_h:.1}" fill="none" stroke="#bbb"/>"##,
            y + 15.0,
            escape(&p.label),
            y + label_h,
            base64(&p.png),
            y + label_h
        );
    }
    let base = 36.0 + rows as f64 * (cell_h + label_h + gap);
    for (i, line) in caption.iter().enumerate() {
        let _ = writeln!(
            svg,
            r##"<text x="{gap}" y="{:.1}" font-size="11" fill="#444">{}</text>"##,
            base + 14.0 * i as f64,
            escape(line)
        );
    }
    svg.push_str("</svg>\n");
    svg
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn plot_is_well_formed_and_skips_t_zero() {
        let plot = LogTimePlot {
            title: "t".into(),
            y_label: "y".into(),
            series: vec![Series {
                label: "a<b".into(),
                points: vec![(0.0, 1.0), (1.0, 0.2), (100.0, 0.4)],
                marker: Marker::FilledSquare,
                colour: "#000",
                opacity: 1.0,
            }],
            fits: vec![],
            t_max: 10_000.0,
            caption: vec!["c".into()],
        };
        let svg = plot.to_svg();
        assert!(svg.starts_with("<svg") && svg.trim_end().ends_with("</svg>"));
        // Frame + two plotted points (t = 0 skipped) + one legend marker.
        assert_eq!(svg.matches("<rect x=").count(), 4);
        assert!(svg.contains("a&lt;b"));
    }

    #[test]
    fn nice_ceiling_values() {
        assert_eq!(nice_ceiling(0.55), 0.6);
        assert_eq!(nice_ceiling(0.071), 0.08);
        assert_eq!(nice_ceiling(0.0), 1.0);
    }
}
