//! PDF QC plots for `simplex-metrics` and `duplex-metrics`, drawn with [`kuva`].
//!
//! Each command writes one multi-page, US Letter landscape PDF (`<prefix>.simplex_qc.pdf` or
//! `<prefix>.duplex_qc.pdf`) with the same pages the fgbio R/ggplot2 scripts drew, so fgumi needs
//! no R installation to produce them. The plots are drawn from the in-memory metrics, which are
//! the same values written to the metrics TSVs.
//!
//! The pages follow ggplot2's default look (`theme_grey`): a grey panel with white major and
//! minor gridlines, no axis lines, axes padded by 5% of the data range at each end, and the legend
//! outside the panel on the right with its entries in alphabetical order. kuva has no panel
//! background of its own, so [`apply_grey_panel`] adds one to each rendered page.
//!
//! Rendering is deterministic: kuva embeds its own fonts' metrics and writes no timestamps, so a
//! rerun on the same input writes a byte-identical PDF.

use std::collections::BTreeSet;
use std::path::Path;
use std::sync::Arc;

use anyhow::{Context, Result, anyhow, bail};
use itertools::Itertools;
use kuva::backend::pdf::{PageSize, PdfBackend};
use kuva::plot::{
    ColorMap, Heatmap, LegendEntry, LegendPosition, LegendShape, LinePlot, ScatterPlot,
};
use kuva::render::color::Color;
use kuva::render::layout::{Layout, TickFormat};
use kuva::render::plots::Plot;
use kuva::render::render::{Primitive, Scene, render_multiple};
use kuva::render::theme::Theme;

use crate::metrics::duplex::{DuplexFamilySizeMetric, DuplexYieldMetric, FamilySizeMetric};
use crate::metrics::shared::UmiMetric;
use crate::metrics::simplex::{SimplexFamilySizeMetric, SimplexYieldMetric};

/// Fulcrum Genomics blue, as in the fgbio R scripts.
const FG_BLUE: &str = "#2E9DD7";
/// Fulcrum Genomics green, as in the fgbio R scripts.
const FG_GREEN: &str = "#155936";
/// R's `firebrick3`, the third colour of the fgbio R scripts' palette.
const FG_RED: &str = "#CD2626";

/// ggplot2's `theme_grey` panel background (`grey92`).
const PANEL_GREY: (u8, u8, u8) = (0xEB, 0xEB, 0xEB);
/// ggplot2's tick and tick-label colour (`grey20`/`grey30`).
const TICK_GREY: &str = "#4D4D4D";
/// Stand-in gridline colour: kuva draws the gridlines in it so [`apply_grey_panel`] can find them,
/// insert the panel beneath them and repaint them white.
const GRID_MARKER: (u8, u8, u8) = (0xFE, 0xFE, 0xFD);
/// Stand-in axis-line colour: [`apply_grey_panel`] reads the panel's bounds from the axis lines
/// kuva draws in it, then removes them, as `theme_grey` draws no axis lines.
const AXIS_MARKER: (u8, u8, u8) = (0x01, 0x02, 0x03);

/// Width of each plot in kuva pixels; one pixel is one PDF point before scaling to the page.
const PLOT_WIDTH: f64 = 1100.0;
/// Height of each plot in kuva pixels, keeping the page's 11 × 8.5 aspect ratio.
const PLOT_HEIGHT: f64 = 850.0;
/// Page width in inches (US Letter, landscape), as the R scripts' `pdf(width=11, height=8.5)`.
const PAGE_WIDTH_INCHES: f64 = 11.0;
/// Page height in inches (US Letter, landscape).
const PAGE_HEIGHT_INCHES: f64 = 8.5;
/// Line width for every line series.
const LINE_WIDTH: f64 = 2.0;
/// Share of the data range ggplot2 pads a continuous axis with at each end.
const AXIS_EXPANSION: f64 = 0.05;

/// Series labels shared by the simplex and duplex pages.
const CS_LABEL: &str = "By Coord+Strand";
const SS_LABEL: &str = "SS Families";
const DS_LABEL: &str = "DS Families";

/// Most cells along either axis of the AB/BA heatmap. Larger families are left off the grid
/// (and counted in the axis label) so a few huge families cannot shrink every cell to a sliver.
const HEATMAP_MAX_CELLS_PER_AXIS: usize = 250;

/// The most minor gridlines drawn on a `log2` family-size axis. Past this, lines would sit under
/// a pixel apart at the large-size end, and every line is a drawn element: a family of millions
/// of reads would otherwise take seconds and gigabytes to render, or exceed the renderer's
/// element limit and lose the whole PDF.
const MAX_MINOR_GRIDLINES: usize = 1000;

/// How a series is drawn, which also sets the shape of its legend key: a line for lines, a
/// filled box for areas, as ggplot2 draws `geom_line` and `geom_area` keys.
#[derive(Clone, Copy)]
enum Mark {
    Line,
    Area,
}

/// One series on a page: its points, colour, how it is drawn and, when it has one, its label in
/// the legend.
struct Series {
    points: Vec<(f64, f64)>,
    color: &'static str,
    mark: Mark,
    label: Option<&'static str>,
}

/// A line series of `points`, named `label` in the legend.
fn line(points: Vec<(f64, f64)>, color: &'static str, label: &'static str) -> Series {
    Series { points, color, mark: Mark::Line, label: Some(label) }
}

/// A line series of `points` with no legend entry.
fn unlabeled_line(points: Vec<(f64, f64)>, color: &'static str) -> Series {
    Series { points, color, mark: Mark::Line, label: None }
}

/// A filled area from y = 0 up to `points`, named `label` in the legend.
///
/// The fill is opaque, as ggplot2's `geom_area`, so later (smaller) areas sit on top of earlier
/// ones rather than blending with them.
fn area(points: Vec<(f64, f64)>, color: &'static str, label: &'static str) -> Series {
    Series { points, color, mark: Mark::Area, label: Some(label) }
}

impl Series {
    /// The kuva plot for this series.
    fn to_plot(&self) -> Plot {
        let plot = LinePlot::new()
            .with_data(self.points.clone())
            .with_color(self.color)
            .with_stroke_width(LINE_WIDTH);
        Plot::Line(match self.mark {
            Mark::Line => plot,
            Mark::Area => plot.with_fill().with_fill_opacity(1.0),
        })
    }
}

/// How an axis maps data to the page.
#[derive(Clone, Copy, PartialEq, Debug)]
enum Scale {
    Linear,
    /// The axis is drawn in `log2` of the data, as ggplot2's `scale_x_continuous(trans="log2")`;
    /// callers pass values already in `log2`.
    Log2,
}

/// Whether `[lo, hi]` is a single value to within rounding: `scales::zero_range`, which compares
/// the span with the values' size (`1000 * .Machine$double.eps`).
fn is_zero_range(lo: f64, hi: f64) -> bool {
    let size = lo.abs().max(hi.abs());
    size == 0.0 || (hi - lo).abs() / size < 1000.0 * f64::EPSILON
}

/// The axis range ggplot2 draws for data spanning `[lo, hi]`: padded by [`AXIS_EXPANSION`] of the
/// span at each end, or by 0.5 either side when the span is zero (a single value, to within
/// rounding; see [`is_zero_range`]).
fn expanded_range(lo: f64, hi: f64) -> (f64, f64) {
    if is_zero_range(lo, hi) {
        let mid = lo + (hi - lo) / 2.0;
        return (mid - 0.5, mid + 0.5);
    }
    let pad = (hi - lo) * AXIS_EXPANSION;
    (lo - pad, hi + pad)
}

/// The smallest and largest of `values`, or `None` when there are none.
fn data_range<I: IntoIterator<Item = f64>>(values: I) -> Option<(f64, f64)> {
    values.into_iter().minmax().into_option()
}

/// The major breaks ggplot2 puts on a linear axis spanning `[dmin, dmax]`: R's
/// `labeling::extended(dmin, dmax, m = 5)` (Talbot, Lin and Hanrahan's algorithm), which
/// `scales::extended_breaks` calls with its defaults `Q = (1, 5, 2, 2.5, 4, 3)` and
/// `w = (0.25, 0.2, 0.5, 0.05)`.
#[expect(
    clippy::many_single_char_names,
    reason = "the names (j, q, k, z, …) are the published algorithm's and R's, to keep the port checkable"
)]
fn extended_breaks(dmin: f64, dmax: f64) -> Vec<f64> {
    const Q: [f64; 6] = [1.0, 5.0, 2.0, 2.5, 4.0, 3.0];
    const W: [f64; 4] = [0.25, 0.2, 0.5, 0.05];
    const M: f64 = 5.0;
    if !(dmin.is_finite() && dmax.is_finite()) || is_zero_range(dmin, dmax) {
        return vec![dmin];
    }
    let n = Q.len() as f64;
    let eps = f64::EPSILON * 100.0;
    let simplicity_max = |i: usize, j: f64| 1.0 - i as f64 / (n - 1.0) - j + 1.0;
    let density_max = |k: f64| if k >= M { 2.0 - (k - 1.0) / (M - 1.0) } else { 1.0 };
    let range = dmax - dmin;
    let coverage_max = |span: f64| {
        if span > range {
            let half = (span - range) / 2.0;
            1.0 - 0.5 * (2.0 * half * half) / ((0.1 * range) * (0.1 * range))
        } else {
            1.0
        }
    };

    let mut best: Option<(f64, f64, f64)> = None; // (lmin, lmax, lstep)
    let mut best_score = -2.0;
    let mut j = 1.0_f64;
    'outer: loop {
        for (i, &q) in Q.iter().enumerate() {
            let sm = simplicity_max(i, j);
            if W[0] * sm + W[1] + W[2] + W[3] < best_score {
                break 'outer;
            }
            let mut k = 2.0_f64;
            loop {
                let dm = density_max(k);
                if W[0] * sm + W[1] + W[2] * dm + W[3] < best_score {
                    break;
                }
                let delta = range / (k + 1.0) / j / q;
                let mut z = delta.log10().ceil();
                loop {
                    let step = j * q * 10f64.powf(z);
                    let cm = coverage_max(step * (k - 1.0));
                    if W[0] * sm + W[1] * cm + W[2] * dm + W[3] < best_score {
                        break;
                    }
                    let min_start = (dmax / step).floor() * j - (k - 1.0) * j;
                    let max_start = (dmin / step).ceil() * j;
                    // Count candidate starts with an integer: past 2^53, `start += 1.0` would not
                    // change `start` and the loop would never end.
                    let candidates = (max_start - min_start).max(-1.0) as i64;
                    for offset in 0..=candidates {
                        let start = min_start + offset as f64;
                        let lmin = start * (step / j);
                        let lmax = lmin + step * (k - 1.0);
                        let rem = lmin.rem_euclid(step);
                        let v = if (rem < eps || step - rem < eps) && lmin <= 0.0 && lmax >= 0.0 {
                            1.0
                        } else {
                            0.0
                        };
                        let simplicity = 1.0 - i as f64 / (n - 1.0) - j + v;
                        let coverage = 1.0
                            - 0.5 * ((dmax - lmax).powi(2) + (dmin - lmin).powi(2))
                                / ((0.1 * range) * (0.1 * range));
                        let r = (k - 1.0) / (lmax - lmin);
                        let rt = (M - 1.0) / (lmax.max(dmax) - dmin.min(lmin));
                        let density = 2.0 - (r / rt).max(rt / r);
                        let score =
                            W[0] * simplicity + W[1] * coverage + W[2] * density + W[3] * 1.0;
                        if score > best_score {
                            best_score = score;
                            best = Some((lmin, lmax, step));
                        }
                    }
                    z += 1.0;
                }
                k += 1.0;
            }
        }
        j += 1.0;
    }
    let Some((lmin, lmax, lstep)) = best else { return vec![dmin, dmax] };
    let count = ((lmax - lmin) / lstep).round() as usize;
    (0..=count).map(|i| lmin + i as f64 * lstep).collect()
}

/// The major breaks ggplot2 puts on a `log2` axis spanning `[lo, hi]` (in `log2` units): R's
/// `scales::log_breaks(base = 2, n = 5)`, as `log2` exponents. It steps by whole powers of two,
/// as widely as still leaves at least three breaks inside the range.
fn log2_breaks(lo: f64, hi: f64) -> Vec<f64> {
    const N: f64 = 5.0;
    let (min, max) = (lo.floor(), hi.ceil());
    if max <= min {
        return vec![min];
    }
    let breaks_by = |by: f64| -> Vec<f64> {
        let count = ((max - min) / by).floor() as usize;
        (0..=count).map(|i| min + i as f64 * by).collect()
    };
    let mut by = ((max - min) / N).floor() + 1.0;
    loop {
        let breaks = breaks_by(by);
        let inside = breaks.iter().filter(|&&b| b >= lo && b <= hi).count() as f64;
        if inside >= N - 2.0 || by <= 1.0 {
            return breaks;
        }
        by -= 1.0;
    }
}

/// ggplot2's default minor breaks for `breaks`: midway between each pair of major breaks, with
/// one more major break assumed past each end, kept only inside `range`.
fn midpoint_minor_breaks(breaks: &[f64], range: (f64, f64)) -> Vec<f64> {
    let [first, second, ..] = breaks else { return Vec::new() };
    let step = second - first;
    let mut minor: Vec<f64> = breaks.iter().map(|b| b - step / 2.0).collect();
    minor.push(breaks[breaks.len() - 1] + step / 2.0);
    minor.retain(|m| *m >= range.0 && *m <= range.1);
    minor
}

/// Formats `values` as R's `format()` does for axis labels: all with the same number of decimals
/// (the fewest that show every value exactly, to 7 significant digits), or in scientific notation
/// with a shared mantissa precision when that is narrower (R's default `scipen = 0`).
fn format_like_r(values: &[f64]) -> Vec<String> {
    let exact_at = |v: f64, decimals: usize| {
        let scale = 10f64.powi(decimals as i32);
        ((v * scale).round() / scale - v).abs() <= 1e-9 * v.abs().max(1.0)
    };
    let decimals = (0..=15).find(|&d| values.iter().all(|&v| exact_at(v, d))).unwrap_or(15);
    let fixed: Vec<String> = values
        .iter()
        .map(|v| {
            let text = format!("{v:.decimals$}");
            if text.starts_with('-') && text[1..].chars().all(|c| c == '0' || c == '.') {
                text[1..].to_string()
            } else {
                text
            }
        })
        .collect();

    let exponent = |v: f64| if v == 0.0 { 0 } else { v.abs().log10().floor() as i32 };
    let mantissa = |v: f64| if v == 0.0 { 0.0 } else { v / 10f64.powi(exponent(v)) };
    let digits = (0..=6).find(|&d| values.iter().all(|&v| exact_at(mantissa(v), d))).unwrap_or(6);
    let scientific: Vec<String> = values
        .iter()
        .map(|&v| {
            let e = exponent(v);
            let sign = if e < 0 { '-' } else { '+' };
            format!("{:.digits$}e{sign}{:02}", mantissa(v), e.abs())
        })
        .collect();

    let width = |labels: &[String]| labels.iter().map(String::len).max().unwrap_or(0);
    if width(&fixed) <= width(&scientific) { fixed } else { scientific }
}

/// One axis of a page: its range, major breaks and labels, and minor gridline positions, in the
/// axis's own units (`log2` of the data for [`Scale::Log2`]).
///
/// kuva only places ticks on whole multiples of a step, so values are handed to kuva less
/// `offset`, which moves the first major break onto such a multiple; the tick labels add it back.
struct Axis {
    scale: Scale,
    range: (f64, f64),
    step: f64,
    offset: f64,
    labels: Vec<(f64, String)>,
    minor: Vec<f64>,
}

impl Axis {
    /// The axis ggplot2 would draw for data spanning `[lo, hi]` on `scale`: padded as ggplot2 pads
    /// it, broken by [`extended_breaks`] or [`log2_breaks`], labelled as R labels it, with minor
    /// gridlines at `minor` when given or midway between the major breaks otherwise.
    fn new(scale: Scale, (lo, hi): (f64, f64), minor: Option<Vec<f64>>) -> Self {
        Self::over(scale, expanded_range(lo, hi), minor)
    }

    /// The axis over exactly `range` (already padded), broken, labelled and gridded as in
    /// [`Axis::new`].
    fn over(scale: Scale, range: (f64, f64), minor: Option<Vec<f64>>) -> Self {
        let breaks = match scale {
            Scale::Linear => extended_breaks(range.0, range.1),
            Scale::Log2 => log2_breaks(range.0, range.1),
        };
        let step = match breaks.as_slice() {
            [first, second, ..] => second - first,
            _ => 1.0,
        };
        let first = breaks.first().copied().unwrap_or(0.0);
        let mut offset = first.rem_euclid(step);
        if offset < step * 1e-9 || step - offset < step * 1e-9 {
            offset = 0.0;
        }
        let shown: Vec<f64> = breaks
            .iter()
            .copied()
            .filter(|b| *b >= range.0 - step * 1e-9 && *b <= range.1 + step * 1e-9)
            .collect();
        let label_values: Vec<f64> = match scale {
            Scale::Linear => shown.clone(),
            Scale::Log2 => shown.iter().map(|b| 2f64.powf(*b)).collect(),
        };
        let labels = shown.into_iter().zip(format_like_r(&label_values)).collect();
        let minor = minor
            .map(|mut m| {
                m.retain(|v| *v >= range.0 && *v <= range.1);
                m
            })
            .unwrap_or_else(|| midpoint_minor_breaks(&breaks, range));
        Self { scale, range, step, offset, labels, minor }
    }

    /// This axis, widened if need be to take in `[lo, hi]`, with its breaks and default minor
    /// gridlines worked out again over the wider range.
    fn covering(self, (lo, hi): (f64, f64)) -> Self {
        if self.range.0 <= lo && self.range.1 >= hi {
            return self;
        }
        Self::over(self.scale, (self.range.0.min(lo), self.range.1.max(hi)), None)
    }

    /// `value` (in axis units) as handed to kuva.
    fn to_kuva(&self, value: f64) -> f64 {
        value - self.offset
    }

    /// The axis range as handed to kuva.
    fn kuva_range(&self) -> (f64, f64) {
        (self.to_kuva(self.range.0), self.to_kuva(self.range.1))
    }

    /// The minor gridline positions as handed to kuva.
    fn kuva_minor(&self) -> Vec<f64> {
        self.minor.iter().map(|m| self.to_kuva(*m)).collect()
    }

    /// kuva's tick format for this axis: each tick kuva draws is one of the major breaks, labelled
    /// as [`format_like_r`] labelled it.
    fn tick_format(&self) -> TickFormat {
        let (offset, step, labels) = (self.offset, self.step, self.labels.clone());
        TickFormat::Custom(Arc::new(move |tick: f64| {
            let value = tick + offset;
            labels
                .iter()
                .find(|(b, _)| (b - value).abs() <= step * 1e-6)
                .map_or_else(String::new, |(_, label)| label.clone())
        }))
    }
}

/// The kuva theme for a page: white surround, ggplot2 tick and text colours, an unboxed legend,
/// and the gridline and axis-line marker colours [`apply_grey_panel`] looks for.
fn ggplot_theme() -> Theme {
    let marker = |(r, g, b): (u8, u8, u8)| format!("#{r:02X}{g:02X}{b:02X}");
    Theme {
        grid_color: marker(GRID_MARKER),
        axis_color: marker(AXIS_MARKER),
        tick_color: TICK_GREY.to_string(),
        legend_border: "none".to_string(),
        ..Theme::light()
    }
}

/// Whether `color` is the packed RGB colour `rgb`.
fn is_rgb(color: &Color, (r, g, b): (u8, u8, u8)) -> bool {
    matches!(color, Color::Rgb(cr, cg, cb) if (*cr, *cg, *cb) == (r, g, b))
}

/// Gives a rendered page ggplot2's grey panel: inserts a [`PANEL_GREY`] rectangle over the
/// plotting area beneath the gridlines, adds white minor gridlines at `x_minor` and `y_minor`
/// (in kuva's units over `x_range` and `y_range`), repaints the major gridlines white and removes
/// the axis lines.
///
/// The plotting area is read from the axis lines, which kuva draws along its bottom and left
/// edges in [`AXIS_MARKER`]; a scene without them is left as it is.
fn apply_grey_panel(
    scene: &mut Scene,
    (x_range, x_minor): ((f64, f64), &[f64]),
    (y_range, y_minor): ((f64, f64), &[f64]),
) {
    let mut bottom_edge = None;
    let mut left_edge = None;
    let mut major_width = None;
    for element in &scene.elements {
        if let Primitive::Line { x1, y1, x2, y2, stroke, stroke_width, .. } = element {
            if is_rgb(stroke, AXIS_MARKER) {
                if (y1 - y2).abs() < f64::EPSILON {
                    bottom_edge.get_or_insert((x1.min(*x2), x1.max(*x2)));
                } else if (x1 - x2).abs() < f64::EPSILON {
                    left_edge.get_or_insert((y1.min(*y2), y1.max(*y2)));
                }
            } else if is_rgb(stroke, GRID_MARKER) {
                major_width.get_or_insert(*stroke_width);
            }
        }
    }
    let (Some((left, right)), Some((top, bottom))) = (bottom_edge, left_edge) else {
        return;
    };

    let first_chrome = scene
        .elements
        .iter()
        .position(|element| {
            matches!(element, Primitive::Line { stroke, .. }
                if is_rgb(stroke, GRID_MARKER) || is_rgb(stroke, AXIS_MARKER))
        })
        .unwrap_or(scene.elements.len());
    scene.elements.retain(
        |element| !matches!(element, Primitive::Line { stroke, .. } if is_rgb(stroke, AXIS_MARKER)),
    );
    for element in &mut scene.elements {
        if let Primitive::Line { stroke, .. } = element
            && is_rgb(stroke, GRID_MARKER)
        {
            *stroke = Color::Rgb(0xFF, 0xFF, 0xFF);
        }
    }

    let (r, g, b) = PANEL_GREY;
    let mut background = vec![Primitive::Rect {
        x: left,
        y: top,
        width: right - left,
        height: bottom - top,
        fill: Color::Rgb(r, g, b),
        stroke: None,
        stroke_width: None,
        opacity: None,
    }];
    let minor_width = major_width.unwrap_or(1.0) / 2.0;
    let white_line = |x1, y1, x2, y2| Primitive::Line {
        x1,
        y1,
        x2,
        y2,
        stroke: Color::Rgb(0xFF, 0xFF, 0xFF),
        stroke_width: minor_width,
        stroke_dasharray: None,
    };
    let to_px =
        |v: f64, (lo, hi): (f64, f64), (a, b): (f64, f64)| a + (v - lo) / (hi - lo) * (b - a);
    for &x in x_minor {
        let px = to_px(x, x_range, (left, right));
        background.push(white_line(px, top, px, bottom));
    }
    for &y in y_minor {
        let py = to_px(y, y_range, (bottom, top));
        background.push(white_line(left, py, right, py));
    }
    let at = first_chrome.min(scene.elements.len());
    scene.elements.splice(at..at, background);
}

/// The text around a page's plots.
struct Frame<'a> {
    title: &'a str,
    x_label: &'a str,
    y_label: &'a str,
}

/// One page of a QC PDF: the plots to draw, the layout around them, and the axes the grey panel
/// is drawn against.
struct Page {
    plots: Vec<Plot>,
    layout: Layout,
    x_axis: Axis,
    y_axis: Axis,
}

impl Page {
    /// A page of `plots` (already in kuva's units for `x_axis` and `y_axis`) with `frame`'s text,
    /// [`ggplot_theme`], the axes' ranges and breaks, and the legend `entries` outside the panel
    /// on the right.
    fn new(
        plots: Vec<Plot>,
        frame: &Frame<'_>,
        x_axis: Axis,
        y_axis: Axis,
        entries: Vec<LegendEntry>,
    ) -> Self {
        let (x_lo, x_hi) = x_axis.kuva_range();
        let (y_lo, y_hi) = y_axis.kuva_range();
        let mut layout = Layout::auto_from_plots(&plots)
            .with_width(PLOT_WIDTH)
            .with_height(PLOT_HEIGHT)
            .with_title(frame.title)
            .with_x_label(frame.x_label)
            .with_y_label(frame.y_label)
            .with_theme(ggplot_theme())
            .with_x_axis_min(x_lo)
            .with_x_axis_max(x_hi)
            .with_y_axis_min(y_lo)
            .with_y_axis_max(y_hi)
            .with_x_tick_step(x_axis.step)
            .with_y_tick_step(y_axis.step)
            .with_x_tick_format(x_axis.tick_format())
            .with_y_tick_format(y_axis.tick_format());
        if !entries.is_empty() {
            layout = layout
                .with_legend_entries(entries)
                .with_legend_position(LegendPosition::OutsideRightMiddle);
        }
        Self { plots, layout, x_axis, y_axis }
    }

    /// Renders the page to a kuva scene with ggplot2's grey panel.
    fn into_scene(self) -> Scene {
        let x = (self.x_axis.kuva_range(), self.x_axis.kuva_minor());
        let y = (self.y_axis.kuva_range(), self.y_axis.kuva_minor());
        let mut scene = render_multiple(self.plots, self.layout);
        apply_grey_panel(&mut scene, (x.0, &x.1), (y.0, &y.1));
        scene
    }
}

/// The legend for `series`: one entry per labelled series in alphabetical order, as ggplot2 orders
/// a discrete scale, keyed with a line or a filled box to match how the series is drawn.
fn legend_entries(series: &[Series]) -> Vec<LegendEntry> {
    let mut entries: Vec<LegendEntry> = series
        .iter()
        .filter_map(|s| {
            s.label.map(|label| LegendEntry {
                label: label.to_string(),
                color: s.color.to_string(),
                shape: match s.mark {
                    Mark::Line => LegendShape::Line,
                    Mark::Area => LegendShape::Rect,
                },
                dasharray: None,
            })
        })
        .collect();
    entries.sort_by(|a, b| a.label.cmp(&b.label));
    entries
}

/// A page drawing `series` with `frame`'s text, or `None` when no series has a point.
///
/// On a [`Scale::Log2`] x-axis the x values are drawn in `log2` (non-positive values are
/// dropped) with minor gridlines at the R scripts' `minor_breaks = seq(0, max(family_size),
/// by = 2)`, thinned to at most about [`MAX_MINOR_GRIDLINES`] (see [`thin_breaks`]). The y-axis spans the data, widened to take in y = 0 for areas (drawn from zero) and
/// `y_floor_to_ceiling` when given (as the R scripts' `ylim(0, 1)`, though the axis still grows
/// to keep larger values on the page).
fn series_page(
    series: Vec<Series>,
    frame: &Frame<'_>,
    x_scale: Scale,
    y_floor_to_ceiling: Option<(f64, f64)>,
) -> Option<Page> {
    let series: Vec<Series> = series
        .into_iter()
        .map(|s| Series {
            points: s
                .points
                .into_iter()
                .filter(|(x, y)| x.is_finite() && y.is_finite())
                .filter(|(x, _)| x_scale == Scale::Linear || *x > 0.0)
                .map(|(x, y)| if x_scale == Scale::Log2 { (x.log2(), y) } else { (x, y) })
                .collect(),
            ..s
        })
        .collect();
    let x_data = data_range(series.iter().flat_map(|s| s.points.iter().map(|p| p.0)))?;
    let (mut y_lo, mut y_hi) =
        data_range(series.iter().flat_map(|s| s.points.iter().map(|p| p.1)))?;
    if series.iter().any(|s| matches!(s.mark, Mark::Area)) {
        y_lo = y_lo.min(0.0);
        y_hi = y_hi.max(0.0);
    }
    if let Some((floor, ceiling)) = y_floor_to_ceiling {
        y_lo = y_lo.min(floor);
        y_hi = y_hi.max(ceiling);
    }

    let x_minor = (x_scale == Scale::Log2).then(|| {
        let largest = 2f64.powf(x_data.1).round() as usize;
        let min_gap = (x_data.1 - x_data.0).max(1.0) / MAX_MINOR_GRIDLINES as f64;
        thin_breaks((2..=largest).step_by(2).map(|size| (size as f64).log2()), min_gap)
    });
    let x_axis = Axis::new(x_scale, x_data, x_minor);
    let y_axis = Axis::new(Scale::Linear, (y_lo, y_hi), None);
    let entries = legend_entries(&series);
    let plots: Vec<Plot> = series
        .into_iter()
        .map(|s| Series {
            points: s.points.iter().map(|&(x, y)| (x_axis.to_kuva(x), y_axis.to_kuva(y))).collect(),
            ..s
        })
        .map(|s| s.to_plot())
        .collect();
    Some(Page::new(plots, frame, x_axis, y_axis, entries))
}

/// The `breaks`, in increasing order, less any that fall within `min_gap` of the last one kept.
/// The lowest break is always kept, so the sparse small sizes on a `log2` axis all survive.
fn thin_breaks<I: IntoIterator<Item = f64>>(breaks: I, min_gap: f64) -> Vec<f64> {
    let mut kept: Vec<f64> = Vec::new();
    for b in breaks {
        if kept.last().is_none_or(|&last| b - last >= min_gap) {
            kept.push(b);
        }
    }
    kept
}

/// A page of family-size series on a `log2` x-axis, as the R scripts' `trans="log2"` axes.
fn family_size_page(series: Vec<Series>, title: &str, y_label: &str) -> Option<Page> {
    let frame = Frame { title, x_label: "Family Size (log2 scaled)", y_label };
    series_page(series, &frame, Scale::Log2, None)
}

/// A page of series by input read pairs on linear axes.
fn read_pairs_page(series: Vec<Series>, title: &str, y_label: &str) -> Option<Page> {
    let frame = Frame { title, x_label: "Read Pairs", y_label };
    series_page(series, &frame, Scale::Linear, None)
}

/// A page of a fraction by input read pairs, whose y-axis covers at least `[0, 1]`.
fn fraction_page(series: Vec<Series>, title: &str, y_label: &str) -> Option<Page> {
    let frame = Frame { title, x_label: "Read Pairs", y_label };
    series_page(series, &frame, Scale::Linear, Some((0.0, 1.0)))
}

/// The UMI representation page: a point per UMI without a no-call, raw observations against
/// the number of families that observed it.
fn umi_page(umis: &[UmiMetric], sample: &str) -> Option<Page> {
    // UMIs with the same counts draw the same opaque point, so each point is drawn once: a
    // sample with millions of distinct UMIs would otherwise exceed the renderer's element limit
    // and lose the whole PDF.
    let points: Vec<(f64, f64)> = umis
        .iter()
        .filter(|umi| !umi.umi.contains('N'))
        .map(|umi| (umi.raw_observations, umi.unique_observations))
        .collect::<BTreeSet<_>>()
        .into_iter()
        .map(|(raw, unique)| (raw as f64, unique as f64))
        .collect();
    let x_axis = Axis::new(Scale::Linear, data_range(points.iter().map(|p| p.0))?, None);
    let y_axis = Axis::new(Scale::Linear, data_range(points.iter().map(|p| p.1))?, None);
    let points: Vec<(f64, f64)> =
        points.iter().map(|&(x, y)| (x_axis.to_kuva(x), y_axis.to_kuva(y))).collect();
    let plots = vec![Plot::Scatter(
        ScatterPlot::new().with_data(points).with_color(FG_GREEN).with_size(3.0),
    )];
    let frame = Frame {
        title: &format!("UMI Representation in {sample}"),
        x_label: "Observations of UMI in Raw Reads",
        y_label: "Unique Observations (Tag Families w/UMI)",
    };
    Some(Page::new(plots, &frame, x_axis, y_axis, Vec::new()))
}

/// Logs the outcome of writing a QC PDF to `path`. Plots are a convenience on top of the
/// metrics files, so a failure to draw them is reported but does not fail the command.
///
/// On failure any file at `path` is removed, so neither a partly written PDF nor one left by an
/// earlier run sits beside the new metrics files as if it plotted them.
pub(crate) fn log_qc_pdf_result(result: Result<()>, path: &Path) {
    match result {
        Ok(()) => log::info!("Generated PDF plots: {}", path.display()),
        Err(e) => {
            log::warn!("Failed to generate PDF plots: {e:#}. Continuing without plots.");
            match std::fs::remove_file(path) {
                Ok(()) => log::warn!("Removed the stale or partial {}", path.display()),
                Err(err) if err.kind() == std::io::ErrorKind::NotFound => {}
                Err(err) => log::warn!("Could not remove {}: {err}", path.display()),
            }
        }
    }
}

/// `description` made safe to print in a page title: kuva reads `$…$` as math and `\$` as an
/// escape, so every `$` is escaped to print as typed, and control characters, which the
/// renderer rejects, become spaces.
fn title_text(description: &str) -> String {
    description
        .chars()
        .map(|c| if c.is_control() { ' ' } else { c })
        .collect::<String>()
        .replace('$', "\\$")
}

/// Writes `pages` to `path` as one PDF, a US Letter landscape page each.
///
/// # Errors
///
/// Returns an error if there are no pages (no metrics to plot), rendering fails, or the file
/// cannot be written.
fn write_pages(pages: Vec<Page>, path: &Path) -> Result<()> {
    if pages.is_empty() {
        bail!("no metrics to plot");
    }
    let scenes: Vec<Scene> = pages.into_iter().map(Page::into_scene).collect();
    let pdf = PdfBackend::new()
        .with_page_size(PageSize::inches(PAGE_WIDTH_INCHES, PAGE_HEIGHT_INCHES))
        .render_scenes(&scenes)
        .map_err(|e| anyhow!("failed to render PDF: {e}"))?;
    std::fs::write(path, pdf).with_context(|| format!("failed to write {}", path.display()))
}

/// The plot points of a family-size table, one per row at x = the family size, less every
/// point inside a run of equal y values (see [`without_flat_interiors`]). The collectors emit a
/// row for every size up to the largest family, most of them zero past the first few, so one
/// family of two million reads would otherwise put two million points in each series.
fn family_size_points<M>(
    rows: &[M],
    size: impl Fn(&M) -> usize,
    value: impl Fn(&M) -> f64,
) -> Vec<(f64, f64)> {
    without_flat_interiors(rows.iter().map(|m| (size(m) as f64, value(m))))
}

/// `points`, in x order, less every point that has an equal-y neighbour on both sides. A line
/// through the two ends of such a run draws the same picture as one through every point of it,
/// so this keeps the edges of each run of zero counts and every point where a curve changes.
/// The first and last points are always kept, so the x range is unchanged.
fn without_flat_interiors<I: IntoIterator<Item = (f64, f64)>>(points: I) -> Vec<(f64, f64)> {
    let mut points = points.into_iter().peekable();
    let mut kept = Vec::new();
    let mut previous: Option<f64> = None;
    while let Some(point) = points.next() {
        let same = |y: f64| y.total_cmp(&point.1).is_eq();
        let interior = previous.is_some_and(same) && points.peek().is_some_and(|next| same(next.1));
        if !interior {
            kept.push(point);
        }
        previous = Some(point.1);
    }
    kept
}

/// Writes the simplex QC plots for the sample named by `description` to `path`.
///
/// The pages follow the fgbio `CollectSimplexSeqMetrics` R script: family size distributions,
/// their cumulative form, simplex yield, mean SS family size and singleton fraction by input read
/// pairs, UMI representation, and how reads are spread across family sizes. A page with no data
/// is left out.
///
/// # Errors
///
/// Returns an error if there is nothing to plot, rendering fails, or the file cannot be written.
pub(crate) fn write_simplex_qc_pdf(
    family_sizes: &[SimplexFamilySizeMetric],
    yields: &[SimplexYieldMetric],
    umis: &[UmiMetric],
    description: &str,
    path: &Path,
) -> Result<()> {
    let sample = &title_text(description);
    let by_size = |value: fn(&SimplexFamilySizeMetric) -> f64| -> Vec<(f64, f64)> {
        family_size_points(family_sizes, |m| m.family_size, value)
    };
    let by_read_pairs = |value: fn(&SimplexYieldMetric) -> f64| -> Vec<(f64, f64)> {
        yields.iter().map(|m| (m.read_pairs as f64, value(m))).collect()
    };

    let pages = vec![
        family_size_page(
            vec![
                line(by_size(|m| m.ss_count as f64), FG_BLUE, SS_LABEL),
                line(by_size(|m| m.cs_count as f64), FG_GREEN, CS_LABEL),
            ],
            &format!("Family Size Distributions for {sample}"),
            "Count of Families",
        ),
        family_size_page(
            vec![
                line(by_size(|m| m.ss_fraction_gt_or_eq_size), FG_BLUE, SS_LABEL),
                line(by_size(|m| m.cs_fraction_gt_or_eq_size), FG_GREEN, CS_LABEL),
            ],
            &format!("Cumulative Family Size Distributions for {sample}"),
            "Fraction of Families at >= Family Size",
        ),
        read_pairs_page(
            vec![
                area(by_read_pairs(|m| m.ss_families as f64), FG_BLUE, SS_LABEL),
                area(
                    by_read_pairs(|m| m.ss_consensus_families as f64),
                    FG_GREEN,
                    "Consensus-Eligible",
                ),
            ],
            &format!("Simplex Yield by Input Read Pairs for {sample}"),
            "Count of SS Families",
        ),
        read_pairs_page(
            vec![unlabeled_line(by_read_pairs(|m| m.mean_ss_family_size), FG_BLUE)],
            &format!("Mean SS Family Size by Input Read Pairs for {sample}"),
            "Mean SS Family Size",
        ),
        fraction_page(
            vec![unlabeled_line(by_read_pairs(|m| m.ss_singleton_fraction), FG_RED)],
            &format!("Singleton Fraction by Input Read Pairs for {sample}"),
            "Singleton Fraction",
        ),
        umi_page(umis, sample),
        family_size_page(
            vec![
                line(by_size(|m| (m.cs_count * m.family_size) as f64), FG_BLUE, CS_LABEL),
                line(by_size(|m| (m.ss_count * m.family_size) as f64), FG_GREEN, SS_LABEL),
            ],
            &format!("Read Distribution Among Families for {sample}"),
            "Reads Allocated to Families of Size N",
        ),
    ];
    write_pages(pages.into_iter().flatten().collect(), path)
}

/// Writes the duplex QC plots for the sample named by `description` to `path`.
///
/// The pages follow the fgbio `CollectDuplexSeqMetrics` R script: CS/SS/DS family size
/// distributions and their cumulative form, the AB/BA duplex family size heatmap (all families,
/// then only those with reads on both strands), duplex yield and the actual-to-ideal duplex
/// ratio by input read pairs, UMI representation, and how reads are spread across family sizes.
/// A page with no data is left out.
///
/// # Errors
///
/// Returns an error if there is nothing to plot, rendering fails, or the file cannot be written.
pub(crate) fn write_duplex_qc_pdf(
    family_sizes: &[FamilySizeMetric],
    duplex_family_sizes: &[DuplexFamilySizeMetric],
    yields: &[DuplexYieldMetric],
    umis: &[UmiMetric],
    description: &str,
    path: &Path,
) -> Result<()> {
    let sample = &title_text(description);
    let by_size = |value: fn(&FamilySizeMetric) -> f64| -> Vec<(f64, f64)> {
        family_size_points(family_sizes, |m| m.family_size, value)
    };
    let by_read_pairs = |value: fn(&DuplexYieldMetric) -> f64| -> Vec<(f64, f64)> {
        yields.iter().map(|m| (m.read_pairs as f64, value(m))).collect()
    };
    let with_both_strands: Vec<DuplexFamilySizeMetric> =
        duplex_family_sizes.iter().filter(|m| m.ba_size > 0).cloned().collect();

    // Colours follow the R script's `scale_*_manual(values=fgcolors)`, which assigns blue, green
    // and red to the labels in alphabetical order.
    let pages = vec![
        family_size_page(
            vec![
                line(by_size(|m| m.ds_count as f64), FG_GREEN, DS_LABEL),
                line(by_size(|m| m.ss_count as f64), FG_RED, SS_LABEL),
                line(by_size(|m| m.cs_count as f64), FG_BLUE, CS_LABEL),
            ],
            &format!("Family Size Distributions for {sample}"),
            "Count of Families",
        ),
        family_size_page(
            vec![
                line(by_size(|m| m.cs_fraction_gt_or_eq_size), FG_BLUE, CS_LABEL),
                line(by_size(|m| m.ss_fraction_gt_or_eq_size), FG_RED, SS_LABEL),
                line(by_size(|m| m.ds_fraction_gt_or_eq_size), FG_GREEN, DS_LABEL),
            ],
            &format!("Cumulative Family Size Distributions for {sample}"),
            "Fraction of Families at >= Family Size",
        ),
        duplex_family_size_page(
            duplex_family_sizes,
            duplex_family_sizes,
            &format!("Duplex Tag Family Size Distribution for {sample}"),
        ),
        duplex_family_size_page(
            &with_both_strands,
            duplex_family_sizes,
            &format!(
                "Duplex Tag Family Size Distribution for {sample} ; Only Families with AB>0 & BA>0"
            ),
        ),
        read_pairs_page(
            vec![
                area(by_read_pairs(|m| m.ds_families as f64), FG_BLUE, DS_LABEL),
                area(
                    by_read_pairs(|m| m.ds_families as f64 * m.ds_fraction_duplexes_ideal),
                    FG_RED,
                    "Duplexes - Ideal",
                ),
                area(by_read_pairs(|m| m.ds_duplexes as f64), FG_GREEN, "Duplexes - Actual"),
            ],
            &format!("Duplex Yield by Input Read Pairs for {sample}"),
            "Count of Double-Strand Families and Duplexes",
        ),
        fraction_page(
            vec![line(
                by_read_pairs(|m| m.ds_fraction_duplexes / m.ds_fraction_duplexes_ideal),
                FG_BLUE,
                "Actual / Ideal Duplexes",
            )],
            &format!("Ratio of Actual vs. Ideal Duplex Yield by Input Read Pairs for {sample}"),
            "Ratio of Actual vs. Ideal Duplexes",
        ),
        umi_page(umis, sample),
        family_size_page(
            vec![
                line(by_size(|m| (m.cs_count * m.family_size) as f64), FG_BLUE, CS_LABEL),
                line(by_size(|m| (m.ss_count * m.family_size) as f64), FG_RED, SS_LABEL),
                line(by_size(|m| (m.ds_count * m.family_size) as f64), FG_GREEN, DS_LABEL),
            ],
            &format!("Read Distribution Among Families for {sample}"),
            "Reads Allocated to Families of Size N",
        ),
    ];
    write_pages(pages.into_iter().flatten().collect(), path)
}

/// The CIE L*a*b* coordinates (D65 white) of the `#RRGGBB` colour `hex`.
#[expect(
    clippy::many_single_char_names,
    reason = "r, g, b, x, y, z are the standard names in the sRGB and CIE formulas"
)]
fn hex_to_lab(hex: &str) -> [f64; 3] {
    let channel = |i: usize| {
        let c = f64::from(u8::from_str_radix(&hex[1 + 2 * i..3 + 2 * i], 16).unwrap_or(0)) / 255.0;
        if c <= 0.04045 { c / 12.92 } else { ((c + 0.055) / 1.055).powf(2.4) }
    };
    let (r, g, b) = (channel(0), channel(1), channel(2));
    let x = (0.412_456_4 * r + 0.357_576_1 * g + 0.180_437_5 * b) / 0.950_47;
    let y = 0.212_672_9 * r + 0.715_152_2 * g + 0.072_175 * b;
    let z = (0.019_333_9 * r + 0.119_192 * g + 0.950_304_1 * b) / 1.088_83;
    let f =
        |t: f64| if t > 216.0 / 24389.0 { t.cbrt() } else { (24389.0 / 27.0 * t + 16.0) / 116.0 };
    let (fx, fy, fz) = (f(x), f(y), f(z));
    [116.0 * fy - 16.0, 500.0 * (fx - fy), 200.0 * (fy - fz)]
}

/// The `#RRGGBB` colour of the CIE L*a*b* coordinates `lab` (D65 white), clamped to sRGB.
#[expect(
    clippy::many_single_char_names,
    reason = "l, a, b, x, y, z are the standard names in the CIE and sRGB formulas"
)]
fn lab_to_hex([l, a, b]: [f64; 3]) -> String {
    let fy = (l + 16.0) / 116.0;
    let (fx, fz) = (fy + a / 500.0, fy - b / 200.0);
    let inverse = |t: f64| {
        if t.powi(3) > 216.0 / 24389.0 { t.powi(3) } else { (116.0 * t - 16.0) * 27.0 / 24389.0 }
    };
    let (x, y, z) = (inverse(fx) * 0.950_47, inverse(fy), inverse(fz) * 1.088_83);
    let linear = [
        3.240_454_2 * x - 1.537_138_5 * y - 0.498_531_4 * z,
        -0.969_266 * x + 1.876_010_8 * y + 0.041_556 * z,
        0.055_643_4 * x - 0.204_025_9 * y + 1.057_225_2 * z,
    ];
    let gamma = |c: f64| {
        let c = c.clamp(0.0, 1.0);
        let v = if c <= 0.003_130_8 { 12.92 * c } else { 1.055 * c.powf(1.0 / 2.4) - 0.055 };
        (v * 255.0).round() as u8
    };
    format!("#{:02X}{:02X}{:02X}", gamma(linear[0]), gamma(linear[1]), gamma(linear[2]))
}

/// Interpolates between two `#RRGGBB` colours in CIE L*a*b*, as ggplot2's colour gradients do
/// (`space = "Lab"`): `low` at `t = 0`, `high` at `t = 1`.
fn blend(low: &str, high: &str, t: f64) -> String {
    let (lo, hi) = (hex_to_lab(low), hex_to_lab(high));
    lab_to_hex([0, 1, 2].map(|i| lo[i] + (hi[i] - lo[i]) * t))
}

/// Where a cell whose `log2` family count is `value` sits on the R scripts' diverging scale,
/// from 0 (blue) through 0.5 (white) to 1 (green), given the `log2` counts span `[lo, hi]` and the
/// scale is centred on `mid`.
///
/// This is `scales::rescale_mid`, which `scale_fill_gradient2` uses: distances from `mid` are
/// scaled by the larger of the two distances to the ends, so the far end reaches full colour
/// and the near end stops short of it.
fn rescale_mid(value: f64, (lo, hi): (f64, f64), mid: f64) -> f64 {
    // As in `scales::rescale_mid`, a range of one value sits at the midpoint colour.
    if is_zero_range(lo, hi) {
        return 0.5;
    }
    let reach = (lo - mid).abs().max((hi - mid).abs());
    (value - mid) / reach / 2.0 + 0.5
}

/// The AB/BA heatmap's colour scale, matching the R scripts' `scale_fill_gradient2(low=fgblue,
/// mid="white", high=fggreen, space="Lab", trans="log2", midpoint=log10(max(count)))` over
/// `log2` family counts spanning `[lo, hi]`.
///
/// The heatmap holds `log8` counts, so that kuva's colourbar ticks can fall on 1, 8, 64, 512, …,
/// the breaks ggplot2 puts on a `log2` colourbar (see [`log8_count_format`]). kuva hands the map each cell's position in the
/// heatmap's range, which is turned back into a `log2` count and placed on R's scale with
/// [`rescale_mid`]; `mid` is in `log2` units, as R applies the midpoint on the transformed scale.
/// Cells with no families arrive as NaN and are left unpainted, so the grey panel shows through,
/// as in ggplot2.
fn duplex_color_map((lo, hi): (f64, f64), mid: f64) -> ColorMap {
    ColorMap::Custom(Arc::new(move |t: f64| {
        if t.is_nan() {
            return "none".to_string();
        }
        let scaled = rescale_mid(lo + t * (hi - lo), (lo, hi), mid).clamp(0.0, 1.0);
        if scaled < 0.5 {
            blend(FG_BLUE, "#FFFFFF", scaled * 2.0)
        } else {
            blend("#FFFFFF", FG_GREEN, (scaled - 0.5) * 2.0)
        }
    }))
}

/// The colourbar's tick labels for a heatmap of `log8` family counts spanning `[lo, hi]`.
///
/// kuva picks the colourbar ticks itself, often at half or fifth steps of `log8`, which are no
/// whole count (8^0.5 = 2.83). When the range takes in a whole power of 8, only those ticks are
/// labelled (1, 8, 64, …, the breaks ggplot2 puts on a `log2` colourbar) and the others are left
/// blank; a narrower range has no such tick, so each is labelled with its count to two
/// significant digits.
fn log8_count_format((lo, hi): (f64, f64)) -> impl Fn(f64) -> String + Send + Sync + 'static {
    let has_power_of_eight = (lo - 1e-9).ceil() <= hi + 1e-9;
    move |value: f64| {
        if has_power_of_eight {
            if (value - value.round()).abs() < 1e-9 {
                format_like_r(&[8f64.powf(value.round())]).remove(0)
            } else {
                String::new()
            }
        } else {
            let count = 8f64.powf(value);
            let digits = (1 - count.log10().floor() as i32).max(0) as usize;
            format!("{count:.digits$}")
        }
    }
}

/// The last size on one axis of the AB/BA heatmap, whose sizes run from `min_size` to
/// `max_size`: all of them, but at most [`HEATMAP_MAX_CELLS_PER_AXIS`] cells.
fn heatmap_axis_limit(min_size: usize, max_size: usize) -> usize {
    max_size.min(min_size + HEATMAP_MAX_CELLS_PER_AXIS - 1)
}

/// The AB/BA duplex family size heatmap of `metrics`: one cell per (AB reads, BA reads), centred
/// on its sizes and coloured by family count with [`duplex_color_map`], whose midpoint is `log10`
/// of the largest count in `all_metrics` (every duplex family, as the R scripts use for both
/// heatmaps). Families beyond the grid (see [`heatmap_axis_limit`]) are counted in the x-axis
/// label. Returns `None` when `metrics` holds no families, or (with a warning) when all of them
/// lie beyond the grid.
///
/// The axes span the sizes as R's do, padded as ggplot2 pads them (and at least enough to show
/// the outer cells whole). The R scripts' `stat_summary_2d(binwidth = 1)` is not reproduced: its
/// right-closed bins draw each size over `(n - 1, n]` and sum the two smallest sizes on each axis
/// into one cell, so its counts are not the families at each (AB, BA).
fn duplex_family_size_page(
    metrics: &[DuplexFamilySizeMetric],
    all_metrics: &[DuplexFamilySizeMetric],
    title: &str,
) -> Option<Page> {
    let present: Vec<&DuplexFamilySizeMetric> = metrics.iter().filter(|m| m.count > 0).collect();
    let (min_ab, max_ab) = present.iter().map(|m| m.ab_size).minmax().into_option()?;
    let (min_ba, max_ba) = present.iter().map(|m| m.ba_size).minmax().into_option()?;
    let last_ab = heatmap_axis_limit(min_ab, max_ab);
    let last_ba = heatmap_axis_limit(min_ba, max_ba);

    // Rows run up the y-axis (BA reads) and columns along the x-axis (AB reads).
    let mut grid = vec![vec![f64::NAN; last_ab - min_ab + 1]; last_ba - min_ba + 1];
    let (mut total, mut off_grid) = (0usize, 0usize);
    for m in &present {
        total += m.count;
        if m.ab_size > last_ab || m.ba_size > last_ba {
            off_grid += m.count;
        } else {
            grid[m.ba_size - min_ba][m.ab_size - min_ab] = (m.count as f64).log2() / 3.0;
        }
    }
    let Some((lo8, hi8)) = data_range(grid.iter().flatten().copied().filter(|v| !v.is_nan()))
    else {
        log::warn!(
            "{title}: every one of {total} families has AB > {last_ab} or BA > {last_ba}, past \
             the heatmap's {HEATMAP_MAX_CELLS_PER_AXIS} sizes per axis; leaving the page out"
        );
        return None;
    };
    let largest_count = all_metrics.iter().map(|m| m.count).max().unwrap_or(1).max(1);
    let mid = (largest_count as f64).log10();
    let color_map = duplex_color_map((lo8 * 3.0, hi8 * 3.0), mid);

    let x_cells = (min_ab as f64 - 0.5, last_ab as f64 + 0.5);
    let y_cells = (min_ba as f64 - 0.5, last_ba as f64 + 0.5);
    let x_axis = Axis::new(Scale::Linear, (min_ab as f64, last_ab as f64), None).covering(x_cells);
    let y_axis = Axis::new(Scale::Linear, (min_ba as f64, last_ba as f64), None).covering(y_cells);
    let plots = vec![Plot::Heatmap(
        Heatmap::new()
            .with_data(grid)
            .with_color_map(color_map.clone())
            .with_cell_size(1.0)
            .with_legend("value")
            .with_x_range(x_axis.to_kuva(x_cells.0), x_axis.to_kuva(x_cells.1))
            .with_y_range(y_axis.to_kuva(y_cells.0), y_axis.to_kuva(y_cells.1)),
    )];
    let x_label = heatmap_x_label(off_grid, total, last_ab, last_ba);
    let frame = Frame { title, x_label: &x_label, y_label: "BA Reads" };
    // One count in every occupied cell leaves kuva's colourbar no range to place a tick in, so
    // it would draw one colour and no count: that count is shown as one labelled swatch, in the
    // colour kuva paints the cells (the bottom of the map), in place of the colourbar.
    let on_grid_counts = present
        .iter()
        .filter(|m| m.ab_size <= last_ab && m.ba_size <= last_ba)
        .map(|m| m.count)
        .minmax()
        .into_option();
    let constant = on_grid_counts.filter(|(lo, hi)| lo == hi).map(|(count, _)| count);
    let entries = constant
        .map(|count| LegendEntry {
            label: format_like_r(&[count as f64]).remove(0),
            color: color_map.map(0.0),
            shape: LegendShape::Rect,
            dasharray: None,
        })
        .into_iter()
        .collect();
    let mut page = Page::new(plots, &frame, x_axis, y_axis, entries);
    if constant.is_some() {
        page.layout.show_colorbar = false;
    } else {
        page.layout = page
            .layout
            .with_colorbar_tick_format(TickFormat::Custom(Arc::new(log8_count_format((lo8, hi8)))));
    }
    Some(page)
}

/// The AB/BA heatmap's x-axis label, noting the share of the `total` families that lie past the
/// grid's last sizes, `last_ab` and `last_ba`, when `off_grid` of them do.
fn heatmap_x_label(off_grid: usize, total: usize, last_ab: usize, last_ba: usize) -> String {
    if off_grid == 0 {
        "AB Reads".to_string()
    } else {
        format!(
            "AB Reads   ({:.2}% of families, with AB > {last_ab} or BA > {last_ba}, not shown)",
            100.0 * off_grid as f64 / total as f64
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rstest::rstest;

    /// The page count in the page tree root (`/Count N`) of a PDF written by kuva's backend.
    fn page_count(pdf: &[u8]) -> usize {
        let needle = b"/Count ";
        let start =
            pdf.windows(needle.len()).position(|w| w == needle).expect("PDF has no page tree")
                + needle.len();
        let digits: String =
            pdf[start..].iter().take_while(|b| b.is_ascii_digit()).map(|&b| b as char).collect();
        digits.parse().expect("page count is a number")
    }

    fn simplex_family_sizes() -> Vec<SimplexFamilySizeMetric> {
        (1..=6)
            .map(|size| SimplexFamilySizeMetric {
                cs_count: 60 / size,
                ss_count: 100 / size,
                cs_fraction_gt_or_eq_size: 1.0 / size as f64,
                ss_fraction_gt_or_eq_size: 1.0 / size as f64,
                ..SimplexFamilySizeMetric::new(size)
            })
            .collect()
    }

    /// A point inside a run of equal y values is dropped; the run's ends, every change and the
    /// first and last points are kept.
    #[rstest]
    #[case::empty(vec![], vec![])]
    #[case::one_point(vec![(1.0, 0.0)], vec![(1.0, 0.0)])]
    #[case::two_equal(vec![(1.0, 5.0), (2.0, 5.0)], vec![(1.0, 5.0), (2.0, 5.0)])]
    #[case::all_changing(
        vec![(1.0, 3.0), (2.0, 2.0), (3.0, 1.0)],
        vec![(1.0, 3.0), (2.0, 2.0), (3.0, 1.0)]
    )]
    #[case::flat_run_inside(
        vec![(1.0, 3.0), (2.0, 0.0), (3.0, 0.0), (4.0, 0.0), (5.0, 1.0)],
        vec![(1.0, 3.0), (2.0, 0.0), (4.0, 0.0), (5.0, 1.0)]
    )]
    #[case::flat_tail(
        vec![(1.0, 1.0), (2.0, 0.5), (3.0, 0.5), (4.0, 0.5)],
        vec![(1.0, 1.0), (2.0, 0.5), (4.0, 0.5)]
    )]
    fn flat_run_interiors_are_dropped(
        #[case] points: Vec<(f64, f64)>,
        #[case] expected: Vec<(f64, f64)>,
    ) {
        assert_eq!(without_flat_interiors(points), expected);
    }

    /// Dense collector output, a row for every size up to one very large family, plots only
    /// the sizes where a curve changes and the edges of the zero runs; the PDF still draws.
    #[test]
    fn dense_family_sizes_plot_few_points() {
        const LARGEST: usize = 500_000;
        let nonzero = [1, 2, 3, 10, LARGEST];
        let total = nonzero.len();
        let rows: Vec<SimplexFamilySizeMetric> = (1..=LARGEST)
            .map(|size| {
                let ss_count = usize::from(nonzero.contains(&size));
                let at_least = nonzero.iter().filter(|&&s| s >= size).count();
                SimplexFamilySizeMetric {
                    ss_count,
                    ss_fraction_gt_or_eq_size: at_least as f64 / total as f64,
                    ..SimplexFamilySizeMetric::new(size)
                }
            })
            .collect();
        let sizes = |points: Vec<(f64, f64)>| -> Vec<usize> {
            points.iter().map(|&(x, _)| x as usize).collect()
        };
        assert_eq!(
            sizes(family_size_points(&rows, |m| m.family_size, |m| m.ss_count as f64)),
            vec![1, 3, 4, 9, 10, 11, LARGEST - 1, LARGEST]
        );
        assert_eq!(
            sizes(family_size_points(&rows, |m| m.family_size, |m| m.ss_fraction_gt_or_eq_size)),
            vec![1, 2, 3, 4, 10, 11, LARGEST]
        );
        let pdf = write_simplex(&rows, &simplex_yields(), &umis()).unwrap();
        assert!(pdf.starts_with(b"%PDF"));
    }

    fn simplex_yields() -> Vec<SimplexYieldMetric> {
        (1..=4)
            .map(|i| SimplexYieldMetric {
                read_pairs: 1000 * i,
                ss_families: 400 * i,
                ss_consensus_families: 150 * i,
                mean_ss_family_size: 2.5,
                ss_singleton_fraction: 0.4,
                ..SimplexYieldMetric::new(0.25 * i as f64)
            })
            .collect()
    }

    fn umis() -> Vec<UmiMetric> {
        ["AAAA", "ACGT", "ANGT"]
            .iter()
            .enumerate()
            .map(|(i, umi)| UmiMetric {
                raw_observations: 10 * (i + 1),
                unique_observations: 3 * (i + 1),
                ..UmiMetric::new((*umi).to_string())
            })
            .collect()
    }

    fn duplex_family_sizes() -> Vec<FamilySizeMetric> {
        (1..=6)
            .map(|size| FamilySizeMetric {
                cs_count: 60 / size,
                ss_count: 100 / size,
                ds_count: 40 / size,
                cs_fraction_gt_or_eq_size: 1.0 / size as f64,
                ss_fraction_gt_or_eq_size: 1.0 / size as f64,
                ds_fraction_gt_or_eq_size: 1.0 / size as f64,
                ..FamilySizeMetric::new(size)
            })
            .collect()
    }

    fn ab_ba(ab_size: usize, ba_size: usize, count: usize) -> DuplexFamilySizeMetric {
        DuplexFamilySizeMetric { count, ..DuplexFamilySizeMetric::new(ab_size, ba_size) }
    }

    fn ab_ba_sizes() -> Vec<DuplexFamilySizeMetric> {
        vec![ab_ba(1, 0, 50), ab_ba(2, 0, 20), ab_ba(2, 1, 30), ab_ba(3, 2, 8), ab_ba(5, 5, 1)]
    }

    fn duplex_yields(ideal: f64) -> Vec<DuplexYieldMetric> {
        (1..=4)
            .map(|i| DuplexYieldMetric {
                read_pairs: 1000 * i,
                ds_families: 300 * i,
                ds_duplexes: 100 * i,
                ds_fraction_duplexes: 1.0 / 3.0,
                ds_fraction_duplexes_ideal: ideal,
                ..DuplexYieldMetric::new(0.25 * i as f64)
            })
            .collect()
    }

    fn write_simplex(
        family_sizes: &[SimplexFamilySizeMetric],
        yields: &[SimplexYieldMetric],
        umis: &[UmiMetric],
    ) -> Result<Vec<u8>> {
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("out.simplex_qc.pdf");
        write_simplex_qc_pdf(family_sizes, yields, umis, "sample", &path)?;
        Ok(std::fs::read(path)?)
    }

    fn write_duplex(
        family_sizes: &[FamilySizeMetric],
        duplex_family_sizes: &[DuplexFamilySizeMetric],
        yields: &[DuplexYieldMetric],
        umis: &[UmiMetric],
    ) -> Result<Vec<u8>> {
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("out.duplex_qc.pdf");
        write_duplex_qc_pdf(family_sizes, duplex_family_sizes, yields, umis, "sample", &path)?;
        Ok(std::fs::read(path)?)
    }

    #[rstest]
    #[case::all_metrics(simplex_family_sizes(), simplex_yields(), umis(), 7)]
    #[case::no_umis(simplex_family_sizes(), simplex_yields(), vec![], 6)]
    #[case::no_yields(simplex_family_sizes(), vec![], umis(), 4)]
    #[case::only_umis(vec![], vec![], umis(), 1)]
    fn simplex_pdf_has_a_page_per_plot_with_data(
        #[case] family_sizes: Vec<SimplexFamilySizeMetric>,
        #[case] yields: Vec<SimplexYieldMetric>,
        #[case] umis: Vec<UmiMetric>,
        #[case] expected_pages: usize,
    ) {
        let pdf = write_simplex(&family_sizes, &yields, &umis).unwrap();
        assert!(pdf.starts_with(b"%PDF"));
        assert_eq!(page_count(&pdf), expected_pages);
    }

    #[rstest]
    #[case::all_metrics(duplex_family_sizes(), ab_ba_sizes(), duplex_yields(0.5), umis(), 8)]
    #[case::no_duplexes(duplex_family_sizes(), vec![ab_ba(1, 0, 9)], duplex_yields(0.5), umis(), 7)]
    #[case::no_ab_ba_sizes(duplex_family_sizes(), vec![], duplex_yields(0.5), umis(), 6)]
    #[case::no_ideal_duplexes(duplex_family_sizes(), ab_ba_sizes(), duplex_yields(0.0), umis(), 7)]
    #[case::more_duplexes_than_ideal(
        duplex_family_sizes(),
        ab_ba_sizes(),
        duplex_yields(0.25),
        umis(),
        8
    )]
    #[case::only_umis(vec![], vec![], vec![], umis(), 1)]
    fn duplex_pdf_has_a_page_per_plot_with_data(
        #[case] family_sizes: Vec<FamilySizeMetric>,
        #[case] duplex_family_sizes: Vec<DuplexFamilySizeMetric>,
        #[case] yields: Vec<DuplexYieldMetric>,
        #[case] umis: Vec<UmiMetric>,
        #[case] expected_pages: usize,
    ) {
        let pdf = write_duplex(&family_sizes, &duplex_family_sizes, &yields, &umis).unwrap();
        assert!(pdf.starts_with(b"%PDF"));
        assert_eq!(page_count(&pdf), expected_pages);
    }

    #[test]
    fn simplex_pdf_without_metrics_is_an_error() {
        let err = write_simplex(&[], &[], &[]).unwrap_err();
        assert!(err.to_string().contains("no metrics to plot"), "{err}");
    }

    #[test]
    fn duplex_pdf_without_metrics_is_an_error() {
        let err = write_duplex(&[], &[], &[], &[]).unwrap_err();
        assert!(err.to_string().contains("no metrics to plot"), "{err}");
    }

    #[test]
    fn simplex_pdf_is_byte_identical_across_runs() {
        let render = || write_simplex(&simplex_family_sizes(), &simplex_yields(), &umis()).unwrap();
        assert!(render() == render(), "PDF bytes differ between identical runs");
    }

    #[test]
    fn duplex_pdf_is_byte_identical_across_runs() {
        let render = || {
            write_duplex(&duplex_family_sizes(), &ab_ba_sizes(), &duplex_yields(0.5), &umis())
                .unwrap()
        };
        assert!(render() == render(), "PDF bytes differ between identical runs");
    }

    #[test]
    fn duplex_heatmap_renders_a_single_family() {
        let pdf = write_duplex(&[], &[ab_ba(3, 3, 1)], &[], &[]).unwrap();
        assert_eq!(page_count(&pdf), 2);
    }

    #[rstest]
    #[case::within_cap(1, 21, 21)]
    #[case::single_size(7, 7, 7)]
    #[case::capped(1, 900, HEATMAP_MAX_CELLS_PER_AXIS)]
    #[case::capped_from_offset(5, 900, 5 + HEATMAP_MAX_CELLS_PER_AXIS - 1)]
    fn heatmap_axis_shows_every_size_up_to_the_cap(
        #[case] min_size: usize,
        #[case] max_size: usize,
        #[case] expected: usize,
    ) {
        assert_eq!(heatmap_axis_limit(min_size, max_size), expected);
    }

    // Expected values are R's `labeling::extended(lo, hi, 5)` (labeling 0.4.3).
    #[rstest]
    #[case::heatmap_all((-0.7, 14.7), vec![0.0, 5.0, 10.0, 15.0])]
    #[case::heatmap_both_strands((0.35, 14.65), vec![0.0, 5.0, 10.0, 15.0])]
    #[case::heatmap_ab((0.0, 22.0), vec![0.0, 5.0, 10.0, 15.0, 20.0])]
    #[case::counts((-303.45, 6372.45), vec![0.0, 2000.0, 4000.0, 6000.0])]
    #[case::fraction((-0.05, 1.05), vec![0.0, 0.25, 0.5, 0.75, 1.0])]
    #[case::counts_wide((-1040.0, 21840.0), vec![0.0, 5000.0, 10000.0, 15000.0, 20000.0])]
    #[case::read_pairs((112.0, 62849.0), vec![0.0, 20000.0, 40000.0, 60000.0])]
    #[case::umis((117.5, 191.5), vec![120.0, 140.0, 160.0, 180.0, 200.0])]
    #[case::ratio((1.18, 1.42), vec![1.2, 1.25, 1.3, 1.35, 1.4])]
    #[case::unit((0.0, 1.0), vec![0.0, 0.25, 0.5, 0.75, 1.0])]
    #[case::around_zero((-0.5, 0.5), vec![-0.5, -0.25, 0.0, 0.25, 0.5])]
    #[case::narrow((3.0, 3.2), vec![3.0, 3.05, 3.1, 3.15, 3.2])]
    #[case::millions((1e6, 9.5e6), vec![0.0, 2.5e6, 5e6, 7.5e6, 1e7])]
    // A span within rounding of zero is one value, as `scales::zero_range` decides.
    #[case::rounding_span((1e7, 1e7 + 4e-9), vec![1e7])]
    fn extended_breaks_match_r(#[case] (lo, hi): (f64, f64), #[case] expected: Vec<f64>) {
        let breaks = extended_breaks(lo, hi);
        assert_eq!(breaks.len(), expected.len(), "{breaks:?}");
        for (b, e) in breaks.iter().zip(&expected) {
            assert!((b - e).abs() <= 1e-9 * e.abs().max(1.0), "{breaks:?} != {expected:?}");
        }
    }

    // Expected values are R's `scales::breaks_log(base = 2)` over `2^lo` to `2^hi`, as `log2`.
    #[rstest]
    #[case::wide((-0.256_464_2, 5.385_747), vec![-1.0, 1.0, 3.0, 5.0])]
    #[case::narrow((-0.21, 4.46), vec![-1.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0])]
    fn log2_breaks_match_r(#[case] (lo, hi): (f64, f64), #[case] expected: Vec<f64>) {
        assert_eq!(log2_breaks(lo, hi), expected);
    }

    // Expected values are R's `format(values, trim = TRUE)`.
    #[rstest]
    #[case::counts(&[0.0, 5000.0, 10000.0, 15000.0, 20000.0], &["0", "5000", "10000", "15000", "20000"])]
    #[case::fractions(&[0.0, 0.25, 0.5, 0.75, 1.0], &["0.00", "0.25", "0.50", "0.75", "1.00"])]
    #[case::millions(&[0.0, 1e6, 2e6, 3e6], &["0e+00", "1e+06", "2e+06", "3e+06"])]
    #[case::half_millions(&[0.0, 2.5e6, 5e6], &["0", "2500000", "5000000"])]
    #[case::powers_of_two(&[2.0, 8.0, 32.0], &["2", "8", "32"])]
    #[case::shared_decimals(&[0.5, 1.0, 1.5], &["0.5", "1.0", "1.5"])]
    fn labels_are_formatted_as_r_formats_them(#[case] values: &[f64], #[case] expected: &[&str]) {
        assert_eq!(format_like_r(values), expected);
    }

    // Near-constant data far from zero once made the break search loop forever: past 2^53 its
    // candidate counter stopped advancing. ggplot2 pads such data to one unit.
    #[rstest]
    #[case::thousands(1e3)]
    #[case::ten_millions(1e7)]
    #[case::huge(1e15)]
    fn near_constant_data_get_a_one_unit_axis(#[case] value: f64) {
        let axis = Axis::new(Scale::Linear, (value, value + value * 4.0 * f64::EPSILON), None);
        assert!(
            (axis.range.1 - axis.range.0 - 1.0).abs() < 1e-6 * value.max(1.0),
            "{:?}",
            axis.range
        );
        assert!(!axis.labels.is_empty());
    }

    #[rstest]
    #[case::stale_file(true)]
    #[case::no_file(false)]
    fn failed_pdf_leaves_no_file_behind(#[case] stale: bool) {
        let dir = tempfile::TempDir::new().unwrap();
        let path = dir.path().join("out.simplex_qc.pdf");
        if stale {
            std::fs::write(&path, b"%PDF from an earlier run").unwrap();
        }
        log_qc_pdf_result(Err(anyhow!("no metrics to plot")), &path);
        assert!(!path.exists());
    }

    #[test]
    fn minor_gridlines_fall_midway_between_breaks_inside_the_range() {
        assert_eq!(midpoint_minor_breaks(&[0.0, 5.0, 10.0], (-0.7, 14.7)), vec![2.5, 7.5, 12.5]);
    }

    #[test]
    fn axis_offset_puts_the_first_break_on_a_multiple_of_the_step() {
        // R breaks this log2 axis at 2^-1, 2^1, 2^3, 2^5: a step of 2 starting on an odd number.
        let axis = Axis::new(Scale::Log2, (0.0, 5.13), None);
        assert_eq!((axis.step, axis.offset), (2.0, 1.0));
        let TickFormat::Custom(label) = axis.tick_format() else { unreachable!() };
        assert_eq!((label(0.0), label(2.0), label(4.0)), ("2".into(), "8".into(), "32".into()));
    }

    #[test]
    fn legend_is_alphabetical_with_boxes_for_areas() {
        let entries = legend_entries(&[
            area(vec![], FG_BLUE, "SS Families"),
            line(vec![], FG_GREEN, "By Coord+Strand"),
            unlabeled_line(vec![], FG_RED),
        ]);
        let keys: Vec<(&str, bool)> = entries
            .iter()
            .map(|e| (e.label.as_str(), matches!(e.shape, LegendShape::Rect)))
            .collect();
        assert_eq!(keys, vec![("By Coord+Strand", false), ("SS Families", true)]);
    }

    #[test]
    fn rendered_page_has_a_grey_panel_white_gridlines_and_no_axis_lines() {
        let page =
            read_pairs_page(vec![line(vec![(0.0, 0.0), (10.0, 5.0)], FG_BLUE, "a")], "title", "y")
                .unwrap();
        let scene = page.into_scene();
        let lines_in = |rgb| {
            scene
                .elements
                .iter()
                .filter(|e| matches!(e, Primitive::Line { stroke, .. } if is_rgb(stroke, rgb)))
                .count()
        };
        assert_eq!(lines_in(AXIS_MARKER), 0, "axis lines removed");
        assert_eq!(lines_in(GRID_MARKER), 0, "gridlines repainted");
        assert!(lines_in((0xFF, 0xFF, 0xFF)) > 0, "white gridlines");
        let panel = scene
            .elements
            .iter()
            .position(|e| matches!(e, Primitive::Rect { fill, .. } if is_rgb(fill, PANEL_GREY)))
            .expect("grey panel");
        let first_grid = scene
            .elements
            .iter()
            .position(|e| {
                matches!(e, Primitive::Line { stroke, .. } if is_rgb(stroke, (0xFF, 0xFF, 0xFF)))
            })
            .unwrap();
        assert!(panel < first_grid, "panel is drawn beneath the gridlines");
    }

    #[rstest]
    #[case::at_mid(3.0, (0.0, 12.0), 3.0, 0.5)]
    #[case::far_end_reaches_one(12.0, (0.0, 12.0), 3.0, 1.0)]
    // The near end stops short of zero: 0.5 - 3 / 9 / 2.
    #[case::near_end_stops_short(0.0, (0.0, 12.0), 3.0, 0.5 - 3.0 / 9.0 / 2.0)]
    #[case::no_spread(1.0, (1.0, 1.0), 1.0, 0.5)]
    // scales::rescale_mid gives the midpoint for a range of one value, wherever `mid` is.
    #[case::no_spread_off_mid(2.0, (2.0, 2.0), 1.0, 0.5)]
    fn rescale_mid_matches_scales(
        #[case] value: f64,
        #[case] range: (f64, f64),
        #[case] mid: f64,
        #[case] expected: f64,
    ) {
        assert!((rescale_mid(value, range, mid) - expected).abs() < 1e-12);
    }

    // Expected values are R's `scales::colour_ramp`, which blends in CIE Lab as ggplot2 does.
    #[rstest]
    #[case::blue_end(FG_BLUE, "#FFFFFF", 0.0, FG_BLUE)]
    #[case::white_end(FG_BLUE, "#FFFFFF", 1.0, "#FFFFFF")]
    #[case::blue_quarter(FG_BLUE, "#FFFFFF", 0.25, "#76B5E1")]
    #[case::blue_halfway(FG_BLUE, "#FFFFFF", 0.5, "#A7CDEB")]
    #[case::green_halfway("#FFFFFF", FG_GREEN, 0.5, "#8AA994")]
    fn colours_blend_as_r_does(
        #[case] low: &str,
        #[case] high: &str,
        #[case] t: f64,
        #[case] expected: &str,
    ) {
        assert_eq!(blend(low, high, t), expected);
    }

    #[test]
    fn empty_heatmap_cells_are_left_unpainted() {
        let ColorMap::Custom(map) = duplex_color_map((0.0, 12.0), 3.0) else { unreachable!() };
        assert_eq!(map(f64::NAN), "none");
    }

    #[rstest]
    #[case::one((0.0, 4.0), 0.0, "1")]
    #[case::eight((0.0, 4.0), 1.0, "8")]
    #[case::four_thousand_ninety_six((0.0, 4.0), 4.0, "4096")]
    #[case::half_step_is_blank((0.0, 4.0), 0.5, "")]
    #[case::fifth_step_is_blank((0.0, 1.7), 0.2, "")]
    #[case::narrow_range_labels_counts((0.2, 0.8), 0.5, "2.8")]
    #[case::narrow_range_of_larger_counts((1.2, 1.8), 1.5, "23")]
    fn colorbar_ticks_show_family_counts(
        #[case] range: (f64, f64),
        #[case] log8_count: f64,
        #[case] expected: &str,
    ) {
        assert_eq!(log8_count_format(range)(log8_count), expected);
    }

    #[rstest]
    #[case::plain("sample 1", "sample 1")]
    #[case::dollars_print_as_typed("run_$A$_x", "run_\\$A\\$_x")]
    #[case::escaped_dollar_prints_as_typed("S1 \\$5", "S1 \\\\$5")]
    #[case::control_characters_become_spaces("ctl\u{1}x\ty", "ctl x y")]
    fn titles_print_the_description_as_typed(#[case] description: &str, #[case] expected: &str) {
        assert_eq!(title_text(description), expected);
    }

    #[rstest]
    #[case::dollars("run_$A$_x_$B$")]
    #[case::control_character("ctl\u{1}x")]
    fn any_description_renders(#[case] description: &str) {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("out.simplex_qc.pdf");
        write_simplex_qc_pdf(&simplex_family_sizes(), &[], &[], description, &path).unwrap();
    }

    #[test]
    fn minor_gridlines_are_capped_but_keep_the_small_sizes() {
        let largest = 2_000_000_usize;
        let span = (largest as f64).log2();
        let kept = thin_breaks((2..=largest).step_by(2).map(|s| (s as f64).log2()), span / 1000.0);
        assert!(kept.len() <= MAX_MINOR_GRIDLINES + 1, "{} minor gridlines", kept.len());
        let small: Vec<f64> = [2.0, 4.0, 6.0, 8.0, 10.0].map(f64::log2).to_vec();
        assert_eq!(kept[..5], small[..]);
    }

    #[test]
    fn huge_families_and_millions_of_umis_still_render() {
        let family_sizes: Vec<SimplexFamilySizeMetric> = [1, 2, 3, 2_100_000]
            .into_iter()
            .map(|size| SimplexFamilySizeMetric {
                ss_count: 1,
                ..SimplexFamilySizeMetric::new(size)
            })
            .collect();
        let umis: Vec<UmiMetric> = (0..1_100_000_usize)
            .map(|i| UmiMetric {
                raw_observations: 1 + i % 7,
                unique_observations: 1 + i % 3,
                ..UmiMetric::new(format!("{i:012}"))
            })
            .collect();
        let pdf = write_simplex(&family_sizes, &[], &umis).unwrap();
        assert_eq!(page_count(&pdf), 4);
    }

    #[rstest]
    // (1, 1) is on the grid and (400, 2) lies past its 250 AB sizes.
    #[case::some_off_grid(vec![ab_ba(1, 1, 5), ab_ba(400, 2, 5)], true)]
    // Each family lies past the grid on one axis.
    #[case::all_off_grid(vec![ab_ba(1, 1000, 5), ab_ba(1000, 1, 5)], false)]
    fn heatmap_with_families_past_the_grid(
        #[case] metrics: Vec<DuplexFamilySizeMetric>,
        #[case] drawn: bool,
    ) {
        assert_eq!(duplex_family_size_page(&metrics, &metrics, "t").is_some(), drawn);
    }

    /// A heatmap whose occupied cells all hold one count gives kuva's colourbar no range to
    /// label, so the count is shown as one labelled swatch in its place; varying counts keep
    /// the colourbar.
    #[rstest]
    #[case::one_cell(vec![ab_ba(1, 1, 40)], Some("40"))]
    #[case::equal_cells(vec![ab_ba(1, 1, 40), ab_ba(2, 3, 40)], Some("40"))]
    #[case::varying_cells(vec![ab_ba(1, 1, 40), ab_ba(2, 3, 8)], None)]
    fn a_constant_heatmap_labels_its_count(
        #[case] metrics: Vec<DuplexFamilySizeMetric>,
        #[case] swatch: Option<&str>,
    ) {
        let page = duplex_family_size_page(&metrics, &metrics, "t").unwrap();
        let labels: Option<Vec<String>> = page
            .layout
            .legend_entries
            .as_ref()
            .map(|e| e.iter().map(|e| e.label.clone()).collect());
        assert_eq!(labels, swatch.map(|label| vec![label.to_string()]));
        assert_eq!(page.layout.show_colorbar, swatch.is_none());
    }

    #[rstest]
    #[case::all_on_grid(0, 10, "AB Reads")]
    #[case::half_off_grid(
        5,
        10,
        "AB Reads   (50.00% of families, with AB > 250 or BA > 2, not shown)"
    )]
    fn heatmap_x_label_counts_families_past_the_grid(
        #[case] off_grid: usize,
        #[case] total: usize,
        #[case] expected: &str,
    ) {
        assert_eq!(heatmap_x_label(off_grid, total, 250, 2), expected);
    }

    #[test]
    fn fraction_axis_grows_past_one() {
        let page =
            fraction_page(vec![line(vec![(1000.0, 4.0 / 3.0)], FG_BLUE, "r")], "t", "y").unwrap();
        assert!(page.y_axis.range.0 <= 0.0, "{:?}", page.y_axis.range);
        assert!(page.y_axis.range.1 >= 4.0 / 3.0, "{:?}", page.y_axis.range);
    }
}
