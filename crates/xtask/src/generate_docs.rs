use anyhow::Result;
use pulldown_cmark::{BrokenLink, Event, LinkType, Options, Parser, Tag};
use std::path::Path;

use crate::generate_metrics;
use crate::generate_summary;
use crate::generate_tools;

/// Normalize known CLI literals and Rustdoc-only references in a generated page.
///
/// Only unresolved shortcut references are candidates: Markdown links, reference definitions,
/// and code spans/blocks retain their original source. Unknown references remain
/// untouched so the link checker can still report them.
#[must_use]
pub fn normalize_markdown(markdown: &str) -> String {
    let mut edits = Vec::new();
    let mut broken_link = |link: BrokenLink<'_>| {
        // Explicit reference syntax must remain visible to the link checker.
        if link.link_type != LinkType::Shortcut {
            return None;
        }
        let raw = &markdown[link.span.clone()];
        if let Some(label) = raw.strip_prefix('[').and_then(|s| s.strip_suffix(']')) {
            let replacement = match label.replace("\\|", "|").as_str() {
                "`SchedulerStrategy`" | "`crate::ProcessingMetrics`" => {
                    // Keep a boundary between otherwise adjacent code-span delimiter runs.
                    if markdown[..link.span.start].ends_with('`')
                        || markdown[link.span.end..].starts_with('`')
                    {
                        Some(format!(r"\[{label}\]"))
                    } else {
                        Some(label.to_string())
                    }
                }
                // These bracketed values are literals, not missing reference-link definitions.
                "cD"
                | "cM"
                | "cE"
                | "cd"
                | "ce"
                | "aD,bD,cD"
                | "aM,bM,cM"
                | "aE,bE,cE"
                | "ad,bd"
                | "ae,be"
                | "ac,bc"
                | "aq,bq"
                | "1,2,3"
                | "3,2,1"
                | "0x900 = secondary|supplementary"
                | "duplex, single-strand consensus, single-strand consensus"
                | "duplex, AB consensus, BA consensus"
                | "total, better strand, worse strand" => Some(format!(r"\[{label}\]")),
                _ => None,
            };
            if let Some(replacement) = replacement {
                edits.push((link.span, replacement));
            }
        }
        None
    };
    // A nested callback can fire before its outer link or image resolves successfully.
    let protected: Vec<_> = Parser::new_with_broken_link_callback(
        markdown,
        Options::ENABLE_TABLES,
        Some(&mut broken_link),
    )
    .into_offset_iter()
    .filter_map(|(event, span)| {
        matches!(event, Event::Start(Tag::Link { .. } | Tag::Image { .. })).then_some(span)
    })
    .collect();
    edits.retain(|(edit, _)| {
        !protected.iter().any(|span| span.start <= edit.start && edit.end <= span.end)
    });

    // Apply edits backwards to preserve the parser's byte offsets and all other Markdown.
    edits.sort_by_key(|(span, _)| span.start);
    let mut normalized = markdown.to_string();
    for (span, replacement) in edits.into_iter().rev() {
        normalized.replace_range(span, &replacement);
    }
    normalized
}

/// Generate all documentation markdown files.
///
/// Creates auto-generated tool reference pages, metric reference pages, and the
/// SUMMARY.md table of contents in the mdBook source directory.
pub fn generate() -> Result<()> {
    let docs_src = Path::new("docs/src");

    // Generate tool reference pages
    let tool_pages = generate_tools::generate(docs_src)?;
    eprintln!("Generated {} tool pages", tool_pages.len());

    // Generate metric reference pages
    let metric_pages = generate_metrics::generate(docs_src)?;
    eprintln!("Generated {} metric pages", metric_pages.len());

    // Generate SUMMARY.md
    generate_summary::generate(docs_src, &tool_pages, &metric_pages)?;
    eprintln!("Generated SUMMARY.md");

    Ok(())
}
