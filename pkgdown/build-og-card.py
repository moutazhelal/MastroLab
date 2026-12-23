#!/usr/bin/env python3
"""Render MastroLab's OpenGraph (1200x630) and GitHub social-preview (1280x640) PNG cards.

All colors are parsed by CSS custom property name from pkgdown/extra.css, and
package counts are computed directly from repository files (zero hardcoded hexes
or counts).

Run from the repository root:
    python3 pkgdown/build-og-card.py
"""
import base64
import html
import re
import subprocess
import tempfile
from pathlib import Path

repo = Path(__file__).resolve().parent.parent


def parse_css_tokens(css_text: str, selector_pattern: str) -> dict:
    m = re.search(selector_pattern + r"\s*\{(.*?)\n\}", css_text, flags=re.S)
    if not m:
        raise RuntimeError(f"Could not find CSS block matching {selector_pattern}")
    tokens = {}
    for line in m.group(1).splitlines():
        tm = re.match(r"\s*(--ml-[a-z0-9-]+)\s*:\s*([^;]+);", line)
        if tm:
            tokens[tm.group(1)] = tm.group(2).strip()
    return tokens


def require_tokens(tokens: dict, names: list) -> dict:
    missing = [n for n in names if n not in tokens]
    if missing:
        raise KeyError(f"Missing required CSS tokens in pkgdown/extra.css: {missing}")
    return {n: tokens[n] for n in names}


def hex_to_rgba(hex_col: str, alpha: float) -> str:
    h = hex_col.lstrip("#")
    r, g, b = int(h[0:2], 16), int(h[2:4], 16), int(h[4:6], 16)
    return f"rgba({r}, {g}, {b}, {alpha:.2f})"


def compute_counts(repo_root: Path) -> tuple:
    pkgdown_yml = (repo_root / "_pkgdown.yml").read_text(encoding="utf-8")
    n_plots = len(re.findall(r"^\s*-\s+plot[A-Z][A-Za-z0-9]*\s*$", pkgdown_yml, flags=re.M))
    n_methods = len(list((repo_root / "inst/methods").rglob("*.md")))
    n_articles = (
        len(list((repo_root / "vignettes").glob("*.Rmd")))
        + len(list((repo_root / "vignettes/articles").glob("*.Rmd")))
    )
    if n_plots <= 0 or n_methods <= 0 or n_articles <= 0:
        raise RuntimeError(
            f"Failed to compute valid package counts: plots={n_plots}, methods={n_methods}, articles={n_articles}"
        )
    return n_plots, n_methods, n_articles


# The one list of the words on the card: the card and the manifest
# (pkgdown/github-assets-text.csv) both read it.
CARD_WORDS = {
    "pill": "Metabolomics \u00d7 Astrolabe \u00b7 R Package",
    "headline": "Quality control, processing, and statistics for metabolomics.",
    "lead": (
        "Label-free method benchmarking, cross-pipeline multiverse robustness, "
        "journal-sized figures, and provenance-backed Methods text."
    ),
    "plots": "plot functions",
    "methods": "registered methods",
    "articles": "tutorials & guides",
    "foot": "MastroLab",
    "url": "moutazhelal.github.io/MastroLab",
    "eyebrow": "The Meridian M",
    "title": "MastroLab",
    "sub": "One S4 object (MastroExperiment), non-destructive QC, nothing guessed from sample names.",
    "plate": "House Figure System",
    "tag": 'style = "mastro" | "ring"',
}


def get_share_card_words(repo_root: Path) -> str:
    n_plots, n_methods, n_articles = compute_counts(repo_root)
    w = CARD_WORDS
    return " | ".join([
        w["pill"], w["headline"], w["lead"],
        f"{n_plots} {w['plots']}", f"{n_methods} {w['methods']}", f"{n_articles} {w['articles']}",
        f"{w['foot']} \u00b7 {w['url']}",
        w["eyebrow"], w["title"], w["sub"], w["plate"], w["tag"],
    ])


def build_card_html(width: int, height: int, tok: dict, logo_svg: str, disc_b64: str,
                    n_plots: int, n_methods: int, n_articles: int) -> str:
    plum = tok["--ml-plum"]
    plum_text = tok["--ml-plum-text"]
    teal = tok["--ml-teal"]
    teal_text = tok["--ml-teal-text"]
    amber = tok["--ml-amber"]
    ink = tok["--ml-ink"]
    muted = tok["--ml-muted"]
    card_bg = tok["--ml-card-bg"]
    bg_subtle = tok["--ml-bg-subtle"]
    border = tok["--ml-border"]
    teal_soft = tok["--ml-teal-soft"]

    w = {k: html.escape(v, quote=False) for k, v in CARD_WORDS.items()}
    headline = w["headline"].replace(
        "processing, and", "processing,<br>and"
    ).replace(
        "metabolomics", '<span class="accent">metabolomics</span>'
    )
    sub = w["sub"].replace("MastroExperiment", "<code>MastroExperiment</code>")

    pad_x = 58 if width >= 1280 else 54
    pad_y = 50 if height >= 640 else 48
    cx_arc = int(width * 0.80)
    cy_arc = int(height * 0.50)

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<style>
  * {{ box-sizing: border-box; margin: 0; padding: 0; }}
  html, body {{
    width: {width}px; height: {height}px; overflow: hidden;
    font-family: "IBM Plex Sans", "Helvetica Neue", Helvetica, Arial, system-ui, sans-serif;
    background: {bg_subtle}; color: {ink};
  }}
  .card {{
    position: relative; width: {width}px; height: {height}px; padding: {pad_y}px {pad_x}px;
    display: grid; grid-template-columns: 1.18fr 0.82fr; gap: 38px; align-items: center;
    background:
      radial-gradient(680px 420px at 88% 12%, {hex_to_rgba(teal, 0.14)}, transparent 65%),
      radial-gradient(640px 440px at 8% 92%, {hex_to_rgba(plum, 0.15)}, transparent 65%),
      {bg_subtle};
  }}
  .arc-bg {{ position: absolute; inset: 0; pointer-events: none; opacity: 0.45; }}
  .left {{ position: relative; z-index: 2; display: flex; flex-direction: column; gap: 20px; }}
  .pill {{
    display: inline-flex; align-items: center; gap: 10px; align-self: flex-start;
    padding: 8px 16px; border-radius: 999px; background: {plum_text}; color: {card_bg};
    font-size: 13px; font-weight: 700; letter-spacing: 0.08em; text-transform: uppercase;
  }}
  .pill-dot {{ width: 8px; height: 8px; border-radius: 50%; border: 2px solid {card_bg}; }}
  h1 {{ font-size: 46px; line-height: 1.08; font-weight: 800; letter-spacing: -0.032em; color: {ink}; }}
  h1 .accent {{ color: {plum_text}; }}
  .lead {{ font-size: 20px; line-height: 1.42; color: {muted}; max-width: 560px; }}
  .stats {{ display: flex; flex-wrap: wrap; gap: 10px; margin-top: 4px; }}
  .stat {{
    display: inline-flex; align-items: center; gap: 8px; padding: 8px 14px;
    border-radius: 999px; background: {card_bg}; border: 1.5px solid {border};
    font-size: 15px; font-weight: 600; color: {ink};
  }}
  .dot {{ width: 9px; height: 9px; border-radius: 50%; border: 2.5px solid currentColor; }}
  .dot.plum {{ color: {plum}; }}
  .dot.teal {{ color: {teal}; }}
  .dot.amber {{ color: {amber}; }}
  .foot {{
    display: flex; align-items: center; gap: 14px; margin-top: 8px; padding-top: 16px;
    border-top: 1.5px solid {border}; font-size: 15px; color: {muted}; font-weight: 600;
  }}
  .foot-url {{ color: {plum_text}; font-family: "IBM Plex Mono", ui-monospace, SFMono-Regular, Menlo, monospace; font-size: 14.5px; }}
  .right {{ position: relative; z-index: 2; display: flex; flex-direction: column; gap: 18px; align-items: center; }}
  .hex-row {{
    display: flex; align-items: center; gap: 18px; width: 100%; background: {card_bg};
    border: 1.5px solid {border}; border-radius: 22px; padding: 16px 20px;
    box-shadow: 0 12px 28px {hex_to_rgba(ink, 0.06)};
  }}
  .hex-box svg {{ width: 96px; height: 111px; display: block; }}
  .hex-meta {{ display: flex; flex-direction: column; gap: 6px; }}
  .hex-eyebrow {{ font-size: 12px; font-weight: 700; letter-spacing: 0.09em; text-transform: uppercase; color: {teal_text}; }}
  .hex-title {{ font-size: 26px; font-weight: 800; letter-spacing: -0.025em; color: {ink}; }}
  .hex-sub {{ font-size: 14.5px; color: {muted}; line-height: 1.35; }}
  .plate {{
    width: 100%; background: {card_bg}; border: 1.5px solid {border}; border-radius: 22px;
    padding: 14px 16px 12px; box-shadow: 0 16px 36px {hex_to_rgba(ink, 0.08)};
  }}
  .plate-head {{
    display: flex; justify-content: space-between; align-items: center; margin-bottom: 8px;
    font-size: 12px; font-weight: 700; letter-spacing: 0.07em; text-transform: uppercase; color: {plum_text};
  }}
  .plate-tag {{
    font-family: "IBM Plex Mono", ui-monospace, SFMono-Regular, Menlo, monospace; color: {teal_text};
    background: {teal_soft}; padding: 3px 9px; border-radius: 999px;
    text-transform: none; letter-spacing: 0;
  }}
  .plate img {{ width: 100%; height: auto; display: block; border-radius: 10px; }}
  .top-bar {{
    position: absolute; top: 0; left: 0; right: 0; height: 6px;
    background: linear-gradient(90deg, {plum} 0%, {amber} 50%, {teal} 100%);
  }}
</style>
</head>
<body>
  <div class="card">
    <div class="top-bar"></div>
    <svg class="arc-bg" viewBox="0 0 {width} {height}" fill="none" xmlns="http://www.w3.org/2000/svg">
      <circle cx="{cx_arc}" cy="{cy_arc}" r="390" stroke="{plum}" stroke-opacity="0.14" stroke-width="1.5"/>
      <circle cx="{cx_arc}" cy="{cy_arc}" r="290" stroke="{teal}" stroke-opacity="0.16" stroke-width="1.5" stroke-dasharray="6 6"/>
      <circle cx="{cx_arc}" cy="{cy_arc}" r="490" stroke="{amber}" stroke-opacity="0.11" stroke-width="1.5"/>
    </svg>
    <div class="left">
      <span class="pill"><span class="pill-dot"></span>{w["pill"]}</span>
      <h1>{headline}</h1>
      <p class="lead">
        {w["lead"]}
      </p>
      <div class="stats">
        <span class="stat"><span class="dot plum"></span>{n_plots} {w["plots"]}</span>
        <span class="stat"><span class="dot teal"></span>{n_methods} {w["methods"]}</span>
        <span class="stat"><span class="dot amber"></span>{n_articles} {w["articles"]}</span>
      </div>
      <div class="foot">
        <span>{w["foot"]}</span>
        <span>&middot;</span>
        <span class="foot-url">{w["url"]}</span>
      </div>
    </div>
    <div class="right">
      <div class="hex-row">
        <div class="hex-box">{logo_svg}</div>
        <div class="hex-meta">
          <span class="hex-eyebrow">{w["eyebrow"]}</span>
          <span class="hex-title">{w["title"]}</span>
          <span class="hex-sub">{sub}</span>
        </div>
      </div>
      <div class="plate">
        <div class="plate-head">
          <span>{w["plate"]}</span>
          <span class="plate-tag">{w["tag"]}</span>
        </div>
        <img src="data:image/png;base64,{disc_b64}" alt="MastroLab PCA and volcano plots" />
      </div>
    </div>
  </div>
</body>
</html>
"""


def check_fonts() -> None:
    """Stop unless fontconfig resolves both IBM Plex families the card names."""
    for family in ("IBM Plex Sans", "IBM Plex Mono"):
        try:
            found = subprocess.run(
                ["fc-match", "-f", "%{family}", family],
                check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
            ).stdout
        except (FileNotFoundError, subprocess.CalledProcessError) as err:
            raise SystemExit(f"Cannot check fonts with fc-match ({err}); install fontconfig.")
        names = [n.strip() for n in found.split(",")]
        if family not in names:
            raise SystemExit(
                f'Font "{family}" is not installed (fc-match gives "{found}"); '
                "install IBM Plex before rendering the share cards."
            )


def render_png(html_str: str, width: int, height: int, out_png: Path) -> None:
    with tempfile.TemporaryDirectory() as td:
        html_path = Path(td) / "card.html"
        html_path.write_text(html_str, encoding="utf-8")
        for chrome in ("google-chrome", "chromium", "chromium-browser"):
            try:
                subprocess.run(
                    [
                        chrome, "--headless=new", "--disable-gpu", "--no-sandbox",
                        f"--window-size={width},{height}", "--hide-scrollbars",
                        "--force-device-scale-factor=1",
                        f"--screenshot={out_png}", html_path.as_uri(),
                    ],
                    check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                )
                print(f"Rendered {out_png} ({width}x{height}, {out_png.stat().st_size} bytes) via {chrome}")
                return
            except FileNotFoundError:
                continue
        raise RuntimeError("No Chrome/Chromium binary found on PATH")


def main() -> None:
    check_fonts()
    css_text = (repo / "pkgdown/extra.css").read_text(encoding="utf-8")
    light_all = parse_css_tokens(css_text, r":root")
    tok = require_tokens(light_all, [
        "--ml-plum", "--ml-plum-text", "--ml-teal", "--ml-teal-text",
        "--ml-teal-soft", "--ml-amber", "--ml-ink", "--ml-muted",
        "--ml-card-bg", "--ml-bg-subtle", "--ml-border",
    ])
    n_plots, n_methods, n_articles = compute_counts(repo)
    logo_svg = (repo / "man/figures/logo.svg").read_text(encoding="utf-8")
    disc_b64 = base64.b64encode(
        (repo / "pkgdown/assets/figures/showcase-discovery-mastro.png").read_bytes()
    ).decode()

    og_html = build_card_html(1200, 630, tok, logo_svg, disc_b64, n_plots, n_methods, n_articles)
    render_png(og_html, 1200, 630, repo / "pkgdown/assets/og-card.png")

    social_html = build_card_html(1280, 640, tok, logo_svg, disc_b64, n_plots, n_methods, n_articles)
    # The repository card is uploaded by hand in the repository settings, so it
    # stays outside pkgdown/assets/ and is not published on the website.
    render_png(social_html, 1280, 640, repo / "pkgdown/social-preview.png")


if __name__ == "__main__":
    main()
