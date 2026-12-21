"""Convert manuscript/TECHNICAL_NOTE.md into a self-contained printable TECHNICAL_NOTE.html
(with KaTeX math rendering and base64-embedded figures ready for Print -> Save as PDF / Zenodo).
"""
from __future__ import annotations

import base64
import html
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
MD_PATH = HERE / "TECHNICAL_NOTE.md"
HTML_PATH = HERE / "TECHNICAL_NOTE.html"


def protect_math(text: str):
    """Temporarily replace $$...$$ and $...$ so Markdown formatting doesn't mangle math."""
    tokens: list[str] = []

    def sub_disp(m):
        tokens.append(m.group(0))
        return f"@@MATH{len(tokens)-1}@@"

    text = re.sub(r"\$\$.*?\$\$", sub_disp, text, flags=re.S)
    text = re.sub(r"(?<!\$)\$(?!\$)(.+?)(?<!\$)\$(?!\$)", sub_disp, text)
    return text, tokens


def restore_math(text: str, tokens: list[str]) -> str:
    for i, tok in enumerate(tokens):
        text = text.replace(f"@@MATH{i}@@", tok)
    return text


def inline_md(s: str) -> str:
    s, math_tokens = protect_math(s)
    code_tokens: list[str] = []

    def sub_code(m):
        code_tokens.append(f"<code>{html.escape(m.group(1))}</code>")
        return f"@@CODE{len(code_tokens)-1}@@"

    s = re.sub(r"`([^`]+)`", sub_code, s)
    s = html.escape(s)
    # Bold + italic, bold, italic
    s = re.sub(r"\*\*\*(.+?)\*\*\*", r"<strong><em>\1</em></strong>", s)
    s = re.sub(r"\*\*(.+?)\*\*", r"<strong>\1</strong>", s)
    s = re.sub(r"\*(.+?)\*", r"<em>\1</em>", s)
    for i, tok in enumerate(code_tokens):
        s = s.replace(f"@@CODE{i}@@", tok)
    for i, tok in enumerate(math_tokens):
        s = s.replace(f"@@MATH{i}@@", html.escape(tok))
    return s


def embed_img(rel_path: str, alt: str) -> str:
    img_file = (HERE / rel_path).resolve()
    if img_file.exists():
        b64 = base64.b64encode(img_file.read_bytes()).decode("ascii")
        src = f"data:image/png;base64,{b64}"
    else:
        src = html.escape(rel_path)
    return f'<img src="{src}" alt="{html.escape(alt)}" />'


def md_to_html(md_text: str) -> str:
    lines = md_text.splitlines()
    out: list[str] = []
    i = 0
    n = len(lines)
    in_ul = False
    in_ol = False

    def close_lists():
        nonlocal in_ul, in_ol
        if in_ul:
            out.append("</ul>")
            in_ul = False
        if in_ol:
            out.append("</ol>")
            in_ol = False

    while i < n:
        line = lines[i]
        stripped = line.strip()

        if not stripped:
            close_lists()
            i += 1
            continue

        if stripped == "---":
            close_lists()
            out.append("<hr />")
            i += 1
            continue

        # Display math block $$ ... $$
        if stripped.startswith("$$"):
            close_lists()
            buf = [line]
            if not (stripped.endswith("$$") and len(stripped) > 2):
                i += 1
                while i < n:
                    buf.append(lines[i])
                    if lines[i].strip().endswith("$$"):
                        break
                    i += 1
            out.append('<div class="math-block">\n' + html.escape("\n".join(buf)) + "\n</div>")
            i += 1
            continue

        # Headings
        m = re.match(r"^(#{1,4})\s+(.*)$", stripped)
        if m:
            close_lists()
            lvl = len(m.group(1))
            out.append(f"<h{lvl}>{inline_md(m.group(2))}</h{lvl}>")
            i += 1
            continue

        # Image (+ optional next-line caption)
        m_img = re.match(r"^!\[([^\]]*)\]\(([^)]+)\)\s*$", stripped)
        if m_img:
            close_lists()
            alt, path = m_img.group(1), m_img.group(2)
            caption = ""
            if i + 1 < n and lines[i + 1].strip().startswith("**Figure"):
                caption = inline_md(lines[i + 1].strip())
                i += 1
            out.append("<figure>")
            out.append(embed_img(path, alt))
            if caption:
                out.append(f"<figcaption>{caption}</figcaption>")
            out.append("</figure>")
            i += 1
            continue

        # Markdown pipe table
        if stripped.startswith("|") and i + 1 < n and re.match(r"^\|[\s:\-|]+\|$", lines[i + 1].strip()):
            close_lists()
            headers = [c.strip() for c in stripped.strip("|").split("|")]
            aligns_raw = [c.strip() for c in lines[i + 1].strip().strip("|").split("|")]
            aligns = [
                "right" if (a.endswith(":") and not a.startswith(":")) else
                ("center" if (a.startswith(":") and a.endswith(":")) else "left")
                for a in aligns_raw
            ]
            i += 2
            rows = []
            while i < n and lines[i].strip().startswith("|"):
                rows.append([c.strip() for c in lines[i].strip().strip("|").split("|")])
                i += 1
            out.append('<div class="table-wrap"><table><thead><tr>')
            for h_cell, al in zip(headers, aligns):
                out.append(f'<th style="text-align:{al}">{inline_md(h_cell)}</th>')
            out.append("</tr></thead><tbody>")
            for row in rows:
                out.append("<tr>")
                for cell, al in zip(row, aligns):
                    out.append(f'<td style="text-align:{al}">{inline_md(cell)}</td>')
                out.append("</tr>")
            out.append("</tbody></table></div>")
            continue

        # Unordered list
        if stripped.startswith("- "):
            if in_ol:
                out.append("</ol>")
                in_ol = False
            if not in_ul:
                out.append("<ul>")
                in_ul = True
            out.append(f"<li>{inline_md(stripped[2:])}</li>")
            i += 1
            continue

        # Ordered list
        m_ol = re.match(r"^\d+\.\s+(.*)$", stripped)
        if m_ol:
            if in_ul:
                out.append("</ul>")
                in_ul = False
            if not in_ol:
                out.append("<ol>")
                in_ol = True
            out.append(f"<li>{inline_md(m_ol.group(1))}</li>")
            i += 1
            continue

        # Paragraph (collect consecutive text lines)
        close_lists()
        p_lines = []
        while i < n and lines[i].strip() and not (
            lines[i].strip().startswith(("#", "- ", "|", "![", "$$"))
            or lines[i].strip() == "---"
            or re.match(r"^\d+\.\s+", lines[i].strip())
        ):
            p_lines.append(lines[i].rstrip())
            i += 1
        # Preserve explicit markdown line breaks (trailing two spaces)
        rendered = "<br />\n".join(inline_md(pl.rstrip()) for pl in p_lines) if any(
            pl.endswith("  ") for pl in p_lines[:-1]
        ) else inline_md(" ".join(pl.strip() for pl in p_lines))
        cls = ' class="table-caption"' if stripped.startswith("**Table ") else ""
        out.append(f"<p{cls}>{rendered}</p>")

    close_lists()
    return "\n".join(out)


TEMPLATE = """<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="utf-8" />
  <meta name="viewport" content="width=device-width, initial-scale=1" />
  <title>Fluctuation-Induced Harmonic Selection — Technical Note</title>
  <link rel="stylesheet" href="https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/katex.min.css" />
  <script defer src="https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/katex.min.js"></script>
  <script defer src="https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/contrib/auto-render.min.js"
    onload="renderMathInElement(document.body, {{delimiters:[{{left:'$$',right:'$$',display:true}},{{left:'$',right:'$',display:false}}]}});"></script>
  <style>
    :root {{ --text: #1a1f29; --muted: #4b5563; --border: #d1d5db; --bg-soft: #f8fafc; --accent: #005a8d; }}
    * {{ box-sizing: border-box; }}
    body {{
      font-family: "Georgia", "Times New Roman", serif;
      color: var(--text);
      background: #ffffff;
      max-width: 840px;
      margin: 0 auto;
      padding: 40px 28px 64px;
      line-height: 1.58;
      font-size: 11pt;
    }}
    h1 {{ font-family: "Segoe UI", "Helvetica Neue", Arial, sans-serif; font-size: 19pt; line-height: 1.25; margin-bottom: 10px; color: #111827; }}
    h2 {{ font-family: "Segoe UI", "Helvetica Neue", Arial, sans-serif; font-size: 13.5pt; margin-top: 26px; margin-bottom: 8px; padding-bottom: 3px; border-bottom: 1px solid var(--border); color: var(--accent); }}
    h3 {{ font-family: "Segoe UI", "Helvetica Neue", Arial, sans-serif; font-size: 11.2pt; margin-top: 18px; margin-bottom: 6px; color: #1f2937; }}
    p {{ margin: 0 0 11px; text-align: justify; }}
    hr {{ border: none; border-top: 1px solid var(--border); margin: 18px 0; }}
    code {{ font-family: "Consolas", "Courier New", monospace; font-size: 9.4pt; background: #f3f4f6; padding: 1px 4px; border-radius: 3px; }}
    ul, ol {{ margin: 6px 0 12px 22px; padding: 0; }}
    li {{ margin-bottom: 5px; }}
    figure {{ margin: 18px 0; text-align: center; break-inside: avoid; }}
    figure img {{ max-width: 100%; height: auto; border: 1px solid #e5e7eb; border-radius: 3px; }}
    figcaption {{ font-size: 9.3pt; color: var(--muted); text-align: left; margin-top: 6px; line-height: 1.42; }}
    .table-wrap {{ overflow-x: auto; margin: 14px 0 6px; break-inside: avoid; }}
    table {{ width: 100%; border-collapse: collapse; font-family: "Segoe UI", Arial, sans-serif; font-size: 8.8pt; }}
    th, td {{ border-top: 1px solid #d1d5db; border-bottom: 1px solid #d1d5db; padding: 5px 7px; vertical-align: top; }}
    thead th {{ background: var(--bg-soft); font-weight: 600; border-top: 1.5px solid #374151; border-bottom: 1.5px solid #374151; }}
    .table-caption {{ font-size: 9.2pt; color: var(--muted); margin-top: 4px; margin-bottom: 16px; }}
    .math-block {{ margin: 10px 0; overflow-x: auto; text-align: center; }}
    @media print {{
      body {{ max-width: none; padding: 0; font-size: 10pt; }}
      figure, .table-wrap {{ break-inside: avoid; }}
      h2, h3 {{ break-after: avoid; }}
    }}
  </style>
</head>
<body>
{body}
</body>
</html>
"""


def main():
    md_text = MD_PATH.read_text(encoding="utf-8")
    body = md_to_html(md_text)
    HTML_PATH.write_text(TEMPLATE.format(body=body), encoding="utf-8")
    print(f"Built {HTML_PATH} ({HTML_PATH.stat().st_size / 1024:.1f} KB)", flush=True)


if __name__ == "__main__":
    main()
