"""Render fMRIPrep and XCP-D report figures (SVG) to PNG, for reviewing them outside a browser.

The flicker figures (BOLD-to-T1w and T1w-to-template) hold two layers that alternate in the HTML
report. Here each layer is rendered on its own: <name>_layer-bg.png and <name>_layer-fg.png.
Rendering uses a headless Chromium-based browser (Chrome, Edge, or Chromium) with a throwaway
profile folder.

Data protection: the browser profile caches copies of the images. If your data use agreement
says where derived images may be stored, put --profile-dir (and the output) there, and delete the
profile afterwards.

Usage:
  python scripts/qc/render_report_figures.py <derivatives_dir> <out_dir> --profile-dir <empty folder> \
      [--browser <path to chrome or msedge>] sub-01 [sub-02 ...]
  derivatives_dir: output/fmriprep or output/xcp_d
"""
import argparse
import re
import shutil
import subprocess
from pathlib import Path

WIDTH = 1800
CANDIDATES = ['google-chrome', 'chromium', 'chromium-browser', 'msedge', 'chrome',
              r'C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe',
              r'C:\Program Files\Google\Chrome\Application\chrome.exe',
              '/Applications/Google Chrome.app/Contents/MacOS/Google Chrome']
HIDE = {
    'bg': '.foreground-svg{display:none !important}',
    'fg': '.background-svg{display:none !important}'
          '.foreground-svg{opacity:1 !important;animation:none !important}',
}


def find_browser(given):
    for c in ([given] if given else CANDIDATES):
        path = shutil.which(c) or (c if Path(c).exists() else None)
        if path:
            return path
    raise SystemExit('No Chromium-based browser found; pass --browser.')


def render(browser: str, profile: Path, svg: Path, png: Path, extra_css: str = ''):
    """Wrap the SVG in a page of fixed width and screenshot it with the headless browser."""
    text = svg.read_text(encoding='utf-8', errors='replace')
    box = re.search(r'viewBox="([\d.\s-]+)"', text)
    w, h = (float(v) for v in box.group(1).split()[2:4]) if box else (1108.0, 600.0)
    height = int(WIDTH * h / w) + 4
    if extra_css:
        # Inline a copy with the extra style, so the original file is never changed.
        text = text.replace('</svg>', f'<style>{extra_css}</style></svg>', 1)
        body = re.sub(r'^.*?(<svg)', r'\1', text, count=1, flags=re.S)
    else:
        body = f'<img src="{svg.absolute().as_uri()}" style="width:{WIDTH}px;display:block">'
    page = png.with_suffix('.html')
    page.write_text('<!doctype html><html><body style="margin:0;background:#fff">'
                    f'<div style="width:{WIDTH}px">{body}</div></body></html>', encoding='utf-8')
    subprocess.run([browser, '--headless=new', '--disable-gpu', '--hide-scrollbars', '--no-first-run',
                    '--disable-extensions', '--disable-sync', '--disable-background-networking',
                    f'--user-data-dir={profile}', f'--window-size={WIDTH},{height}',
                    f'--screenshot={png}', page.absolute().as_uri()],
                   check=True, capture_output=True, timeout=120)
    page.unlink()


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('deriv', type=Path)
    ap.add_argument('out', type=Path)
    ap.add_argument('subjects', nargs='+')
    ap.add_argument('--profile-dir', type=Path, required=True, help='throwaway browser profile folder')
    ap.add_argument('--browser', default=None)
    a = ap.parse_args()
    browser = find_browser(a.browser)
    deriv, out, profile = a.deriv.absolute(), a.out.absolute(), a.profile_dir.absolute()
    out.mkdir(parents=True, exist_ok=True)
    n = 0
    for sub in a.subjects:
        figs = sorted((deriv / sub).glob('**/figures/*.svg')) + sorted((deriv / sub / 'figures').glob('*.svg'))
        figs = sorted(set(figs))
        for svg in figs:
            if 'foreground-svg' in svg.read_text(encoding='utf-8', errors='replace'):
                for layer, css in HIDE.items():
                    render(browser, profile, svg, out / f'{svg.stem}_layer-{layer}.png', css)
                    n += 1
            else:
                render(browser, profile, svg, out / f'{svg.stem}.png')
                n += 1
        print(f'{sub}: {len(figs)} figures')
    print(f'Rendered {n} PNGs into {out}. Delete {profile} when done.')


if __name__ == '__main__':
    main()
