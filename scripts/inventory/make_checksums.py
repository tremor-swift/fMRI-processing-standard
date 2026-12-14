"""Write a sha256sum-compatible manifest for every file under one or more folders.

Retries on the transient I/O errors network shares throw under load, and lists anything that
still fails at the end instead of silently skipping it. Check later with:
  cd <base_dir> && sha256sum -c <manifest>

Usage: python scripts/inventory/make_checksums.py <base_dir> <out_manifest> <folder> [<folder> ...]
"""
import argparse
import hashlib
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


def sha256(path: Path, tries: int = 5) -> str:
    for attempt in range(tries):
        try:
            h = hashlib.sha256()
            with open(path, 'rb') as f:
                for chunk in iter(lambda: f.read(8 << 20), b''):
                    h.update(chunk)
            return h.hexdigest()
        except OSError:
            if attempt == tries - 1:
                raise
            time.sleep(2 * (attempt + 1))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('base_dir', type=Path)
    ap.add_argument('out_manifest', type=Path)
    ap.add_argument('folders', nargs='+', help='folders under base_dir')
    ap.add_argument('--workers', type=int, default=4)
    a = ap.parse_args()
    files = sorted(p for d in a.folders for p in (a.base_dir / d).rglob('*') if p.is_file())
    print(f'Checksumming {len(files)} files.')
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=a.workers) as pool:
        futures = {p: pool.submit(sha256, p) for p in files}
    lines, failed = [], []
    for p, fut in futures.items():
        rel = p.relative_to(a.base_dir).as_posix()
        try:
            lines.append(f'{fut.result()}  {rel}')
        except OSError as e:
            failed.append(f'{rel}\t{e}')
    a.out_manifest.parent.mkdir(parents=True, exist_ok=True)
    a.out_manifest.write_text('\n'.join(lines) + '\n', newline='\n')
    print(f'{len(lines)} checksums written to {a.out_manifest} in {time.time() - t0:.0f} s; {len(failed)} failed.')
    for f in failed:
        print('  FAILED', f)


if __name__ == '__main__':
    main()
