"""Download the CHIRPS v3 monthly files listed in episode_v3/source_data/input_manifest.csv.

Usage (from the repository root, any operating system):
    python download_chirps.py --out chirps

If you see CERTIFICATE_VERIFY_FAILED on Windows: pip install truststore, then run again.

Features: skips files that are already complete, resumes interrupted downloads,
and checks each file against the SHA256 in the manifest (or against a later copy
documented in chirps_revisions.csv). Uses only the standard
library, so it runs on Windows without curl.
"""
import argparse
import csv
import hashlib
import sys
import urllib.request
from pathlib import Path

try:  # use the operating system's certificate store when truststore is installed
    import truststore
    truststore.inject_into_ssl()
    print('using the system certificate store')
except ImportError:
    pass

HERE = Path(__file__).resolve().parent
MANIFEST = HERE / 'episode_v3' / 'source_data' / 'input_manifest.csv'
REVISIONS = HERE / 'episode_v3' / 'source_data' / 'chirps_revisions.csv'


def accepted_versions(row, revisions):
    """(label, bytes, sha256) for the manifest copy and each documented later copy of a file."""
    out = [('manifest copy', int(row['bytes']), row['sha256'])]
    out += [('documented revision', int(v['bytes']), v['sha256']) for v in revisions if v['file_name'] == row['file_name']]
    return out


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 22), b''):
            h.update(chunk)
    return h.hexdigest()


def match(path, versions):
    """Name of the accepted version the file matches, or None."""
    size = path.stat().st_size
    if not any(size == b for _, b, _ in versions):
        return None
    digest = sha256(path)
    return next((label for label, b, h in versions if size == b and digest == h), None)


def fetch(url, part):
    done = part.stat().st_size if part.exists() else 0
    req = urllib.request.Request(url, headers={'Range': f'bytes={done}-'} if done else {})
    with urllib.request.urlopen(req, timeout=60) as r:
        if done and r.status != 206:  # server ignored the range request: start over
            done = 0
        total = done + int(r.headers.get('Content-Length', 0))
        with open(part, 'ab' if done else 'wb') as f:
            while True:
                chunk = r.read(1 << 20)
                if not chunk:
                    break
                f.write(chunk)
                done += len(chunk)
                print(f'\r  {done / 1e6:8.1f} / {total / 1e6:.1f} MB', end='', flush=True)
    print()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--out', type=Path, default=HERE / 'chirps')
    ap.add_argument('--manifest', type=Path, default=MANIFEST)
    ap.add_argument('--revisions', type=Path, default=REVISIONS)
    ap.add_argument('--retries', type=int, default=5)
    a = ap.parse_args()
    rows = [r for r in csv.DictReader(open(a.manifest, newline='')) if r['file_name'].startswith('chirps')]
    if not rows:
        sys.exit('no CHIRPS rows found in the manifest')
    revisions = list(csv.DictReader(open(a.revisions, newline=''))) if a.revisions.exists() else []
    a.out.mkdir(parents=True, exist_ok=True)
    failed = []
    for k, r in enumerate(rows, 1):
        name = r['file_name']
        versions = accepted_versions(r, revisions)
        dest, part = a.out / name, a.out / (name + '.part')
        print(f'[{k}/{len(rows)}] {name}')
        if dest.exists():
            have = match(dest, versions)
            if have:
                print(f'  already complete ({have})')
                continue
        ok = False
        for attempt in range(1, a.retries + 1):
            try:
                fetch(r['source'], part)
                have = match(part, versions)
                if have:
                    part.replace(dest)
                    if have != 'manifest copy':
                        print(f'  note: this is the {have}, not the manifest copy; see episode_v3/source_data/chirps_revisions.csv')
                    ok = True
                    break
                print('  size or checksum mismatch, starting this file again')
                part.unlink()
            except Exception as e:  # network error: keep the partial file and retry
                print(f'\n  attempt {attempt} failed: {e}')
        if not ok:
            failed.append(name)
    if failed:
        print('FAILED:', ', '.join(failed))
        sys.exit(1)
    print(f'all {len(rows)} files downloaded and verified in {a.out}')


if __name__ == '__main__':
    main()
