"""Check the byte digests of the public snapshot without external packages."""
import hashlib
from pathlib import Path

root = Path(__file__).resolve().parents[1]
seen = set()
for line in (root / 'SHA256SUMS.txt').read_text(encoding='utf8').splitlines():
    expected, name = line.split('  ', 1)
    file = (root / name).resolve()
    if file in seen or not file.is_relative_to(root) or not file.is_file():
        raise SystemExit('Invalid or missing file: ' + name)
    seen.add(file)
    with file.open('rb') as stream:
        if hashlib.file_digest(stream, 'sha256').hexdigest() != expected:
            raise SystemExit('Mismatch: ' + name)
if not seen:
    raise SystemExit('Empty file manifest')
print('Verified SHA-256 for', len(seen), 'listed files.')
