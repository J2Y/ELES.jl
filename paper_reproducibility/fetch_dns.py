#!/usr/bin/env python3
"""Download the six cited public DNS profiles, verify their hashes, make CSV inputs.

Optional --source-dir uses an existing local copy in place of downloading.
The source files are data of their authors, not covered by ELES's code license.
"""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import urllib.request

ROOT = Path(__file__).resolve().parent
DATA = ROOT / 'p1' / 'data_v2'
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--source-dir', type=Path, help='existing directory containing the six .dat files')
args = parser.parse_args()
items = json.loads((DATA / 'source_inventory_v2.json').read_text())['files']
items = [x for x in items if x['filename'].startswith('Ek10') and x['filename'].endswith('.dat')]
assert len(items) == 6
out = DATA / 'source'
out.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(ROOT / 'p1' / 'code_v2'))
from dns_examples_v2 import load
for row in items:
    name = row['filename']
    if args.source_dir:
        content = (args.source_dir / name).read_bytes()
    else:
        with urllib.request.urlopen(row['url'], timeout=60) as response:
            content = response.read()
    digest = hashlib.sha256(content).hexdigest()
    if digest != row['sha256']:
        raise SystemExit(f'{name}: SHA-256 mismatch: {digest}; expected {row["sha256"]}')
    (out / name).write_bytes(content)
    load(out / name)
    print(name, digest)
