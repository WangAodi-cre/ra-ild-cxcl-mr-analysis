# -*- coding: utf-8 -*-
"""Publish the RR analysis bundle to Zenodo and print the resulting DOI.

Usage (one command, from any directory):
    python publish_zenodo_bundle.py

Requires a Zenodo personal access token. Provide it in one of these ways:
  1. environment variable  ZENODO_TOKEN
  2. a file next to this script named  zenodo_token.txt  (one line, the token)

The script uploads the two analysis directories (04_Reproducibility and 08_Analysis_Results)
as a versioned software deposition under CC BY 4.0, prints the concept DOI and the version DOI,
and writes them into zenodo_doi_slot.json in this directory so that the manuscript, cover
letter and supplementary methods can be patched automatically by apply_zenodo_doi.py.

Nothing in the manuscript is modified by this script; it only uploads and writes the slot file.
"""
import json
import os
import sys
import hashlib
import uuid
import urllib.parse
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
PACKAGE = HERE.parent
BUNDLE_DIRS = [HERE, PACKAGE / '08_Analysis_Results']
SLOT = HERE / 'zenodo_doi_slot.json'
TOKEN_ENV = 'ZENODO_TOKEN'

TITLE = ('Reproduction code, intermediate result tables, environment locks and SHA-256 checksum '
         'index for: Rheumatoid arthritis genetic liability and circulating CXCL9/10/11 in '
         'general-population interstitial lung disease and pulmonary fibrosis using a two-sample '
         'Mendelian randomisation detectability screen')

DESCRIPTION = (
    'Analysis bundle for a two-sample Mendelian randomisation study of rheumatoid arthritis genetic '
    'liability and circulating CXCL9, CXCL10 and CXCL11 in general-population interstitial lung '
    'disease and pulmonary fibrosis. The bundle contains every analysis and plotting script that '
    'generates a reported numerical result, the intermediate result tables, the software environment '
    'locks, the fixed random seeds, the input-file SHA-256 fingerprints and the SHA256SUMS_FINAL.txt '
    'checksum index. No code generating a reported result is withheld. Licence: CC BY 4.0.')

KEYWORDS = ['Mendelian randomisation', 'interstitial lung disease', 'rheumatoid arthritis',
            'CXCL9', 'CXCL10', 'CXCL11', 'mediation analysis', 'detectability screen',
            'reproducibility']
VERSION = '1.0.0'


def get_token():
    tok = os.environ.get(TOKEN_ENV, '').strip()
    if tok:
        return tok
    tf = HERE / 'zenodo_token.txt'
    if tf.exists():
        return tf.read_text(encoding='utf-8').strip()
    return ''


def collect_files():
    files = []
    for d in BUNDLE_DIRS:
        for p in sorted(d.rglob('*')):
            if not p.is_file():
                continue
            if '__pycache__' in p.parts or p.name.endswith('.pyc'):
                continue
            if p.name in ('zenodo_token.txt', 'zenodo_doi_slot.json'):
                continue
            files.append(p)
    return files


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def api_get(base, token, path):
    req = urllib.request.Request(base + path, headers={'Authorization': 'Bearer ' + token})
    with urllib.request.urlopen(req, timeout=120) as resp:
        raw = resp.read().decode('utf-8', 'replace')
    return json.loads(raw) if raw else {}


def api_create(base, token, data):
    body = urllib.parse.urlencode(data).encode()
    req = urllib.request.Request(base + '/deposit/depositions', data=body, method='POST',
                                 headers={'Authorization': 'Bearer ' + token,
                                          'Content-Type': 'application/x-www-form-urlencoded'})
    with urllib.request.urlopen(req, timeout=120) as resp:
        return json.loads(resp.read().decode('utf-8', 'replace'))


def api_update(base, token, dep_id, meta):
    body = json.dumps(meta).encode()
    req = urllib.request.Request(base + '/deposit/depositions/' + str(dep_id), data=body,
                                 method='PUT',
                                 headers={'Authorization': 'Bearer ' + token,
                                          'Content-Type': 'application/json'})
    with urllib.request.urlopen(req, timeout=120) as resp:
        raw = resp.read().decode('utf-8', 'replace')
    return json.loads(raw) if raw else {}


def upload_files(bucket_url, token, paths):
    parts = []
    for p in paths:
        b = uuid.uuid4().hex
        head = ('--' + b + '\r\n'
                'Content-Disposition: form-data; name="files"; filename="' + p.name + '"\r\n'
                'Content-Type: application/octet-stream\r\n\r\n').encode()
        parts.append(head)
        parts.append(p.read_bytes())
        parts.append(b'\r\n')
    parts.append(('--' + uuid.uuid4().hex + '--\r\n').encode())
    payload = b''.join(parts)
    boundary = '----ZenodoBundle' + uuid.uuid4().hex
    req = urllib.request.Request(bucket_url + '?access_token=' + token, data=payload, method='POST',
                                 headers={'Content-Type': 'multipart/form-data; boundary=' + boundary})
    with urllib.request.urlopen(req, timeout=3600) as resp:
        return json.loads(resp.read().decode('utf-8', 'replace'))


def main():
    token = get_token()
    if not token:
        print('ERROR: no Zenodo token found.', file=sys.stderr)
        print('Set ZENODO_TOKEN or create 04_Reproducibility/zenodo_token.txt', file=sys.stderr)
        return 2
    paths = collect_files()
    print('files to upload:', len(paths))
    base = 'https://zenodo.org/api'
    dep = api_create(base, token, {})
    bucket = dep['links']['bucket']
    print('deposition id:', dep['id'])
    upload_files(bucket, token, paths)
    meta = {
        'metadata': {
            'title': TITLE,
            'upload_type': 'software',
            'description': DESCRIPTION,
            'creators': [
                {'name': 'Wang, Aodi',
                 'affiliation': 'The Second Affiliated Hospital of Jiaxing University'},
                {'name': 'Yu, Yue', 'affiliation': 'Xiamen University'},
                {'name': 'Yu, Xinyan', 'affiliation': 'Xiamen University'},
                {'name': 'Yan, Tingting',
                 'affiliation': 'The Second Affiliated Hospital of Jiaxing University'},
            ],
            'keywords': KEYWORDS,
            'license': {'id': 'cc-by-4.0'},
            'version': VERSION,
            'related_identifiers': [
                {'relation': 'isSupplementTo',
                 'identifier': 'https://doi.org/10.5281/zenodo.7872791',
                 'resource_type': 'dataset'},
            ],
        },
    }
    api_update(base, token, dep['id'], meta)
    req = urllib.request.Request(base + '/deposit/depositions/' + str(dep['id']) + '/actions/publish',
                                 headers={'Authorization': 'Bearer ' + token}, method='POST')
    with urllib.request.urlopen(req, timeout=180) as resp:
        rec = json.loads(resp.read().decode('utf-8', 'replace'))
    version_doi = rec.get('doi')
    concept = rec.get('conceptdoi') or rec.get('metadata', {}).get('conceptdoi')
    print()
    print('VERSION DOI :', version_doi)
    print('CONCEPT DOI :', concept)
    slot = {
        'version_doi': version_doi,
        'concept_doi': concept,
        'record_url': rec.get('links', {}).get('html'),
        'uploaded_files': len(paths),
        'file_sha256': {p.relative_to(PACKAGE).as_posix(): sha256(p) for p in paths},
    }
    SLOT.write_text(json.dumps(slot, indent=2, ensure_ascii=False), encoding='utf-8')
    print('slot written:', SLOT)
    print('now run: python apply_zenodo_doi.py')
    return 0


if __name__ == '__main__':
    sys.exit(main())
