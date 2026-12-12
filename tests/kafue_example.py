#!/usr/bin/env python3
"""Prepare the exact Kafue teaching dataset and check its validated regression counts."""
import argparse
import csv
import hashlib
import tarfile
import tempfile
from pathlib import Path

EXPECTED = Path(__file__).with_name('kafue_expected.tsv')
ARCHIVE_SHA256 = '0d9709a5ba9d6191a5f355a76cce0bdf747422906b5b54d5a3f564cefa09b8e2'
MD5 = {
    'SRR7780646': ('8e22b829fd3b14d329c0e1a8a147e9ab', 'a0cf943aeb7c5e6874c5d37ca3b337d2'),
    'SRR7780650': ('e36d77efb393df303d7a19565b2d5fdc', 'e72fb770132d0430bb7eef3edeaedeab'),
    'SRR7780655': ('509f87ee2c05e2990c84d3dd3e47d507', '16767f6323f0c8906d2d6d0576ff2877'),
    'SRR7780666': ('2f4d7d799e90e2d73b7b679157673d2f', 'dead1c2d94d1e0ac6bf49bf622a1ac3f'),
    'SRR7780686': ('e0f24bf6f4f523685c1f69f92e368240', '15349273513d2625c299ad994970262c'),
    'SRR7780696': ('e62e0c95b9999fec86a960b71f170ebb', '00fc5e20b12637dd53aab9443cfcc83d'),
    'SRR7780701': ('e881418f7a09782d086f0295999db8cd', '3ffe86b96bbedb07f8bed2d7d6f15232'),
    'SRR7780713': ('11569dada61a121d5984540619f0867d', '9e2aaf0fab92dea0541b7f652b4a6051'),
}
FILES = {f'{s}_{mate}.fastq.gz': digest for s, values in MD5.items()
         for mate, digest in enumerate(values, 1)}


def verify_reads(directory):
    if set(p.name for p in directory.iterdir()) != set(FILES):
        raise ValueError(f'Unexpected or missing files in {directory}; choose a new example output directory')
    for name, digest in FILES.items():
        path = directory / name
        if not path.is_file() or hashlib.md5(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f'ENA MD5 mismatch: {path}')


def prepare(archive, dest):
    if not archive.is_file():
        raise FileNotFoundError(f'Bundled Kafue example archive missing: {archive}')
    if hashlib.sha256(archive.read_bytes()).hexdigest() != ARCHIVE_SHA256:
        raise ValueError('Kafue example archive SHA256 mismatch')
    if dest.exists():
        verify_reads(dest)
    else:
        dest.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix='.kafue_', dir=dest.parent) as tmp:
            directory = Path(tmp)
            with tarfile.open(archive, 'r:') as tar:
                members = tar.getmembers()
                if len(members) != len(FILES) or {m.name for m in members} != set(FILES) or any(not m.isfile() for m in members):
                    raise ValueError('Unexpected archive members')
                for member in members:
                    with tar.extractfile(member) as stream:
                        (directory / member.name).write_bytes(stream.read())
            verify_reads(directory)
            directory.rename(dest)
    print('PASS: all 16 original ENA FASTQ files verified; eight Kafue libraries')


def check(summary):
    def read(path):
        with path.open(newline='') as handle:
            rows = list(csv.DictReader(handle, delimiter='\t'))
        fields = ('raw_pairs', 'baseline_target', 'partial_rescue', 'joint_rescue', 'refined_target')
        result = {r['sample']: tuple(int(r[k]) for k in fields) for r in rows}
        if len(result) != len(rows):
            raise ValueError(f'Duplicate sample in {path}')
        return result
    expected, observed = read(EXPECTED), read(summary)
    if expected != observed:
        raise ValueError(f'Kafue regression mismatch: expected {expected}; observed {observed}')
    print('PASS: 8/8 libraries; 39,295 raw pairs; 21,441 target-labelled fragments; exact recovery regression')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='command', required=True)
    prep = sub.add_parser('prepare')
    prep.add_argument('archive', type=Path)
    prep.add_argument('destination', type=Path)
    test = sub.add_parser('check')
    test.add_argument('summary', type=Path)
    args = parser.parse_args()
    if args.command == 'prepare':
        prepare(args.archive, args.destination)
    else:
        check(args.summary)
