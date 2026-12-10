#!/usr/bin/env python3
"""Combine hmmscan tables without inserting intermediate footers."""

import argparse
from pathlib import Path


def write_line(out, line):
    out.write(line)
    if not line.endswith(b'\n'):
        out.write(b'\n')


def concatenate(output, chunks):
    temporary = Path(str(output) + '.tmp')
    header_written = False
    last_footer = []
    with temporary.open('wb') as out:
        for chunk in chunks:
            with chunk.open('rb') as handle:
                leading = []
                trailing = []
                seen_data = False
                has_content = False
                for line in handle:
                    if not line.strip():
                        continue
                    has_content = True
                    if line.startswith(b'#'):
                        if not seen_data:
                            leading.append(line)
                        else:
                            trailing.append(line)
                    else:
                        if not header_written:
                            for header in leading:
                                write_line(out, header)
                            header_written = True
                        write_line(out, line)
                        seen_data = True
                        trailing = []
                if has_content:
                    if not seen_data:
                        # A hit-less hmmscan table has a bare '#' before its footer.
                        split = next((i for i, line in enumerate(leading)
                                      if line.strip() == b'#'), len(leading))
                        trailing = leading[split:]
                        leading = leading[:split]
                    if not header_written:
                        for header in leading:
                            write_line(out, header)
                        header_written = True
                    if trailing:
                        last_footer = trailing
        for footer in last_footer:
            write_line(out, footer)
    temporary.replace(output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', required=True, type=Path)
    parser.add_argument('chunks', nargs='+', type=Path)
    args = parser.parse_args()
    concatenate(args.out, args.chunks)


if __name__ == '__main__':
    main()
