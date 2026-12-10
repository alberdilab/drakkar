"""Split FASTA records round-robin into deterministic chunks."""
import argparse
from contextlib import ExitStack
from pathlib import Path


def split_fasta(fasta, chunks, out_prefix, out_suffix):
    if not 1 <= chunks <= 1000:
        raise ValueError('Number of chunks must be between 1 and 1000')
    paths = [Path(f'{out_prefix}{index:03d}{out_suffix}') for index in range(chunks)]
    temporary = [Path(f'{path}.tmp') for path in paths]
    with ExitStack() as stack:
        source = stack.enter_context(open(fasta, 'rb'))
        outputs = [stack.enter_context(path.open('wb')) for path in temporary]
        index = -1
        for line in source:
            if line.startswith(b'>'):
                index += 1
            if index < 0:
                if not line.strip():
                    continue
                raise ValueError('FASTA data encountered before first header')
            outputs[index % chunks].write(line)
    for temp, path in zip(temporary, paths):
        temp.replace(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fasta', required=True)
    parser.add_argument('--chunks', required=True, type=int)
    parser.add_argument('--out-prefix', required=True)
    parser.add_argument('--out-suffix', required=True)
    args = parser.parse_args()
    if not 1 <= args.chunks <= 1000:
        parser.error('--chunks must be between 1 and 1000')
    split_fasta(args.fasta, args.chunks, args.out_prefix, args.out_suffix)


if __name__ == '__main__':
    main()
