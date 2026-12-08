import argparse
from pathlib import Path
from statistics import mean
import matplotlib.pyplot as plt

DEMO = 'cggactgatctatctaaaaaaaaaaaaaaaaaaaaaaaaaaacgtagcatctatcgatctatctagcgatcta'
S1 = '0111000010101011'
S2 = '1101001100110010'
MATCH, MISMATCH, GAP = 10, -5, -7


def clean_dna(sequence):
    sequence = ''.join(sequence.split()).upper()
    if not sequence or set(sequence) - set('ACGT'):
        raise ValueError('Expected a nonempty DNA sequence containing A, C, G and T.')
    return sequence


def read_sequence(path):
    lines = Path(path).read_text().splitlines()
    if sum(line.startswith('>') for line in lines) > 1:
        raise ValueError('Provide a single FASTA record.')
    return clean_dna(''.join(line for line in lines if not line.startswith('>')))


def gc_percentage(sequence):
    return 100 * sum(base in 'GC' for base in sequence) / len(sequence)


def kappa_index(sequence):
    n = len(sequence)
    if n < 2:
        return 0.0
    coincidences = []
    for shift in range(1, n):
        matches = sum(a == b for a, b in zip(sequence, sequence[shift:]))
        coincidences.append(matches / (n - shift))
    return 100 * mean(coincidences)


def analyze_windows(sequence, window=30, step=1):
    if not 1 <= window <= len(sequence) or step < 1:
        raise ValueError('Window must fit the sequence and step must be positive.')
    results = []
    for start in range(0, len(sequence) - window + 1, step):
        fragment = sequence[start:start + window]
        results.append((start + 1, gc_percentage(fragment), kappa_index(fragment)))
    return results


def plot_pattern(results, output, show=True):
    positions, gc, kappa = zip(*results)
    center = mean(gc), mean(kappa)
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    axes[0].scatter(gc, kappa, alpha=0.65, label='DNA windows')
    axes[0].scatter(*center, marker='X', s=130, label='Center of weight')
    axes[0].set(xlabel='GC (%)', ylabel='Kappa IC (%)', title='DNA pattern')
    axes[1].plot(positions, gc, label='GC (%)')
    axes[1].plot(positions, kappa, label='Kappa IC (%)')
    axes[1].set(xlabel='Window start (1-based)', ylabel='Percentage', title='Sequence profile')
    for axis in axes:
        axis.grid(alpha=0.25)
        axis.legend()
    fig.tight_layout()
    fig.savefig(output, dpi=150)
    if show:
        plt.show()
    plt.close(fig)
    return center


def smith_waterman(first, second, match=MATCH, mismatch=MISMATCH, gap=GAP):
    rows, cols = len(first) + 1, len(second) + 1
    scores = [[0] * cols for _ in range(rows)]
    trace = [[0] * cols for _ in range(rows)]
    best_score, end = 0, (0, 0)
    for i in range(1, rows):
        for j in range(1, cols):
            substitution = match if first[i-1] == second[j-1] else mismatch
            candidates = (0, scores[i-1][j-1] + substitution,
                          scores[i-1][j] + gap, scores[i][j-1] + gap)
            direction = max(range(4), key=candidates.__getitem__)
            scores[i][j] = candidates[direction]
            trace[i][j] = direction
            if scores[i][j] > best_score:
                best_score, end = scores[i][j], (i, j)
    i, j = end
    aligned_first, aligned_second = [], []
    while trace[i][j]:
        direction = trace[i][j]
        if direction == 1:
            aligned_first.append(first[i-1]); aligned_second.append(second[j-1])
            i -= 1; j -= 1
        elif direction == 2:
            aligned_first.append(first[i-1]); aligned_second.append('-')
            i -= 1
        else:
            aligned_first.append('-'); aligned_second.append(second[j-1])
            j -= 1
    return (scores, best_score, ''.join(reversed(aligned_first)),
            ''.join(reversed(aligned_second)), (i, j), end)


def print_alignment(first, second):
    matrix, score, a, b, start, end = smith_waterman(first, second)
    print('        ' + ''.join(f'{c:4}' for c in second))
    for label, row in zip(' ' + first, matrix):
        print(f'{label:>3} ' + ''.join(f'{value:4}' for value in row))
    print(f'\nBest local alignment score: {score}')
    if score:
        print(f'S1 positions: {start[0]+1}–{end[0]}')
        print(f'S2 positions: {start[1]+1}–{end[1]}')
        print(a)
        print(''.join('|' if x == y else ' ' if '-' in (x, y) else '.' for x, y in zip(a, b)))
        print(b)
    else:
        print('No positive-scoring alignment.')


def main():
    parser = argparse.ArgumentParser(description='Lab 8: DNA patterns and local alignment')
    parser.add_argument('file', nargs='?', help='Optional single-record FASTA or TXT file')
    parser.add_argument('window', nargs='?', type=int, default=30)
    parser.add_argument('--no-show', action='store_true')
    args = parser.parse_args()
    sequence = read_sequence(args.file) if args.file else clean_dna(DEMO)
    print('EXERCISE 1: DNA PATTERN')
    print(f'Length: {len(sequence)} | GC: {gc_percentage(sequence):.2f}% | IC: {kappa_index(sequence):.2f}%')
    results = analyze_windows(sequence, args.window)
    print(f'{"Position":>8} {"GC (%)":>10} {"IC (%)":>10}')
    for pos, gc, ic in results:
        print(f'{pos:8d} {gc:10.2f} {ic:10.2f}')
    output = Path(__file__).with_name('dna_pattern.png')
    center = plot_pattern(results, output, not args.no_show)
    print(f'Center of weight: ({center[0]:.2f}, {center[1]:.2f})')
    print(f'Saved: {output}')
    print('\nEXERCISE 2: SMITH–WATERMAN')
    print_alignment(S1, S2)


if __name__ == '__main__':
    main()
