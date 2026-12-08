from collections import Counter
from math import log2

BASES = 'ATCG'
S0 = 'ACGTATCGATTCGATATCATACACGTAT'
S1_DEMO = 'ACGTAATCCTATCTTACTATTCTACTCAGTCC'
S1 = 'AGCTAAGATC'
S2 = 'CGCTACAACTGGTAC'
T = 'CATGCTAATCCGTACTGTAACAC'


def clean_dna(sequence):
    sequence = ''.join(sequence.split()).upper()
    if not sequence or set(sequence) - set(BASES):
        raise ValueError('Use a nonempty sequence containing A, T, C and G.')
    return sequence


def dinucleotide_counts(sequence):
    sequence = clean_dna(sequence)
    observed = Counter(a + b for a, b in zip(sequence, sequence[1:]))
    return {a + b: observed[a + b] for a in BASES for b in BASES}


def nucleotide_counts(sequence):
    counts = Counter(clean_dna(sequence))
    return {base: counts[base] for base in BASES}


def transition_matrix(sequence, pseudocount=0.0):
    if pseudocount < 0:
        raise ValueError('Pseudocount cannot be negative.')
    counts = dinucleotide_counts(sequence)
    matrix = []
    for a in BASES:
        row = [counts[a + b] + pseudocount for b in BASES]
        total = sum(row)
        # A zero row means this starting nucleotide has no observed transitions.
        matrix.append([value / total if total else 0.0 for value in row])
    return matrix


def log_likelihood_matrix(first, second):
    # Standard log2 likelihood ratio; use positive pseudocounts in both models.
    return [[log2(p / q) for p, q in zip(row1, row2)]
            for row1, row2 in zip(first, second)]


def reference_llm(first, second):
    # Reproduce the special formula in the supplied colleague's lab separately.
    # This asymmetric adjustment is not the standard log-likelihood ratio.
    return [[0.0 if p == q else log2((p + 0.1) / (q + 0.4))
             for p, q in zip(row1, row2)] for row1, row2 in zip(first, second)]


def score_sequence(sequence, matrix):
    counts = dinucleotide_counts(sequence)
    return sum(counts[a + b] * matrix[i][j]
               for i, a in enumerate(BASES) for j, b in enumerate(BASES))


def print_matrix(title, matrix):
    print('\n' + title)
    print('      ' + ''.join(f'{base:>10}' for base in BASES))
    for base, row in zip(BASES, matrix):
        print(f'{base:>5} ' + ''.join(f'{value:10.4f}' for value in row))


def compare_models(first, second, target=None):
    for label, sequence in [('Model 1', first), ('Model 2', second)]:
        print(f'\n{label}: {sequence}')
        print('Nucleotide counts:', nucleotide_counts(sequence))
        print('Dinucleotide counts:', dinucleotide_counts(sequence))
        print_matrix('Observed transition probabilities', transition_matrix(sequence))
    raw1, raw2 = transition_matrix(first), transition_matrix(second)
    print_matrix('Reference lab formula', reference_llm(raw1, raw2))
    # Add-one smoothing prevents zero probabilities and keeps each row normalized.
    model1 = transition_matrix(first, pseudocount=1)
    model2 = transition_matrix(second, pseudocount=1)
    llm = log_likelihood_matrix(model1, model2)
    print_matrix('Standard log2 likelihood ratio (add-one smoothing)', llm)
    if target is not None:
        score = score_sequence(target, llm)
        print(f'\nTarget T: {target}')
        print(f'Target log-likelihood ratio: {score:.4f} bits')
        if abs(score) < 1e-12:
            print('Both models are equally likely for these transitions.')
        else:
            print('Target transitions favor model', 1 if score > 0 else 2)
        print('(Conditional on the first nucleotide.)')


def main():
    print('LAB 10: DNA TRANSITION MATRICES')
    print('\nDEMONSTRATION')
    compare_models(S0, S1_DEMO)
    print('\nEXERCISE')
    compare_models(S1, S2, T)


if __name__ == '__main__':
    main()
