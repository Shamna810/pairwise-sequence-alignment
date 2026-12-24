import argparse


def needleman_wunsch(seq1, seq2, match=1, mismatch=-1, gap=-2):
    """Perform global sequence alignment using the Needleman-Wunsch algorithm."""
    seq1 = seq1.upper()
    seq2 = seq2.upper()
    m, n = len(seq1), len(seq2)

    # 1. Initialize scoring matrix
    score = [[0] * (n + 1) for _ in range(m + 1)]
    for i in range(1, m + 1):
        score[i][0] = i * gap
    for j in range(1, n + 1):
        score[0][j] = j * gap

    # 2. Fill the scoring matrix
    for i in range(1, m + 1):
        for j in range(1, n + 1):
            diag = score[i - 1][j - 1] + (match if seq1[i - 1] == seq2[j - 1] else mismatch)
            up = score[i - 1][j] + gap
            left = score[i][j - 1] + gap
            score[i][j] = max(diag, up, left)

    # 3. Traceback from bottom-right to top-left
    aligned1, aligned2 = [], []
    i, j = m, n
    while i > 0 or j > 0:
        current = score[i][j]
        if i > 0 and j > 0 and current == score[i - 1][j - 1] + (
            match if seq1[i - 1] == seq2[j - 1] else mismatch
        ):
            aligned1.append(seq1[i - 1])
            aligned2.append(seq2[j - 1])
            i -= 1
            j -= 1
        elif i > 0 and current == score[i - 1][j] + gap:
            aligned1.append(seq1[i - 1])
            aligned2.append("-")
            i -= 1
        else:
            aligned1.append("-")
            aligned2.append(seq2[j - 1])
            j -= 1

    return "".join(reversed(aligned1)), "".join(reversed(aligned2)), score[m][n], score


def format_alignment(aligned1, aligned2):
    """Create a visual midline showing exact matches."""
    midline = "".join("|" if a == b else " " for a, b in zip(aligned1, aligned2))
    return f"{aligned1}\n{midline}\n{aligned2}"


def print_matrix(score, seq1, seq2):
    """Pretty-print the dynamic programming scoring matrix."""
    header = "      " + "   ".join(["-"] + list(seq2.upper()))
    print(header)
    for i, row in enumerate(score):
        label = "-" if i == 0 else seq1[i - 1].upper()
        print(f"  {label}  " + " ".join(f"{val:3d}" for val in row))


def main():
    parser = argparse.ArgumentParser(description="Needleman-Wunsch Global Sequence Aligner")
    parser.add_argument("seq1", help="First DNA/protein sequence")
    parser.add_argument("seq2", help="Second DNA/protein sequence")
    parser.add_argument("--match", type=int, default=1, help="Match score (default: 1)")
    parser.add_argument("--mismatch", type=int, default=-1, help="Mismatch penalty (default: -1)")
    parser.add_argument("--gap", type=int, default=-2, help="Gap penalty (default: -2)")
    parser.add_argument("--show-matrix", action="store_true", help="Print the scoring matrix")
    args = parser.parse_args()

    a1, a2, final_score, matrix = needleman_wunsch(
        args.seq1, args.seq2, args.match, args.mismatch, args.gap
    )

    if args.show_matrix:
        print("\nScoring Matrix:")
        print_matrix(matrix, args.seq1, args.seq2)

    print(f"\nAlignment Score: {final_score}")
    print(format_alignment(a1, a2))


if __name__ == "__main__":
    main()