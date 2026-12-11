
import random

from naive import suffix_array_naive
from manber_myers import suffix_array_manber_myers
from larsson_sadakane import suffix_array_larsson_sadakane
from sa_is import suffix_array_sais
from pfp import suffix_array_pfp

def main():

    #list of suffix array constructors
    algorithms = {
        "Naive": suffix_array_naive,
        "Manber-Myers": suffix_array_manber_myers,
        "Larsson-Sadakane": suffix_array_larsson_sadakane,
        "SA-IS": suffix_array_sais,
        "PFP": suffix_array_pfp
    }
    #test different types of sequences
    sequences = [
        "",
        "A",
        "AAAAAA",
        "ACGT",
        "ACACACAC",
        "GATTACA",
        "CACACA",
        "ACGTACGTACGT",
        "TTTTAAAA"
    ]

    #generate random sequences for additional tests
    random.seed(42)

    for length in range(1, 151):

        sequence = "".join(
            random.choices("ACGT", k=length)
        )

        sequences.append(sequence)

    #test each algorithm
    for name, algorithm in algorithms.items():

        for sequence in sequences:

            #generate the correct suffix array using brute force
            expected = sorted(
                range(len(sequence)),
                key=lambda i: sequence[i:]
            )

            #construct the suffix array
            actual = algorithm(sequence)

            #check correctness
            assert list(actual) == expected, (
                f"{name} failed on {sequence}"
            )

        print(
            name,
            "passed all",
            len(sequences),
            "tests"
        )


if __name__ == "__main__":
    main()
