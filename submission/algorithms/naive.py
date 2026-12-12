
import sys #needed to get cmd line arguments
from functools import cmp_to_key


def suffix_array_naive(sequence):
    n = len(sequence)

    #create a list containing the starting index of every suffix
    sa = list(range(n))

    #compare two suffixes character by character
    def compare_suffixes(i, j):
        while i < n and j < n:

            if sequence[i] < sequence[j]:
                return -1

            if sequence[i] > sequence[j]:
                return 1

            i += 1
            j += 1

        #if one suffix ends first, it is smaller
        if i == n and j == n:
            return 0
        elif i == n:
            return -1
        else:
            return 1

    #sort the suffixes alphabetically based on the substring starting at each index
    #compare the suffixes without creating copies of the substrings
    sa.sort(key=cmp_to_key(compare_suffixes))

    #return the sorted starting indices
    return sa


def main():
    #open and read the input file
    with open(sys.argv[1], "r") as f:
        sequence = f.read().strip()

    #construct the suffix array using the naive algorithm
    sa = suffix_array_naive(sequence)

    #print the original sequence and the resulting suffix array
    print("Algorithm: Naive")
    print("Input:", sequence)
    print("Suffix Array:", sa)


if __name__=="__main__":
    main()
