def ls_classification(string):
    n = len(string)
    ls_array = bytearray(n)
    ls_array[n - 1] = 1

    for i in range(n - 2, -1, -1):
        if string[i] > string[i + 1]:
            ls_array[i] = 0
        elif string[i] < string[i + 1]:
            ls_array[i] = 1
        else:
            ls_array[i] = ls_array[i + 1]

    return ls_array

def is_LMS(offset, ls_array):
    if offset <= 0:
        return False
    return ls_array[offset] == 1 and ls_array[offset - 1] == 0

def find_LMS_positions(ls_array):
    return [i for i in range(1, len(ls_array)) if is_LMS(i, ls_array)]

def build_buckets(string, alphabet):
    counts = dict.fromkeys(alphabet, 0)
    for char in string:
        counts[char] += 1

    bucket_ends = {}
    bucket_heads = {}
    total = 0

    for char in counts.keys():
        bucket_heads[char] = total
        total += counts[char]
        bucket_ends[char] = total

    return bucket_heads, bucket_ends

def induce(string, ls_array, lms_positions, alphabet):
    n = len(string)
    heads, ends = build_buckets(string, alphabet)
    SA = [-1] * n

    for pos in reversed(lms_positions):
        char = string[pos]
        SA[ends[char] - 1] = pos
        ends[char] -= 1

    for i in range(n):
        pos = SA[i]
        if pos > 0 and ls_array[pos - 1] == 0:
            char = string[pos - 1]
            SA[heads[char]] = pos - 1
            heads[char] += 1

    heads, ends = build_buckets(string, alphabet)

    for i in reversed(range(n)):
        pos = SA[i]
        if pos > 0 and ls_array[pos - 1] == 1:
            char = string[pos - 1]
            SA[ends[char] - 1] = pos - 1
            ends[char] -= 1

    return SA

def sa_is(string, alphabet="$ACGT"):
    n = len(string)
    if n == 1:
        return [0]
    
    ls_array = ls_classification(string)
    lms_positions = find_LMS_positions(ls_array)

    SA = induce(string, ls_array, lms_positions, alphabet)

    sorted_lms = [pos for pos in SA if is_LMS(pos, ls_array)]

    # Determine the end of each LMS substring.
    lms_ends = {}
    for i in range(len(lms_positions) - 1):
        start = lms_positions[i]
        lms_ends[start] = lms_positions[i + 1] + 1

    lms_ends[lms_positions[-1]] = n

    # Assign name to each LMS substring
    names = {}
    name = -1
    previous = None

    for pos in sorted_lms:
        end = lms_ends[pos]
        current = string[pos:end]

        if current != previous:
            name += 1

        names[pos] = name
        previous = current

    # Preserve original positional order.
    reduced_string = [names[pos] for pos in lms_positions]
    number_of_names = name + 1

    if number_of_names == len(reduced_string):
        sorted_lms_suffixes = sorted_lms

    else:
        # The reduced string already ends in its sentinel, 0.
        reduced_SA = sa_is(
            reduced_string,
            range(number_of_names),
        )

        # Map reduced suffix order back to original LMS positions.
        sorted_lms_suffixes = [
            lms_positions[i] for i in reduced_SA
        ]

    # Final induction: establish complete suffix order.
    return induce(string, ls_array, sorted_lms_suffixes, alphabet)

def suffix_array_sais(sequence):
    # Add the sentinel for SA-IS and remove its suffix from the output.
    return sa_is(sequence + "$")[1:]


if __name__ == "__main__":
    with open('data.txt', 'r') as f:
        data = "".join(f.read().splitlines())

    string = data + "$"
    SA = sa_is(string)
