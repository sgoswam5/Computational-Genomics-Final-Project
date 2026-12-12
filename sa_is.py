def ls_classification(string):
    n = len(string)
    ls_array = bytearray(n)

    #mark the sentinel as S-type
    ls_array[n - 1] = 1

    #classify suffixes from right to left
    #if the characters are equal, use the next suffix's type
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

    #an LMS position is S-type and follows an L-type position
    return ls_array[offset] == 1 and ls_array[offset - 1] == 0


def find_LMS_positions(ls_array):
    #save the offsets where an L-type suffix is followed by an S-type suffix
    return [i for i in range(1, len(ls_array)) if is_LMS(i, ls_array)]


def build_buckets(string, alphabet):
    #count how many suffixes start with each character
    counts = dict.fromkeys(alphabet, 0)
    for char in string:
        counts[char] += 1

    bucket_ends = {}
    bucket_heads = {}
    total = 0

    #use the character counts to find where each bucket starts and ends
    for char in counts.keys():
        bucket_heads[char] = total
        total += counts[char]
        bucket_ends[char] = total

    return bucket_heads, bucket_ends


def induce(string, ls_array, lms_positions, alphabet):
    n = len(string)
    heads, ends = build_buckets(string, alphabet)
    sa = [-1] * n

    #put the LMS suffixes at the ends of their buckets
    for pos in reversed(lms_positions):
        char = string[pos]
        sa[ends[char] - 1] = pos
        ends[char] -= 1

    #scan from left to right and place L-type suffixes at bucket starts
    for i in range(n):
        pos = sa[i]
        if pos > 0 and ls_array[pos - 1] == 0:
            char = string[pos - 1]
            sa[heads[char]] = pos - 1
            heads[char] += 1

    #reset the bucket ends before placing the S-type suffixes
    heads, ends = build_buckets(string, alphabet)

    #scan from right to left and place S-type suffixes at bucket ends
    for i in reversed(range(n)):
        pos = sa[i]
        if pos > 0 and ls_array[pos - 1] == 1:
            char = string[pos - 1]
            sa[ends[char] - 1] = pos - 1
            ends[char] -= 1

    return sa


def sa_is(string, alphabet="$ACGT"):
    n = len(string)
    if n == 1:
        return [0]

    #mark each suffix as L-type or S-type and find the LMS positions
    ls_array = ls_classification(string)
    lms_positions = find_LMS_positions(ls_array)

    #use the first sorting pass to put the LMS substrings in order
    sa = induce(string, ls_array, lms_positions, alphabet)

    sorted_lms = [pos for pos in sa if is_LMS(pos, ls_array)]

    #find where each LMS substring ends
    lms_ends = {}
    for i in range(len(lms_positions) - 1):
        start = lms_positions[i]
        lms_ends[start] = lms_positions[i + 1] + 1

    lms_ends[lms_positions[-1]] = n

    #assign the same name to equal LMS substrings
    names = {}
    name = -1
    previous_substring = None

    for pos in sorted_lms:
        end = lms_ends[pos]
        current_substring = string[pos:end]

        if current_substring != previous_substring:
            name += 1

        names[pos] = name
        previous_substring = current_substring

    #put the names in their original order to build the reduced string
    reduced_string = [names[pos] for pos in lms_positions]
    number_of_names = name + 1

    #if every name is unique, the LMS suffixes are already in order
    if number_of_names == len(reduced_string):
        sorted_lms_suffixes = sorted_lms

    else:
        #sort the reduced string, which already ends with sentinel 0
        reduced_sa = sa_is(reduced_string, range(number_of_names))

        #use the reduced suffix order to sort the original LMS positions
        sorted_lms_suffixes = [lms_positions[i] for i in reduced_sa]

    #use the sorted LMS suffixes to sort all suffixes
    return induce(string, ls_array, sorted_lms_suffixes, alphabet)


def suffix_array_sais(sequence):
    #add the sentinel before sorting and remove its suffix from the result
    return sa_is(sequence + "$")[1:]


if __name__ == "__main__":
    with open('data.txt', 'r') as f:
        data = "".join(f.read().splitlines())

    string = data + "$"
    SA = sa_is(string)
