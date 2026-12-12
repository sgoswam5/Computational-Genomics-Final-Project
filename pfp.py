from heapq import merge
from sa_is import sa_is


def parse_string(data, window, modulus):
    #add a sentinel at the start and pad the end to close the last phrase
    string = "$" + data
    padded = string + "$" * window

    base = 257
    prime = (1 << 61) - 1
    factor = pow(base, window - 1, prime)
    fingerprint = 0

    #calculate the hash for the first window
    for char in padded[:window]:
        fingerprint = (fingerprint * base + ord(char)) % prime

    dictionary = [""] #phrase IDs start at 1
    phrase_ids = {}
    parse = []
    start = 0

    for pos in range(1, len(string) + 1):
        #remove the old character from the hash and add the new one
        fingerprint -= ord(padded[pos - 1]) * factor
        fingerprint = (
            fingerprint * base + ord(padded[pos + window - 1])
        ) % prime

        #look for a trigger before the padding and always mark the final boundary
        window_fits = pos + window <= len(string)

        if (
            pos == len(string)
            or (window_fits and fingerprint % modulus == 0)
        ):
            #include the trigger window so adjacent phrases overlap
            phrase = padded[start:pos + window]

            #store each distinct phrase once and reuse its ID
            if phrase not in phrase_ids:
                phrase_ids[phrase] = len(dictionary)
                dictionary.append(phrase)

            parse.append(phrase_ids[phrase])
            start = pos

    return dictionary, parse


def build_lcp(string, SA):
    #lcp[i] stores the shared prefix length for the suffixes at SA[i - 1] and SA[i]
    n = len(string)
    ranks = [0] * n

    #look up each suffix's rank from its starting position
    for rank, pos in enumerate(SA):
        ranks[pos] = rank

    lcp = [0] * n
    length = 0

    for pos in range(n):
        rank = ranks[pos]

        if rank == 0:
            length = 0
            continue

        previous = SA[rank - 1]

        #extend the match while both suffixes have the same next character
        while (
            pos + length < n and previous + length < n
            and string[pos + length] == string[previous + length]
        ):
            length += 1

        lcp[rank] = length

        #moving one position right can reuse the match after its first character
        length = max(0, length - 1)

    return lcp


def sort_dictionary(dictionary, window):
    #give dictionary characters codes above separator 1 and sentinel 0
    codes = {char: i + 2 for i, char in enumerate("$ACGT")}
    string = []
    suffixes = {}

    for phrase_id in range(1, len(dictionary)):
        phrase = dictionary[phrase_id]
        start = len(string)

        string.extend(codes[char] for char in phrase)
        string.append(1)

        #keep the suffixes that start before the trailing overlap
        for offset in range(len(phrase) - window):
            suffixes[start + offset] = (phrase_id, offset)

    string.append(0)

    sa = sa_is(string, range(7))
    lcp = build_lcp(string, sa)

    #assign phrase ranks by the order of their starts in the suffix array
    phrase_names = {}
    ordered_dictionary = [""]

    for pos in sa:
        if pos in suffixes:
            phrase_id, offset = suffixes[pos]

            if offset == 0:
                phrase_names[phrase_id] = len(ordered_dictionary)
                ordered_dictionary.append(dictionary[phrase_id])

    #group identical phrase suffixes in lexicographic order
    groups = []
    group = []
    previous_length = 0
    common_prefix = len(string)

    for rank, pos in enumerate(sa):
        #use the smallest LCP since the last selected suffix
        #this gives the common prefix length between the selected suffixes
        common_prefix = min(common_prefix, lcp[rank])

        if pos not in suffixes:
            continue

        phrase_id, offset = suffixes[pos]
        length = len(dictionary[phrase_id]) - offset

        #start a new group if the lengths differ or the suffixes disagree
        if group and (length != previous_length or common_prefix < length):
            groups.append(group)
            group = []

        group.append((phrase_names[phrase_id], offset))
        previous_length = length
        common_prefix = len(string)

    if group:
        groups.append(group)

    return ordered_dictionary, phrase_names, groups


def sort_parse(parse, number_of_phrases):
    #add sentinel 0 and sort the suffixes of the integer parse
    sa = sa_is(parse + [0], range(number_of_phrases + 1))

    ranks = [0] * (len(parse) + 1)
    occurrences = [[] for _ in range(number_of_phrases + 1)]

    for rank, pos in enumerate(sa):
        ranks[pos] = rank

        #order each phrase occurrence by the parse suffix that follows it
        #this breaks ties between identical dictionary suffixes
        if pos > 0:
            phrase_id = parse[pos - 1]
            occurrences[phrase_id].append(pos - 1)

    return ranks, occurrences


def pfp_sa(data, window=10, modulus=100):
    #check that the parameters are positive and the input contains only DNA
    if window < 1 or modulus < 1:
        raise ValueError("window and modulus must be positive integers")

    if any(char not in "ACGT" for char in data):
        raise ValueError("input must contain only uppercase ACGT")

    #parse the input and replace phrase IDs with their sorted ranks
    dictionary, parse = parse_string(data, window, modulus)
    dictionary, phrase_names, groups = sort_dictionary(dictionary, window)
    parse = [phrase_names[phrase_id] for phrase_id in parse]

    #sort phrase occurrences by the parse suffixes that follow them
    ranks, occurrences = sort_parse(parse, len(dictionary) - 1)

    #store the start of each phrase occurrence in the string with a leading $
    phrase_starts = []
    start = 0

    for phrase_id in parse:
        phrase_starts.append(start)

        #advance by the phrase length minus the overlap
        start += len(dictionary[phrase_id]) - window

    sa = []

    #go through the dictionary suffix groups in lexicographic order
    for group in groups:
        if len(group) == 1:
            phrase_id, offset = group[0]

            #use the order already stored for the occurrences of this phrase
            for occurrence in occurrences[phrase_id]:
                pos = phrase_starts[occurrence] + offset

                #shift the position back by one and move the sentinel to the end
                sa.append(len(data) if pos == 0 else pos - 1)

        else:
            #merge occurrences that share a dictionary suffix
            #use the rank of the following parse suffix to break ties
            offsets = dict(group)
            occurrence_lists = [occurrences[phrase_id] for phrase_id, _ in group]

            for occurrence in merge(
                *occurrence_lists,
                key=lambda pos: ranks[pos + 1],
            ):
                offset = offsets[parse[occurrence]]
                pos = phrase_starts[occurrence] + offset

                sa.append(len(data) if pos == 0 else pos - 1)

    return sa


def suffix_array_pfp(sequence):
    #remove the sentinel suffix from the result
    return pfp_sa(sequence)[1:]


if __name__ == "__main__":
    with open('data.txt', 'r') as f:
        data = "".join(f.read().splitlines())

    SA = pfp_sa(data)

    with open('suffix_array.txt', 'w') as f:
        f.write(" ".join(map(str, SA)) + "\n")
