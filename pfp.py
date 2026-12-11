from heapq import merge
from sa_is import sa_is


def parse_string(data, window, modulus):
    # The leading sentinel represents the sentinel rotation.
    # Trailing padding closes the last phrase.
    string = "$" + data
    padded = string + "$" * window

    base = 257
    prime = (1 << 61) - 1
    factor = pow(base, window - 1, prime)
    fingerprint = 0

    # Calculate the first window's rolling hash.
    for char in padded[:window]:
        fingerprint = (fingerprint * base + ord(char)) % prime

    dictionary = [""]  # Phrase IDs start at 1.
    phrase_ids = {}
    parse = []
    start = 0

    for pos in range(1, len(string) + 1):
        # Remove the outgoing character and add the incoming character.
        fingerprint -= ord(padded[pos - 1]) * factor
        fingerprint = (
            fingerprint * base + ord(padded[pos + window - 1])
        ) % prime

        # Internal triggers must contain only DNA characters.
        # Force a final trigger at the trailing padding.
        internal = pos + window <= len(string)

        if pos == len(string) or (internal and fingerprint % modulus == 0):
            # Adjacent phrases overlap by 'window' characters.
            phrase = padded[start:pos + window]

            if phrase not in phrase_ids:
                phrase_ids[phrase] = len(dictionary)
                dictionary.append(phrase)

            parse.append(phrase_ids[phrase])
            start = pos

    return dictionary, parse


def build_lcp(string, SA):
    # LCP[i] is the common-prefix length of suffixes
    # starting at SA[i - 1] and SA[i].
    n = len(string)
    ranks = [0] * n

    for rank, pos in enumerate(SA):
        ranks[pos] = rank

    LCP = [0] * n
    length = 0

    for pos in range(n):
        rank = ranks[pos]

        if rank == 0:
            length = 0
            continue

        previous = SA[rank - 1]

        while (pos + length < n and previous + length < n
               and string[pos + length] == string[previous + length]):
            length += 1

        LCP[rank] = length
        length = max(0, length - 1)

    return LCP


def sort_dictionary(dictionary, window):
    # Encode dictionary characters above separator 1 and sentinel 0.
    codes = {char: i + 2 for i, char in enumerate("$ACGT")}
    string = []
    suffixes = {}

    for phrase_id in range(1, len(dictionary)):
        phrase = dictionary[phrase_id]
        start = len(string)

        string.extend(codes[char] for char in phrase)
        string.append(1)

        # Suffixes longer than the overlap represent the positions
        # contributed by this phrase, excluding its trailing overlap.
        for offset in range(len(phrase) - window):
            suffixes[start + offset] = (phrase_id, offset)

    string.append(0)

    SA = sa_is(string, range(7))
    LCP = build_lcp(string, SA)

    # Rank whole phrases lexicographically using their starting positions.
    phrase_names = {}
    ordered_dictionary = [""]

    for pos in SA:
        if pos in suffixes:
            phrase_id, offset = suffixes[pos]

            if offset == 0:
                phrase_names[phrase_id] = len(ordered_dictionary)
                ordered_dictionary.append(dictionary[phrase_id])

    # Group identical phrase suffixes in lexicographic order.
    groups = []
    group = []
    previous_length = 0
    common = len(string)

    for rank, pos in enumerate(SA):
        # Minimum LCP across intervening entries compares the
        # selected dictionary suffixes even when they are not adjacent.
        common = min(common, LCP[rank])

        if pos not in suffixes:
            continue

        phrase_id, offset = suffixes[pos]
        length = len(dictionary[phrase_id]) - offset

        if group and (length != previous_length or common < length):
            groups.append(group)
            group = []

        group.append((phrase_names[phrase_id], offset))
        previous_length = length
        common = len(string)

    if group:
        groups.append(group)

    return ordered_dictionary, phrase_names, groups


def sort_parse(parse, number_of_phrases):
    # Sort the integer parse with its own unique sentinel.
    SA = sa_is(parse + [0], range(number_of_phrases + 1))

    ranks = [0] * (len(parse) + 1)
    occurrences = [[] for _ in range(number_of_phrases + 1)]

    for rank, pos in enumerate(SA):
        ranks[pos] = rank

        # Order each phrase occurrence by the parse suffix AFTER it.
        # This resolves ties between identical dictionary suffixes.
        if pos > 0:
            phrase_id = parse[pos - 1]
            occurrences[phrase_id].append(pos - 1)

    return ranks, occurrences


def pfp_sa(data, window=10, modulus=100):
    # data contains DNA only; this function handles the sentinel.
    if window < 1 or modulus < 1:
        raise ValueError("window and modulus must be positive integers")

    if any(char not in "ACGT" for char in data):
        raise ValueError("input must contain only uppercase ACGT")

    # Parse the text and order the dictionary.
    dictionary, parse = parse_string(data, window, modulus)
    dictionary, phrase_names, groups = sort_dictionary(dictionary, window)
    parse = [phrase_names[phrase_id] for phrase_id in parse]

    # Order phrase occurrences by their following parse suffixes.
    ranks, occurrences = sort_parse(parse, len(dictionary) - 1)

    # Record each phrase occurrence's starting position.
    # Internally the parser uses '$' + data.
    phrase_starts = []
    start = 0

    for phrase_id in parse:
        phrase_starts.append(start)

        # Adjacent phrases overlap, so count the overlap only once.
        start += len(dictionary[phrase_id]) - window

    SA = []

    # Dictionary suffix groups are already lexicographically ordered.
    for group in groups:
        if len(group) == 1:
            phrase_id, offset = group[0]

            # These occurrences are already ordered by parse-tail rank.
            for occurrence in occurrences[phrase_id]:
                pos = phrase_starts[occurrence] + offset

                # Convert '$' + data positions into data + '$' positions.
                SA.append(len(data) if pos == 0 else pos - 1)

        else:
            # Multiple phrases share the same dictionary suffix.
            # Merge their occurrence lists to resolve the suffix order.
            offsets = dict(group)
            lists = [
                occurrences[phrase_id]
                for phrase_id, _ in group
            ]

            for occurrence in merge(
                *lists,
                key=lambda pos: ranks[pos + 1],
            ):
                offset = offsets[parse[occurrence]]
                pos = phrase_starts[occurrence] + offset

                SA.append(len(data) if pos == 0 else pos - 1)

    return SA


def suffix_array_pfp(sequence):
    # Remove the sentinel suffix to match the other constructors.
    return pfp_sa(sequence)[1:]


if __name__ == "__main__":
    with open('data.txt', 'r') as f:
        data = "".join(f.read().splitlines())

    SA = pfp_sa(data)

    with open('suffix_array.txt', 'w') as f:
        f.write(" ".join(map(str, SA)) + "\n")