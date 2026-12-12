
import numpy as np
from pydivsufsort import divsufsort, kasai


def get_inherent_metrics(sequence_string, sa):
    #convert string to numpy byte array (required by pydivsufsort)
    seq_bytes = np.frombuffer(
        sequence_string.encode('ascii'), dtype=np.uint8
    ).copy()

    #use the suffix array from the constructor
    sa = np.asarray(sa, dtype=np.int32)
    n = len(sequence_string)

    #build the LCP array using Kasai's algorithm
    lcp = kasai(seq_bytes, sa)

    #build the BWT from the character before each sorted suffix
    #use the suffix array to find each starting position


    #add a unique terminating sentinel to the sequence
    bwt_sequence = np.append(seq_bytes, np.uint8(ord('$')))

    #the sentinel is smaller than all DNA bases
    bwt_sa = np.concatenate(([n], sa))

    bwt = bwt_sequence[(bwt_sa - 1) % (n + 1)]

    #count BWT runs (r)
    #a run is a sequence of identical consecutive characters
    runs = 1 + np.count_nonzero(bwt[1:] != bwt[:-1])

    #return the metrics
    return {
        "lcp_max": int(np.max(lcp)),
        "lcp_mean": float(np.mean(lcp)),
        "bwt_runs": int(runs),
        "r_over_n": float(runs) / n,
        "n_over_r": float(n) / runs
    }
