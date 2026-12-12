from pathlib import Path
from Bio import SeqIO

#find the 1Mb experimental datasets
files = list(
    Path("Datasets/Experimental/data/synthetic_1Mb").glob("*.fa")
)

#add the 1Mb controls
files += list(
    Path("Datasets/Controls").glob("*1Mb*.fa")
)

#generate smaller sequences
for size in [1000, 10000, 50000, 100000]:

    for path in files:

        record = SeqIO.read(path, "fasta")

        #take the first size bases
        record = record[:size]

        #create output directory
        if "Controls" in path.parts:
            output_dir = Path(
                f"Datasets/Controls/small_{size}"
            )
        else:
            output_dir = Path(
                f"Datasets/Experimental/data/small_{size}"
            )

        output_dir.mkdir(
            parents=True, exist_ok=True
        )

        #save smaller sequence
        SeqIO.write(
            record,
            output_dir / path.name,
            "fasta"
        )

    print(f"Generated {len(files)} sequences of length {size}")