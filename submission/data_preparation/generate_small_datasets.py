from pathlib import Path

from Bio import SeqIO

#find the experimental FASTA files at 1 Mb
files = list(Path("Datasets/Experimental/data/synthetic_1Mb").glob("*.fa"))

#add the 1 Mb control files
files += list(Path("Datasets/Controls").glob("*1Mb*.fa"))

#generate prefixes at each of the four smaller sizes
for size in [1000, 10000, 50000, 100000]:
    for path in files:
        #read one FASTA record from the original file
        record = SeqIO.read(path, "fasta")

        #take the first size bases from the record
        record = record[:size]

        #keep the controls and experimental sequences in their own folders
        if "Controls" in path.parts:
            output_dir = Path(f"Datasets/Controls/small_{size}")
        else:
            output_dir = Path(f"Datasets/Experimental/data/small_{size}")

        output_dir.mkdir(parents=True, exist_ok=True)

        #save the smaller record with the original filename
        SeqIO.write(record, output_dir / path.name, "fasta")

    print(f"Generated {len(files)} sequences of length {size}")