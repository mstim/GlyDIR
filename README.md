# GlyDIR

## Usage

GlyDIR is packaged as a .jar file. A Java runtime environment is required to use GlyDIR. Java SE version 22 or higher is recommended.

To run GlyDIR, open a command line and navigate to the location of your GlyDIR.jar file. The basic usage is:

```bash
java -jar GlyDIR.jar [mzml file path] [search space db path]
```

The mzML should be a centroided DIA HCD experiment. The search space should be a SQL or SQLite database containing, at minimum, a table 
called Glycopeptide with the following columns: `calculated_mass` (the mass of the glycopeptide), `protein_id` (a mapping to the protein
that produced this peptide), `glycopeptide_sequence` (the peptide sequence with the location of the glycan and a list of monosaccharides); 
and a table called Protein which contains the following columns: `id` (a unique identifier for this protein), and `name` (the protein
amino acid sequence). A search space of this type may be generated using the GlycReSoft software suite. Native generation of search
spaces is not supported at this time.

Additional arguments include:

`out=` (specifies the name of the output csv)

`acquisition=` (Default: DIA. May specify DDA for DDA data)

`minScan=` (starting scan number)

`maxScan=` (ending scan number)

`maxThreads=` (Default: 4)

## Output
GlyDIR produces a .csv file containing the glycopeptide assigned to each identified feature group along with the component scores.
