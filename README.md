# dna3d

Takes a DNA sequence and builds a rough 3D structure out of it using dinucleotide step parameters (twist, roll, tilt, shift, slide, rise), the same basic idea tools like 3DNA use but way simplified and done by hand here. Also throws in a tiny neural net trained from scratch to try to predict how "bendy" a region of sequence is.

## what it does

1. reads a FASTA file (or just generates a random sequence if none given)
2. for every pair of adjacent bases, looks up structural parameters from a hardcoded table and uses them to rotate/translate a running 3D frame forward, basically building the helix point by point
3. dumps the coordinates to `output_coords.xyz` and a rough `output_structure.pdb`
4. calculates local curvature along the structure
5. trains a small feedforward net (no libraries, wrote the forward/backward pass myself) to predict bendability from base composition in a sliding window
6. prints out the top 5 most "bendable" windows it found and saves all predictions to `predictions.txt`

## build and run

```
make
./dna3d sample_sequence.fasta
```

or just

```
make run
```

## heads up

the step parameter table is approximate, pieced together from a few papers, not lab-verified. the neural net part is more of a proof of concept than an actual working predictor, the training targets come from curvature I calculated off the same coordinates the features come from, so it's a bit circular. see notes.txt for what I'd actually fix if I came back to this.
