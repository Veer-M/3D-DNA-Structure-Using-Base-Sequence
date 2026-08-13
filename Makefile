CXX = g++
CXXFLAGS = -std=c++11 -O2

all: dna3d

dna3d: main.cpp
	$(CXX) $(CXXFLAGS) main.cpp -o dna3d

clean:
	rm -f dna3d output_coords.xyz output_structure.pdb predictions.txt

run: dna3d
	./dna3d sample_sequence.fasta
