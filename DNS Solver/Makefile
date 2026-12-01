# IGWBeamDNS -- build with any MPI C++ compiler, FFTW3, BLAS (CBLAS) and LAPACK.
MPICXX   ?= mpicxx
CXXFLAGS ?= -O3 -march=native -std=c++17 -Wall -Wextra -DOMPI_SKIP_MPICXX
LIBS     ?= -lfftw3 -lopenblas -llapack -lm
SRC = src/main.cpp src/cheb.cpp src/layout.cpp
igwdns: $(SRC) src/*.hpp
	$(MPICXX) $(CXXFLAGS) -o $@ $(SRC) $(LIBS)
clean:
	rm -f igwdns
