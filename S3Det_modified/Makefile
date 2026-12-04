# Builds S3det and MCdet from the bundled sources of Newmat 10D, Cluster 1.49 and
# Boost.Regex 1.64. Every dependency is compiled directly into build/: no Boost
# bootstrap, no Perl module build and no system libraries beyond a C/C++ compiler.
# `make` can be rerun; override CXX, CC or OPTFLAGS on the command line if needed.

OPTFLAGS ?= -O2
CXXFLAGS_ALL = -std=c++11 $(OPTFLAGS)
CFLAGS_ALL = $(OPTFLAGS)
# The bundled third-party code predates current compilers; its warnings are silenced.
DEPWARN = -w
INCLUDE = -I./Newmat10D -I./Subset_library -I./boost_1_64_0

NEWMAT = newmat1 newmat2 newmat3 newmat4 newmat5 newmat6 newmat7 newmat8 newmatex \
         bandmat submat myexcept cholesky evalue fft hholder jacobi newfft sort svd \
         newmatrm newmat9
BOOST_REGEX = c_regex_traits cpp_regex_traits cregex fileiter icu instances posix_api \
              regex regex_debug regex_raw_buffer regex_traits_defaults static_mutex \
              usinstances w32_regex_traits wc_regex_traits wide_posix_api winstances

NEWMAT_OBJ = $(NEWMAT:%=build/newmat/%.o)
BOOST_OBJ = $(BOOST_REGEX:%=build/boost/%.o)
CLUSTER_OBJ = build/cluster.o
SUBSET_OBJ = build/subset.o

# Stamps record that a tracked archive has been extracted; they are rebuilt if it changes.
NEWMAT_STAMP = build/.newmat-extracted
CLUSTER_STAMP = build/.cluster-extracted
BOOST_STAMP = build/.boost-extracted

.PHONY: default all clean distclean check asan check-asan

default: all
all: S3det_v2.4.exe MCdet_v2.1.exe

$(NEWMAT_STAMP): Newmat10D.tar.gz
	mkdir -p build
	tar -xzf Newmat10D.tar.gz
	touch $@

$(CLUSTER_STAMP): cluster-1.49.tar.gz
	mkdir -p build
	tar -xzf cluster-1.49.tar.gz
	touch $@

$(BOOST_STAMP): boost_1_64_0a.tar.bz2 boost_1_64_0b.tar.bz2 boost_1_64_0c.tar.bz2 boost_1_64_0d.tar.bz2
	mkdir -p build
	for part in $^; do tar -xjf $$part || exit 1; done
	touch $@

build/newmat/%.o: $(NEWMAT_STAMP)
	@mkdir -p $(@D)
	$(CXX) $(CXXFLAGS_ALL) $(DEPWARN) -I./Newmat10D -c Newmat10D/$*.cpp -o $@

build/boost/%.o: $(BOOST_STAMP)
	@mkdir -p $(@D)
	$(CXX) $(CXXFLAGS_ALL) $(DEPWARN) -I./boost_1_64_0 -c boost_1_64_0/libs/regex/src/$*.cpp -o $@

$(CLUSTER_OBJ): $(CLUSTER_STAMP)
	$(CC) $(CFLAGS_ALL) $(DEPWARN) -c cluster-1.49/src/cluster.c -o $@

$(SUBSET_OBJ): Subset_library/subset.C Subset_library/subset.H
	@mkdir -p $(@D)
	$(CXX) $(CXXFLAGS_ALL) $(DEPWARN) -c Subset_library/subset.C -o $@

build/S3det_v2.4.o: S3det_v2.4.cpp S3det_v2.4.h $(NEWMAT_STAMP) $(CLUSTER_STAMP) $(BOOST_STAMP)
	$(CXX) $(CXXFLAGS_ALL) $(INCLUDE) -c S3det_v2.4.cpp -o $@

build/MCdet_scores_v2.1.o: MCdet_scores_v2.1.cpp $(NEWMAT_STAMP) $(BOOST_STAMP)
	$(CXX) $(CXXFLAGS_ALL) $(DEPWARN) $(INCLUDE) -c MCdet_scores_v2.1.cpp -o $@

S3det_v2.4.exe: build/S3det_v2.4.o $(SUBSET_OBJ) $(NEWMAT_OBJ) $(CLUSTER_OBJ) $(BOOST_OBJ)
	$(CXX) -o $@ $^ -lm

MCdet_v2.1.exe: build/MCdet_scores_v2.1.o $(NEWMAT_OBJ) $(BOOST_OBJ)
	$(CXX) -o $@ $^ -lm

# Runs the regression suite against the engine built here (needs Perl, bedtools and R).
check: S3det_v2.4.exe
	cd .. && CHROMDET_ENGINE="$(CURDIR)" python3 -m unittest discover -s tests -v

# AddressSanitizer build of S3det in build/asan/: the engine's own code is instrumented and the bundled
# dependencies are linked uninstrumented. conf.h and the R script are copied beside it, where the engine
# looks for them. Needs a compiler with -fsanitize=address (clang, or GCC with libasan).
ASAN_DIR = build/asan
ASAN_FLAGS = -fsanitize=address -fno-omit-frame-pointer -g -O1

$(ASAN_DIR)/S3det_v2.4.exe: S3det_v2.4.cpp S3det_v2.4.h conf.h S3det_Wilcoxon_test.R $(SUBSET_OBJ) $(NEWMAT_OBJ) $(CLUSTER_OBJ) $(BOOST_OBJ)
	@mkdir -p $(@D)
	$(CXX) -std=c++11 $(ASAN_FLAGS) $(INCLUDE) -c S3det_v2.4.cpp -o $(ASAN_DIR)/S3det_v2.4.o
	$(CXX) -fsanitize=address -o $@ $(ASAN_DIR)/S3det_v2.4.o $(SUBSET_OBJ) $(NEWMAT_OBJ) $(CLUSTER_OBJ) $(BOOST_OBJ) -lm
	cp conf.h S3det_Wilcoxon_test.R $(ASAN_DIR)/

asan: $(ASAN_DIR)/S3det_v2.4.exe

# Runs the regression suite against the sanitizer build. An AddressSanitizer report stops the engine with a
# non-zero status, which fails the test that ran it; failures are not retried. Leak detection (Linux only)
# is switched off: this target checks memory errors, not leaks.
check-asan: $(ASAN_DIR)/S3det_v2.4.exe
	cd .. && CHROMDET_ENGINE="$(CURDIR)/$(ASAN_DIR)" ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 python3 -m unittest discover -s tests -v

# Removes build products; the extracted dependency sources are kept.
clean:
	rm -rf build S3det_v2.4.exe MCdet_v2.1.exe

# Also removes the extracted dependency sources (they are rebuilt from the tracked archives).
distclean: clean
	rm -rf Newmat10D cluster-1.49 boost_1_64_0 boost
