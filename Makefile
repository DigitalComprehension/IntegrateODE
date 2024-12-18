FC = gfortran
AR = ar rcs

ALG = $(wildcard Algorithms/*.f90)
TEST = $(wildcard Tests/*.f90)

ALGOBJ = $(ALG:.f90=.o)
ALGMOD = $(ALG:.f90=.mod)
TESTOBJ = $(TEST:%.f90=%.o)
TESTEXEC = $(TEST:%.f90=%)

.PHONY: all clean

all: IntegrateODE.a $(TESTEXEC)

IntegrateODE.a: IntegrateODE.o $(ALGOBJ)
	$(AR) $@ $^

IntegrateODE.o: IntegrateODE.f90 $(ALGOBJ)
	$(FC) -c $< -o $@

$(ALGOBJ): Algorithms/%.o: Algorithms/%.f90
	$(FC) -c $< -o $@

$(TESTOBJ): Tests/%.o: Tests/%.f90
	$(FC) -c $< -o $@

Tests/%: Tests/%.o IntegrateODE.a
	$(FC) $< IntegrateODE.a -o $@ -z execstack

clean:
	rm -f $(ALGOBJ) IntegrateODE.a IntegrateODE.o integrateode.mod \
	$(shell echo $(notdir $(ALGMOD)) | tr A-Z a-z) $(TESTEXEC) $(TESTOBJ) \
	$(TEST:%.f90=%.dat)
